"""Split a coordinate-sorted BAM into independently processable regions.

Five passes over a merged BAM are single Python loops over every record --
duplicate ranking, read statistics, the epitope split, the library profile and
the fragment store -- and all of them are bounded by that loop rather than by
I/O. Handing them ``--threads`` only ever bought BAM (de)compression: measured
1.2 cores of 2 for readstats and 2.7 of 4 for the epitope split.

The partition here is exact. Every record is reachable either through a contig
fetch or through the unplaced-unmapped bucket, and no record through two
regions, so a per-region result summed or concatenated equals the serial one
rather than approximating it.

Regions are CONTIGUOUS RUNS OF THE FILE, and that is load-bearing rather than
incidental. Two passes write one output shard per region and concatenate the
shards, which only reproduces a coordinate-sorted file if the shards can be
put in file order -- so a region must not interleave with another. One shard
per *contig* instead would be fine for 194 contigs and fatal for the 27,157 of
the axolotl assembly.

A region is one of three things:

* a run of whole contigs, for contigs smaller than a fair share of the work;
* a range of positions within one contig (``span``), for a contig larger than
  that. Its records are those whose start lies in the range, so a read that
  begins in one range and runs into the next belongs to the first only;
* a stripe of the unplaced unmapped reads.

Contigs are cut into ranges because a whole contig cannot be divided
otherwise, and before they were the largest one capped the speed-up: on a
1.66-billion-read hg38 library the 12 workers of the duplicate ranking got 18
pieces, four of them chromosome-sized, and the pass took 109 minutes where an
even split of the same work takes 90 -- and could not go faster with more
workers. The cut points follow the file, not the sequence: where a contig's
records sit is read off the index (see :func:`_cuts`), so a range over a
centromere is as long as it needs to be to hold its share.

A pass that carries state from read to read -- the duplicate ranking -- needs
the reads just before its range to rebuild that state, and the reads just
after it to settle the last ones. :func:`iter_with_context` reads them and
says which records are the region's own.
"""

from __future__ import annotations

import math
import os
from collections.abc import Iterator, Mapping, Sequence
from dataclasses import dataclass

import pysam

#: Unplaced unmapped reads are cheap per record compared with a mapped one, so
#: the split between contig workers and unmapped stripes is weighted, not even.
MAPPED_READ_COST = 1.55

#: Striping the unmapped bucket further stops paying off: a stripe is a
#: contiguous run of the bucket, but there is no index into it, so every stripe
#: reads the bucket from its start up to its own end.
MAX_UNMAPPED_STRIPES = 8

#: Blocks per worker. A pool that hands out more, smaller pieces than it has
#: workers balances itself: a late straggler has a quarter of the work, and
#: the unmapped stripe a quarter of a worker. The pool hands blocks out
#: dynamically, longest first, so this is LPT scheduling over contiguous
#: pieces. The shard count stays O(workers).
BLOCKS_PER_WORKER = 4

#: Distance between the probes that locate a contig's records in the file.
#: A cut point is one of these, so ranges are accurate to about this much
#: sequence; 1 Mb is a few hundred probes on a human chromosome.
PROBE_SPACING = 1_000_000

#: Upper bound on probes per contig, so a multi-gigabase chromosome does not
#: cost thousands of seeks. The spacing grows instead.
MAX_PROBES = 4_000

#: Upper bound on the units :func:`plan_chunks` makes. The pipeline runs one
#: task per unit, so this caps the tasks one library submits, however many
#: contigs the reference has.
MAX_UNITS = 256


@dataclass(frozen=True)
class Region:
    """One unit of work: some contigs, a range of one, or a stripe of the unmapped reads."""

    contigs: tuple[str, ...] | None
    stripe: tuple[int, int] | None      # (offset, count)
    weight: int
    #: Position in the concatenation order. Contig blocks and ranges come
    #: first, in file order; unplaced reads sort after every contig, so their
    #: stripes take indices past the last block. A consumer that names its
    #: shard by this number gets a coordinate-sorted file back by sorting the
    #: names.
    index: int = 0
    #: Half-open [start, end) within the region's only contig, or None for
    #: whole contigs. A record belongs to the range its start lies in.
    span: tuple[int, int] | None = None

    @property
    def label(self) -> str:
        if self.contigs is None:
            return f"unmapped stripe {self.stripe[0] + 1}/{self.stripe[1]}"
        if self.span is not None:
            return f"{self.contigs[0]}:{self.span[0] + 1:,}-{self.span[1]:,}"
        if len(self.contigs) == 1:
            return self.contigs[0]
        return f"{len(self.contigs)} contigs, {self.contigs[0]}..{self.contigs[-1]}"

    def to_dict(self) -> dict:
        return {
            "index": self.index, "weight": self.weight,
            "contigs": list(self.contigs) if self.contigs is not None else None,
            "stripe": list(self.stripe) if self.stripe is not None else None,
            "span": list(self.span) if self.span is not None else None,
        }


def region_to_dict(region: Region | None) -> dict:
    """A region as JSON-able data; None (the whole file) has neither contigs nor stripe."""
    if region is None:
        return {"index": 0, "weight": 1, "contigs": None, "stripe": None, "span": None}
    return region.to_dict()


def region_from_dict(data: Mapping) -> Region | None:
    """The inverse of :func:`region_to_dict`."""
    if data.get("contigs") is None and data.get("stripe") is None:
        return None
    return Region(
        contigs=tuple(data["contigs"]) if data.get("contigs") is not None else None,
        stripe=tuple(data["stripe"]) if data.get("stripe") is not None else None,
        weight=int(data["weight"]), index=int(data["index"]),
        span=tuple(data["span"]) if data.get("span") is not None else None,
    )


def _fits(order: Sequence[str], weights: Mapping[str, int],
          capacity: int, buckets: int) -> bool:
    """Can the sequence be cut into `buckets` runs none heavier than `capacity`?"""
    used, load = 1, 0
    for contig in order:
        weight = weights[contig]
        if load + weight <= capacity:
            load += weight
            continue
        used += 1
        load = weight
        if used > buckets:
            return False
    return True


def blocks(order: Sequence[str], weights: Mapping[str, int],
           buckets: int) -> list[list[str]]:
    """Cut the header-ordered contigs into `buckets` contiguous runs.

    The cut minimises the heaviest run, found by bisecting on that maximum:
    a capacity is feasible when a left-to-right greedy fill needs no more than
    `buckets` runs, and feasibility is monotonic in the capacity. Exact rather
    than approximate, and O(n log(total)) -- a few milliseconds at 27k contigs,
    against a pass over the reads that takes minutes.

    Returns the runs in header order, so run *i* precedes run *i+1* in the file.
    """
    order = [contig for contig in order if weights.get(contig, 0) > 0]
    if not order:
        return []
    buckets = max(1, min(buckets, len(order)))

    low = max(weights[contig] for contig in order)   # no run can be lighter
    high = sum(weights[contig] for contig in order)  # one run holding everything
    while low < high:
        middle = (low + high) // 2
        if _fits(order, weights, middle, buckets):
            high = middle
        else:
            low = middle + 1

    groups: list[list[str]] = [[]]
    load = 0
    for contig in order:
        weight = weights[contig]
        if groups[-1] and load + weight > low:
            groups.append([])
            load = 0
        groups[-1].append(contig)
        load += weight
    return groups


def _first_offset(handle: pysam.AlignmentFile, contig: str, position: int,
                  length: int) -> int | None:
    """Compressed file offset of the first record at or after `position`, or None."""
    for _ in handle.fetch(contig, position, length):
        return handle.tell() >> 16
    return None


def _cuts(handle: pysam.AlignmentFile, contig: str, length: int,
          pieces: int) -> list[int]:
    """Positions that cut `contig` into `pieces` ranges holding similar shares of the file.

    Records are not spread evenly along a chromosome -- a centromere holds
    almost none, a satellite a great many -- so cutting by sequence length
    would hand one worker several times another's work. The index already
    says where the records are: fetching at a position lands on the first
    record there, and the file offset it lands at is how much of the file
    lies before it. Compressed bytes stand in for records, which is close
    enough to balance a pool that hands its pieces out dynamically anyway.

    Returns the interior cut points, increasing, at most ``pieces - 1`` of
    them; fewer when the contig's records sit in fewer probe intervals.
    """
    step = max(PROBE_SPACING, math.ceil(length / MAX_PROBES))
    probes = list(range(0, length, step))
    offsets = [_first_offset(handle, contig, p, length) for p in probes]
    if offsets[0] is None:
        return []
    # A probe past the contig's last record finds nothing: the file holds
    # nothing more for this contig from there on.
    for i in range(1, len(offsets)):
        if offsets[i] is None:
            offsets[i] = offsets[i - 1]
    # The stretch after the last probe is not measured; take it at the
    # density of the stretch before.
    before = offsets[-1] - offsets[-2] if len(offsets) > 1 else 0
    total = offsets[-1] + before * (length - probes[-1]) / step - offsets[0]
    if total <= 0:
        return []

    cuts: list[int] = []
    k = 1
    for probe, offset in zip(probes, offsets):
        if k >= pieces:
            break
        if probe and offset - offsets[0] >= total * k / pieces:
            cuts.append(probe)
            while k < pieces and offset - offsets[0] >= total * k / pieces:
                k += 1
    return cuts


def plan(bam_path: str, processes: int,
         blocks_per_worker: int = BLOCKS_PER_WORKER,
         split_contigs: bool = True) -> list[Region] | None:
    """Partition the file for a pool of ``processes`` workers, or None if it
    cannot be (no index, or one worker).

    Record counts come from the index, so planning costs no I/O over the reads;
    cutting a contig into ranges costs a seek per probe (see :func:`_cuts`).

    More units than workers on purpose: see BLOCKS_PER_WORKER.

    ``split_contigs=False`` keeps every contig whole, for a pass whose state
    across a cut is not rebuilt (see :func:`iter_with_context`).
    """
    if processes <= 1:
        return None
    with pysam.AlignmentFile(bam_path) as handle:
        if not handle.has_index():
            return None
        references = list(handle.header.references)
        lengths = dict(zip(references, handle.header.lengths))
        counts: dict[str, int] = {}
        unplaced = 0
        try:
            for statistic in handle.get_index_statistics():
                counts[statistic.contig] = statistic.mapped + statistic.unmapped
            unplaced = handle.nocoordinate
        except (ValueError, AttributeError):
            counts = {contig: lengths.get(contig, 1) for contig in references}
        return _partition(handle, references, lengths, counts, unplaced,
                          max(1, processes * max(1, blocks_per_worker)), split_contigs)


def plan_chunks(chunks: Sequence[str], records_per_unit: int,
                max_units: int = MAX_UNITS) -> list[Region] | None:
    """Partition a library that is still in coordinate-sorted chunks.

    For the pipeline's range tasks, each of which merges its own range out of
    every chunk: units of about ``records_per_unit`` records, at most
    ``max_units`` of them, however many contigs the reference has -- small
    contigs are grouped into runs, large ones cut into ranges. None when the
    library fits in one unit: the whole library is then one task.

    Record counts are the chunks' index statistics, summed. Where to cut a
    contig is read off the largest chunk alone: the chunks are consecutive
    slices of the FASTQ, so each one is spread over the genome as the library
    is. An unmapped stripe is a block of consecutive chunks (in the order
    given), whose reads with no position follow one another in the merged
    file in that order.
    """
    if not chunks:
        return None
    counts: dict[str, int] = {}
    unplaced = 0
    for chunk in chunks:
        with pysam.AlignmentFile(chunk) as handle:
            if not handle.has_index():
                raise ValueError(f"{chunk} has no index")
            for statistic in handle.get_index_statistics():
                counts[statistic.contig] = (counts.get(statistic.contig, 0)
                                            + statistic.mapped + statistic.unmapped)
            unplaced += handle.nocoordinate
    total = sum(counts.values()) + unplaced
    units = min(max_units, math.ceil(total / max(1, records_per_unit)))
    if units <= 1:
        return None
    probe = max(chunks, key=lambda path: os.path.getsize(path))
    with pysam.AlignmentFile(probe) as handle:
        references = list(handle.header.references)
        lengths = dict(zip(references, handle.header.lengths))
        return _partition(handle, references, lengths, counts, unplaced, units,
                          split_contigs=True, max_stripes=len(chunks))


def _partition(handle: pysam.AlignmentFile, references: Sequence[str],
               lengths: Mapping[str, int], counts: Mapping[str, int], unplaced: int,
               units: int, split_contigs: bool = True,
               max_stripes: int = MAX_UNMAPPED_STRIPES) -> list[Region] | None:
    """``units`` regions over these record counts; ``handle`` locates the cuts."""
    # Split the units between the two kinds of work in proportion to how many
    # records each holds. A fixed split starves whichever side dominates, and
    # which that is depends on the library: a genome-wide reference leaves few
    # reads unmapped, a chromosome subset leaves most.
    populated = {c: n for c, n in counts.items() if n > 0}
    placed = sum(populated.values())
    stripes = 0
    if unplaced:
        share = unplaced / float(unplaced + placed * MAPPED_READ_COST)
        stripes = max(1, min(units, MAX_UNMAPPED_STRIPES, max_stripes, round(units * share)))
    contig_buckets = max(1, units - stripes) if populated else 0

    # Empty contigs are dropped, not distributed: fetching one costs an index
    # lookup and yields nothing. Dropping them keeps the runs contiguous in
    # what remains, which is still monotonic in header order.
    ordered = [contig for contig in references if contig in populated]

    regions: list[Region] = []

    def add_run(run: list[str], buckets: int) -> None:
        for group in blocks(run, populated, buckets):
            regions.append(Region(
                contigs=tuple(group), stripe=None,
                weight=sum(counts[c] for c in group), index=len(regions),
            ))

    if not split_contigs:
        if contig_buckets:
            add_run(ordered, contig_buckets)
    elif contig_buckets:
        # A fair share of the work. A contig holding more is cut into ranges
        # of about this size; the contigs between such contigs are grouped
        # into runs of about this size.
        share = placed / contig_buckets
        run: list[str] = []
        for contig in ordered:
            pieces = math.ceil(populated[contig] / share)
            cuts = _cuts(handle, contig, lengths[contig], pieces) if pieces > 1 else []
            if not cuts:
                run.append(contig)
                continue
            if run:
                add_run(run, math.ceil(sum(populated[c] for c in run) / share))
                run = []
            bounds = [0, *cuts, lengths[contig]]
            weight = populated[contig] // (len(bounds) - 1)
            for start, end in zip(bounds, bounds[1:]):
                regions.append(Region(
                    contigs=(contig,), stripe=None, weight=weight,
                    index=len(regions), span=(start, end),
                ))
        if run:
            add_run(run, math.ceil(sum(populated[c] for c in run) / share))

    for offset in range(stripes):
        regions.append(Region(
            contigs=None, stripe=(offset, stripes),
            weight=unplaced // max(1, stripes),
            index=len(regions),
        ))
    return regions or None


def iter_region(handle: pysam.AlignmentFile, region: Region):
    """Every read belonging to ``region``, and no other.

    Contigs are walked in the order the region lists them, which is header
    order, so a region's records come out coordinate-sorted among themselves.
    """
    if region.contigs is None:
        # A contiguous run of the unplaced reads, so the stripes concatenated
        # in order are the file's own order whatever their number. The last
        # stripe takes whatever is left, should the index undercount.
        offset, count = region.stripe
        total = handle.nocoordinate
        start = total * offset // count
        end = total * (offset + 1) // count if offset + 1 < count else None
        for position, read in enumerate(handle.fetch("*")):
            if end is not None and position >= end:
                break
            if position >= start:
                yield read
    elif region.span is not None:
        start, end = region.span
        # The fetch also returns reads that began before the range and reach
        # into it; those are the previous range's.
        for read in handle.fetch(region.contigs[0], start, end):
            if read.reference_start >= start:
                yield read
    else:
        for contig in region.contigs:
            yield from handle.fetch(contig)


def iter_with_context(handle: pysam.AlignmentFile, region: Region,
                      before: int, after: int) -> Iterator[tuple[pysam.AlignedSegment, bool]]:
    """The region's reads with the reads around them, each marked as the region's own or not.

    For a pass that carries state from one read to the next. A range starts
    with that state empty where the serial pass would have built it up, so
    the reads starting up to ``before`` bases ahead of the range are read
    first to rebuild it, and the reads starting up to ``after`` bases past
    its end are read to settle the range's last reads as the serial pass
    would. Only the reads marked True are the region's. Whole contigs and
    unmapped stripes have no neighbours to read: every read is the region's.
    """
    if region.span is None:
        for read in iter_region(handle, region):
            yield read, True
        return
    contig = region.contigs[0]
    start, end = region.span
    first = max(0, start - before)
    last = end + after
    for read in handle.fetch(contig, first):
        position = read.reference_start
        if position < first:
            continue
        if position >= last:
            return
        yield read, start <= position < end


def iter_stream_with_context(stream, region: Region | None, before: int,
                             after: int) -> Iterator[tuple[pysam.AlignedSegment, bool]]:
    """:func:`iter_with_context` over a stream that holds only the region.

    For a range task, whose input is a merge of exactly the region and its
    margins (see :func:`range_window`) rather than an indexed file to seek in.
    The merge returns every read overlapping the window, so the reads that
    start before it are skipped here as :func:`iter_with_context` skips them;
    none start after it. Whole contigs and stripes are all the region's own.
    """
    if region is None or region.span is None:
        for read in stream:
            yield read, True
        return
    start, end = region.span
    first = max(0, start - before)
    last = end + after
    for read in stream:
        position = read.reference_start
        if position < first or position >= last:
            continue
        yield read, start <= position < end


def range_window(region: Region, lengths: Mapping[str, int], before: int,
                 after: int) -> list[tuple[str, int, int]]:
    """BED intervals (0-based, half-open) a range task merges out of the chunks.

    Whole contigs for a run, the range and its margins for a range of one
    contig, clipped to the contig. Not for an unmapped stripe.
    """
    if region.contigs is None:
        raise ValueError("an unmapped stripe has no window")
    if region.span is None:
        return [(contig, 0, lengths[contig]) for contig in region.contigs]
    contig = region.contigs[0]
    start, end = region.span
    return [(contig, max(0, start - before), min(lengths[contig], end + after))]
