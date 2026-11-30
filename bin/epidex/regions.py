"""Split a coordinate-sorted BAM into independently processable regions.

Three passes over a merged BAM are single Python loops over every record --
tagging, read statistics, and the epitope split -- and all three are bounded by
that loop rather than by I/O. Handing them ``--threads`` only ever bought BAM
(de)compression: measured 1.2 cores of 2 for readstats and 2.7 of 4 for the
epitope split.

The partition here is exact. Every record is reachable either through a contig
fetch or through the unplaced-unmapped bucket, and no record through both, so
a per-region result summed or concatenated equals the serial one rather than
approximating it.

Regions are CONTIGUOUS RUNS OF THE HEADER, and that is load-bearing rather
than incidental. Two passes write one output shard per region and concatenate
the shards, which only reproduces a coordinate-sorted file if the shards can be
put in header order -- so a region must not interleave with another. One
shard per *contig* instead would be fine for 194 contigs and fatal for the
27,157 of the axolotl assembly.

The cost is load balance, and it is paid where it is cheapest. LPT exists
because contigs differ by orders of magnitude, so the cut points are chosen by
cumulative record count and not by contig count: the blocks hold roughly equal
work whether the reference has 24 chromosomes or 27k scaffolds.

What neither scheme can fix: the largest contig is one region and cannot be
divided, so speedup is capped by chromosome 1 no matter how many workers there
are. A contiguous partition is only worse than LPT when some *other* contig
would have had to share a worker with it, which the optimal cut avoids
wherever the header allows.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass

import pysam

#: Unplaced unmapped reads are cheap per record compared with a mapped one, so
#: the split between contig workers and unmapped stripes is weighted, not even.
MAPPED_READ_COST = 1.55

#: Striping the unmapped bucket further stops paying off: every stripe reads
#: the whole bucket and discards the records that are not its own.
MAX_UNMAPPED_STRIPES = 8

#: Blocks per worker. Contiguous runs cannot balance as well as a
#: longest-processing-time-first selection, and the unmapped bucket (under 1%
#: of records) would otherwise occupy a whole worker. Four blocks per worker
#: fixes both: a late straggler has a quarter of the work, and the unmapped
#: stripe a quarter of a worker. The pool hands blocks out dynamically, longest
#: first, so this is LPT scheduling over contiguous pieces. The shard count
#: stays O(workers).
BLOCKS_PER_WORKER = 4


@dataclass(frozen=True)
class Region:
    """One unit of work: some contigs, or one stripe of the unmapped reads."""

    contigs: tuple[str, ...] | None
    stripe: tuple[int, int] | None      # (offset, count)
    weight: int
    #: Position in the concatenation order. Contig blocks come first, in header
    #: order; unplaced reads sort after every contig, so their stripes take
    #: indices past the last block. A consumer that names its shard by this
    #: number gets a coordinate-sorted file back by sorting the names.
    index: int = 0

    @property
    def label(self) -> str:
        if self.contigs is None:
            return f"unmapped stripe {self.stripe[0] + 1}/{self.stripe[1]}"
        if len(self.contigs) == 1:
            return self.contigs[0]
        return f"{len(self.contigs)} contigs, {self.contigs[0]}..{self.contigs[-1]}"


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


def plan(bam_path: str, processes: int,
         blocks_per_worker: int = BLOCKS_PER_WORKER) -> list[Region] | None:
    """Partition the file, or None if it cannot be (no index).

    Record counts come from the index, so planning costs no I/O over the reads.

    More units than workers on purpose: see BLOCKS_PER_WORKER.
    """
    if processes <= 1:
        return None
    units = max(1, processes * max(1, blocks_per_worker))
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

    # Split the workers between the two kinds of work in proportion to how many
    # records each holds. A fixed split starves whichever side dominates, and
    # which that is depends on the library: a genome-wide reference leaves few
    # reads unmapped, a chromosome subset leaves most.
    populated = {c: n for c, n in counts.items() if n > 0}
    placed = sum(populated.values())
    stripes = 0
    if unplaced:
        share = unplaced / float(unplaced + placed * MAPPED_READ_COST)
        stripes = max(1, min(units, MAX_UNMAPPED_STRIPES, round(units * share)))
    contig_buckets = max(1, units - stripes) if populated else 0

    # Empty contigs are dropped, not distributed: fetching one costs an index
    # lookup and yields nothing. Dropping them keeps the runs contiguous in
    # what remains, which is still monotonic in header order.
    ordered = [contig for contig in references if contig in populated]

    regions: list[Region] = []
    for group in (blocks(ordered, populated, contig_buckets) if contig_buckets else []):
        regions.append(Region(
            contigs=tuple(group), stripe=None,
            weight=sum(counts[c] for c in group),
            index=len(regions),
        ))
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
        offset, count = region.stripe
        for position, read in enumerate(handle.fetch("*")):
            if position % count == offset:
                yield read
    else:
        for contig in region.contigs:
            yield from handle.fetch(contig)
