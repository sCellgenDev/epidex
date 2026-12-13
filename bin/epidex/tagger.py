"""Assign cut sites, epitopes and read groups to MAbID alignments.

Reads arrive carrying the barcode tags written by ``epidex-bamtags``
(BC, OK, and RX/R0 for cDNA). This adds the sample, cell, library and
modality tags and the biological
interpretation: which epitope the fragment reports, which cut site it came
from, whether it passes QC, and whether it is a PCR duplicate.

Tags written
------------
``ep`` epitope pair, ``_``-joined  ``sm`` sample         ``we`` well
``RZ`` matched motif               ``oD`` distance to cut site
``DS`` cut position               ``cM`` count this mate
``ri`` duplicate rank              ``RR`` rejection reason

``DS`` is written whenever a cut site was predicted, accepted or not; a
rejected one is qcfail with an ``RR`` (:func:`epidex.cut_sites.has_cut_site`).

Paired-end runs additionally carry the mate tags from :mod:`epidex.pairs`
(``mc``, ``mD``, ``mT``, ``fL``). ``cM`` then marks exactly one mate per
fragment as the one that counts, so matrices are not doubled. ``mR``/``mQ``, if
present, were written upstream by ``epidex-cisrescue``; this stage only
reads them, to let a rescued read past the MAPQ threshold and to count it.

Two stages
----------
Only one half of this work needs the library assembled. A cut site is a
property of one read against the reference, and so are the epitope, the sample
and every QC verdict: those are computed per chunk, in the same pipe that
aligns and sorts it, across as many chunks as the cluster will run at once
(:func:`tag_chunk`). Duplicate ranking is the half that genuinely needs every
chunk in one coordinate-sorted stream, and it runs alone afterwards over the
merged file (:func:`dedup_bam`), where it is contig-parallel.

Splitting them costs one thing: a chunk's reads are spread over the whole
genome, so the chunk stage cannot scan only the contigs it needs. The cut-site
index is therefore built once per reference by ``epidex-cutsites`` and
cached beside it, and every chunk loads the array instead of rescanning the
FASTA.

:func:`tag_bam` still does both halves in one pass. It is what a local run or
a test uses, and it is the reference the split stages are checked against.
"""

from __future__ import annotations

import argparse
import heapq
import multiprocessing
import os
import sys
import time
from collections import Counter, defaultdict, deque
from collections.abc import Sequence
from dataclasses import dataclass, field

import pysam
import yaml

from .config import AdapterConfig, FragmentTags
from .core import (
    naming_style,
    EPITOPE_PAIR_DELIMITER,
    NO_TARGET,
    RNA_LABEL,
    TAG_DELIMITER,
    TAG_MISSING_VALUE,
)
from .core import (distribution_statistics, kit_record_from_header, sample_for_genome,
                   with_kit_record)
from .cut_sites import (
    CutSiteAssigner,
    CutSiteCache,
    CutSiteIndex,
    best_prediction,
    digest_summary,
)
from .fragments import fragment_interval
from .genes import GeneIndex, parse_genes
from .pairs import (
    DEFAULT_MAX_FRAGMENT_LENGTH,
    RESCUE_TAG,
    counts_for_fragment,
    name_groups,
    write_mate_tags,
)
from .regions import Region, iter_with_context, plan

DEFAULT_MOTIFS = ("TGCA", "AGCT")      # HpyCH4V, AluI
DEDUP_WINDOW = 10_000
#: Reads ranked ahead of a contig range, so the range starts with the state
#: the serial pass would have reached there. Every piece of that state is local:
#: a key carries a position and its members start within a fragment (under
#: DEDUP_WINDOW) of it, pending mates expire after DEDUP_WINDOW and cut ends
#: after twice that. Five windows is a margin over all of them, and costs
#: 0.2% extra reading on a 30 Mb range.
RANGE_CONTEXT_BEFORE = 5 * DEDUP_WINDOW
#: Reads ranked past a contig range's end, so its last reads are settled by
#: the same later reads that settle them in the serial pass: a first mate's
#: partner arrives within DEDUP_WINDOW, a single is decided SINGLE_LOOKAHEAD on.
RANGE_CONTEXT_AFTER = 3 * DEDUP_WINDOW
#: Bases past a single read's cut before it is settled: by then every aligned
#: mate that could end at the same cut has arrived. The cut-site window reaches
#: 10 bases upstream and genomic soft clip is added back, so 200 is generous.
SINGLE_LOOKAHEAD = 200
#: Most records held back at once. A fragment's span is normally a few hundred
#: reads deep; this only bounds a pileup, whose oldest read is then settled
#: early on what has been seen.
MAX_HELD = 1_000_000

#: Barcodes seen before are not re-interpreted. A plate has thousands of
#: distinct barcodes against hundreds of millions of reads, so the table is
#: small -- but a corrupt or mis-configured BC field is unbounded, and an
#: unbounded cache is a memory leak with a polite name.
MAX_BARCODE_CACHE = 500_000


class DedupWindow:
    """Rank duplicates in a coordinate-sorted stream, without holding reads.

    Reads sharing a key are duplicates, and a read's rank is simply how many of
    its group came before it. The stream is sorted, so that number is known the
    moment the read arrives: nothing has to be buffered and released later, and
    the output keeps the input's order.

    What the window is still for is the key table. A group whose last member is
    further behind than ``width`` can never gain another, so its entry is
    dropped -- which is what bounds memory on a genome-sized file.
    """

    def __init__(self, width: int = DEDUP_WINDOW):
        if width < 1:
            raise ValueError("the duplicate window must be at least one base "
                             "wide; a read is otherwise expired on arrival")
        self.width = width
        #: key -> [members so far, position of the most recent member]
        self.groups: dict[tuple, list[int]] = {}
        #: (position, key) in arrival order, so expiry is a walk from the front
        #: rather than a scan of the table. At 264M read pairs a 10 kb window
        #: spans about 1,200 reads, so neither is large -- but scanning would
        #: cost a pass over the table on every sweep, and rebuilding it would
        #: hold a second copy while it did.
        self.arrivals: deque[tuple[int, tuple]] = deque()
        #: Reference id of the contig being ranked (the id, not the name:
        #: the name is a new string on every read).
        self.contig: int | None = None

    def add(self, read: pysam.AlignedSegment, key: tuple) -> None:
        """Stamp ``ri`` and the duplicate flag on `read`."""
        if read.reference_id != self.contig:
            self.reset()
            self.contig = read.reference_id
        stamp_rank(read, self.rank(read.reference_start, key))

    def reset(self) -> None:
        self.groups.clear()
        self.arrivals.clear()

    def rank(self, start: int, key: tuple) -> int:
        """Count one more member of `key`'s group, seen at `start`; its rank."""
        groups = self.groups
        entry = groups.get(key)
        if entry is None:
            groups[key] = [1, start]
            rank = 0
        else:
            rank = entry[0]
            entry[0] = rank + 1
            entry[1] = start

        arrivals = self.arrivals
        arrivals.append((start, key))
        cutoff = start - self.width
        while arrivals[0][0] <= cutoff:
            _, stale = arrivals.popleft()
            # A key that gained a member since this arrival stays: its own,
            # later arrival will retire it.
            found = groups.get(stale)
            if found is not None and found[1] <= cutoff:
                del groups[stale]
        return rank


def stamp_rank(read: pysam.AlignedSegment, rank: int) -> None:
    read.set_tag("ri", rank, value_type="i")
    if rank:
        read.is_duplicate = True


class MoleculeDedup:
    """Rank gDNA duplicates per molecule, holding reads back only as long as that takes.

    Both ends of a fragment carry a DPM and the cell's barcode chain, so after
    PCR either strand can be read as R1, and the copies of one molecule differ
    in more than position: the DPMs swap places between R1 and R2, the mates'
    alignments start a few bases apart, or one copy's mate does not align.
    A per-read key keeps them all apart. So:

    * **Measured pairs** (both mates aligned, a fragment length): key
      (forward end, reverse end, ``CB``, unordered DPM pair, haplotype). An end
      is the mate's cut position (``DS``), which is snapped to the
      restriction site and so agrees between copies whose mates start a few
      bases apart; a mate with no cut position contributes its aligned 5' end.
      The pair is also ranked on its outer span (:func:`fragment_interval`)
      with the same molecule, and is a duplicate when either key was seen.
      Both mates are needed, so the first is held until its partner arrives --
      at most a fragment length on -- and both then get the fragment's rank.
    * **Singles** (paired, mate unaligned): one end is known. A single is a
      duplicate when an aligned mate of a measured pair, in the same cell with
      the same DPMs, has a cut at the same position on the same strand, or when
      an earlier single does. It is decided ``SINGLE_LOOKAHEAD`` bases past its
      cut, by when every such mate has arrived. A full pair is kept over a
      single, never the other way round: the pair also has a fragment length.
    * **Everything else** -- secondary and supplementary records, unpaired
      reads, pairs over the length limit or on two contigs, reads without a
      ``CB`` (bulk) -- keeps the per-read :func:`dedup_key`, decided on arrival.

    A pileup deeper than ``max_held`` reads (satellites) settles its oldest
    first mates before their partners arrive, on the span key alone; the
    partner takes that rank. Only reads with a cut position, or whose partner
    has one, are ranked. Reads leave in arrival order -- the queue releases
    from its head only -- so the output stays coordinate-sorted and no sort
    follows.

    See the documentation's Outputs page (website/docs/outputs.md) for what
    this keeps against the per-read key.
    """

    def __init__(self, width: int = DEDUP_WINDOW, max_held: int = MAX_HELD):
        self.window = DedupWindow(width)
        self.width = width
        self.max_held = max_held
        #: [read, decided, molecule] in arrival order; the molecule is filled in
        #: the first time it is needed (see _molecule)
        self.queue: deque[list] = deque()
        #: query name -> (entry, cut position, arrival) of a first mate
        self.pending: dict[str, tuple[list, int | None, int]] = {}
        self.pending_order: deque[tuple[int, str]] = deque()
        #: query name -> span rank (None if the first mate had no cut
        #: position) of a first mate settled before its partner arrived
        self.early: dict[str, int | None] = {}
        self.early_order: deque[tuple[int, str]] = deque()
        #: (decide at, sequence, entry, end key) of singles, soonest first
        self.singles: list[tuple[int, int, list, tuple]] = []
        self.sequence = 0
        #: end key -> [aligned mates seen, position last seen]
        self.ends: dict[tuple, list[int]] = {}
        self.end_order: deque[tuple[int, tuple]] = deque()
        #: ep value -> its DPMs in either order; a run has a few dozen
        self.dpm_pairs: dict[str, tuple] = {}
        #: Reference id of the contig being ranked (the id, not the name:
        #: the name is a new string on every read).
        self.contig: int | None = None

    def push(self, read: pysam.AlignedSegment, position: int | None) -> list:
        """Take `read` (its cut position, or None) and return the reads now settled."""
        contig = read.reference_id
        if contig != self.contig:
            self._settle_all()
            self.window.reset()
            self.ends.clear()
            self.end_order.clear()
            self.early.clear()
            self.early_order.clear()
            self.contig = contig

        start = read.reference_start
        entry = [read, False, None]
        self.queue.append(entry)
        cell = None
        if not (read.is_unmapped or read.is_secondary or read.is_supplementary
                or not read.is_paired):
            cell = _tag(read, "CB")
        if cell is None:
            self._per_read(entry, position, start)
        elif read.mate_is_unmapped:
            if position is None:
                entry[1] = True
            else:
                self.sequence += 1
                heapq.heappush(self.singles, (
                    position + SINGLE_LOOKAHEAD, self.sequence, entry,
                    (position, read.is_reverse, self._molecule(entry, cell)),
                ))
        else:
            name = read.query_name
            first = self.pending.pop(name, None)
            length = int(_tag(read, "fL", 0))
            if first is not None:
                self._settle_pair(first[0], first[1], entry, position, start)
            elif name in self.early:
                self._join_early(entry, position, start)
            elif 0 < length < self.width:
                self.pending[name] = (entry, position, start)
                self.pending_order.append((start, name))
            else:
                self._per_read(entry, position, start)
            if (first is not None or length) and position is not None \
                    and not read.is_qcfail:
                self._register_end((position, read.is_reverse, self._molecule(entry, cell)), start)

        self._expire(start)
        return self._release()

    def flush(self) -> list:
        """Settle and return everything still held."""
        self._settle_all()
        return self._release()

    def _per_read(self, entry: list, position: int | None, start: int) -> None:
        if position is not None:
            stamp_rank(entry[0], self.window.rank(start, dedup_key(entry[0], position)))
        entry[1] = True

    def _settle_pair(self, first: list, first_position, second: list,
                     second_position, start: int) -> None:
        a, b = first[0], second[0]
        if first_position is not None or second_position is not None:
            end_a = first_position if first_position is not None else five_prime_end(a)
            end_b = second_position if second_position is not None else five_prime_end(b)
            if a.is_reverse != b.is_reverse:
                forward, reverse = (end_b, end_a) if a.is_reverse else (end_a, end_b)
            else:
                forward, reverse = sorted((end_a, end_b))
            molecule = self._molecule(first)
            rank = self.window.rank(start, ("pair", forward, reverse, molecule))
            # Cut sites are estimates: a base more clipped can move one to the
            # next motif, and a mate without one stands in its aligned end. The
            # span the store writes is exact. Copies alike in either are one.
            rank = max(rank, self._span_rank(first, start))
            stamp_rank(a, rank)
            stamp_rank(b, rank)
        first[1] = second[1] = True

    def _join_early(self, entry: list, position: int | None, start: int) -> None:
        """The partner of a first mate settled early takes the fragment's rank."""
        rank = self.early.pop(entry[0].query_name)
        if rank is not None:
            stamp_rank(entry[0], rank)
            entry[1] = True
        elif position is not None and fragment_interval(entry[0]) is not None:
            stamp_rank(entry[0], self._span_rank(entry, start))
            entry[1] = True
        else:
            self._per_read(entry, position, start)

    def _span_rank(self, entry: list, start: int) -> int:
        return self.window.rank(
            start, ("span", *fragment_interval(entry[0]), self._molecule(entry)))

    def _molecule(self, entry: list, cell=None) -> tuple:
        """Cell, the two ends' epitopes in either order, and haplotype.

        Worked out once per read and kept on its queue entry: a pair's first
        mate is asked for it up to three times (its end, the pair key, the
        span key), and each time cost three tag scans.
        """
        molecule = entry[2]
        if molecule is None:
            read = entry[0]
            ep = _tag(read, "ep")
            ep = "" if ep is None else str(ep)
            pair = self.dpm_pairs.get(ep)
            if pair is None:
                pair = self.dpm_pairs[ep] = tuple(sorted(ep.split(EPITOPE_PAIR_DELIMITER))) if ep else ()
            if cell is None:
                cell = read.get_tag("CB")
            molecule = entry[2] = (str(cell), pair,
                                   read.get_tag("HP") if read.has_tag("HP") else None)
        return molecule

    def _settle_single(self, entry: list, key: tuple, start: int) -> None:
        found = self.ends.get(key)
        rank = (found[0] if found else 0) + self.window.rank(start, ("single", *key))
        stamp_rank(entry[0], rank)
        entry[1] = True

    def _register_end(self, key: tuple, start: int) -> None:
        found = self.ends.get(key)
        if found is None:
            self.ends[key] = [1, start]
        else:
            found[0] += 1
            found[1] = start
        self.end_order.append((start, key))

    def _expire(self, start: int) -> None:
        cutoff = start - self.width
        # A first mate whose partner never came (its partner sits off this
        # contig's stream, say) is ranked on its own.
        while self.pending_order and self.pending_order[0][0] <= cutoff:
            name = self.pending_order.popleft()[1]
            first = self.pending.pop(name, None)
            if first is not None:
                self._per_read(first[0], first[1], first[2])
        while self.singles and self.singles[0][0] < start:
            _, _, entry, key = heapq.heappop(self.singles)
            self._settle_single(entry, key, start)
        # Singles look ends up within SINGLE_LOOKAHEAD plus a read length of
        # where they were registered; twice the window is ample.
        while self.end_order and self.end_order[0][0] <= cutoff - self.width:
            seen, key = self.end_order.popleft()
            found = self.ends.get(key)
            if found is not None and found[1] == seen:
                del self.ends[key]
        while self.early_order and self.early_order[0][0] <= cutoff:
            self.early.pop(self.early_order.popleft()[1], None)
        # A pileup deeper than max_held: settle the oldest read early.
        if len(self.queue) > self.max_held and not self.queue[0][1]:
            self._settle_early(self.queue[0], start)

    def _settle_early(self, entry: list, start: int) -> None:
        read = entry[0]
        first = self.pending.get(read.query_name)
        if first is not None and first[0] is entry:
            # The partner's cut is not known yet, but the span is: the first
            # mate carries its partner's start and the fragment length. Rank
            # on that alone and leave the rank for the partner to take, so
            # copies in a pileup still collapse.
            del self.pending[read.query_name]
            rank = None
            if first[1] is not None:
                rank = self._span_rank(entry, start)
                stamp_rank(read, rank)
            entry[1] = True
            self.early[read.query_name] = rank
            self.early_order.append((start, read.query_name))
            return
        for i, (_, _, held, key) in enumerate(self.singles):
            if held is entry:
                self.singles.pop(i)
                heapq.heapify(self.singles)
                self._settle_single(entry, key, start)
                return

    def _settle_all(self) -> None:
        start = self.queue[-1][0].reference_start if self.queue else 0
        for first in self.pending.values():
            self._per_read(first[0], first[1], first[2])
        self.pending.clear()
        self.pending_order.clear()
        for _, _, entry, key in sorted(self.singles):
            self._settle_single(entry, key, start)
        self.singles.clear()

    def _release(self) -> list:
        out, queue = [], self.queue
        while queue and queue[0][1]:
            out.append(queue.popleft()[0])
        return out


def five_prime_end(read: pysam.AlignedSegment) -> int:
    """Where a read's cut position would be if it sat exactly on a site."""
    return read.reference_end if read.is_reverse else read.reference_start


def epitope_label(pair: tuple[str | None, str | None], modality: str) -> str:
    """The ``ep`` value for a fragment: its two ligations, in order.

    Always two fields, DPM1 first, so the tag says what each ligation reported
    rather than which epitopes were involved: ``H3K27ac_H3K27ac`` is a fragment
    whose two DPMs agree, ``H3K9me3_H3K27me3`` one whose DPMs differ,
    ``H3K4me3_None`` one where only the first DPM resolved, and ``None_None``
    one where neither did. A set of targets could not tell the first two apart.

    cDNA carries no DPM and so no ligation pair -- not a failure, the assay has
    none -- so it keeps a label of its own, which is what names its file, its
    loom layer and its h5mu modality downstream.
    """
    first, second = pair
    if first is None and second is None and modality == "cDNA":
        return RNA_LABEL
    return f"{first or NO_TARGET}{EPITOPE_PAIR_DELIMITER}{second or NO_TARGET}"


def fragment_from_barcode(barcode: str, config: AdapterConfig) -> FragmentTags:
    """Rebuild the barcode assignment from the BC tag written upstream."""
    barcodes = barcode.split(TAG_DELIMITER) if barcode else []
    slots = {}
    for slot, value in zip(config.barcode_layout, barcodes):
        slots[slot] = None if value == TAG_MISSING_VALUE else value
    return FragmentTags(slots=slots, config=config)


def fragment_from_read(read: pysam.AlignedSegment, config: AdapterConfig) -> FragmentTags:
    """The barcode assignment for one read."""
    return fragment_from_barcode(
        str(read.get_tag("BC")) if read.has_tag("BC") else "", config
    )


@dataclass(frozen=True)
class Interpretation:
    """What one barcode string means, independent of any read carrying it."""

    epitope: str
    sample: str | None
    well: str | None
    has_cell_barcode: bool
    #: The CB value (library|sample|cell barcode); None outside single cell.
    cell: str | None = None
    #: Adapter length at each mate's 5' end for a read carrying this barcode.
    #: It belongs here because it is a property of the barcode, not of the
    #: alignment: the Round 3 (TAG3) tags come in four lengths, so two reads
    #: of the same library can have stacks three bases apart.
    clip: dict[str, int] = field(default_factory=dict)


class BarcodeCache:
    """Memoised barcode interpretation.

    Splitting a BC string, mapping its slots through the adapter layout and
    formatting an epitope label was, measured on a two-genome single-cell library, the single most
    expensive thing done per read -- and every read carrying the same barcode
    got the same answer. The cache turns it into a dict lookup.
    """

    __slots__ = ("config", "sample_default", "override", "offset", "genome", "library", "_entries")

    def __init__(self, config: AdapterConfig, sample_default: str | None,
                 override: dict[str, int] | None = None,
                 offset: dict[str, int] | None = None,
                 genome: str | None = None,
                 library: str | None = None):
        self.config = config
        self.sample_default = sample_default
        self.genome = genome
        self.library = library
        #: An explicit --adapter-clip-length, which wins over the derivation.
        self.override = override
        #: Bases per mate that the layout does not describe, measured from the
        #: library by measure_clip_offsets and added to each read's own block.
        self.offset = offset or {}
        self._entries: dict[tuple[str, str], Interpretation] = {}

    def get(self, barcode: str, modality: str) -> Interpretation:
        key = (barcode, modality)
        found = self._entries.get(key)
        if found is not None:
            return found

        fragment = fragment_from_barcode(barcode, self.config)
        # A single-cell plate names the sample in the barcode ("Well to
        # sample"), and a well without one is "."; bulk has no plate, so the
        # name comes from the workbook's Sample field, passed in as
        # sample_default.
        #
        # Taken from configuration rather than from a tag: the read name
        # carries only the barcode, and this keeps the tagger independent
        # of whether an upstream tool preserved a tag -- samtools does strip
        # some from unmapped records, which is what the reserved name SM hit.
        sample = fragment.sample(self.sample_default)
        # A barnyard well names one sample per genome; this chunk holds one.
        sample = sample_for_genome(sample, fragment.meta_value("GENOME"), self.genome)
        entry = Interpretation(
            epitope=epitope_label(fragment.target_pair(), modality),
            sample=sample,
            well=fragment.meta_value("WELL"),
            has_cell_barcode=fragment.has_cell_barcode,
            # Only a single-cell library has cells; bulk multiplexes with
            # Round 3 tags, which are library complexity and stay in BC.
            cell=(fragment.cell_identifier(self.library, sample)
                  if self.config.is_single_cell else None),
            clip=dict(self.override) if self.override else {
                mate: self.config.adapter_prefix_length(mate, fragment.slots)
                      + self.offset.get(mate, 0)
                for mate in ("R1", "R2")
            },
        )
        if len(self._entries) < MAX_BARCODE_CACHE:
            self._entries[key] = entry
        return entry


def demux_rejection_reason(has_cell_barcode: bool, has_umi: bool, read_has_umi: bool) -> str:
    """Why this read failed demultiplexing, as an ``RR`` value.

    A cDNA read can fail because its barcodes did not resolve, or because they resolved perfectly
    and no UMI was found between the flanks. The second is not a
    demultiplexing fault: on a single-cell cDNA library it is 44.7% of reads, and 65.2%
    of those reads carry the gDNA LIGTAG exactly where the UMI cassette
    belongs -- gDNA molecules carried over into the cDNA pull-down, not cDNA
    that lost a UMI.

    Both stay out of every count matrix either way. Separating them is what
    makes the carry-over rate readable per library instead of hidden inside
    the barcode failures.
    """
    carried_over = has_umi and has_cell_barcode and not read_has_umi
    return "umi_missing" if carried_over else "barcode_incomplete"


def demultiplexed(read: pysam.AlignedSegment) -> bool:
    """Whether the demultiplexer resolved this read's barcodes completely."""
    return _tag(read, "OK") == 1


def _tag(read: pysam.AlignedSegment, name: str, default=None):
    """A tag's value, or `default` when the read does not carry it.

    One scan of the record. ``has_tag`` followed by ``get_tag`` is two, and
    these lookups were a quarter of the duplicate ranking's time. For a tag
    most reads carry; one most reads lack is cheaper to test with has_tag,
    which does not raise.
    """
    try:
        return read.get_tag(name)
    except KeyError:
        return default


class ReadStatistics:
    """Per-library counts of what happened to each read.

    The counter keys are formatted strings, and building four of them per read
    costs more than the counting does. They depend only on the library,
    modality and epitope the read carries, of which there are a handful in a
    run, so they are built once per combination and looked up after that.
    """

    __slots__ = ("counts", "_labels")

    def __init__(self):
        self.counts: dict[str, Counter] = defaultdict(Counter)
        self._labels: dict[tuple[str, str, str], tuple] = {}

    def _labels_for(self, library: str, modality: str, epitope: str) -> tuple:
        cache_key = (library, modality, epitope)
        found = self._labels.get(cache_key)
        if found is None:
            stem = f"reads>{epitope}"
            found = (
                self.counts[f"{library}_{modality}"],
                f"{stem}>unmapped",
                f"{stem}>mapped",
                f"{stem}>mapped>duplicate",
                f"{stem}>mapped>pass",
                f"{stem}>mapped>qcfail>",
            )
            self._labels[cache_key] = found
        return found

    def add(self, read: pysam.AlignedSegment, demux_failed: bool) -> None:
        counter, unmapped, mapped, duplicate, passed, qcfail = self._labels_for(
            str(_tag(read, "LB", "unknown")),
            str(_tag(read, "dt", "unknown")),
            str(_tag(read, "ep", "unknown_epitope")),
        )

        counter["reads"] += 1
        if read.is_unmapped:
            counter[unmapped] += 1
        else:
            counter[mapped] += 1
            if read.is_qcfail:
                counter[f"{qcfail}{_tag(read, 'RR', 'unknown')}"] += 1
            elif read.is_duplicate:
                counter[duplicate] += 1
            else:
                counter[passed] += 1
        # In paired-end mode every fragment contributes two records, so a
        # separate fragment count is needed for anything that should not be
        # doubled.
        if _tag(read, "cM") == 1:
            counter["fragments"] += 1
        topology = _tag(read, "mT") if read.is_paired else None
        if topology is not None:
            counter[f"pairs>{topology}"] += 1
            # A subset of pairs>cis, not a fourth topology: these are the
            # pairs the aligner called trans and a score tie overturned.
            if read.has_tag(RESCUE_TAG):
                counter[f"pairs>cis>rescued>{read.get_tag(RESCUE_TAG)}"] += 1
        if demux_failed:
            counter["reads>not_demultiplexed"] += 1


@dataclass
class TagOptions:
    """Everything the per-read logic needs, in a form that survives pickling.

    Worker processes are spawned rather than forked on macOS, so anything they
    need has to cross a pickle boundary. Paths and primitives do; the cut-site
    index and the gene index are rebuilt inside each worker instead, from the
    subset of the reference that worker is responsible for.
    """

    config: AdapterConfig
    fasta: str
    motifs: tuple[str, ...]
    min_mapping_quality: int
    upstream: int
    downstream: int
    #: An explicit adapter clip per mate, or None to derive it per read from
    #: the barcodes that read carries -- which is the better answer, because a
    #: mate's 5' block is only one length if every barcode in it is.
    clip_by_mate: dict[str, int] | None
    single_end_mate: str
    deduplicate: bool
    transcriptomic: bool
    max_fragment_length: int
    #: Sample name for fragments whose barcode carries no SAMPLE attribute,
    #: i.e. bulk. Configured rather than read off the record, because the SM
    #: tag it would otherwise come from does not survive every tool.
    sample_default: str | None = None
    #: Prebuilt cut-site cache, when one was given. Without it the FASTA is
    #: rescanned, which is correct but costs ~2 minutes per 3 Gbp per worker.
    cut_sites: str | None = None
    #: Let a read that epidex-cisrescue placed by the pair constraint past
    #: the MAPQ threshold. Off unless the rescue stage ran: without it no read
    #: carries mR and the setting does nothing either way.
    rescue_passes_mapq: bool = False
    #: In paired-end mode, fail a fragment when either aligned mate has no
    #: restriction site at its 5' end, not only when the counted one does.
    #: Needs name-grouped input, so it is applied by the chunk stage.
    require_mate_cut_site: bool = False
    #: Bases per mate the layout does not describe, added to each read's own
    #: adapter block; measured from the library (measure_clip_offsets).
    clip_offset: dict[str, int] | None = None
    #: The reference this chunk was aligned to. Picks the sample of a barnyard
    #: well, whose SAMPLE attribute lists one sample per genome.
    genome: str | None = None
    #: LB and the first field of CB: the experiment, as the demultiplexer was
    #: told (--library). With it the tagger writes LB, CB and dt itself.
    library: str | None = None
    modality: str | None = None


class ReadTagger:
    """The per-read logic, independent of how reads are being fed to it.

    One instance handles one stream of reads. The chunk stage uses a single
    instance over one aligned chunk; the whole-file path uses one per worker
    over one group of contigs. Both get identical results because nothing here
    depends on what else is in the stream. Duplicate ranking, which does, is
    :class:`DedupPass`'s, run after this in either stage.
    """

    def __init__(self, options: TagOptions, assigners: list, gene_index=None,
                 collect_statistics: bool = True):
        self.options = options
        self.assigners = assigners
        self.gene_index = gene_index
        self.barcodes = BarcodeCache(
            options.config, options.sample_default, options.clip_by_mate,
            options.clip_offset, options.genome, options.library,
        )
        self.collect_statistics = collect_statistics
        self.statistics = ReadStatistics()
        self.fragment_lengths: Counter[int] = Counter()

    def _emit(self, read: pysam.AlignedSegment, demux_failed: bool):
        if self.collect_statistics:
            self.statistics.add(read, demux_failed)
        return read

    def process(self, read: pysam.AlignedSegment) -> pysam.AlignedSegment:
        """Tag one read and return it."""
        options = self.options
        config = options.config
        demux_ok = demultiplexed(read)

        # Mate topology is recorded for every pair regardless of how the
        # aligner flagged it: a religated (trans) pair is real 3D signal.
        if read.is_paired:
            write_mate_tags(read, options.max_fragment_length)
        counted = counts_for_fragment(read)

        # The library and modality come from the run; a read named in the
        # format before 0.2.1 carries them as tags as well, which agree.
        modality = options.modality or (str(read.get_tag("dt")) if read.has_tag("dt") else "unknown")
        if options.library:
            read.set_tag("LB", options.library, value_type="Z")
        if options.modality:
            read.set_tag("dt", options.modality, value_type="Z")
        barcode = str(read.get_tag("BC")) if read.has_tag("BC") else ""
        # cDNA fragments carry no DPM and therefore no TARGET; label them by
        # modality so split filenames stay meaningful.
        seen = self.barcodes.get(barcode, modality)

        subsample = seen.sample
        if not subsample and read.has_tag("sm"):
            subsample = str(read.get_tag("sm"))
        if not subsample:
            subsample = str(read.get_tag("LB")) if read.has_tag("LB") else "unknown"

        if seen.epitope:
            read.set_tag("ep", seen.epitope, value_type="Z")
        if subsample:
            read.set_tag("sm", subsample, value_type="Z")
        if seen.cell and options.library:
            read.set_tag("CB", seen.cell, value_type="Z")
        if seen.well:
            read.set_tag("we", seen.well, value_type="Z")

        if not demux_ok:
            read.is_qcfail = True
            read.set_tag("RR", demux_rejection_reason(
                seen.has_cell_barcode, config.has_umi, read.has_tag("RX")
            ), value_type="Z")

        # Spliced alignments indicate transcriptome contamination in gDNA,
        # but are exactly what is expected of cDNA.
        if not options.transcriptomic and not read.is_qcfail and read.cigarstring and "N" in read.cigarstring:
            read.is_qcfail = True
            read.set_tag("RR", "splice_evidence", value_type="Z")

        # MAPQ reflects how many equally good placements a mate has: a read
        # with five gets 0 even when only one of them is on its mate's contig.
        # (minimap2 does chain the two ends together in sr mode, so it is not
        # blind to the mate -- but no chain spans two contigs, so that cannot
        # help a religated pair.) epidex-cisrescue resolves that with the pair
        # constraint and writes mR, having already required a margin over any
        # rival reading -- so an mR read is not ambiguous, it is a read whose
        # ambiguity MAPQ could not see. Honouring the threshold anyway would
        # discard the entire point of the rescue.
        #
        # is_mapped guards the MAPQ test: an unmapped record carries MAPQ 0 by
        # SAM convention, but MAPQ is a statement about which of several
        # placements is right, and a read with none is a different failure.
        rescued = options.rescue_passes_mapq and read.has_tag(RESCUE_TAG)
        if read.is_mapped and not read.is_qcfail and not rescued \
                and read.mapping_quality < options.min_mapping_quality:
            read.is_qcfail = True
            read.set_tag("RR", "low_mapq", value_type="Z")

        if options.transcriptomic:
            return self._process_transcript(read, counted, demux_ok)

        prediction = None
        if read.is_mapped and not read.is_qcfail:
            mate = "R2" if (read.is_paired and read.is_read2) else (
                "R1" if read.is_paired else options.single_end_mate
            )
            prediction = best_prediction(self.assigners, read, seen.clip[mate])

        if prediction is None:
            read.is_qcfail = True
            if not read.has_tag("RR"):
                read.set_tag("RR", "no_motif_nearby", value_type="Z")
            return self._emit(read, not demux_ok)

        prediction.write_tags(read, counted=counted)

        length = int(read.get_tag("fL")) if read.has_tag("fL") else 0
        if counted and length:
            self.fragment_lengths[length] += 1

        return self._emit(read, not demux_ok)

    def _process_transcript(self, read, counted: bool, demux_ok: bool):
        """cDNA: a fragment belongs to a gene and a UMI, not to a cut site."""
        gene = None
        if read.is_mapped and not read.is_qcfail and self.gene_index is not None:
            gene = self.gene_index.assign(
                read.reference_name, read.reference_start, read.reference_end
            )
        if gene is None:
            read.is_qcfail = True
            if not read.has_tag("RR"):
                read.set_tag("RR", "no_gene", value_type="Z")
            return self._emit(read, not demux_ok)

        read.set_tag("GN", gene.gene_id, value_type="Z")
        read.set_tag("gn", gene.name, value_type="Z")
        read.set_tag("cM", 1 if counted else 0, value_type="i")
        return self._emit(read, not demux_ok)


def dedup_key(read: pysam.AlignedSegment, position: int) -> tuple:
    """What makes two genomic reads the same molecule.

    Mate coordinates enter the key so two fragments that share a cut site but
    span different distances are not merged. They come from RNEXT/PNEXT, so no
    mate lookup is needed.
    """
    return (
        position,
        _tag(read, "BC", ""),
        read.get_tag("HP") if read.has_tag("HP") else None,
        (read.next_reference_id, read.next_reference_start) if read.is_paired else (),
    )


def transcript_dedup_key(read: pysam.AlignedSegment) -> tuple:
    """A transcript molecule is (gene, UMI, cell), not a position."""
    return (
        read.get_tag("GN"),
        read.get_tag("RX") if read.has_tag("RX") else "",
        read.get_tag("BC") if read.has_tag("BC") else "",
    )


def dedup_position(read: pysam.AlignedSegment) -> int | None:
    """The cut position a gDNA read is ranked on, or None.

    ``DS``, accepted or rejected, except on a mate failed for its partner
    (``mate_no_motif_nearby``): ranked ahead of a passing copy, that qcfailed
    record would mark the passing one as the duplicate.
    """
    position = _tag(read, "DS")
    if position is None:
        return None
    # RR is only ever written together with the qcfail flag, and the flag is
    # free to read where the tag is a scan of the record.
    if read.is_qcfail and _tag(read, "RR") == MATE_NO_MOTIF:
        return None
    return int(position)


class DedupPass:
    """Rank duplicates over an already-tagged, coordinate-sorted stream.

    Everything the key needs is on the record by now -- the cut position in
    ``DS`` (:func:`dedup_position`), the barcode in ``BC`` and ``CB``, the DPMs in ``ep``, the
    gene and UMI in ``GN``/``RX`` -- so this recomputes nothing. gDNA goes
    through :class:`MoleculeDedup`, which holds reads back for at most a
    fragment length; cDNA is ranked on arrival. Statistics are taken as reads
    leave, once their duplicate flag is final.
    """

    def __init__(self, transcriptomic: bool, deduplicate: bool):
        self.transcriptomic = transcriptomic
        self.window = DedupWindow() if deduplicate and transcriptomic else None
        self.molecules = MoleculeDedup() if deduplicate and not transcriptomic else None
        self.statistics = ReadStatistics()
        #: [start, end) of the contig range this pass owns, or None when it
        #: owns every read it is given. A range is ranked with the reads
        #: around it (regions.iter_with_context); those are ranked, so the
        #: state is right, but neither returned nor counted.
        self.bounds: tuple[int, int] | None = None

    def push(self, read: pysam.AlignedSegment) -> list:
        """Take one read; return the reads that are settled, in arrival order."""
        if self.molecules is not None:
            return self._counted(self.molecules.push(read, dedup_position(read)))
        if self.window is not None and read.has_tag("GN"):
            self.window.add(read, transcript_dedup_key(read))
        return self._counted([read])

    def flush(self) -> list:
        return self._counted(self.molecules.flush() if self.molecules is not None else [])

    def _counted(self, reads: list) -> list:
        if self.bounds is not None:
            start, end = self.bounds
            reads = [read for read in reads if start <= read.reference_start < end]
        add = self.statistics.add
        for read in reads:
            add(read, not demultiplexed(read))
        return reads


def build_assigners(options: TagOptions, contigs: Sequence[str] | None) -> list:
    """Cut-site assigners covering `contigs`, or the whole reference if None."""
    if options.transcriptomic:
        return []
    cache = CutSiteCache(options.cut_sites) if options.cut_sites else None
    return [
        CutSiteAssigner(
            cache.index(motif, contigs) if cache
            else CutSiteIndex.from_fasta(options.fasta, motif, contigs=contigs),
            options.upstream,
            options.downstream,
        )
        for motif in options.motifs
    ]


# ---------------------------------------------------------------------------
# Stage 1: per chunk, in the pipe that aligns and sorts it
# ---------------------------------------------------------------------------


#: RR for a mate that found its own restriction site but whose partner did not.
MATE_NO_MOTIF = "mate_no_motif_nearby"


def veto_unsupported_mate(group: list, fragment_lengths: Counter) -> bool:
    """Fail a fragment whose other aligned end is not at a restriction site.

    A MAbID fragment is cut at *both* ends, so in paired-end mode both mates
    should start on a site. The per-read test checks each mate on its own, and
    counting follows R1 alone -- so a pair whose R2 found no site was counted
    on the strength of R1. This makes the pair answer for both ends.

    Only a mate that was actually tested and failed can veto. One that was
    never tested -- unmapped, or failed earlier for MAPQ or its barcode -- says
    nothing about the digest, so it does not sink its partner.

    The demoted mate is made to look like any other cut-site failure: qcfail,
    no ``cM``, so nothing downstream counts it. It keeps ``DS``/``RZ``/``oD``,
    which record the site it did find, and gets its own ``RR`` so the loss is
    attributed to this rule rather than to the enzymes. Duplicate ranking
    skips it (:func:`dedup_position`): a qcfailed record ranked ahead of a
    passing copy would mark the passing one as the duplicate.
    """
    mates = [r for r in group
             if r.is_paired and not r.is_unmapped
             and not r.is_secondary and not r.is_supplementary]
    if len(mates) != 2:
        return False
    failed = [r for r in mates
              if r.is_qcfail and r.has_tag("RR") and r.get_tag("RR") == "no_motif_nearby"]
    if len(failed) != 1:
        return False
    partner = mates[0] if mates[1] is failed[0] else mates[1]
    if partner.is_qcfail or not partner.has_tag("DS"):
        return False

    if partner.has_tag("cM") and partner.get_tag("cM") == 1:
        length = int(partner.get_tag("fL")) if partner.has_tag("fL") else 0
        if length and fragment_lengths.get(length):
            fragment_lengths[length] -= 1
            if not fragment_lengths[length]:
                del fragment_lengths[length]
    partner.set_tag("cM", None)
    partner.is_qcfail = True
    partner.set_tag("RR", MATE_NO_MOTIF, value_type="Z")
    return True


def tag_chunk(
    bam_in: str,
    bam_out: str,
    options: TagOptions,
    genes: Sequence | None = None,
    write_mode: str = "wb",
) -> Counter:
    """Tag one aligned chunk. Returns its fragment-length histogram.

    No duplicate ranking and no statistics: both need the whole library, and
    both are done by :func:`dedup_bam` once it is merged. Fragment lengths are
    not -- a length is a property of one pair -- so they are counted here,
    where the work is already spread over every chunk, and summed later.

    ``-`` for either path streams, which is how this runs inside the alignment
    pipe without materialising a BAM of its own.
    """
    tagger = ReadTagger(
        options,
        build_assigners(options, None),
        GeneIndex(list(genes)) if genes else None,
        collect_statistics=False,
    )
    with pysam.AlignmentFile(bam_in, "rb", check_sq=False) as infile, \
         pysam.AlignmentFile(bam_out, write_mode,
                             header=with_kit_record(infile.header.to_dict(),
                                                    options.config.kit_record())) as outfile:
        warn_if_naming_differs(infile.references, genes or [])
        # Name-grouped on the way in -- both aligners emit mates together and
        # fixmate preserves it -- so a pair can be judged as a pair here, which
        # is the one place in the pipeline where that is still cheap.
        for group in name_groups(infile):
            tagged = [tagger.process(read) for read in group]
            if options.require_mate_cut_site:
                veto_unsupported_mate(tagged, tagger.fragment_lengths)
            for read in tagged:
                outfile.write(read)
    return tagger.fragment_lengths


#: How far either side of the layout-derived read start the measurement looks
#: for a cut site. Wide enough for any plausible construct difference, narrow
#: enough that the nearest site is still the one the read was cut at.
MEASURE_WINDOW = 30
#: Records read from the aligned chunk: ~200k pairs, which puts thousands of
#: reads on the answer even when most of the chunk fails QC.
MEASURE_MAX_RECORDS = 400_000
#: Fewest reads that must sit at the most common offset before it replaces
#: the layout's own answer of 0.
MEASURE_MIN_READS = 500


def measure_clip_offsets(
    bam_in: str,
    options: TagOptions,
    max_records: int = MEASURE_MAX_RECORDS,
    window: int = MEASURE_WINDOW,
    min_reads: int = MEASURE_MIN_READS,
) -> dict[str, dict]:
    """How many bases each mate's 5' adapter block runs past the layout.

    The layout says where the barcode stack ends, but a construct can put bases
    between it and the genome that no layout token describes. Every such base
    moves the read's start off its cut site by one, in the read's direction --
    and since a restriction site is exactly where the fragment was cut, the
    distance from the layout-derived start to the nearest site IS the missing
    length. It is rigid for a construct (on a two-genome single-cell library, R2 is 4 bases longer for
    every TAG3 and LIGTAG combination), so its most common value over a sample of
    reads is the answer, and the reads it misses are the ones no offset fixes.

    Each read is judged by the tagger itself, with the layout's clip and a
    widened window, so the measurement and the tagging share one definition of
    a cut site. Returns, per mate seen, the offset and the evidence for it; a
    mate with too little evidence keeps the layout's answer (offset 0).
    """
    from dataclasses import replace

    from .bam_tags_from_qname import apply_tags, parse_qname

    probe = replace(options, upstream=window, downstream=window, clip_by_mate=None,
                    clip_offset=None, require_mate_cut_site=False, deduplicate=False)
    tagger = ReadTagger(probe, build_assigners(probe, None), None, collect_statistics=False)
    histograms: dict[str, Counter[int]] = {"R1": Counter(), "R2": Counter()}
    with pysam.AlignmentFile(bam_in, "rb", check_sq=False) as infile:
        for index, read in enumerate(infile):
            if index >= max_records:
                break
            if read.is_unmapped or read.is_secondary or read.is_supplementary:
                continue
            # Straight from the aligner, the barcodes are still in the QNAME;
            # decoded here for the records read, rather than retagging the file.
            if not read.has_tag("BC"):
                origin, tags = parse_qname(read.query_name)
                if tags:
                    read.query_name = origin
                    apply_tags(read, tags)
            tagger.process(read)
            if read.is_qcfail or not read.has_tag("oD"):
                continue
            mate = "R2" if (read.is_paired and read.is_read2) else (
                "R1" if read.is_paired else options.single_end_mate)
            histograms[mate][int(read.get_tag("oD"))] += 1

    result: dict[str, dict] = {}
    for mate, histogram in histograms.items():
        total = sum(histogram.values())
        if not total:
            continue
        # Ties go to the smaller correction: the layout is right until the
        # reads say otherwise.
        offset, at_offset = max(histogram.items(), key=lambda item: (item[1], -abs(item[0])))
        measured = at_offset >= min_reads
        result[mate] = {
            "offset": offset if measured else 0,
            "measured": measured,
            "reads": total,
            "reads_at_offset": at_offset,
            "fraction_at_offset": round(at_offset / total, 4),
            "histogram": dict(sorted(histogram.items())),
        }
    return result


def read_clip_offsets(path: str | None) -> dict[str, int] | None:
    """The offsets measure_clip_offsets wrote, as {mate: bases}."""
    if not path:
        return None
    with open(path) as handle:
        loaded = yaml.safe_load(handle) or {}
    return {mate: int(entry["offset"]) for mate, entry in (loaded.get("mates") or {}).items()}


# ---------------------------------------------------------------------------
# Stage 2: over the merged library, contig-parallel
# ---------------------------------------------------------------------------


@dataclass
class _Work:
    """One independent piece of work over a coordinate-sorted BAM."""

    bam_in: str
    out_dir: str
    header: dict
    options: TagOptions
    #: What this unit owns, or None for the whole file on one core.
    region: Region | None
    #: Gene records for this unit's contigs. Parsed once in the parent, so no
    #: worker re-reads the GTF.
    genes: list = field(default_factory=list)
    #: What to run per read: "tag" does everything, "dedup" only ranks.
    stage: str = "dedup"
    #: Rough record count, used only to start the longest units first.
    weight: int = 0
    #: htslib compression threads for this unit's output. Compression is a
    #: third of a ranking worker's time when the Python thread does it too.
    threads: int = 1


def _shard_path(out_dir: str, region: Region | None) -> str:
    """One output file per region, named by the region's place in the file.

    Naming the shards by that index is what lets the parts be concatenated back
    into a coordinate-sorted file without sorting it again: a region is a
    contiguous run of the header, its records come out in header order, and no
    two regions interleave. Unplaced reads sort after every contig, so their
    stripes take indices past the last block.

    One file per region and not per contig: per-contig sharding on a
    reference with 27k contigs opens ~20k files and the concatenation runs out
    of memory.
    """
    return f"{out_dir}/{(region.index if region else 0):06d}.bam"


def _run_work(work: _Work) -> tuple[list[str], dict, dict]:
    """Process one unit into per-contig BAMs. Runs in a worker process."""
    started = time.monotonic()
    records = 0
    contigs = work.region.contigs if work.region else None

    # Tagging decides everything about a read from the read; ranking, which
    # needs the reads around it, follows in the same stream when asked for.
    tagger = None
    if work.stage != "dedup":
        tagger = ReadTagger(
            work.options,
            build_assigners(work.options, contigs),
            GeneIndex(work.genes) if work.genes else None,
            collect_statistics=not work.options.deduplicate,
        )
    ranker = None
    if work.stage == "dedup" or work.options.deduplicate:
        ranker = DedupPass(work.options.transcriptomic, work.options.deduplicate)

    region = work.region
    if region is not None and region.span is not None and (tagger is not None or ranker is None):
        # Only ranking rebuilds its state from the reads around a range; a
        # tagger would count those reads a second time.
        raise ValueError(f"stage {work.stage!r} cannot run on a range of a contig "
                         f"({region.label}); plan it with split_contigs=False")

    path = _shard_path(work.out_dir, region)
    with pysam.AlignmentFile(work.bam_in) as infile:
        if region is None:
            stream = ((read, True) for read in infile)
        else:
            # A range is ranked with the reads around it, which rebuild the
            # window the serial pass would have arrived with and settle the
            # range's last reads; only the range's own are written and counted.
            stream = iter_with_context(infile, region, RANGE_CONTEXT_BEFORE, RANGE_CONTEXT_AFTER)
            if region.span is not None:
                ranker.bounds = region.span
        with pysam.AlignmentFile(path, "wb", header=work.header,
                                 threads=max(1, work.threads)) as outfile:
            for read, own in stream:
                records += own
                if tagger is not None:
                    read = tagger.process(read)
                if ranker is None:
                    outfile.write(read)
                    continue
                for settled in ranker.push(read):
                    outfile.write(settled)
            if ranker is not None:
                for settled in ranker.flush():
                    outfile.write(settled)
        written = [path]

    label = work.region.label if work.region else "whole file"
    print(f"  {label}: {records:,} records in {time.monotonic() - started:.1f}s",
          file=sys.stderr)
    lengths = tagger.fragment_lengths if tagger is not None else Counter()
    statistics = (ranker or tagger).statistics
    return written, dict(statistics.counts), dict(lengths)


def _plan_work(bam_in, out_dir, header, options, processes, genes, stage, threads=1):
    """Split the file into units, or a single whole-file unit if it cannot be.

    Only ranking alone ("dedup") cuts contigs into ranges: it rebuilds its
    window from the reads before a range. Tagging counts every read it sees,
    so it keeps contigs whole.
    """
    regions = plan(str(bam_in), processes, split_contigs=(stage == "dedup"))
    if regions is None:
        return [_Work(bam_in=str(bam_in), out_dir=out_dir, header=header,
                      options=options, region=None, genes=list(genes),
                      stage=stage, weight=1, threads=threads)]

    genes_by_contig: dict[str, list] = defaultdict(list)
    for gene in genes:
        genes_by_contig[gene.contig].append(gene)

    return [
        _Work(
            bam_in=str(bam_in), out_dir=out_dir, header=header, options=options,
            region=region, stage=stage, weight=region.weight, threads=threads,
            genes=[g for contig in (region.contigs or ())
                   for g in genes_by_contig.get(contig, [])],
        )
        for region in regions
    ]


def _run_all(units: list[_Work], processes: int):
    """Run the units, in worker processes when there is more than one."""
    statistics: dict[str, Counter] = defaultdict(Counter)
    fragment_lengths: Counter[int] = Counter()
    written: list[str] = []

    # Longest first, so the run does not end waiting on a unit that started last.
    ordered = sorted(units, key=lambda unit: unit.weight, reverse=True)

    if len(ordered) == 1:
        results = [_run_work(ordered[0])]
    else:
        # spawn, not fork: forking a process that already holds open htslib
        # handles is not safe, and it is the macOS default in any case.
        context = multiprocessing.get_context("spawn")
        print(f"tagging {len(ordered)} units on {processes} processes", file=sys.stderr)
        with context.Pool(processes) as pool:
            results = list(pool.imap_unordered(_run_work, ordered))

    for paths, unit_statistics, unit_lengths in results:
        written.extend(paths)
        for key, counts in unit_statistics.items():
            statistics[key].update(counts)
        fragment_lengths.update(unit_lengths)
    return written, statistics, fragment_lengths


def _assemble(bam_out, parts, header):
    """Join the parts into the output file, attaching the header.

    `samtools cat -h` copies compressed blocks rather than decoding records,
    and takes the header from a file, so the output header is exactly what was
    intended regardless of what the parts carry. Parts are named by the index
    of the header run they hold, so sorting them by name is what makes the
    result coordinate-sorted.
    """
    header_path = f"{bam_out}.header.sam"
    ordered = sorted(parts, key=lambda path: os.path.basename(path))
    try:
        with open(header_path, "w") as handle:
            handle.write(str(pysam.AlignmentHeader.from_dict(header)))
        pysam.cat("-h", header_path, "-o", str(bam_out), *ordered)
    finally:
        for path in [header_path, *ordered]:
            try:
                os.unlink(path)
            except OSError:
                pass


def _read_header(bam_in: str, threads: int) -> dict:
    # No @RG block. Read groups described sample, library and epitope, all of
    # which are already per-read tags (sm, LB, ep) that the pipeline's own
    # splitting uses; the header entries were duplicated metadata, and the
    # RG:Z string was repeated on every record. Coverage tracks are exported
    # per sample and epitope, which is what a genome browser needs.
    with pysam.AlignmentFile(bam_in, threads=threads) as infile:
        header = infile.header.to_dict()
    header.pop("RG", None)
    return header


def _stage_over_merged(bam_in, bam_out, options, processes, threads, genes, stage):
    header = _merged_header(bam_in, options.config, threads)
    warn_if_naming_differs([s["SN"] for s in header.get("SQ", [])], genes)
    out_dir = f"{bam_out}.parts"
    os.makedirs(out_dir, exist_ok=True)
    # Ranking hands each worker's output its own compression threads: written
    # by the worker's Python thread, compression was a third of its time.
    units = _plan_work(bam_in, out_dir, header, options, processes, genes, stage,
                       threads=threads if stage == "dedup" else 1)
    if len(units) == 1 and units[0].region is None and processes > 1:
        print("input BAM is not indexed; running on a single core", file=sys.stderr)
    parts, statistics, fragment_lengths = _run_all(units, processes)
    _assemble(bam_out, parts, header)
    try:
        os.rmdir(out_dir)
    except OSError:
        pass
    return {
        "overall_statistics": {k: dict(v) for k, v in statistics.items()},
        "fragment_lengths": dict(sorted(fragment_lengths.items())),
    }


def _dedup_options(deduplicate: bool, transcriptomic: bool) -> TagOptions:
    """Options for ranking alone: it reads everything else off the record."""
    return TagOptions(
        config=None, fasta="", motifs=(), min_mapping_quality=0,
        upstream=0, downstream=0, clip_by_mate=None, single_end_mate="R1",
        deduplicate=deduplicate, transcriptomic=transcriptomic,
        max_fragment_length=DEFAULT_MAX_FRAGMENT_LENGTH,
    )


def _merged_header(bam_in: str, config: AdapterConfig | None, threads: int = 1) -> dict:
    """The tagged BAM's header: the merged one, with one kit record."""
    header = _read_header(bam_in, threads)
    # One kit record, however many chunk headers samtools merge stacked up.
    return with_kit_record(header, config.kit_record() if config
                           else kit_record_from_header(header))


def dedup_bam(
    bam_in: str,
    bam_out: str,
    deduplicate: bool,
    transcriptomic: bool = False,
    threads: int = 1,
    processes: int = 1,
) -> dict:
    """Rank duplicates over the merged library in one process pool.

    The pipeline ranks one range per task instead, merged straight out of
    the chunks (:mod:`epidex.range_task`); this is the in-process form of the
    same work, and the reference the tests hold that to.

    Output is coordinate-sorted by construction: a contig's reads keep the
    order they arrived in and the shards are concatenated in header order, so
    no sort follows this.
    """
    return _stage_over_merged(
        bam_in, bam_out, _dedup_options(deduplicate, transcriptomic),
        processes, threads, [], "dedup"
    )


def tag_options(
    config: AdapterConfig,
    fasta: str,
    motifs: tuple[str, ...] = DEFAULT_MOTIFS,
    min_mapping_quality: int = 10,
    upstream: int = 10,
    downstream: int = 4,
    adapter_clip_length: int | dict[str, int] | None = None,
    deduplicate: bool | None = None,
    read_mode: str = "pe",
    modality: str = "gDNA",
    max_fragment_length: int = DEFAULT_MAX_FRAGMENT_LENGTH,
    sample_default: str | None = None,
    cut_sites: str | None = None,
    rescue_passes_mapq: bool = False,
    require_mate_cut_site: bool = False,
    clip_offset: dict[str, int] | None = None,
    genome: str | None = None,
    library: str | None = None,
) -> TagOptions:
    if deduplicate is None:
        deduplicate = config.is_single_cell

    # Each mate is clipped by its own adapter block, and by default by its own
    # *read's* block: see AdapterConfig.adapter_prefix_length. An explicit
    # setting overrides that for both mates. In single-end runs the records
    # carry no mate flags, so read_mode says which mate they are.
    if adapter_clip_length is None:
        clip_by_mate = None
    elif isinstance(adapter_clip_length, dict):
        clip_by_mate = dict(adapter_clip_length)
    else:
        clip_by_mate = {"R1": adapter_clip_length, "R2": adapter_clip_length}

    return TagOptions(
        config=config,
        fasta=fasta,
        motifs=tuple(motifs),
        min_mapping_quality=min_mapping_quality,
        upstream=upstream,
        downstream=downstream,
        clip_by_mate=clip_by_mate,
        single_end_mate="R2" if read_mode == "r2" else "R1",
        deduplicate=deduplicate,
        # cDNA fragments are not products of a restriction digest: there is no
        # cut site to assign. They are assigned to genes instead, and
        # deduplicated on the UMI rather than on the cut position.
        transcriptomic=modality == "cDNA",
        max_fragment_length=max_fragment_length,
        sample_default=sample_default,
        cut_sites=cut_sites,
        rescue_passes_mapq=rescue_passes_mapq,
        # Only meaningful for pairs; single-end records have no partner to ask.
        require_mate_cut_site=require_mate_cut_site and read_mode == "pe",
        clip_offset=clip_offset,
        genome=genome,
        library=library,
        modality=modality,
    )


def load_genes(gtf: str | None, options: TagOptions) -> list:
    if not (options.transcriptomic and gtf):
        return []
    genes = parse_genes(gtf)
    print(f"gene annotation: {len(genes)} genes", file=sys.stderr)
    return genes


def warn_if_naming_differs(references: Sequence[str], genes: Sequence) -> None:
    """A GTF named differently from the reference is reconciled rather than
    silently assigning no gene to anything, but say so: it means the two files
    come from different sources and may disagree about more than a prefix."""
    if not genes:
        return
    bam_naming = naming_style(list(references))
    gtf_naming = naming_style([g.contig for g in genes])
    if bam_naming != gtf_naming and "unknown" not in (bam_naming, gtf_naming):
        print(f"WARNING: contig naming differs -- alignments are {bam_naming}, "
              f"the GTF is {gtf_naming}. Names are reconciled automatically; "
              f"check that the GTF matches this assembly.", file=sys.stderr)


def tag_bam(
    bam_in: str,
    bam_out: str,
    config: AdapterConfig,
    fasta: str,
    motifs: tuple[str, ...] = DEFAULT_MOTIFS,
    min_mapping_quality: int = 10,
    upstream: int = 10,
    downstream: int = 4,
    adapter_clip_length: int | dict[str, int] | None = None,
    deduplicate: bool | None = None,
    read_mode: str = "pe",
    threads: int = 1,
    processes: int = 1,
    gtf: str | None = None,
    modality: str = "gDNA",
    max_fragment_length: int = DEFAULT_MAX_FRAGMENT_LENGTH,
    sample_default: str | None = None,
    cut_sites: str | None = None,
) -> dict:
    """Both stages in one pass over an already-merged, sorted BAM."""
    options = tag_options(
        config=config, fasta=fasta, motifs=motifs,
        min_mapping_quality=min_mapping_quality,
        upstream=upstream, downstream=downstream,
        adapter_clip_length=adapter_clip_length, deduplicate=deduplicate,
        read_mode=read_mode, modality=modality,
        max_fragment_length=max_fragment_length,
        sample_default=sample_default, cut_sites=cut_sites,
    )
    genes = load_genes(gtf, options)
    return _stage_over_merged(
        bam_in, bam_out, options, processes, threads, genes, "tag"
    )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="epidex-tag",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description="Assign cut sites, epitopes and read groups to aligned reads.",
    )
    parser.add_argument("--bam-in", required=True, help="'-' reads a stream")
    parser.add_argument("--bam-out", help="'-' writes a stream; not used by --stage measure")
    parser.add_argument("--stage", default="all",
                        choices=("all", "chunk", "measure"),
                        help="'chunk' tags one aligned chunk and leaves duplicate "
                             "ranking alone; the pipeline ranks the library one "
                             "range at a time (epidex-range). 'all' tags and "
                             "ranks in one pass over a merged BAM; 'measure' "
                             "reads an aligned chunk and writes --clip-out, the "
                             "bases each mate's adapter block runs past the "
                             "layout.")
    parser.add_argument("--clip-out",
                        help="--stage measure: YAML to write the measured offsets to")
    parser.add_argument("--clip-offsets",
                        help="YAML from --stage measure: bases added to each mate's "
                             "layout-derived adapter block")
    parser.add_argument("--config", help="Adapter configuration .txt")
    parser.add_argument("--fasta", help="Reference FASTA (indexed)")
    parser.add_argument("--cut-sites",
                        help="Directory holding a cut-site cache built by "
                             "epidex-cutsites. Without it the FASTA is "
                             "rescanned, which costs about two minutes per 3 Gbp.")
    parser.add_argument("--motif", action="append", default=None,
                        help="Restriction motif; repeatable (default: TGCA and AGCT)")
    parser.add_argument("--min-mapping-quality", type=int, default=10)
    parser.add_argument("--max-motif-distance-upstream", type=int, default=10)
    parser.add_argument("--max-motif-distance-downstream", type=int, default=4)
    parser.add_argument("--adapter-clip-length", default=None,
                        help="Soft-clip length that is ligated adapter rather than "
                             "genome. One number applies to both mates; "
                             "'R1=10,R2=93' sets them separately. Defaults to each "
                             "mate's own adapter block derived from the config "
                             "layout, which is exact for R1 but can be short on R2 "
                             "if the construct adds bases the layout does not "
                             "describe -- check the oD histogram per mate.")
    parser.add_argument("--read-mode", default="pe", choices=("pe", "r1", "r2"),
                        help="Which mate single-end records came from; ignored for "
                             "paired records, which carry the flag themselves.")
    parser.add_argument("--gtf", help="Gene annotation (GTF), required for cDNA")
    parser.add_argument("--modality", default="gDNA", help="gDNA, cDNA or gDNA_negative_control")
    parser.add_argument("--sample-default",
                        help="Sample name for fragments whose barcode carries no "
                             "SAMPLE attribute, i.e. bulk libraries. Single-cell "
                             "plates take it from 'Well to sample' instead.")
    parser.add_argument("--library",
                        help="The experiment name, as given to epidex-demux --library: LB and "
                             "the first field of every CB. Without it LB and CB are taken from "
                             "the read (names in the format before 0.2.1).")
    parser.add_argument("--genome",
                        help="The reference this BAM was aligned to. Picks the sample of "
                             "a barnyard well, whose SAMPLE lists one sample per genome.")
    parser.add_argument("--statistics", help="Path to write a YAML statistics file")
    parser.add_argument("--fragment-lengths",
                        help="Path to write the fragment-length histogram (YAML). Only "
                             "concordant same-contig pairs contribute, so trans and "
                             "religated pairs do not distort it.")
    parser.add_argument("--max-fragment-length", type=int,
                        default=DEFAULT_MAX_FRAGMENT_LENGTH,
                        help="Pairs spanning more than this are treated as religated "
                             "rather than as one insert, and get the fL=0 sentinel.")
    parser.add_argument("--require-mate-cut-site", action="store_true",
                        help="In paired-end mode, fail a fragment when either "
                             "aligned mate has no restriction site at its 5' end, "
                             "not only the counted one. Needs name-grouped input, "
                             "so it applies to --stage chunk.")
    parser.add_argument("--rescue-passes-mapq", action="store_true",
                        help="Do not fail a read as low_mapq when it carries mR, "
                             "i.e. when epidex-cisrescue placed it by the pair "
                             "constraint. Without the rescue stage no read carries "
                             "mR and this does nothing.")
    parser.add_argument("--threads", type=int, default=1,
                        help="htslib (de)compression threads: the read-group "
                             "scan and the single-core fallback.")
    parser.add_argument("--processes", type=int, default=1,
                        help="Worker processes to run on (--stage all). Work is "
                             "split by contig, which is exact: cut sites come "
                             "from the reference alone and duplicate ranking is "
                             "already contig-local. Needs an indexed BAM; "
                             "without one it falls back to a single core.")
    args = parser.parse_args(argv)

    # The reference is only read to find cut sites, so a prebuilt cache
    # stands in for it -- which is how the chunk stage runs without
    # staging a 900 MB FASTA into every one of 68 tasks.
    if not args.config:
        parser.error(f"--stage {args.stage} needs --config")
    if not (args.fasta or args.cut_sites):
        parser.error(f"--stage {args.stage} needs --fasta or --cut-sites")
    config = AdapterConfig.from_file(args.config)

    try:
        adapter_clip = parse_adapter_clip(args.adapter_clip_length, config)
    except ValueError as problem:
        parser.error(f"--adapter-clip-length: {problem}")
    offsets = read_clip_offsets(args.clip_offsets)
    if adapter_clip is None:
        span = {
            mate: sorted({config.adapter_prefix_length(mate, slots)
                          + (offsets or {}).get(mate, 0)
                          for slots in config.every_barcode_combination(mate)})
            for mate in ("R1", "R2")
        }
        print(f"adapter clip length, derived per read: "
              f"R1 {_span(span['R1'])}, R2 {_span(span['R2'])} bp "
              f"(measured offsets: {offsets or 'none'})", file=sys.stderr)
    else:
        print(f"adapter clip length, fixed: {adapter_clip} bp", file=sys.stderr)

    options = tag_options(
        config=config,
        fasta=args.fasta or "",
        motifs=tuple(args.motif) if args.motif else DEFAULT_MOTIFS,
        min_mapping_quality=args.min_mapping_quality,
        upstream=args.max_motif_distance_upstream,
        downstream=args.max_motif_distance_downstream,
        adapter_clip_length=adapter_clip,
        # The chunk stage never ranks duplicates: the library is not
        # assembled yet, so the answer would be wrong rather than partial.
        deduplicate=False if args.stage == "chunk" else None,
        read_mode=args.read_mode,
        modality=args.modality,
        max_fragment_length=args.max_fragment_length,
        sample_default=args.sample_default,
        cut_sites=args.cut_sites,
        rescue_passes_mapq=args.rescue_passes_mapq,
        require_mate_cut_site=args.require_mate_cut_site,
        clip_offset=offsets,
        genome=args.genome,
        library=args.library,
    )
    if args.stage == "measure":
        if not args.clip_out:
            parser.error("--stage measure needs --clip-out")
        mates = measure_clip_offsets(args.bam_in, options)
        with open(args.clip_out, "w") as handle:
            yaml.safe_dump({"window": MEASURE_WINDOW, "min_reads": MEASURE_MIN_READS,
                            "mates": mates}, handle, default_flow_style=False)
        for mate, entry in mates.items():
            print(f"{mate}: offset {entry['offset']} "
                  f"({entry['reads_at_offset']}/{entry['reads']} reads, "
                  f"measured={entry['measured']})", file=sys.stderr)
        return 0
    if not args.bam_out:
        parser.error(f"--stage {args.stage} needs --bam-out")
    if args.require_mate_cut_site and args.stage != "chunk":
        # The whole-file stage walks a coordinate-sorted BAM, where a pair's
        # mates can sit on different contigs in different workers. Refusing
        # is better than quietly not applying a gate that was asked for.
        parser.error("--require-mate-cut-site needs name-grouped input: "
                     "use --stage chunk")
    if args.stage == "chunk":
        lengths = dict(sorted(tag_chunk(
            args.bam_in, args.bam_out, options,
            load_genes(args.gtf, options),
            write_mode="wb0" if args.bam_out == "-" else "wb",
        ).items()))
        result = {"overall_statistics": {}}
    else:
        result = _stage_over_merged(
            args.bam_in, args.bam_out, options, args.processes, args.threads,
            load_genes(args.gtf, options), "tag",
        )
        lengths = result.pop("fragment_lengths")

    if args.statistics:
        with open(args.statistics, "w") as handle:
            yaml.safe_dump(result, handle, default_flow_style=False)
    if args.fragment_lengths:
        write_fragment_lengths(args.fragment_lengths, lengths, args.cut_sites)
    for key, counts in result["overall_statistics"].items():
        print(f"{key}: {counts.get('reads', 0)} reads", file=sys.stderr)
    return 0


def _span(values: list[int]) -> str:
    """'85-89' for a range of derived lengths, '10' when there is only one."""
    return str(values[0]) if len(values) < 2 else f"{values[0]}-{values[-1]}"


def parse_adapter_clip(value, config: AdapterConfig) -> dict[str, int] | None:
    """Resolve --adapter-clip-length into a length per mate, or None to derive.

    Three forms, because the right answer differs by library: nothing, and each
    read's own adapter block is derived from the barcodes it carries -- the best
    answer, and the default; one number, and both mates take it; ``R1=10,R2=93``,
    and each is fixed on its own.

    An explicit value is an escape hatch, not the normal path. It cannot track
    the barcode lengths, so on a kit whose Round 3 (TAG3) tags differ in length it is right
    for some reads and wrong for the rest.
    """
    if value is None:
        return None
    text = str(value).strip()
    if "=" not in text:
        try:
            shared = int(text)
        except ValueError:
            raise ValueError(f"{text!r} is neither a number nor 'R1=..,R2=..'") from None
        return {"R1": shared, "R2": shared}

    clips = {mate: config.adapter_prefix_length(mate) for mate in ("R1", "R2")}
    for item in text.split(","):
        mate, _, number = item.partition("=")
        mate = mate.strip().upper()
        if mate not in ("R1", "R2"):
            raise ValueError(f"{mate!r} is not a mate; use R1 or R2")
        try:
            clips[mate] = int(number)
        except ValueError:
            raise ValueError(f"{number!r} is not a number for {mate}") from None
    return clips


def write_fragment_lengths(path: str, lengths: dict[int, int],
                           cut_sites: str | None = None) -> None:
    """The fragment-length histogram, its summary, and the in-silico digest.

    Three things in one file, because the question they answer is one
    question: the histogram, what it summarises to, and what a complete
    digest of this reference would have given. A library whose observed
    median sits well above the in-silico one is under-digested; one that
    sits below it has lost its long fragments in cleanup.
    """
    payload: dict = {
        "fragment_lengths": lengths,
        "statistics": distribution_statistics(lengths),
    }
    if cut_sites:
        payload["in_silico_digest"] = digest_summary(cut_sites)
    with open(path, "w") as handle:
        yaml.safe_dump(payload, handle, default_flow_style=False, sort_keys=True)


def sum_fragment_lengths(paths: Sequence[str] | None) -> dict[int, int]:
    """Add up the per-chunk histograms the tagging stage wrote."""
    total: Counter[int] = Counter()
    for path in paths or []:
        with open(path) as handle:
            loaded = yaml.safe_load(handle) or {}
        total.update({int(k): int(v) for k, v in (loaded.get("fragment_lengths") or {}).items()})
    return dict(sorted(total.items()))


if __name__ == "__main__":
    raise SystemExit(main())
