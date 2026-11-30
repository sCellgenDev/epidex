"""Mate-aware helpers for paired-end MAbID alignments.

R1 and R2 can come from two genomic locations that were religated during DPM
or adapter ligation, as in Hi-C. Such pairs are real signal, so everything here
is derived from the mate coordinates the aligner recorded (RNEXT/PNEXT/TLEN/MC)
and never from the proper-pair flag.

Tags written
------------
``mc`` mate contig (``*`` when the mate is unmapped)
``mD`` signed mate distance, same contig only (0 when not applicable)
``mT`` ``cis`` | ``trans`` | ``single``
``fL`` fragment length, concordant same-contig pairs only (0 sentinel)
``mR`` rescued pairs only: ``tie`` | ``better``
``mQ`` rescued pairs only: pair-placement margin, the pair-aware MAPQ

The exact fragment length needs the mate CIGAR from ``samtools fixmate``;
without it the sentinel is written rather than a length off by the mate's span.

:func:`find_cis_rescue` decides whether a trans pair has a cis reading that
gives up **zero** alignment score (or gains some: ``better``). Zero is the
whole safety argument, not a tuning knob: a good assembly produces almost no
ties, so the rule needs no per-reference threshold. epidex-cisrescue
(cis_rescue.py) applies it. The design and the measurements behind it are in
the documentation (cis rescue).
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from collections.abc import Iterable, Iterator, Sequence

import pysam

#: Fragments longer than this are treated as religation/discordance rather than
#: a real insert, and get the sentinel instead of polluting the histogram.
DEFAULT_MAX_FRAGMENT_LENGTH = 5000

#: CIGAR operations that advance along the reference.
_REFERENCE_CONSUMING = frozenset("MDN=X")

_CIGAR_FIELD = re.compile(r"(\d+)([MIDNSHP=X])")

CIS = "cis"
TRANS = "trans"
SINGLE = "single"

#: Tag naming the evidence behind a topology that the aligner did not pick.
RESCUE_TAG = "mR"
#: Tag carrying the pair-placement margin -- see :func:`find_cis_rescue`.
RESCUE_MARGIN_TAG = "mQ"
#: Ceiling for that margin, and the value used when there is no rival reading
#: at all. A one-byte tag keeps it readable, and anything this large is
#: "certain" for every purpose the margin is used for.
MARGIN_CAP = 255
#: Two placements of a mate within this many bases are the same locus, not
#: rival readings. Sized to a religation, not to a chromosome.
DEFAULT_LOCUS_WINDOW = 5000
#: The cis reading scores exactly what the aligner's own placement scored.
RESCUE_TIE = "tie"
#: It scores strictly higher -- the emitted placement was not the best available.
RESCUE_BETTER = "better"


def cigar_reference_span(cigar: str) -> int:
    """Bases of reference covered by a CIGAR string."""
    return sum(
        int(length)
        for length, operation in _CIGAR_FIELD.findall(cigar)
        if operation in _REFERENCE_CONSUMING
    )


def mate_reference_end(read: pysam.AlignedSegment) -> int | None:
    """End coordinate of the mate, from the MC tag written by samtools fixmate."""
    if not read.has_tag("MC"):
        return None
    return read.next_reference_start + cigar_reference_span(str(read.get_tag("MC")))


def has_mapped_mate(read: pysam.AlignedSegment) -> bool:
    return read.is_paired and not read.mate_is_unmapped and read.next_reference_id >= 0


def pair_topology(read: pysam.AlignedSegment) -> str:
    """``cis``, ``trans``, or ``single`` when there is no mapped mate."""
    if not has_mapped_mate(read) or read.is_unmapped:
        return SINGLE
    return CIS if read.next_reference_id == read.reference_id else TRANS


def mate_distance(read: pysam.AlignedSegment) -> int:
    """Signed distance from this read's start to its mate's, same contig only."""
    if pair_topology(read) != CIS:
        return 0
    return read.next_reference_start - read.reference_start


def is_concordant(read: pysam.AlignedSegment, max_length: int) -> bool:
    """A pair that plausibly spans one contiguous fragment.

    Same contig, opposite orientation, and within ``max_length``. Deliberately
    independent of the proper-pair flag so aligner insert-size heuristics do
    not decide what counts as a fragment.
    """
    if pair_topology(read) != CIS:
        return False
    if read.is_reverse == read.mate_is_reverse:
        return False
    return 0 < abs(_span(read)) <= max_length


def _span(read: pysam.AlignedSegment) -> int:
    """Outer span of the pair, from TLEN or recovered from the mate CIGAR."""
    if read.template_length:
        return read.template_length
    mate_end = mate_reference_end(read)
    if mate_end is None or read.reference_end is None:
        return 0
    return max(read.reference_end, mate_end) - min(
        read.reference_start, read.next_reference_start
    )


def fragment_length(read: pysam.AlignedSegment, max_length: int) -> int:
    """Fragment length for concordant same-contig pairs, else the 0 sentinel."""
    return abs(_span(read)) if is_concordant(read, max_length) else 0


def counts_for_fragment(read: pysam.AlignedSegment) -> bool:
    """Whether this mate is the one representing its fragment in count matrices.

    R1 carries the DPM, so its 5' end is the cut the antibody-tethered enzyme
    made -- that is the coordinate MAbID counts. R2 stands in only when R1 never
    aligned, which rescues the fragment instead of discarding it. Unpaired reads
    (``--read_mode r1`` / ``r2``) always represent themselves.
    """
    if not read.is_paired:
        return True
    if read.is_read1:
        return True
    return read.mate_is_unmapped


def represents_fragment(read: pysam.AlignedSegment) -> bool:
    """Whether this record stands for its fragment when fragments are counted.

    :func:`counts_for_fragment` answers that for reads that may be counted, and
    so lets both mates of a pair that never aligned through. Counting every
    fragment, failed ones included, needs exactly one record per pair: R1,
    unless only R2 aligned.
    """
    if not read.is_paired:
        return True
    if read.is_read1:
        return read.is_mapped or read.mate_is_unmapped
    return read.is_mapped and read.mate_is_unmapped


@dataclass(frozen=True)
class Alignment:
    """One place a mate can sit, and what it scores there."""

    contig: str
    start: int
    score: int


@dataclass(frozen=True)
class CisRescue:
    """A cis reading of a trans pair that gives up no alignment score at all."""

    #: The contig both mates can sit on.
    contig: str
    #: Where each mate sits under this reading.
    read1_start: int
    read2_start: int
    #: Total score this reading gains over the emitted pair. Never negative:
    #: 0 is a tie, above 0 means the aligner's own placement was beatable.
    gain: int
    #: How many contigs offered the winning score.
    contigs: int
    #: The winning reading's total alignment score, both mates together.
    score: int
    #: How far the winning reading beats the best rival reading that puts the
    #: COUNTED mate somewhere else, capped at :data:`MARGIN_CAP`. This is the
    #: pair-aware analogue of MAPQ: 0 means the pair is placeable in two
    #: genuinely different ways and the choice between them is arbitrary.
    margin: int

    @property
    def label(self) -> str:
        return RESCUE_TIE if self.gain == 0 else RESCUE_BETTER

def _alignments(
    records: Sequence[pysam.AlignedSegment],
) -> tuple[int, list[Alignment]] | None:
    """(the score this mate was emitted with, every place it can sit).

    ``None`` when the mate cannot be judged: no primary, or no ``AS`` to score
    against. Without ``AS`` every alignment would read as zero and everything
    would tie.
    """
    primary = next((r for r in records if not r.is_secondary), None)
    if primary is None or not primary.has_tag("AS"):
        return None
    places = [
        Alignment(record.reference_name, record.reference_start,
                  int(record.get_tag("AS")))
        for record in records if record.has_tag("AS")
    ]
    return int(primary.get_tag("AS")), places


def find_cis_rescue(
    group: Iterable[pysam.AlignedSegment],
    locus_window: int = DEFAULT_LOCUS_WINDOW,
) -> CisRescue | None:
    """The cis reading of a trans pair that costs nothing, if there is one.

    ``group`` is every record the aligner emitted for one query name, primary
    and secondary alike, as they arrive in a name-grouped stream.

    A pair placement is one alignment of R1 with one alignment of R2, and it
    scores what the two score together. The rescue is the best-scoring *cis*
    placement, accepted only when it gives up nothing against the placement the
    aligner emitted. Where several tie, the closest is taken: the shortest
    religation is the most parsimonious reading, and it is the one ``mD``
    should report.

    ``margin`` is what makes the result safe to count. It is the gap between
    the winning reading and the best rival reading that puts R1 -- the mate
    MAbID counts -- at a different locus. Rival readings are the other *cis*
    ones, not the trans placement the aligner chose: at equal score the whole
    point of the rescue is that proximity is the better prior, so scoring the
    winner against the reading it is meant to replace would make every tie
    look worthless. What the margin does measure is real ambiguity -- a pair
    that sits equally well on two different contigs has a margin of 0, and
    that is the case a caller must be able to exclude.
    """
    by_mate: dict[bool, list[pysam.AlignedSegment]] = {True: [], False: []}
    for record in group:
        if record.is_unmapped or record.is_supplementary or not record.is_paired:
            continue
        by_mate[bool(record.is_read1)].append(record)

    first, second = by_mate[True], by_mate[False]
    if not first or not second:
        return None
    primary1 = next((r for r in first if not r.is_secondary), None)
    primary2 = next((r for r in second if not r.is_secondary), None)
    if primary1 is None or primary2 is None:
        return None
    # Only a trans call is up for rescue; cis is already the answer.
    if primary1.reference_id == primary2.reference_id:
        return None

    left, right = _alignments(first), _alignments(second)
    if left is None or right is None:
        return None
    (emitted1, places1), (emitted2, places2) = left, right

    readings = [
        (one.score + other.score, one, other)
        for one in places1 for other in places2 if one.contig == other.contig
    ]
    if not readings:
        return None
    best_score = max(total for total, _, _ in readings)
    emitted = emitted1 + emitted2
    if best_score < emitted:
        return None

    winners = [(one, other) for total, one, other in readings if total == best_score]
    one, other = min(winners, key=lambda pair: abs(pair[1].start - pair[0].start))

    rivals = [
        total for total, mate, _ in readings
        if mate.contig != one.contig or abs(mate.start - one.start) > locus_window
    ]
    margin = MARGIN_CAP if not rivals else min(MARGIN_CAP, best_score - max(rivals))

    return CisRescue(
        contig=one.contig,
        read1_start=one.start,
        read2_start=other.start,
        gain=best_score - emitted,
        contigs=len({mate.contig for total, mate, _ in readings if total == best_score}),
        score=best_score,
        margin=margin,
    )


def name_groups(
    reads: Iterable[pysam.AlignedSegment],
) -> Iterator[list[pysam.AlignedSegment]]:
    """Split a name-grouped stream into one list per query name.

    Both aligners emit a read's records together, and ``samtools fixmate``
    requires that same grouping, so this needs no sort and holds only one
    fragment at a time.
    """
    group: list[pysam.AlignedSegment] = []
    current = None
    for read in reads:
        if read.query_name != current:
            if group:
                yield group
            group, current = [], read.query_name
        group.append(read)
    if group:
        yield group


def write_mate_tags(read: pysam.AlignedSegment, max_fragment_length: int) -> str:
    """Record mate topology on the read. Returns the topology for statistics."""
    topology = pair_topology(read)
    read.set_tag("mT", topology, value_type="Z")
    read.set_tag(
        "mc",
        read.next_reference_name if has_mapped_mate(read) else "*",
        value_type="Z",
    )
    read.set_tag("mD", mate_distance(read), value_type="i")
    read.set_tag("fL", fragment_length(read, max_fragment_length), value_type="i")
    return topology
