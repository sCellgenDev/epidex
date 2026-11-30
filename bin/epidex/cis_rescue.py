"""Second pass over an aligned chunk: place religated-looking pairs together.

The aligner's secondary alignments are needed to tell whether a ``trans`` pair
could sit on one contig, but asking the first pass for them (``--secondary=yes``)
reorders minimap2's own primaries and shifts counts. So the first pass is left
as it is, and only pairs that look trans are aligned again, here, before the
tagger:

1. Pick out the pairs whose two mapped primaries sit on different contigs.
2. Align only those, with secondaries, against the same index.
3. Take the best-scoring *cis* reading of each pair, kept only if it gives up
   nothing against what the aligner emitted (:func:`epidex.pairs.find_cis_rescue`).
4. Rewrite those mates onto that reading and tag them ``mR``/``mQ``.

``--min-margin`` keeps pairs that sit equally well in two places where the
aligner put them. Reads this stage does not rescue keep their alignment
exactly; in single-cell runs only the PCR-duplicate bit of their group can
change, because duplicate ranking is per cut site and barcode.
"""

from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
import tempfile
from collections import Counter
from dataclasses import dataclass

import pysam

from .pairs import (
    DEFAULT_LOCUS_WINDOW,
    RESCUE_MARGIN_TAG,
    RESCUE_TAG,
    find_cis_rescue,
    name_groups,
)

#: A read whose commonest 2-mer covers more than this fraction of it is not
#: re-aligned. Such a read matches thousands of places equally well, so it can
#: never clear --min-margin -- but asking minimap2 for ten secondaries on it is
#: its worst case, because every high-frequency seed has to be chained.
#:
#: Measured on trans reads: the 99th percentile of dinucleotide dominance is
#: 0.376 on hg38/mm10 and 0.322 on AmexG, so 0.5 is far above anything genuine.
#: It matters because the fraction of junk is wildly library-dependent -- 1.3%
#: of AmexG trans reads exceed 0.30 against 27.0% of a mouse bulk library's, and over 10% of
#: that library's are PURE dinucleotide repeats. Unfiltered, that library spent 50
#: minutes re-aligning 15,879 pairs while AmexG did 160,591 in 11.
DEFAULT_MAX_DINUCLEOTIDE_FRACTION = 0.5

#: How many alternatives to ask minimap2 for. Measured on hg38 trans pairs:
#: -N 5 finds 17,593 rescues, -N 6 18,632, -N 10 24,543, -N 20 32,627, for
#: 100s, 103s, 108s and 128s of alignment. 10 is where the curve stops being
#: cheap.
DEFAULT_MAX_ALTERNATIVES = 10

_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


@dataclass(frozen=True)
class Placement:
    """A whole record's worth of where a mate goes, lifted off the re-alignment."""

    contig: str
    start: int
    cigar: str
    is_reverse: bool
    mapping_quality: int
    score: int | None
    edit_distance: int | None


def _placement(record: pysam.AlignedSegment) -> Placement:
    return Placement(
        contig=record.reference_name,
        start=record.reference_start,
        cigar=record.cigarstring,
        is_reverse=bool(record.is_reverse),
        mapping_quality=int(record.mapping_quality),
        score=int(record.get_tag("AS")) if record.has_tag("AS") else None,
        edit_distance=int(record.get_tag("NM")) if record.has_tag("NM") else None,
    )


def _record_at(records, is_read1: bool, contig: str, start: int):
    """The re-aligned record that sits exactly where the rescue says it does."""
    for record in records:
        if record.is_unmapped or record.is_supplementary:
            continue
        if bool(record.is_read1) != is_read1:
            continue
        if record.reference_name == contig and record.reference_start == start:
            return record
    return None


# ---------------------------------------------------------------------------
# 1. what to re-align
# ---------------------------------------------------------------------------


def dinucleotide_fraction(sequence: str) -> float:
    """Fraction of a read covered by its single commonest 2-mer.

    ~0.06 for random sequence, 1.0 for a pure dinucleotide or homopolymer run.
    Cheap enough to run on every candidate: one pass and a dict.
    """
    if not sequence or len(sequence) < 4:
        return 1.0
    counts: Counter[str] = Counter()
    for index in range(len(sequence) - 1):
        counts[sequence[index:index + 2]] += 1
    return max(counts.values()) / (len(sequence) - 1)


def looks_trans(group) -> bool:
    """Both mates mapped, as primaries, on different contigs."""
    one = next((r for r in group
                if r.is_read1 and not r.is_secondary and not r.is_supplementary
                and not r.is_unmapped), None)
    other = next((r for r in group
                  if r.is_read2 and not r.is_secondary and not r.is_supplementary
                  and not r.is_unmapped), None)
    return one is not None and other is not None \
        and one.reference_id != other.reference_id


def write_candidates(bam_in: str, r1_path: str, r2_path: str, threads: int = 1,
                     max_dinucleotide: float = DEFAULT_MAX_DINUCLEOTIDE_FRACTION,
                     ) -> tuple[int, int]:
    """Write the trans-looking pairs out as FASTQ. Returns (pairs, skipped).

    The sequence is written in the orientation it was read in, not the
    orientation the aligner stored it in, so the second alignment sees exactly
    what the first one did.

    A pair is skipped when either mate is too low-complexity to place: it cannot
    pass --min-margin, and it is the case that makes minimap2 crawl. Both mates
    of a pair are written or neither, so the two FASTQs stay in lockstep --
    minimap2 reads them positionally and a missing mate would shift every
    pair after it.
    """
    pairs = skipped = 0
    with pysam.AlignmentFile(bam_in, "rb", check_sq=False, threads=threads) as infile, \
         open(r1_path, "w") as first, open(r2_path, "w") as second:
        for group in name_groups(infile):
            if not looks_trans(group):
                continue
            mates = {}
            for record in group:
                if record.is_secondary or record.is_supplementary:
                    continue
                sequence = record.get_forward_sequence()
                if not sequence:
                    continue
                mates[bool(record.is_read1)] = (record, sequence)
            if len(mates) != 2:
                continue
            if max_dinucleotide < 1.0 and any(
                dinucleotide_fraction(sequence) > max_dinucleotide
                for _record, sequence in mates.values()
            ):
                skipped += 1
                continue
            for is_read1, (record, sequence) in mates.items():
                handle = first if is_read1 else second
                qualities = record.get_forward_qualities()
                quality = "".join(chr(q + 33) for q in qualities) if qualities \
                    else "I" * len(sequence)
                handle.write(f"@{record.query_name}\n{sequence}\n+\n{quality}\n")
            pairs += 1
    return pairs, skipped


# ---------------------------------------------------------------------------
# 2-3. re-align and decide
# ---------------------------------------------------------------------------


def align(index: str, r1_path: str, r2_path: str, bam_out: str, threads: int,
          max_alternatives: int, split_prefix: str | None = None,
          extra: str = "") -> None:
    """minimap2 over the candidates, with its near-misses kept this time."""
    command = ["minimap2", "-ax", "sr", "-t", str(threads),
               "--secondary=yes", "-N", str(max_alternatives)]
    if split_prefix:
        command += ["--split-prefix", split_prefix]
    if extra:
        command += extra.split()
    command += [index, r1_path, r2_path]

    with open(bam_out, "wb") as handle:
        aligner = subprocess.Popen(command, stdout=subprocess.PIPE)
        view = subprocess.Popen(
            ["samtools", "view", "-@", str(threads), "-bh", "-"],
            stdin=aligner.stdout, stdout=handle,
        )
        aligner.stdout.close()
        view_status = view.wait()
        align_status = aligner.wait()
    # The aligner's own status, not the reader's: a killed minimap2 says
    # nothing on the way out and would otherwise surface as samtools failing
    # to read a header, which names the wrong program.
    if align_status != 0:
        message = f"minimap2 exited {align_status}"
        if align_status == 137:
            message += " -- killed, it needs more memory than this task reserved"
        raise SystemExit(message)
    if view_status != 0:
        raise SystemExit(f"samtools view exited {view_status}")


def decide(bam: str, min_margin: int, min_score: int, locus_window: int,
           threads: int = 1) -> tuple[dict, Counter]:
    """query name -> (rescue, R1 placement, R2 placement) for the pairs kept."""
    kept, stats = {}, Counter()
    with pysam.AlignmentFile(bam, "rb", check_sq=False, threads=threads) as infile:
        for group in name_groups(infile):
            rescue = find_cis_rescue(group, locus_window=locus_window)
            if rescue is None:
                stats["no_free_cis_reading"] += 1
                continue
            stats["cis_reading_found"] += 1
            if rescue.margin < min_margin:
                stats["rejected_low_margin"] += 1
                continue
            if rescue.score < min_score:
                stats["rejected_low_score"] += 1
                continue
            one = _record_at(group, True, rescue.contig, rescue.read1_start)
            other = _record_at(group, False, rescue.contig, rescue.read2_start)
            if one is None or other is None:
                stats["rejected_no_record"] += 1
                continue
            kept[group[0].query_name] = (rescue, _placement(one), _placement(other))
            stats[f"accepted_{rescue.label}"] += 1
    return kept, stats


# ---------------------------------------------------------------------------
# 4. rewrite
# ---------------------------------------------------------------------------


def relocate(read: pysam.AlignedSegment, target: Placement, tid: int) -> None:
    """Move one record onto the rescued placement, in place.

    The mate fields are deliberately not filled in here: ``samtools fixmate``
    runs on this stream in TAG_CHUNK and derives RNEXT, PNEXT, TLEN and MC from
    the records themselves, which is the only way they can be right after a
    move.
    """
    if bool(read.is_reverse) != target.is_reverse:
        # The stored sequence is in reference orientation, so a strand change
        # has to flip it. Setting the sequence clears the qualities in pysam,
        # so they are saved first and restored after.
        sequence = read.query_sequence
        qualities = read.query_qualities
        read.query_sequence = sequence.translate(_COMPLEMENT)[::-1]
        read.query_qualities = qualities[::-1] if qualities is not None else None
        read.is_reverse = target.is_reverse

    read.reference_id = tid
    read.reference_start = target.start
    read.cigarstring = target.cigar
    read.mapping_quality = target.mapping_quality
    if target.score is not None:
        read.set_tag("AS", target.score, value_type="i")
    if target.edit_distance is not None:
        read.set_tag("NM", target.edit_distance, value_type="i")
    # Both are about to be recomputed by fixmate; leaving the old values would
    # assert something false in between.
    read.template_length = 0
    read.is_proper_pair = False


def rewrite(bam_in: str, bam_out: str, kept: dict, threads: int = 1,
            write_mode: str = "wb") -> Counter:
    """Stream the chunk through, moving and tagging the pairs that were kept."""
    stats: Counter = Counter()
    with pysam.AlignmentFile(bam_in, "rb", check_sq=False, threads=threads) as infile, \
         pysam.AlignmentFile(bam_out, write_mode, template=infile,
                             threads=threads) as outfile:
        tids = {}
        for read in infile:
            decision = kept.get(read.query_name)
            if decision is None:
                outfile.write(read)
                continue
            rescue, one, other = decision
            # A supplementary record describes a chimeric part of an alignment
            # that no longer exists. Keeping it would leave the file asserting
            # two incompatible placements for one read.
            if read.is_supplementary or read.is_secondary:
                stats["dropped_stale_alignment"] += 1
                continue
            target = one if read.is_read1 else other
            tid = tids.get(target.contig)
            if tid is None:
                tid = tids[target.contig] = infile.get_tid(target.contig)
            if tid < 0:
                # The re-alignment named a contig this chunk's header does not
                # have. That can only be a mismatched index, and silently
                # writing the read where it was would hide it.
                raise SystemExit(
                    f"{target.contig} is not in the alignment header -- the "
                    "index used for the rescue is not the one used to align"
                )
            if (read.reference_name != target.contig
                    or read.reference_start != target.start):
                stats["relocated"] += 1
                stats["relocated_counted_mate"] += bool(read.is_read1)
            relocate(read, target, tid)
            read.set_tag(RESCUE_TAG, rescue.label, value_type="Z")
            read.set_tag(RESCUE_MARGIN_TAG, rescue.margin, value_type="i")
            stats["tagged"] += 1
            outfile.write(read)
    return stats


# ---------------------------------------------------------------------------


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="epidex-cisrescue",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description="Re-align trans-looking pairs and place them together when "
                    "that costs no alignment score.",
    )
    parser.add_argument("--bam-in", required=True,
                        help="Name-grouped aligner output for one chunk")
    parser.add_argument("--bam-out", required=True)
    parser.add_argument("--index", required=True, help="The same .mmi used to align")
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--max-alternatives", type=int,
                        default=DEFAULT_MAX_ALTERNATIVES,
                        help="minimap2 -N for the second alignment")
    parser.add_argument("--min-margin", type=int, default=0,
                        help="Reject a rescue unless it beats the best rival cis "
                             "reading of the same pair by this much alignment "
                             "score. 0 accepts a pair that sits equally well "
                             "somewhere else; see the module docstring.")
    parser.add_argument("--min-score", type=int, default=0,
                        help="Reject a rescue whose winning pair scores less than "
                             "this in total, both mates together.")
    parser.add_argument("--max-dinucleotide-fraction", type=float,
                        default=DEFAULT_MAX_DINUCLEOTIDE_FRACTION,
                        help="Skip a pair when either mate's commonest 2-mer covers "
                             "more than this fraction of it. Such a read cannot pass "
                             "--min-margin and is minimap2's worst case. 1.0 "
                             "disables the filter.")
    parser.add_argument("--locus-window", type=int, default=DEFAULT_LOCUS_WINDOW,
                        help="Two placements of a mate closer than this are the "
                             "same locus, not rival readings")
    parser.add_argument("--split-prefix",
                        help="minimap2 --split-prefix, for a multi-part index")
    parser.add_argument("--minimap2-args", default="",
                        help="Extra flags for the second alignment")
    parser.add_argument("--statistics", help="Path to write a YAML summary")
    parser.add_argument("--workdir", help="Where to put the intermediate FASTQ and "
                                          "BAM (default: a temporary directory)")
    args = parser.parse_args(argv)

    workdir = args.workdir or tempfile.mkdtemp(prefix="cisrescue.")
    os.makedirs(workdir, exist_ok=True)
    r1_path = os.path.join(workdir, "candidates_R1.fq")
    r2_path = os.path.join(workdir, "candidates_R2.fq")
    realigned = os.path.join(workdir, "candidates.bam")

    stats: Counter = Counter()
    try:
        candidates, skipped = write_candidates(
            args.bam_in, r1_path, r2_path, args.threads,
            args.max_dinucleotide_fraction)
        stats["candidate_trans_pairs"] = candidates
        stats["skipped_low_complexity"] = skipped
        print(f"trans-looking pairs to re-align: {candidates:,} "
              f"({skipped:,} skipped as low-complexity)", file=sys.stderr)

        if candidates:
            align(args.index, r1_path, r2_path, realigned, args.threads,
                  args.max_alternatives, args.split_prefix, args.minimap2_args)
            kept, decided = decide(realigned, args.min_margin, args.min_score,
                                   args.locus_window, args.threads)
            stats.update(decided)
        else:
            kept = {}
        stats.update(rewrite(args.bam_in, args.bam_out, kept, args.threads))
    finally:
        if not args.workdir:
            shutil.rmtree(workdir, ignore_errors=True)

    for key in sorted(stats):
        print(f"  {key}: {stats[key]:,}", file=sys.stderr)
    if args.statistics:
        import yaml
        with open(args.statistics, "w") as handle:
            yaml.safe_dump({"cis_rescue": dict(stats)}, handle,
                           default_flow_style=False, sort_keys=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
