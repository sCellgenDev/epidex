"""Library profile: two diagnostic tables from one pass over a tagged BAM.

``--od-histogram``       distance from a read to its assigned cut site, per
                         mate. It should pile up at 0; the spread shows how well
                         the adapter-clip correction works.
``--rz-counts``          which restriction motif each read was assigned to, by
                         sample and epitope. AluI (AGCT) and HpyCH4V (TGCA)
                         should both be represented.

Tables are long-format, one row per combination with the count last. Reads are
counted whether or not they passed QC, with the rejection reason as a column:
a read with no motif either reached the cut-site test and found nothing
(``no_motif_nearby``) or never got there (``barcode_incomplete``, ``low_mapq``),
and only the first says anything about the digest. Base composition for the
sequence logo is taken from the FASTQ by the reports, not from here.
"""

from __future__ import annotations

import argparse
import csv
import multiprocessing
import sys
from collections import Counter

import pysam

from .regions import iter_region, plan

#: What a read with no tag of that kind is called in the tables, so a row is
#: never silently dropped.
MISSING = "none"


def _text(read: pysam.AlignedSegment, tag: str) -> str:
    """One aux-field scan, not two.

    ``has_tag`` followed by ``get_tag`` walks the aux fields twice for every
    tag on every read. Catching the miss costs nothing on the hit path, which
    is the common one for sm and ep.
    """
    try:
        return str(read.get_tag(tag))
    except KeyError:
        return MISSING


def _tag(read: pysam.AlignedSegment, tag: str):
    """The tag's value, or None -- for tags most reads do not carry."""
    try:
        return read.get_tag(tag)
    except KeyError:
        return None


def mate_of(read: pysam.AlignedSegment) -> str:
    """R1 / R2, or SE for a single-end run where the flags say neither."""
    if not read.is_paired:
        return "SE"
    return "R2" if read.is_read2 else "R1"


class Profile:
    """The three tables, as counters that can be summed across workers."""

    __slots__ = ("od", "rz")

    def __init__(self):
        #: (mate, motif, sample, epitope, verdict, oD) -> reads
        self.od: Counter[tuple] = Counter()
        #: (sample, epitope, motif, verdict) -> reads
        self.rz: Counter[tuple] = Counter()

    def add(self, read: pysam.AlignedSegment) -> None:
        # Flags before tags throughout: a flag is a bit on the record, a tag is
        # a walk along the aux fields, so every test that a flag can answer is
        # made first and the tag reads below it are ones the answer needs.
        if read.is_secondary or read.is_supplementary:
            return
        sample = _text(read, "sm")
        epitope = _text(read, "ep")
        mate = mate_of(read)

        # An unmapped read is its own verdict, decided here from the flag
        # rather than read from RR: it has no placement whose MAPQ or motif
        # could be judged. It stays in the table, as verdict=unmapped, so the
        # counts still sum to every primary record in the library.
        if read.is_unmapped:
            self.rz[(sample, epitope, MISSING, "unmapped")] += 1
        else:
            # The rejection reason, not a bare pass/fail. The tagger only looks
            # for a cut site on reads that are still passing, so a read with no
            # RZ tag either reached the test and found nothing
            # (verdict=no_motif_nearby) or never got there at all
            # (verdict=barcode_incomplete, low_mapq, ...). Collapsing those two
            # into "fail" would make the motif table useless as a digest
            # diagnostic: it would blame the enzymes for reads the barcode step
            # had already thrown out.
            verdict = "pass" if not read.is_qcfail else _text(read, "RR")
            motif = _tag(read, "RZ")
            if motif is None:
                self.rz[(sample, epitope, MISSING, verdict)] += 1
            else:
                motif = str(motif)
                self.rz[(sample, epitope, motif, verdict)] += 1
                distance = _tag(read, "oD")
                if distance is not None:
                    self.od[(mate, motif, sample, epitope, verdict,
                             int(distance))] += 1

    def merge(self, other: "Profile") -> None:
        self.od.update(other.od)
        self.rz.update(other.rz)


def _run_region(job):
    bam_path, region = job
    profile = Profile()
    with pysam.AlignmentFile(bam_path) as handle:
        for read in (iter_region(handle, region) if region else handle):
            profile.add(read)
    return profile


def collect(bam_path: str, processes: int = 1) -> Profile:
    """One profile over the whole file, contig-parallel where it can be.

    Falls back to a single pass when the BAM has no index or one worker was
    asked for, so the answer is identical rather than merely similar: every
    counter is a sum over reads and no read is counted twice.
    """
    regions = plan(bam_path, processes) if processes > 1 else None
    if not regions or len(regions) < 2:
        return _run_region((bam_path, None))

    jobs = [(bam_path, region) for region in regions]
    context = multiprocessing.get_context("spawn")
    with context.Pool(processes=min(processes, len(jobs))) as pool:
        parts = pool.map(_run_region, jobs)

    total = Profile()
    for part in parts:
        total.merge(part)
    return total


def _write(path: str, header: list[str], rows) -> int:
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(header)
        written = 0
        for row in rows:
            writer.writerow(row)
            written += 1
    return written


def write_od(profile: Profile, path: str) -> int:
    return _write(
        path,
        ["mate", "motif", "sample", "epitope", "verdict", "oD", "reads"],
        ([*key, profile.od[key]] for key in sorted(profile.od)),
    )


def write_rz(profile: Profile, path: str) -> int:
    return _write(
        path,
        ["sample", "epitope", "motif", "verdict", "reads"],
        ([*key, profile.rz[key]] for key in sorted(profile.rz)),
    )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="epidex-profile",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description="Cut-site distance and restriction motif tables from a "
                    "tagged BAM.",
    )
    parser.add_argument("--bam-in", required=True)
    parser.add_argument("--od-histogram", help="CSV: oD per mate")
    parser.add_argument("--rz-counts", help="CSV: motif counts per sample and epitope")
    parser.add_argument("--processes", type=int, default=1,
                        help="Contig groups scanned in parallel")
    args = parser.parse_args(argv)

    if not (args.od_histogram or args.rz_counts):
        parser.error("nothing to do: give at least one output path")

    profile = collect(args.bam_in, args.processes)

    if args.od_histogram:
        n = write_od(profile, args.od_histogram)
        print(f"oD histogram: {n:,} rows", file=sys.stderr)
    if args.rz_counts:
        n = write_rz(profile, args.rz_counts)
        print(f"motif counts: {n:,} rows", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
