"""Per-barcode read statistics and read fate from a merged tagged BAM.

Emits one row per (sample, cell barcode, well, epitope1, epitope2) with four counts:

``total_reads``   demultiplexed successfully (OK = 1)
``mapped_reads``  also aligned
``valid_reads``   also survived alignment QC
``unique_reads``  also not a PCR duplicate

Every count is of fragments: in paired-end mode one record per pair is counted
(:func:`~epidex.pairs.represents_fragment`), so the columns mean the same
thing in every read mode. A fragment carries two ligations, so per epitope it
counts once for each end that names that epitope.

Keeping the two epitopes in separate columns means homotone/heterotone
filtering stays a downstream decision rather than being baked in here.

The optional fate table (``--fate-out``) follows every fragment, failed ones
included, to where it stopped: its barcode class (complete, one DPM missing,
no DPM, cell barcode incomplete), its outcome (the first failure, or
``duplicate``/``pass``) and its mate topology. That is what the read-fate
figure is drawn from; the tag statistics cannot provide it, because they count
records and test alignment before the barcode.

Which barcode slots identify the cell is read from the adapter config rather
than hardcoded as ``BC[1:4]``: that slice is only correct for one particular
layout, and silently mislabels every fragment under any other.

The ``barcode`` column is the cell barcode as CB carries it, Round 1 first
(``196294339``). A library without cell rounds (bulk) has its Round 3 tag
alone there (``308``), the library-complexity tag. ``well`` is the plate position of the Round 1 tag,
``.`` where the kit has no plate.
"""

from __future__ import annotations

import argparse
import csv
from collections import Counter
from pathlib import Path

import pysam

from .config import AdapterConfig
from .core import (CELL_BARCODE_CATEGORIES, EPITOPE_PAIR_DELIMITER, NO_TARGET,
                   TAG_DELIMITER, TAG_MISSING_VALUE, UNWRITTEN_TAG_CATEGORIES)
from .counting import alignment_passes
from .pairs import RESCUE_TAG, represents_fragment
from .regions import Region, iter_region, plan

#: Barcode categories that identify the antibody or the ligation, not the cell.
NON_CELL_CATEGORIES = ("DPM", "LIGTAG")


def cell_slot_indices(config: AdapterConfig) -> list[int]:
    """Positions within the BC tag that make up the cell barcode."""
    return [
        index
        for index, (_mate, category, _i) in enumerate(config.barcode_layout)
        if category not in NON_CELL_CATEGORIES
    ]


class BarcodeColumns:
    """The ``barcode`` and ``well`` columns of a BC value, memoised per BC."""

    def __init__(self, config: AdapterConfig):
        self.config = config
        self.slots = cell_slot_indices(config)
        self.has_rounds = any(category in CELL_BARCODE_CATEGORIES
                              for _mate, category, _i in config.barcode_layout)
        self._cache: dict[str, tuple[str, str]] = {}

    def __call__(self, read: pysam.AlignedSegment) -> tuple[str, str]:
        if not read.has_tag("BC"):
            return "Unknown", TAG_MISSING_VALUE
        barcode = str(read.get_tag("BC"))
        found = self._cache.get(barcode)
        if found is None:
            found = self._cache[barcode] = self._resolve(barcode)
        return found

    def _resolve(self, barcode: str) -> tuple[str, str]:
        values = barcode.split(TAG_DELIMITER)
        if not self.has_rounds:
            text = TAG_DELIMITER.join(values[i] for i in self.slots if i < len(values))
            return text or "Unknown", TAG_MISSING_VALUE
        fragment = self.config.fragment_from_slots({
            slot: (None if value == TAG_MISSING_VALUE else value)
            for slot, value in zip(self.config.barcode_layout, values)
        })
        return fragment.cell_barcode, fragment.meta_value("WELL") or TAG_MISSING_VALUE


FATE_COLUMNS = ("sample", "epitope1", "epitope2", "barcode", "outcome", "topology")


def barcode_class(read: pysam.AlignedSegment, config: AdapterConfig) -> str:
    """What the demultiplexer resolved, by the slots of the BC tag.

    ``cell_barcode_incomplete`` when any non-DPM slot (the cell barcode and the
    LIGTAG) is missing, whatever the DPMs did; otherwise ``no_dpm``,
    ``dpm1_missing``, ``dpm2_missing`` or ``complete`` by the two DPM slots.

    The LIGTAG has no field in BC, so its absence is read off the verdict
    instead: a read that failed demultiplexing (OK:0) although every BC field
    that could fail it resolved can only have lost a slot BC does not carry.
    """
    if not read.has_tag("BC"):
        return "cell_barcode_incomplete"
    values = str(read.get_tag("BC")).split(TAG_DELIMITER)
    dpm_found = []
    for index, (_mate, category, _i) in enumerate(config.barcode_layout):
        found = index < len(values) and values[index] != TAG_MISSING_VALUE
        if category == "DPM":
            dpm_found.append(found)
        elif category not in config.optional_tags and not found:
            return "cell_barcode_incomplete"
    if len(dpm_found) < 2 or all(dpm_found):
        verdict = "complete" if all(dpm_found) else "no_dpm"
    elif not any(dpm_found):
        verdict = "no_dpm"
    else:
        verdict = "dpm1_missing" if not dpm_found[0] else "dpm2_missing"
    if _lost_unwritten_slot(read, config, verdict):
        return "cell_barcode_incomplete"
    return verdict


def _lost_unwritten_slot(read: pysam.AlignedSegment, config: AdapterConfig,
                         verdict: str) -> bool:
    """Whether an OK:0 read can only have failed on a slot BC does not carry."""
    unwritten = [category for _m, category, _i in config.indexed_layout
                 if category in UNWRITTEN_TAG_CATEGORIES
                 and category not in config.optional_tags]
    if not unwritten or (read.has_tag("OK") and read.get_tag("OK") == 1):
        return False
    if config.has_umi and not read.has_tag("RX"):
        return False
    return verdict == "complete" or (
        config.allow_one_dpm and verdict in ("dpm1_missing", "dpm2_missing"))


def fragment_outcome(read: pysam.AlignedSegment, mapq_threshold: int) -> str:
    """Where a fragment stopped, in the order the pipeline applies its tests:
    the barcode first, then the alignment, the tagger's QC, MAPQ, duplicates."""
    if not read.has_tag("OK") or read.get_tag("OK") != 1:
        return str(read.get_tag("RR")) if read.has_tag("RR") else "barcode_incomplete"
    if read.is_unmapped:
        return "unmapped"
    if read.is_qcfail:
        return str(read.get_tag("RR")) if read.has_tag("RR") else "unknown"
    if read.mapping_quality < mapq_threshold:
        return "below_mapq"
    return "duplicate" if read.is_duplicate else "pass"


def fragment_topology(read: pysam.AlignedSegment) -> str:
    """``cis``, ``trans`` or ``single`` from the mate tags, ``rescued`` for a
    pair cis rescue moved from trans to cis, empty for single-end reads."""
    if not read.has_tag("mT"):
        return ""
    if read.has_tag(RESCUE_TAG):
        return "rescued"
    return str(read.get_tag("mT"))


def collect(
    bam_path: str,
    config: AdapterConfig,
    mapq_threshold: int = 0,
    threads: int = 1,
    region: Region | None = None,
) -> tuple[dict[tuple[str, ...], Counter], Counter]:
    """Count one region of the BAM, or all of it when ``region`` is None.

    Returns the per-barcode rows and the fate table. Every row is a Counter
    and nothing here looks across contigs, so the regions' results sum to
    exactly the serial answer.
    """
    barcode_columns = BarcodeColumns(config)
    rows: dict[tuple[str, str, str, str, str], Counter] = {}
    fate: Counter = Counter()

    with pysam.AlignmentFile(bam_path, threads=threads) as handle:
        for read in (iter_region(handle, region) if region else handle):
            if read.is_secondary or read.is_supplementary:
                continue
            if not represents_fragment(read):
                continue

            sample = str(read.get_tag("sm")) if read.has_tag("sm") else (
                str(read.get_tag("LB")) if read.has_tag("LB") else "Unknown"
            )
            epitopes = (
                str(read.get_tag("ep")).split(EPITOPE_PAIR_DELIMITER)
                if read.has_tag("ep") else [NO_TARGET]
            )
            first = epitopes[0]
            second = epitopes[1] if len(epitopes) > 1 else epitopes[0]

            fate[(sample, first, second, barcode_class(read, config),
                  fragment_outcome(read, mapq_threshold), fragment_topology(read))] += 1
            if not read.has_tag("OK") or read.get_tag("OK") != 1:
                continue

            key = (sample, *barcode_columns(read), first, second)
            counts = rows.setdefault(key, Counter())
            counts["total"] += 1
            # Between total and valid: an aligned read that has not yet been
            # asked to clear mapq_threshold, the cut-site test or any other QC.
            # Without it the gap between the two columns cannot be attributed.
            if not read.is_unmapped:
                counts["mapped"] += 1
            # A duplicate is a valid alignment that happens to have been seen
            # before: it belongs in valid_reads but not in unique_reads.
            if alignment_passes(read, mapq_threshold, allow_duplicates=True):
                counts["valid"] += 1
                if not read.is_duplicate:
                    counts["unique"] += 1
    return rows, fate


def _collect_region(job):
    bam_path, config_path, mapq_threshold, region = job
    config = AdapterConfig.from_file(config_path)
    return collect(bam_path, config, mapq_threshold, threads=1, region=region)


def collect_parallel(
    bam_path: str,
    config_path: str,
    mapq_threshold: int = 0,
    processes: int = 1,
) -> tuple[dict[tuple[str, ...], Counter], Counter]:
    """Count every region in its own process and add the results together.

    Falls back to one pass when the BAM has no index or one worker was asked
    for, so behaviour is identical rather than merely similar.
    """
    import multiprocessing

    regions = plan(bam_path, processes)
    if not regions or len(regions) < 2:
        return collect(bam_path, AdapterConfig.from_file(config_path),
                       mapq_threshold, threads=processes)

    jobs = [(bam_path, config_path, mapq_threshold, region) for region in regions]
    context = multiprocessing.get_context("spawn")
    with context.Pool(processes=min(processes, len(jobs))) as pool:
        parts = pool.map(_collect_region, jobs)

    merged: dict[tuple[str, ...], Counter] = {}
    fate: Counter = Counter()
    for part_rows, part_fate in parts:
        fate.update(part_fate)
        for key, counts in part_rows.items():
            if key in merged:
                merged[key].update(counts)
            else:
                merged[key] = counts
    return merged, fate


def write_csv(rows: dict[tuple[str, ...], Counter], path: str | Path) -> None:
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow([
            "sample", "barcode", "well", "epitope1", "epitope2",
            "total_reads", "mapped_reads", "valid_reads", "unique_reads",
        ])
        for key in sorted(rows):
            counts = rows[key]
            writer.writerow([*key, counts["total"], counts["mapped"],
                             counts["valid"], counts["unique"]])


def write_fate_csv(fate: Counter, path: str | Path) -> None:
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow([*FATE_COLUMNS, "fragments"])
        for key in sorted(fate):
            writer.writerow([*key, fate[key]])


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="epidex-readstats",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description=__doc__.split("\n\n")[0],
    )
    parser.add_argument("--bam-in", required=True)
    parser.add_argument("--config", required=True, help="Adapter configuration .txt")
    parser.add_argument("--out", required=True, help="Output CSV")
    parser.add_argument("--fate-out", help="Optional read-fate CSV: fragments by "
                        "barcode class, outcome and mate topology")
    parser.add_argument("--min-mapping-quality", type=int, default=0)
    parser.add_argument("--threads", type=int, default=1,
                        help="Worker processes. The counting loop is Python, so "
                             "this splits the BAM by contig rather than only "
                             "handing threads to the decompressor.")
    args = parser.parse_args(argv)

    rows, fate = collect_parallel(
        args.bam_in, args.config, args.min_mapping_quality, args.threads
    )
    write_csv(rows, args.out)
    if args.fate_out:
        write_fate_csv(fate, args.fate_out)
    print(f"{len(rows)} sample/barcode/epitope combinations written")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
