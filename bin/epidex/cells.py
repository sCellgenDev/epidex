"""Cell whitelist: which barcodes are real enough to keep.

Computed once per experiment and genome and handed to every matrix builder, so
the looms, the h5ad files and the h5mu all contain exactly the same cells.
Building the filter inside each of them instead would let thresholds drift
apart between outputs that are supposed to be views of the same experiment.

Two thresholds, applied per modality:

chromatin  total counts summed across **all** epitopes. Per-epitope filtering
           would discard a cell with 30 counts in each of six epitopes, which
           is a perfectly good cell with 180 counts.
RNA        deduplicated UMI count: reads with a gene, duplicates already gone.

A barcode is judged in the modality it has signal in. gDNA and cDNA are
separate libraries joined on the cell barcode, and their barcode sets only
partly overlap, so requiring a cell to pass in both would throw away most of
the data rather than clean it up.

The counts come from the epitope split, which tallies them per cell while it
writes the 'all' BAMs (``epidex-range join-split --cell-counts``), rather than from reading those BAMs
back. That was 78.6M records re-read on one core for hg38 -- five minutes to
recompute a number the split already had in hand. The tally also records where
each count lands, and only counts the matrices will hold are compared with the
threshold: a cell is not kept on the strength of reads in blacklisted bins or
on contigs outside the chromosome set, which no matrix contains.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import sys
from collections import Counter
from pathlib import Path

#: The placement the matrices count; everything else is reported, not used.
IN_MATRIX = "matrix"


def read_cell_counts(paths: list[str]) -> tuple[Counter[str], Counter[str]]:
    """Per-cell counts the matrices will hold, and all counts by placement.

    Summed over every table given -- every epitope, sample and library of one
    experiment on one genome.
    """
    in_matrix: Counter[str] = Counter()
    by_placement: Counter[str] = Counter()
    for path in paths:
        opener = gzip.open if str(path).endswith(".gz") else open
        with opener(path, "rt", newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                count = int(row["count"])
                by_placement[row["placement"]] += count
                if row["placement"] == IN_MATRIX:
                    in_matrix[row["cell"]] += count
    return in_matrix, by_placement


def read_whitelist(path: str | Path | None) -> set[str] | None:
    """Load a whitelist; None means no filtering was requested."""
    if not path:
        return None
    with open(path) as handle:
        return {line.strip() for line in handle if line.strip()}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="epidex-cells",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description=__doc__.split("\n\n")[0],
    )
    parser.add_argument("--counts", nargs="+", required=True,
                        help="Per-cell count tables from epidex-split-epitope --cell-counts")
    parser.add_argument("--out", required=True, help="One barcode per line")
    parser.add_argument("--modality", choices=("epi", "rna"), default="epi")
    parser.add_argument("--min-count", type=int, required=True)
    parser.add_argument("--statistics")
    parser.add_argument("--species", nargs="*", default=[],
                        help="epidex-barnyard --cells tables: a barnyard barcode is kept only "
                             "on the genome it was called for")
    parser.add_argument("--genome", help="The genome this whitelist is for (with --species)")
    args = parser.parse_args(argv)

    totals, by_placement = read_cell_counts(args.counts)
    kept = sorted(barcode for barcode, n in totals.items() if n >= args.min_count)

    # A barnyard barcode belongs to one genome, or to none when it is mixed.
    # Its stray fragments on the other genome would otherwise make it a cell
    # there too.
    excluded_by_species = 0
    if args.species and args.genome:
        from .barnyard import species_by_cell
        species = species_by_cell(args.species, args.genome)
        before = len(kept)
        kept = [b for b in kept if b not in species or species[b]["call"] == args.genome]
        excluded_by_species = before - len(kept)

    with open(args.out, "w") as handle:
        handle.writelines(f"{barcode}\n" for barcode in kept)

    stats = {
        "modality": args.modality,
        "min_count": args.min_count,
        "barcodes_seen": len(totals),
        "barcodes_kept": len(kept),
        "counts_total": int(sum(totals.values())),
        "counts_kept": int(sum(totals[b] for b in kept)),
    }
    if args.species:
        stats["barcodes_excluded_by_species_call"] = excluded_by_species
    # What the threshold did NOT see, by reason, so the gap between a cell's
    # reads and its matrix counts is accounted for rather than silent.
    for placement, count in sorted(by_placement.items()):
        if placement != IN_MATRIX:
            stats[f"counts_{placement}"] = int(count)
    if args.statistics:
        import yaml
        with open(args.statistics, "w") as handle:
            yaml.safe_dump({"cell_whitelist": stats}, handle, default_flow_style=False)
    print(f"{len(kept)} of {len(totals)} barcodes pass {args.modality} "
          f">= {args.min_count}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
