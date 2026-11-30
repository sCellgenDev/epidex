"""Call the species of every barcode in a library's barnyard wells.

epidex-split-species counted, per chunk, the fragments of each barcode that
aligned confidently (MAPQ at or above the threshold) to each member genome.
Summed over the library, a barcode's majority genome and the fraction of its
fragments there give the call:

    <genome>   the majority fraction is at least --min-fraction
    mixed      it is not, and the barcode has at least --min-fragments
               fragments: two cells of different species shared a barcode
    uncertain  it is not, and there are too few fragments to tell

`confidence` is the lower end of the 95 % Wilson interval of the majority
fraction: how far the call could fall with this many fragments. A barcode
with 20 fragments all on hg38 has fraction 1.0 but confidence 0.84; one with
2,000 has 0.998.

The per-genome whitelists keep a barnyard barcode only on the genome it is
called for, so a mixed barcode is in no matrix, and a mouse cell's few
fragments that align to hg38 do not make it a human cell as well. The tables
keep every barcode.

With two species, heterotypic doublets (one cell of each) are visible and
homotypic ones are not. If a fraction p of the called cells is one species
and q the other, the observed mixed rate m estimates a total doublet rate of
about m / (2pq).
"""

from __future__ import annotations

import argparse
import csv
import gzip
import math
import sys
from collections import defaultdict

from .core import JOINT_SEPARATOR, TAG_DELIMITER, TAG_MISSING_VALUE
from .split_species import FRAGMENTS

MIXED = "mixed"
UNCERTAIN = "uncertain"


def wilson_lower(successes: int, total: int, z: float = 1.96) -> float:
    """Lower bound of the Wilson score interval for successes / total."""
    if total == 0:
        return 0.0
    p = successes / total
    denominator = 1 + z * z / total
    centre = p + z * z / (2 * total)
    spread = z * math.sqrt(p * (1 - p) / total + z * z / (4 * total * total))
    return max(0.0, (centre - spread) / denominator)


def read_counts(paths: list[str]):
    """barcode -> {well, genome -> sample, fragments by genome, ligations by epitope and genome}."""
    cells: dict[str, dict] = {}
    for path in paths:
        with gzip.open(path, "rt", newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                barcode = row["barcode"]
                if barcode == TAG_MISSING_VALUE:
                    continue
                cell = cells.setdefault(barcode, {
                    "well": row["well"], "samples": {},
                    "fragments": defaultdict(int), "epitopes": defaultdict(lambda: defaultdict(int)),
                })
                genome = row["genome"]
                cell["samples"][genome] = row["sample"]
                count = int(row["count"])
                if row["epitope"] == FRAGMENTS:
                    cell["fragments"][genome] += count
                elif row["epitope"] != TAG_MISSING_VALUE:
                    cell["epitopes"][row["epitope"]][genome] += count
    return cells


def call(fragments: dict[str, int], members: list[str], min_fraction: float,
         min_fragments: int) -> tuple[str, str, float, float, int]:
    """(call, majority genome, fraction, confidence, total)."""
    total = sum(fragments.get(g, 0) for g in members)
    if total == 0:
        return UNCERTAIN, members[0], 0.0, 0.0, 0
    majority = max(members, key=lambda g: (fragments.get(g, 0), -members.index(g)))
    top = fragments.get(majority, 0)
    fraction = top / total
    confidence = wilson_lower(top, total)
    if fraction >= min_fraction:
        verdict = majority
    elif total >= min_fragments:
        verdict = MIXED
    else:
        verdict = UNCERTAIN
    return verdict, majority, fraction, confidence, total


def species_by_cell(paths: list[str], genome: str) -> dict[str, dict[str, str]]:
    """cell id on `genome` -> its row, from epidex-barnyard --cells tables.

    Keyed by the id the barcode has in that genome's matrices, so the whitelist
    and the h5mu can look their own cells up directly.
    """
    found: dict[str, dict[str, str]] = {}
    for path in paths:
        with gzip.open(path, "rt", newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                cell_id = row.get(f"cell_id_{genome}")
                if cell_id:
                    found[cell_id] = row
    return found


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="epidex-barnyard",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description=__doc__.split("\n\n")[0],
    )
    parser.add_argument("--counts", nargs="+", required=True, help="epidex-split-species --counts tables")
    parser.add_argument("--members", required=True, help="The hybrid's genomes, '+'-joined")
    parser.add_argument("--library", required=True,
                        help="The library name, which is the first field of every cell id (CB)")
    parser.add_argument("--min-fraction", type=float, default=0.9)
    parser.add_argument("--min-fragments", type=int, default=100,
                        help="Fewer, and a barcode below --min-fraction is 'uncertain' rather "
                             "than 'mixed'; also the floor for the rates in --statistics")
    parser.add_argument("--cells", required=True, help="Per-barcode species table (.tsv.gz)")
    parser.add_argument("--epitopes", required=True, help="Per barcode and epitope (.tsv.gz)")
    parser.add_argument("--statistics")
    args = parser.parse_args(argv)

    members = [m for m in args.members.split(JOINT_SEPARATOR) if m]
    cells = read_counts(args.counts)

    header = (["library", "barcode", "well", "call", "fraction", "confidence", "fragments"]
              + [f"fragments_{g}" for g in members] + [f"cell_id_{g}" for g in members])
    epitope_header = (["library", "barcode", "epitope", "call", "ligations"]
                      + [f"ligations_{g}" for g in members] + ["fraction_in_call"])
    tally = defaultdict(int)
    called_by_genome = defaultdict(int)
    with gzip.open(args.cells, "wt", newline="") as out, \
            gzip.open(args.epitopes, "wt", newline="") as out_epi:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer_epi = csv.writer(out_epi, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer_epi.writerow(epitope_header)
        for barcode in sorted(cells):
            cell = cells[barcode]
            verdict, majority, fraction, confidence, total = call(
                cell["fragments"], members, args.min_fraction, args.min_fragments)
            # The rates describe barcodes deep enough to be cells; the
            # background's handful of fragments would swamp them.
            if total < args.min_fragments:
                tally["below_min_fragments"] += 1
            else:
                tally[verdict if verdict == MIXED else "called"] += 1
                if verdict != MIXED:
                    called_by_genome[verdict] += 1
            # The cell id each genome's matrices would give this barcode: the
            # sample differs between genomes when the well holds one per genome.
            ids = [TAG_DELIMITER.join([args.library,
                                       cell["samples"].get(g, TAG_MISSING_VALUE), barcode])
                   if g in cell["samples"] else "" for g in members]
            writer.writerow([args.library, barcode, cell["well"], verdict,
                             f"{fraction:.4f}", f"{confidence:.4f}", total]
                            + [cell["fragments"].get(g, 0) for g in members] + ids)
            for epitope in sorted(cell["epitopes"]):
                by_genome = cell["epitopes"][epitope]
                ligations = sum(by_genome.values())
                share = by_genome.get(verdict if verdict in members else majority, 0)
                writer_epi.writerow([args.library, barcode, epitope, verdict, ligations]
                                    + [by_genome.get(g, 0) for g in members]
                                    + [f"{share / ligations:.4f}" if ligations else "0"])

    decided = tally["called"] + tally[MIXED]
    mixed_rate = tally[MIXED] / decided if decided else 0.0
    stats = {
        "members": members,
        "min_fraction": args.min_fraction,
        "min_fragments": args.min_fragments,
        "barcodes": len(cells),
        "barcodes_below_min_fragments": tally["below_min_fragments"],
        "barcodes_called": tally["called"],
        "barcodes_mixed": tally[MIXED],
        "called_by_genome": {g: int(called_by_genome[g]) for g in members},
        "mixed_rate": round(mixed_rate, 4),
    }
    if len(members) == 2 and tally["called"]:
        p = called_by_genome[members[0]] / tally["called"]
        q = 1 - p
        if p * q > 0:
            stats["doublet_rate_estimate"] = round(min(1.0, mixed_rate / (2 * p * q)), 4)
    if args.statistics:
        import yaml
        with open(args.statistics, "w") as handle:
            yaml.safe_dump({"barnyard": stats}, handle, default_flow_style=False, sort_keys=False)
    print(f"{tally['called']} called, {tally[MIXED]} mixed of {decided} barcodes with "
          f">= {args.min_fragments} fragments, {len(cells)} in all ({', '.join(f'{g} {called_by_genome[g]}' for g in members)})",
          file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
