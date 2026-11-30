"""Split demultiplexed reads by the reference genome they belong to.

In a multi-species library the genome is encoded in the barcode: the "Well to
genome" sheet maps a well (and therefore a Round 1 tag) to a reference. Splitting
here, straight after demultiplexing, means each genome's reads are aligned only
against their own reference instead of everything being forced through one.

Reads whose genome cannot be resolved go to ``undetermined``, which is distinct
from a demultiplexing failure: the barcode may be perfectly readable but simply
carry no genome assignment.
"""

from __future__ import annotations

import argparse
import gzip
import sys
from collections import Counter
from pathlib import Path

from .config import AdapterConfig
from .core import TAG_DELIMITER, TAG_MISSING_VALUE, route_key

UNDETERMINED = "undetermined"


def genome_lookup(config: AdapterConfig) -> dict[tuple[str, str], str]:
    """(category, tag name) -> route, for every tag carrying a GENOME attribute.

    A route is a genome, or for a barnyard well the hybrid of its genomes
    ('hg38+mm10'), which epidex-split-species later divides by alignment.
    """
    return {
        key: route_key(attributes["GENOME"])
        for key, attributes in config.tag_meta.items()
        if "GENOME" in attributes
    }


def genome_for_barcode(
    barcode: str, config: AdapterConfig, lookup: dict[tuple[str, str], str]
) -> str | None:
    """Resolve the genome from the BC field of a recoded read name."""
    values = barcode.split(TAG_DELIMITER)
    for (mate, category, index), value in zip(config.barcode_layout, values):
        if value == TAG_MISSING_VALUE:
            continue
        genome = lookup.get((category, value))
        if genome is not None:
            return genome
    return None


def _open_write(path: Path):
    return gzip.open(path, "wt", compresslevel=1)


def split(
    r1_in: str,
    r2_in: str,
    config: AdapterConfig,
    out_dir: str,
    prefix: str,
) -> Counter:
    lookup = genome_lookup(config)
    if not lookup:
        raise ValueError(
            "the adapter config carries no GENOME attributes; add a "
            "'Well to genome' sheet to the workbook, or run without splitting"
        )

    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    genomes = sorted(set(lookup.values())) + [UNDETERMINED]
    handles = {
        genome: (
            _open_write(out / f"{prefix}.{genome}.R1.fastq.gz"),
            _open_write(out / f"{prefix}.{genome}.R2.fastq.gz"),
        )
        for genome in genomes
    }

    stats: Counter = Counter()
    opener = gzip.open if str(r1_in).endswith(".gz") else open
    try:
        with opener(r1_in, "rt") as h1, opener(r2_in, "rt") as h2:
            while True:
                name1 = h1.readline()
                if not name1:
                    break
                seq1, plus1, qual1 = (h1.readline() for _ in range(3))
                name2 = h2.readline()
                seq2, plus2, qual2 = (h2.readline() for _ in range(3))

                header = name1[1:].rstrip("\n")
                barcode = ""
                _, _, encoded = header.partition("::")
                for field in encoded.split(";"):
                    if field.startswith("BC:"):
                        barcode = field[3:]
                        break

                genome = genome_for_barcode(barcode, config, lookup) if barcode else None
                key = genome or UNDETERMINED
                stats[key] += 1

                out1, out2 = handles[key]
                out1.write(f"{name1}{seq1}{plus1}{qual1}")
                out2.write(f"{name2}{seq2}{plus2}{qual2}")
    finally:
        for out1, out2 in handles.values():
            out1.close()
            out2.close()

    return stats


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="epidex-splitgenome",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description="Split demultiplexed reads into per-genome FASTQ pairs.",
    )
    parser.add_argument("--r1-in", required=True)
    parser.add_argument("--r2-in", required=True)
    parser.add_argument("--config", required=True)
    parser.add_argument("--out-dir", default=".")
    parser.add_argument("--prefix", required=True)
    parser.add_argument("--stats", help="Path to write a YAML statistics file")
    args = parser.parse_args(argv)

    config = AdapterConfig.from_file(args.config)
    stats = split(args.r1_in, args.r2_in, config, args.out_dir, args.prefix)

    total = sum(stats.values())
    for genome, count in stats.most_common():
        share = 100 * count / total if total else 0
        print(f"  {genome:16s} {count:>9} ({share:5.1f}%)", file=sys.stderr)

    if args.stats:
        import yaml

        with open(args.stats, "w") as handle:
            yaml.safe_dump({"reads_per_genome": dict(stats)}, handle,
                           default_flow_style=False)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
