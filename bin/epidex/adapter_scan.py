"""Report over-represented adapter-like sequences in a FASTQ.

Diagnostic only: nothing here trims anything. It answers "what is actually in
these reads" for a library whose chemistry or sequencing platform is not known
in advance, so the trimming settings can be set from evidence instead of from a
guess about the kit.

Three questions, which between them found every contaminant in a single-cell gDNA + cDNA library:

5' prefixes        what the reads start with, which surfaces a template-switch
                   oligo or any other 5' construct.
post-polyA         what follows the polyA tail, which surfaces read-through
                   into whatever is ligated on the far side of the insert.
known sequences    hit rates for sequences we already expect, so a platform
                   change shows up as a rate collapsing to near zero.
"""

from __future__ import annotations

import argparse
import gzip
import re
import sys
from collections import Counter

#: Sequences worth reporting a hit rate for. Library-prep properties, not
#: sequencer properties: AVITI runs Illumina-compatible libraries, while
#: MGI/BGI DNBSEQ needs its own because of DNB circularisation.
KNOWN_SEQUENCES = {
    "tso_smartseq": "AAGCAGTGGTATCAACGCAGAGTAC",
    "illumina_readthrough": "AGATCGGAAGAGC",
    "nextera_readthrough": "CTGTCTCTTATACACATCT",
    "mgi_readthrough": "AAGTCGGAGGCCAAGCGGTCTTAGGAAGACAA",
}

POLYA = re.compile(r"A{12,}")


def read_sequences(path: str, max_reads: int | None = None) -> list[str]:
    opener = gzip.open if str(path).endswith(".gz") else open
    sequences = []
    with opener(path, "rt") as handle:
        for index, line in enumerate(handle):
            if index % 4 == 1:
                sequences.append(line.strip())
                if max_reads and len(sequences) >= max_reads:
                    break
    return sequences


def scan(
    sequences: list[str],
    prefix_length: int = 30,
    top: int = 10,
    extra: dict[str, str] | None = None,
) -> dict:
    total = len(sequences)
    prefixes: Counter[str] = Counter()
    after_polya: Counter[str] = Counter()
    for sequence in sequences:
        prefixes[sequence[:prefix_length]] += 1
        match = POLYA.search(sequence)
        if match and match.end() + 20 <= len(sequence):
            after_polya[sequence[match.end(): match.end() + 20]] += 1

    known = {}
    for name, probe in {**KNOWN_SEQUENCES, **(extra or {})}.items():
        hits = sum(1 for s in sequences if probe in s)
        known[name] = {
            "sequence": probe,
            "reads": hits,
            "percent": round(100 * hits / total, 3) if total else 0.0,
        }

    def render(counter: Counter[str]) -> list[dict]:
        return [
            {"sequence": seq, "reads": n,
             "percent": round(100 * n / total, 3) if total else 0.0}
            for seq, n in counter.most_common(top)
        ]

    return {
        "reads_scanned": total,
        "top_5prime_prefixes": render(prefixes),
        "top_sequences_after_polya": render(after_polya),
        "reads_with_polya": sum(after_polya.values()),
        "known_sequences": known,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="epidex-adapters",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description=__doc__.split("\n\n")[0],
    )
    parser.add_argument("--fastq", required=True)
    parser.add_argument("--out", required=True, help="Output YAML")
    parser.add_argument("--max-reads", type=int, default=200_000)
    parser.add_argument("--prefix-length", type=int, default=30)
    parser.add_argument("--top", type=int, default=10)
    parser.add_argument("--config", default=None,
                        help="Adapter configuration; the library's own RPM "
                             "read-through is derived from it and reported")
    parser.add_argument("--also", action="append", default=None,
                        metavar="NAME=SEQUENCE",
                        help="Additional sequence to report a hit rate for")
    args = parser.parse_args(argv)

    extra = {}
    if args.config:
        from .config import (
            AdapterConfig,
            dpm_readthrough_sequences,
            readthrough_sequence,
        )
        config = AdapterConfig.from_file(args.config)
        derived = readthrough_sequence(config)
        if derived:
            extra["rpm_readthrough"] = derived
        # Reported, never trimmed: a rising rate here means inserts short
        # enough for R1 to run into the far-end construct.
        for name, sequence in dpm_readthrough_sequences(config):
            extra[f"dpm_readthrough_{name}"] = sequence
    for entry in args.also or []:
        name, _, sequence = entry.partition("=")
        if sequence:
            extra[name] = sequence.upper()

    report = scan(
        read_sequences(args.fastq, args.max_reads),
        prefix_length=args.prefix_length, top=args.top, extra=extra,
    )

    import yaml
    with open(args.out, "w") as handle:
        yaml.safe_dump({"adapter_scan": report}, handle, default_flow_style=False,
                       sort_keys=False)
    top = report["top_5prime_prefixes"]
    if top:
        print(f"most common 5' prefix: {top[0]['sequence']} ({top[0]['percent']}%)",
              file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
