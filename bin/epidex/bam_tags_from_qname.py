"""Move the encoded QNAME fields into real SAM tags.

Reimplementation of the closed-source ``bamsettagsfromquery`` binary. The
demultiplexer writes read names of the form::

    <original>::BC:<barcode>;OK:<0|1>;[R0:<n>;RX:<umi>;]

This restores the original read name and promotes each field to a SAM tag.
Everything derived from the barcode (sample, cell, library, modality) is
written later by the tagger.
"""

from __future__ import annotations

import argparse
import sys
from collections import Counter

import pysam

#: SAM tag -> value type. Anything not listed is written as a string.
INTEGER_TAGS = frozenset({"OK", "R0"})

def parse_qname(qname: str) -> tuple[str, dict[str, str]]:
    """Split an encoded read name into (original name, tag dict)."""
    origin, separator, encoded = qname.partition("::")
    if not separator:
        return qname, {}
    tags = {}
    for field in encoded.split(";"):
        if not field:
            continue
        key, _, value = field.partition(":")
        tags[key] = value
    return origin, tags


def apply_tags(read: pysam.AlignedSegment, tags: dict[str, str]) -> None:
    for key, value in tags.items():
        if key in INTEGER_TAGS:
            try:
                read.set_tag(key, int(value), value_type="i")
            except ValueError:
                continue
        else:
            read.set_tag(key, value, value_type="Z")


def retag(bam_in: str, bam_out: str, threads: int = 1, write_index: bool = False) -> Counter:
    stats: Counter = Counter()
    with pysam.AlignmentFile(bam_in, threads=threads) as infile:
        with pysam.AlignmentFile(bam_out, "wb", template=infile, threads=threads) as outfile:
            for read in infile:
                origin, tags = parse_qname(read.query_name)
                if tags:
                    read.query_name = origin
                    apply_tags(read, tags)
                    stats["tagged"] += 1
                else:
                    stats["no_encoded_tags"] += 1
                outfile.write(read)
                stats["total"] += 1
    if write_index:
        pysam.index(bam_out)
    return stats


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="epidex-bamtags",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description="Promote encoded QNAME fields to SAM tags.",
    )
    parser.add_argument("--bam-in", required=True)
    parser.add_argument("--bam-out", required=True)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--index", action="store_true", help="Index the output BAM")
    args = parser.parse_args(argv)

    stats = retag(args.bam_in, args.bam_out, threads=args.threads, write_index=args.index)
    if stats["no_encoded_tags"]:
        print(
            f"WARNING: {stats['no_encoded_tags']}/{stats['total']} reads carried no "
            "encoded tags in the QNAME",
            file=sys.stderr,
        )
    print(f"{stats['tagged']}/{stats['total']} reads tagged", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
