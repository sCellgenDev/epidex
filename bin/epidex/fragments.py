"""Fragment files (BED-like TSV) from tagged, split MAbID BAMs.

One line per fragment: ``chrom start end barcode count``, bgzipped and
tabix-indexed -- the format snapatac2 and friends expect.

The index is CSI by default (``<file>.csi``). A TBI index (``.tbi``), which some
R tools look for, cannot hold a position past 2^29 (about 537 Mbp; several
axolotl chromosomes are longer), so a file asked to have one but holding such
a position gets a CSI index instead, with a note.

Given several BAMs -- one epitope's split BAMs, one per sample -- they become
one file. The barcode already carries its sample, so nothing is lost by
combining them.

The fragment is read off a single record rather than by pairing mates. The
tagger already wrote the outer span of every concordant pair into the ``fL``
tag, so the counted mate alone determines the interval. That avoids a
name-sort of the whole BAM, and it stays correct after the epitope splitter has
duplicated homotone reads.

Fragments with ``fL = 0`` -- trans pairs, religated pairs beyond
``max_fragment_length``, and reads whose mate never aligned -- have no
meaningful span and are skipped; the count is reported so the loss is visible.

In a single-end read mode (``--gdna_read_mode r1`` or ``r2``) no record is
paired, so no fragment span exists at all. There the interval is the read's own
aligned genomic insert: the barcode block is soft-clipped and not part of it.
That keeps fragment files usable in every read mode, at the cost of each one
covering a read rather than a whole molecule.
"""

from __future__ import annotations

import argparse
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

import pysam

from .core import cell_identity
from .counting import alignment_passes, counts_once

#: The furthest end a TBI index can address (htslib: 1 << (14 + 5 * 3)).
TBI_MAX_END = 1 << 29
INDEX_FORMATS = ("csi", "tbi")


def fragment_interval(read: pysam.AlignedSegment) -> tuple[int, int] | None:
    """Half-open outer span of the fragment this read represents.

    An unpaired read without a fragment length -- a single-end read mode --
    stands for its own aligned span.
    """
    length = int(read.get_tag("fL")) if read.has_tag("fL") else 0
    if length <= 0:
        if read.is_paired or read.is_unmapped or read.reference_end is None:
            return None
        return read.reference_start, read.reference_end
    # fL is the outer span, so it is measured from whichever mate is leftmost.
    left = read.reference_start
    if read.is_paired and 0 <= read.next_reference_start < left:
        left = read.next_reference_start
    return left, left + length


def write_fragments(
    bam_in: str | list[str],
    tsv_out: str | Path,
    mapq_threshold: int = 0,
    threads: int = 1,
    sort_memory: str = "1G",
    index: str = "csi",
) -> dict[str, int]:
    """Write the fragment file and its index; the counters.

    ``index`` is ``csi`` or ``tbi``; see the module docstring for when ``tbi``
    becomes ``csi``.
    """
    if index not in INDEX_FORMATS:
        raise ValueError(f"index must be one of {', '.join(INDEX_FORMATS)}, not {index!r}")
    tsv_out = Path(tsv_out)
    furthest = 0
    # Seeded rather than left to the Counter, which omits a key it never
    # incremented, so the schema does not depend on which counters a run hit.
    stats: Counter[str] = Counter(
        {"reads": 0, "fragments": 0, "no_fragment_length": 0, "no_barcode": 0}
    )

    paths = [bam_in] if isinstance(bam_in, (str, Path)) else list(bam_in)
    with tempfile.TemporaryDirectory(dir=tsv_out.parent) as workdir:
        unsorted = Path(workdir) / "fragments.unsorted.tsv"
        with open(unsorted, "w") as out:
            for path in paths:
                with pysam.AlignmentFile(str(path), threads=threads) as infile:
                    for read in infile:
                        stats["reads"] += 1
                        if not alignment_passes(read, mapq_threshold) or not counts_once(read):
                            continue
                        cell = cell_identity(read)
                        if cell is None:
                            stats["no_barcode"] += 1
                            continue
                        interval = fragment_interval(read)
                        if interval is None:
                            stats["no_fragment_length"] += 1
                            continue
                        start, end = interval
                        furthest = max(furthest, end)
                        out.write(
                            f"{read.reference_name}\t{start}\t{end}\t"
                            f"{cell}\t1\n"
                        )
                        stats["fragments"] += 1

        ordered = Path(workdir) / "fragments.tsv"
        with open(ordered, "w") as handle:
            subprocess.run(
                ["sort", "-k1,1", "-k2,2n", "-S", sort_memory, str(unsorted)],
                check=True, stdout=handle,
                env={"LC_ALL": "C", "PATH": "/usr/bin:/bin"},
            )

        pysam.tabix_compress(str(ordered), str(tsv_out), force=True)

    if index == "tbi" and furthest > TBI_MAX_END:
        print(f"NOTE: {tsv_out.name}: a fragment ends at {furthest:,}, past the "
              f"{TBI_MAX_END:,} a TBI index can hold; writing a CSI index instead",
              file=sys.stderr)
        index = "csi"
    for stale in (tsv_out.with_name(tsv_out.name + ".tbi"), tsv_out.with_name(tsv_out.name + ".csi")):
        stale.unlink(missing_ok=True)
    pysam.tabix_index(str(tsv_out), preset="bed", force=True, csi=index == "csi")
    return dict(stats)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="epidex-fragments",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description=__doc__.split("\n\n")[0],
    )
    parser.add_argument("--bam-in", nargs="+", required=True,
                        help="Split BAMs; several are combined into one file")
    parser.add_argument("--out", required=True, help="Output path, ending in .tsv.gz")
    parser.add_argument("--min-mapping-quality", type=int, default=0)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--sort-memory", default="1G")
    parser.add_argument("--index", choices=INDEX_FORMATS, default="csi",
                        help="Index format; tbi becomes csi for a position past 2^29")
    parser.add_argument("--statistics", help="Path to write a YAML statistics file")
    args = parser.parse_args(argv)

    stats = write_fragments(
        bam_in=sorted(args.bam_in),
        tsv_out=args.out,
        mapq_threshold=args.min_mapping_quality,
        threads=args.threads,
        sort_memory=args.sort_memory,
        index=args.index,
    )
    if args.statistics:
        import yaml
        with open(args.statistics, "w") as handle:
            yaml.safe_dump({"fragments": stats}, handle, default_flow_style=False)
    print(f"{stats.get('fragments', 0)} fragments written", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
