"""Sequencing-depth (library saturation) curve.

Subsamples the library at 10 %, 20 % ... 100 % and reports what fraction of the
reads in each subsample are duplicates. A curve that has flattened by 100 %
means the library is sequenced to saturation and deeper sequencing buys little;
one still rising means there is complexity left to recover.

The subsamples are nested, as real deeper sequencing would be: a read's bucket
comes from a hash of its name, so the 10 % subsample is contained in the 20 %
one. Sampling the file's first 10 % instead would measure flowcell position,
not library complexity.

A molecule is identified by **both** the start of R1 and the cell it came
from. R1 alone is not enough on this assay: R1 begins at a restriction cut
site, so two molecules from different cells cut at the same site have
byte-identical starts. Measured on a two-genome single-cell library, 51.7% of the reads an
R1-only key called duplicates span more than one cell barcode, and the
resulting curve saturates against the number of restriction fragments in the
genome (~55M for GRCh38) rather than against library complexity -- it read
77.7% duplicates where the tagger's own position+barcode dedup said 54.6%.

The cell barcode is only known after demultiplexing, so the keys are collected
there (``epidex-demux --depth-keys``) while the reads are already being
streamed, and merged here. Only reads that demultiplexed contribute, so the
curve describes the usable library.

Sequence identity is the first ``--key-length`` bases of R1, 2-bit packed into
a 64-bit integer. It is exact: a sequencing error in those bases splits a
duplicate off as a new molecule, which understates duplication by roughly
1-3% relative at Q30.
"""

from __future__ import annotations

import argparse
import sys
from zlib import crc32

import numpy as np
import pysam

#: 1-5 % are display points: keys shared by many reads --
#: satellite repeats in a bulk library, where the barcode does not separate
#: the cells -- fill up within the first few percent of depth, and without
#: them the report draws that as one straight line from the origin to 10 %.
DEFAULT_PERCENTAGES = (1, 2, 3, 4, 5, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100)
MAX_KEY_LENGTH = 32

#: Rows appended before the buffers are flushed into numpy arrays. Building
#: Python lists for the whole library instead cost ~68 bytes per read (18.0 GB
#: on a 264M-read library); the packed arrays are 13.
_FLUSH_EVERY = 1_000_000

#: 2-bit code per base; anything else (N) shares the A code, which merges a
#: negligible number of distinct fragments.
_CODES = {"A": 0, "C": 1, "G": 2, "T": 3, "a": 0, "c": 1, "g": 2, "t": 3}


def pack_key(sequence: str, key_length: int) -> int:
    key = 0
    for base in sequence[:key_length]:
        key = (key << 2) | _CODES.get(base, 0)
    return key


class DepthKeys:
    """Accumulates saturation keys during demultiplexing.

    Three numbers per read: the packed R1 start, a hash of the cell barcode,
    and the subsample bucket. Kept in flat numpy arrays rather than Python
    lists -- the list version was 68 bytes a read, which is 18 GB on a library
    this size, and the arrays are 13.
    """

    __slots__ = ("_sequence", "_cell", "_bucket", "_filled", "_blocks", "_n", "key_length")

    def __init__(self, key_length: int = MAX_KEY_LENGTH):
        self.key_length = key_length
        self._blocks: list[tuple[np.ndarray, np.ndarray, np.ndarray]] = []
        self._reset()
        self._n = 0

    def _reset(self) -> None:
        self._sequence = np.empty(_FLUSH_EVERY, dtype=np.uint64)
        self._cell = np.empty(_FLUSH_EVERY, dtype=np.uint32)
        self._bucket = np.empty(_FLUSH_EVERY, dtype=np.uint8)
        self._filled = 0

    def add(self, sequence: str, cell: str, name: str) -> None:
        index = self._filled
        self._sequence[index] = pack_key(sequence, self.key_length)
        # crc32 over a few thousand distinct barcodes: a collision needs two
        # barcodes to share a 32-bit hash, which at this scale is ~5e-4.
        self._cell[index] = crc32(cell.encode()) if cell else 0
        self._bucket[index] = crc32(name.encode()) % 100
        self._filled += 1
        self._n += 1
        if self._filled == _FLUSH_EVERY:
            self._flush()

    def _flush(self) -> None:
        if self._filled:
            self._blocks.append((
                self._sequence[: self._filled].copy(),
                self._cell[: self._filled].copy(),
                self._bucket[: self._filled].copy(),
            ))
        self._reset()

    def __len__(self) -> int:
        return self._n

    def save(self, path: str) -> None:
        self._flush()
        if self._blocks:
            sequence = np.concatenate([b[0] for b in self._blocks])
            cell = np.concatenate([b[1] for b in self._blocks])
            bucket = np.concatenate([b[2] for b in self._blocks])
        else:
            sequence = np.empty(0, dtype=np.uint64)
            cell = np.empty(0, dtype=np.uint32)
            bucket = np.empty(0, dtype=np.uint8)
        np.savez_compressed(path, sequence=sequence, cell=cell, bucket=bucket)


def load_keys(paths) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Merge the per-chunk key files a run produced into one library."""
    sequences, cells, buckets = [], [], []
    for path in paths:
        data = np.load(path)
        sequences.append(data["sequence"])
        cells.append(data["cell"])
        buckets.append(data["bucket"])
    if not sequences:
        empty = np.empty(0, dtype=np.uint64)
        return empty, np.empty(0, dtype=np.uint32), np.empty(0, dtype=np.uint8)
    return (
        np.concatenate(sequences),
        np.concatenate(cells),
        np.concatenate(buckets),
    )


def scan(
    fastq_path: str, key_length: int = 32, max_reads: int | None = None
) -> tuple[np.ndarray, np.ndarray]:
    """Return (sequence key, subsample bucket) for every read."""
    keys: list[int] = []
    buckets: list[int] = []
    with pysam.FastxFile(fastq_path) as handle:
        for count, record in enumerate(handle, start=1):
            keys.append(pack_key(record.sequence, key_length))
            buckets.append(crc32(record.name.encode()) % 100)
            if max_reads and count >= max_reads:
                break
    return (
        np.fromiter(keys, dtype=np.uint64, count=len(keys)),
        np.fromiter(buckets, dtype=np.uint8, count=len(buckets)),
    )


def saturation_curve(
    keys: np.ndarray,
    buckets: np.ndarray,
    percentages=DEFAULT_PERCENTAGES,
    cells: np.ndarray | None = None,
) -> list[dict]:
    """Duplication rate at each subsample depth.

    A molecule is (sequence, cell). Passing ``cells`` is what separates two
    cells cut at the same restriction site; without it the curve saturates
    against the genome's restriction fragments instead of the library.
    """
    if cells is None:
        cells = np.zeros(keys.shape, dtype=np.uint32)
    # lexsort orders by the last key first, so this sorts by sequence then
    # cell -- and groups are runs where neither changes.
    order = np.lexsort((cells, keys))
    sorted_keys = keys[order]
    sorted_cells = cells[order]
    sorted_buckets = buckets[order]

    if sorted_keys.size:
        changed = (sorted_keys[1:] != sorted_keys[:-1]) | (
            sorted_cells[1:] != sorted_cells[:-1]
        )
        starts = np.flatnonzero(np.concatenate(([True], changed)))
        # The smallest bucket in a group is the depth at which that molecule
        # first appears, so a group counts as "seen" for every deeper subsample.
        first_seen = np.minimum.reduceat(sorted_buckets, starts)
    else:
        first_seen = np.empty(0, dtype=np.uint8)

    rows = []
    for percentage in percentages:
        reads = int(np.count_nonzero(buckets < percentage))
        unique = int(np.count_nonzero(first_seen < percentage))
        rows.append({
            "percentage": int(percentage),
            "reads": reads,
            "unique_reads": unique,
            "duplication_rate": round(1.0 - unique / reads, 6) if reads else 0.0,
        })
    return rows


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="epidex-depth",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description=__doc__.split("\n\n")[0],
    )
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--keys", nargs="+",
                        help="Per-chunk key files from epidex-demux "
                             "--depth-keys. The molecule is (R1 start, cell).")
    source.add_argument("--r1", help="Raw R1 FASTQ, before demultiplexing. The "
                        "cell is unknown here, so molecules from different "
                        "cells sharing a cut site collapse together and the "
                        "curve overstates duplication; use --keys for a real "
                        "saturation estimate.")
    parser.add_argument("--out", required=True, help="Output YAML")
    parser.add_argument("--key-length", type=int, default=MAX_KEY_LENGTH,
                        help=f"Bases used to identify a molecule (max {MAX_KEY_LENGTH})")
    parser.add_argument("--max-reads", type=int, default=None,
                        help="Stop after this many reads. Memory is ~9 bytes per "
                             "read, so cap very deep libraries.")
    args = parser.parse_args(argv)

    if not 1 <= args.key_length <= MAX_KEY_LENGTH:
        parser.error(f"--key-length must be between 1 and {MAX_KEY_LENGTH}")

    if args.keys:
        keys, cells, buckets = load_keys(args.keys)
    else:
        keys, buckets = scan(args.r1, args.key_length, args.max_reads)
        cells = None
    rows = saturation_curve(keys, buckets, cells=cells)

    import yaml
    with open(args.out, "w") as handle:
        yaml.safe_dump(
            {
                "library_depth": rows,
                # Recorded because the two are not comparable: an R1-only
                # curve counts two cells at one cut site as one molecule.
                "molecule_identity": "R1_start+cell" if args.keys else "R1_start",
            },
            handle, default_flow_style=False, sort_keys=False,
        )
    final = rows[-1]
    print(f"{final['reads']} reads, duplication rate at 100%: "
          f"{final['duplication_rate']:.4f}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
