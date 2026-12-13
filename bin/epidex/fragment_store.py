"""Fragment store: every fragment of a library once, in one columnar file.

The per-epitope fragment files hold a fragment once per ligation and per
epitope: a homotone fragment twice in its epitope's ``all`` file, a heterotone
one in two files. That is right for tools that count ligations, and costly for
anything that wants the fragments themselves -- it has to read every file and
rejoin them to learn which fragments are heterotone and what the partner was.

Here each fragment is one row, with the epitope of both ends:

    chrom   dictionary<uint16, string>, in chromosome-set order
    start   int32, 0-based, leftmost mate
    end     int32, exclusive
    cell    uint32, row of the cells table
    dpm1    uint8, epitope code of the R1 DPM (first field of ``ep``)
    dpm2    uint8, epitope code of the R2 DPM; 255 = did not resolve
    mapq    uint8

sorted by chrom, start, end, cell and written as zstd Parquet with key-value
metadata naming the epitope codes and the run's settings. The cells table
(``cell``, ``barcode``, ``sample``, ``well``) is a second file.

The rows are exactly the fragments the fragment files count: the same filters
as the epitope split (``split_epitope.rejection_reason`` and the chromosome
set) and the same interval (``fragments.fragment_interval``). So epitope X's
``all`` file holds, per fragment here, one line for each end that is X, and
its ``homotone`` file one line for each fragment with both ends X.

Ligation classes are filters on the two codes: ``all`` is ``dpm1 == X or dpm2
== X``, ``homotone`` ``dpm1 == dpm2 == X``, ``heterotone`` exactly one end X.
"""

from __future__ import annotations

import argparse
import json
import sys
from array import array
from collections import Counter
from pathlib import Path

import numpy as np
import pysam

from .core import EPITOPE_PAIR_DELIMITER, NO_TARGET, cell_identity, kit_record_from_bams
from .fragments import fragment_interval
from .split_epitope import rejection_reason, sample_of
from .tiles import read_chrom_sizes

FORMAT = "mabid-fragments"
FORMAT_VERSION = 1

#: Epitope code of a DPM that did not resolve.
UNRESOLVED = 255

ROW_GROUP_SIZE = 1_048_576

#: The per-fragment columns, in the order they are written.
COLUMNS = ("chrom", "start", "end", "cell", "dpm1", "dpm2", "mapq")


def _ends(read: pysam.AlignedSegment) -> tuple[str | None, str | None]:
    """The two DPM ends of ``ep``, in order, None for one that did not resolve.

    Positional, unlike ``core.epitope_ends``, which drops an unresolved end and
    so loses which of the two it was.
    """
    fields = str(read.get_tag("ep")).split(EPITOPE_PAIR_DELIMITER)
    if len(fields) != 2:
        # Not a DPM pair (cDNA carries its modality here).
        return None, None
    return tuple(None if field == NO_TARGET else field for field in fields)


def collect(bam_in: str, chrom_index: dict[str, int],
            mapq_threshold: int, count_trans: bool) -> dict:
    """The fragments of one BAM, with cells and epitopes coded locally.

    The pipeline calls this once per range of the library
    (:mod:`epidex.range_task`), and a range cannot know the library's whole
    cell or epitope list, so it numbers the ones it meets and returns the
    names; :func:`merge_parts` renumbers them.

    ``reads`` counts the records placed on the chromosome set, mapped or
    not: the records the split could have written anywhere.
    """
    chrom, start, end = array("H"), array("i"), array("i")
    cell, dpm1, dpm2, mapq = array("I"), array("B"), array("B"), array("B")
    cells: dict[str, int] = {}
    cell_info: list[tuple[str, str | None]] = []
    epitopes: dict[str, int] = {}
    # Seeded, so the statistics name every reason even when it never occurred.
    stats: Counter[str] = Counter(
        {"reads": 0, "fragments": 0, "no_epitope": 0, "no_barcode": 0, "no_fragment_length": 0})

    def code(epitope: str | None) -> int:
        if epitope is None:
            return UNRESOLVED
        return epitopes.setdefault(epitope, len(epitopes))

    with pysam.AlignmentFile(bam_in) as handle:
        for read in handle:
            if read.reference_name not in chrom_index:
                # Unplaced, or off the chromosome set: written to no split BAM.
                continue
            stats["reads"] += 1
            if read.is_unmapped:
                continue
            if rejection_reason(read, mapq_threshold, count_trans) is not None:
                continue
            first, second = _ends(read)
            if first is None and second is None:
                # Nothing to attribute; the split writes it to no output.
                stats["no_epitope"] += 1
                continue
            barcode = cell_identity(read)
            if barcode is None:
                stats["no_barcode"] += 1
                continue
            interval = _interval(read, chrom_index)
            if interval is None:
                stats["no_fragment_length"] += 1
                continue
            index = cells.get(barcode)
            if index is None:
                index = cells[barcode] = len(cells)
                sample = sample_of(read)
                well = str(read.get_tag("we")) if read.has_tag("we") else None
                cell_info.append((sample, well))
            chrom.append(chrom_index[read.reference_name])
            start.append(interval[0])
            end.append(interval[1])
            cell.append(index)
            dpm1.append(code(first))
            dpm2.append(code(second))
            mapq.append(min(read.mapping_quality, 254))
            stats["fragments"] += 1

    return {
        "chrom": np.frombuffer(chrom, dtype=np.uint16),
        "start": np.frombuffer(start, dtype=np.int32),
        "end": np.frombuffer(end, dtype=np.int32),
        "cell": np.frombuffer(cell, dtype=np.uint32),
        "dpm1": np.frombuffer(dpm1, dtype=np.uint8),
        "dpm2": np.frombuffer(dpm2, dtype=np.uint8),
        "mapq": np.frombuffer(mapq, dtype=np.uint8),
        "cells": list(cells),
        "cell_info": cell_info,
        "epitopes": list(epitopes),
        "stats": dict(stats),
    }


def _interval(read: pysam.AlignedSegment, chrom_index: dict[str, int]) -> tuple[int, int] | None:
    """``fragment_interval`` as the split BAM's copy of this record gives it.

    The split rewrites a mate on a contig outside the chromosome set as
    unplaced, so the fragment files measure such a record from itself alone.
    """
    if (read.is_paired and read.next_reference_id >= 0
            and read.next_reference_name not in chrom_index):
        mate = read.next_reference_start
        read.next_reference_start = -1
        try:
            return fragment_interval(read)
        finally:
            read.next_reference_start = mate
    return fragment_interval(read)


def build_store(bam_in: str, chrom_sizes: dict[str, int], mapq_threshold: int = 0,
                count_trans: bool = True) -> dict:
    """Read the BAM once and return the sorted columns."""
    chrom_index = {name: i for i, name in enumerate(chrom_sizes)}
    return merge_parts([collect(bam_in, chrom_index, mapq_threshold, count_trans)])


def save_part(part: dict, prefix: str | Path) -> None:
    """Write :func:`collect`'s result as ``<prefix>.npz`` and ``<prefix>.json``."""
    np.savez(f"{prefix}.npz", **{key: part[key] for key in COLUMNS})
    with open(f"{prefix}.json", "w") as handle:
        json.dump({key: part[key] for key in ("cells", "cell_info", "epitopes", "stats")},
                  handle)


def load_part(prefix: str | Path) -> dict:
    """The inverse of :func:`save_part`."""
    with np.load(f"{prefix}.npz") as arrays:
        part = {key: arrays[key] for key in COLUMNS}
    with open(f"{prefix}.json") as handle:
        rest = json.load(handle)
    rest["cell_info"] = [tuple(info) for info in rest["cell_info"]]
    return {**part, **rest}


def merge_parts(parts: list[dict]) -> dict:
    """The parts of a library as one store: renumbered, concatenated, sorted."""
    # One numbering for the whole library: cells by barcode, epitopes by name,
    # so the codes do not depend on how the BAM was partitioned.
    cell_info: dict[str, tuple[str, str | None]] = {}
    for part in parts:
        for barcode, info in zip(part["cells"], part["cell_info"]):
            cell_info.setdefault(barcode, info)
    barcodes = sorted(cell_info)
    cell_code = {barcode: i for i, barcode in enumerate(barcodes)}
    epitopes = sorted({e for part in parts for e in part["epitopes"]})
    if len(epitopes) >= UNRESOLVED:
        raise ValueError(f"{len(epitopes)} epitopes do not fit a uint8 code")
    epitope_code = {e: i for i, e in enumerate(epitopes)}

    columns = {key: [] for key in COLUMNS}
    stats: Counter[str] = Counter()
    for part in parts:
        cell_map = np.array([cell_code[b] for b in part["cells"]], dtype=np.uint32)
        epitope_map = np.full(256, UNRESOLVED, dtype=np.uint8)
        for local, name in enumerate(part["epitopes"]):
            epitope_map[local] = epitope_code[name]
        columns["chrom"].append(part["chrom"])
        columns["start"].append(part["start"])
        columns["end"].append(part["end"])
        columns["cell"].append(cell_map[part["cell"]] if len(cell_map) else part["cell"])
        columns["dpm1"].append(epitope_map[part["dpm1"]])
        columns["dpm2"].append(epitope_map[part["dpm2"]])
        columns["mapq"].append(part["mapq"])
        stats.update(part["stats"])

    merged = {key: np.concatenate(arrays) if arrays else np.empty(0)
              for key, arrays in columns.items()}
    order = np.lexsort((merged["cell"], merged["end"], merged["start"], merged["chrom"]))
    merged = {key: values[order] for key, values in merged.items()}
    stats["cells"] = len(barcodes)
    return {"columns": merged, "barcodes": barcodes, "cell_info": cell_info,
            "epitopes": epitopes, "stats": dict(stats)}


def write_store(store: dict, chrom_sizes: dict[str, int], fragments_out: str | Path,
                cells_out: str | Path, metadata: dict) -> None:
    import pyarrow as pa
    import pyarrow.parquet as pq

    c = store["columns"]
    chrom_names = pa.array(list(chrom_sizes), type=pa.string())
    table = pa.table({
        "chrom": pa.DictionaryArray.from_arrays(pa.array(c["chrom"], type=pa.uint16()), chrom_names),
        "start": pa.array(c["start"], type=pa.int32()),
        "end": pa.array(c["end"], type=pa.int32()),
        "cell": pa.array(c["cell"], type=pa.uint32()),
        "dpm1": pa.array(c["dpm1"], type=pa.uint8()),
        "dpm2": pa.array(c["dpm2"], type=pa.uint8()),
        "mapq": pa.array(c["mapq"], type=pa.uint8()),
    })
    meta = {
        "format": FORMAT,
        "format_version": FORMAT_VERSION,
        **metadata,
        "epitopes": store["epitopes"],
        "unresolved_code": UNRESOLVED,
        "chrom_sizes": chrom_sizes,
    }
    table = table.replace_schema_metadata({k: json.dumps(v) for k, v in meta.items()})
    pq.write_table(table, str(fragments_out), compression="zstd",
                   row_group_size=ROW_GROUP_SIZE)

    barcodes = store["barcodes"]
    info = [store["cell_info"][b] for b in barcodes]
    cells = {
        "cell": pa.array(np.arange(len(barcodes), dtype=np.uint32)),
        "barcode": pa.array(barcodes, type=pa.string()),
        "sample": pa.array([sample for sample, _ in info], type=pa.string()),
    }
    if any(well is not None for _, well in info):
        cells["well"] = pa.array([well for _, well in info], type=pa.string())
    cell_table = pa.table(cells).replace_schema_metadata(
        {k: json.dumps(meta[k]) for k in ("format", "format_version", "experiment", "genome")
         if k in meta})
    pq.write_table(cell_table, str(cells_out), compression="zstd")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="epidex-fragment-store",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description=__doc__.split("\n\n")[0],
    )
    parser.add_argument("--bam-in", required=True, help="Tagged, deduplicated BAM (indexed)")
    parser.add_argument("--chrom-sizes", required=True,
                        help="The chromosome set; its order is the chrom dictionary's")
    parser.add_argument("--out-prefix", required=True,
                        help="Writes <prefix>.fragments.parquet and <prefix>.cells.parquet")
    parser.add_argument("--experiment", required=True)
    parser.add_argument("--genome", required=True)
    parser.add_argument("--pipeline-version", default="unknown")
    parser.add_argument("--min-mapping-quality", type=int, default=0)
    parser.add_argument("--exclude-trans-pairs", action="store_true")
    parser.add_argument("--allow-one-dpm", action="store_true",
                        help="Recorded in the metadata: the run let half-resolved fragments through")
    parser.add_argument("--statistics", help="Path to write a YAML statistics file")
    args = parser.parse_args(argv)

    chrom_sizes = read_chrom_sizes(args.chrom_sizes)
    store = build_store(args.bam_in, chrom_sizes, args.min_mapping_quality,
                        count_trans=not args.exclude_trans_pairs)
    write_store(store, chrom_sizes,
                f"{args.out_prefix}.fragments.parquet", f"{args.out_prefix}.cells.parquet",
                metadata={
                    "experiment": args.experiment,
                    "genome": args.genome,
                    "pipeline_version": args.pipeline_version,
                    "mapq_threshold": args.min_mapping_quality,
                    "count_trans_pairs": not args.exclude_trans_pairs,
                    "allow_one_dpm": args.allow_one_dpm,
                    "kit": kit_record_from_bams([args.bam_in]),
                })
    stats = store["stats"]
    if args.statistics:
        import yaml
        with open(args.statistics, "w") as handle:
            yaml.safe_dump({"fragment_store": stats}, handle, default_flow_style=False)
    print(f"{stats.get('fragments', 0)} fragments, {stats.get('cells', 0)} cells",
          file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
