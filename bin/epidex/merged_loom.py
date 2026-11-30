"""Multi-layer Loom files: one per epitope, and one for the transcriptome.

A Loom has a single row axis that every layer must share, so bins and genes
need two files:

``<experiment>.epi.loom``  bins x cells, one layer per epitope, ``/matrix``
                           holding the sum across epitopes.
``<experiment>.rna.loom``  genes x cells, one ``rna`` layer.

The column axis is the union of every input's cells; a layer is zero where a
cell has no signal for that epitope.

Both are assembled from the h5ad matrices (already whitelisted, blacklisted
and restricted to the chromosome set), not counted again from the BAMs. A loom
holds cells only: it is dense on disk, so background barcodes would cost far
more than in the sparse h5ad. ``is_cell`` is written anyway, all true, so every
container reads the same way. ``--threads`` compresses chunks in parallel and
writes them in order; the files are byte-identical to a single-threaded write.
"""

from __future__ import annotations

import argparse
import sys
from collections.abc import Callable, Iterable
from pathlib import Path

import numpy as np
import yaml
from scipy.sparse import csr_matrix

from .core import kit_record_from_uns
from .loom import write_loom


def _reindex(matrix, columns: list[str], target: list[str]):
    """Place a matrix's columns into the target cell order."""
    position = {cell: index for index, cell in enumerate(target)}
    mapping = np.array([position[cell] for cell in columns], dtype=np.int64)
    coo = matrix.tocoo()
    return csr_matrix(
        (coo.data, (coo.row, mapping[coo.col])),
        shape=(matrix.shape[0], len(target)),
    )


def read_matrices(paths: Iterable[str]):
    """Load h5ad matrices as (features x cells), cells only, checking they
    share one axis.

    Returns ``(var, parts)`` where ``parts`` is
    ``[(adata.uns, matrix, cells, samples)]`` in the order given, ``samples``
    naming each column's sample (one h5ad holds every sample of its epitope). Every input must carry the same features in the same
    order -- that is what makes them layers of one file rather than several --
    so a mismatch is an error, not something to reconcile silently.
    """
    import anndata

    var = None
    parts = []
    for path in paths:
        adata = anndata.read_h5ad(path)
        if var is None:
            var = adata.var
        elif not var.index.equals(adata.var.index):
            raise ValueError(f"{path}: its features differ from the first input's; "
                             "matrices for one loom must share a row axis")
        if "is_cell" in adata.obs:
            adata = adata[adata.obs["is_cell"].to_numpy()]
        matrix = csr_matrix(adata.X).T.tocsr().astype(np.int32)
        samples = (list(adata.obs["sample"].astype(str)) if "sample" in adata.obs
                   else [str(adata.uns.get("sample", "unknown"))] * adata.n_obs)
        parts.append((dict(adata.uns), matrix, list(adata.obs_names), samples))
    if var is None:
        raise ValueError("no input matrices")
    return var, parts


def assemble(parts, n_features: int, layer_of: Callable[[dict], str]):
    """Sum the parts into named layers on the union of their cells."""
    cells = sorted({cell for _uns, _matrix, columns, _samples in parts for cell in columns})
    layers: dict[str, csr_matrix] = {}
    for uns, matrix, columns, _samples in parts:
        name = layer_of(uns)
        placed = _reindex(matrix, columns, cells) if columns else \
            csr_matrix((n_features, len(cells)), dtype=np.int32)
        layers[name] = layers[name] + placed if name in layers else placed
    return cells, dict(sorted(layers.items()))


def _column_attrs(cells: list[str], total):
    counts_per_cell = np.asarray(total.sum(axis=0)).ravel()
    return counts_per_cell, {
        "CellID": cells,
        "total_counts": counts_per_cell,
        "is_cell": np.ones(len(cells), dtype=bool),
    }


def by_sample(parts) -> dict[str, list]:
    """The parts of each sample, for looms written one per sample.

    A sample's loom is the experiment's loom restricted to that sample's
    matrices -- the same assembly, the same cells-only rule -- so the per-sample
    and merged looms cannot disagree about a cell they both hold.
    """
    grouped: dict[str, list] = {}
    for uns, matrix, columns, samples in parts:
        for sample in sorted(set(samples)):
            keep = [index for index, name in enumerate(samples) if name == sample]
            grouped.setdefault(sample, []).append(
                (uns, matrix[:, keep], [columns[index] for index in keep], [sample] * len(keep)))
    return dict(sorted(grouped.items()))


def build_epitope_loom(h5ad_paths: list[str], loom_out: str, threads: int = 1) -> dict | None:
    """Bins x cells, one layer per epitope, from the TILES h5ad files."""
    var, parts = read_matrices(h5ad_paths)
    return _epitope_loom(var, parts, loom_out, threads)


def _epitope_loom(var, parts, loom_out: str, threads: int = 1) -> dict | None:
    cells, layers = assemble(parts, len(var), lambda uns: str(uns["epitope"]))
    if not cells:
        print("no cells in any input matrix, no loom written", file=sys.stderr)
        return None

    if len(layers) == 1:
        # One layer -- every per-epitope loom -- is its own sum. Passing the
        # layer itself as /matrix lets the writer store its compressed chunks
        # twice instead of compressing the same matrix twice.
        (total,) = layers.values()
    else:
        total = csr_matrix((len(var), len(cells)), dtype=np.int32)
        for layer in layers.values():
            total = total + layer
    counts_per_cell, col_attrs = _column_attrs(cells, total)

    # Bin names are <contig>:<start>-<end>; rsplit, because a contig name may
    # itself contain a colon.
    spans = [name.rsplit(":", 1) for name in var.index]
    row_attrs = {
        "chrom": [contig for contig, _span in spans],
        "start": np.array([int(span.split("-")[0]) for _c, span in spans], dtype=np.int64),
        "end": np.array([int(span.split("-")[1]) for _c, span in spans], dtype=np.int64),
    }
    # Carried over rather than recomputed, so the loom describes its bins
    # exactly as the h5ad does.
    for column in ("blacklisted", "mappability"):
        if column in var:
            row_attrs[column] = var[column].to_numpy()

    first = parts[0][0]
    write_loom(
        loom_out,
        # Sparse all the way to the writer, which densifies a block at a time.
        matrix=total,
        row_attrs=row_attrs,
        col_attrs=col_attrs,
        layers=layers,
        global_attrs={
            "bin_size": first.get("bin_size", ""),
            "assay": "MAbID",
            "modality": "gDNA",
            "counting_strategy": first.get("counting_strategy", ""),
            "layers": ",".join(layers),
            **kit_record_from_uns(uns for uns, *_ in parts),
        },
        threads=threads,
    )
    return {
        "epitopes": list(layers),
        "n_bins": len(var),
        "n_bins_blacklisted": int(var["blacklisted"].sum()) if "blacklisted" in var else 0,
        "n_cells": len(cells),
        "total_counts": int(counts_per_cell.sum()),
    }


def build_rna_loom(h5ad_paths: list[str], loom_out: str,
                   layer_name: str = "rna", threads: int = 1) -> dict | None:
    """Genes x cells, every sample merged into one layer, from GENE_MATRIX h5ads."""
    var, parts = read_matrices(h5ad_paths)
    return _rna_loom(var, parts, loom_out, layer_name, threads)


def _rna_loom(var, parts, loom_out: str, layer_name: str = "rna",
              threads: int = 1) -> dict | None:
    cells, layers = assemble(parts, len(var), lambda _uns: layer_name)
    if not cells:
        print("no transcriptome cells in any input matrix, no loom written", file=sys.stderr)
        return None

    total = layers[layer_name]
    counts_per_cell, col_attrs = _column_attrs(cells, total)
    row_attrs = {"gene_id": list(var.index)}
    for column in ("gene_name", "chrom", "start", "end", "strand"):
        if column in var:
            row_attrs[column] = var[column].to_numpy()

    write_loom(
        loom_out,
        matrix=total,
        row_attrs=row_attrs,
        col_attrs=col_attrs,
        # The layer duplicates /matrix so the file reads the same way as the
        # epitope loom, where /matrix is a sum and the layers are the data.
        # It is the same object, so its chunks are compressed once.
        layers=layers,
        global_attrs={"assay": "MAbID", "modality": "cDNA", "layers": layer_name,
                      **kit_record_from_uns(uns for uns, *_ in parts)},
        threads=threads,
    )
    return {
        "n_genes": len(var),
        "n_cells": len(cells),
        "total_counts": int(counts_per_cell.sum()),
    }


def build_per_sample(h5ad_paths: list[str], prefix: str, suffix: str, write,
                     per_epitope: bool = False) -> dict:
    """One loom per sample, or per sample and epitope; returns stats by file.

    Named ``<prefix>.<suffix>`` with ``{sample}`` (and ``{epitope}``) in the
    prefix replaced -- so the ligation mode can follow them, as in the split
    BAMs' ``<experiment>__<sample>__<epitope>__<mode>`` -- or
    ``<prefix>__<sample>`` when the prefix has no placeholder.

    Read once and partitioned, rather than once per sample: the matrices are
    the experiment's, and a sample is a subset of their columns.
    """
    var, parts = read_matrices(h5ad_paths)
    written = {}
    for sample, sample_parts in by_sample(parts).items():
        groups: dict[str | None, list] = {}
        for part in sample_parts:
            groups.setdefault(str(part[0]["epitope"]) if per_epitope else None, []).append(part)
        for epitope, group in sorted(groups.items(), key=lambda item: str(item[0])):
            name = prefix.replace("{sample}", sample) if "{sample}" in prefix else f"{prefix}__{sample}"
            if epitope is not None:
                name = name.replace("{epitope}", epitope)
            out = f"{name}.{suffix}"
            stats = write(var, group, out)
            if stats is not None:
                written[Path(out).name] = stats
    return written


def _write_stats(path: str | None, stats_by_file: dict) -> None:
    if path:
        with open(path, "w") as handle:
            yaml.safe_dump(stats_by_file, handle, default_flow_style=False)
    for name, stats in stats_by_file.items():
        print(f"{name}: {stats}", file=sys.stderr)


def _parser(prog: str, description: str) -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog=prog, description=description,
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--h5ad", nargs="+", required=True,
                        help="Matrices to assemble; read in sorted order, so the "
                             "result does not depend on the order given")
    parser.add_argument("--out", required=True,
                        help="The loom; with --per-sample, a name in which "
                             "{sample} is replaced by each sample (or to which "
                             "__<sample> is appended)")
    parser.add_argument("--per-sample", action="store_true",
                        help="Write one loom per sample instead of one for all")
    parser.add_argument("--per-epitope", action="store_true",
                        help="With --per-sample, one per sample and epitope; "
                             "{epitope} in --out is replaced by each")
    parser.add_argument("--statistics")
    parser.add_argument("--threads", type=int, default=1,
                        help="Threads compressing the dense matrices; the files "
                             "are byte-identical whatever the number")
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = _parser("epidex-loom-merge",
                     "Multi-layer epitope loom (bins x cells) from TILES h5ad files.")
    args = parser.parse_args(argv)
    if args.per_sample:
        write = lambda var, parts, out: _epitope_loom(var, parts, out, args.threads)
        _write_stats(args.statistics,
                     build_per_sample(sorted(args.h5ad), args.out, "epi.loom", write,
                                      per_epitope=args.per_epitope))
        return 0
    stats = build_epitope_loom(sorted(args.h5ad), args.out, args.threads)
    if stats is not None:
        _write_stats(args.statistics, {Path(args.out).name: stats})
    return 0


def rna_main(argv: list[str] | None = None) -> int:
    parser = _parser("epidex-loom-rna",
                     "Transcriptome loom (genes x cells) from GENE_MATRIX h5ad files.")
    parser.add_argument("--layer-name", default="rna")
    args = parser.parse_args(argv)
    write = lambda var, parts, out: _rna_loom(var, parts, out, args.layer_name, args.threads)
    if args.per_sample:
        _write_stats(args.statistics,
                     build_per_sample(sorted(args.h5ad), args.out, "rna.loom", write))
        return 0
    stats = build_rna_loom(sorted(args.h5ad), args.out, args.layer_name, args.threads)
    if stats is not None:
        _write_stats(args.statistics, {Path(args.out).name: stats})
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
