"""Cell x gene count matrix from a tagged transcriptome BAM.

The counting itself is already done upstream: the cDNA tagger assigns each read
to a gene from the GTF (``GN``/``gn``) and flags PCR duplicates on
``(gene_id, UMI, cell barcode)``. This assembles those calls into a matrix, so
the values are UMI-deduplicated counts without a second deduplication pass.

Output is an ``.h5ad`` with cells on ``obs`` and genes on ``var`` -- the
orientation scanpy and muon expect, and the transpose of the Loom convention
used for the binned epitope matrices.

The gene axis is the full GTF, not only the genes that were observed, so every
sample shares an identical ``var`` and concatenation needs no reindexing.
"""

from __future__ import annotations

import argparse
import gzip
import sys
from pathlib import Path

import numpy as np

from .cells import read_whitelist
from .core import KIT_RECORD_UNS_KEY, RNA_MODALITY, kit_record_from_bams
from .counting import count_genes, sample_of_split, stack_by_cell, write_per_sample
from .genes import parse_genes


def build_gene_anndata(
    bam_paths: str | Path | list,
    gtf_path: str,
    mapq_threshold: int = 10,
    cells_keep: set[str] | None = None,
    modality_name: str = RNA_MODALITY,
):
    """Cells x genes for one genome: every sample's transcriptome BAM,
    stacked, each row keeping its ``obs['sample']``."""
    import anndata
    import pandas as pd

    genes = parse_genes(gtf_path)
    ids = [g.gene_id for g in genes]
    index = {gene_id: i for i, gene_id in enumerate(ids)}

    # count_genes returns (genes x cells); AnnData wants (cells x genes).
    paths = [bam_paths] if isinstance(bam_paths, (str, Path)) else list(bam_paths)
    parts = []
    for path in paths:
        counted, part_cells = count_genes(path, ids, index, mapq_threshold=mapq_threshold)
        parts.append((counted.T.tocsr(), part_cells, sample_of_split(path)))
    matrix, cells, samples = stack_by_cell(parts)

    # Every barcode is kept and marked, as in the tile matrices: is_cell is
    # the whitelist's fixed UMI threshold, and cell calling proper is left
    # downstream.
    umis_per_cell = np.asarray(matrix.sum(axis=1)).ravel()
    is_cell = np.array([cells_keep is None or cell in cells_keep for cell in cells], dtype=bool)
    stats = {
        "samples": len(set(samples)),
        "barcodes": len(cells),
        "cells": int(is_cell.sum()),
        "genes": len(ids),
        "umis": int(umis_per_cell.sum()),
        "umis_in_cells": int(umis_per_cell[is_cell].sum()),
    }

    obs = pd.DataFrame(index=pd.Index(cells, name="barcode"))
    obs["n_umis"] = umis_per_cell
    obs["is_cell"] = is_cell
    obs["sample"] = samples

    var = pd.DataFrame(
        {
            "gene_name": [g.name for g in genes],
            "chrom": [g.contig for g in genes],
            "start": np.array([g.start for g in genes], dtype=np.int64),
            "end": np.array([g.end for g in genes], dtype=np.int64),
            "strand": [g.strand for g in genes],
        },
        index=pd.Index(ids, name="gene_id"),
    )

    adata = anndata.AnnData(X=matrix, obs=obs, var=var)
    adata.uns["epitope"] = modality_name
    adata.uns["modality"] = "cDNA"
    adata.uns["counting_strategy"] = "umi"
    return adata, stats


def write_mtx(adata, directory: str | Path) -> None:
    """CellRanger-style triplet, for tools that read that layout (Seurat's Read10X).

    Genes are rows in this format, the transpose of the AnnData held in memory.
    Cells only -- CellRanger's "filtered" matrix: the format has no column for
    marking a barcode, so the background the h5ad keeps and marks is left out.
    """
    from scipy.io import mmwrite

    if "is_cell" in adata.obs:
        adata = adata[adata.obs["is_cell"].to_numpy()]

    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)

    matrix_path = directory / "matrix.mtx"
    mmwrite(str(matrix_path), adata.X.T.tocoo(), field="integer")
    with open(matrix_path, "rb") as raw, gzip.open(f"{matrix_path}.gz", "wb") as out:
        out.writelines(raw)
    matrix_path.unlink()

    with gzip.open(directory / "barcodes.tsv.gz", "wt") as handle:
        handle.writelines(f"{barcode}\n" for barcode in adata.obs_names)
    with gzip.open(directory / "features.tsv.gz", "wt") as handle:
        for gene_id, name in zip(adata.var_names, adata.var["gene_name"]):
            handle.write(f"{gene_id}\t{name}\tGene Expression\n")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="epidex-genes",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description=__doc__.split("\n\n")[0],
    )
    parser.add_argument("--bam-in", nargs="+", required=True,
                        help="Transcriptome split BAMs, one per sample; stacked")
    parser.add_argument("--gtf", required=True)
    parser.add_argument("--out", required=True, help="Output .h5ad")
    parser.add_argument("--min-mapping-quality", type=int, default=10)
    parser.add_argument("--cells", default=None,
                        help="Whitelist from epidex-cells; one barcode per line")
    parser.add_argument("--modality-name", default=RNA_MODALITY,
                        help="Modality key used when the matrix joins a MuData")
    parser.add_argument("--mtx-dir", default=None,
                        help="Also write a CellRanger-style mtx triplet here")
    parser.add_argument("--statistics", help="Path to write a YAML statistics file")
    parser.add_argument("--split-out", default=None,
                        help="Also write one h5ad per sample, {sample} in this "
                             "name replaced by each")
    args = parser.parse_args(argv)

    adata, stats = build_gene_anndata(
        bam_paths=sorted(args.bam_in),
        gtf_path=args.gtf,
        mapq_threshold=args.min_mapping_quality,
        cells_keep=read_whitelist(args.cells),
        modality_name=args.modality_name,
    )
    record = kit_record_from_bams(sorted(args.bam_in))
    if record:
        adata.uns[KIT_RECORD_UNS_KEY] = record
    adata.write_h5ad(args.out)
    if args.split_out:
        write_per_sample(adata, args.split_out)
    if args.mtx_dir:
        write_mtx(adata, args.mtx_dir)

    if args.statistics:
        import yaml
        with open(args.statistics, "w") as handle:
            yaml.safe_dump({"gene_matrix": stats}, handle, default_flow_style=False)
    print(f"{adata.n_obs} cells x {adata.n_vars} genes -> {args.out}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
