"""Fixed-width tile matrices (h5ad) and per-epitope MuData from tagged BAMs.

Counted the same way as the loom, from the same epitope-split BAMs: one count
per ligation event, placed at the fragment's assigned cut site (the ``DS`` tag).
The loom and the h5ad are then the same matrix transposed, rather than two
different measurements of the same reads. A cut site exists once per fragment
in every read mode, which a fragment (needing a mate for its length) does not.
Fragment files are written for external tools and do not feed these matrices.

Bin names are ``<contig>:<start>-<end>`` using the reference's own contig names.
"""

from __future__ import annotations

import argparse
import sys
from collections import defaultdict
from collections.abc import Iterable
from pathlib import Path

import numpy as np

from .core import (KIT_RECORD_UNS_KEY, contig_alias, kit_record_from_bams, kit_record_from_uns,
                   merge_kit_records, open_bed)

from .cells import read_whitelist
from .counting import build_bins, count_bam, sample_of_split, stack_by_cell, write_per_sample
from .mappability import load_for_bins as load_mappability


def read_chrom_sizes(path: str | Path) -> dict[str, int]:
    sizes: dict[str, int] = {}
    with open(path) as handle:
        for line in handle:
            if not line.strip():
                continue
            name, length = line.split()[:2]
            sizes[name] = int(length)
    return sizes


def read_blacklist(
    path: str | Path | None, known_contigs: Iterable[str] | None = None
) -> dict[str, list[tuple[int, int]]]:
    """BED intervals to exclude, grouped by contig and sorted.

    ``path`` may be plain, gzipped or a zip archive holding one BED (open_bed).

    ``known_contigs`` is the reference's own contig list, used to reconcile
    naming. Published blacklists are UCSC-named (chr1) while Ensembl
    assemblies are not (1), so without this every interval matches no contig
    and the blacklist silently does nothing at all -- the matrices look fine
    and quietly keep their artefact bins.
    """
    if not path:
        return {}
    known = set(known_contigs or ())
    regions: dict[str, list[tuple[int, int]]] = defaultdict(list)
    with open_bed(path) as handle:
        for line in handle:
            if line.startswith(("#", "track", "browser")) or not line.strip():
                continue
            fields = line.split()
            if len(fields) < 3:
                continue
            regions[contig_alias(fields[0], known)].append(
                (int(fields[1]), int(fields[2]))
            )
    return {contig: sorted(spans) for contig, spans in regions.items()}


#: Where a counted cut site ends up relative to the tile matrix.
IN_MATRIX = "matrix"
BLACKLISTED = "blacklisted"
OFF_CHROMOSOME_SET = "off_chromosome_set"


class MatrixFootprint:
    """Which cut sites a tile matrix counts: on the chromosome set, and not in
    a blacklisted bin.

    One definition, used by TILES to zero its bins and by the epitope split to
    tally, per cell, the counts the matrices will actually hold -- so the cell
    whitelist is decided on the same counts it is then applied to. A bin is
    blacklisted when any blacklist interval overlaps it at all, the whole bin
    and not only the overlapping bases, because a matrix cannot hold part of a
    bin.
    """

    def __init__(self, chrom_sizes: dict[str, int], bin_size: int,
                 blacklist_path: str | Path | None = None):
        self.chrom_sizes = chrom_sizes
        self.bin_size = bin_size
        self.excluded: set[tuple[str, int]] = set()
        for contig, spans in read_blacklist(blacklist_path, chrom_sizes).items():
            if contig not in chrom_sizes:
                continue
            for start, end in spans:
                if end <= start:
                    continue
                # Half-open [start, end) touches bins start//size .. (end-1)//size.
                for index in range(start // bin_size, (end - 1) // bin_size + 1):
                    self.excluded.add((contig, index))

    def classify(self, contig: str, position: int) -> str:
        if contig not in self.chrom_sizes:
            return OFF_CHROMOSOME_SET
        if (contig, position // self.bin_size) in self.excluded:
            return BLACKLISTED
        return IN_MATRIX

    def is_excluded(self, contig: str, start: int) -> bool:
        return (contig, start // self.bin_size) in self.excluded


def _matrix_for(bam_path, bins, bin_index, bin_size, mapq_threshold):
    """(cells x bins) counts, the transpose of the loom orientation."""
    matrix, cells = count_bam(
        bam_path, bins, bin_index, bin_size,
        mapq_threshold=mapq_threshold,
    )
    return matrix.T.tocsr(), cells


def build_anndata(
    bam_paths: str | Path | list,
    chrom_sizes_path: str | Path,
    bin_size: int,
    cells_keep: set[str] | None = None,
    mapq_threshold: int = 10,
    obs_fields: dict[str, str] | None = None,
    uns_fields: dict[str, str] | None = None,
    blacklist_path: str | Path | None = None,
    mappability_path: str | Path | None = None,
):
    """Tile matrix for one genome, epitope and ligation mode.

    One per epitope, not per sample: the samples' split BAMs are counted one by
    one and stacked, each row keeping its ``obs['sample']``.
    """
    import anndata
    import pandas as pd

    chrom_sizes = read_chrom_sizes(chrom_sizes_path)
    bins, bin_index = build_bins(chrom_sizes, bin_size)
    names = [f"{contig}:{start}-{end}" for contig, start, end in bins]

    paths = [bam_paths] if isinstance(bam_paths, (str, Path)) else list(bam_paths)
    matrix, cells, samples = stack_by_cell([
        (*_matrix_for(path, bins, bin_index, bin_size, mapq_threshold), sample_of_split(path))
        for path in paths
    ])

    # Blacklisted bins are zeroed rather than removed, so the bin axis stays
    # identical across samples and concatenation needs no reindexing.
    footprint = MatrixFootprint(chrom_sizes, bin_size, blacklist_path)
    excluded = np.array([footprint.is_excluded(contig, start) for contig, start, _end in bins],
                        dtype=bool)
    # Zeroed in place on the CSR arrays: a LIL round trip would hold a Python
    # list per row on top of the matrix.
    if excluded.any():
        matrix.data[excluded[matrix.indices]] = 0
        matrix.eliminate_zeros()

    # Every barcode is kept and MARKED, not filtered: calling cells properly is
    # left downstream, and the background costs little here -- the matrix is
    # sparse, and on hg38 the 91k background barcodes add 0.6M counts to 77M
    # and 3.5% to the file. is_cell is the whitelist's fixed threshold.
    is_cell = np.array(
        [cells_keep is None or cell in cells_keep for cell in cells], dtype=bool
    )
    counts_per_barcode = np.asarray(matrix.sum(axis=1)).ravel()
    stats = {
        "samples": len(set(samples)),
        "barcodes": len(cells),
        "cells": int(is_cell.sum()),
        "bins": len(names),
        "bins_blacklisted": int(excluded.sum()),
        "counts": int(counts_per_barcode.sum()),
        "counts_in_cells": int(counts_per_barcode[is_cell].sum()),
    }

    obs = pd.DataFrame(index=pd.Index(cells, name="barcode"))
    obs["n_counts"] = counts_per_barcode
    obs["is_cell"] = is_cell
    obs["sample"] = samples
    for key, value in (obs_fields or {}).items():
        obs[key] = value

    var = pd.DataFrame(index=pd.Index(names, name="bin"))
    if excluded.any():
        var["blacklisted"] = excluded
    # Matched by coordinate, not by position: the cache covers the whole
    # reference while these bins are the selected chromosome set.
    if mappability_path:
        var["mappability"] = load_mappability(str(mappability_path), bin_size, bins)
    adata = anndata.AnnData(X=matrix, obs=obs, var=var)
    adata.uns["bin_size"] = bin_size
    adata.uns["counting_strategy"] = "cut_site"
    for key, value in (uns_fields or {}).items():
        adata.uns[key] = value
    return adata, stats


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="epidex-tiles",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description=__doc__.split("\n\n")[0],
    )
    parser.add_argument("--bam-in", nargs="+", required=True,
                        help="The epitope-split BAMs of one epitope and ligation "
                             "mode, one per sample; stacked into one matrix")
    parser.add_argument("--chrom-sizes", required=True)
    parser.add_argument("--out", required=True, help="Output .h5ad")
    parser.add_argument("--bin-size", type=int, required=True)
    parser.add_argument("--min-mapping-quality", type=int, default=10)
    parser.add_argument("--blacklist", default=None,
                        help="BED of regions to zero out")
    parser.add_argument("--mappability", default=None,
                        help="Per-bin mappability (.npz) from epidex-mappability")
    parser.add_argument("--cells", default=None,
                        help="Whitelist from epidex-cells; one barcode per line")
    parser.add_argument("--epitope", default=None, help="Value for obs['epitope']")
    parser.add_argument("--ligation", default=None,
                        help="Ligation mode the source BAM was split under")
    parser.add_argument("--statistics", help="Path to write a YAML statistics file")
    parser.add_argument("--split-out", default=None,
                        help="Also write one h5ad per sample, {sample} in this "
                             "name replaced by each")
    args = parser.parse_args(argv)

    # obs['sample'] comes from each BAM's own name, since one matrix holds
    # every sample of its epitope.
    fields = {k: v for k, v in
              (("epitope", args.epitope), ("ligation", args.ligation)) if v}
    adata, stats = build_anndata(
        sorted(args.bam_in), args.chrom_sizes, args.bin_size,
        cells_keep=read_whitelist(args.cells),
        mapq_threshold=args.min_mapping_quality,
        obs_fields={k: v for k, v in fields.items() if k != "ligation"},
        uns_fields=fields,
        blacklist_path=args.blacklist,
        mappability_path=args.mappability,
    )
    record = kit_record_from_bams(sorted(args.bam_in))
    if record:
        adata.uns[KIT_RECORD_UNS_KEY] = record
    adata.write_h5ad(args.out)
    if args.split_out:
        write_per_sample(adata, args.split_out)

    if args.statistics:
        import yaml
        with open(args.statistics, "w") as handle:
            yaml.safe_dump({"tiles": stats}, handle, default_flow_style=False)
    print(f"{adata.n_obs} cells x {adata.n_vars} bins -> {args.out}", file=sys.stderr)
    return 0


def annotate_species(modalities: dict, tables: list[str], genome: str) -> None:
    """Species call, fraction, confidence and per-genome fragments in obs.

    Only barnyard cells have a row; the others get an empty call, which reads
    as "not from a barnyard well" rather than as a species.
    """
    import pandas as pd

    from .barnyard import species_by_cell

    species = species_by_cell(tables, genome)
    if not species:
        return
    per_genome = sorted({key for row in species.values() for key in row
                         if key.startswith("fragments_")})
    for adata in modalities.values():
        rows = [species.get(name) for name in adata.obs_names]
        adata.obs["species_call"] = pd.Categorical([r["call"] if r else "" for r in rows])
        for column in ("fraction", "confidence"):
            adata.obs[f"species_{column}"] = [float(r[column]) if r else float("nan") for r in rows]
        for column in per_genome:
            adata.obs[f"species_{column}"] = [int(r[column]) if r else 0 for r in rows]


def mudata_main(argv: list[str] | None = None) -> int:
    """Concatenate per-epitope h5ad files into one MuData object."""
    parser = argparse.ArgumentParser(
        prog="epidex-mudata",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description="Group h5ad tile matrices by epitope into a .h5mu",
    )
    parser.add_argument("--h5ad", nargs="+", required=True)
    parser.add_argument("--out", required=True, help="Output .h5mu")
    parser.add_argument("--species", nargs="*", default=[],
                        help="epidex-barnyard --cells tables: adds each barnyard cell's "
                             "species call to obs")
    parser.add_argument("--genome", help="The genome these matrices are on (with --species)")
    args = parser.parse_args(argv)

    import anndata
    import mudata

    by_epitope: dict[str, list] = defaultdict(list)
    unses: dict[str, list] = defaultdict(list)
    for path in args.h5ad:
        adata = anndata.read_h5ad(path)
        # uns holds the epitope even for an empty matrix; obs does not exist
        # when no cell passed the fragment threshold.
        epitope = str(adata.uns.get("epitope") or Path(path).stem)
        by_epitope[epitope].append(adata)
        unses[epitope].append(adata.uns)

    # One modality per epitope plus 'rna', samples concatenated within each.
    # Modalities may have different var -- bins for the epitopes, genes for the
    # transcriptome -- which is exactly what MuData is for.
    modalities = {
        epitope: anndata.concat(parts, merge="first", join="outer", fill_value=0)
        for epitope, parts in by_epitope.items()
    }
    if not modalities:
        print("no input matrices; nothing written", file=sys.stderr)
        return 0

    if args.species and args.genome:
        annotate_species(modalities, args.species, args.genome)

    # concat drops uns, so each modality gets its own kit record back (the
    # transcriptome's names the cDNA tag library), and the MuData one record
    # naming every tag library its modalities were demultiplexed with.
    records = {}
    for epitope, adata in modalities.items():
        record = kit_record_from_uns(unses[epitope])
        if record:
            adata.uns[KIT_RECORD_UNS_KEY] = record
            records[epitope] = record
    mdata = mudata.MuData(modalities)
    if records:
        mdata.uns[KIT_RECORD_UNS_KEY] = merge_kit_records(list(records.values()))
    mdata.write_h5mu(args.out)
    print(f"{len(modalities)} epitopes -> {args.out}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
