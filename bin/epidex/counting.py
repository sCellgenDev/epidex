"""Binned count matrices from tagged MAbID BAMs.

Reads are assigned to fixed-width genomic bins by their predicted cut site
(the ``DS`` tag), not their alignment start, so a fragment is counted where the
restriction enzyme actually cut.
"""

from __future__ import annotations

from array import array
from collections import Counter
from pathlib import Path

import numpy as np
import pysam
from scipy.sparse import coo_matrix, csr_matrix, dok_matrix

from .core import TAG_MISSING_VALUE, cell_identity, epitope_ends
from .cut_sites import has_cut_site


def counts_once(read: pysam.AlignedSegment) -> bool:
    """Whether this record is its fragment's single representative.

    In paired-end mode the tagger sets ``cM=0`` on the mate that must not be
    counted, otherwise every matrix entry would be doubled. A missing tag means
    single-end, where every read stands for its own fragment.
    """
    return not read.has_tag("cM") or read.get_tag("cM") == 1


def alignment_passes(
    read: pysam.AlignedSegment, mapq_threshold: int = 0, allow_duplicates: bool = False
) -> bool:
    """Alignment-level QC, shared by every consumer of a tagged BAM.

    One predicate for all of them, so the same BAM gives the same read counts
    whichever tool reads it. The tagger sets qcfail whenever it writes an RR, so testing the
    flag covers every rejection reason without enumerating them.
    """
    return (
        not read.is_unmapped
        and not read.is_secondary
        and not read.is_supplementary
        and (allow_duplicates or not read.is_duplicate)
        and not read.is_qcfail
        and read.mapping_quality >= mapq_threshold
    )


def read_passes(read: pysam.AlignedSegment, mapq_threshold: int = 0) -> bool:
    """A read counts if it was assigned a cut site and survived every filter."""
    return (
        has_cut_site(read)
        and counts_once(read)
        and alignment_passes(read, mapq_threshold)
    )


def n_bins(contig_length: int, bin_size: int) -> int:
    return (contig_length + bin_size - 1) // bin_size


def build_bins(
    contig_lengths: dict[str, int], bin_size: int
) -> tuple[list[tuple[str, int, int]], dict[tuple[str, int, int], int]]:
    """Enumerate every genomic bin once, in contig order."""
    bins: list[tuple[str, int, int]] = []
    for contig, length in contig_lengths.items():
        for index in range(n_bins(length, bin_size)):
            start = index * bin_size
            bins.append((contig, start, min(start + bin_size, length)))
    return bins, {b: i for i, b in enumerate(bins)}


def count_bam(
    bam_path: str,
    bins: list[tuple[str, int, int]],
    bin_index: dict[tuple[str, int, int], int],
    bin_size: int,

    mapq_threshold: int = 10,
    epitope: str | None = None,
) -> tuple[csr_matrix, list[str]]:
    """Count reads into (bin x sample).

    Each counted read appends its bin and cell to two int32 arrays, and the
    pairs are summed once at the end: 8 bytes a read. A dict per distinct
    (bin, cell) pair instead pushes TILES past 60 GB on a deep library.
    """
    samples: list[str] = []
    sample_index: dict[str, int] = {}
    rows = array("i")
    columns = array("i")
    # Per reference id, the matrix row of each of its bins or -1. Built from
    # bin_index with the same keys the lookup always used -- the header's
    # contig length closes the last bin -- so a contig whose length differs
    # from chrom_sizes still loses exactly the bins it lost before.
    lookups: dict[int, array] = {}

    with pysam.AlignmentFile(bam_path) as handle:

        def lookup_for(reference_id: int) -> array:
            name = handle.get_reference_name(reference_id)
            length = handle.lengths[reference_id]
            return array("q", (
                bin_index.get((name, start, min(start + bin_size, length)), -1)
                for start in range(0, n_bins(length, bin_size) * bin_size, bin_size)
            ))

        for read in handle:
            if not read_passes(read, mapq_threshold):
                continue
            # EP names both ligations, so the filter asks whether this epitope
            # is one of them rather than whether it is the whole tag.
            if epitope is not None and epitope not in epitope_ends(read):
                continue
            cell = cell_identity(read)
            if cell is None:
                continue

            sample = cell
            if sample == TAG_MISSING_VALUE:
                continue
            if sample not in sample_index:
                sample_index[sample] = len(samples)
                samples.append(sample)

            reference_id = read.reference_id
            lookup = lookups.get(reference_id)
            if lookup is None:
                lookup = lookups[reference_id] = lookup_for(reference_id)
            # A cut site off either end of the contig has no bin.
            slot = int(read.get_tag("DS")) // bin_size
            index = lookup[slot] if 0 <= slot < len(lookup) else -1
            if index < 0:
                continue
            rows.append(index)
            columns.append(sample_index[sample])

    # coo -> csr sums the repeated (bin, cell) pairs into one entry each.
    matrix = coo_matrix(
        (np.ones(len(rows), dtype=np.int32),
         (np.frombuffer(rows, dtype=np.int32), np.frombuffer(columns, dtype=np.int32))),
        shape=(len(bins), max(1, len(samples))),
    )
    return matrix.tocsr(), samples


def sample_of_split(path: str | Path) -> str:
    """The sample field of a split BAM, ``<experiment>__<sample>__<epitope>__<mode>.bam``.

    Counted from the end, because the experiment may contain separators of its
    own.
    """
    fields = Path(path).name.removesuffix(".bam").split("__")
    return fields[-3] if len(fields) >= 4 else Path(path).stem


def write_per_sample(adata, template: str) -> list[str]:
    """Write one h5ad per sample, ``{sample}`` in ``template`` naming each.

    The stacked matrix split back apart by ``obs['sample']``: every row, obs
    column and uns entry as the stacked file has them, so the two cannot
    disagree about a barcode. Returns the paths written.
    """
    if "{sample}" not in template:
        raise ValueError(f"{template!r} has no {{sample}} placeholder")
    samples = adata.obs["sample"].astype(str)
    written = []
    for sample in sorted(samples.unique()):
        out = template.replace("{sample}", sample)
        adata[(samples == sample).to_numpy()].copy().write_h5ad(out)
        written.append(out)
    return written


def stack_by_cell(parts) -> tuple[csr_matrix, list[str], list[str]]:
    """Stack per-BAM (cells x features) matrices into one, one row per cell.

    ``parts`` is ``[(matrix, cells, sample)]``. A matrix is per genome and
    epitope, not per sample, so the samples' split BAMs are counted one by one
    and their rows stacked; each row keeps the sample it came from. A barcode
    met in two inputs -- only possible when two libraries share a sample name
    -- is one cell, and its rows are summed rather than duplicated.
    """
    position: dict[str, int] = {}
    cells: list[str] = []
    samples: list[str] = []
    rows, cols, data = [], [], []
    n_features = parts[0][0].shape[1] if parts else 0
    for matrix, part_cells, sample in parts:
        mapping = np.empty(len(part_cells), dtype=np.int64)
        for index, cell in enumerate(part_cells):
            if cell not in position:
                position[cell] = len(cells)
                cells.append(cell)
                samples.append(sample)
            mapping[index] = position[cell]
        coo = matrix.tocoo()
        rows.append(mapping[coo.row])
        cols.append(coo.col)
        data.append(coo.data)
    if not cells:
        return csr_matrix((0, n_features), dtype=np.int32), [], []
    stacked = csr_matrix(
        (np.concatenate(data), (np.concatenate(rows), np.concatenate(cols))),
        shape=(len(cells), n_features), dtype=np.int32,
    )
    stacked.sum_duplicates()
    return stacked, cells, samples


def count_genes(
    bam_path: str,
    gene_order: list[str],
    gene_index: dict[str, int],

    gene_tag: str = "GN",
    mapq_threshold: int = 10,
) -> tuple[csr_matrix, list[str]]:
    """Count reads into (gene x cell) using the GN tag written by the tagger."""
    samples: list[str] = []
    sample_position: dict[str, int] = {}
    entries: Counter[tuple[int, int]] = Counter()

    with pysam.AlignmentFile(bam_path) as handle:
        for read in handle:
            if (
                read.is_unmapped
                or read.is_secondary
                or read.is_supplementary
                or read.is_duplicate
                or read.is_qcfail
                or read.mapping_quality < mapq_threshold
                or not counts_once(read)
            ):
                continue
            cell = cell_identity(read)
            if not read.has_tag(gene_tag) or cell is None:
                continue

            gene = str(read.get_tag(gene_tag))
            row = gene_index.get(gene)
            if row is None:
                continue

            sample = cell
            if sample == TAG_MISSING_VALUE:
                continue
            if sample not in sample_position:
                sample_position[sample] = len(samples)
                samples.append(sample)
            entries[(row, sample_position[sample])] += 1

    matrix = dok_matrix((len(gene_order), max(1, len(samples))), dtype=np.int32)
    for (row, column), value in entries.items():
        matrix[row, column] = value
    return matrix.tocsr(), samples
