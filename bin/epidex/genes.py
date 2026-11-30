"""Gene annotation lookup for transcriptomic reads.

The previous pipeline's cDNA tagger read a ``GN`` tag but nothing in the
workflow ever wrote one, so gene assignment is implemented here: parse gene
features out of the GTF, index them per contig, and assign a read to the gene
its alignment overlaps.
"""

from __future__ import annotations

import gzip
import re
from bisect import bisect_right
from dataclasses import dataclass

from .core import contig_variants, naming_style

GENE_ID = re.compile(r'gene_id "([^"]+)"')
GENE_NAME = re.compile(r'gene_name "([^"]+)"')


@dataclass(frozen=True)
class Gene:
    gene_id: str
    name: str
    contig: str
    start: int          # 0-based, inclusive
    end: int            # 0-based, exclusive
    strand: str


def _open(path: str):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def parse_genes(gtf_path: str) -> list[Gene]:
    """Read every ``gene`` feature from a GTF."""
    genes: list[Gene] = []
    with _open(gtf_path) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[2] != "gene":
                continue
            attributes = fields[8]
            match = GENE_ID.search(attributes)
            if not match:
                continue
            name = GENE_NAME.search(attributes)
            genes.append(
                Gene(
                    gene_id=match.group(1),
                    name=name.group(1) if name else match.group(1),
                    contig=fields[0],
                    start=int(fields[3]) - 1,
                    end=int(fields[4]),
                    strand=fields[6],
                )
            )
    return genes


class GeneIndex:
    """Overlap lookup over gene bodies, per contig."""

    def __init__(self, genes: list[Gene]):
        self.genes = sorted(genes, key=lambda g: (g.contig, g.start))
        self._by_contig: dict[str, list[Gene]] = {}
        for gene in self.genes:
            self._by_contig.setdefault(gene.contig, []).append(gene)
        # Index under both spellings, so a UCSC GTF against an Ensembl BAM (or
        # the reverse) resolves instead of assigning no gene to any read. The
        # alias points at the same list, so this costs keys, not memory.
        for contig in list(self._by_contig):
            for variant in contig_variants(contig):
                self._by_contig.setdefault(variant, self._by_contig[contig])
        # Running maximum of gene ends, so the scan can stop early: genes are
        # sorted by start, but they nest and overlap, so a plain bisect on
        # start is not sufficient on its own.
        self.naming = naming_style([g.contig for g in self.genes])
        self._starts = {c: [g.start for g in gs] for c, gs in self._by_contig.items()}
        self._max_end = {}
        for contig, gs in self._by_contig.items():
            running, best = [], 0
            for gene in gs:
                best = max(best, gene.end)
                running.append(best)
            self._max_end[contig] = running

    def overlapping(self, contig: str, start: int, end: int) -> list[Gene]:
        genes = self._by_contig.get(contig)
        if not genes:
            return []
        starts = self._starts[contig]
        max_end = self._max_end[contig]
        upper = bisect_right(starts, end)          # genes starting after the read cannot overlap
        hits = []
        for i in range(upper - 1, -1, -1):
            if max_end[i] <= start:
                break                              # nothing earlier can reach the read either
            gene = genes[i]
            if gene.start < end and gene.end > start:
                hits.append(gene)
        return hits

    def assign(self, contig: str, start: int, end: int, strand: str | None = None) -> Gene | None:
        """Best single gene for a read. Ambiguous overlaps return None."""
        hits = self.overlapping(contig, start, end)
        if strand is not None:
            stranded = [g for g in hits if g.strand == strand]
            if stranded:
                hits = stranded
        if len(hits) != 1:
            return None                            # zero, or ambiguous between genes
        return hits[0]

    def __len__(self) -> int:
        return len(self.genes)


def gene_order(genes: list[Gene]) -> tuple[list[str], dict[str, int]]:
    ids = [g.gene_id for g in genes]
    return ids, {gene_id: i for i, gene_id in enumerate(ids)}
