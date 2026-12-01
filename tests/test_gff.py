"""GFF3 to GTF: the layouts annotations come in, and what the pipeline reads."""
import gzip
import re

import pytest

from epidex import gff
from epidex.genes import parse_genes

ENSEMBL = """\
##gff-version 3
##sequence-region 19 1 61420004
19\tensembl_havana\tgene\t100\t900\t.\t+\t.\tID=gene:ENSG1;Name=Abc1;biotype=protein_coding;gene_id=ENSG1
19\tensembl_havana\tmRNA\t100\t900\t.\t+\t.\tID=transcript:ENST1;Parent=gene:ENSG1;Name=Abc1-201;biotype=protein_coding;transcript_id=ENST1
19\tensembl_havana\texon\t100\t200\t.\t+\t.\tParent=transcript:ENST1;Name=ENSE1
19\tensembl_havana\tCDS\t150\t200\t.\t+\t0\tID=CDS:P1;Parent=transcript:ENST1
19\tensembl_havana\texon\t700\t900\t.\t+\t.\tParent=transcript:ENST1;Name=ENSE2
19\tensembl_havana\tCDS\t700\t750\t.\t+\t2\tID=CDS:P1;Parent=transcript:ENST1
###
19\thavana\tncRNA_gene\t2000\t2500\t.\t-\t.\tID=gene:ENSG2;Name=Lnc%3B2;biotype=lncRNA;gene_id=ENSG2
19\thavana\tlnc_RNA\t2000\t2500\t.\t-\t.\tID=transcript:ENST2;Parent=gene:ENSG2;biotype=lncRNA;transcript_id=ENST2
19\thavana\texon\t2000\t2100\t.\t-\t.\tParent=transcript:ENST2
19\thavana\texon\t2400\t2500\t.\t-\t.\tParent=transcript:ENST2
"""

REFSEQ = """\
##gff-version 3
NC_1.1\tBestRefSeq\tgene\t10\t500\t.\t+\t.\tID=gene-Foo;gene=Foo;gene_biotype=protein_coding
NC_1.1\tBestRefSeq\tmRNA\t10\t500\t.\t+\t.\tID=rna-NM_1.1;Parent=gene-Foo;gene=Foo
NC_1.1\tBestRefSeq\tmRNA\t10\t300\t.\t+\t.\tID=rna-NM_2.1;Parent=gene-Foo;gene=Foo
NC_1.1\tBestRefSeq\texon\t10\t100\t.\t+\t.\tID=exon-1;Parent=rna-NM_1.1,rna-NM_2.1
NC_1.1\tBestRefSeq\texon\t400\t500\t.\t+\t.\tID=exon-2;Parent=rna-NM_1.1
NC_1.1\tBestRefSeq\texon\t250\t300\t.\t+\t.\tID=exon-3;Parent=rna-NM_2.1
NC_1.1\tBestRefSeq\tgene\t900\t990\t.\t-\t.\tID=gene-Bar;gene=Bar;gene_biotype=pseudogene
##FASTA
>NC_1.1
ACGT
"""

NO_GENE_LAYER = """\
c1\tmaker\tmRNA\t1\t100\t.\t+\t.\tID=t1;Name=T1
c1\tmaker\tCDS\t1\t40\t.\t+\t0\tID=t1.cds;Parent=t1
c1\tmaker\tCDS\t60\t100\t.\t+\t2\tID=t1.cds;Parent=t1
c1\tmaker\texon\t300\t400\t.\t+\t.\tParent=unknown
"""


def _convert(text):
    counts = {}
    lines = list(gff.convert(gff.read_gff_text(text), counts))
    rows = [line.rstrip("\n").split("\t") for line in lines]
    for row in rows:
        row[8] = dict(re.findall(r'(\S+) "([^"]*)"', row[8]))
    return rows, counts


def test_ensembl_layout():
    rows, counts = _convert(ENSEMBL)
    assert counts == {"genes": 2, "transcripts": 2, "exons": 4, "cds": 2, "orphans": 0}
    assert [r[2] for r in rows] == ["gene", "transcript", "exon", "exon", "CDS", "CDS",
                                    "gene", "transcript", "exon", "exon"]
    gene = rows[0]
    assert gene[8] == {"gene_id": "ENSG1", "gene_name": "Abc1", "gene_biotype": "protein_coding"}
    assert rows[2][8]["transcript_id"] == "ENST1" and rows[2][8]["exon_number"] == "1"
    assert rows[4][7] == "0" and rows[5][7] == "2"           # CDS phase kept
    # minus strand: exon 1 is the most downstream; %3B decoded, ; not let through
    assert rows[8][3:5] == ["2400", "2500"] and rows[8][8]["exon_number"] == "1"
    assert rows[6][8]["gene_name"] == "Lnc,2"


def test_refseq_layout():
    rows, counts = _convert(REFSEQ)
    assert counts["genes"] == 2 and counts["transcripts"] == 2 and counts["exons"] == 4
    genes = [r for r in rows if r[2] == "gene"]
    assert [g[8]["gene_id"] for g in genes] == ["Foo", "Bar"]      # gene- prefix stripped
    assert genes[0][8]["gene_name"] == "Foo"                         # from gene=
    assert genes[1][8]["gene_biotype"] == "pseudogene"               # a gene without exons
    exon_1 = [r for r in rows if r[2] == "exon" and r[3] == "10"]
    assert sorted(r[8]["transcript_id"] for r in exon_1) == ["NM_1.1", "NM_2.1"]  # shared exon


def test_no_gene_layer_and_cds_only():
    rows, counts = _convert(NO_GENE_LAYER)
    assert counts == {"genes": 1, "transcripts": 1, "exons": 2, "cds": 2, "orphans": 1}
    assert rows[0][2] == "gene" and rows[0][8]["gene_id"] == "t1"
    assert rows[1][8]["transcript_id"] == "t1"
    assert [r[3:5] for r in rows if r[2] == "exon"] == [["1", "40"], ["60", "100"]]


def test_errors():
    with pytest.raises(gff.GffError, match="GTF already"):
        gff.read_gff_text('1\tx\tgene\t1\t2\t.\t+\t.\tgene_id "a"; gene_name "b";\n')
    with pytest.raises(gff.GffError, match="not 9"):
        gff.read_gff_text("1\tx\tgene\t1\t2\n")
    with pytest.raises(gff.GffError, match="no genes"):
        list(gff.convert(gff.read_gff_text("1\tx\tregion\t1\t9\t.\t+\t.\tID=r\n"), {}))


def test_cli_and_gene_parser(tmp_path, capsys):
    source = tmp_path / "a.gff3.gz"
    with gzip.open(source, "wt") as handle:
        handle.write(ENSEMBL)
    target = tmp_path / "annotation.gtf.gz"
    assert gff.main([str(source), str(target)]) == 0
    assert "2 genes, 2 transcripts, 4 exons" in capsys.readouterr().err
    genes = parse_genes(str(target))
    assert [(g.gene_id, g.name, g.contig, g.start, g.end, g.strand) for g in genes] == [
        ("ENSG1", "Abc1", "19", 99, 900, "+"), ("ENSG2", "Lnc,2", "19", 1999, 2500, "-")]
    assert gff.main([str(tmp_path / "missing.gff3"), str(tmp_path / "x.gtf")]) == 1
    assert not (tmp_path / "x.gtf").exists()
