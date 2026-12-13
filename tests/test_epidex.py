"""Unit tests for the epidex package.

Run with:  PYTHONPATH=bin pytest tests/ -q
"""

from __future__ import annotations

import gzip
import textwrap
from pathlib import Path

import numpy as np
import pysam
import pytest

from epidex.config import (
    AdapterConfig,
    hamming,
    parse_num_mismatches,
    dpm_readthrough_sequences,
    readthrough_sequence,
)
from epidex.core import TAG_DELIMITER, TAG_MISSING_VALUE, sanitize_name
from epidex.samplesheet import (
    convert,
    known_kits,
    read_configuration_sheet,
    read_tag_libraries,
    read_tag_library,
    restrict_dpms_to_targets,
)
from epidex.cut_sites import CutSiteAssigner, CutSiteIndex, read_start_position
from epidex.demux import (
    CategoryMatcher,
    Demultiplexer,
    UmiExtractor,
    count_variants,
    hamming_variants,
)
from epidex.cells import read_cell_counts, read_whitelist
from epidex.counting import counts_once
from epidex.fragments import fragment_interval
from epidex.gene_matrix import build_gene_anndata, write_mtx
from epidex.merged_loom import build_epitope_loom, build_rna_loom
from epidex.library_depth import pack_key, saturation_curve
from epidex.split_epitope import outputs_for, rejection_reason
from epidex.tagger import demux_rejection_reason, fragment_from_read


def _rejection_reason(read, fragment, config):
    """The RR value for a read, spelled out the way the tagger derives it.

    The tagger resolves a barcode once and reuses the answer for every read
    carrying it, so the function takes the three facts rather than the objects
    they came from. The tests are written against reads, so they assemble them
    here.
    """
    return demux_rejection_reason(
        fragment.has_cell_barcode, config.has_umi, read.has_tag("RX")
    )
from epidex.tiles import build_anndata
from epidex.genes import GeneIndex, parse_genes
from epidex.pairs import (
    cigar_reference_span,
    counts_for_fragment,
    MARGIN_CAP,
    find_cis_rescue,
    fragment_length,
    name_groups,
    pair_topology,
    write_mate_tags,
)
from epidex.loom import read_loom, write_loom
from epidex.bam_tags_from_qname import parse_qname

# --------------------------------------------------------------- fixtures --

CONFIG_TEXT = textwrap.dedent("""\
    #@meta is_single_cell = 1
    READ1 = DPM
    READ2 = TAG3|SPACER|TAG2|SPACER|TAG1
    SPACER = 3
    LAXITY = 2
    #@MAbID TRIM_N_DPM_SUFFIX_BASES = 2
    #@tagmeta TAG1\tODD1\tSAMPLE\tsampleA
    #@tagmeta TAG1\tODD1\tWELL\tA1
    #@tagmeta DPM\tDPM1\tTARGET\tH3K27me3
    DPM\tDPM1\tAAAACCCC\t1
    DPM\tDPM2\tGGGGTTTT\t1
    TAG3\tY1\tTTTTT\t1
    TAG2\tEVEN1\tCCCCC\t1
    TAG1\tODD1\tGGGGG\t1
    """)


@pytest.fixture
def config(tmp_path: Path) -> AdapterConfig:
    path = tmp_path / "adapter_config.txt"
    path.write_text(CONFIG_TEXT)
    return AdapterConfig.from_file(path)


def make_read(cigar, reference_start, is_reverse=False, tags=None):
    """A minimal aligned read for coordinate arithmetic tests."""
    header = pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": 1_000_000}]}
    )
    read = pysam.AlignedSegment(header)
    read.query_name = "r1"
    read.reference_id = 0
    read.reference_start = reference_start
    read.cigarstring = cigar
    read.mapping_quality = 60
    read.is_reverse = is_reverse
    read.query_sequence = "A" * sum(
        length for op, length in read.cigartuples if op in (0, 1, 4)
    )
    read.query_qualities = [30] * len(read.query_sequence)
    for tag, value in (tags or {}).items():
        read.set_tag(tag, value)
    return read


# ------------------------------------------------------------------ config --

def test_parse_num_mismatches_literal_and_auto():
    assert parse_num_mismatches("2") == (2, None)
    assert parse_num_mismatches("auto:max:2") == (0, 2)
    literal, cap = parse_num_mismatches("auto")
    assert literal == 0 and cap > 0
    with pytest.raises(ValueError):
        parse_num_mismatches("sometimes")


def test_auto_mismatches_capped_by_barcode_separation(tmp_path: Path):
    """auto must not exceed floor((d_min - 1) / 2), even if max says otherwise."""
    text = CONFIG_TEXT.replace("DPM\tDPM1\tAAAACCCC\t1", "DPM\tDPM1\tAAAACCCC\tauto:max:3")
    text = text.replace("DPM\tDPM2\tGGGGTTTT\t1", "DPM\tDPM2\tGGGGTTTT\tauto:max:3")
    path = tmp_path / "c.txt"
    path.write_text(text)
    config = AdapterConfig.from_file(path)
    dpms = config.tags_in("DPM")
    distance = hamming(dpms[0].sequence, dpms[1].sequence)
    assert distance == 8
    assert all(t.num_mismatches == min(3, (distance - 1) // 2) for t in dpms)


def test_config_rejects_layout_without_tags(tmp_path: Path):
    path = tmp_path / "c.txt"
    path.write_text("READ1 = RPM\nRPM\n")
    with pytest.raises(ValueError, match="RPM"):
        AdapterConfig.from_file(path)


def test_indexed_layout_excludes_spacers(config):
    assert ("R2", "SPACER", 0) not in config.indexed_layout
    assert config.indexed_layout == [
        ("R1", "DPM", 0), ("R2", "TAG3", 0), ("R2", "TAG2", 0), ("R2", "TAG1", 0)
    ]


# ------------------------------------------------------------------- demux --

def test_variant_count_matches_enumeration():
    for length, mismatches in [(4, 0), (4, 1), (6, 2), (8, 2)]:
        expected = count_variants(length, mismatches)
        actual = len(set(hamming_variants("A" * length, mismatches)))
        assert actual == expected


def test_matcher_prefers_longest_match_for_nested_tags():
    """With one tag a prefix of another, the longer tag must be reachable."""
    from epidex.config import Tag

    matcher = CategoryMatcher("LIGTAG", [
        Tag("LIGTAG", "short", "TCATGTCT", 0),
        Tag("LIGTAG", "long", "TCATGTCTT", 0),
    ])
    name, length = matcher.match("TCATGTCTT", 0)
    assert (name, length) == ("long", 9)


def test_matcher_reports_ambiguous_variants_rather_than_guessing():
    from epidex.config import Tag

    matcher = CategoryMatcher("TAG3", [
        Tag("TAG3", "a", "AAAAC", 1),
        Tag("TAG3", "b", "AAAAG", 1),
    ])
    assert matcher.ambiguous_variants > 0
    assert matcher.match("AAAAT", 0) is None      # equidistant from both


def test_demux_walks_layout_and_resolves_tags(config):
    demux = Demultiplexer(config)
    r1 = "AAAACCCC" + "GATTACA"
    r2 = "TTTTT" + "NNN" + "CCCCC" + "NNN" + "GGGGG"
    slots = demux.resolve(r1, r2)
    assert slots[("R1", "DPM", 0)] == "DPM1"
    assert slots[("R2", "TAG3", 0)] == "Y1"
    assert slots[("R2", "TAG2", 0)] == "EVEN1"
    assert slots[("R2", "TAG1", 0)] == "ODD1"


def test_demux_tolerates_one_mismatch(config):
    demux = Demultiplexer(config)
    r2 = "TTTAT" + "NNN" + "CCCCC" + "NNN" + "GGGGG"      # Y1 with 1 substitution
    assert demux.resolve("AAAACCCC", r2)[("R2", "TAG3", 0)] == "Y1"


def test_missing_tag_marks_fragment_invalid(config):
    demux = Demultiplexer(config)
    slots = demux.resolve("AAAACCCC", "XXXXX" + "NNN" + "CCCCC" + "NNN" + "GGGGG")
    fragment = config.fragment_from_slots(slots)
    assert slots[("R2", "TAG3", 0)] is None
    assert not fragment.is_valid
    assert TAG_MISSING_VALUE in fragment.barcode


def _write_fastq(path, records):
    with gzip.open(path, "wt") as handle:
        for name, seq in records:
            handle.write(f"@{name}\n{seq}\n+\n{'I' * len(seq)}\n")


def _fastq_names(path):
    with gzip.open(path, "rt") as handle:
        return [line for i, line in enumerate(handle) if i % 4 == 0]


@pytest.mark.parametrize("keep", [None, True])
def test_run_demux_drops_unresolved_single_cell_reads_unless_kept(config, tmp_path, keep):
    # Nothing after the aligner counts an OK:0 read, and they cost nearly all
    # of the alignment time, so a single-cell kit stops them here -- while the
    # statistics still count them.
    from epidex.demux import run_demux

    assert config.is_single_cell
    good_r2 = "TTTTT" + "NNN" + "CCCCC" + "NNN" + "GGGGG"
    bad_r2 = "XXXXX" + "NNN" + "CCCCC" + "NNN" + "GGGGG"      # TAG3 unresolved
    _write_fastq(tmp_path / "r1.fq.gz", [("good", "AAAACCCCGATTACA"), ("bad", "AAAACCCCGATTACA")])
    _write_fastq(tmp_path / "r2.fq.gz", [("good", good_r2), ("bad", bad_r2)])
    stats = run_demux(
        r1_in=str(tmp_path / "r1.fq.gz"), r2_in=str(tmp_path / "r2.fq.gz"),
        r1_out=str(tmp_path / "o1.fq.gz"), r2_out=str(tmp_path / "o2.fq.gz"),
        config=config, library="LIB", keep_incomplete=keep,
    )
    assert stats["usable_total"] == 1 and stats["unusable_total"] == 1
    names = _fastq_names(tmp_path / "o1.fq.gz")
    assert len(names) == len(_fastq_names(tmp_path / "o2.fq.gz"))
    if keep:
        assert len(names) == 2 and stats["unusable_not_written"] == 0
    else:
        assert len(names) == 1 and ";OK:1;" in names[0]
        assert stats["unusable_not_written"] == 1


def test_run_demux_counts_dropped_reads_per_genome(tmp_path):
    # A dropped read whose Round 1 tag resolved still names its reference, so a
    # multi-genome report can put it in that genome's read-fate figure; one
    # whose Round 1 tag did not is undetermined, as SPLIT_BY_GENOME would have it.
    from epidex.demux import run_demux

    path = tmp_path / "c.txt"
    path.write_text(GENOME_CONFIG)
    config = AdapterConfig.from_file(path)
    odd_ok_y_bad = "XXXXX" + "NNN" + "CCCCC" + "NNN" + "GGGGG"
    odd_bad = "TTTTT" + "NNN" + "CCCCC" + "NNN" + "AAAAA"
    _write_fastq(tmp_path / "r1.fq.gz", [("a", "AAAACCCCGATTACA"), ("b", "AAAACCCCGATTACA")])
    _write_fastq(tmp_path / "r2.fq.gz", [("a", odd_ok_y_bad), ("b", odd_bad)])
    stats = run_demux(
        r1_in=str(tmp_path / "r1.fq.gz"), r2_in=str(tmp_path / "r2.fq.gz"),
        r1_out=str(tmp_path / "o1.fq.gz"), r2_out=str(tmp_path / "o2.fq.gz"),
        config=config, library="LIB",
    )
    per_genome = {k: v for k, v in stats.items() if k.startswith("not_written=")}
    assert sum(per_genome.values()) == stats["unusable_not_written"] == 2
    assert {k.split(";")[0] for k in per_genome} == {"not_written=hg38",
                                                     "not_written=undetermined"}


def test_umi_extractor_finds_umi_between_flanks():
    extractor = UmiExtractor("GTTTGACTTG", "CTGACGCTAA", umi_length=6, min_pos=0)
    hit = extractor.extract("N" * 10 + "GTTTGACTTG" + "ACGTAC" + "CTGACGCTAA")
    assert hit is not None and hit.sequence == "ACGTAC" and hit.start == 10


# ------------------------------------------------------ QNAME round-tripping --

def test_qname_encode_decode_roundtrip(config):
    demux = Demultiplexer(config)
    slots = demux.resolve("AAAACCCC", "TTTTT" + "NNN" + "CCCCC" + "NNN" + "GGGGG")
    fragment = config.fragment_from_slots(slots)
    header = fragment.encode_header("READ:1:2:3")
    origin, tags = parse_qname(header)
    assert origin == "READ:1:2:3"
    assert tags["BC"] == fragment.barcode
    assert tags["OK"] == "1"
    # Derived values are the tagger's to write: the name stays short whatever
    # the experiment and sample are called.
    assert set(tags) == {"BC", "OK"}


def test_qname_over_the_sam_limit_is_refused(config):
    demux = Demultiplexer(config)
    fragment = config.fragment_from_slots(
        demux.resolve("AAAACCCC", "TTTTT" + "NNN" + "CCCCC" + "NNN" + "GGGGG"))
    with pytest.raises(ValueError, match="254"):
        fragment.encode_header("R" * 250)


def test_tagger_writes_the_tags_the_name_no_longer_carries(tmp_path: Path):
    from epidex.tagger import BarcodeCache

    path = tmp_path / "c.txt"
    path.write_text(BARNYARD_CONFIG)
    config = AdapterConfig.from_file(path)
    cache = BarcodeCache(config, "lib", genome="hg38", library="EXP")
    seen = cache.get("DPM1|Y1|EVEN1|ODD1", "gDNA")
    # SAMPLE "HEK+NIH" with GENOME "mm10+hg38": hg38 is NIH.
    assert seen.sample == "NIH"
    assert seen.cell == "EXP|NIH|" + config.fragment_from_slots(
        {("R1", "DPM", 0): "DPM1", ("R2", "TAG3", 0): "Y1", ("R2", "TAG2", 0): "EVEN1",
         ("R2", "TAG1", 0): "ODD1"}).cell_barcode


def test_cell_identifier_reserves_the_first_two_fields(config):
    """CB is library, sample, then the three round barcodes -- Round 1 first.

    The library and sample prefix is what keeps a cell name unique when
    matrices from several experiments are concatenated: barcodes repeat across
    libraries, cells do not.
    """
    demux = Demultiplexer(config)
    fragment = config.fragment_from_slots(
        demux.resolve("AAAACCCC", "TTTTT" + "NNN" + "CCCCC" + "NNN" + "GGGGG")
    )
    assert fragment.sample("lib") == "sampleA"
    assert TAG_DELIMITER not in fragment.sample("lib")

    identity = fragment.cell_identifier("EXP", fragment.sample("lib"))
    fields = identity.split(TAG_DELIMITER)
    assert fields[0] == "EXP"
    assert fields[1] == "sampleA"
    # Round 1, 2, 3 -- category order, not the order they were read. This
    # fixture's tags have legacy (non-numeric) names, so the |-joined form.
    assert len(fields) == 5
    assert fields[2:] == fragment.cell_barcode.split(TAG_DELIMITER)


NUMERIC_CONFIG = """\
#@meta is_single_cell = 1
#@tagmeta TAG1\t119\tSAMPLE\tsampleA
#@tagmeta TAG1\t119\tWELL\tB7
READ1 = DPM
READ2 = TAG3|SPACER|TAG2|SPACER|TAG1
SPACER = 3
LAXITY = 0
DPM\tDPM1\tAAAACCCC\t0
TAG3\t323\tTTTTT\t0
TAG2\t210\tCCCCC\t0
TAG1\t119\tGGGGG\t0
"""


def _numeric_config(tmp_path: Path) -> AdapterConfig:
    path = tmp_path / "numeric.txt"
    path.write_text(NUMERIC_CONFIG)
    return AdapterConfig.from_file(path)


def test_numeric_round_names_make_a_nine_digit_cell_barcode(tmp_path: Path):
    """Round tags named by number: the cell barcode is the three run together,
    Round 1 first, and BC keeps the read's layout order with the same names."""
    config = _numeric_config(tmp_path)
    demux = Demultiplexer(config)
    fragment = config.fragment_from_slots(
        demux.resolve("AAAACCCC", "TTTTT" + "NNN" + "CCCCC" + "NNN" + "GGGGG"))
    assert fragment.cell_barcode == "119210323"
    assert fragment.barcode == "DPM1|323|210|119"
    assert fragment.cell_identifier("EXP", fragment.sample("lib")) == "EXP|sampleA|119210323"
    assert fragment.meta_value("WELL") == "B7"


def test_a_missing_round_keeps_its_digit_and_the_width(tmp_path: Path):
    config = _numeric_config(tmp_path)
    fragment = config.fragment_from_slots(
        {("R1", "DPM", 0): "DPM1", ("R2", "TAG3", 0): "323", ("R2", "TAG2", 0): None,
         ("R2", "TAG1", 0): "119"})
    assert fragment.cell_barcode == "1192..323"
    assert not fragment.has_cell_barcode


def test_a_bulk_barcode_is_its_round_3_tag_alone(tmp_path: Path):
    """Rounds the layout does not have are left out, not written as ``1..``."""
    config = _numeric_config(tmp_path)
    bulk = config.fragment_from_slots(
        {("R1", "DPM", 0): "DPM1", ("R2", "TAG3", 0): "308", ("R2", "DPM", 0): "DPM1"})
    assert bulk.cell_barcode == "308"
    assert bulk.barcode == "DPM1|308|DPM1"
    unresolved = config.fragment_from_slots(
        {("R1", "DPM", 0): "DPM1", ("R2", "TAG3", 0): None})
    assert unresolved.cell_barcode == "3.."


def test_shipped_tag_libraries_name_round_tags_by_number():
    """Every round tag is <round digit><two-digit index>, unique across rounds,
    with its pre-0.3.0 name kept beside it; and every library declares v1."""
    import csv as _csv
    import re as _re
    from epidex.samplesheet import library_kit_version, read_tag_library

    digit = {"TAG1": "1", "TAG2": "2", "TAG3": "3"}
    legacy = {"TAG1": r"Odd2Bo(\d+)", "TAG2": r"Even2Bo(\d+)", "TAG3": r"NYBot(\d+)_Stg"}
    tags_dir = Path(__file__).resolve().parents[1] / "assets" / "tags"
    for path in sorted(tags_dir.glob("*.csv")):
        assert library_kit_version(read_tag_library(path)) == "v1"
        assert "#@layout KIT_VERSION = v1" in path.read_text()
        body = [line for line in path.read_text().splitlines()
                if line.strip() and not line.startswith("#")]
        names = set()
        for row in _csv.DictReader(body):
            if row["CATEGORY"] in digit:
                name = row["NAME"]
                assert _re.fullmatch(digit[row["CATEGORY"]] + r"\d\d", name), (path.name, name)
                match = _re.fullmatch(legacy[row["CATEGORY"]], row["LEGACY_NAME"])
                assert match and int(match.group(1)) == int(name[1:]), (path.name, row)
                assert name not in names
                names.add(name)


# --------------------------------------------------------------- cut sites --

def test_read_start_position_excludes_adapter_softclip():
    """The DPM soft clip is ligated adapter and must not shift the start."""
    read = make_read("142M8S", 1000, is_reverse=True)
    assert read_start_position(read, adapter_clip_length=0) == read.reference_end + 8
    assert read_start_position(read, adapter_clip_length=8) == read.reference_end
    # Clip longer than the adapter: the excess is genuine unaligned genome.
    read = make_read("140M12S", 1000, is_reverse=True)
    assert read_start_position(read, adapter_clip_length=8) == read.reference_end + 4


def test_read_start_position_forward_strand():
    read = make_read("10S140M", 1000)
    assert read_start_position(read, adapter_clip_length=10) == 1000
    assert read_start_position(read, adapter_clip_length=0) == 990


def test_motif_centre_scales_with_motif_length(tmp_path: Path):
    """The centre offset was hardcoded to 2; it must be len(motif)//2."""
    fasta = tmp_path / "g.fa"
    fasta.write_text(">chr1\n" + "A" * 20 + "TGCA" + "A" * 20 + "\n")
    pysam.faidx(str(fasta))
    index = CutSiteIndex.from_fasta(str(fasta), "TGCA")
    assert index.sites["chr1"].tolist() == [20 + 2]

    fasta6 = tmp_path / "g6.fa"
    fasta6.write_text(">chr1\n" + "A" * 20 + "TGCAGC" + "A" * 20 + "\n")
    pysam.faidx(str(fasta6))
    index6 = CutSiteIndex.from_fasta(str(fasta6), "TGCAGC")
    assert index6.sites["chr1"].tolist() == [20 + 3]


def test_cut_site_distance_is_zero_at_the_site(tmp_path: Path):
    fasta = tmp_path / "g.fa"
    fasta.write_text(">chr1\n" + "A" * 100 + "TGCA" + "A" * 100 + "\n")
    pysam.faidx(str(fasta))
    assigner = CutSiteAssigner(
        CutSiteIndex.from_fasta(str(fasta), "TGCA"), upstream=10, downstream=4
    )
    read = make_read("50M", 102, tags={"OK": 1})     # starts exactly at the centre
    prediction = assigner.predict(read)
    assert prediction is not None
    assert prediction.distance == 0 and prediction.is_valid


def test_read_far_from_any_site_is_rejected(tmp_path: Path):
    fasta = tmp_path / "g.fa"
    fasta.write_text(">chr1\n" + "A" * 100 + "TGCA" + "A" * 400 + "\n")
    pysam.faidx(str(fasta))
    assigner = CutSiteAssigner(CutSiteIndex.from_fasta(str(fasta), "TGCA"))
    assert assigner.predict(make_read("50M", 300, tags={"OK": 1})) is None


# ------------------------------------------------------------------- genes --

def test_gene_index_assigns_unambiguous_overlap(tmp_path: Path):
    gtf = tmp_path / "g.gtf"
    gtf.write_text(
        'chr1\ts\tgene\t101\t200\t.\t+\t.\tgene_id "G1"; gene_name "Alpha";\n'
        'chr1\ts\tgene\t401\t500\t.\t-\t.\tgene_id "G2"; gene_name "Beta";\n'
    )
    index = GeneIndex(parse_genes(str(gtf)))
    assert index.assign("chr1", 120, 150).name == "Alpha"
    assert index.assign("chr1", 420, 450).name == "Beta"
    assert index.assign("chr1", 250, 300) is None        # intergenic


def test_overlapping_genes_are_ambiguous(tmp_path: Path):
    gtf = tmp_path / "g.gtf"
    gtf.write_text(
        'chr1\ts\tgene\t101\t300\t.\t+\t.\tgene_id "G1"; gene_name "Alpha";\n'
        'chr1\ts\tgene\t150\t400\t.\t+\t.\tgene_id "G2"; gene_name "Beta";\n'
    )
    index = GeneIndex(parse_genes(str(gtf)))
    assert len(index.overlapping("chr1", 160, 200)) == 2
    assert index.assign("chr1", 160, 200) is None


# -------------------------------------------------------------------- loom --

def test_loom_roundtrip_preserves_matrix_and_attributes(tmp_path: Path):
    path = tmp_path / "t.loom"
    matrix = np.arange(12, dtype=np.int32).reshape(4, 3)
    write_loom(
        str(path),
        matrix=matrix,
        row_attrs={"chrom": ["1"] * 4, "start": np.arange(4)},
        col_attrs={"CellID": ["a|b|c", "d|e|f", "g|h|i"]},
        layers={"AluI": matrix * 2},
        global_attrs={"bin_size": 500},
    )
    result = read_loom(str(path))
    assert np.array_equal(result["matrix"], matrix)
    assert np.array_equal(result["layers"]["AluI"], matrix * 2)
    assert list(result["col_attrs"]["CellID"]) == ["a|b|c", "d|e|f", "g|h|i"]
    assert result["attrs"]["bin_size"] == "500"


def test_loom_rejects_mismatched_attribute_length(tmp_path: Path):
    with pytest.raises(ValueError, match="row attribute"):
        write_loom(
            str(tmp_path / "t.loom"),
            matrix=np.zeros((4, 3)),
            row_attrs={"chrom": ["1"] * 3},        # should be 4
            col_attrs={"CellID": ["a", "b", "c"]},
        )


def _sparse_counts(seed: int, shape=(1003, 37), density=0.02):
    from scipy.sparse import random as sparse_random
    rng = np.random.default_rng(seed)
    matrix = sparse_random(*shape, density=density, format="csr", random_state=rng,
                           data_rvs=lambda n: rng.integers(1, 9, n))
    return matrix.astype(np.int32)


def test_threaded_loom_write_is_byte_identical_to_the_serial_one(tmp_path: Path, monkeypatch):
    """The chunks are deflated in threads and stored with write_direct_chunk,
    so they must be the bytes HDF5's own filter writes -- edge chunk, padding
    and all -- whatever the number of threads."""
    import epidex.loom as loom_module
    monkeypatch.setattr(loom_module, "BLOCK_BYTES", 37 * 4 * 50)   # 50 rows: 21 chunks, last one partial
    layers = {"a": _sparse_counts(1), "b": _sparse_counts(2)}
    total = layers["a"] + layers["b"]
    paths = []
    for threads in (1, 3, 8):
        path = tmp_path / f"t{threads}.loom"
        write_loom(str(path), matrix=total, row_attrs={"i": np.arange(1003)},
                   col_attrs={"CellID": [f"c{i}" for i in range(37)]},
                   layers=layers, threads=threads)
        paths.append(path)
    first = paths[0].read_bytes()
    assert all(path.read_bytes() == first for path in paths[1:])
    result = read_loom(str(paths[-1]))
    assert np.array_equal(result["matrix"], total.toarray())
    assert np.array_equal(result["layers"]["b"], layers["b"].toarray())


def test_a_layer_that_is_the_matrix_is_compressed_once(tmp_path: Path, monkeypatch):
    """A one-layer loom's /matrix is that layer: the writer stores the same
    compressed chunks twice, and the file equals one written the long way."""
    import epidex.loom as loom_module
    monkeypatch.setattr(loom_module, "BLOCK_BYTES", 37 * 4 * 50)
    layer = _sparse_counts(3)
    calls = []
    real = loom_module._compressed_chunk
    monkeypatch.setattr(loom_module, "_compressed_chunk",
                        lambda *args: calls.append(1) or real(*args))
    shared, separate = tmp_path / "shared.loom", tmp_path / "separate.loom"
    attrs = {"row_attrs": {"i": np.arange(1003)},
             "col_attrs": {"CellID": [f"c{i}" for i in range(37)]}}
    write_loom(str(shared), matrix=layer, layers={"x": layer}, threads=4, **attrs)
    assert len(calls) == 21                       # one matrix's chunks, not two
    write_loom(str(separate), matrix=layer.copy(), layers={"x": layer}, threads=4, **attrs)
    assert len(calls) == 21 + 42
    assert shared.read_bytes() == separate.read_bytes()


# ---------------------------------------------------------- genome splitting --

GENOME_CONFIG = CONFIG_TEXT.replace(
    "#@tagmeta TAG1\tODD1\tWELL\tA1",
    "#@tagmeta TAG1\tODD1\tWELL\tA1\n#@tagmeta TAG1\tODD1\tGENOME\thg38",
)


def test_genome_resolved_from_barcode(tmp_path: Path):
    from epidex.split_genome import genome_for_barcode, genome_lookup

    path = tmp_path / "c.txt"
    path.write_text(GENOME_CONFIG)
    config = AdapterConfig.from_file(path)
    lookup = genome_lookup(config)
    assert lookup == {("TAG1", "ODD1"): "hg38"}

    # BC order follows indexed_layout: DPM | TAG3 | TAG2 | TAG1
    assert genome_for_barcode("DPM1|Y1|EVEN1|ODD1", config, lookup) == "hg38"
    # An unresolved Round 1 tag means the genome is unknown, not a demux failure.
    assert genome_for_barcode(f"DPM1|Y1|EVEN1|{TAG_MISSING_VALUE}", config, lookup) is None


def test_split_without_genome_metadata_is_an_error(tmp_path: Path, config):
    from epidex.split_genome import split

    with pytest.raises(ValueError, match="GENOME"):
        split("r1.fq", "r2.fq", config, str(tmp_path), "p")


# ------------------------------------------------------------ paired ends --

def make_pair_read(
    cigar="100M",
    reference_start=1000,
    contig=0,
    mate_contig=0,
    mate_start=1200,
    is_reverse=False,
    mate_reverse=True,
    template_length=300,
    mate_unmapped=False,
    is_read1=True,
    mate_cigar=None,
):
    """One mate of a pair, with only the information the aligner records.

    Nothing here needs the other mate to exist: mate coordinates, flags and the
    MC tag are all written onto each record by the aligner and samtools fixmate.
    """
    header = pysam.AlignmentHeader.from_dict({
        "HD": {"VN": "1.6"},
        "SQ": [{"SN": "chr1", "LN": 1_000_000}, {"SN": "chr2", "LN": 1_000_000}],
    })
    read = pysam.AlignedSegment(header)
    read.query_name = "pair"
    read.reference_id = contig
    read.reference_start = reference_start
    read.cigarstring = cigar
    read.mapping_quality = 60
    read.is_reverse = is_reverse
    read.is_paired = True
    read.is_read1 = is_read1
    read.is_read2 = not is_read1
    read.mate_is_unmapped = mate_unmapped
    read.next_reference_id = -1 if mate_unmapped else mate_contig
    read.next_reference_start = -1 if mate_unmapped else mate_start
    read.mate_is_reverse = mate_reverse
    read.template_length = template_length
    if mate_cigar is not None:
        read.set_tag("MC", mate_cigar, value_type="Z")
    return read


# ------------------------------------------------- cis rescue complexity --

def test_dinucleotide_fraction_separates_junk_from_sequence():
    from epidex.cis_rescue import dinucleotide_fraction as fraction
    assert fraction("A" * 40) == 1.0
    assert fraction("AT" * 20) > 0.49
    assert fraction("ACGTTGCAAGGCTTACGATCAGTCCATG") < 0.20
    # Too short to judge is treated as unusable rather than as clean.
    assert fraction("AC") == 1.0
    assert fraction("") == 1.0


def test_write_candidates_skips_a_pair_whose_mate_is_low_complexity(tmp_path: Path):
    """The pathological case: it cannot pass --min-margin, so never align it."""
    import pysam as _pysam
    from epidex.cis_rescue import write_candidates

    header = _pysam.AlignmentHeader.from_dict({
        "HD": {"VN": "1.6"},
        "SQ": [{"SN": "chr1", "LN": 100_000}, {"SN": "chr2", "LN": 100_000}],
    })

    def pair(name, seq1, seq2):
        out = []
        for seq, read1, contig in ((seq1, True, 0), (seq2, False, 1)):
            r = _pysam.AlignedSegment(header)
            r.query_name = name
            r.reference_id = contig          # different contigs -> looks trans
            r.reference_start = 500
            r.cigarstring = f"{len(seq)}M"
            r.query_sequence = seq
            r.query_qualities = [30] * len(seq)
            r.is_paired = True
            r.is_read1 = read1
            r.is_read2 = not read1
            out.append(r)
        return out

    clean = "ACGTTGCAAGGCTTACGATCAGTCCATGAC"
    path = tmp_path / "chunk.bam"
    with _pysam.AlignmentFile(str(path), "wb", header=header) as fh:
        for read in pair("good", clean, clean):
            fh.write(read)
        for read in pair("junk", clean, "AT" * 15):
            fh.write(read)

    pairs, skipped = write_candidates(
        str(path), str(tmp_path / "r1.fq"), str(tmp_path / "r2.fq"))
    assert (pairs, skipped) == (1, 1)
    # Both mates of the kept pair are written, and nothing else: the two FASTQs
    # are read positionally, so an odd number of records would shift every
    # pair after it.
    assert (tmp_path / "r1.fq").read_text().count("@") == 1
    assert (tmp_path / "r2.fq").read_text().count("@") == 1


def test_the_complexity_filter_can_be_disabled(tmp_path: Path):
    import pysam as _pysam
    from epidex.cis_rescue import write_candidates

    header = _pysam.AlignmentHeader.from_dict({
        "HD": {"VN": "1.6"},
        "SQ": [{"SN": "chr1", "LN": 100_000}, {"SN": "chr2", "LN": 100_000}],
    })
    path = tmp_path / "chunk.bam"
    with _pysam.AlignmentFile(str(path), "wb", header=header) as fh:
        for seq, read1, contig in (("AT" * 15, True, 0), ("AT" * 15, False, 1)):
            r = _pysam.AlignedSegment(header)
            r.query_name = "junk"
            r.reference_id = contig
            r.reference_start = 500
            r.cigarstring = f"{len(seq)}M"
            r.query_sequence = seq
            r.query_qualities = [30] * len(seq)
            r.is_paired = True
            r.is_read1 = read1
            r.is_read2 = not read1
            fh.write(r)

    assert write_candidates(str(path), str(tmp_path / "a.fq"),
                            str(tmp_path / "b.fq"),
                            max_dinucleotide=1.0) == (1, 0)


# --------------------------------------------------------- library profile --

def make_profiled_read(sequence="AGCTTTACGT", motif="AGCT", od=0, sample="s1",
                       epitope="H3K27ac_H3K27ac", is_read1=True, qcfail=False,
                       reverse=False, rejection=None):
    """A tagged read, as epidex-profile sees it off the merged BAM."""
    header = pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": 1_000_000}]})
    read = pysam.AlignedSegment(header)
    read.query_name = "r"
    read.reference_id = 0
    read.reference_start = 1000
    read.cigarstring = f"{len(sequence)}M"
    read.query_sequence = sequence
    read.query_qualities = [30] * len(sequence)
    read.mapping_quality = 60
    read.is_paired = True
    read.is_read1 = is_read1
    read.is_read2 = not is_read1
    read.is_reverse = reverse
    read.is_qcfail = qcfail
    if motif is not None:
        read.set_tag("RZ", motif, value_type="Z")
        read.set_tag("oD", od, value_type="i")
    read.set_tag("sm", sample, value_type="Z")
    read.set_tag("ep", epitope, value_type="Z")
    if rejection is not None:
        read.set_tag("RR", rejection, value_type="Z")
    return read


def test_profile_counts_od_per_mate():
    from epidex.profile import Profile
    p = Profile()
    p.add(make_profiled_read(od=0, is_read1=True))
    p.add(make_profiled_read(od=3, is_read1=False))
    p.add(make_profiled_read(od=0, is_read1=True))
    mates = {key[0]: value for key, value in p.od.items()}
    assert mates == {"R1": 2, "R2": 1}
    assert any(key[5] == 3 for key in p.od)


def test_profile_records_a_read_with_no_motif_rather_than_dropping_it():
    """A motif that is never found is the interesting result, not a gap."""
    from epidex.profile import MISSING, Profile
    p = Profile()
    p.add(make_profiled_read(motif=None, qcfail=True,
                             rejection="no_motif_nearby"))
    assert sum(p.rz.values()) == 1
    assert [key[2] for key in p.rz] == [MISSING]
    assert not p.od          # no motif means no distance to report


def test_profile_separates_no_motif_found_from_never_tested():
    """The tagger only looks for a cut site on reads that are still passing.

    A read failed earlier for its barcode has no motif either, and blaming the
    digest for it would make the table useless -- so the reason is the column,
    not a bare pass/fail.
    """
    from epidex.profile import MISSING, Profile
    p = Profile()
    p.add(make_profiled_read(motif=None, qcfail=True,
                             rejection="no_motif_nearby"))
    p.add(make_profiled_read(motif=None, qcfail=True,
                             rejection="barcode_incomplete"))
    assert p.rz[("s1", "H3K27ac_H3K27ac", MISSING, "no_motif_nearby")] == 1
    assert p.rz[("s1", "H3K27ac_H3K27ac", MISSING, "barcode_incomplete")] == 1


def test_profile_splits_motifs_by_sample_and_epitope_and_qc():
    from epidex.profile import Profile
    p = Profile()
    p.add(make_profiled_read(motif="AGCT", sample="a", epitope="e1"))
    p.add(make_profiled_read(motif="TGCA", sample="a", epitope="e1"))
    p.add(make_profiled_read(motif="AGCT", sample="b", epitope="e2", qcfail=True,
                             rejection="low_mapq"))
    assert p.rz[("a", "e1", "AGCT", "pass")] == 1
    assert p.rz[("a", "e1", "TGCA", "pass")] == 1
    assert p.rz[("b", "e2", "AGCT", "low_mapq")] == 1


def test_profile_ignores_secondary_and_supplementary_records():
    from epidex.profile import Profile
    p = Profile()
    read = make_profiled_read()
    read.is_secondary = True
    p.add(read)
    assert not p.rz and not p.od


def test_profile_separates_unmapped_from_low_mapq():
    """An unmapped read is its own verdict, not the RR tag it happens to carry.

    The tagger's MAPQ test had no mapped guard, and an unmapped record carries
    MAPQ 0 by SAM convention, so every unmapped read was tagged RR=low_mapq.
    Reading the tag put those reads in the low_mapq row of the motif table --
    reporting that they found no restriction site because their placement was
    ambiguous, when they had no placement at all.
    """
    from epidex.profile import Profile
    p = Profile()
    unmapped = make_profiled_read(motif=None, qcfail=True, rejection="low_mapq")
    unmapped.is_unmapped = True
    p.add(unmapped)
    p.add(make_profiled_read(motif=None, qcfail=True, rejection="low_mapq"))

    verdicts = {key[3]: value for key, value in p.rz.items()}
    assert verdicts == {"unmapped": 1, "low_mapq": 1}


def test_profile_counts_every_primary_record_once():
    """Whatever the verdict, the motif table sums to the records it was given.

    This is what makes a library total a groupby rather than a separate file,
    and it is the property that would break if unmapped reads were dropped
    instead of labelled.
    """
    from epidex.profile import Profile
    p = Profile()
    reads = [make_profiled_read(),
             make_profiled_read(qcfail=True, rejection="barcode_incomplete"),
             make_profiled_read(motif=None, qcfail=True,
                                rejection="no_motif_nearby")]
    unmapped = make_profiled_read(motif=None, qcfail=True, rejection="low_mapq")
    unmapped.is_unmapped = True
    reads.append(unmapped)
    for read in reads:
        p.add(read)
    assert sum(p.rz.values()) == len(reads)


def test_profiles_merge_by_addition():
    from epidex.profile import Profile
    a, b = Profile(), Profile()
    a.add(make_profiled_read(od=0))
    b.add(make_profiled_read(od=0))
    a.merge(b)
    assert sum(a.od.values()) == 2
    assert sum(a.rz.values()) == 2


def test_profile_tables_round_trip_as_csv(tmp_path: Path):
    import csv as _csv
    from epidex.profile import Profile, write_od, write_rz
    p = Profile()
    p.add(make_profiled_read(sequence="AG", od=2))
    for writer, name, header in ((write_od, "od.csv", "oD"),
                                 (write_rz, "rz.csv", "motif")):
        path = tmp_path / name
        assert writer(p, str(path)) > 0
        rows = list(_csv.DictReader(path.open()))
        assert rows and header in rows[0]
        assert all(int(row["reads"]) > 0 for row in rows)


# ------------------------------------------------------- cis tie rescue --

def make_alignment(contig, start, score, is_read1, secondary=False, name="pair"):
    """One alignment record, as a name-grouped aligner stream carries them."""
    header = pysam.AlignmentHeader.from_dict({
        "HD": {"VN": "1.6"},
        "SQ": [{"SN": "chr1", "LN": 1_000_000},
               {"SN": "chr2", "LN": 1_000_000},
               {"SN": "chr3", "LN": 1_000_000}],
    })
    read = pysam.AlignedSegment(header)
    read.query_name = name
    read.reference_id = ["chr1", "chr2", "chr3"].index(contig)
    read.reference_start = start
    read.cigarstring = "100M"
    read.mapping_quality = 0 if secondary else 60
    read.is_paired = True
    read.is_read1 = is_read1
    read.is_read2 = not is_read1
    read.is_secondary = secondary
    read.set_tag("AS", score, value_type="i")
    return read


def trans_group(read1_alts=(), read2_alts=(), primary_score=200):
    """A trans pair -- R1 on chr1, R2 on chr2 -- plus the given secondaries.

    Each alternative is ``(contig, start, score)``.
    """
    group = [make_alignment("chr1", 1_000, primary_score, is_read1=True)]
    group += [make_alignment(c, s, a, is_read1=True, secondary=True)
              for c, s, a in read1_alts]
    group += [make_alignment("chr2", 5_000, primary_score, is_read1=False)]
    group += [make_alignment(c, s, a, is_read1=False, secondary=True)
              for c, s, a in read2_alts]
    return group


def test_cis_tie_is_found_when_both_mates_keep_their_best_score():
    """R1 can also sit on chr2 for free, beside R2's primary: that is cis."""
    rescue = find_cis_rescue(trans_group(read1_alts=[("chr2", 5_300, 200)]))
    assert rescue is not None
    assert (rescue.contig, rescue.read1_start, rescue.read2_start) == ("chr2", 5_300, 5_000)
    assert (rescue.gain, rescue.contigs) == (0, 1)
    assert rescue.label == "tie"
    # R1's only other placement is its chr1 primary, which is not a cis
    # reading, so nothing rivals this one.
    assert rescue.margin == MARGIN_CAP


def test_a_cis_reading_that_outscores_the_emitted_pair_is_rescued_as_better():
    """minimap2 picks the primary by chain, so a secondary can score higher.

    Excluding that case would drop the rescues with the strongest evidence.
    """
    rescue = find_cis_rescue(trans_group(read1_alts=[("chr2", 5_300, 214)]))
    assert rescue is not None
    assert rescue.gain == 14
    assert rescue.label == "better"


def test_a_cis_alternative_that_costs_one_point_is_not_a_tie():
    """The threshold is zero. One base of alignment score is not a tie."""
    assert find_cis_rescue(trans_group(read1_alts=[("chr2", 5_300, 199)])) is None


def test_both_mates_may_move_as_long_as_neither_loses_score():
    group = trans_group(read1_alts=[("chr3", 700, 200)],
                        read2_alts=[("chr3", 900, 200)])
    rescue = find_cis_rescue(group)
    assert rescue is not None
    assert (rescue.contig, rescue.read1_start, rescue.read2_start) == ("chr3", 700, 900)


def test_the_closest_of_several_tied_placements_on_one_contig_wins():
    """Same contig either way, so mD should report the shortest religation."""
    group = trans_group(read1_alts=[("chr2", 900_000, 200), ("chr2", 5_400, 200)])
    rescue = find_cis_rescue(group)
    assert rescue.read1_start == 5_400
    assert rescue.contigs == 1


def test_the_highest_scoring_contig_wins_over_a_merely_tied_one():
    """chr3 gains 10; chr2 only ties. The reading with the evidence wins."""
    group = trans_group(read1_alts=[("chr2", 5_300, 200), ("chr3", 700, 210)],
                        read2_alts=[("chr3", 900, 200)])
    rescue = find_cis_rescue(group)
    assert (rescue.contig, rescue.gain, rescue.contigs) == ("chr3", 10, 1)


def test_two_equally_good_contigs_give_a_margin_of_zero():
    """The pair sits equally well on chr2 and chr3. Nothing chooses between them."""
    group = trans_group(read1_alts=[("chr2", 5_300, 200), ("chr3", 400, 200)],
                        read2_alts=[("chr3", 600, 200)])
    rescue = find_cis_rescue(group)
    assert rescue.contigs == 2
    assert rescue.margin == 0


def test_the_margin_is_the_gap_to_the_best_rival_reading():
    """chr2 totals 400, chr3 totals 380: the winner leads by 20."""
    group = trans_group(read1_alts=[("chr2", 5_300, 200), ("chr3", 400, 190)],
                        read2_alts=[("chr3", 600, 190)])
    rescue = find_cis_rescue(group)
    assert (rescue.contig, rescue.score, rescue.margin) == ("chr2", 400, 20)


def test_a_rival_reading_at_the_same_locus_is_not_a_rival():
    """Two placements 300 bp apart are one locus, so neither rivals the other."""
    group = trans_group(read1_alts=[("chr2", 5_300, 200), ("chr2", 5_600, 200)])
    rescue = find_cis_rescue(group, locus_window=5000)
    assert rescue.margin == MARGIN_CAP


def test_a_distant_rival_on_the_same_contig_does_count():
    """Same contig, but 900 kb away: that is a different place to put the read."""
    group = trans_group(read1_alts=[("chr2", 5_300, 200), ("chr2", 905_000, 200)])
    rescue = find_cis_rescue(group, locus_window=5000)
    assert rescue.margin == 0


def test_the_margin_ignores_the_trans_reading_it_replaces():
    """A tie scores exactly what the trans placement did, by definition.

    Counting that as a rival would give every tie a margin of 0 and make the
    threshold reject the whole feature.
    """
    rescue = find_cis_rescue(trans_group(read1_alts=[("chr2", 5_300, 200)]))
    assert rescue.gain == 0
    assert rescue.margin == MARGIN_CAP


def test_a_pair_the_aligner_already_called_cis_is_not_rescued():
    group = [make_alignment("chr1", 1_000, 200, is_read1=True),
             make_alignment("chr1", 1_300, 200, is_read1=False)]
    assert find_cis_rescue(group) is None


def test_no_shared_contig_means_no_rescue():
    group = trans_group(read1_alts=[("chr3", 700, 200)])
    assert find_cis_rescue(group) is None


def test_a_missing_as_tag_never_counts_as_a_tie():
    """Without AS every score would read as zero and everything would tie."""
    group = trans_group()
    for read in group:
        read.set_tag("AS", None)
    group.append(make_alignment("chr2", 5_300, 0, is_read1=True, secondary=True))
    group[-1].set_tag("AS", None)
    assert find_cis_rescue(group) is None


def test_a_half_pair_is_not_rescued():
    group = [make_alignment("chr1", 1_000, 200, is_read1=True)]
    assert find_cis_rescue(group) is None


def test_an_unrescued_pair_carries_no_rescue_tag():
    read = make_pair_read(mate_contig=1, template_length=0)
    assert write_mate_tags(read, max_fragment_length=5000) == "trans"
    assert not read.has_tag("mR")
    assert not read.has_tag("mQ")


def test_name_groups_splits_on_the_query_name():
    reads = [make_alignment("chr1", 1, 200, True, name="a"),
             make_alignment("chr1", 2, 200, False, name="a"),
             make_alignment("chr1", 3, 200, True, name="b")]
    assert [len(g) for g in name_groups(reads)] == [2, 1]


def test_pair_topology_distinguishes_cis_trans_and_single():
    assert pair_topology(make_pair_read()) == "cis"
    assert pair_topology(make_pair_read(mate_contig=1)) == "trans"
    assert pair_topology(make_pair_read(mate_unmapped=True)) == "single"


def test_fragment_length_uses_tlen_for_concordant_pairs():
    read = make_pair_read(template_length=300)
    assert fragment_length(read, max_length=5000) == 300


def test_trans_pair_gets_the_sentinel_not_a_length():
    """A religated pair is real signal, but it has no fragment length."""
    read = make_pair_read(mate_contig=1, template_length=0)
    assert fragment_length(read, max_length=5000) == 0
    assert pair_topology(read) == "trans"


def test_pair_beyond_max_length_gets_the_sentinel():
    read = make_pair_read(template_length=50_000)
    assert fragment_length(read, max_length=5000) == 0


def test_same_strand_pair_is_not_concordant():
    read = make_pair_read(is_reverse=False, mate_reverse=False)
    assert fragment_length(read, max_length=5000) == 0


def test_fragment_length_recovered_from_mate_cigar_when_tlen_is_unset():
    """Some aligners leave TLEN at 0; the MC tag from fixmate recovers it."""
    read = make_pair_read(
        reference_start=1000, cigar="100M",
        mate_start=1200, mate_cigar="100M", template_length=0,
    )
    assert fragment_length(read, max_length=5000) == 300


def test_fragment_length_without_tlen_or_mate_cigar_is_sentinel():
    read = make_pair_read(template_length=0)
    assert fragment_length(read, max_length=5000) == 0


def test_only_one_mate_represents_the_fragment():
    """Counting both mates would double every matrix entry."""
    assert counts_for_fragment(make_pair_read(is_read1=True))
    assert not counts_for_fragment(make_pair_read(is_read1=False))
    # R2 stands in when R1 never aligned, rescuing the fragment.
    assert counts_for_fragment(make_pair_read(is_read1=False, mate_unmapped=True))
    # Single-end reads always represent themselves.
    assert counts_for_fragment(make_read("100M", 1000))


UMI_CONFIG_TEXT = CONFIG_TEXT + textwrap.dedent("""\
    #@MAbID UMI_LENGTH = 10
    #@MAbID BEFORE_UMI_SEQUENCE = GTTTGACTTG
    #@MAbID AFTER_UMI_SEQUENCE = CTGACGCTAAGTGCTGAT
    """)


def _umi_config(tmp_path: Path) -> AdapterConfig:
    path = tmp_path / "cdna_config.txt"
    path.write_text(UMI_CONFIG_TEXT)
    return AdapterConfig.from_file(path)


def test_complete_triplet_without_a_umi_is_a_carry_over_not_a_barcode_failure(
    tmp_path: Path,
):
    """gDNA molecules amplified into the cDNA library get their own reason.

    They resolve every barcode -- they were made in the same cells -- and then
    carry the gDNA LIGTAG where the UMI cassette belongs, so the UMI search
    finds nothing. Calling that 'barcode_incomplete' hid the carry-over rate
    inside a count of reads whose barcodes genuinely failed.
    """
    config = _umi_config(tmp_path)
    barcode = TAG_DELIMITER.join(["AAAACCCC", "TTTTT", "CCCCC", "GGGGG"])
    read = make_read("100M", 1000, tags={"BC": barcode, "OK": 0})

    fragment = fragment_from_read(read, config)
    assert fragment.has_cell_barcode
    assert _rejection_reason(read, fragment, config) == "umi_missing"


def test_an_unresolved_triplet_is_still_a_barcode_failure(tmp_path: Path):
    config = _umi_config(tmp_path)
    barcode = TAG_DELIMITER.join(["AAAACCCC", "TTTTT", TAG_MISSING_VALUE, "GGGGG"])
    read = make_read("100M", 1000, tags={"BC": barcode, "OK": 0})

    fragment = fragment_from_read(read, config)
    assert not fragment.has_cell_barcode
    assert _rejection_reason(read, fragment, config) == "barcode_incomplete"


def test_a_library_without_umis_never_reports_umi_missing(tmp_path: Path):
    """gDNA has no UMI cassette, so a missing RX says nothing about it."""
    path = tmp_path / "gdna_config.txt"
    path.write_text(CONFIG_TEXT)
    config = AdapterConfig.from_file(path)
    barcode = TAG_DELIMITER.join(["AAAACCCC", "TTTTT", "CCCCC", "GGGGG"])
    read = make_read("100M", 1000, tags={"BC": barcode, "OK": 0})

    fragment = fragment_from_read(read, config)
    assert _rejection_reason(read, fragment, config) == "barcode_incomplete"


def test_write_mate_tags_records_topology_distance_and_length():
    read = make_pair_read(reference_start=1000, mate_start=1200)
    assert write_mate_tags(read, max_fragment_length=5000) == "cis"
    assert read.get_tag("mT") == "cis"
    assert read.get_tag("mc") == "chr1"
    assert read.get_tag("mD") == 200
    assert read.get_tag("fL") == 300


def test_write_mate_tags_marks_unmapped_mate():
    read = make_pair_read(mate_unmapped=True, template_length=0)
    assert write_mate_tags(read, max_fragment_length=5000) == "single"
    assert read.get_tag("mc") == "*"
    assert read.get_tag("mD") == 0
    assert read.get_tag("fL") == 0


def test_counts_once_treats_a_missing_tag_as_single_end():
    """BAMs tagged before cM existed must keep counting."""
    assert counts_once(make_read("100M", 1000))
    assert counts_once(make_read("100M", 1000, tags={"cM": 1}))
    assert not counts_once(make_read("100M", 1000, tags={"cM": 0}))


def test_cigar_reference_span_ignores_query_only_operations():
    assert cigar_reference_span("100M") == 100
    assert cigar_reference_span("10S80M10S") == 80
    assert cigar_reference_span("50M100N50M") == 200
    assert cigar_reference_span("50M2I48M") == 98
    assert cigar_reference_span("50M2D50M") == 102


def test_adapter_prefix_length_is_per_mate(config):
    """R1 carries only the DPM; R2 carries the whole barcode stack."""
    # DPM (8) + the 2 trailing bases from A-tailing.
    assert config.adapter_prefix_length("R1") == 10
    # TAG3(5) + spacer(3) + TAG2(5) + spacer(3) + TAG1(5).
    assert config.adapter_prefix_length("R2") == 21


def cell_tags(identity):
    """Tags for a cell identity: CB carries the whole thing when there is a cell.

    Bulk has no cell, so the sample alone names the column.
    """
    sample, _, barcode = identity.partition("|")
    return {"CB": identity} if barcode else {"sm": sample}

# ------------------------------------------------------- split by epitope --

def make_tagged_read(epitopes, sample="sampleA", mapq=60, **flags):
    read = make_read("100M", 1000, tags={"ep": epitopes, "sm": sample, "OK": 1})
    read.mapping_quality = mapq
    for flag, value in flags.items():
        setattr(read, flag, value)
    return read


def test_all_mode_counts_homotone_fragments_twice():
    """Both ligation ends report the same epitope, so both are counted."""
    counts = outputs_for(make_tagged_read("H3K4me3_H3K4me3"), "lib", {"all"}, 0)
    assert counts == {"lib__sampleA__H3K4me3__all.bam": 2}


def test_all_mode_counts_each_end_of_a_heterotone_fragment_once():
    counts = outputs_for(make_tagged_read("H3K27ac_H3K4me3"), "lib", {"all"}, 0)
    assert counts == {
        "lib__sampleA__H3K27ac__all.bam": 1,
        "lib__sampleA__H3K4me3__all.bam": 1,
    }


def test_homotone_and_heterotone_modes_are_mutually_exclusive():
    modes = {"homotone", "heterotone"}
    homo = outputs_for(make_tagged_read("H3K4me3_H3K4me3"), "lib", modes, 0)
    hetero = outputs_for(make_tagged_read("H3K27ac_H3K4me3"), "lib", modes, 0)
    assert set(homo) == {"lib__sampleA__H3K4me3__homotone.bam"}
    assert set(hetero) == {
        "lib__sampleA__H3K27ac__heterotone.bam",
        "lib__sampleA__H3K4me3__heterotone.bam",
    }


def test_half_resolved_fragment_counts_in_all_and_heterotone_only():
    """One DPM read, one not: the observed ligation is reported, once.

    Reachable only with ALLOW_ONE_DPM. It goes to `all` and to `heterotone`,
    one record each. Not to `homotone`: that mode claims both ends report the
    same epitope, and with one end unread the other antibody could have been
    anything. Holds whichever mate the surviving DPM was on.
    """
    modes = {"homotone", "heterotone", "all"}
    for ep in ("H3K27me3_None", "None_H3K27me3"):
        counts = outputs_for(make_tagged_read(ep), "lib", modes, 0)
        assert counts == {
            "lib__sampleA__H3K27me3__all.bam": 1,
            "lib__sampleA__H3K27me3__heterotone.bam": 1,
        }, ep


def test_all_is_homotone_plus_heterotone_per_epitope():
    """Every fragment lands in exactly one of homotone and heterotone.

    So their sum per epitope file is `all`, including for half-resolved
    fragments. Putting those in both modes -- which was briefly the rule --
    broke this and made any downstream sum of the two modes over-count.
    """
    modes = {"homotone", "heterotone", "all"}
    total: dict = {}
    for ep in ("H3K4me3_H3K4me3", "H3K27ac_H3K4me3", "H3K4me3_None",
               "None_H3K4me3", "None_None"):
        for name, n in outputs_for(make_tagged_read(ep), "lib", modes, 0).items():
            total[name] = total.get(name, 0) + n
    for epitope in ("H3K4me3", "H3K27ac"):
        stem = f"lib__sampleA__{epitope}__"
        assert total.get(stem + "all.bam", 0) == (
            total.get(stem + "homotone.bam", 0) + total.get(stem + "heterotone.bam", 0)
        ), epitope


def test_half_resolved_fragment_weighs_half_a_homotone_one():
    """The arithmetic the modes rest on, stated as a comparison."""
    half = outputs_for(make_tagged_read("H3K4me3_None"), "lib", {"all"}, 0)
    whole = outputs_for(make_tagged_read("H3K4me3_H3K4me3"), "lib", {"all"}, 0)
    assert half["lib__sampleA__H3K4me3__all.bam"] == 1
    assert whole["lib__sampleA__H3K4me3__all.bam"] == 2


def test_fragment_with_neither_dpm_resolved_produces_no_output():
    """None_None names the bucket; it attributes nothing to any epitope."""
    for modes in ({"all"}, {"homotone"}, {"heterotone"},
                  {"homotone", "heterotone", "all"}):
        assert not outputs_for(make_tagged_read("None_None"), "lib", modes, 0)


def test_reads_failing_qc_produce_no_output():
    assert not outputs_for(make_tagged_read("H3K4me3_H3K4me3", mapq=1), "lib", {"all"}, 10)
    assert not outputs_for(make_tagged_read("H3K4me3_H3K4me3", is_qcfail=True), "lib", {"all"}, 0)
    assert not outputs_for(make_tagged_read("H3K4me3_H3K4me3", is_duplicate=True), "lib", {"all"}, 0)
    undemuxed = make_tagged_read("H3K4me3_H3K4me3")
    undemuxed.set_tag("OK", 0, value_type="i")
    assert not outputs_for(undemuxed, "lib", {"all"}, 0)


# ------------------------------------------------------------- fragments --

def test_fragment_interval_spans_the_whole_pair():
    read = make_pair_read(reference_start=1000, mate_start=1200, template_length=300)
    write_mate_tags(read, max_fragment_length=5000)
    assert fragment_interval(read) == (1000, 1300)


def test_fragment_interval_uses_the_leftmost_mate():
    """The counted mate may be the rightmost one; the span starts at the left."""
    read = make_pair_read(reference_start=1200, mate_start=1000, template_length=-300)
    write_mate_tags(read, max_fragment_length=5000)
    assert fragment_interval(read) == (1000, 1300)


def test_fragment_interval_is_none_without_a_length():
    read = make_pair_read(mate_contig=1, template_length=0)
    write_mate_tags(read, max_fragment_length=5000)
    assert fragment_interval(read) is None


def test_single_end_fragment_is_the_aligned_insert():
    """r1/r2 modes: no pair, so the read's genomic span, barcode block excluded."""
    read = make_read("10S134M", reference_start=5000, tags={"fL": 0})
    assert fragment_interval(read) == (5000, 5134)


def test_single_end_fragment_on_the_reverse_strand():
    read = make_read("120M24S", reference_start=7000, is_reverse=True, tags={"fL": 0})
    assert fragment_interval(read) == (7000, 7120)


# -------------------------------------------------------- fragment store --

def _store_bam(path: Path, records) -> None:
    """A coordinate-sorted BAM of single-end records, each standing for its span."""
    header = pysam.AlignmentHeader.from_dict({
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "chr1", "LN": 1_000_000}, {"SN": "chr2", "LN": 1_000_000},
               {"SN": "chrUn", "LN": 1_000_000}],
    })
    with pysam.AlignmentFile(str(path), "wb", header=header) as fh:
        for i, (contig, start, ep, cell, extra) in enumerate(records):
            read = pysam.AlignedSegment(header)
            read.query_name = f"r{i}"
            read.reference_id = header.references.index(contig)
            read.reference_start = start
            read.cigarstring = "100M"
            read.query_sequence = "A" * 100
            read.query_qualities = [30] * 100
            read.mapping_quality = extra.pop("mapq", 60)
            for flag in ("is_duplicate",):
                setattr(read, flag, extra.pop(flag, False))
            tags = {"ep": ep, "sm": cell.split("|")[1], "CB": cell, "OK": 1, "fL": 0,
                    "we": "A1", **extra}
            for tag, value in tags.items():
                read.set_tag(tag, value)
            fh.write(read)


def test_fragment_store_holds_each_fragment_once_with_both_ends(tmp_path: Path):
    from epidex.fragment_store import UNRESOLVED, build_store

    a, b = "lib|s1|O1|E1|T1", "lib|s2|O2|E2|T2"
    _store_bam(tmp_path / "in.bam", [
        ("chr1", 100, "H3K4me3_H3K4me3", b, {}),            # homotone
        ("chr1", 100, "H3K27ac_H3K4me3", a, {}),            # heterotone, R1 end H3K27ac
        ("chr1", 300, "None_H3K27me3", a, {}),              # half-resolved
        ("chr1", 400, "None_None", a, {}),                  # nothing to attribute
        ("chr1", 500, "H3K4me3_H3K4me3", a, {"is_duplicate": True}),
        ("chr1", 600, "H3K4me3_H3K4me3", a, {"mapq": 5}),
        ("chr1", 700, "H3K4me3_H3K4me3", a, {"cM": 0}),     # the other mate counts
        ("chr2", 50, "H3K27ac_H3K27ac", b, {}),
        ("chrUn", 50, "H3K27ac_H3K27ac", b, {}),            # off the chromosome set
    ])
    store = build_store(str(tmp_path / "in.bam"), {"chr1": 1_000_000, "chr2": 1_000_000},
                        mapq_threshold=10)

    assert store["epitopes"] == ["H3K27ac", "H3K27me3", "H3K4me3"]
    assert store["barcodes"] == [a, b]
    c = store["columns"]
    rows = list(zip(c["chrom"].tolist(), c["start"].tolist(), c["end"].tolist(),
                    c["cell"].tolist(), c["dpm1"].tolist(), c["dpm2"].tolist()))
    # Sorted by chrom, start, end, cell: the heterotone fragment of cell 0
    # comes before the homotone one of cell 1 at the same span.
    assert rows == [
        (0, 100, 200, 0, 0, 2),
        (0, 100, 200, 1, 2, 2),
        (0, 300, 400, 0, UNRESOLVED, 1),
        (1, 50, 150, 1, 0, 0),
    ]
    assert store["stats"]["no_epitope"] == 1
    assert store["cell_info"][a] == ("s1", "A1")


def test_fragment_store_parquet_round_trip(tmp_path: Path):
    pq = pytest.importorskip("pyarrow.parquet")
    import json
    from epidex.fragment_store import build_store, write_store

    cell = "lib|s1|O1|E1|T1"
    _store_bam(tmp_path / "in.bam", [("chr2", 10, "H3K27ac_H3K9me3", cell, {})])
    sizes = {"chr1": 1_000_000, "chr2": 1_000_000}
    store = build_store(str(tmp_path / "in.bam"), sizes)
    write_store(store, sizes, tmp_path / "x.fragments.parquet", tmp_path / "x.cells.parquet",
                metadata={"experiment": "lib", "genome": "g"})

    table = pq.read_table(tmp_path / "x.fragments.parquet")
    meta = {k.decode(): json.loads(v) for k, v in table.schema.metadata.items()}
    assert meta["format"] == "mabid-fragments" and meta["format_version"] == 1
    assert meta["epitopes"] == ["H3K27ac", "H3K9me3"]
    assert meta["chrom_sizes"] == sizes
    assert table.column("chrom").to_pylist() == ["chr2"]
    # Written with uint16 indices; pyarrow >= 18 reads any dictionary back with
    # int32 indices, so only the dictionary itself is checked here.
    chrom_type = table.schema.field("chrom").type
    import pyarrow as pa
    assert pa.types.is_dictionary(chrom_type) and str(chrom_type.value_type) == "string"
    cells = pq.read_table(tmp_path / "x.cells.parquet").to_pylist()
    assert cells == [{"cell": 0, "barcode": cell, "sample": "s1", "well": "A1"}]


# ----------------------------------------------------------- tile matrix --


# --------------------------------------------------------- library depth --

def test_saturation_curve_reports_rising_duplication():
    # Four distinct molecules, each sequenced twice, spread across the buckets.
    keys = np.array([1, 1, 2, 2, 3, 3, 4, 4], dtype=np.uint64)
    buckets = np.array([0, 50, 10, 60, 20, 70, 30, 80], dtype=np.uint8)
    rows = {row["percentage"]: row for row in saturation_curve(keys, buckets)}

    # At 50 % only the first copy of each molecule has been seen: no duplicates.
    assert rows[50]["reads"] == 4
    assert rows[50]["unique_reads"] == 4
    assert rows[50]["duplication_rate"] == 0.0
    # At 100 % every molecule has been seen twice.
    assert rows[100]["reads"] == 8
    assert rows[100]["unique_reads"] == 4
    assert rows[100]["duplication_rate"] == 0.5


def test_subsamples_are_nested():
    keys = np.array([1, 2, 3, 4], dtype=np.uint64)
    buckets = np.array([5, 15, 25, 95], dtype=np.uint8)
    rows = saturation_curve(keys, buckets)
    reads = [row["reads"] for row in rows]
    assert reads == sorted(reads)


def test_saturation_curve_has_shallow_points():
    """1-5 % are reported beside 10-100 %, from the same whole-percent buckets."""
    keys = np.array([1, 1, 2, 3], dtype=np.uint64)
    buckets = np.array([0, 2, 4, 50], dtype=np.uint8)
    rows = {row["percentage"]: row for row in saturation_curve(keys, buckets)}
    assert [1, 2, 3, 4, 5] == sorted(p for p in rows if p < 10)
    assert rows[1]["reads"] == 1
    assert rows[3]["reads"] == 2 and rows[3]["unique_reads"] == 1
    assert rows[5]["reads"] == 3 and rows[5]["unique_reads"] == 2


def test_pack_key_separates_sequences_and_is_deterministic():
    assert pack_key("ACGT", 4) == pack_key("ACGT", 4)
    assert pack_key("ACGT", 4) != pack_key("ACGA", 4)
    # Only the first key_length bases matter.
    assert pack_key("ACGTTTTT", 4) == pack_key("ACGTAAAA", 4)


def test_cdna_is_one_ligation_not_two():
    """cDNA carries no DPM, so its EP tag is one label, not a pair.

    The pair form makes this structural rather than flag-dependent: a tag with
    no second field cannot be expanded into two ligations, so a transcript
    cannot be double counted even if single_ligation is forgotten.
    """
    read = make_tagged_read("cDNA")
    assert outputs_for(read, "EXP", {"all"}, 0, single_ligation=True) == {
        "EXP__sampleA__cDNA__all.bam": 1
    }
    assert outputs_for(read, "EXP", {"all"}, 0) == {"EXP__sampleA__cDNA__all.bam": 1}


def test_single_ligation_ignores_homotone_and_heterotone():
    """With one ligation there is nothing for two ends to agree about."""
    read = make_tagged_read("cDNA")
    counts = outputs_for(read, "EXP", {"homotone", "heterotone", "all"}, 0,
                         single_ligation=True)
    assert set(counts) == {"EXP__sampleA__cDNA__all.bam"}


# ------------------------------------------------------------ name safety --

def test_sanitize_name_keeps_letters_digits_and_single_underscores():
    assert sanitize_name("EXP001") == "EXP001"
    assert sanitize_name("EXP-C001") == "EXP-C001"
    assert sanitize_name("sample_A") == "sample_A"


def test_sanitize_name_replaces_everything_else_with_dashes():
    assert sanitize_name("my sample") == "my-sample"
    assert sanitize_name("my.sample+1") == "my-sample-1"
    assert sanitize_name("a/b:c") == "a-b-c"


def test_sanitize_name_collapses_runs_that_would_read_as_a_separator():
    """'__' separates filename fields, so a name may not contain one."""
    assert sanitize_name("sample__A") == "sample_A"
    assert sanitize_name("a___b") == "a_b"


def test_sanitize_name_rejects_a_name_that_survives_as_nothing():
    with pytest.raises(ValueError):
        sanitize_name("...", "Summary!Experiment")


# ------------------------------------------------ transcriptome matrices --

GENE_GTF = (
    'chr1\ts\tgene\t101\t200\t.\t+\t.\tgene_id "G1"; gene_name "Alpha";\n'
    'chr1\ts\tgene\t401\t500\t.\t-\t.\tgene_id "G2"; gene_name "Beta";\n'
)


def write_tagged_bam(path: Path, records):
    """A coordinate-sorted, indexed BAM carrying the tags the counters read."""
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": "chr1", "LN": 100_000}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for index, (start, tags) in enumerate(records):
            read = pysam.AlignedSegment(out.header)
            read.query_name = f"r{index}"
            read.reference_id = 0
            read.reference_start = start
            read.cigarstring = "50M"
            read.mapping_quality = 60
            read.query_sequence = "A" * 50
            read.query_qualities = [30] * 50
            for tag, value in tags.items():
                read.set_tag(tag, value, value_type="i" if isinstance(value, int) else "Z")
            out.write(read)
    pysam.index(str(path))
    return str(path)


def test_gene_matrix_counts_cells_by_gene(tmp_path: Path):
    gtf = tmp_path / "g.gtf"
    gtf.write_text(GENE_GTF)
    bam = write_tagged_bam(tmp_path / "x__s__RNA__all.bam", [
        (110, {"GN": "G1", **cell_tags("s|cellA"), "OK": 1, "ep": "RNA"}),
        (120, {"GN": "G1", **cell_tags("s|cellA"), "OK": 1, "ep": "RNA"}),
        (410, {"GN": "G2", **cell_tags("s|cellA"), "OK": 1, "ep": "RNA"}),
        (415, {"GN": "G2", **cell_tags("s|cellB"), "OK": 1, "ep": "RNA"}),
    ])
    adata, stats = build_gene_anndata(bam, str(gtf), mapq_threshold=10)

    assert list(adata.obs_names) == ["s|cellA", "s|cellB"]
    assert list(adata.obs["sample"]) == ["s", "s"]      # from the split BAM's name
    # The gene axis is the whole GTF, not only observed genes, so every sample
    # shares an identical var and concatenation needs no reindexing.
    assert list(adata.var_names) == ["G1", "G2"]
    assert list(adata.var["gene_name"]) == ["Alpha", "Beta"]
    assert adata.X.toarray().tolist() == [[2, 1], [0, 1]]
    assert adata.uns["epitope"] == "rna"      # the MuData modality key
    assert stats["umis"] == 4


def test_gene_matrix_marks_cells_and_keeps_background(tmp_path: Path):
    """Every barcode stays; the whitelist decides is_cell, not membership."""
    gtf = tmp_path / "g.gtf"
    gtf.write_text(GENE_GTF)
    bam = write_tagged_bam(tmp_path / "rna.bam", [
        (110, {"GN": "G1", **cell_tags("s|cellA"), "OK": 1}),
        (410, {"GN": "G2", **cell_tags("s|cellB"), "OK": 1}),
    ])
    adata, stats = build_gene_anndata(bam, str(gtf), cells_keep={"s|cellA"})
    assert list(adata.obs_names) == ["s|cellA", "s|cellB"]
    assert list(adata.obs["is_cell"]) == [True, False]
    assert stats["barcodes"] == 2 and stats["cells"] == 1
    assert stats["umis"] == 2 and stats["umis_in_cells"] == 1


def test_mtx_export_holds_cells_only(tmp_path: Path):
    """The triplet has no column to mark a barcode with, so like CellRanger's
    filtered matrix it carries the cells and leaves the background out."""
    gtf = tmp_path / "g.gtf"
    gtf.write_text(GENE_GTF)
    bam = write_tagged_bam(tmp_path / "rna.bam", [
        (110, {"GN": "G1", **cell_tags("s|cellA"), "OK": 1}),
        (410, {"GN": "G2", **cell_tags("s|cellB"), "OK": 1}),
    ])
    adata, _stats = build_gene_anndata(bam, str(gtf), cells_keep={"s|cellA"})
    write_mtx(adata, tmp_path / "mtx")
    with gzip.open(tmp_path / "mtx" / "barcodes.tsv.gz", "rt") as handle:
        assert handle.read().split() == ["s|cellA"]


def test_mtx_export_writes_the_cellranger_triplet(tmp_path: Path):
    gtf = tmp_path / "g.gtf"
    gtf.write_text(GENE_GTF)
    bam = write_tagged_bam(tmp_path / "rna.bam", [
        (110, {"GN": "G1", **cell_tags("s|cellA"), "OK": 1}),
    ])
    adata, _stats = build_gene_anndata(bam, str(gtf))
    write_mtx(adata, tmp_path / "mtx")

    for name in ("matrix.mtx.gz", "barcodes.tsv.gz", "features.tsv.gz"):
        assert (tmp_path / "mtx" / name).exists()
    with gzip.open(tmp_path / "mtx" / "features.tsv.gz", "rt") as handle:
        assert handle.readline().split("\t")[:2] == ["G1", "Alpha"]


def test_rna_loom_is_genes_by_cells_with_an_rna_layer(tmp_path: Path):
    gtf = tmp_path / "g.gtf"
    gtf.write_text(GENE_GTF)
    bam = write_tagged_bam(tmp_path / "rna.bam", [
        (110, {"GN": "G1", **cell_tags("s|cellA"), "OK": 1}),
        (410, {"GN": "G2", **cell_tags("s|cellB"), "OK": 1}),
    ])
    out = tmp_path / "x.rna.loom"
    stats = build_rna_loom([gene_h5ad(tmp_path, bam, gtf)], str(out))

    assert stats["n_cells"] == 2 and stats["n_genes"] == 2
    loom = read_loom(str(out))
    assert loom["matrix"].shape == (2, 2)          # genes x cells
    assert list(loom["layers"]) == ["rna"]
    assert list(loom["row_attrs"]["gene_id"]) == ["G1", "G2"]


def test_rna_loom_merges_samples_onto_one_cell_axis(tmp_path: Path):
    gtf = tmp_path / "g.gtf"
    gtf.write_text(GENE_GTF)
    first = write_tagged_bam(tmp_path / "a.bam", [
        (110, {"GN": "G1", **cell_tags("A|cell1"), "OK": 1})])
    second = write_tagged_bam(tmp_path / "b.bam", [
        (410, {"GN": "G2", **cell_tags("B|cell1"), "OK": 1})])

    out = tmp_path / "m.rna.loom"
    build_rna_loom([gene_h5ad(tmp_path, first, gtf), gene_h5ad(tmp_path, second, gtf)],
                   str(out))
    loom = read_loom(str(out))
    assert sorted(loom["col_attrs"]["CellID"]) == ["A|cell1", "B|cell1"]
    assert loom["matrix"].sum() == 2


def gene_h5ad(tmp_path: Path, bam: str, gtf: Path) -> str:
    """A GENE_MATRIX h5ad for one BAM, written where the RNA loom reads it."""
    adata, _stats = build_gene_anndata(bam, str(gtf))
    path = tmp_path / (Path(bam).stem + ".genes.h5ad")
    adata.write_h5ad(path)
    return str(path)


def tile_h5ad(tmp_path: Path, name: str, epitope: str, cells, sample: str = "s",
              **kwargs) -> str:
    """A TILES h5ad for one epitope-split BAM with one cut site per cell.

    The BAM is named like a real split, <name>__<sample>__<epitope>__all, since
    the matrix takes each row's sample from its BAM's name.
    """
    sizes = tmp_path / "sizes.txt"
    sizes.write_text("chr1\t1000\n")
    bam = write_tagged_bam(tmp_path / f"{name}__{sample}__{epitope}__all.bam", [
        (100, {"DS": 150, **cell_tags(cell), "OK": 1, "cM": 1}) for cell in cells
    ])
    adata, _stats = build_anndata(bam, sizes, bin_size=100,
                                  uns_fields={"epitope": epitope}, **kwargs)
    path = tmp_path / f"{name}.h5ad"
    adata.write_h5ad(path)
    return str(path)


def test_epitope_loom_gives_each_epitope_a_layer_on_a_shared_cell_axis(tmp_path: Path):
    """The same cell reports several epitopes -- that is the point of the assay --
    so layers share one column axis and are zero where a cell has no signal."""
    out = tmp_path / "x.epi.loom"
    stats = build_epitope_loom(
        [tile_h5ad(tmp_path, "a", "H3K4me3", ["s|cellA", "s|cellB"]),
         tile_h5ad(tmp_path, "b", "H3K27me3", ["s|cellB", "s|cellC"])],
        str(out),
    )

    assert stats["epitopes"] == ["H3K27me3", "H3K4me3"]
    loom = read_loom(str(out))
    # Union of cells across epitopes, not the intersection and not a concat.
    assert list(loom["col_attrs"]["CellID"]) == ["s|cellA", "s|cellB", "s|cellC"]
    assert sorted(loom["layers"]) == ["H3K27me3", "H3K4me3"]

    columns = list(loom["col_attrs"]["CellID"])
    k4, k27 = loom["layers"]["H3K4me3"], loom["layers"]["H3K27me3"]
    assert k4[:, columns.index("s|cellA")].sum() == 1
    assert k4[:, columns.index("s|cellC")].sum() == 0     # absent from that layer
    assert k27[:, columns.index("s|cellC")].sum() == 1
    # /matrix is the sum across layers, so cellB carries both epitopes.
    assert loom["matrix"][:, columns.index("s|cellB")].sum() == 2


def test_the_cell_is_part_of_a_molecule_s_identity(tmp_path: Path):
    """Two cells cut at the same restriction site are two molecules.

    R1 begins at the cut, so their reads are byte-identical; only the cell
    barcode separates them. Ignoring it made 51.7% of a two-genome single-cell library's apparent
    duplicates spurious and pushed the reported rate to 77.7% against the
    tagger's own 54.6%.
    """
    from epidex.library_depth import DepthKeys, load_keys, saturation_curve

    keys = DepthKeys(key_length=8)
    # The same fragment seen once in each of three cells...
    for cell in ("cellA", "cellB", "cellC"):
        keys.add("ACGTACGT", cell, f"read_{cell}")
    # ...and twice in a fourth, which is a genuine duplicate.
    keys.add("ACGTACGT", "cellD", "read_D1")
    keys.add("ACGTACGT", "cellD", "read_D2")
    out = tmp_path / "k.npz"
    keys.save(str(out))

    sequence, cell, bucket = load_keys([str(out)])
    assert len(sequence) == 5

    with_cell = saturation_curve(sequence, bucket, percentages=(100,), cells=cell)[0]
    assert with_cell["unique_reads"] == 4      # four cells, one repeat
    assert with_cell["reads"] == 5

    # Without the cell every read collapses onto the one sequence.
    without = saturation_curve(sequence, bucket, percentages=(100,))[0]
    assert without["unique_reads"] == 1
    assert without["duplication_rate"] > with_cell["duplication_rate"]


def test_depth_keys_survive_a_buffer_flush(tmp_path: Path):
    """The collector writes in blocks; a library is not one block."""
    import epidex.library_depth as depth
    from epidex.library_depth import DepthKeys, load_keys

    original = depth._FLUSH_EVERY
    depth._FLUSH_EVERY = 4
    try:
        keys = DepthKeys(key_length=8)
        for index in range(10):
            keys.add("ACGTACGT", f"cell{index}", f"read{index}")
        assert len(keys) == 10
        out = tmp_path / "k.npz"
        keys.save(str(out))
    finally:
        depth._FLUSH_EVERY = original

    sequence, cell, _bucket = load_keys([str(out)])
    assert len(sequence) == 10
    assert len(set(cell.tolist())) == 10      # nothing lost across the flush


def test_depth_keys_merge_across_chunks(tmp_path: Path):
    """Chunks are arbitrary slices; saturation is a property of the library."""
    from epidex.library_depth import DepthKeys, load_keys, saturation_curve

    paths = []
    for chunk in range(3):
        keys = DepthKeys(key_length=8)
        keys.add("ACGTACGT", "cellA", f"r{chunk}")     # same molecule each time
        path = tmp_path / f"chunk{chunk}.npz"
        keys.save(str(path))
        paths.append(str(path))

    sequence, cell, bucket = load_keys(paths)
    row = saturation_curve(sequence, bucket, percentages=(100,), cells=cell)[0]
    assert row["reads"] == 3
    assert row["unique_reads"] == 1     # one molecule seen in three chunks


# ------------------------------------------------------ range-task passes --

def _split_in_ranges(bam: Path, out: Path, modes, records: int = 2, chrom_sizes=None,
                     bin_size=None, blacklist=None, only_chromosome_set=False,
                     single_ligation=False) -> dict:
    """Split ``bam`` as the pipeline does: one range task per few records, joined.

    ``bam`` stands in for the library's chunks (one chunk), and no adapter
    configuration means no duplicate ranking, so the split sees exactly the
    reads of ``bam``. Each range runs in a directory of its own, as in a task.
    """
    from epidex.range_task import join_split, plan_ranges, run_range

    work = Path(f"{out}.ranges")
    work.mkdir(parents=True)
    count = plan_ranges([str(bam)], str(work / "ranges.jsonl"), records)
    sizes_path = None
    if chrom_sizes is not None:
        sizes_path = work / "chrom.sizes"
        sizes_path.write_text("".join(f"{c}\t{n}\n" for c, n in chrom_sizes.items()))
    options = {
        "prefix": "lib", "modes": sorted(modes), "single_ligation": single_ligation,
        "count_trans": True, "mapq": 0,
        "chrom_sizes": str(sizes_path) if sizes_path else None,
        "bin_size": bin_size, "blacklist": str(blacklist) if blacklist else None,
        "only_chromosome_set": only_chromosome_set,
    }
    dirs = []
    for k in range(count):
        task = work / f"task_{k}"
        task.mkdir()
        dirs.append(run_range([str(bam)], str(work / "ranges.jsonl"), k, str(task),
                              config=None, passes=["split"], options=options))
    return join_split(dirs[::-1], str(out), expected=count)


def _multi_contig_bam(path: Path):
    """A coordinate-sorted BAM whose largest contig is not its first.

    That ordering is the point: a partition that ranks by size rather than by
    header position would put chr2 first, so a header where the two disagree is
    what catches a merge that concatenates in the wrong one.
    """
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [
            {"SN": "chr1", "LN": 1_000},      # small, but first in the header
            {"SN": "chr2", "LN": 100_000},    # largest, so scheduled first
            {"SN": "chr3", "LN": 10_000},
        ],
    }
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for contig_id, positions in ((0, (100, 200)), (1, (300, 400, 500)), (2, (600,))):
            for position in positions:
                read = pysam.AlignedSegment(out.header)
                read.query_name = f"r{contig_id}_{position}"
                read.reference_id = contig_id
                read.reference_start = position
                read.cigarstring = "10M"
                read.query_sequence = "A" * 10
                read.query_qualities = [30] * 10
                read.mapping_quality = 60
                read.set_tag("OK", 1)
                read.set_tag("cM", 1)
                read.set_tag("ep", "H3K4me3_H3K4me3")
                read.set_tag("sm", "s")
                read.set_tag("DS", position)
                out.write(read)
    pysam.index(str(path), "-c")
    return path


def test_split_by_epitope_concatenates_in_header_order(tmp_path: Path):
    """Contig blocks must come back in header order, not in work order.

    Sharding per work unit emitted chr2 before chr1. Every read was present,
    every count matched, each contig was internally sorted, and samtools index
    accepted the file -- it simply was not coordinate-sorted any more, which
    nothing downstream checks.
    """
    bam = _multi_contig_bam(tmp_path / "in.bam")
    out = tmp_path / "out"
    _split_in_ranges(bam, out, {"all"})

    produced = sorted(out.glob("*.bam"))
    assert produced, "no output written"
    with pysam.AlignmentFile(str(produced[0])) as handle:
        contigs = [read.reference_name for read in handle]
    seen = [c for i, c in enumerate(contigs) if i == 0 or c != contigs[i - 1]]
    assert seen == ["chr1", "chr2", "chr3"], seen


def _many_contig_bam(path: Path, contigs: int = 300):
    """A sorted BAM with more contigs than there are workers.

    Per-contig sharding wrote one file per contig here; per-region sharding
    writes one per worker. The count is what the scaling failure was about, so
    it is asserted rather than described.
    """
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        # Descending lengths, so header order and size order agree only by
        # accident; the run must still come back in header order.
        "SQ": [{"SN": f"ctg{i:04d}", "LN": 10_000 + i} for i in range(contigs)],
    }
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for contig_id in range(contigs):
            for position in (100, 200, 300):
                read = pysam.AlignedSegment(out.header)
                read.query_name = f"r{contig_id}_{position}"
                read.reference_id = contig_id
                read.reference_start = position
                read.cigarstring = "10M"
                read.query_sequence = "A" * 10
                read.query_qualities = [30] * 10
                read.mapping_quality = 60
                read.set_tag("OK", 1)
                read.set_tag("cM", 1)
                read.set_tag("ep", "H3K4me3_H3K4me3")
                read.set_tag("sm", "s")
                read.set_tag("DS", position)
                out.write(read)
    pysam.index(str(path), "-c")
    return path


def test_regions_stay_bounded_by_worker_count(tmp_path: Path):
    """Region count follows the worker count, not the contig count.

    Bounded by workers x BLOCKS_PER_WORKER, not by workers: cutting several
    blocks per worker is what lets the pool balance them, and 300 contigs must
    still not become 300 shards.
    """
    from epidex.regions import plan, BLOCKS_PER_WORKER

    bam = _many_contig_bam(tmp_path / "many.bam", contigs=300)
    regions = plan(str(bam), 8)
    assert regions is not None and len(regions) <= 8 * BLOCKS_PER_WORKER
    # Every contig placed exactly once, and the runs do not interleave.
    placed = [c for region in regions for c in (region.contigs or ())]
    assert placed == sorted(placed)
    assert len(placed) == 300
    assert [region.index for region in regions] == list(range(len(regions)))


def test_more_blocks_than_workers_improves_balance():
    """Oversubscription must cut the heaviest block, or it buys nothing.

    One block per worker left the largest holding 41.7M records of 365M on
    a two-genome single-cell library while the lightest held 2.9M and idled -- 173 s of imbalance
    against 51 s of everything serial.
    """
    from epidex.regions import blocks

    # Contigs no one of which dominates, which is the case oversubscription
    # can help: a block is then an aggregation and can be cut smaller. It
    # cannot help where ONE contig is the whole block -- a contiguous run is
    # never lighter than its heaviest member, which is the cap the module
    # docstring calls out and no partition can lift.
    weights = {f"c{i:03d}": 20_000 + (i * 7919) % 40_000 for i in range(200)}
    order = list(weights)

    heaviest = {}
    for per_worker in (1, 4):
        groups = blocks(order, weights, 12 * per_worker)
        loads = [sum(weights[c] for c in g) for g in groups]
        heaviest[per_worker] = max(loads)
        assert [c for g in groups for c in g] == order   # still contiguous

    # The heaviest block bounds the makespan, so it is what has to come down.
    assert heaviest[4] <= 0.35 * heaviest[1], heaviest


def test_unmapped_stripe_does_not_take_a_whole_worker(tmp_path: Path):
    """A bucket holding 1% of the records must not hold 8% of the capacity."""
    from epidex.regions import plan

    bam = _many_contig_bam(tmp_path / "many.bam", contigs=300)
    regions = plan(str(bam), 8)
    stripes = [r for r in regions if r.contigs is None]
    # This fixture has no unplaced reads at all, so it must spend nothing on them.
    assert stripes == []


def test_split_by_epitope_many_contigs_stays_sorted(tmp_path: Path):
    """The header-order guarantee has to hold when contigs outnumber workers."""
    bam = _many_contig_bam(tmp_path / "many.bam", contigs=300)
    out = tmp_path / "out"
    _split_in_ranges(bam, out, {"all"}, records=100)

    produced = sorted(out.glob("*.bam"))
    assert produced, "no output written"
    with pysam.AlignmentFile(str(produced[0])) as handle:
        contigs = [read.reference_name for read in handle]
    # Each read carries a homotone ep tag, so mode "all" writes both of its
    # ligations: 300 contigs x 3 reads x 2.
    assert len(contigs) == 1800
    seen = [c for i, c in enumerate(contigs) if i == 0 or c != contigs[i - 1]]
    assert seen == [f"ctg{i:04d}" for i in range(300)], seen[:5]


def test_split_by_epitope_in_ranges_matches_serial(tmp_path: Path):
    from epidex.split_epitope import split_bam

    bam = _multi_contig_bam(tmp_path / "in.bam")
    serial, parallel = tmp_path / "serial", tmp_path / "parallel"
    split_bam(str(bam), serial, "lib", {"all"}, mapq_threshold=0, threads=1)
    _split_in_ranges(bam, parallel, {"all"})

    names = sorted(p.name for p in serial.glob("*.bam"))
    assert names and names == sorted(p.name for p in parallel.glob("*.bam"))
    for name in names:
        with pysam.AlignmentFile(str(serial / name)) as a, \
             pysam.AlignmentFile(str(parallel / name)) as b:
            assert [r.to_string() for r in a] == [r.to_string() for r in b], name


def test_split_counts_the_records_it_writes(tmp_path: Path):
    """The per-file counts are kept while writing, not read back afterwards,
    so they must equal what is actually in each finished file -- homotone
    copies included, and summed correctly across the range shards."""
    from epidex.split_epitope import split_bam

    bam = _multi_contig_bam(tmp_path / "in.bam")
    for label, stats in (
        ("serial", split_bam(str(bam), tmp_path / "serial", "lib", {"all", "homotone"},
                             mapq_threshold=0, threads=1)),
        ("parallel", _split_in_ranges(bam, tmp_path / "parallel", {"all", "homotone"})),
    ):
        written = {k[len("written>"):]: v for k, v in stats.items() if k.startswith("written>")}
        on_disk = {p.name: int(pysam.view("-c", str(p)).strip())
                   for p in (tmp_path / label).glob("*.bam")}
        assert written and written == on_disk, label
        assert not any(key.startswith("records>") for key in stats), label


TWO_DPM_CONFIG_TEXT = CONFIG_TEXT.replace(
    "READ2 = TAG3|SPACER|TAG2|SPACER|TAG1", "READ2 = TAG3|SPACER|TAG2|SPACER|TAG1|SPACER|DPM")


@pytest.mark.parametrize("bc, expected", [
    ("DPM1|Y1|EVEN1|ODD1|DPM2", "complete"),
    (".|Y1|EVEN1|ODD1|DPM2", "dpm1_missing"),
    ("DPM1|Y1|EVEN1|ODD1|.", "dpm2_missing"),
    (".|Y1|EVEN1|ODD1|.", "no_dpm"),
    # The cell barcode decides first: a fragment without a cell is lost
    # whatever its DPMs did.
    ("DPM1|Y1|.|ODD1|DPM2", "cell_barcode_incomplete"),
    (".|.|EVEN1|ODD1|.", "cell_barcode_incomplete"),
])
def test_barcode_class(tmp_path: Path, bc: str, expected: str):
    from epidex.readstats import barcode_class

    path = tmp_path / "adapter_config.txt"
    path.write_text(TWO_DPM_CONFIG_TEXT)
    read = make_read("10M", 100, tags={"BC": bc})
    assert barcode_class(read, AdapterConfig.from_file(path)) == expected


LIGTAG_CONFIG_TEXT = CONFIG_TEXT.replace(
    "READ2 = TAG3|SPACER|TAG2|SPACER|TAG1",
    "READ2 = TAG3|SPACER|TAG2|SPACER|TAG1|SPACER|LIGTAG|SPACER|DPM",
) + "LIGTAG\tConstantRC\tTCATGTCTT\t1\n"


def test_bc_leaves_out_the_ligtag(tmp_path: Path):
    """The LIGTAG is matched (it places the R2 DPM, and a read without it fails
    demultiplexing) but it is one constant sequence, so BC does not carry it."""
    from epidex.tagger import fragment_from_barcode

    path = tmp_path / "adapter_config.txt"
    path.write_text(LIGTAG_CONFIG_TEXT)
    config = AdapterConfig.from_file(path)
    assert ("R2", "LIGTAG", 0) in config.indexed_layout
    assert ("R2", "LIGTAG", 0) not in config.barcode_layout

    demux = Demultiplexer(config)
    r1 = "AAAACCCC" + "GATTACA"
    r2 = "TTTTT" + "NNN" + "CCCCC" + "NNN" + "GGGGG" + "NNN" + "TCATGTCTT" + "NNN" + "GGGGTTTT"
    fragment = config.fragment_from_slots(demux.resolve(r1, r2))
    assert fragment.slots[("R2", "LIGTAG", 0)] == "ConstantRC"
    assert fragment.is_valid
    assert fragment.barcode == "DPM1|Y1|EVEN1|ODD1|DPM2"

    # Read back, every field lands on its own slot.
    back = fragment_from_barcode(fragment.barcode, config)
    assert back.slots[("R2", "DPM", 0)] == "DPM2"
    assert back.cell_barcode == fragment.cell_barcode

    # Without the LIGTAG the read fails demultiplexing.
    r2_nolig = r2.replace("TCATGTCTT", "AAAAAAAAA")
    assert not config.fragment_from_slots(demux.resolve(r1, r2_nolig)).is_valid


def test_barcode_class_reads_a_missing_ligtag_off_the_verdict(tmp_path: Path):
    """BC has no LIGTAG field: an OK:0 read whose BC is complete lost it."""
    from epidex.readstats import barcode_class

    path = tmp_path / "adapter_config.txt"
    path.write_text(LIGTAG_CONFIG_TEXT)
    config = AdapterConfig.from_file(path)
    passed = make_read("10M", 100, tags={"BC": "DPM1|Y1|EVEN1|ODD1|DPM2", "OK": 1})
    failed = make_read("10M", 100, tags={"BC": "DPM1|Y1|EVEN1|ODD1|DPM2", "OK": 0})
    no_dpm2 = make_read("10M", 100, tags={"BC": "DPM1|Y1|EVEN1|ODD1|.", "OK": 0})
    assert barcode_class(passed, config) == "complete"
    assert barcode_class(failed, config) == "cell_barcode_incomplete"
    assert barcode_class(no_dpm2, config) == "dpm2_missing"


def test_a_rejected_cut_site_keeps_its_position_in_ds():
    """One tag for the cut position, accepted or not; qcfail and RR tell them apart."""
    from epidex.cut_sites import CutSitePrediction, has_cut_site

    accepted, rejected = make_read("10M", 100), make_read("10M", 100)
    CutSitePrediction("AGCT", 100, 0, True).write_tags(accepted)
    CutSitePrediction("AGCT", 130, 30, False, "no_motif_nearby").write_tags(rejected)
    assert accepted.get_tag("DS") == 100 and has_cut_site(accepted)
    assert rejected.get_tag("DS") == 130 and not has_cut_site(rejected)
    assert rejected.is_qcfail and rejected.get_tag("RR") == "no_motif_nearby"
    assert not rejected.has_tag("cM") and not rejected.has_tag("0d")


def test_readstats_counts_each_pair_once(tmp_path: Path):
    """Paired-end BAMs hold two records per fragment. readstats and the fate
    table count fragments, so each pair is counted once in every column: by
    R1, or by R2 when only R2 aligned -- including pairs that never aligned
    and pairs that failed demultiplexing."""
    from collections import Counter

    from epidex.readstats import collect

    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 10_000}]}
    bam = tmp_path / "pairs.bam"
    records = []
    with pysam.AlignmentFile(str(bam), "wb", header=header) as out:
        # (name, r1 mapped, r2 mapped, OK)
        for name, r1_mapped, r2_mapped, ok in (
            ("both", True, True, 1), ("r2only", False, True, 1),
            ("neither", False, False, 1), ("failed", True, True, 0),
        ):
            for is_r1, mapped, mate_mapped in ((True, r1_mapped, r2_mapped),
                                               (False, r2_mapped, r1_mapped)):
                read = pysam.AlignedSegment(out.header)
                read.query_name = name
                read.query_sequence = "A" * 10
                read.query_qualities = [30] * 10
                read.flag = 1 | (64 if is_r1 else 128) | (0 if mapped else 4) | (0 if mate_mapped else 8)
                read.reference_id = 0 if (mapped or mate_mapped) else -1
                read.reference_start = 100 if (mapped or mate_mapped) else -1
                if mapped:
                    read.cigarstring = "10M"
                    read.mapping_quality = 60
                read.next_reference_id = read.reference_id
                read.next_reference_start = read.reference_start
                read.set_tag("OK", ok)
                read.set_tag("BC", "DPM1|Y1|EVEN1|ODD1")
                read.set_tag("ep", "H3K27me3_H3K27me3")
                read.set_tag("sm", "s")
                read.set_tag("mT", "cis" if (mapped and mate_mapped) else "single")
                records.append(read)
        for read in sorted(records, key=lambda r: (r.reference_id < 0, r.reference_start)):
            out.write(read)
    config_path = tmp_path / "adapter_config.txt"
    config_path.write_text(CONFIG_TEXT)

    rows, fate = collect(str(bam), AdapterConfig.from_file(config_path), 0)
    counts = sum(rows.values(), Counter())
    assert counts["total"] == 3 and counts["mapped"] == 2 and counts["unique"] == 2
    assert sum(fate.values()) == 4
    outcomes = Counter(key[4] for key in fate.elements())
    assert outcomes == Counter({"pass": 2, "unmapped": 1, "barcode_incomplete": 1})


def test_readstats_barcode_is_the_cell_barcode_round_1_first(tmp_path: Path):
    """readstats' barcode column is the cell barcode as CB has it, plus the
    Round 1 tag's well."""
    from epidex.readstats import collect

    config = _numeric_config(tmp_path)
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 10_000}]}
    bam = tmp_path / "one.bam"
    with pysam.AlignmentFile(str(bam), "wb", header=header) as out:
        read = pysam.AlignedSegment(out.header)
        read.query_name = "r"
        read.query_sequence = "A" * 10
        read.query_qualities = [30] * 10
        read.reference_id, read.reference_start, read.cigarstring = 0, 100, "10M"
        read.mapping_quality = 60
        read.set_tag("OK", 1)
        read.set_tag("BC", "DPM1|323|210|119")
        read.set_tag("sm", "sampleA")
        out.write(read)
    rows, _fate = collect(str(bam), config, 0)
    assert list(rows) == [("sampleA", "119210323", "B7", "None", "None")]


# ------------------------------------------------------------ mappability --

def test_mappability_is_matched_by_coordinate_not_by_position(tmp_path: Path):
    """The cache covers the whole reference; a consumer may bin a subset.

    Mappability is cached per (reference, read length, bin size) and so cannot
    depend on which contigs a run selected, while the matrices bin only the
    selected chromosome set. Lining the two up by position shifts every value
    past the first contig the caller left out.
    """
    from epidex.mappability import load_for_bins

    npz = tmp_path / "mappability.npz"
    np.savez_compressed(
        npz,
        chrom=np.array(["chr1", "chr1", "scaffold9", "chr2"], dtype=object),
        start=np.array([0, 100, 0, 0], dtype=np.int64),
        end=np.array([100, 200, 100, 100], dtype=np.int64),
        bin_size=np.array([100], dtype=np.int64),
        mappability=np.array([1.0, 0.5, 0.01, 0.25], dtype=np.float64),
    )

    bins = [("chr1", 0, 100), ("chr1", 100, 200), ("chr2", 0, 100)]
    assert list(load_for_bins(str(npz), 100, bins)) == [1.0, 0.5, 0.25]

    # A contig the cache never saw is NaN -- unknown, which is not 0.0
    # (unmappable) and must not be divided into anything as though it were.
    out = load_for_bins(str(npz), 100, bins + [("chrNew", 0, 100)])
    assert np.isnan(out[3])


def test_mappability_rejects_a_mismatched_bin_size(tmp_path: Path):
    from epidex.mappability import load_for_bins

    npz = tmp_path / "mappability.npz"
    np.savez_compressed(
        npz,
        chrom=np.array(["chr1"], dtype=object),
        start=np.array([0], dtype=np.int64),
        end=np.array([100], dtype=np.int64),
        bin_size=np.array([100], dtype=np.int64),
        mappability=np.array([1.0], dtype=np.float64),
    )
    with pytest.raises(ValueError, match="bin_size"):
        load_for_bins(str(npz), 10000, [("chr1", 0, 10000)])


def test_simulated_reads_skip_n_rich_windows(tmp_path: Path):
    """An assembly gap is no data, not unmappable.

    Counting it as unmappable would put a 0 in the denominator of every
    telomere and centromere, which reads as "measured and unplaceable" rather
    than "there is no sequence here".
    """
    import io

    from epidex.mappability import simulate

    fasta = tmp_path / "g.fa"
    fasta.write_text(">chr1\n" + "ACGT" * 25 + "N" * 100 + "ACGT" * 25 + "\n")
    pysam.faidx(str(fasta))

    handle = io.StringIO()
    written = simulate(str(fasta), read_length=50, stride=50, handle=handle)
    names = [l[1:] for l in handle.getvalue().splitlines() if l.startswith(">")]

    assert written == len(names)
    # The all-N window in the middle is skipped; the flanks are not.
    assert "chr1|100" not in names
    assert "chr1|0" in names


# -------------------------------------------------------- cell whitelist --

def _tally(tmp_path: Path, label: str, parallel: bool, modes=("all", "homotone"),
           chrom_sizes=None, bin_size=None, blacklist=None) -> Path:
    """Split the multi-contig fixture and write its per-cell counts."""
    from epidex.split_epitope import split_bam, write_cell_counts
    from epidex.tiles import MatrixFootprint
    bam = _multi_contig_bam(tmp_path / f"{label}.in.bam")
    if parallel:
        stats = _split_in_ranges(bam, tmp_path / label, set(modes), chrom_sizes=chrom_sizes,
                                 bin_size=bin_size, blacklist=blacklist)
    else:
        footprint = (MatrixFootprint(chrom_sizes, bin_size, blacklist)
                     if chrom_sizes else None)
        stats = split_bam(str(bam), tmp_path / label, "lib", set(modes),
                          threads=1, tally_cells=True, footprint=footprint)
    table = tmp_path / f"{label}.cell_counts.tsv.gz"
    write_cell_counts(str(table), stats)
    return table


def test_cell_counts_place_every_count_where_the_matrix_would(tmp_path: Path):
    """The whitelist is decided on the counts the matrices hold: a count on a
    contig outside the chromosome set, or in a blacklisted bin, is tallied but
    set apart. The fixture has six homotone records, so twelve ligations."""
    blacklist = tmp_path / "bl.bed"
    blacklist.write_text("chr2\t300\t310\n")          # the bin holding chr2:300

    for parallel in (False, True):
        label = "parallel" if parallel else "serial"
        table = _tally(tmp_path, label, parallel, chrom_sizes={"chr1": 1_000, "chr2": 100_000},
                       bin_size=100, blacklist=blacklist)
        in_matrix, by_placement = read_cell_counts([str(table)])
        assert by_placement == {"matrix": 8, "blacklisted": 2, "off_chromosome_set": 2}, label
        assert in_matrix == {"s": 8}, label


def test_cell_counts_do_not_depend_on_the_modes_written(tmp_path: Path):
    """Which barcodes are cells is decided on every ligation, whether or not
    'all' is among the modes split -- a homotone-only run judges the same
    cells as any other."""
    tables = [_tally(tmp_path, f"m{index}", False, modes=modes)
              for index, modes in enumerate([("all",), ("homotone",), ("heterotone",)])]
    counts = [read_cell_counts([str(table)]) for table in tables]
    assert counts[0] == counts[1] == counts[2]
    assert counts[0][0] == {"s": 12}             # six homotone records, two ligations each


def test_cell_counts_sum_across_tables_and_epitopes(tmp_path: Path):
    """A cell with modest counts in several epitopes, or several libraries,
    is judged on its total."""
    rows = "cell\tsample\tepitope\tplacement\tcount\n"
    first = tmp_path / "a.tsv"
    first.write_text(rows + "s|A\ts\tH3K4me3\tmatrix\t30\ns|A\ts\tH3K27me3\tmatrix\t30\n"
                            "s|A\ts\tH3K27me3\tblacklisted\t500\n")
    second = tmp_path / "b.tsv"
    second.write_text(rows + "s|A\ts\tH3K9me3\tmatrix\t40\ns|B\ts\tH3K9me3\tmatrix\t5\n")
    in_matrix, by_placement = read_cell_counts([str(first), str(second)])
    assert in_matrix == {"s|A": 100, "s|B": 5}
    assert by_placement["blacklisted"] == 500     # reported, never counted


def test_rna_cell_counts_need_a_gene():
    """A transcript with no gene lands in no gene matrix, so it is no UMI."""
    from epidex.split_epitope import _placement
    with_gene = make_pair_read(is_read1=True)
    with_gene.set_tag("GN", "G1")
    without = make_pair_read(is_read1=True)
    assert _placement(with_gene, None, single_ligation=True) == "matrix"
    assert _placement(without, None, single_ligation=True) == "no_gene"


def test_whitelist_keeps_cells_at_the_threshold(tmp_path: Path):
    from epidex.cells import main as cells_main
    import yaml
    table = tmp_path / "t.tsv"
    table.write_text("cell\tsample\tepitope\tplacement\tcount\n"
                     "s|A\ts\tH3K4me3\tmatrix\t100\ns|B\ts\tH3K4me3\tmatrix\t99\n"
                     "s|B\ts\tH3K4me3\tblacklisted\t50\n")
    out, stats = tmp_path / "cells.txt", tmp_path / "cells.yaml"
    cells_main(["--counts", str(table), "--out", str(out), "--min-count", "100",
                "--statistics", str(stats)])
    assert out.read_text() == "s|A\n"
    summary = yaml.safe_load(stats.read_text())["cell_whitelist"]
    assert summary["barcodes_seen"] == 2 and summary["counts_blacklisted"] == 50


def test_whitelist_roundtrip(tmp_path: Path):
    path = tmp_path / "cells.txt"
    path.write_text("s|cellA\ns|cellB\n\n")
    assert read_whitelist(path) == {"s|cellA", "s|cellB"}
    # None means "no filtering requested", which is not the same as an empty set.
    assert read_whitelist(None) is None


def test_epitope_loom_is_the_h5ad_transposed(tmp_path: Path):
    """Assembled from the TILES matrices, so the two containers cannot disagree:
    same bins and counts, blacklist included. The h5ad keeps the background
    barcode and marks it; the loom, dense, takes the cells only."""
    import anndata
    blacklist = tmp_path / "bl.bed"
    blacklist.write_text("chr1\t100\t200\n")
    h5ad = tile_h5ad(tmp_path, "a", "H3K4me3", ["s|cellA", "s|cellB"],
                     cells_keep={"s|cellA"}, blacklist_path=blacklist)
    out = tmp_path / "x.epi.loom"
    stats = build_epitope_loom([h5ad], str(out))

    adata = anndata.read_h5ad(h5ad)
    assert list(adata.obs_names) == ["s|cellA", "s|cellB"]
    cells = adata[adata.obs["is_cell"].to_numpy()]
    loom = read_loom(str(out))
    assert list(loom["col_attrs"]["CellID"]) == list(cells.obs_names) == ["s|cellA"]
    assert loom["col_attrs"]["is_cell"].all()
    assert (loom["layers"]["H3K4me3"] == cells.X.toarray().T).all()
    assert loom["row_attrs"]["blacklisted"].sum() == stats["n_bins_blacklisted"] == 1
    assert stats["n_bins"] == adata.n_vars == 10


def test_per_sample_looms_are_the_merged_loom_split_by_sample(tmp_path: Path):
    """One loom per sample, each layer an epitope: the experiment's loom
    restricted to that sample's matrices, so the two agree on every cell they
    share -- cells only, as in the merged loom."""
    from epidex.merged_loom import _epitope_loom, build_per_sample
    keep = {"A|c1", "B|c1"}
    h5ads = [
        tile_h5ad(tmp_path, "a4", "H3K4me3", ["A|c1", "A|c2"], sample="A", cells_keep=keep),
        tile_h5ad(tmp_path, "a27", "H3K27me3", ["A|c1"], sample="A", cells_keep=keep),
        tile_h5ad(tmp_path, "b4", "H3K4me3", ["B|c1"], sample="B", cells_keep=keep),
    ]
    merged = tmp_path / "x.epi.loom"
    build_epitope_loom(h5ads, str(merged))
    stats = build_per_sample(h5ads, str(tmp_path / "x"), "epi.loom", _epitope_loom)

    assert sorted(stats) == ["x__A.epi.loom", "x__B.epi.loom"]
    named = build_per_sample(h5ads, str(tmp_path / "x__{sample}__all"), "epi.loom", _epitope_loom)
    assert sorted(named) == ["x__A__all.epi.loom", "x__B__all.epi.loom"]
    whole = read_loom(str(merged))
    columns = list(whole["col_attrs"]["CellID"])
    sample_a = read_loom(str(tmp_path / "x__A.epi.loom"))
    assert list(sample_a["col_attrs"]["CellID"]) == ["A|c1"]          # A|c2 is background
    assert sorted(sample_a["layers"]) == ["H3K27me3", "H3K4me3"]
    for layer in ("H3K4me3", "H3K27me3"):
        assert (sample_a["layers"][layer][:, 0] == whole["layers"][layer][:, columns.index("A|c1")]).all()
    sample_b = read_loom(str(tmp_path / "x__B.epi.loom"))
    assert list(sample_b["col_attrs"]["CellID"]) == ["B|c1"]
    assert sorted(sample_b["layers"]) == ["H3K4me3"]


def test_one_matrix_per_epitope_stacks_its_samples(tmp_path: Path):
    """The h5ad is per genome, epitope and ligation mode, not per sample: the
    samples' split BAMs are stacked, each row keeping its sample -- and the
    per-sample looms split that one matrix back apart by obs['sample']."""
    from epidex.merged_loom import _epitope_loom, build_per_sample
    sizes = tmp_path / "sizes.txt"
    sizes.write_text("chr1\t1000\n")
    bams = [write_tagged_bam(tmp_path / f"x__{sample}__H3K4me3__all.bam", [
                (100, {"DS": 150, **cell_tags(cell), "OK": 1, "cM": 1}) for cell in cells])
            for sample, cells in (("A", ["A|c1", "A|c2"]), ("B", ["B|c1"]))]
    adata, stats = build_anndata(bams, sizes, bin_size=100,
                                 uns_fields={"epitope": "H3K4me3"}, cells_keep={"A|c1", "B|c1"})
    assert list(adata.obs_names) == ["A|c1", "A|c2", "B|c1"]
    assert list(adata.obs["sample"]) == ["A", "A", "B"]
    assert list(adata.obs["is_cell"]) == [True, False, True]
    assert stats["samples"] == 2 and stats["barcodes"] == 3 and stats["cells"] == 2

    path = tmp_path / "x__H3K4me3__all.h5ad"
    adata.write_h5ad(path)
    looms = build_per_sample([str(path)], str(tmp_path / "x__{sample}__all"), "epi.loom",
                             _epitope_loom)
    assert sorted(looms) == ["x__A__all.epi.loom", "x__B__all.epi.loom"]
    assert list(read_loom(str(tmp_path / "x__A__all.epi.loom"))["col_attrs"]["CellID"]) == ["A|c1"]
    assert list(read_loom(str(tmp_path / "x__B__all.epi.loom"))["col_attrs"]["CellID"]) == ["B|c1"]


def test_stacking_sums_a_barcode_seen_twice():
    """Two libraries sharing a sample name can both carry a barcode; it is one
    cell, so its rows are summed rather than duplicated."""
    from scipy.sparse import csr_matrix as csr
    from epidex.counting import stack_by_cell
    first = (csr(np.array([[1, 0], [0, 2]])), ["s|a", "s|b"], "s")
    second = (csr(np.array([[3, 1]])), ["s|a"], "s")
    matrix, cells, samples = stack_by_cell([first, second])
    assert cells == ["s|a", "s|b"] and samples == ["s", "s"]
    assert matrix.toarray().tolist() == [[4, 1], [0, 2]]


def test_loom_refuses_matrices_with_different_bins(tmp_path: Path):
    """Layers share one row axis; a mismatch is a wiring fault, not data."""
    first = tile_h5ad(tmp_path, "a", "H3K4me3", ["s|cellA"])
    other = tmp_path / "other"
    other.mkdir()
    (other / "sizes.txt").write_text("chr1\t2000\n")
    bam = write_tagged_bam(other / "b.bam", [
        (100, {"DS": 150, **cell_tags("s|cellA"), "OK": 1, "cM": 1})])
    adata, _stats = build_anndata(bam, other / "sizes.txt", bin_size=100,
                                  uns_fields={"epitope": "H3K27me3"})
    adata.write_h5ad(other / "b.h5ad")
    with pytest.raises(ValueError, match="share a row axis"):
        build_epitope_loom([first, str(other / "b.h5ad")], str(tmp_path / "x.loom"))


def test_a_fragment_contributes_two_ligations_not_four():
    """Read mode decides which mate places the fragment, never how many DPM
    ligations it has. A pair must count twice, not once per mate."""
    def paired(is_read1, counted):
        read = make_pair_read(is_read1=is_read1)
        for tag, value in (("ep", "H3K4me3_H3K4me3"), ("sm", "sampleA")):
            read.set_tag(tag, value, value_type="Z")
        read.set_tag("OK", 1, value_type="i")
        read.set_tag("cM", 1 if counted else 0, value_type="i")
        return read

    counted = outputs_for(paired(True, True), "EXP", {"all"}, 0)
    mate    = outputs_for(paired(False, False), "EXP", {"all"}, 0)
    assert counted == {"EXP__sampleA__H3K4me3__all.bam": 2}
    assert mate == {}          # the other mate adds nothing
    assert sum(counted.values()) + sum(mate.values()) == 2


def test_single_end_fragment_also_contributes_two_ligations():
    """In r1/r2 mode the second DPM is still known from demultiplexing."""
    read = make_tagged_read("H3K4me3_H3K4me3")          # unpaired
    assert outputs_for(read, "EXP", {"all"}, 0) == {"EXP__sampleA__H3K4me3__all.bam": 2}


# ------------------------------------------------------- tile matrices ----

def tile_fixture(tmp_path: Path, records):
    sizes = tmp_path / "chrom.sizes"
    sizes.write_text("chr1\t1000\n")
    bam = write_tagged_bam(tmp_path / "e.bam", records)
    return bam, sizes


def test_tile_matrix_counts_cut_sites_like_the_loom(tmp_path: Path):
    """One count per ligation record at its DS cut site -- not both ends of a
    fragment, which is what made the h5ad exactly double the loom."""
    bam, sizes = tile_fixture(tmp_path, [
        (100, {"DS": 150, **cell_tags("s|cellA"), "OK": 1, "cM": 1}),
        (100, {"DS": 150, **cell_tags("s|cellA"), "OK": 1, "cM": 1}),
        (100, {"DS": 750, **cell_tags("s|cellB"), "OK": 1, "cM": 1}),
    ])
    adata, stats = build_anndata(bam, sizes, bin_size=100)
    assert list(adata.obs_names) == ["s|cellA", "s|cellB"]
    assert adata.uns["counting_strategy"] == "cut_site"
    assert stats["counts"] == 3
    assert adata[["s|cellA"], "chr1:100-200"].X.sum() == 2
    assert adata[["s|cellB"], "chr1:700-800"].X.sum() == 1


def test_tile_matrix_needs_no_mate(tmp_path: Path):
    """A single-end run still fills the matrix: a fragment needs a pair to
    have a length, a cut site exists in every read mode."""
    bam, sizes = tile_fixture(tmp_path, [
        (100, {"DS": 150, **cell_tags("s|cellA"), "OK": 1, "cM": 1}),
    ])
    adata, _stats = build_anndata(bam, sizes, bin_size=100)
    assert adata.n_obs == 1 and adata.X.sum() == 1


def test_tile_matrix_marks_cells_and_keeps_background(tmp_path: Path):
    """Every barcode stays, so cell calling can be redone downstream; the
    whitelist's fixed threshold only sets is_cell."""
    bam, sizes = tile_fixture(tmp_path, [
        (100, {"DS": 150, **cell_tags("s|cellA"), "OK": 1, "cM": 1}),
        (100, {"DS": 150, **cell_tags("s|cellB"), "OK": 1, "cM": 1}),
    ])
    adata, stats = build_anndata(bam, sizes, bin_size=100, cells_keep={"s|cellA"})
    assert list(adata.obs_names) == ["s|cellA", "s|cellB"]
    assert list(adata.obs["is_cell"]) == [True, False]
    assert stats["barcodes"] == 2 and stats["cells"] == 1
    assert stats["counts"] == 2 and stats["counts_in_cells"] == 1


def test_tile_matrix_zeroes_blacklisted_bins(tmp_path: Path):
    """Zeroed, not removed, so the bin axis stays identical across samples."""
    bam, sizes = tile_fixture(tmp_path, [
        (100, {"DS": 150, **cell_tags("s|cellA"), "OK": 1, "cM": 1}),
        (100, {"DS": 750, **cell_tags("s|cellA"), "OK": 1, "cM": 1}),
    ])
    blacklist = tmp_path / "bl.bed"
    blacklist.write_text("chr1\t100\t200\n")
    adata, stats = build_anndata(bam, sizes, bin_size=100, blacklist_path=blacklist)
    assert adata.n_vars == 10                 # axis unchanged
    assert stats["bins_blacklisted"] == 1
    assert adata[:, "chr1:100-200"].X.sum() == 0
    assert adata.X.sum() == 1


def test_blacklist_is_read_plain_gzipped_or_zipped(tmp_path: Path):
    """A blacklist is used as downloaded: plain, gzip, bgzip or a zip holding
    one BED (with or without a Mac's resource fork), all to the same intervals;
    an archive it cannot pick from is an error naming what it holds."""
    import subprocess
    import zipfile
    from epidex.tiles import read_blacklist
    text = "track name=bl\nchr1\t100\t200\tHigh Signal Region\nchr2\t5\t9\n"
    plain = tmp_path / "bl.bed"
    plain.write_text(text)
    expected = read_blacklist(plain)
    assert expected == {"chr1": [(100, 200)], "chr2": [(5, 9)]}
    gz = tmp_path / "bl.bed.gz"
    gz.write_bytes(gzip.compress(text.encode()))
    bgz = tmp_path / "bl.bgz.bed.gz"
    subprocess.run(["bgzip", "-c", str(plain)], stdout=bgz.open("wb"), check=True)
    named_plain = tmp_path / "mislabelled.bed.gz"   # told by its bytes, not its name
    named_plain.write_text(text)
    zipped = tmp_path / "bl.zip"
    with zipfile.ZipFile(zipped, "w") as archive:
        archive.writestr("hg38-blacklist.v2.bed", text)
    mac = tmp_path / "mac.zip"
    with zipfile.ZipFile(mac, "w") as archive:
        archive.writestr("lists/", "")
        archive.writestr("lists/hg38-blacklist.v2.bed", text)
        archive.writestr("__MACOSX/lists/._hg38-blacklist.v2.bed", "fork")
    for path in (gz, bgz, named_plain, zipped, mac):
        assert read_blacklist(path) == expected, path.name
    two = tmp_path / "two.zip"
    with zipfile.ZipFile(two, "w") as archive:
        archive.writestr("a.bed", text)
        archive.writestr("b.bed", text)
    with pytest.raises(ValueError, match="expected one .bed file in the zip archive, found a.bed, b.bed"):
        read_blacklist(two)
    inner = tmp_path / "inner.zip"
    with zipfile.ZipFile(inner, "w") as archive:
        archive.writestr("bl.bed.gz", gzip.compress(text.encode()))
    with pytest.raises(ValueError, match="compressed inside the zip archive"):
        read_blacklist(inner)


def test_readthrough_is_derived_from_the_library_config(config):
    """The RPM read-through is the reverse complement of the RPM itself:
    R1 runs past a short insert and meets it from the opposite strand."""
    config.rpm_sequence = "CTGACGCTAAGTGCTGAT"
    assert readthrough_sequence(config) == "ATCAGCACTTAGCGTCAG"


def test_no_readthrough_without_a_umi(config):
    """A gDNA library declares no UMI, so there is nothing to derive.

    Asserted after setting the sequence, not on a fresh config: the field starts
    as None, so a test that only cleared it would pass even if the attribute
    it cleared did not exist.
    """
    config.rpm_sequence = "CTGACGCTAAGTGCTGAT"
    assert readthrough_sequence(config) is not None
    config.rpm_sequence = None
    assert readthrough_sequence(config) is None


def test_rpm_is_read_under_its_old_name(tmp_path: Path):
    """AFTER_UMI_SEQUENCE named the position, not the thing.

    Configs generated before the rename still have to load, so both spellings
    reach the same field.
    """
    from epidex.config import AdapterConfig
    for key in ("RPM", "AFTER_UMI_SEQUENCE"):
        path = tmp_path / f"{key}.txt"
        path.write_text(
            "READ2 = TAG3\n"
            "SPACER = 7\n"
            f"#@MAbID {key} = CTGACGCTAAGTGCTGAT\n"
            "#@MAbID BEFORE_UMI_SEQUENCE = GTTTGACTTG\n"
            "#@MAbID UMI_LENGTH = 10\n"
            "TAG3\ttagA\tACGTACGTA\t1\n"
        )
        config = AdapterConfig.from_file(path)
        assert config.rpm_sequence == "CTGACGCTAAGTGCTGAT", key
        assert config.has_umi, key


def test_umi_construct_in_the_layout_is_counted_on_the_read(tmp_path: Path):
    """Declaring the UMI construct makes the adapter length cover the whole of R2.

    The cDNA layout stopped at TAG1 while the construct continues with the UMI
    and its flanks, so the computed length was short by all three -- 38 bases on
    the shipped kit.
    """
    from epidex.config import AdapterConfig

    def build(read2: str) -> AdapterConfig:
        path = tmp_path / (read2.replace("|", "_") + ".txt")
        path.write_text(
            f"READ2 = {read2}\n"
            "SPACER = 7\n"
            "#@MAbID RPM = CTGACGCTAAGTGCTGAT\n"
            "#@MAbID BEFORE_UMI_SEQUENCE = GTTTGACTTG\n"
            "#@MAbID UMI_LENGTH = 10\n"
            "TAG3\ttagA\tACGTACGTA\t1\n"
        )
        return AdapterConfig.from_file(path)

    short = build("TAG3")
    full = build("TAG3|BEFORE_UMI_SEQUENCE|UMI|RPM")
    # 10 (before) + 10 (UMI) + 18 (RPM)
    assert (full.adapter_prefix_length("R2", {})
            - short.adapter_prefix_length("R2", {})) == 38
    # ...and the tokens take no slot in the barcode.
    assert [c for _m, c, _i in full.indexed_layout] == ["TAG3"]


def test_umi_construct_tokens_take_no_slot_in_the_demultiplexer(tmp_path: Path):
    """Naming the construct in READ2 must not create barcode slots.

    A slot with no matcher behind it resolves to None, and `is_valid` then fails
    on it: declaring the construct turned every cDNA read of a single-cell cDNA library into
    barcode_incomplete and emptied the RNA matrix. Checking `indexed_layout`
    alone did not catch it, because the demultiplexer walks the raw layout.
    """
    from epidex.config import AdapterConfig
    from epidex.demux import Demultiplexer

    y, even, odd = "ACGTACGTA", "CCGGTTAAC", "TTACCGGAT"
    path = tmp_path / "cdna.txt"
    path.write_text(
        "READ2 = TAG3|TAG2|TAG1|BEFORE_UMI_SEQUENCE|UMI|RPM\n"
        "SPACER = 7\nLAXITY = 6\n"
        "#@MAbID BEFORE_UMI_SEQUENCE = GTTTGACTTG\n"
        "#@MAbID UMI_LENGTH = 10\n"
        "#@MAbID RPM = CTGACGCTAAGTGCTGAT\n"
        f"TAG3\ty1\t{y}\t1\n"
        f"TAG2\te1\t{even}\t1\n"
        f"TAG1\to1\t{odd}\t1\n"
    )
    config = AdapterConfig.from_file(path)
    demux = Demultiplexer(config)

    read2 = y + even + odd + "GTTTGACTTG" + "AAAACCCCGG" + "CTGACGCTAAGTGCTGAT"
    slots, ends = demux.resolve_with_ends("", read2)

    assert sorted(c for _m, c, _i in slots) == ["TAG1", "TAG2", "TAG3"]
    assert all(value is not None for value in slots.values())
    assert config.fragment_from_slots(slots).barcode == "y1|e1|o1"
    # The walk stops at the end of the barcode stack, which is the floor the UMI
    # search needs -- not past the construct it now declares.
    assert ends["R2"] == len(y) + len(even) + len(odd)


def test_umi_construct_without_its_settings_is_refused(tmp_path: Path):
    """A layout that names a token with no width would claim bases silently."""
    from epidex.config import AdapterConfig
    path = tmp_path / "bad.txt"
    path.write_text(
        "READ2 = TAG3|BEFORE_UMI_SEQUENCE|UMI|RPM\n"
        "SPACER = 7\n"
        "TAG3\ttagA\tACGTACGTA\t1\n"
    )
    with pytest.raises(ValueError, match="no width"):
        AdapterConfig.from_file(path)


def test_tag_libraries_need_no_enabled_column(tmp_path: Path):
    """Every shipped tag is in play, so the column is gone from those files.

    It is still honoured where it appears, because a workbook's own adapter
    sheet may carry one.
    """
    from epidex.samplesheet import read_tag_library
    path = tmp_path / "x_tags.csv"
    path.write_text(
        "#@layout KIT = k\n#@layout MODALITY = gDNA\n#@layout READ1 = DPM\n"
        "CATEGORY,NAME,SEQUENCE,NUM_MISMATCHES,WELL\n"
        "DPM,d1,ACGTACGT,1,\n"
    )
    library = read_tag_library(path)
    assert [t.name for t in library.tags] == ["d1"]
    assert all(t.enabled for t in library.tags)


def test_excel_lock_files_are_skipped(tmp_path: Path):
    """Excel leaves a "~$name.xlsx" beside an open workbook. It matches an
    *.xlsx glob but is not a zip, so a run started while the sheet is open
    would die on an unhelpful error deep inside openpyxl."""
    lock = tmp_path / "~$book.xlsx"
    lock.write_bytes(b"not a zip")
    library = tmp_path / "tags"
    library.mkdir()
    (library / "gdna_tags.csv").write_text(TAG_CSV)
    with pytest.raises(ValueError, match="only Excel lock files"):
        convert([str(lock)], tmp_path / "samplesheet.csv", tag_library_dir=library)


def test_convert_requires_a_tag_library(tmp_path: Path):
    """Layouts, sequences and the plate map are kit properties now, so there is
    no workbook-only path to fall back on."""
    with pytest.raises(ValueError, match="tag library directory is required"):
        convert([str(tmp_path / "book.xlsx")], tmp_path / "samplesheet.csv")


def test_dpm_readthrough_uses_only_targeted_dpms(config):
    """A short genomic insert lets R1 run into the construct at the far end,
    where the reverse-complemented second DPM is the first thing it meets.
    Only DPMs the workbook assigns a target are real ones."""
    config.read2_layout = ["TAG3", "SPACER", "TAG2", "SPACER", "TAG1", "SPACER", "DPM"]
    # The fixture gives DPM1 a TARGET and DPM2 none; DPM1 is AAAACCCC.
    assert dpm_readthrough_sequences(config) == [("DPM1", "GGGGTTTT")]


def test_no_dpm_readthrough_when_read2_does_not_end_in_a_dpm(config):
    """The fixture's own layout ends in TAG1, so there is no second DPM for a
    read to run into."""
    assert config.read2_layout[-1] != "DPM"
    assert dpm_readthrough_sequences(config) == []


# --------------------------------------------------------- tag library ----

TAG_CSV = """\
# a comment line, ignored
#@layout KIT = ChromaPlex
#@layout MODALITY = gDNA
#@layout IS_SINGLE_CELL = 1
#@layout READ1 = DPM
#@layout READ2 = TAG3|SPACER|TAG1
#@layout SPACER = 7
ENABLED,CATEGORY,NAME,SEQUENCE,NUM_MISMATCHES,WELL
TRUE,DPM,DPM1,AAAACCCC,auto:max:2,
TRUE,DPM,DPM2,GGGGTTTT,auto:max:2,
FALSE,DPM,DPM3,TTTTGGGG,auto:max:2,
TRUE,TAG1,ODD1,GGGGG,2,A1
"""


def test_tag_library_reads_layout_tags_and_wells(tmp_path: Path):
    """One file replaces the workbook's Tags, adapter-configuration and Well
    sheets."""
    path = tmp_path / "gdna_tags.csv"
    path.write_text(TAG_CSV)
    library = read_tag_library(path)

    assert library.layout["READ1"] == "DPM"
    assert library.layout["READ2"] == "TAG3|SPACER|TAG1"
    assert library.layout["SPACER"] == "7"
    assert [t.name for t in library.tags] == ["DPM1", "DPM2", "DPM3", "ODD1"]
    assert [t.enabled for t in library.tags] == [True, True, False, True]
    # Kept as text: "auto:max:2" is resolved later against the tags in play.
    assert library.tags[0].num_mismatches == "auto:max:2"
    assert library.well_to_tag == {"A1": "ODD1"}


def test_empty_tag_file_is_an_error(tmp_path: Path):
    path = tmp_path / "gdna_tags.csv"
    path.write_text("# only comments\n")
    with pytest.raises(ValueError, match="no tag definitions"):
        read_tag_library(path)


def test_tag_libraries_are_selected_by_kit(tmp_path: Path):
    """Files declare the kit and modality they serve, so adding a kit is a
    matter of dropping a file in rather than editing a lookup."""
    (tmp_path / "gdna_tags.csv").write_text(TAG_CSV)
    (tmp_path / "cdna_tags.csv").write_text(
        "#@layout KIT = ChromaPlex\n"
        "#@layout MODALITY = cDNA\n"
        "#@layout READ2 = TAG3|SPACER|TAG1\n"
        "ENABLED,CATEGORY,NAME,SEQUENCE,NUM_MISMATCHES,WELL\n"
        "TRUE,TAG1,ODD1,GGGGG,2,A1\n"
    )
    (tmp_path / "bulk_gdna_tags.csv").write_text(
        "#@layout KIT = bulkMAbID\n"
        "#@layout MODALITY = gDNA\n"
        "#@layout IS_SINGLE_CELL = 0\n"
        "#@layout READ2 = TAG3|SPACER|DPM\n"
        "ENABLED,CATEGORY,NAME,SEQUENCE,NUM_MISMATCHES,WELL\n"
        "TRUE,TAG3,Y1,GGGGG,2,\n"
    )
    single = read_tag_libraries(tmp_path, "ChromaPlex")
    assert set(single) == {"gDNA", "cDNA"}
    assert "READ1" in single["gDNA"].layout
    assert "READ1" not in single["cDNA"].layout

    bulk = read_tag_libraries(tmp_path, "bulkMAbID")
    assert set(bulk) == {"gDNA"}
    assert bulk["gDNA"].layout["IS_SINGLE_CELL"] == "0"

    assert read_tag_libraries(tmp_path, "nosuchkit") == {}
    assert known_kits(tmp_path) == {"ChromaPlex", "bulkMAbID"}


def test_dpms_are_narrowed_to_the_declared_targets(tmp_path: Path):
    """The library ships every DPM; an experiment uses a few. Narrowing keeps
    the demultiplexer from separating barcodes the library never contained."""
    path = tmp_path / "gdna_tags.csv"
    path.write_text(TAG_CSV)
    tags = read_tag_library(path).tags
    kept = restrict_dpms_to_targets(tags, {"DPM2": "H3K4me3"})
    assert [t.name for t in kept] == ["DPM2", "ODD1"]


def test_no_dpm_to_target_sheet_leaves_every_tag(tmp_path: Path):
    path = tmp_path / "gdna_tags.csv"
    path.write_text(TAG_CSV)
    tags = read_tag_library(path).tags
    assert restrict_dpms_to_targets(tags, {}) == tags


# ------------------------------------------------- configuration sheet ----

class FakeSheet:
    """Minimal stand-in for an openpyxl worksheet."""

    def __init__(self, rows):
        self._rows = rows

    def iter_rows(self, values_only=True):
        return iter(self._rows)


def test_configuration_sheet_reads_blocks_in_any_order():
    """Blocks are found by their label, not their row number, so they can be
    reordered and the DPM table can grow without the reader knowing where
    anything sits."""
    sheet = FakeSheet([
        ("ChromaPlex sample configuration", None, None),
        ("Experiment", "EXP1", "Name of the experiment"),
        ("Kit", "ChromaPlex", "Kit configuration (dropdown menu)"),
        (None, None, None),
        ("DPM tag", "Target", None),
        ("DPM1", "H3K4me3", None),
        ("DPM2", "H3K27me3", None),
        (None, None, None),
        ("Well to sample", "description text", None),
        (None, 1, 2),
        ("A", "sampleA", "sampleB"),
        ("B", "sampleA", None),
    ])
    settings, blocks = read_configuration_sheet(sheet)
    assert settings == {"Experiment": "EXP1", "Kit": "ChromaPlex"}
    assert blocks["dpm_to_target"] == {"DPM1": "H3K4me3", "DPM2": "H3K27me3"}
    assert blocks["well_to_sample"] == {"A1": "sampleA", "A2": "sampleB", "B1": "sampleA"}


def test_dpm_table_may_grow():
    """The table is read until the rows run out, so adding antibodies needs no
    change here."""
    rows = [("Kit", "ChromaPlex", None), ("DPM tag", "Target", None)]
    rows += [(f"DPM{i}", f"Target{i}", None) for i in range(1, 25)]
    _settings, blocks = read_configuration_sheet(FakeSheet(rows))
    assert len(blocks["dpm_to_target"]) == 24


def test_a_plate_block_stops_at_the_next_block():
    sheet = FakeSheet([
        ("Well to sample", "desc", None),
        (None, 1, 2),
        ("A", "sampleA", "sampleA"),
        (None, None, None),
        ("DPM tag", "Target", None),
        ("DPM1", "H3K4me3", None),
    ])
    _settings, blocks = read_configuration_sheet(sheet)
    assert blocks["well_to_sample"] == {"A1": "sampleA", "A2": "sampleA"}
    assert blocks["dpm_to_target"] == {"DPM1": "H3K4me3"}


def test_blocks_are_found_side_by_side():
    """The DPM table and the Sample-to-genome table share rows in different
    columns, so blocks are located by label rather than by position."""
    sheet = FakeSheet([
        ("Kit", "ChromaPlex", None, None, None),
        ("DPM tag", "Target", None, "Sample to genome", "description"),
        ("DPM1", "H3K4me3", None, "sampleA", "hg38"),
        ("DPM2", "H3K27me3", None, "sampleM", "mm10"),
        ("DPM3", "H3K9me3", None, None, None),
    ])
    settings, blocks = read_configuration_sheet(sheet)
    assert settings["Kit"] == "ChromaPlex"
    assert blocks["dpm_to_target"] == {
        "DPM1": "H3K4me3", "DPM2": "H3K27me3", "DPM3": "H3K9me3",
    }
    # Stops when its own column runs out, two rows before the DPM table does.
    assert blocks["sample_to_genome"] == {"sampleA": "hg38", "sampleM": "mm10"}


def test_sample_to_genome_expands_over_the_plate(tmp_path: Path):
    """Genome is declared per sample but attached per well downstream, because
    it is the TAG1 tag identifying the well that ends up carrying it."""
    from epidex.samplesheet import Workbook

    workbook = Workbook(path=tmp_path / "x.xlsx")
    workbook.well_to_sample = {"A1": "sampleA", "A2": "sampleA", "B1": "sampleM"}
    workbook.sample_to_genome = {"sampleA": "hg38", "sampleM": "mm10"}
    expanded = {
        well: workbook.sample_to_genome[sample]
        for well, sample in workbook.well_to_sample.items()
        if sample in workbook.sample_to_genome
    }
    assert expanded == {"A1": "hg38", "A2": "hg38", "B1": "mm10"}


def test_one_library_can_serve_several_kits(tmp_path: Path):
    """One gDNA set backs both ChromaPlex and ChromaPlex-Tx."""
    (tmp_path / "gdna_tags.csv").write_text(
        TAG_CSV.replace("#@layout KIT = ChromaPlex\n",
                        "#@layout KIT = ChromaPlex, ChromaPlex-Tx\n")
    )
    assert set(read_tag_libraries(tmp_path, "ChromaPlex")) == {"gDNA"}
    assert set(read_tag_libraries(tmp_path, "ChromaPlex-Tx")) == {"gDNA"}
    assert read_tag_libraries(tmp_path, "bulkMAbID") == {}
    assert known_kits(tmp_path) == {"ChromaPlex", "ChromaPlex-Tx"}


# -- tagger: contig-parallel equivalence -------------------------------------

def _blocks(weights, buckets, order=None):
    from epidex.regions import blocks
    return blocks(list(order or weights), weights, buckets)


def test_blocks_keeps_the_largest_contigs_apart():
    """The heaviest contigs must not share a worker while a lighter one idles."""
    weights = {"chr1": 100, "chr2": 90, "chr3": 10, "chr4": 5}
    groups = _blocks(weights, 2)
    assert len(groups) == 2
    together = any({"chr1", "chr2"} <= set(group) for group in groups)
    assert not together
    # every contig is placed exactly once
    placed = [contig for group in groups for contig in group]
    assert sorted(placed) == sorted(weights)


def test_blocks_never_drops_or_duplicates_contigs():
    weights = {f"c{i}": (i * 37) % 11 + 1 for i in range(50)}
    order = list(weights)
    for buckets in (1, 3, 8, 64):
        groups = _blocks(weights, buckets, order)
        placed = [contig for group in groups for contig in group]
        assert sorted(placed) == sorted(weights)
        assert all(group for group in groups)


def test_blocks_are_contiguous_runs_of_the_given_order():
    """Concatenating one shard per block only sorts if the blocks do not interleave."""
    weights = {f"c{i}": (i * 91) % 17 + 1 for i in range(200)}
    order = list(weights)
    for buckets in (1, 2, 7, 13, 64):
        groups = _blocks(weights, buckets, order)
        assert [c for group in groups for c in group] == order


def test_blocks_minimise_the_heaviest_run():
    """The cut is exact, not a greedy fill to the average.

    Filling each run up to total/buckets needs FOUR runs here and so cannot be
    used at all: 5+5 already reaches the average of 8, and every later contig
    then opens a run of its own. The bisected cut finds 10, which fits in three.
    """
    weights = {"c1": 5, "c2": 5, "c3": 4, "c4": 5, "c5": 5}
    groups = _blocks(weights, 3)
    assert groups == [["c1", "c2"], ["c3", "c4"], ["c5"]]
    assert max(sum(weights[c] for c in group) for group in groups) == 10


def test_blocks_scale_to_a_contig_count_like_axolotl():
    """27k contigs must give O(workers) blocks, not O(contigs).

    This is the whole point of the change: one shard per contig produced 19,807
    files on AmexG_v6.0-DD and the concatenation was killed for memory.
    """
    weights = {f"c{i}": (i * 7919) % 1000 + 1 for i in range(27_157)}
    groups = _blocks(weights, 12)
    assert len(groups) <= 12
    assert sum(len(group) for group in groups) == len(weights)
    loads = [sum(weights[c] for c in group) for group in groups]
    # Contiguous cuts on a header this long are near-perfectly balanced.
    assert max(loads) <= 1.05 * (sum(loads) / len(loads))


def test_blocks_ignore_empty_contigs():
    """A contig with no records costs an index lookup and yields nothing."""
    weights = {"chr1": 10, "scaffold_a": 0, "chr2": 10, "scaffold_b": 0}
    groups = _blocks(weights, 2)
    assert groups == [["chr1"], ["chr2"]]


class FakeRead:
    """Enough of an AlignedSegment for the duplicate window."""

    def __init__(self, contig, start):
        self.reference_name = contig
        # The window compares ids, as the real record's name is a new string
        # on every read; the name stands in for the id here.
        self.reference_id = contig
        self.reference_start = start
        self.is_duplicate = False
        self.tags = {}

    def set_tag(self, key, value, value_type=None):
        self.tags[key] = value


def test_dedup_window_is_contig_local():
    """The property that makes per-contig dedup exact rather than approximate.

    Splitting deduplication by contig is only valid because the window already
    resets at every contig boundary; if that ever changed, contig-parallel
    ranking would silently start merging groups differently.
    """
    from epidex.tagger import DedupWindow

    window = DedupWindow(width=100)
    first = FakeRead("chr1", 1000)
    window.add(first, ("key",))
    second = FakeRead("chr2", 1000)
    window.add(second, ("key",))
    # chr2 started a fresh group rather than continuing chr1's
    assert first.tags["ri"] == 0
    assert second.tags["ri"] == 0
    assert not second.is_duplicate
    assert list(window.groups) == [("key",)]


def test_dedup_window_ranks_in_arrival_order_without_buffering():
    """Rank is arrival order, so a sorted stream needs nothing held back.

    This is what lets the duplicate pass write its output in the order it read
    it -- which is already coordinate-sorted -- instead of sorting afterwards.
    """
    from epidex.tagger import DedupWindow

    window = DedupWindow(width=100)
    reads = [FakeRead("chr1", 1000 + n) for n in range(3)]
    for read in reads:
        window.add(read, ("key",))
    assert [read.tags["ri"] for read in reads] == [0, 1, 2]
    assert [read.is_duplicate for read in reads] == [False, True, True]


def test_dedup_window_forgets_groups_left_behind():
    """A group whose last member is beyond the window cannot gain another."""
    from epidex.tagger import DedupWindow

    window = DedupWindow(width=100)
    window.add(FakeRead("chr1", 1000), ("early",))
    window.add(FakeRead("chr1", 5000), ("late",))
    assert ("early",) not in window.groups
    # and a later read with the old key starts again at rank 0, exactly as it
    # would have done in a run that had flushed the group.
    revisit = FakeRead("chr1", 5001)
    window.add(revisit, ("early",))
    assert revisit.tags["ri"] == 0


_DEDUP_HEADER = pysam.AlignmentHeader.from_dict({"SQ": [{"SN": "chr1", "LN": 100_000},
                                                  {"SN": "chr2", "LN": 100_000}]})


def _dedup_record(name, start, size, reverse, r1, ep, cell, length, mate_start=None):
    read = pysam.AlignedSegment(_DEDUP_HEADER)
    read.query_name = name
    read.reference_id = 0
    read.reference_start = start
    read.cigarstring = f"{size}M"
    read.query_sequence = "A" * size
    read.flag = 0x1 | (0x40 if r1 else 0x80) | (0x10 if reverse else 0)
    if mate_start is None:          # mate unaligned
        read.flag |= 0x8
        read.next_reference_id, read.next_reference_start = 0, start
    else:
        read.flag |= 0x0 if reverse else 0x20
        read.next_reference_id, read.next_reference_start = 0, mate_start
    read.set_tag("fL", length, value_type="i")
    # ep is in R1/R2 order, so the strand read as R1 decides it
    read.set_tag("ep", ep, value_type="Z")
    read.set_tag("CB", cell, value_type="Z")
    return read


def _measured_pair(name, left, length, r1_left, ep, r1_len=130, r2_len=60,
                   cell="lib|s|Odd1|Even1|Term1"):
    """Both records of a pair spanning [left, left + length), as aligned.

    The mate on the right is reverse-strand, so its start moves with its own
    aligned length -- the 3' end trimming decides -- while its 5' end does not.
    """
    left_len, right_len = (r1_len, r2_len) if r1_left else (r2_len, r1_len)
    right = left + length - right_len
    return [_dedup_record(name, left, left_len, False, r1_left, ep, cell, length, right),
            _dedup_record(name, right, right_len, True, not r1_left, ep, cell, length, left)]


def _single(name, cut, reverse, ep, size=130, cell="lib|s|Odd1|Even1|Term1"):
    """R1 alone aligned, its 5' end on `cut`."""
    return [_dedup_record(name, cut - size if reverse else cut, size, reverse, True, ep, cell, 0)]


def _five_prime(read):
    return read.reference_end if read.is_reverse else read.reference_start


def _rank(*groups, positions=None, max_held=None):
    """Push every record in coordinate order; ranks per group, and the output order.

    `positions` maps (name, is_read1) to a cut position other than the 5' end,
    or to None for a mate with no cut site.
    """
    from epidex.tagger import MoleculeDedup

    positions = positions or {}
    dedup = MoleculeDedup() if max_held is None else MoleculeDedup(max_held=max_held)
    stream = sorted((r for g in groups for r in g), key=lambda r: r.reference_start)
    out = []
    for read in stream:
        out += dedup.push(read, positions.get((read.query_name, read.is_read1),
                                              _five_prime(read)))
    out += dedup.flush()
    assert out == stream            # every read, in arrival order
    return [[(r.get_tag("ri") if r.has_tag("ri") else None, r.is_duplicate) for r in g]
            for g in groups]


#: One copy kept, one marked, each with both mates agreeing. Which copy is kept
#: is whichever pair completed first, which is not worth pinning down.
ONE_KEPT = [[(0, False), (0, False)], [(1, True), (1, True)]]


def test_both_strands_of_one_molecule_are_one_fragment():
    """The two strands give pairs with the DPMs swapped: one molecule, ranked once.

    Both mates take the fragment's rank. Ranking them apart could keep the R1
    of each copy -- R1 sits at opposite ends -- and count the molecule twice.
    """
    top = _measured_pair("top", 1000, 250, r1_left=True, ep="H3K4me1_H3K9me3")
    bottom = _measured_pair("bottom", 1000, 250, r1_left=False, ep="H3K9me3_H3K4me1")
    assert sorted(_rank(top, bottom)) == ONE_KEPT


def test_same_strand_copies_trimmed_differently_are_one_fragment():
    """The mate start moves with trimming; its 5' end and cut site do not."""
    first = _measured_pair("first", 1000, 250, r1_left=True, ep="A_B", r2_len=60)
    second = _measured_pair("second", 1000, 250, r1_left=True, ep="A_B", r2_len=48)
    assert sorted(_rank(first, second)) == ONE_KEPT


def test_mates_a_few_bases_apart_on_one_cut_site_are_one_fragment():
    """Clipped genomic bases move a mate's 5' end; its cut site stays put."""
    first = _measured_pair("first", 1000, 250, r1_left=True, ep="A_B")
    second = _measured_pair("second", 1000, 247, r1_left=True, ep="A_B")
    assert sorted(_rank(first, second, positions={("second", False): 1250})) == ONE_KEPT


def test_one_span_whose_cut_sites_snapped_apart_is_one_fragment():
    """A base more clipped can snap a cut to the next motif; the span still agrees."""
    first = _measured_pair("first", 1000, 250, r1_left=True, ep="A_B")
    second = _measured_pair("second", 1000, 250, r1_left=True, ep="A_B")
    assert sorted(_rank(first, second, positions={("second", True): 992})) == ONE_KEPT


def test_one_span_whose_uncut_mates_end_apart_is_one_fragment():
    """Without cut sites the mates' aligned ends stand in; they vary, the span does not.

    In a satellite the low-MAPQ mate aligns a few bases off from copy to copy,
    while the fragment length, corrected for clipping, is the same.
    """
    first = _measured_pair("first", 1000, 250, r1_left=True, ep="A_B")
    second = _measured_pair("second", 1000, 250, r1_left=True, ep="A_B")
    second[1].reference_start -= 3          # its 3' end clipped, its 5' end too
    second[0].next_reference_start -= 3
    uncut = {("first", False): None, ("second", False): None}
    assert sorted(_rank(first, second, positions=uncut)) == ONE_KEPT


def test_copies_settled_early_in_a_pileup_are_still_one_fragment():
    """Past max_held a first mate is settled before its partner, on the span.

    The copies are trimmed differently, so the per-read key would keep them apart.
    """
    first = _measured_pair("first", 1000, 250, r1_left=True, ep="A_B", r2_len=60)
    second = _measured_pair("second", 1000, 250, r1_left=True, ep="A_B", r2_len=48)
    assert sorted(_rank(first, second, max_held=1)) == ONE_KEPT


def test_same_span_with_other_dpms_or_cell_is_another_molecule():
    """Both alleles digest to the same span; their DPMs or cell tell them apart."""
    one = _measured_pair("one", 1000, 250, r1_left=True, ep="A_B")
    other_dpms = _measured_pair("two", 1000, 250, r1_left=False, ep="A_C")
    other_cell = _measured_pair("three", 1000, 250, r1_left=True, ep="A_B",
                                cell="lib|s|Odd2|Even1|Term1")
    assert all(r == (0, False) for g in _rank(one, other_dpms, other_cell) for r in g)


def test_partner_of_a_mate_without_a_cut_site_still_joins_the_fragment():
    """A low-MAPQ R2 has no cut position; its aligned 5' end stands in for it."""
    top = _measured_pair("top", 1000, 250, r1_left=True, ep="A_B")
    bottom = _measured_pair("bottom", 1000, 250, r1_left=False, ep="B_A")
    assert sorted(_rank(top, bottom, positions={("bottom", False): None})) == ONE_KEPT


def test_a_copy_whose_mate_did_not_align_is_a_duplicate_of_the_pair():
    """The single knows one end; the pair that shares it is kept, the single is not.

    Whether the single arrives before or after the pair's mate at that end.
    """
    pair = _measured_pair("pair", 1000, 250, r1_left=True, ep="A_B")
    forward = _single("forward", 1000, reverse=False, ep="A_B")
    reverse = _single("reverse", 1250, reverse=True, ep="B_A", size=150)
    ranks = _rank(forward, pair, reverse)
    assert ranks[1] == [(0, False), (0, False)]
    assert ranks[0] == [(1, True)]
    assert ranks[2] == [(1, True)]


def test_singles_rank_among_themselves_and_need_the_same_cell_and_dpms():
    first = _single("first", 1000, reverse=False, ep="A_B")
    second = _single("second", 1000, reverse=False, ep="B_A", size=60)
    other_cell = _single("cell", 1000, reverse=False, ep="A_B", cell="lib|s|Odd2|Even1|Term1")
    other_strand = _single("strand", 1000, reverse=True, ep="A_B")
    ranks = _rank(first, second, other_cell, other_strand)
    assert ranks == [[(0, False)], [(1, True)], [(0, False)], [(0, False)]]


def test_unmeasured_pairs_keep_the_per_read_key():
    """No fragment length (trans, or no mate CIGAR): ranked per read."""
    first = _measured_pair("first", 1000, 250, r1_left=True, ep="A_B")
    second = _measured_pair("second", 1000, 250, r1_left=False, ep="B_A")
    for read in (*first, *second):
        read.set_tag("fL", 0, value_type="i")
    ranks = _rank(first, second)
    assert ranks[1][0] == (0, False)   # orientation still tells them apart


def test_held_reads_are_settled_at_a_contig_boundary():
    """A first mate whose partner never comes is ranked alone, not lost."""
    from epidex.tagger import MoleculeDedup

    orphan = _measured_pair("orphan", 1000, 250, r1_left=True, ep="A_B")[0]
    later = _single("next", 500, reverse=False, ep="A_B")[0]
    later.reference_id = later.next_reference_id = 1
    dedup = MoleculeDedup()
    assert dedup.push(orphan, 1000) == []
    assert dedup.push(later, 500) == [orphan]
    assert orphan.get_tag("ri") == 0
    assert dedup.flush() == [later]


# ------------------------------------------------------------ epitope pair --

def test_epitope_label_keeps_ligation_order():
    """DPM1 first. Sorting would make a heterotone pair unreadable as a pair."""
    from epidex.tagger import epitope_label

    assert epitope_label(("H3K9me3", "H3K27me3"), "gDNA") == "H3K9me3_H3K27me3"
    # the reverse ligation is a different observation and must stay distinct
    assert epitope_label(("H3K27me3", "H3K9me3"), "gDNA") == "H3K27me3_H3K9me3"


def test_epitope_label_spells_out_homotone_and_missing_ends():
    from epidex.tagger import epitope_label

    assert epitope_label(("H3K27ac", "H3K27ac"), "gDNA") == "H3K27ac_H3K27ac"
    assert epitope_label(("H3K4me3", None), "gDNA") == "H3K4me3_None"
    # Neither DPM resolved: an unresolved pair, not a summary of the modality.
    assert epitope_label((None, None), "gDNA") == "None_None"
    assert epitope_label((None, None), "gDNA_negative_control") == "None_None"
    # cDNA has no DPM at all -- the assay has none, so this is not a failure
    assert epitope_label((None, None), "cDNA") == "RNA"


def test_an_unresolved_ligation_is_dropped_not_doubled():
    """H3K4me3_None is one ligation, not two of H3K4me3.

    The old set-of-targets tag could not tell this apart from a homotone
    fragment, so a half-resolved read inflated its epitope twice over. That is
    the invariant: whatever mode it appears in, it is worth one.

    It appears in `heterotone` as well as `all`, but not in `homotone` -- see
    test_half_resolved_fragment_counts_in_all_and_heterotone_only. Originally
    it appeared in `all` alone; the rule was widened deliberately so the
    co-occurrence view does not lose fragments whose partner is unknown.
    """
    read = make_tagged_read("H3K4me3_None")
    assert outputs_for(read, "lib", {"all"}, 0) == {"lib__sampleA__H3K4me3__all.bam": 1}
    assert outputs_for(read, "lib", {"homotone", "heterotone"}, 0) == {
        "lib__sampleA__H3K4me3__heterotone.bam": 1,
    }


def test_cell_identity_is_cb_for_cells_and_the_sample_for_bulk():
    """Bulk has no cells: its Terminal tags are complexity, not barcodes."""
    from epidex.core import cell_identity

    single = make_read("100M", 1000,
                       tags={"sm": "sampleA", "CB": "EXP|sampleA|TAG1|TAG2|TAG3"})
    assert cell_identity(single) == "EXP|sampleA|TAG1|TAG2|TAG3"
    bulk = make_read("100M", 1000, tags={"sm": "Sample1"})
    assert cell_identity(bulk) == "Sample1"
    assert cell_identity(make_read("100M", 1000, tags={})) is None


# ------------------------------------------------------------------- UMI --

def test_umi_floor_gives_back_the_layout_laxity(config):
    """The walk can finish past the true barcode end; the floor allows for it.

    Without the slack the leading flank of a real UMI is excluded whenever a
    tag matched at an offset -- measured on a single-cell cDNA library, that is 606 of 609.
    """
    demux = Demultiplexer(config)
    assert demux.umi_floor(58) == 58 - config.laxity
    assert demux.umi_floor(2) == 0


def test_umi_needs_a_complete_triplet(config):
    """A fragment with no cell has no molecule for a UMI to name."""
    demux = Demultiplexer(config)
    complete = config.fragment_from_slots(
        demux.resolve("AAAACCCC", "TTTTT" + "NNN" + "CCCCC" + "NNN" + "GGGGG")
    )
    assert complete.has_cell_barcode
    partial = config.fragment_from_slots(
        demux.resolve("AAAACCCC", "XXXXX" + "NNN" + "CCCCC" + "NNN" + "GGGGG")
    )
    assert not partial.has_cell_barcode


# ------------------------------------------------------------ loom writing --

def test_loom_writer_accepts_sparse_and_round_trips(tmp_path):
    """A Loom is dense on disk, but nothing is densified whole to write it.

    At 10 kb bins on a mammalian genome one dense layer is ~300k x cells x 4
    bytes, and the epitope loom holds one per epitope plus their sum. Holding
    them together was the pipeline's memory ceiling (17 GB measured on hg38).
    """
    import h5py
    from scipy.sparse import csr_matrix
    from epidex.loom import write_loom

    rows, cols = 400, 25
    rng = np.random.default_rng(0)
    matrix = csr_matrix((rng.random((rows, cols)) < 0.05).astype(np.int32))
    layers = {
        "H3K4me3": csr_matrix((rng.random((rows, cols)) < 0.03).astype(np.int32)),
        "H3K27me3": csr_matrix((rng.random((rows, cols)) < 0.02).astype(np.int32)),
    }
    out = tmp_path / "x.loom"
    write_loom(
        str(out), matrix=matrix,
        row_attrs={"chrom": ["chr1"] * rows},
        col_attrs={"CellID": [f"c{i}" for i in range(cols)]},
        layers=layers,
    )
    with h5py.File(out) as handle:
        assert np.array_equal(handle["matrix"][:], matrix.toarray())
        for name, layer in layers.items():
            assert np.array_equal(handle["layers"][name][:], layer.toarray())


def test_loom_writer_still_accepts_dense(tmp_path):
    """Dense input keeps working: the sparse path is an addition, not a swap."""
    import h5py
    from epidex.loom import write_loom

    matrix = np.arange(12, dtype=np.int32).reshape(4, 3)
    out = tmp_path / "d.loom"
    write_loom(str(out), matrix=matrix,
               row_attrs={"chrom": ["chr1"] * 4},
               col_attrs={"CellID": ["a", "b", "c"]})
    with h5py.File(out) as handle:
        assert np.array_equal(handle["matrix"][:], matrix)


# ------------------------------------------------- two-stage tagging --------

def _tagging_reference(tmp_path: Path):
    """A reference with a cut site every 200 bp on two contigs."""
    fasta = tmp_path / "ref.fa"
    block = "A" * 96 + "TGCA" + "C" * 96 + "AGCT"
    fasta.write_text(">chr1\n" + block * 10 + "\n>chr2\n" + block * 10 + "\n")
    pysam.faidx(str(fasta))
    return fasta


def _tagging_reads(tmp_path: Path, name: str, entries):
    """A coordinate-sorted BAM of reads sitting on cut sites.

    `entries` is (name, contig_id, start, barcode). Reads sharing a contig,
    start and barcode are the duplicates the ranking has to find. Names are
    given rather than generated so a chunk carries the same names it had in
    the whole file.
    """
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "chr1", "LN": 2_000}, {"SN": "chr2", "LN": 2_000}],
    }
    path = tmp_path / name
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for name, contig_id, start, barcode in entries:
            read = pysam.AlignedSegment(out.header)
            read.query_name = name
            read.reference_id = contig_id
            read.reference_start = start
            read.cigarstring = "50M"
            read.query_sequence = "A" * 50
            read.query_qualities = [30] * 50
            read.mapping_quality = 60
            read.set_tag("BC", barcode, value_type="Z")
            read.set_tag("OK", 1, value_type="i")
            read.set_tag("dt", "gDNA", value_type="Z")
            read.set_tag("LB", "lib", value_type="Z")
            out.write(read)
    return path


def _tagging_entries():
    barcodes = [
        TAG_DELIMITER.join(["AAAACCCC", "TTTTT", "CCCCC", "GGGGG"]),
        TAG_DELIMITER.join(["GGGGTTTT", "TTTTT", "CCCCC", "GGGGG"]),
    ]
    entries = []
    for contig_id in (0, 1):
        for block in range(6):
            site = block * 200 + 98
            # two copies of the first barcode -- a duplicate pair -- and one of
            # the second at the same site, which must stay rank 0.
            for barcode in (barcodes[0], barcodes[0], barcodes[1]):
                entries.append((f"read{len(entries):03d}", contig_id, site, barcode))
    return entries


def test_per_chunk_tagging_then_dedup_matches_one_pass(tmp_path: Path):
    """Splitting the tagger in two must change nothing about its output.

    Everything except duplicate ranking is decided from one read and the
    reference, so it can be done per chunk; ranking needs the merged, sorted
    library. This runs both arrangements over the same reads and compares the
    records themselves, not a summary of them.
    """
    from epidex.tagger import dedup_bam, tag_bam, tag_chunk, tag_options

    fasta = _tagging_reference(tmp_path)
    config_path = tmp_path / "adapter_config.txt"
    config_path.write_text(CONFIG_TEXT)
    config = AdapterConfig.from_file(config_path)

    entries = _tagging_entries()
    merged_in = _tagging_reads(tmp_path, "merged.bam", entries)
    pysam.index(str(merged_in), "-c")

    one_pass = tmp_path / "one_pass.bam"
    single = tag_bam(
        bam_in=str(merged_in), bam_out=str(one_pass), config=config,
        fasta=str(fasta), read_mode="r1", processes=1,
    )

    # The same reads, cut into chunks at contig boundaries so that merging
    # restores the original order and the two runs stay comparable read by
    # read. Splitting anywhere else is equally valid for the pipeline, but
    # reorders reads that share a position, and with them their ranks.
    options = tag_options(config, str(fasta), read_mode="r1", deduplicate=False)
    chunks = []
    for contig_id in (0, 1):
        part = _tagging_reads(
            tmp_path, f"chunk{contig_id}.bam",
            [e for e in entries if e[1] == contig_id],
        )
        tagged = tmp_path / f"chunk{contig_id}.tagged.bam"
        tag_chunk(str(part), str(tagged), options)
        chunks.append(str(tagged))

    staged = tmp_path / "staged.merged.bam"
    pysam.merge("-f", "-o", str(staged), *chunks)
    pysam.index(str(staged), "-c")

    two_stage = tmp_path / "two_stage.bam"
    split = dedup_bam(str(staged), str(two_stage), deduplicate=True, processes=4)

    with pysam.AlignmentFile(str(one_pass)) as a, pysam.AlignmentFile(str(two_stage)) as b:
        assert [r.to_string() for r in a] == [r.to_string() for r in b]
    assert single["overall_statistics"] == split["overall_statistics"]
    # and the duplicates were actually found, or the comparison proves nothing
    assert single["overall_statistics"]["lib_gDNA"]["reads"] == len(entries)
    duplicates = sum(
        count for key, count in single["overall_statistics"]["lib_gDNA"].items()
        if key.endswith(">duplicate")
    )
    assert duplicates == 12


def test_dedup_output_stays_coordinate_sorted(tmp_path: Path):
    """No sort follows the duplicate pass, so it has to come out sorted.

    Releasing reads in group order instead would scramble a sorted file and
    make a full re-sort of the merged BAM part of the cost of tagging.
    """
    from epidex.tagger import dedup_bam

    bam = _multi_contig_bam(tmp_path / "in.bam")
    out = tmp_path / "out.bam"
    dedup_bam(str(bam), str(out), deduplicate=True, processes=4)

    with pysam.AlignmentFile(str(out)) as handle:
        seen = [(read.reference_id, read.reference_start) for read in handle]
    assert seen == sorted(seen)
    assert [contig for contig, _ in seen] == [0, 0, 1, 1, 1, 2]


# ------------------------------------------------ distribution statistics --

def test_distribution_statistics_reads_quantiles_off_the_histogram():
    """Quantiles come from cumulative counts, not from expanding the histogram.

    The observed distribution has hundreds of millions of observations over a
    few thousand distinct lengths, so expanding it to take a percentile would
    cost gigabytes to answer a question the counts already contain.
    """
    from epidex.core import distribution_statistics

    summary = distribution_statistics({100: 1, 200: 2, 300: 1})
    assert summary["count"] == 4
    assert summary["mean"] == 200.0
    assert summary["median"] == 200
    assert summary["q25"] == 100 and summary["q75"] == 200
    assert summary["min"] == 100 and summary["max"] == 300
    # 300 belongs to the next class up; the boundaries are half-open.
    assert summary["size_classes"]["150-300"] == 2
    assert summary["size_classes"]["300-600"] == 1


def test_distribution_statistics_is_none_when_nothing_was_measured():
    """Single-end runs measure no fragment length; say so rather than zero."""
    from epidex.core import distribution_statistics

    assert distribution_statistics({}) is None
    assert distribution_statistics({150: 0}) is None


def test_digest_fragment_lengths_spans_every_motif_at_once(tmp_path: Path):
    """A fragment ends at the next site, whichever enzyme made it."""
    from epidex.cut_sites import build_cache, digest_fragment_lengths

    # TGCA centres at 2, AGCT centres at 2: sites at 102, 202 and 302 below.
    fasta = tmp_path / "g.fa"
    fasta.write_text(">chr1\n" + "G" * 100 + "TGCA" + "G" * 96 + "AGCT" + "G" * 96 + "TGCA" + "\n")
    pysam.faidx(str(fasta))
    build_cache(str(fasta), ["TGCA", "AGCT"], str(tmp_path / "cache"))

    histogram = digest_fragment_lengths(str(tmp_path / "cache"))
    # Two gaps of 100 between three sites -- and crucially they are gaps
    # between *different* motifs, which a per-motif digest would never see.
    assert histogram == {100: 2}


# ----------------------------------------------------- adapter clip parsing --

def test_adapter_clip_length_accepts_one_number_or_one_per_mate(tmp_path: Path):
    from epidex.tagger import parse_adapter_clip

    path = tmp_path / "adapter_config.txt"
    path.write_text(CONFIG_TEXT)
    config = AdapterConfig.from_file(path)

    # Nothing given: derive per read, which no single pair of numbers can do.
    assert parse_adapter_clip(None, config) is None
    assert parse_adapter_clip("12", config) == {"R1": 12, "R2": 12}
    split = parse_adapter_clip("R2=93", config)
    assert split["R2"] == 93 and split["R1"] == config.adapter_prefix_length("R1")
    assert parse_adapter_clip("R1=10,R2=93", config) == {"R1": 10, "R2": 93}


def test_adapter_clip_length_rejects_nonsense(tmp_path: Path):
    from epidex.tagger import parse_adapter_clip

    path = tmp_path / "adapter_config.txt"
    path.write_text(CONFIG_TEXT)
    config = AdapterConfig.from_file(path)
    for bad in ("R3=10", "R1=wide", "wide"):
        with pytest.raises(ValueError):
            parse_adapter_clip(bad, config)


# ----------------------------------------------------- merged part statistics --

def test_merge_stats_adds_counts_and_keeps_agreed_values():
    from epidex.merge_stats import merge

    total = merge([
        {"usable_total": 10, "nested": {"hg38": 1, "mm10": 2}, "kit": "ChromaPlex"},
        {"usable_total": 5, "nested": {"hg38": 3, "undetermined": 4}, "kit": "ChromaPlex"},
    ])
    assert total == {
        "usable_total": 15,
        "nested": {"hg38": 4, "mm10": 2, "undetermined": 4},
        "kit": "ChromaPlex",
    }


def test_merge_stats_refuses_to_pick_between_disagreeing_values():
    """Two parts disagreeing on something that is not a count means they were
    not produced by the same configuration; summing would hide that."""
    from epidex.merge_stats import merge

    with pytest.raises(ValueError, match="disagree"):
        merge([{"kit": "ChromaPlex"}, {"kit": "bulkMAbID"}])


# ------------------------------------------- per-read adapter prefix -------

VARIABLE_LENGTH_CONFIG = textwrap.dedent("""\
    #@meta is_single_cell = 1
    READ1 = DPM
    READ2 = TAG3|SPACER|TAG1|SPACER|DPM
    SPACER = 7
    LAXITY = 2
    #@MAbID TRIM_N_DPM_SUFFIX_BASES = 2
    DPM\tDPM1\tAAAACCCC\t1
    TAG3\tYshort\tTTTTT\t1
    TAG3\tYlong\tTTTTTTTT\t1
    TAG1\tODD1\tGGGGG\t1
    """)


def _variable_config(tmp_path: Path) -> AdapterConfig:
    path = tmp_path / "variable_config.txt"
    path.write_text(VARIABLE_LENGTH_CONFIG)
    return AdapterConfig.from_file(path)


def test_adapter_prefix_measures_the_barcodes_the_read_actually_carries(tmp_path: Path):
    """A stack is only one length if every barcode in it is.

    The shipped kits have four TAG3 lengths, so a single
    number is right for one combination and wrong by up to 4 bases for the
    rest -- which is exactly the window oD is judged against.
    """
    from epidex.tagger import fragment_from_barcode

    config = _variable_config(tmp_path)
    # TAG3 8 + spacer 7 + TAG1 5 + spacer 7 + DPM 8 + suffix 2 = 37
    assert config.adapter_prefix_length("R2") == 37

    short = fragment_from_barcode(TAG_DELIMITER.join(["AAAACCCC", "Yshort", "ODD1", "AAAACCCC"]), config)
    long = fragment_from_barcode(TAG_DELIMITER.join(["AAAACCCC", "Ylong", "ODD1", "AAAACCCC"]), config)
    # Barcodes are stored by name, and the short TAG3 is three bases shorter.
    assert config.adapter_prefix_length("R2", long.slots) == 37
    assert config.adapter_prefix_length("R2", short.slots) == 34
    # R1 carries only the DPM, which is one length, so nothing moves there.
    assert config.adapter_prefix_length("R1", short.slots) == 10


def test_adapter_prefix_falls_back_to_the_longest_tag_when_a_slot_is_unresolved(tmp_path: Path):
    """An unknown barcode still occupied its space on the read."""
    from epidex.tagger import fragment_from_barcode

    config = _variable_config(tmp_path)
    unresolved = fragment_from_barcode(
        TAG_DELIMITER.join(["AAAACCCC", TAG_MISSING_VALUE, "ODD1", "AAAACCCC"]), config)
    assert config.adapter_prefix_length("R2", unresolved.slots) == 37


# --------------------------------------------- standard chromosome selection --

def _standard_chromosomes(names: list[str]) -> list[str]:
    """The awk selector from CHROMOSOME_SET, as Python.

    Kept in step with modules/prepare_genome/main.nf by hand, because the awk
    runs inside a container and the rule it encodes -- what counts as a real
    chromosome -- is worth a test of its own.
    """
    import re

    kept = []
    for name in names:
        core = re.sub(r"^chr", "", name)
        if re.fullmatch(r"[0-9]+(p|q)?", core) or re.fullmatch(r"(X|Y|Z|W|M|MT)(p|q)?", core):
            kept.append(name)
    return kept


def test_standard_chromosomes_accepts_both_naming_styles():
    """Ensembl calls them 1..19,MT; UCSC calls them chr1..chr19,chrM."""
    assert _standard_chromosomes(["1", "19", "X", "MT"]) == ["1", "19", "X", "MT"]
    assert _standard_chromosomes(["chr1", "chr19", "chrX", "chrM"]) == [
        "chr1", "chr19", "chrX", "chrM"]


def test_standard_chromosomes_accepts_chromosome_arms():
    """Axolotl assembles the arms separately: chr1p, chr1q ... chr14q.

    Without this the standard mode selected nothing on that reference and the
    run stopped -- for a naming convention, not a mistake.
    """
    arms = ["chr1p", "chr1q", "chr10p", "chr14q"]
    assert _standard_chromosomes(arms) == arms


def test_standard_chromosomes_still_drops_scaffolds():
    """The point of the filter: 27k unplaced contigs would break bamCoverage."""
    assert _standard_chromosomes(
        ["chr1", "KI270728.1", "GL000225.1", "chrUn_random", "scaffold_12"]
    ) == ["chr1"]


# ------------------------------------------------ windowed cut-site scan --

def _brute_force_sites(fasta: Path, motif: str) -> dict:
    """Independent answer: one regex over each whole contig."""
    import re

    found = {}
    with pysam.FastaFile(str(fasta)) as handle:
        for name in handle.references:
            sequence = handle.fetch(name).upper()
            hits = [m.start() + len(motif) // 2
                    for m in re.finditer(motif, sequence)]
            found[name] = hits
    return found


def test_windowed_scan_finds_motifs_across_window_boundaries(tmp_path: Path, monkeypatch):
    """A motif lying across a window edge must be found exactly once.

    The windows overlap by len(motif)-1 so the match is visible, and a match
    beginning inside the overlap is left to the next window. Get either half
    wrong and sites are silently dropped or doubled -- which would move cut
    sites, not crash.
    """
    from epidex import cut_sites

    # A motif every 10 bases, so whatever the window size some land on a seam.
    fasta = tmp_path / "g.fa"
    fasta.write_text(">c1\n" + ("TGCA" + "GGGGGG") * 400 + "\n")
    pysam.faidx(str(fasta))

    expected = _brute_force_sites(fasta, "TGCA")["c1"]
    assert len(expected) == 400

    for window in (7, 10, 11, 13, 100, 997):
        monkeypatch.setattr(cut_sites, "SCAN_WINDOW", window)
        got = cut_sites.scan_motif(str(fasta), "TGCA")["c1"].tolist()
        assert got == expected, f"window {window}: {len(got)} sites, want {len(expected)}"


def test_windowed_scan_handles_a_motif_on_the_exact_seam(tmp_path: Path, monkeypatch):
    """The boundary case: the motif starts one base before the window ends."""
    from epidex import cut_sites

    fasta = tmp_path / "g.fa"
    # TGCA begins at base 9; with SCAN_WINDOW=10 it straddles the first seam.
    fasta.write_text(">c1\n" + "A" * 9 + "TGCA" + "A" * 27 + "\n")
    pysam.faidx(str(fasta))
    monkeypatch.setattr(cut_sites, "SCAN_WINDOW", 10)
    assert cut_sites.scan_motif(str(fasta), "TGCA")["c1"].tolist() == [9 + 2]


def test_windowed_scan_is_case_insensitive(tmp_path: Path, monkeypatch):
    """Soft-masked references are half lowercase and carry real sites."""
    from epidex import cut_sites

    fasta = tmp_path / "g.fa"
    fasta.write_text(">c1\n" + "aaaatgcaAAAAAGCTaaaa" + "\n")
    pysam.faidx(str(fasta))
    monkeypatch.setattr(cut_sites, "SCAN_WINDOW", 6)
    assert cut_sites.scan_motif(str(fasta), "TGCA")["c1"].tolist() == [4 + 2]
    assert cut_sites.scan_motif(str(fasta), "AGCT")["c1"].tolist() == [12 + 2]


# ------------------------------------------------ paired cut-site gate --

def _mate(is_read1, *, passed=True, reason="no_motif_nearby", unmapped=False,
          counted=None, length=300):
    """One primary mate as the chunk tagger leaves it."""
    header = pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": 1_000_000}]})
    read = pysam.AlignedSegment(header)
    read.query_name = "pair"
    read.is_paired = True
    read.is_read1, read.is_read2 = is_read1, not is_read1
    read.is_unmapped = unmapped
    if not unmapped:
        read.reference_id, read.reference_start, read.cigarstring = 0, 1000, "50M"
    read.query_sequence = "A" * 50
    read.set_tag("fL", length, value_type="i")
    if passed:
        read.set_tag("RZ", "AGCT", value_type="Z")
        read.set_tag("oD", 0, value_type="i")
        read.set_tag("DS", 1000, value_type="i")
        read.set_tag("cM", int(is_read1 if counted is None else counted), value_type="i")
    else:
        read.is_qcfail = True
        read.set_tag("RR", reason, value_type="Z")
    return read


def test_a_mate_without_a_cut_site_fails_its_partner():
    """Both ends were cut, so both must sit on a site -- whichever one missed."""
    from collections import Counter
    from epidex.cut_sites import has_cut_site
    from epidex.tagger import dedup_position, veto_unsupported_mate, MATE_NO_MOTIF
    for failing_r1 in (False, True):
        r1 = _mate(True, passed=failing_r1 is False)
        r2 = _mate(False, passed=failing_r1 is True)
        lengths = Counter({300: 1})
        assert veto_unsupported_mate([r1, r2], lengths)
        vetoed = r1 if not failing_r1 else r2
        assert vetoed.is_qcfail and vetoed.get_tag("RR") == MATE_NO_MOTIF
        assert not has_cut_site(vetoed) and not vetoed.has_tag("cM")
        # It keeps the site it did find, but duplicate ranking skips it: a
        # qcfailed record there could knock out a passing copy.
        assert vetoed.get_tag("DS") == 1000 and vetoed.get_tag("RZ") == "AGCT"
        assert dedup_position(vetoed) is None
        # The fragment was counted in the length histogram through R1; only
        # when R1 is the one vetoed does that count come back out.
        assert lengths == (Counter() if not failing_r1 else Counter({300: 1}))


def test_an_untested_mate_does_not_veto():
    """Unaligned, or failed before the cut-site test: says nothing about the digest."""
    from collections import Counter
    from epidex.tagger import veto_unsupported_mate
    for r2 in (_mate(False, passed=False, reason="low_mapq"),
               _mate(False, passed=False, reason="barcode_incomplete"),
               _mate(False, passed=False, unmapped=True)):
        r1 = _mate(True)
        assert not veto_unsupported_mate([r1, r2], Counter())
        assert not r1.is_qcfail and r1.has_tag("DS")


def test_a_pair_that_both_pass_is_untouched():
    from collections import Counter
    from epidex.tagger import veto_unsupported_mate
    r1, r2 = _mate(True), _mate(False)
    assert not veto_unsupported_mate([r1, r2], Counter())
    assert not r1.is_qcfail and not r2.is_qcfail


# ----------------------------------------------------------- trans pairs --

def test_trans_pairs_are_excluded_unless_asked_for():
    """Two religated fragments: DPM2 would be counted at R1's locus."""
    read = make_tagged_read("H3K4me3_H3K4me3")
    read.set_tag("mT", "trans", value_type="Z")
    assert outputs_for(read, "lib", {"all"}, 0, count_trans=False) == {}
    assert rejection_reason(read, 0, count_trans=False) == "trans_pair"
    assert outputs_for(read, "lib", {"all"}, 0, count_trans=True) == {
        "lib__sampleA__H3K4me3__all.bam": 2}
    cis = make_tagged_read("H3K4me3_H3K4me3")
    cis.set_tag("mT", "cis", value_type="Z")
    assert outputs_for(cis, "lib", {"all"}, 0, count_trans=False)


# --------------------------------------------------------- allow_one_dpm --

def test_allow_one_dpm_does_not_reject_a_layout_without_dpms(tmp_path: Path):
    """cDNA has no DPM slot. A run-wide flag must not fail it for lacking one."""
    from epidex.config import AdapterConfig
    path = tmp_path / "cdna.txt"
    path.write_text("READ2 = TAG3|TAG2|TAG1\nSPACER = 7\n"
                    "TAG3\ty1\tACGTACGTA\t1\nTAG2\te1\tCCGGTTAAC\t1\nTAG1\to1\tTTACCGGAT\t1\n")
    config = AdapterConfig.from_file(path)
    config.allow_one_dpm = True
    slots = {slot: {"TAG3": "y1", "TAG2": "e1", "TAG1": "o1"}[slot[1]]
             for slot in config.indexed_layout}
    assert config.fragment_from_slots(slots).is_valid


def test_data_dir_names_one_library(tmp_path: Path):
    """--input is one library's FASTQ directory, so it cannot serve several
    workbooks -- each of those finds its FASTQs beside itself."""
    from epidex.samplesheet import convert
    library = tmp_path / "tags"
    library.mkdir()
    (library / "gdna_tags.csv").write_text("CATEGORY,NAME,SEQUENCE,NUM_MISMATCHES,WELL\n")
    (tmp_path / "data" / "gDNA").mkdir(parents=True)
    with pytest.raises(ValueError, match="names one library"):
        convert([str(tmp_path / "a.xlsx"), str(tmp_path / "b.xlsx")], tmp_path / "s.csv",
                tag_library_dir=library, data_dir=tmp_path / "data")


def test_data_dir_must_hold_the_fastq_directories(tmp_path: Path):
    """Pointing --input at the FASTQs themselves, or anywhere without a gDNA/
    or cDNA/ directory, is reported as such rather than as 'no FASTQs found'."""
    from epidex.samplesheet import convert
    library = tmp_path / "tags"
    library.mkdir()
    (library / "gdna_tags.csv").write_text("CATEGORY,NAME,SEQUENCE,NUM_MISMATCHES,WELL\n")
    (tmp_path / "data").mkdir()
    with pytest.raises(ValueError, match="--input is the directory that holds them"):
        convert([str(tmp_path / "a.xlsx")], tmp_path / "s.csv",
                tag_library_dir=library, data_dir=tmp_path / "data")



def _empty_pairs(directory: Path, stems: list[str]) -> None:
    directory.mkdir(parents=True)
    for stem in stems:
        for mate in ("R1", "R2"):
            (directory / stem.replace("{mate}", mate)).write_bytes(b"")


def test_lanes_of_a_single_cell_library_are_one_library(tmp_path: Path):
    """Two FASTQ pairs of one plate (two lanes, or a re-sequencing) hold the
    same cells: one library, one row per pair, the lane telling them apart.
    As two libraries their split BAMs collided by name and each cell was
    counted twice, under two barcodes."""
    import csv
    from epidex.samplesheet import convert
    data = tmp_path / "data"
    _empty_pairs(data / "gDNA", ["EXP001_S1_L001_{mate}_001.fastq.gz",
                                 "EXP001_S1_L002_{mate}_001.fastq.gz"])
    out = tmp_path / "samplesheet.csv"
    rows = convert([str(TEMPLATES_DIR / "examples" / "ChromaPlex_one-genome_EXP001.xlsx")], out,
                   config_dir=tmp_path / "configs", tag_library_dir=TAGS, data_dir=data)
    assert [(r["sample"], r["lane"]) for r in rows] == [("EXP001", "1"), ("EXP001", "2")]
    assert len({r["adapterConfig"] for r in rows}) == 1
    assert [Path(r["R1"]).name for r in rows] == ["EXP001_S1_L001_R1_001.fastq.gz",
                                                  "EXP001_S1_L002_R1_001.fastq.gz"]
    with open(out) as handle:
        assert [r["lane"] for r in csv.DictReader(handle)] == ["1", "2"]


def test_lanes_of_a_bulk_sample_are_one_library(tmp_path: Path):
    """A sample matched by two lanes of one run is one library. (The example's
    patterns name lane L001, so they are widened here: a pattern that names a
    lane picks that lane only.)"""
    from epidex.samplesheet import _side_by_side_rows, find_fastq_pair, read_workbook
    gdna = tmp_path / "gDNA"
    _empty_pairs(gdna, ["BULK001_mESC-7x1ug_S1_L001_{mate}_001.fastq.gz",
                        "BULK001_mESC-7x1ug_S1_L002_{mate}_001.fastq.gz",
                        "BULK001_mESC-7x3ug_S2_L001_{mate}_001.fastq.gz",
                        "BULK001_K562-7x1ug_S3_L001_{mate}_001.fastq.gz",
                        "BULK001_K562-7x3ug_S4_L001_{mate}_001.fastq.gz"])
    workbook = read_workbook(TEMPLATES_DIR / "examples" / "bulk_ChromaPlex_BULK001.xlsx", TAGS)
    for sample in workbook.samples:
        sample.fastq = sample.fastq.replace("_L001", "_")
    rows = _side_by_side_rows(workbook, "gDNA", gdna, find_fastq_pair(gdna),
                              tmp_path / "configs", dry_run=False)
    by_sample = {}
    for row in rows:
        by_sample.setdefault(row["sample"], []).append(row)
    assert sorted(by_sample) == ["K562-7x1ug", "K562-7x3ug", "mESC-7x1ug", "mESC-7x3ug"]
    assert [r["lane"] for r in by_sample["mESC-7x1ug"]] == ["L001", "L002"]
    assert by_sample["K562-7x1ug"][0]["lane"] == ""
    assert len({r["adapterConfig"] for r in by_sample["mESC-7x1ug"]}) == 1


def test_pairs_of_separate_runs_are_refused_not_merged(tmp_path: Path):
    """Only lanes of one run are one library. Pairs from another run (another
    flowcell or sample number) or another library in the folder stop the run
    with the way out -- concatenate first -- rather than being merged."""
    from epidex.samplesheet import check_lanes, convert
    lanes = [(Path(f"X_FC1_S1_L00{n}_R1_001.fastq.gz"), Path(f"X_FC1_S1_L00{n}_R2_001.fastq.gz"))
             for n in (1, 2)]
    check_lanes("x", lanes)
    for other in ("X_FC2_S1_L001_R1_001.fastq.gz",      # another run
                  "X_FC1_S1_L001_R1_002.fastq.gz",      # a chunk, not a lane
                  "Undetermined_S0_L003_R1_001.fastq.gz"):
        with pytest.raises(ValueError, match="differ in more than the lane number"):
            check_lanes("x", lanes[:1] + [(Path(other), Path(other.replace("_R1", "_R2")))])

    data = tmp_path / "data"
    _empty_pairs(data / "gDNA", ["EXP001_FC1_S1_L001_{mate}_001.fastq.gz",
                                 "EXP001_FC2_S1_L001_{mate}_001.fastq.gz"])
    with pytest.raises(ValueError, match="concatenate them first"):
        convert([str(TEMPLATES_DIR / "examples" / "ChromaPlex_one-genome_EXP001.xlsx")],
                tmp_path / "s.csv", config_dir=tmp_path / "c", tag_library_dir=TAGS, data_dir=data)


def test_a_bulk_sample_named_by_two_runs_is_refused(tmp_path: Path):
    from epidex.samplesheet import convert
    data = tmp_path / "data"
    _empty_pairs(data / "gDNA", ["BULK001_mESC-7x1ug_S1_L001_{mate}_001.fastq.gz",
                                 "BULK001_mESC-7x1ug_S1_L001_{mate}_001_rerun.fastq.gz",
                                 "BULK001_mESC-7x3ug_S2_L001_{mate}_001.fastq.gz",
                                 "BULK001_K562-7x1ug_S3_L001_{mate}_001.fastq.gz",
                                 "BULK001_K562-7x3ug_S4_L001_{mate}_001.fastq.gz"])
    with pytest.raises(ValueError, match="differ in more than the lane number|different files"):
        convert([str(TEMPLATES_DIR / "examples" / "bulk_ChromaPlex_BULK001.xlsx")],
                tmp_path / "s.csv", config_dir=tmp_path / "c", tag_library_dir=TAGS, data_dir=data)


# ------------------------------------------ chromosome set, split outputs --

def _split_input(path: Path) -> str:
    """Three contigs, the scaffold between the two chromosomes so that
    dropping it renumbers chr2."""
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": "chr1", "LN": 10_000}, {"SN": "chrUn_KI270302v1", "LN": 10_000},
                     {"SN": "chr2", "LN": 10_000}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for index, (contig, mate) in enumerate(((0, 1), (1, 1), (2, 2))):
            read = pysam.AlignedSegment(out.header)
            read.query_name = f"r{index}"
            read.reference_id = contig
            read.reference_start = 100
            read.cigarstring = "50M"
            read.mapping_quality = 60
            read.query_sequence = "A" * 50
            read.query_qualities = [30] * 50
            read.is_paired = True
            read.is_read1 = True
            read.next_reference_id = mate
            read.next_reference_start = 300
            read.template_length = 250
            for tag, value in (("ep", "H3K4me3_H3K4me3"), ("sm", "s"), ("OK", 1), ("cM", 1)):
                read.set_tag(tag, value, value_type="i" if isinstance(value, int) else "Z")
            out.write(read)
    pysam.index(str(path))
    return str(path)


def test_split_keeps_only_the_chromosome_set(tmp_path: Path):
    """A split BAM holds the selected contigs only, and says so in its header;
    a mate on a dropped contig is written as unplaced rather than pointing at
    a contig the header no longer lists."""
    from epidex.split_epitope import OFF_CHROMOSOME_SET, split_bam
    bam = _split_input(tmp_path / "in.bam")
    stats = split_bam(bam, tmp_path / "out", "x", {"all"},
                      keep_contigs=frozenset({"chr1", "chr2"}))

    assert stats[f"rejected>s>H3K4me3_H3K4me3>{OFF_CHROMOSOME_SET}"] == 1
    with pysam.AlignmentFile(str(tmp_path / "out" / "x__s__H3K4me3__all.bam")) as split:
        assert split.references == ("chr1", "chr2")
        records = [(r.query_name.split("__")[0], r.reference_name, r.next_reference_id)
                   for r in split]
    # Homotone under 'all': each fragment twice.
    assert records == [("r0", "chr1", -1), ("r0", "chr1", -1),
                       ("r2", "chr2", 1), ("r2", "chr2", 1)]


def test_split_without_a_chromosome_set_keeps_every_contig(tmp_path: Path):
    from epidex.split_epitope import split_bam
    bam = _split_input(tmp_path / "in.bam")
    split_bam(bam, tmp_path / "out", "x", {"all"})
    with pysam.AlignmentFile(str(tmp_path / "out" / "x__s__H3K4me3__all.bam")) as split:
        assert len(split.references) == 3
        assert sum(1 for _ in split) == 6


def test_per_sample_h5ads_split_the_stacked_matrix(tmp_path: Path):
    """split_outputs: one h5ad per sample, each the stacked matrix's rows of
    that sample, with its obs and uns intact."""
    import anndata
    from epidex.counting import write_per_sample
    sizes = tmp_path / "sizes.txt"
    sizes.write_text("chr1\t1000\n")
    bams = [write_tagged_bam(tmp_path / f"x__{sample}__H3K4me3__all.bam", [
                (100, {"DS": 150, **cell_tags(cell), "OK": 1, "cM": 1}) for cell in cells])
            for sample, cells in (("A", ["A|c1", "A|c2"]), ("B", ["B|c1"]))]
    adata, _stats = build_anndata(bams, sizes, bin_size=100,
                                  uns_fields={"epitope": "H3K4me3"}, cells_keep={"A|c1"})
    written = write_per_sample(adata, str(tmp_path / "x__{sample}__H3K4me3__all.h5ad"))

    assert [Path(p).name for p in written] == ["x__A__H3K4me3__all.h5ad", "x__B__H3K4me3__all.h5ad"]
    first = anndata.read_h5ad(written[0])
    assert list(first.obs_names) == ["A|c1", "A|c2"]
    assert list(first.obs["is_cell"]) == [True, False]
    assert first.uns["epitope"] == "H3K4me3"
    assert (first.X.toarray() == adata[:2].X.toarray()).all()
    with pytest.raises(ValueError, match="placeholder"):
        write_per_sample(adata, str(tmp_path / "x.h5ad"))


def test_fragments_from_several_bams_are_one_sorted_file(tmp_path: Path):
    """split_outputs off: an epitope's samples share one fragment file, sorted
    as a whole rather than one sample after another."""
    from epidex.fragments import write_fragments

    def pair(path, start, cell):
        header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 100_000}]}
        with pysam.AlignmentFile(str(path), "wb", header=header) as out:
            read = pysam.AlignedSegment(out.header)
            read.query_name = "r"
            read.reference_id = 0
            read.reference_start = start
            read.cigarstring = "50M"
            read.mapping_quality = 60
            read.query_sequence = "A" * 50
            read.query_qualities = [30] * 50
            for tag, value in (("fL", 200), ("CB", cell), ("OK", 1), ("cM", 1)):
                read.set_tag(tag, value, value_type="i" if isinstance(value, int) else "Z")
            out.write(read)
        return str(path)

    bams = [pair(tmp_path / "a.bam", 500, "A|c1"), pair(tmp_path / "b.bam", 100, "B|c1")]
    out = tmp_path / "x.fragments.tsv.gz"
    stats = write_fragments(bams, out)
    with gzip.open(out, "rt") as handle:
        rows = [line.split("\t")[:4] for line in handle]
    assert rows == [["chr1", "100", "300", "B|c1"], ["chr1", "500", "700", "A|c1"]]
    assert stats["fragments"] == 2 and stats["reads"] == 2


def _one_fragment_bam(path: Path, start: int, length: int = 1 << 30) -> str:
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": length}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        read = pysam.AlignedSegment(out.header)
        read.query_name, read.reference_id, read.reference_start = "r", 0, start
        read.cigarstring, read.mapping_quality = "50M", 60
        read.query_sequence, read.query_qualities = "A" * 50, [30] * 50
        for tag, value in (("fL", 200), ("CB", "A|c1"), ("OK", 1), ("cM", 1)):
            read.set_tag(tag, value, value_type="i" if isinstance(value, int) else "Z")
        out.write(read)
    return str(path)


def test_fragment_index_is_csi_by_default_and_tbi_on_request(tmp_path: Path):
    from epidex.fragments import write_fragments
    bam = _one_fragment_bam(tmp_path / "a.bam", 1000)
    out = tmp_path / "x.fragments.tsv.gz"
    write_fragments(bam, out)
    assert sorted(p.name for p in tmp_path.glob("x.fragments.tsv.gz.*")) == ["x.fragments.tsv.gz.csi"]
    write_fragments(bam, out, index="tbi")       # a rerun leaves one index, not two
    assert sorted(p.name for p in tmp_path.glob("x.fragments.tsv.gz.*")) == ["x.fragments.tsv.gz.tbi"]
    with pysam.TabixFile(str(out), index=str(out) + ".tbi") as tbx:
        assert len(list(tbx.fetch("chr1", 900, 1100))) == 1
    with pytest.raises(ValueError, match="csi, tbi"):
        write_fragments(bam, out, index="bai")


def test_tbi_becomes_csi_past_what_tbi_can_hold(tmp_path: Path, capsys):
    """An axolotl chromosome: a position past 2^29 cannot go in a TBI index."""
    from epidex.fragments import TBI_MAX_END, write_fragments
    bam = _one_fragment_bam(tmp_path / "a.bam", TBI_MAX_END + 1000)
    out = tmp_path / "x.fragments.tsv.gz"
    write_fragments(bam, out, index="tbi")
    assert sorted(p.name for p in tmp_path.glob("x.fragments.tsv.gz.*")) == ["x.fragments.tsv.gz.csi"]
    assert "writing a CSI index instead" in capsys.readouterr().err
    with pysam.TabixFile(str(out), index=str(out) + ".csi") as tbx:
        assert len(list(tbx.fetch("chr1", TBI_MAX_END, TBI_MAX_END + 2000))) == 1


def test_per_sample_and_epitope_looms(tmp_path: Path):
    """split_outputs: one loom per sample AND epitope, a single layer each."""
    from epidex.merged_loom import _epitope_loom, build_per_sample
    h5ads = [
        tile_h5ad(tmp_path, "a4", "H3K4me3", ["A|c1"], sample="A"),
        tile_h5ad(tmp_path, "a27", "H3K27me3", ["A|c1"], sample="A"),
        tile_h5ad(tmp_path, "b4", "H3K4me3", ["B|c1"], sample="B"),
    ]
    stats = build_per_sample(h5ads, str(tmp_path / "x__{sample}__{epitope}__all"), "epi.loom",
                             _epitope_loom, per_epitope=True)
    assert sorted(stats) == ["x__A__H3K27me3__all.epi.loom", "x__A__H3K4me3__all.epi.loom",
                             "x__B__H3K4me3__all.epi.loom"]
    assert list(read_loom(str(tmp_path / "x__A__H3K27me3__all.epi.loom"))["layers"]) == ["H3K27me3"]


# ------------------------------------------------ measured adapter offset --

def _clipped_reads(tmp_path: Path, clip: int):
    """Unpaired R1 reads whose 5' soft clip is `clip` bases, each starting
    exactly on a cut site -- so any clip beyond the layout's 10 (DPM 8 +
    suffix 2) is adapter the layout does not describe."""
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": "chr1", "LN": 2_000}, {"SN": "chr2", "LN": 2_000}]}
    path = tmp_path / f"clip{clip}.bam"
    barcode = TAG_DELIMITER.join(["AAAACCCC", "TTTTT", "CCCCC", "GGGGG"])
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for contig_id in (0, 1):
            for block in range(6):
                read = pysam.AlignedSegment(out.header)
                read.query_name = f"r{contig_id}_{block}"
                read.reference_id = contig_id
                read.reference_start = block * 200 + 98
                read.cigarstring = f"{clip}S50M"
                read.query_sequence = "A" * (clip + 50)
                read.query_qualities = [30] * (clip + 50)
                read.mapping_quality = 60
                for tag, value in (("BC", barcode), ("OK", 1), ("dt", "gDNA"), ("LB", "lib")):
                    read.set_tag(tag, value, value_type="i" if isinstance(value, int) else "Z")
                out.write(read)
    return str(path)


def test_measured_offset_is_the_adapter_the_layout_misses(tmp_path: Path):
    """Four extra adapter bases put every read 4 off its cut site; the
    measurement finds the 4, and tagging with it puts them back on."""
    from epidex.tagger import measure_clip_offsets, tag_chunk, tag_options

    fasta = _tagging_reference(tmp_path)
    config_path = tmp_path / "adapter_config.txt"
    config_path.write_text(CONFIG_TEXT)
    config = AdapterConfig.from_file(config_path)
    bam = _clipped_reads(tmp_path, clip=14)

    options = tag_options(config, str(fasta), read_mode="r1", deduplicate=False)
    mates = measure_clip_offsets(bam, options, min_reads=5)
    assert set(mates) == {"R1"}
    assert mates["R1"]["offset"] == 4 and mates["R1"]["measured"]
    assert mates["R1"]["reads_at_offset"] == 12

    for offset, expected in ((None, 4), ({"R1": 4}, 0)):
        tagged = tmp_path / f"tagged_{expected}.bam"
        tag_chunk(bam, str(tagged),
                  tag_options(config, str(fasta), read_mode="r1", deduplicate=False,
                              upstream=10, downstream=10, clip_offset=offset))
        with pysam.AlignmentFile(str(tagged), check_sq=False) as handle:
            assert {read.get_tag("oD") for read in handle} == {expected}


def test_offset_needs_evidence_before_it_moves(tmp_path: Path):
    """Too few reads at the mode: the layout's answer stands."""
    from epidex.tagger import measure_clip_offsets, tag_options

    fasta = _tagging_reference(tmp_path)
    config_path = tmp_path / "adapter_config.txt"
    config_path.write_text(CONFIG_TEXT)
    config = AdapterConfig.from_file(config_path)
    mates = measure_clip_offsets(_clipped_reads(tmp_path, clip=14),
                                 tag_options(config, str(fasta), read_mode="r1"))
    assert mates["R1"]["offset"] == 0 and not mates["R1"]["measured"]


def test_clip_offsets_round_trip_through_yaml(tmp_path: Path):
    import yaml
    from epidex.tagger import read_clip_offsets
    path = tmp_path / "clip.yaml"
    path.write_text(yaml.safe_dump({"mates": {"R1": {"offset": 0}, "R2": {"offset": 4}}}))
    assert read_clip_offsets(str(path)) == {"R1": 0, "R2": 4}
    assert read_clip_offsets(None) is None


# ------------------------------------------- side-by-side samples (dev) ----

SIDE_BY_SIDE_ROWS = [
    ("ChromaPlex sample configuration", None, None, None),
    ("Kit", "bulkMAbID_dev", "Kit configuration", None),
    ("Experiment", "BULK003", "Name of the experiment", None),
    (None, "Sample(s)", None, None),
    ("DPM tag(s)", "H3K27me3-2nd", "7x1µg", "unused"),
    ("DPM6F1, DPM6B12, DPM6D8", "H3K27me3-2nd", None, None),
    ("DPM6D8", None, "H3K27me3", None),
    ("DPM6C4", None, "H3K4me3", None),
    (None, None, None, None),
    ("Genome(s)", "mm10", "hg38", "mm10"),
]


def test_side_by_side_samples_each_get_their_own_dpms_and_genome():
    """One DPM can mean different antibodies in different samples, several
    DPMs can share one, and a blank cell leaves a DPM out of that sample."""
    from epidex.samplesheet import read_configuration_sheet
    settings, blocks = read_configuration_sheet(FakeSheet(SIDE_BY_SIDE_ROWS))
    assert settings["Kit"] == "bulkMAbID_dev"
    samples = {sample.name: sample for sample in blocks["samples"]}
    assert list(samples) == ["H3K27me3-2nd", "7x1µg", "unused"]
    assert samples["H3K27me3-2nd"].dpm_to_target == {
        "DPM6F1": "H3K27me3-2nd", "DPM6B12": "H3K27me3-2nd", "DPM6D8": "H3K27me3-2nd"}
    assert samples["7x1µg"].dpm_to_target == {"DPM6D8": "H3K27me3", "DPM6C4": "H3K4me3"}
    assert samples["unused"].dpm_to_target == {}
    assert [samples[n].genome for n in samples] == ["mm10", "hg38", "mm10"]


def test_a_dpm_reports_one_target_per_sample():
    from epidex.samplesheet import read_configuration_sheet
    rows = SIDE_BY_SIDE_ROWS[:6] + [("DPM6F1", "H3K4me3", None, None)]
    with pytest.raises(ValueError, match="one target per sample"):
        read_configuration_sheet(FakeSheet(rows))


@pytest.mark.parametrize("name, sample, lane", [
    ("BULK003_7x1µg_S77_L007_R1_001.fastq.gz", "7x1µg", "L007"),
    ("BULK003_H3K27me3-2nd_S73_L007_R1_001.fastq.gz", "H3K27me3-2nd", "L007"),
    ("BULK003_rabbit-2nd_R1.fastq.gz", "rabbit-2nd", ""),
])
def test_sample_name_comes_from_the_r1_file_name(name, sample, lane):
    from epidex.samplesheet import sample_from_fastq
    assert sample_from_fastq(Path(name), "BULK003") == (sample, lane)


def test_side_by_side_fastqs_are_matched_to_their_columns(tmp_path: Path):
    """Each FASTQ pair finds its column by name -- the micro sign in the
    workbook and a 'u' in a file name are the same sample -- and a pair no
    column claims is an error rather than a library with no antibodies."""
    from epidex.samplesheet import (
        SampleColumn, Workbook, find_fastq_pair, match_samples)
    workbook = Workbook(path=tmp_path / "w.xlsx", summary={"Experiment": "BULK003"},
                        samples=[SampleColumn("7x1µg"), SampleColumn("H3K27me3-2nd")])
    gdna = tmp_path / "gDNA"
    gdna.mkdir()
    for sample in ("7x1ug", "H3K27me3-2nd"):
        for mate in ("R1", "R2"):
            (gdna / f"BULK003_{sample}_S1_L007_{mate}_001.fastq.gz").write_bytes(b"")
    matched = match_samples(workbook, find_fastq_pair(gdna), gdna)
    assert sorted(sample.name for sample, *_ in matched) == ["7x1µg", "H3K27me3-2nd"]

    for mate in ("R1", "R2"):
        (gdna / f"BULK003_stray_S9_L007_{mate}_001.fastq.gz").write_bytes(b"")
    with pytest.raises(ValueError, match="no workbook sample for"):
        match_samples(workbook, find_fastq_pair(gdna), gdna)


def test_fastqs_with_a_run_id_after_the_sample_find_their_column(tmp_path: Path):
    """Some bulk runs' files carry no experiment prefix and a flowcell ID after the
    sample (H3K4me3_FC0000001_S12_L007_R1_001). The sample is the longest
    workbook column the name starts with, followed by an underscore."""
    from epidex.samplesheet import (
        SampleColumn, Workbook, find_fastq_pair, match_samples)
    workbook = Workbook(path=tmp_path / "w.xlsx", summary={"Experiment": "BULK004"},
                        samples=[SampleColumn("H3K4me1"), SampleColumn("H3K4me1_ctrl"),
                                 SampleColumn("H3K27me3-CST")])
    gdna = tmp_path / "gDNA"
    gdna.mkdir()
    for stem in ("H3K4me1_FC0000001_S14", "H3K4me1_ctrl_FC0000001_S15",
                 "H3K27me3-CST_FC0000001_S16"):
        for mate in ("R1", "R2"):
            (gdna / f"{stem}_L007_{mate}_001.fastq.gz").write_bytes(b"")
    matched = {r1.name.split("_FC")[0]: sample.name
               for sample, _lane, r1, _r2 in match_samples(workbook, find_fastq_pair(gdna), gdna)}
    assert matched == {"H3K4me1": "H3K4me1", "H3K4me1_ctrl": "H3K4me1_ctrl",
                       "H3K27me3-CST": "H3K27me3-CST"}


def test_micro_sign_becomes_u():
    from epidex.core import sanitize_name
    assert sanitize_name("7x1µg") == "7x1ug"


# ---------------------------------------------------------------- barnyard --

BARNYARD_CONFIG = CONFIG_TEXT.replace(
    "#@tagmeta TAG1\tODD1\tSAMPLE\tsampleA",
    "#@tagmeta TAG1\tODD1\tSAMPLE\tHEK+NIH\n#@tagmeta TAG1\tODD1\tGENOME\tmm10+hg38",
).replace("#@tagmeta DPM\tDPM1\tTARGET\tH3K27me3",
          "#@tagmeta DPM\tDPM1\tTARGET\tH3K27me3\n#@tagmeta DPM\tDPM2\tTARGET\tH3K4me3")


def test_route_key_and_sample_for_genome():
    from epidex.core import route_key, sample_for_genome

    assert route_key("mm10+hg38") == "hg38+mm10" == route_key("hg38+mm10")
    assert route_key("hg38") == "hg38"
    # Samples pair with the genomes in the well's own (workbook) order.
    assert sample_for_genome("HEK+NIH", "mm10+hg38", "hg38") == "NIH"
    assert sample_for_genome("HEK+NIH", "mm10+hg38", "mm10") == "HEK"
    # A xenograft is one sample on two genomes.
    assert sample_for_genome("PDX1", "hg38+mm10", "mm10") == "PDX1"
    assert sample_for_genome("HEK+NIH", "hg38", "hg38") == "HEK+NIH"


def test_split_genome_routes_a_barnyard_well_to_its_hybrid(tmp_path: Path):
    from epidex.split_genome import genome_lookup

    path = tmp_path / "c.txt"
    path.write_text(BARNYARD_CONFIG)
    assert genome_lookup(AdapterConfig.from_file(path)) == {("TAG1", "ODD1"): "hg38+mm10"}


def test_barnyard_wells_must_pair_samples_with_genomes(tmp_path: Path):
    from epidex.samplesheet import Workbook, _check_barnyard_wells, _genome_of_sample, split_multi

    assert split_multi("HEK; NIH3T3") == ["HEK", "NIH3T3"]
    assert split_multi("mESC-3+FrA+L") == ["mESC-3+FrA+L"]       # "+" is part of a name
    table = {"HEK": "hg38", "NIH": "mm10", "HEK;NIH": "hg38;mm10"}
    assert _genome_of_sample("HEK;NIH", table) == "hg38;mm10"
    assert _genome_of_sample("HEK;NIH", {"HEK": "hg38", "NIH": "mm10"}) == "hg38;mm10"

    ok = Workbook(path=tmp_path / "w.xlsx", well_to_sample={"A1": "HEK;NIH", "A2": "PDX"},
                  well_to_genome={"A1": "hg38;mm10", "A2": "hg38;mm10"})
    _check_barnyard_wells(ok)
    bad = Workbook(path=tmp_path / "w.xlsx", well_to_sample={"A1": "HEK;NIH"},
                   well_to_genome={"A1": "hg38"})
    with pytest.raises(ValueError, match="one genome per sample"):
        _check_barnyard_wells(bad)
    twice = Workbook(path=tmp_path / "w.xlsx", well_to_genome={"A1": "hg38;hg38"})
    with pytest.raises(ValueError, match="twice"):
        _check_barnyard_wells(twice)


def _hybrid_read(header, name, *, tid, pos, mapq, read1, mate_tid, mate_pos,
                 secondary=False, unmapped=False, mate_unmapped=False):
    read = pysam.AlignedSegment(header)
    read.query_name = name
    read.query_sequence = "A" * 50
    read.query_qualities = pysam.qualitystring_to_array("I" * 50)
    read.is_paired = True
    read.is_read1, read.is_read2 = read1, not read1
    read.is_unmapped = unmapped
    read.mate_is_unmapped = mate_unmapped
    read.is_secondary = secondary
    read.reference_id = tid
    read.reference_start = pos
    read.mapping_quality = 0 if unmapped else mapq
    read.cigarstring = None if unmapped else "50M"
    read.next_reference_id = mate_tid
    read.next_reference_start = mate_pos
    if not unmapped:
        read.set_tag("NM", 0)
    return read


def test_split_species_divides_a_hybrid_alignment(tmp_path: Path):
    from epidex.split_species import split

    config_path = tmp_path / "c.txt"
    config_path.write_text(BARNYARD_CONFIG)
    config = AdapterConfig.from_file(config_path)
    header = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6"}, "SQ": [
        {"SN": "hg38|chr1", "LN": 10_000}, {"SN": "hg38|chr2", "LN": 10_000},
        {"SN": "mm10|chr1", "LN": 10_000}]})
    joint = "BC:DPM1|Y1|EVEN1|ODD1;OK:1;"
    reads = []
    # a: both mates on hg38 chr2 -> hg38, sample NIH (paired with hg38 in "mm10+hg38")
    reads += [_hybrid_read(header, f"a::{joint}", tid=1, pos=100, mapq=60, read1=True, mate_tid=1, mate_pos=300),
              _hybrid_read(header, f"a::{joint}", tid=1, pos=300, mapq=60, read1=False, mate_tid=1, mate_pos=100),
              # a secondary placement on mouse: dropped
              _hybrid_read(header, f"a::{joint}", tid=2, pos=50, mapq=0, read1=True, mate_tid=1, mate_pos=300,
                           secondary=True)]
    # b: both on mm10 -> mm10, sample HEK
    reads += [_hybrid_read(header, f"b::{joint}", tid=2, pos=100, mapq=40, read1=True, mate_tid=2, mate_pos=300),
              _hybrid_read(header, f"b::{joint}", tid=2, pos=300, mapq=40, read1=False, mate_tid=2, mate_pos=100)]
    # c: a chimera, R1 confidently human, R2 weakly mouse -> hg38, R2 unaligned
    reads += [_hybrid_read(header, f"c::{joint}", tid=0, pos=500, mapq=60, read1=True, mate_tid=2, mate_pos=900),
              _hybrid_read(header, f"c::{joint}", tid=2, pos=900, mapq=3, read1=False, mate_tid=0, mate_pos=500)]
    # d: nothing aligned -> the first member, hg38
    reads += [_hybrid_read(header, f"d::{joint}", tid=-1, pos=-1, mapq=0, read1=True, mate_tid=-1, mate_pos=-1,
                           unmapped=True, mate_unmapped=True),
              _hybrid_read(header, f"d::{joint}", tid=-1, pos=-1, mapq=0, read1=False, mate_tid=-1, mate_pos=-1,
                           unmapped=True, mate_unmapped=True)]
    bam = tmp_path / "hybrid.bam"
    with pysam.AlignmentFile(str(bam), "wb", header=header) as out:
        for read in reads:
            out.write(read)

    stats, counts = split(str(bam), str(tmp_path / "chunk"), ["hg38", "mm10"], config, min_mapq=10)
    assert stats["fragments_one_genome"] == 2 and stats["fragments_cross_genome"] == 1
    assert stats["fragments_unaligned"] == 1 and stats["records_dropped_other_genome"] == 1
    assert stats["mates_made_unaligned"] == 1

    with pysam.AlignmentFile(str(tmp_path / "chunk.hg38.bam")) as human:
        assert list(human.references) == ["chr1", "chr2"]
        records = list(human)
    with pysam.AlignmentFile(str(tmp_path / "chunk.mm10.bam")) as mouse:
        assert list(mouse.references) == ["chr1"]
        mouse_records = list(mouse)
    assert {r.query_name.split("::")[0] for r in records} == {"a", "c", "d"}
    assert [r.query_name.split("::")[0] for r in mouse_records] == ["b", "b"]
    a1 = next(r for r in records if r.query_name.startswith("a::") and r.is_read1)
    assert a1.reference_name == "chr2" and a1.next_reference_name == "chr2"
    c2 = next(r for r in records if r.query_name.startswith("c::") and r.is_read2)
    assert c2.is_unmapped and c2.reference_name == "chr1" and c2.reference_start == 500
    c1 = next(r for r in records if r.query_name.startswith("c::") and r.is_read1)
    assert c1.mate_is_unmapped and not c1.has_tag("MC")

    # Counted: fragments with a confident alignment on their genome, twice per
    # fragment by epitope (DPM2 has no slot in this layout, so '.').
    by_genome = {key[3]: n for key, n in counts.items() if key[4] == "*"}
    assert by_genome == {"hg38": 2, "mm10": 1}


def test_barnyard_call_and_whitelist_filter(tmp_path: Path):
    import csv
    import gzip as _gzip

    import yaml

    from epidex import barnyard, cells

    counts = tmp_path / "counts.tsv.gz"
    rows = [("bcH", "A1", "NIH", "hg38", "*", 200), ("bcH", "A1", "HEK", "mm10", "*", 4),
            ("bcM", "A1", "HEK", "mm10", "*", 150),
            ("bcX", "A1", "NIH", "hg38", "*", 80), ("bcX", "A1", "HEK", "mm10", "*", 70),
            ("bcL", "A1", "NIH", "hg38", "*", 5), ("bcL", "A1", "HEK", "mm10", "*", 4),
            ("bcH", "A1", "NIH", "hg38", "H3K27me3", 200)]
    with _gzip.open(counts, "wt") as handle:
        handle.write("barcode\twell\tsample\tgenome\tepitope\tcount\n")
        for row in rows:
            handle.write("\t".join(map(str, row)) + "\n")
    table, epi, stats = tmp_path / "s.tsv.gz", tmp_path / "e.tsv.gz", tmp_path / "s.yaml"
    assert barnyard.main(["--counts", str(counts), "--members", "hg38+mm10", "--library", "LIB",
                          "--cells", str(table), "--epitopes", str(epi), "--statistics", str(stats),
                          "--min-fragments", "100"]) == 0
    calls = {row["barcode"]: row for row in csv.DictReader(_gzip.open(table, "rt"), delimiter="\t")}
    assert calls["bcH"]["call"] == "hg38" and calls["bcM"]["call"] == "mm10"
    assert calls["bcX"]["call"] == "mixed" and calls["bcL"]["call"] == "uncertain"
    assert calls["bcH"]["cell_id_hg38"] == "LIB|NIH|bcH" and calls["bcH"]["cell_id_mm10"] == "LIB|HEK|bcH"
    assert 0.9 < float(calls["bcH"]["confidence"]) < float(calls["bcH"]["fraction"])
    summary = yaml.safe_load(stats.read_text())["barnyard"]
    assert summary["barcodes_called"] == 2 and summary["barcodes_mixed"] == 1

    # The whitelist keeps a barnyard barcode only on its own genome.
    cell_counts = tmp_path / "cc.tsv"
    cell_counts.write_text("cell\tplacement\tcount\nLIB|HEK|bcH\tmatrix\t500\n"
                           "LIB|HEK|bcM\tmatrix\t500\nLIB|HEK|bcX\tmatrix\t500\nLIB|HEK|other\tmatrix\t500\n")
    out = tmp_path / "white.txt"
    assert cells.main(["--counts", str(cell_counts), "--out", str(out), "--min-count", "100",
                       "--species", str(table), "--genome", "mm10"]) == 0
    assert out.read_text().split() == ["LIB|HEK|bcM", "LIB|HEK|other"]


# ------------------------------------------- bulk layouts, FASTQ patterns, kit version --

def _bulk_book(tmp_path: Path, rows: list[tuple]) -> Path:
    import openpyxl
    book = openpyxl.Workbook()
    ws = book.active
    ws.title = "ChromaPlex configuration"
    for r, row in enumerate(rows, start=1):
        for c, value in enumerate(row, start=1):
            if value is not None:
                ws.cell(r, c, value)
    path = tmp_path / "bulk.xlsx"
    book.save(path)
    return path


TAGS = Path(__file__).resolve().parents[1] / "assets" / "tags"
TEMPLATES_DIR = Path(__file__).resolve().parents[1] / "assets" / "workbooks"

CHROMAPLEX_ROWS = [
    ("Experiment", "BULK001"), ("Kit", "bulkMAbID"), ("Kit version", "v1"), (None,),
    ("DPM tag", "Target", None, "Sample to genome", "Genome", "FASTQ (optional)"),
    ("DPM6D8", "H3K27me3", None, "mESC-1", "mm10", "S1_"),
    ("DPM6C4", "H3K4me3", None, "K562-1", "hg38", ""),
]


def test_chromaplex_bulk_shares_one_dpm_table(tmp_path: Path):
    from epidex.samplesheet import read_workbook
    workbook = read_workbook(_bulk_book(tmp_path, CHROMAPLEX_ROWS), TAGS)
    assert [s.name for s in workbook.samples] == ["mESC-1", "K562-1"]
    assert all(s.dpm_to_target == {"DPM6D8": "H3K27me3", "DPM6C4": "H3K4me3"}
               for s in workbook.samples)
    assert [s.genome for s in workbook.samples] == ["mm10", "hg38"]
    assert [s.fastq for s in workbook.samples] == ["S1_", ""]


def test_unknown_kit_version_names_the_known_ones(tmp_path: Path):
    from epidex.samplesheet import read_workbook
    rows = [r if r[0] != "Kit version" else ("Kit version", "v9") for r in CHROMAPLEX_ROWS]
    with pytest.raises(ValueError, match="no version 'v9'. Known versions: v1"):
        read_workbook(_bulk_book(tmp_path, rows), TAGS)


def test_fastq_patterns_pick_pairs(tmp_path: Path):
    from epidex.samplesheet import (SampleColumn, Workbook, find_fastq_pair, match_samples)
    gdna = tmp_path / "gDNA"
    gdna.mkdir()
    for stem in ("FANCD2_FC0000002_S14_L006", "FANCD2_FC0000002_S14_L007",
                 "RAD52_FC0000002_S15_L006", "Undetermined_S0_L006"):
        for mate in ("R1", "R2"):
            (gdna / f"{stem}_{mate}_001.fastq.gz").write_bytes(b"")
    pairs = find_fastq_pair(gdna)

    def book(*samples):
        return Workbook(path=tmp_path / "w.xlsx", summary={"Experiment": "X"}, samples=list(samples))

    # Two lanes of one sample share a pattern; the Undetermined pair is left out.
    matched = match_samples(book(SampleColumn("fancd2", fastq="S14"),
                                 SampleColumn("rad52", fastq="RAD52_")), pairs, gdna)
    assert sorted((s.name, lane) for s, lane, *_ in matched) == [
        ("fancd2", "L006"), ("fancd2", "L007"), ("rad52", "L006")]
    with pytest.raises(ValueError, match="matches no R1 file"):
        match_samples(book(SampleColumn("x", fastq="S99")), pairs, gdna)
    with pytest.raises(ValueError, match="matches 2 different files"):
        match_samples(book(SampleColumn("x", fastq="FC0000002_S1")), pairs, gdna)


def test_chromaflex_reads_genome_and_fastq_rows_right_after_the_dpms():
    from epidex.samplesheet import read_configuration_sheet
    rows = [("Experiment", "B"), ("Kit", "bulkMAbID"),
            ("DPM tag(s)", "s1", "s2"),
            ("DPM6D8", "H3K27me3-2nd", None),
            ("DPM6C4", None, "H3K4me3-2nd"),
            ("Genome(s)", "hg38", "mm10"),
            ("FASTQ (optional)", "S1_", "S2_")]
    _, blocks = read_configuration_sheet(FakeSheet(rows))
    samples = blocks["samples"]
    assert [s.dpm_to_target for s in samples] == [{"DPM6D8": "H3K27me3-2nd"}, {"DPM6C4": "H3K4me3-2nd"}]
    assert [(s.genome, s.fastq) for s in samples] == [("hg38", "S1_"), ("mm10", "S2_")]


def test_sample_order_follows_the_workbook(tmp_path: Path):
    """The report's default sample order: a plate's samples by their first well
    (row by row, A1 before A2 before B1; a barnyard well's samples as written),
    a side-by-side workbook's columns left to right; named as the outputs are."""
    from epidex.samplesheet import SampleColumn, Workbook, sample_order

    plate = Workbook(path=tmp_path / "p.xlsx", summary={"Experiment": "SC001"},
                     well_to_sample={"B1": "zeta", "A2": "alpha", "A10": "mid",
                                     "A1": "zeta", "C3": "beta; gamma", "C4": "7x1µg"})
    assert sample_order(plate) == ["zeta", "alpha", "mid", "beta", "gamma", "7x1ug"]

    columns = Workbook(path=tmp_path / "c.xlsx", summary={"Experiment": "BULK001"},
                       samples=[SampleColumn(name="K562 b"), SampleColumn(name="HAP1"),
                                SampleColumn(name="K562 b")])
    assert sample_order(columns) == ["K562-b", "HAP1"]

    single = Workbook(path=tmp_path / "s.xlsx", summary={"Experiment": "BULK002"})
    assert sample_order(single) == ["BULK002"]


# ------------------------------------------------- contigs cut into ranges --

def _dense_library_bam(path: Path, fragments: int = 6000, length: int = 2_000_000,
                       seed: int = 7) -> Path:
    """One long contig of tagged single-cell fragments, many of them duplicated.

    Dense enough that every duplicate window (10 kb) holds many fragments, so
    a range cut anywhere falls among reads whose ranks depend on the reads
    before it. Pairs, pairs whose copies disagree by a base on a cut site,
    singles (mate unaligned) and reads without a cell barcode all occur, so
    every path of the ranking crosses a cut.
    """
    rng = np.random.default_rng(seed)
    header = pysam.AlignmentHeader.from_dict({
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "chr1", "LN": length}, {"SN": "chr2", "LN": 50_000}],
    })
    cells = ["lib|s1|O1|E1|T1", "lib|s1|O2|E1|T1", "lib|s2|O1|E2|T1"]
    epitopes = ["H3K4me3_H3K4me3", "H3K4me3_H3K27ac", "H3K27ac_H3K4me3"]
    records = []

    def base(name, contig, start, cell, ep):
        read = pysam.AlignedSegment(header)
        read.query_name = name
        read.reference_id = contig
        read.reference_start = start
        read.query_sequence = "A" * 100
        read.query_qualities = [30] * 100
        read.mapping_quality = 60
        for tag, value in (("OK", 1), ("LB", "lib"), ("dt", "gDNA"), ("ep", ep),
                           ("sm", cell.split("|")[1] if cell else "s1")):
            read.set_tag(tag, value)
        if cell is not None:
            read.set_tag("CB", cell)
            read.set_tag("BC", cell)
        return read

    for i in range(fragments):
        contig = 0 if i < fragments - 50 else 1
        start = int(rng.integers(0, (length if contig == 0 else 50_000) - 1_000))
        size = int(rng.integers(150, 800))
        cell = cells[int(rng.integers(len(cells)))] if rng.random() > 0.05 else None
        ep = epitopes[int(rng.integers(len(epitopes)))]
        single = rng.random() < 0.1
        for copy in range(int(rng.integers(1, 4))):
            name = f"f{i}c{copy}"
            # A copy's cut site sometimes lands one base off.
            jitter = int(rng.integers(0, 2)) if copy else 0
            r1 = base(name, contig, start, cell, ep)
            r1.cigarstring = "100M"
            r1.is_paired = True
            r1.is_read1 = True
            r1.set_tag("DS", start + jitter)
            r1.set_tag("cM", 1)
            if single:
                r1.mate_is_unmapped = True
                r1.next_reference_id = contig
                r1.next_reference_start = start
                r2 = base(name, contig, start, cell, ep)
                r2.is_unmapped = True
                r2.is_paired = True
                r2.is_read2 = True
                r2.next_reference_id = contig
                r2.next_reference_start = start
                r2.set_tag("cM", 0)
            else:
                end = start + size
                r1.next_reference_id = contig
                r1.next_reference_start = end - 100
                r1.mate_is_reverse = True
                r1.template_length = size
                r2 = base(name, contig, end - 100, cell, ep)
                r2.cigarstring = "100M"
                r2.is_paired = True
                r2.is_read2 = True
                r2.is_reverse = True
                r2.next_reference_id = contig
                r2.next_reference_start = start
                r2.template_length = -size
                # Off by a base on the other end too, independently: the pair
                # key then differs between copies and only the span key joins
                # them, which a mate ranked without its partner cannot see.
                r2.set_tag("DS", end + (int(rng.integers(0, 2)) if copy else 0))
                r2.set_tag("cM", 0)
                for read in (r1, r2):
                    read.is_proper_pair = True
                    read.set_tag("fL", size)
                    read.set_tag("mT", "cis")
            records.extend((r1, r2))

    unsorted = path.with_suffix(".unsorted.bam")
    with pysam.AlignmentFile(str(unsorted), "wb", header=header) as out:
        for read in records:
            out.write(read)
    pysam.sort("-o", str(path), str(unsorted))
    pysam.index(str(path), "-c")
    unsorted.unlink()
    return path


@pytest.fixture
def ranged(monkeypatch):
    """Probe every 10 kb, so a 2 Mb contig is cut into ranges like a chromosome is."""
    import epidex.regions as regions
    monkeypatch.setattr(regions, "PROBE_SPACING", 10_000)
    return regions


def test_plan_cuts_a_dominant_contig_into_ordered_ranges(tmp_path: Path, ranged):
    bam = _dense_library_bam(tmp_path / "dense.bam")
    regions = ranged.plan(str(bam), 4)
    spans = [r for r in regions if r.span is not None]
    assert len(spans) >= 8, [r.label for r in regions]
    # The ranges tile chr1 in order, end to end.
    assert spans[0].span[0] == 0 and spans[-1].span[1] == 2_000_000
    assert all(a.span[1] == b.span[0] for a, b in zip(spans, spans[1:]))
    assert [r.index for r in regions] == list(range(len(regions)))
    # Every read is in exactly one region.
    with pysam.AlignmentFile(str(bam)) as handle:
        total = sum(1 for _ in handle.fetch(until_eof=True))
        owned = [read.query_name + str(read.flag)
                 for region in regions for read in ranged.iter_region(handle, region)]
    assert len(owned) == len(set(owned)) == total


def test_dedup_over_ranges_matches_whole_contigs(tmp_path: Path, ranged):
    """Ranking a range with the reads around it must give the serial ranks.

    The ranges here are a few times the duplicate window, the hardest case:
    every cut lands among reads whose ranks depend on reads before it.
    """
    from epidex.tagger import dedup_bam

    bam = _dense_library_bam(tmp_path / "dense.bam")
    serial = dedup_bam(str(bam), str(tmp_path / "serial.bam"), deduplicate=True, processes=1)
    parallel = dedup_bam(str(bam), str(tmp_path / "ranged.bam"), deduplicate=True,
                         processes=4, threads=2)

    with pysam.AlignmentFile(str(tmp_path / "serial.bam")) as a, \
            pysam.AlignmentFile(str(tmp_path / "ranged.bam")) as b:
        assert [r.to_string() for r in a] == [r.to_string() for r in b]
    assert serial["overall_statistics"] == parallel["overall_statistics"]
    duplicates = sum(count for key, count in serial["overall_statistics"]["lib_gDNA"].items()
                     if key.endswith(">duplicate"))
    assert duplicates > 1000, duplicates


def test_unmapped_stripes_keep_file_order(tmp_path: Path):
    """Stripes are contiguous runs of the unplaced reads, so joined in order
    they are the file's own order however many there are. Interleaved stripes
    made the tagged BAM's unplaced tail depend on the number of ranges."""
    from epidex.regions import iter_region, plan

    path = tmp_path / "unplaced.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 100_000}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for i in range(400):
            read = pysam.AlignedSegment(out.header)
            read.query_name = f"m{i:04d}"
            read.reference_id, read.reference_start = 0, i * 100
            read.cigarstring, read.query_sequence = "10M", "ACGTACGTAC"
            out.write(read)
        for i in range(997):
            read = pysam.AlignedSegment(out.header)
            read.query_name = f"u{(i * 7919) % 997:04d}"
            read.flag, read.reference_id, read.reference_start = 4, -1, -1
            read.query_sequence = "ACGTACGTAC"
            out.write(read)
    pysam.index(str(path), "-c")

    with pysam.AlignmentFile(str(path)) as handle:
        expected = [r.query_name for r in handle.fetch("*")]
    counts = set()
    for units in (2, 5, 9, 16):
        regions = plan(str(path), units, blocks_per_worker=1)
        stripes = [r for r in regions if r.contigs is None]
        counts.add(len(stripes))
        with pysam.AlignmentFile(str(path)) as handle:
            joined = [r.query_name for region in sorted(stripes, key=lambda r: r.index)
                      for r in iter_region(handle, region)]
        assert joined == expected, units
    assert len(counts) > 2, counts


def _chunked_library(tmp_path: Path, chunks: int = 4, unplaced: int = 40) -> list[str]:
    """The dense library as TAG_CHUNK leaves it: sorted, indexed chunks.

    Fragments are dealt to the chunks by name, both mates and every copy
    together as a slice of the FASTQ would hold them, and each chunk ends
    with reads that have no position at all, which a stripe has to place.
    """
    import zlib

    dense = _dense_library_bam(tmp_path / "dense.bam")
    paths = [tmp_path / f"lib.part_{i + 1:03d}.tags.bam" for i in range(chunks)]
    with pysam.AlignmentFile(str(dense)) as source:
        header = source.header
        outs = [pysam.AlignmentFile(str(path), "wb", header=header) for path in paths]
        for read in source.fetch(until_eof=True):
            fragment = read.query_name.split("c")[0]
            outs[zlib.crc32(fragment.encode()) % chunks].write(read)
        for index, out in enumerate(outs):
            for j in range(unplaced):
                read = pysam.AlignedSegment(header)
                read.query_name = f"u{index}_{j:03d}"
                read.flag = 4
                read.reference_id = read.reference_start = -1
                read.query_sequence = "A" * 50
                read.query_qualities = [30] * 50
                for tag, value in (("OK", 1), ("LB", "lib"), ("dt", "gDNA"),
                                   ("ep", "H3K4me3_H3K4me3"), ("sm", "s1")):
                    read.set_tag(tag, value)
                out.write(read)
            out.close()
    for path in paths:
        pysam.index(str(path), "-c")
    return [str(path) for path in paths]


def _range_chain(tmp_path: Path, chunks: list[str], config_path: Path, records: int,
                 sizes: Path, threads: int = 1) -> tuple[Path, int]:
    """plan, one run per range in its own directory, as the pipeline does."""
    from epidex.range_task import PASSES, plan_ranges, run_range

    ranges = tmp_path / "ranges.jsonl"
    count = plan_ranges(chunks[::-1], str(ranges), records)
    options = {
        "config": str(config_path), "prefix": "lib", "modes": ["all", "homotone"],
        "single_ligation": False, "count_trans": True, "mapq": 0,
        "chrom_sizes": str(sizes), "bin_size": 1000, "blacklist": None,
        "only_chromosome_set": True,
    }
    root = tmp_path / "tasks"
    for k in range(count):
        task = root / f"task_{k}"
        task.mkdir(parents=True)
        # One range through the process pool, the rest inline. The chunks in
        # the wrong order, as a task may stage them: their names set it.
        run_range(chunks[::-1], str(ranges), k, str(task),
                  config=AdapterConfig.from_file(config_path),
                  passes=list(PASSES), options=options, keep_tagged_bam=True,
                  threads=4 if k == 0 else threads)
    return root, count


def test_range_tasks_match_the_merged_library(tmp_path: Path, ranged):
    """Plan, one run per range, the joins: what the pipeline runs after tagging,
    against merging the chunks, ranking the merged library and running every
    pass over it whole. The same read for read and count for count."""
    import random

    import yaml

    from epidex.fragment_store import build_store
    from epidex.profile import collect as profile_collect, write_od, write_rz
    from epidex.range_task import join_fragments, join_split, join_stats, load_range
    from epidex.readstats import collect, write_csv, write_fate_csv
    from epidex.split_epitope import split_bam, write_cell_counts, write_statistics
    from epidex.tagger import dedup_bam
    from epidex.tiles import MatrixFootprint

    chunks = _chunked_library(tmp_path)
    config_path = tmp_path / "adapter_config.txt"
    config_path.write_text(CONFIG_TEXT)
    sizes = tmp_path / "chrom.sizes"
    sizes.write_text("chr1\t2000000\nchr2\t50000\n")

    root, count = _range_chain(tmp_path, chunks, config_path, 3000, sizes)
    regions = [load_range(str(tmp_path / "ranges.jsonl"), k) for k in range(count)]
    assert count > 4 and any(r.span for r in regions)
    assert any(r.contigs is None for r in regions), "no stripe of the unplaced reads"
    dirs = [str(d) for d in root.glob("task_*/range_*")]
    random.Random(7).shuffle(dirs)

    # --- the reference: one merged library, ranked and passed over whole
    merged = tmp_path / "merged.bam"
    pysam.merge("-f", "-o", str(merged), *chunks)
    pysam.index(str(merged), "-c")
    serial = tmp_path / "serial.bam"
    serial_stats = dedup_bam(str(merged), str(serial), deduplicate=True, processes=1)

    joined = tmp_path / "joined.bam"
    pysam.cat("-o", str(joined), *[f"{d}/tagged.bam" for d in sorted(dirs, key=lambda d: Path(d).name)])
    with pysam.AlignmentFile(str(serial)) as a, pysam.AlignmentFile(str(joined)) as b:
        expected = [r.to_string() for r in a]
        assert expected == [r.to_string() for r in b]
    assert any(int(line.split("\t")[1]) & 1024 for line in expected), "nothing ranked"

    # --- statistics
    out = tmp_path / "joined"
    out.mkdir()
    result = join_stats(dirs, count, tagstats=str(out / "tagstats.yaml"),
                        readstats=str(out / "readstats.csv"), read_fate=str(out / "fate.csv"),
                        od_histogram=str(out / "od.csv"), motif_counts=str(out / "rz.csv"))
    assert yaml.safe_load((out / "tagstats.yaml").read_text()) == {
        "overall_statistics": serial_stats["overall_statistics"]} == result
    rows, fate = collect(str(serial), AdapterConfig.from_file(config_path))
    write_csv(rows, tmp_path / "readstats.csv")
    write_fate_csv(fate, tmp_path / "fate.csv")
    profile = profile_collect(str(serial))
    write_od(profile, str(tmp_path / "od.csv"))
    write_rz(profile, str(tmp_path / "rz.csv"))
    for name in ("readstats.csv", "fate.csv", "od.csv", "rz.csv"):
        assert (out / name).read_text() == (tmp_path / name).read_text(), name

    # --- the epitope split
    chrom_sizes = {"chr1": 2_000_000, "chr2": 50_000}
    whole = split_bam(str(serial), tmp_path / "split", "lib", {"all", "homotone"},
                      footprint=MatrixFootprint(chrom_sizes, 1000), tally_cells=True,
                      keep_contigs=frozenset(chrom_sizes))
    parts = join_split(dirs, str(out / "split"), expected=count)
    names = sorted(p.name for p in (tmp_path / "split").glob("*.bam"))
    assert names and names == sorted(p.name for p in (out / "split").glob("*.bam"))
    for name in names:
        with pysam.AlignmentFile(str(tmp_path / "split" / name)) as x, \
                pysam.AlignmentFile(str(out / "split" / name)) as y:
            assert [r.to_string() for r in x] == [r.to_string() for r in y], name
        assert (out / "split" / f"{name}.csi").exists()
    for stats, prefix in ((whole, tmp_path / "whole"), (parts, tmp_path / "parts")):
        write_statistics(f"{prefix}.csv", stats)
        write_cell_counts(f"{prefix}.cells.tsv.gz", stats)
    assert Path(f"{tmp_path}/whole.csv").read_text() == Path(f"{tmp_path}/parts.csv").read_text()
    assert gzip.open(f"{tmp_path}/whole.cells.tsv.gz").read() == \
        gzip.open(f"{tmp_path}/parts.cells.tsv.gz").read()

    # --- the fragment store
    a, b = build_store(str(serial), chrom_sizes), join_fragments(dirs, chrom_sizes, count)
    for key in a["columns"]:
        assert a["columns"][key].tolist() == b["columns"][key].tolist(), key
    assert a["stats"] == b["stats"] and a["barcodes"] == b["barcodes"]
    assert a["stats"]["fragments"] > 1000


def test_range_join_refuses_a_missing_range(tmp_path: Path):
    from epidex.range_task import ordered_ranges

    dirs = [str(tmp_path / f"range_{i:06d}") for i in range(3)]
    assert [d.name for d in ordered_ranges(dirs[::-1], 3)] == [Path(d).name for d in dirs]
    with pytest.raises(ValueError, match="expected 4 ranges"):
        ordered_ranges(dirs, 4)


def test_range_plan_keeps_a_small_library_whole(tmp_path: Path):
    """One range is the whole library, merged with no region at all, so the
    reads with no position are in it too."""
    from epidex.range_task import load_range, plan_ranges, run_range
    from epidex.tagger import dedup_bam

    chunks = _chunked_library(tmp_path, chunks=2, unplaced=5)
    config_path = tmp_path / "adapter_config.txt"
    config_path.write_text(CONFIG_TEXT)
    ranges = tmp_path / "ranges.jsonl"
    assert plan_ranges(chunks, str(ranges), 10_000_000) == 1
    assert load_range(str(ranges), 0) is None

    out = run_range(chunks, str(ranges), 0, str(tmp_path / "task"),
                    config=AdapterConfig.from_file(config_path), passes=[],
                    keep_tagged_bam=True)
    merged = tmp_path / "merged.bam"
    pysam.merge("-f", "-o", str(merged), *chunks)
    dedup_bam(str(merged), str(tmp_path / "serial.bam"), deduplicate=True)
    with pysam.AlignmentFile(str(tmp_path / "serial.bam")) as a, \
            pysam.AlignmentFile(f"{out}/tagged.bam") as b:
        expected = [r.to_string() for r in a]
        assert expected == [r.to_string() for r in b]
    assert sum(1 for line in expected if line.split("\t")[2] == "*") == 10


def test_range_plan_bounds_tasks_on_a_many_contig_assembly(tmp_path: Path):
    """A 27k-contig assembly is not 27k tasks: the plan groups small contigs
    into runs and caps a library at MAX_UNITS ranges. A run of many contigs
    is merged out of the chunks by one BED of whole contigs."""
    from epidex.range_task import load_range, plan_ranges, run_range
    from epidex.regions import MAX_UNITS

    bam = _many_contig_bam(tmp_path / "many.bam", contigs=3000)
    ranges = tmp_path / "ranges.jsonl"
    count = plan_ranges([str(bam)], str(ranges), 10)
    assert 1 < count <= MAX_UNITS, count
    regions = [load_range(str(ranges), k) for k in range(count)]
    placed = [c for r in regions for c in r.contigs]
    assert placed == [f"ctg{i:04d}" for i in range(3000)]
    assert max(len(r.contigs) for r in regions) > 1

    first = regions[0]
    out = run_range([str(bam)], str(ranges), 0, str(tmp_path / "task"), config=None,
                    passes=[], keep_tagged_bam=True)
    with pysam.AlignmentFile(f"{out}/tagged.bam") as handle:
        names = [read.query_name for read in handle]
    assert names == [f"r{int(c[3:])}_{p}" for c in first.contigs for p in (100, 200, 300)]
