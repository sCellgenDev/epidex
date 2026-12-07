"""The kit record (kit, kit version, tag library, pipeline version) and the
cDNA plate well: both travel from the workbook through the adapter config."""

from pathlib import Path

import pysam

from epidex import __version__
from epidex.config import AdapterConfig
from epidex.core import (
    KIT_RECORD_PREFIX,
    KIT_RECORD_UNS_KEY,
    kit_record_comment,
    kit_record_from_bams,
    kit_record_from_header,
    kit_record_from_uns,
    with_kit_record,
)
from epidex.samplesheet import kit_record, read_workbook, render_adapter_config
from epidex.tagger import fragment_from_barcode

ROOT = Path(__file__).resolve().parents[1]
TAGS = ROOT / "assets" / "tags"
PBMC = ROOT / "assets" / "workbooks" / "examples" / "ChromaPlex_Transcriptomics_EXP003.xlsx"


def _configs(tmp_path):
    workbook = read_workbook(PBMC, TAGS)
    paths = {}
    for modality in ("gDNA", "cDNA"):
        path = tmp_path / f"{modality}.txt"
        path.write_text(render_adapter_config(workbook, modality))
        paths[modality] = path
    return workbook, paths


def test_cdna_config_carries_the_plate_well(tmp_path):
    _workbook, paths = _configs(tmp_path)
    text = paths["cDNA"].read_text()
    wells = [line for line in text.splitlines()
             if line.startswith("#@tagmeta TAG1") and "\tWELL\t" in line]
    assert len(wells) == 96
    config = AdapterConfig.from_file(paths["cDNA"])
    # cDNA BC: the encoded slots of TAG3|SPACER|TAG2|SPACER|TAG1|..., read order.
    fragment = fragment_from_barcode("323|210|119", config)
    assert fragment.meta_value("WELL") == "B7"


def test_adapter_config_names_its_tag_library(tmp_path):
    _workbook, paths = _configs(tmp_path)
    for modality, expected in (("gDNA", "gdna_tags.csv"), ("cDNA", "cdna_tags.csv")):
        record = AdapterConfig.from_file(paths[modality]).kit_record()
        assert record["kit"] == "ChromaPlex-Tx"
        assert record["kit_version"] == "v1"
        assert record["tag_library"] == expected
        assert len(record["tag_library_sha256"]) == 64
        assert record["pipeline_version"] == __version__


def test_kit_yml_lists_every_library(tmp_path):
    _workbook, paths = _configs(tmp_path)
    rows = [{"experiment": "PBMC", "sample": "PBMC", "modality": m, "adapterConfig": str(p)}
            for m, p in paths.items()]
    record = kit_record(rows)
    assert record["pipeline_version"] == __version__
    assert record["kit"] == "ChromaPlex-Tx" and record["kit_version"] == "v1"
    assert {lib["tag_library"] for lib in record["libraries"]} == {"gdna_tags.csv", "cdna_tags.csv"}


def test_header_keeps_one_kit_record():
    record = {"kit": "ChromaPlex", "kit_version": "v1", "tag_library": "gdna_tags.csv",
              "tag_library_sha256": "ab" * 32, "pipeline_version": "0.3.0"}
    comment = kit_record_comment(record)
    assert comment.startswith(KIT_RECORD_PREFIX + " kit=ChromaPlex kit_version=v1 ")
    # samtools merge stacks one copy per input; the tagger collapses them.
    header = {"HD": {"VN": "1.6"}, "CO": ["something else", comment, comment]}
    out = with_kit_record(header, kit_record_from_header(header))
    assert out["CO"] == ["something else", comment]
    assert kit_record_from_header(out) == record
    assert with_kit_record({"HD": {"VN": "1.6"}}, {}) == {"HD": {"VN": "1.6"}}


def test_record_reaches_matrices_from_the_bam(tmp_path):
    record = {"kit": "ChromaPlex", "kit_version": "v1", "pipeline_version": "0.3.0"}
    header = with_kit_record({"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": 1000}]}, record)
    bare = tmp_path / "bare.bam"
    stamped = tmp_path / "stamped.bam"
    with pysam.AlignmentFile(str(bare), "wb", header={"HD": {"VN": "1.6"},
                                                     "SQ": [{"SN": "chr1", "LN": 1000}]}):
        pass
    with pysam.AlignmentFile(str(stamped), "wb", header=header):
        pass
    assert kit_record_from_bams([bare, stamped]) == record
    assert kit_record_from_bams([bare]) == {}
    assert kit_record_from_uns([{}, {KIT_RECORD_UNS_KEY: record}]) == record


def test_mudata_keeps_the_record(tmp_path):
    import anndata
    import mudata
    import numpy as np

    from epidex.tiles import mudata_main

    record = {"kit": "ChromaPlex", "kit_version": "v1"}
    paths = []
    for epitope in ("H3K27me3", "H3K4me3"):
        adata = anndata.AnnData(np.ones((2, 3), dtype=np.float32))
        adata.obs_names = ["a", "b"]
        adata.uns["epitope"] = epitope
        adata.uns[KIT_RECORD_UNS_KEY] = record
        path = tmp_path / f"{epitope}.h5ad"
        adata.write_h5ad(path)
        paths.append(str(path))
    out = tmp_path / "all.h5mu"
    assert mudata_main(["--h5ad", *paths, "--out", str(out)]) == 0
    mdata = mudata.read_h5mu(out)
    assert dict(mdata.uns[KIT_RECORD_UNS_KEY]) == record
    for mod in mdata.mod.values():
        assert dict(mod.uns[KIT_RECORD_UNS_KEY]) == record


def test_mudata_keeps_each_modality_its_own_tag_library(tmp_path):
    import anndata
    import mudata
    import numpy as np

    from epidex.tiles import mudata_main

    paths = []
    for epitope, library in (("H3K27me3", "gdna_tags.csv"), ("rna", "cdna_tags.csv")):
        adata = anndata.AnnData(np.ones((2, 3), dtype=np.float32))
        adata.obs_names = ["a", "b"]
        adata.uns["epitope"] = epitope
        adata.uns[KIT_RECORD_UNS_KEY] = {"kit": "ChromaPlex-Tx", "tag_library": library}
        path = tmp_path / f"{epitope}.h5ad"
        adata.write_h5ad(path)
        paths.append(str(path))
    out = tmp_path / "all.h5mu"
    assert mudata_main(["--h5ad", *paths, "--out", str(out)]) == 0
    mdata = mudata.read_h5mu(out)
    assert mdata.mod["rna"].uns[KIT_RECORD_UNS_KEY]["tag_library"] == "cdna_tags.csv"
    assert mdata.mod["H3K27me3"].uns[KIT_RECORD_UNS_KEY]["tag_library"] == "gdna_tags.csv"
    assert dict(mdata.uns[KIT_RECORD_UNS_KEY]) == {
        "kit": "ChromaPlex-Tx", "tag_library": "gdna_tags.csv,cdna_tags.csv"}


def test_package_version_is_the_pipeline_version():
    """One version: pyproject.toml's, which the package reports and which
    nextflow.config's manifest (and so the image name) must match."""
    import re
    from pathlib import Path
    root = Path(__file__).resolve().parents[1]
    pyproject = re.search(r'^version\s*=\s*"([^"]+)"',
                          (root / "pyproject.toml").read_text(encoding="utf-8"), re.M).group(1)
    manifest = re.search(r"^\s*version\s*=\s*'([^']+)'",
                         (root / "nextflow.config").read_text(encoding="utf-8"), re.M).group(1)
    assert __version__ == pyproject == manifest
