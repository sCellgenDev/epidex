"""The workbook launcher: settings sheets, configuration-sheet styling, CLI."""
from pathlib import Path

import openpyxl
import pytest

from epidex import launcher

PIPELINE = Path(__file__).resolve().parents[1]
TEMPLATES = PIPELINE / "assets" / "workbooks"


def _rgb(cell) -> str:
    return cell.fill.fgColor.rgb[-6:] if cell.fill.fill_type else ""


def test_pipeline_settings_have_levels():
    settings = launcher.pipeline_settings(PIPELINE)
    sections = {s.section for s in settings}
    assert sections <= set(launcher.LEVELS), sections
    assert "container_cache_dir" not in {s.key for s in settings}


def test_parameter_docs(tmp_path):
    docs = tmp_path / "parameters.md"
    docs.write_text(
        "**`a`** (`1`), **`b`** (`null`) — shared text\nwrapped.\n\n"
        "**`c`** (`RPGC` | `CPM`) —\nstarts on the next line.\n\n"
        "| `d` | `true` | From a table |\n", encoding="utf-8")
    parsed = launcher._parameter_docs(docs)
    assert parsed["a"] == parsed["b"] == "shared text wrapped."
    assert parsed["c"] == "starts on the next line."
    assert parsed["d"] == "From a table"


def test_site_sheet_drops_the_cache_setting():
    assert "container_cache_dir" not in launcher.SITE_KEYS
    assert "container_image" in launcher.SITE_KEYS


@pytest.mark.parametrize("kit", ["ChromaPlex", "bulk_ChromaPlex", "bulk_ChromaFlex"])
def test_template_sheets(kit, tmp_path):
    out = tmp_path / f"{kit}.xlsx"
    launcher.write_settings_sheets(TEMPLATES / f"{kit}_config_template.xlsx", out, PIPELINE,
                                   run_values={"input": "/somewhere"})
    book = openpyxl.load_workbook(out)
    sheet = "ChromaFlex configuration" if "Flex" in kit else "ChromaPlex configuration"
    assert book.sheetnames == [sheet, "Site", "Pipeline settings", "Report"]
    site = {r[0].value: r[1].value for r in book["Site"].iter_rows(min_row=5, max_col=2) if r[0].value}
    assert site["max_cpus"] is None and site["max_memory"] is None and site["max_time"] is None

    ws = book["Pipeline settings"]
    rows = {r[0].value: r for r in ws.iter_rows(min_row=5, max_col=4) if r[0].value}
    assert rows["input"][1].value == "/somewhere"
    assert rows["outdir"][1].value is None
    assert _rgb(rows["outdir"][1]) == launcher.VALUE_COLOUR[-6:]
    assert _rgb(rows["mapq_threshold"][0]) == launcher.LEVELS["Basic"][0]
    assert _rgb(rows["minimap2_args"][0]) == launcher.LEVELS["Advanced"][0]
    assert [ws[f"{c}3"].value for c in "ABC"] == list(launcher.LEVELS)

    config = book[sheet]
    assert config.protection.sheet
    # Same fields in the same rows in every template; all left-aligned but the title.
    assert [config[f"A{r}"].value for r in range(3, 7)] == [
        "Experiment", "Description", "Kit", "Kit version"]
    assert config["B6"].value == "v1"
    assert config["A1"].alignment.horizontal == "center"
    assert config["A3"].alignment.horizontal == "left"
    labels = {c.value: c for row in config.iter_rows() for c in row if isinstance(c.value, str)}
    assert labels["Experiment"].comment is not None
    assert labels["Kit"].comment is not None
    assert labels["Experiment"].protection.locked
    assert _rgb(labels["Experiment"]) == launcher.HEADING_COLOUR[-6:]
    value = config.cell(labels["Experiment"].row, labels["Experiment"].column + 1)
    assert not value.protection.locked
    assert _rgb(value) == launcher.VALUE_COLOUR[-6:]
    assert len(config.conditional_formatting) > 0
    if kit == "ChromaPlex":
        assert labels["Well to sample"].comment is not None
        formula = config["D20"].value
        assert formula.ref == f"D20:D{19 + launcher.PAIR_ROWS}"


def test_restyling_keeps_the_parse(tmp_path):
    """Styling twice changes nothing a reader sees."""
    from epidex.samplesheet import read_configuration_sheet

    src = TEMPLATES / "ChromaPlex_config_template.xlsx"
    book = openpyxl.load_workbook(src)
    ws = book["ChromaPlex configuration"]
    ws["B3"] = "EXP1"
    ws["B10"], ws["C10"] = "s1", "s2"
    ws["A20"], ws["B20"] = "DPM6D8", "H3K27me3"
    ws["E20"], ws["E21"] = "hg38", "mm10"
    first = tmp_path / "a.xlsx"
    book.save(first)
    second = tmp_path / "b.xlsx"
    launcher.write_settings_sheets(first, second, PIPELINE)
    read = lambda p: read_configuration_sheet(  # noqa: E731
        openpyxl.load_workbook(p, data_only=True)["ChromaPlex configuration"])
    assert read(first) == read(second)


def test_run_options(monkeypatch, tmp_path):
    seen = {}

    def fake_prepare(workbook, pipeline_dir, input_dir=None, outdir=None):
        seen.update(input=input_dir, outdir=outdir)
        return launcher.Launch(params={"outdir": str(tmp_path)}, profile="apptainer",
                               work_dir=None, notes=[])

    monkeypatch.setattr(launcher, "prepare", fake_prepare)
    assert launcher.main(["run", "wb.xlsx", "--input", "/in", "--outdir", "/out",
                          "--dry-run", "--", "-resume"]) == 0
    assert seen == {"input": "/in", "outdir": "/out"}
    with pytest.raises(SystemExit):
        launcher.main(["run", "wb.xlsx", "-resume"])


def test_examples_parse():
    """Every shipped example reads, with its kit version, and the bulk ones
    give one library per sample."""
    from epidex.samplesheet import read_workbook
    examples = sorted((TEMPLATES / "examples").glob("*.xlsx"))
    assert len(examples) >= 6
    for path in examples:
        workbook = read_workbook(path, PIPELINE / "assets" / "tags")
        assert workbook.kit_version == "v1"
        if path.name.startswith("bulk"):
            assert len(workbook.samples) >= 4 and all(s.dpm_to_target for s in workbook.samples)
            assert all(s.fastq for s in workbook.samples)


def test_every_template_names_its_kit():
    """Each blank template, the sCellgen one with its DPM panel included,
    names a kit the tag libraries serve."""
    from epidex.samplesheet import known_kits
    kits = known_kits(PIPELINE / "assets" / "tags")
    templates = sorted(TEMPLATES.glob("*_config_template.xlsx")) + sorted(
        (TEMPLATES / "sCellgen").glob("*.xlsx"))
    assert any(p.parent.name == "sCellgen" for p in templates)
    for path in templates:
        book = openpyxl.load_workbook(path, read_only=True)
        kit = next(row[1] for row in book.worksheets[0].iter_rows(max_row=8, values_only=True)
                   if row and row[0] == "Kit")
        assert kit in kits, (path.name, kit)


def test_report_sheet_values():
    settings = {s.key: s for s in launcher.report_settings(PIPELINE)}
    assert settings["make_report"].default is False
    assert settings["track_regions"].default == ["chr1", "chr19"]
    assert launcher._report_value(settings["gtf"], "/a.gtf.gz") == "/a.gtf.gz"
    assert launcher._report_value(settings["gtf"], "hg38=/a.gtf; mm10=/b.gtf") == {
        "hg38": "/a.gtf", "mm10": "/b.gtf"}
    assert launcher._report_value(settings["track_regions"], "hg38=chr1, SOX2; mm10=chr19") == {
        "hg38": ["chr1", "SOX2"], "mm10": ["chr19"]}
    with pytest.raises(ValueError, match="genome=value"):
        launcher._report_value(settings["gtf"], "hg38=/a.gtf; oops")


def test_report_sheet_reaches_the_run(tmp_path):
    src = TEMPLATES / "examples" / "ChromaPlex_mixed-genomes_EXP002.xlsx"
    book = openpyxl.load_workbook(src)
    for row in book["Report"].iter_rows(min_row=5):
        if row[0].value == "make_report":
            row[1].value = "TRUE"
        if row[0].value == "top_cells":
            row[1].value = 300
        if row[0].value == "matrix_regions":
            row[1].value = "chr1"            # the default: not written
    wb = tmp_path / "wb.xlsx"
    book.save(wb)
    (tmp_path / "data" / "gDNA").mkdir(parents=True)
    for mate in ("R1", "R2"):
        (tmp_path / "data" / "gDNA" / f"EXP002_S1_L001_{mate}_001.fastq.gz").write_bytes(b"")
    launch = launcher.prepare(wb, PIPELINE, str(tmp_path / "data"), str(tmp_path / "out"))
    assert launch.params["make_report"] is True
    assert launch.report == {"pipeline_dir": str(PIPELINE), "top_cells": 300}
    assert launch.params["genomes"] == "hg38,mm10"


def test_report_sheet_tornado_engine():
    settings = {s.key: s for s in launcher.report_settings(PIPELINE)}
    engine = settings["tornado_engine"]
    assert engine.default == "epidex"
    assert engine.choices == ["epidex", "deepTools"]
    assert "cache_dir" not in settings


def test_report_auto_memory(tmp_path):
    stats = tmp_path / "statistics"
    stats.mkdir()
    (stats / "X__gDNA__hg38.tagstats.yaml").write_text("total:\n    reads: 150000000\n")
    (stats / "Y__gDNA__hg38.tagstats.yaml").write_text("total:\n    reads: 90000000\n")
    (stats / "X__gDNA__mm10.tagstats.yaml").write_text("total:\n    reads: 1000000\n")
    # 16 + 0.1 x 240 = 40 GB for hg38, the larger report
    assert launcher.report_auto_memory(tmp_path) == "40G"
    assert launcher.report_auto_memory(tmp_path / "missing") == "16G"


def test_epidex_report_command(tmp_path):
    src = TEMPLATES / "examples" / "ChromaPlex_mixed-genomes_EXP002.xlsx"
    book = openpyxl.load_workbook(src)
    for row in book["Report"].iter_rows(min_row=5):
        if row[0].value == "top_cells":
            row[1].value = 300
        if row[0].value == "tornado_engine":
            row[1].value = "deepTools"
    wb = tmp_path / "wb.xlsx"
    book.save(wb)
    out = tmp_path / "results"
    (out / "outs" / "hg38").mkdir(parents=True)
    (out / "report_cache").mkdir()
    command, job, notes = launcher.report_command(wb, PIPELINE, str(out), "local")
    settings = out / "pipeline_info" / "report_settings.yml"
    import json
    written = json.loads("".join(l for l in settings.read_text().splitlines(True)
                                 if not l.startswith("#")))
    assert written["top_cells"] == 300 and written["tornado_engine"] == "deepTools"
    assert command[-4:] == ["--run-dir", str(out.resolve()), "--settings", str(settings.resolve())]
    assert job["executor"] == "local" and job["keep_cache"] is False
    # only the tornado data is removed after a successful render
    assert job["cache"] == str(out.resolve() / "report_cache" / "tornado")
    assert any("present, reused" in note for note in notes)
    with pytest.raises(FileNotFoundError, match="outs"):
        launcher.report_command(wb, PIPELINE, str(tmp_path / "nothing"), "local")
