"""The workbook launcher: settings sheets, configuration-sheet styling, CLI."""
from pathlib import Path

import openpyxl
import pytest

from epidex import launcher

PIPELINE = Path(__file__).resolve().parents[1]
TEMPLATES = PIPELINE / "assets" / "workbooks"


@pytest.fixture(autouse=True)
def no_cluster_probe(monkeypatch):
    """prepare() asks Slurm how to request temp disk; not from a test."""
    from epidex import slurm_tmp
    monkeypatch.setattr(slurm_tmp, "detect", lambda partition=None: slurm_tmp.TmpRequest(
        None, None, "temporary disk: test cluster offers no per-job request"))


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

    def fake_prepare(workbook, pipeline_dir, input_dir=None, outdir=None, site_overrides=None):
        seen.update(input=input_dir, outdir=outdir)
        return launcher.Launch(params={"outdir": str(tmp_path), "fasta": "/genome.fa"},
                               profile="apptainer",
                               work_dir=None, notes=[])

    monkeypatch.setattr(launcher, "prepare", fake_prepare)
    assert launcher.main(["run", "wb.xlsx", "--input", "/in", "--outdir", "/out",
                          "--dry-run", "--", "-resume"]) == 0
    assert seen == {"input": "/in", "outdir": "/out"}
    with pytest.raises(SystemExit):
        launcher.main(["run", "wb.xlsx", "-stub"])


def test_resume_is_accepted_without_the_separator():
    take = launcher.take_resume
    assert take(["run", "wb.xlsx", "-resume"]) == (["run", "wb.xlsx"], ["-resume"])
    assert take(["run", "--resume", "wb.xlsx"]) == (["run", "wb.xlsx"], ["-resume"])
    assert take(["run", "wb.xlsx", "--resume", "thirsty_einstein"]) == (
        ["run", "wb.xlsx"], ["-resume", "thirsty_einstein"])
    session = "4dc5d4a6-b0a2-4f53-8a5e-1c7b5a3e1f00"
    assert take(["run", "wb.xlsx", f"-resume={session}"]) == (["run", "wb.xlsx"], ["-resume", session])
    # what follows is an option or the workbook, not the run to resume
    assert take(["run", "-resume", "--outdir", "/o", "wb.xlsx"]) == (
        ["run", "--outdir", "/o", "wb.xlsx"], ["-resume"])


def test_resume_reaches_nextflow_once(monkeypatch, tmp_path, capsys):
    def fake_prepare(workbook, pipeline_dir, input_dir=None, outdir=None, site_overrides=None):
        return launcher.Launch(params={"outdir": str(tmp_path), "fasta": "/genome.fa"},
                               profile="apptainer", work_dir=None, notes=[])

    monkeypatch.setattr(launcher, "prepare", fake_prepare)
    for argv in (["run", "wb.xlsx", "--resume", "--dry-run"],
                 ["run", "wb.xlsx", "-resume", "--dry-run", "--", "-resume"]):
        assert launcher.main(argv) == 0
        command = capsys.readouterr().err.strip().splitlines()[-1].split()
        assert command[0] == "nextflow" and command.count("-resume") == 1, command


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
    # the workbook's sample order goes along, for the report's default order
    from epidex.samplesheet import read_workbook, sample_order
    order = launch.report.pop("workbook_sample_order")
    assert order and order == sample_order(read_workbook(wb, PIPELINE / "assets" / "tags"))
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


def _read_settings(path: Path) -> dict:
    import json
    return json.loads("".join(l for l in path.read_text().splitlines(True)
                              if not l.startswith("#")))


def test_report_options_override_the_sheet(tmp_path, monkeypatch):
    """epidex report X.xlsx --gtf PATH: for this render only, the workbook unchanged;
    a relative path is made absolute, since the render runs elsewhere."""
    src = TEMPLATES / "examples" / "ChromaPlex_mixed-genomes_EXP002.xlsx"
    book = openpyxl.load_workbook(src)
    for row in book["Report"].iter_rows(min_row=5):
        if row[0].value == "top_cells":
            row[1].value = 300
    wb = tmp_path / "wb.xlsx"
    book.save(wb)
    out = tmp_path / "results"
    (out / "outs" / "hg38").mkdir(parents=True)
    monkeypatch.chdir(tmp_path)

    argv = ["report", "wb.xlsx", "--gtf", "refs/genes.gtf.gz", "--reference_presets=p.csv",
            "--top_cells", "500", "--rasterize_plots", "--local"]
    rest, given = launcher.take_report_options(argv, PIPELINE)
    assert rest == ["report", "wb.xlsx", "--local"]
    assert given == {"gtf": "refs/genes.gtf.gz", "reference_presets": "p.csv",
                     "top_cells": "500", "rasterize_plots": "TRUE"}
    with pytest.raises(ValueError, match="--gtf needs a value"):
        launcher.take_report_options(["report", "wb.xlsx", "--gtf"], PIPELINE)

    _, _, notes = launcher.report_command(wb, PIPELINE, str(out), "local", given)
    written = _read_settings(out / "pipeline_info" / "report_settings.yml")
    assert written["workbook_sample_order"]           # the default order, from the workbook
    assert written["gtf"] == str(tmp_path.resolve() / "refs" / "genes.gtf.gz")
    assert written["reference_presets"] == str(tmp_path.resolve() / "p.csv")
    assert written["top_cells"] == 500 and written["rasterize_plots"] is True
    assert any("gtf = " in n and "(command line)" in n for n in notes)
    # one per genome; an empty value is the default again (the sheet's 300 dropped)
    launcher.report_command(wb, PIPELINE, str(out), "local",
                            {"gtf": "hg38=/a.gtf; mm10=b.gtf", "top_cells": ""})
    written = _read_settings(out / "pipeline_info" / "report_settings.yml")
    assert written["gtf"] == {"hg38": "/a.gtf", "mm10": str(tmp_path.resolve() / "b.gtf")}
    assert "top_cells" not in written
    # the workbook itself is unchanged
    assert launcher.read_sheet_values(wb, launcher.REPORT_SHEET).get("gtf") is None

    # through main: the options reach the settings file, nothing reaches Nextflow
    assert launcher.main(argv[:2] + ["--dry-run", "--local", "--outdir", str(out),
                                     "--top_cells", "700"]) == 0
    assert _read_settings(out / "pipeline_info" / "report_settings.yml")["top_cells"] == 700
    with pytest.raises(SystemExit):
        launcher.main(["report", "wb.xlsx", "--top_cell", "5"])
    with pytest.raises(SystemExit):
        launcher.main(["report", "wb.xlsx", "--", "-stub"])


def test_workbook_set_reaches_every_sheet(tmp_path):
    """epidex workbook --set: each value on the sheet that has it, checked first;
    a name on two sheets (gtf) needs the sheet named."""
    src = TEMPLATES / "examples" / "ChromaPlex_mixed-genomes_EXP002.xlsx"
    wb = tmp_path / "wb.xlsx"
    wb.write_bytes(src.read_bytes())
    sort = launcher.sort_set_values

    given = sort(["profile=local", "mapq_threshold=20", "report.gtf=/g.gtf.gz",
                  "pipeline.gtf=/p.gtf.gz", "reference_presets=/p.csv", "top_cells=300"],
                 PIPELINE)
    assert given == {"site": {"profile": "local"},
                     "pipeline": {"mapq_threshold": 20, "gtf": "/p.gtf.gz"},
                     "report": {"gtf": "/g.gtf.gz", "reference_presets": "/p.csv",
                                "top_cells": 300}}
    with pytest.raises(ValueError, match="pipeline.gtf=... or --set report.gtf=..."):
        sort(["gtf=/g.gtf.gz"], PIPELINE)
    with pytest.raises(ValueError, match="did you mean top_cells"):
        sort(["top_cell=3"], PIPELINE)
    with pytest.raises(ValueError, match="no setting 'mapq_threshold'"):
        sort(["report.mapq_threshold=3"], PIPELINE)
    with pytest.raises(ValueError, match="not one of"):
        sort(["tornado_engine=nope"], PIPELINE)
    with pytest.raises(ValueError, match="KEY=VALUE"):
        sort(["gtf"], PIPELINE)

    assert launcher.main(["workbook", str(wb), "--set", "report.gtf=/g.gtf.gz",
                          "--set", "top_cells=300", "--set", "mapq_threshold=20"]) == 0
    report = launcher.read_sheet_values(wb, launcher.REPORT_SHEET)
    assert report["gtf"] == "/g.gtf.gz" and report["top_cells"] == 300
    pipeline = launcher.read_sheet_values(wb, launcher.SETTINGS_SHEET)
    assert pipeline["mapq_threshold"] == 20 and pipeline.get("gtf") is None
    # an empty value clears it again
    assert launcher.main(["workbook", str(wb), "--set", "report.gtf="]) == 0
    assert launcher.read_sheet_values(wb, launcher.REPORT_SHEET).get("gtf") is None
    assert launcher.main(["workbook", str(wb), "--set", "gtf=/x"]) == 1


def test_check_references(tmp_path):
    """Named genomes need reference_dir; each must be a directory with one
    FASTA. Nothing is ever downloaded, and the dry run says so up front."""
    wb = tmp_path / "book.xlsx"
    check = launcher.check_references

    notes, errors = check({"genomes": "hg38,mm10"}, [], wb)
    assert not notes and len(errors) == 1
    assert "reference_dir is not set" in errors[0] and "does not download" in errors[0]
    assert "epidex workbook book.xlsx --set reference_dir=" in errors[0]

    # set elsewhere, where the launcher cannot see: trusted, with a note
    notes, errors = check({"genomes": "hg38"}, ["--site_config", "site.config"], wb)
    assert not errors and "--site_config must set it" in notes[0]

    refs = tmp_path / "refs"
    (refs / "hg38" / "index").mkdir(parents=True)
    (refs / "hg38" / "hg38.fa.gz").write_bytes(b"")
    (refs / "hg38" / "genes.gtf.gz").write_bytes(b"")
    (refs / "hg38" / "index" / "genome.mmi").write_bytes(b"")
    (refs / "mm39").mkdir()
    (refs / "mm39" / "a.fa.gz").write_bytes(b"")
    (refs / "mm39" / "b.fa.gz").write_bytes(b"")
    (refs / "empty").mkdir()

    notes, errors = check({"genomes": "hg38", "reference_dir": str(refs)}, [], wb)
    assert not errors
    assert "hg38.fa.gz" in notes[0] and "annotation: genes.gtf.gz" in notes[0]
    assert "blacklist: none" in notes[0] and "index: reused" in notes[0]

    # the reference_dir after -- counts as well
    notes, errors = check({"genomes": "mm10,mm39,empty"}, ["--reference_dir", str(refs)], wb)
    assert len(errors) == 3 and not notes
    assert "no directory" in errors[0] and "genomes in" in errors[0] and "hg38" in errors[0]
    assert "2 files match '*.fa.gz'" in errors[1]
    assert "no FASTA" in errors[2]

    # paths are used as they are; no reference at all is an error
    assert check({"genomes": str(refs / "hg38" / "hg38.fa.gz")}, [], wb) == ([], [])
    assert "does not exist" in check({"genomes": str(tmp_path / "x.fa")}, [], wb)[1][0]
    assert "no reference genome" in check({}, [], wb)[1][0]
    assert check({"fasta": "/some/genome.fa"}, [], wb) == ([], [])
    assert check({}, ["-c", "my.config"], wb) == ([], [])


def test_pipeline_params_without_separator(monkeypatch, tmp_path, capsys):
    """`epidex run X.xlsx --reference_dir DIR`: the pipeline's own parameters
    need no `--`; anything else unknown is still refused, with a hint."""
    names = launcher.pipeline_parameter_names(PIPELINE)
    assert {"reference_dir", "genomes", "keep_intermediates", "container_image"} <= names

    split = launcher.split_pipeline_params
    keep, params = split(["run", "--reference_dir", "/refs", "wb.xlsx", "--dry-run",
                          "--mapq_threshold=10", "--keep_intermediates", "--outdir", "/o"], names)
    assert keep == ["run", "wb.xlsx", "--dry-run", "--outdir", "/o"]
    assert params == ["--reference_dir", "/refs", "--mapq_threshold=10", "--keep_intermediates"]
    assert split(["--max_motif_distance_upstream", "-2"], names | {"max_motif_distance_upstream"}
                 )[1] == ["--max_motif_distance_upstream", "-2"]
    # a value that is itself a flag: passed on as one --name=value
    assert {"tmp_dir", "slurm_tmp_request", "slurm_tmp_max"} <= names
    assert split(["--slurm_tmp_request", "--gres=tmpspace:{size}", "--minimap2_args", "-k 15",
                  "--tmp_dir", "/scratch"], names)[1] == [
        "--slurm_tmp_request=--gres=tmpspace:{size}", "--minimap2_args=-k 15",
        "--tmp_dir", "/scratch"]
    assert split(["--slurm_tmp_request=--tmp={size}"], names)[1] == ["--slurm_tmp_request=--tmp={size}"]

    seen = {}

    def fake_prepare(workbook, pipeline_dir, input_dir=None, outdir=None, site_overrides=None):
        seen["workbook"] = workbook
        return launcher.Launch(params={"outdir": str(tmp_path), "genomes": "hg38"},
                               profile="apptainer", work_dir=None, notes=[])

    monkeypatch.setattr(launcher, "prepare", fake_prepare)
    refs = tmp_path / "refs" / "hg38"
    refs.mkdir(parents=True)
    (refs / "hg38.fa.gz").write_bytes(b"")
    assert launcher.main(["run", "--reference_dir", str(tmp_path / "refs"), "wb.xlsx",
                          "--dry-run", "--", "-resume"]) == 0
    assert seen["workbook"] == Path("wb.xlsx")
    err = capsys.readouterr().err
    assert "genome hg38:" in err and f"--reference_dir {tmp_path / 'refs'} -resume" in err

    with pytest.raises(SystemExit):
        launcher.main(["run", "wb.xlsx", "--refrence_dir", "/x"])
    assert "did you mean --reference_dir?" in capsys.readouterr().err
    with pytest.raises(SystemExit):
        launcher.main(["run", "wb.xlsx", "-stub"])


def test_check_references_gff(tmp_path):
    """A GFF3 is an annotation like a GTF; a GTF beside it wins."""
    refs = tmp_path / "refs"
    (refs / "mm39").mkdir(parents=True)
    (refs / "mm39" / "mm39.fa.gz").write_bytes(b"")
    (refs / "mm39" / "genes.gff3.gz").write_bytes(b"")
    notes, errors = launcher.check_references({"genomes": "mm39", "reference_dir": str(refs)},
                                              [], tmp_path / "book.xlsx")
    assert not errors
    assert "annotation: genes.gff3.gz (GFF3, converted to GTF on first use)" in notes[0]
    (refs / "mm39" / "genes.gtf.gz").write_bytes(b"")
    notes, _ = launcher.check_references({"genomes": "mm39", "reference_dir": str(refs)},
                                         [], tmp_path / "book.xlsx")
    assert "annotation: genes.gtf.gz |" in notes[0]


def test_check_references_zipped_blacklist(tmp_path):
    """A *blacklist*.zip is found like a .bed.gz, and one the pipeline could not
    read stops the run before it starts, found or named outright."""
    import zipfile
    refs = tmp_path / "refs"
    (refs / "hg38").mkdir(parents=True)
    (refs / "hg38" / "hg38.fa.gz").write_bytes(b"")
    with zipfile.ZipFile(refs / "hg38" / "hg38-blacklist.v2.zip", "w") as archive:
        archive.writestr("hg38-blacklist.v2.bed", "chr1\t1\t2\n")
    params = {"genomes": "hg38", "reference_dir": str(refs)}
    notes, errors = launcher.check_references(params, [], tmp_path / "book.xlsx")
    assert not errors
    assert "blacklist: hg38-blacklist.v2.zip" in notes[0]
    with zipfile.ZipFile(refs / "hg38" / "hg38-blacklist.v2.zip", "w") as archive:
        archive.writestr("a.bed", "")
        archive.writestr("b.bed", "")
    _, errors = launcher.check_references(params, [], tmp_path / "book.xlsx")
    assert len(errors) == 1 and "genome 'hg38': blacklist" in errors[0] and "a.bed, b.bed" in errors[0]
    (refs / "hg38" / "hg38-blacklist.v2.zip").unlink()
    broken = tmp_path / "broken.zip"
    broken.write_bytes(b"not a zip")
    _, errors = launcher.check_references(params, ["--blacklist", str(broken)], tmp_path / "book.xlsx")
    assert len(errors) == 1 and str(broken) in errors[0]


def test_site_options_on_the_command_line(tmp_path):
    """`epidex run X.xlsx --profile local --container_engine docker`: Site
    settings that are not pipeline parameters go to the launcher, override the
    sheet, and never reach Nextflow as parameters."""
    site, rest = launcher.take_site_options(
        ["--profile", "local", "--reference_dir", "/refs", "--max_memory=64 GB",
         "--container_engine", "docker"])
    assert site == {"profile": "local", "max_memory": "64 GB", "container_engine": "docker"}
    assert rest == ["--reference_dir", "/refs"]
    with pytest.raises(ValueError, match="--profile needs a value"):
        launcher.take_site_options(["--profile"])
    assert {"profile", "container_engine", "max_cpus"} <= launcher.run_option_names(PIPELINE)

    wb = tmp_path / "wb.xlsx"
    import shutil
    shutil.copy(TEMPLATES / "examples" / "ChromaPlex_one-genome_EXP001.xlsx", wb)
    (tmp_path / "gDNA").mkdir()
    for read in ("R1", "R2"):
        (tmp_path / "gDNA" / f"EXP001_S1_L001_{read}_001.fastq.gz").write_bytes(b"")
    launch = launcher.prepare(wb, PIPELINE, site_overrides={
        "profile": "local", "container_engine": "docker", "max_cpus": "16"})
    assert launch.profile == "docker" and launch.limits == {"cpus": 16}
    assert any("Site settings from the command line" in n for n in launch.notes)
    with pytest.raises(ValueError, match="not one of"):
        launcher.prepare(wb, PIPELINE, site_overrides={"profile": "cluster"})


def test_slurm_tmp_request_auto_is_resolved_for_slurm_only(tmp_path, monkeypatch):
    from epidex import slurm_tmp
    import shutil
    wb = tmp_path / "wb.xlsx"
    shutil.copy(TEMPLATES / "examples" / "ChromaPlex_one-genome_EXP001.xlsx", wb)
    (tmp_path / "gDNA").mkdir()
    for read in ("R1", "R2"):
        (tmp_path / "gDNA" / f"EXP001_S1_L001_{read}_001.fastq.gz").write_bytes(b"")
    asked = []
    monkeypatch.setattr(slurm_tmp, "detect", lambda partition=None: asked.append(partition) or
                        slurm_tmp.TmpRequest("--gres=tmpspace:{size}", "1620G", "found it"))

    launch = launcher.prepare(wb, PIPELINE, site_overrides={"slurm_queue": "long"})
    assert asked == ["long"] and "found it" in launch.notes
    assert launch.params["slurm_tmp_request"] == "--gres=tmpspace:{size}"
    assert launch.params["slurm_tmp_max"] == "1620G"

    launch = launcher.prepare(wb, PIPELINE, site_overrides={"slurm_tmp_max": "50G"})
    assert launch.params["slurm_tmp_max"] == "50G"            # a set ceiling stays
    launch = launcher.prepare(wb, PIPELINE, site_overrides={"slurm_tmp_request": "none"})
    assert launch.params["slurm_tmp_request"] == "none" and len(asked) == 2
    launcher.prepare(wb, PIPELINE, site_overrides={"profile": "local"})
    assert len(asked) == 2                                    # no Slurm, no probe
