"""Build the workbook templates and the filled-in examples.

    python -m epidex.templates [--pipeline-dir DIR]

writes assets/workbooks/*_config_template.xlsx, assets/workbooks/examples/ and
assets/workbooks/sCellgen/ (the ChromaPlex template with sCellgen's standard
DPM panel filled in).
Every workbook is built from the same sheet layout, so the fields sit in the
same rows and order in all of them:

    row 1      title (merged, centred)
    rows 3-6   Experiment, Description, Kit, Kit version
    row 8 on   the kit's tables

    ChromaPlex (and ChromaPlex-Tx)
               Well to sample plate; DPM tag / Target; Sample to genome
               (its sample column filled by formula from the plate)
    bulk ChromaPlex (primary antibodies)
               DPM tag / Target, one table for every sample; Sample to genome
               typed by hand, one sample (= FASTQ pair) per row, with an
               optional FASTQ pattern column
    bulk ChromaFlex (secondary antibodies)
               DPM tag(s) with one column per sample (a DPM can report a
               different target in each); Genome(s) and FASTQ rows

The Site, Pipeline settings and Report sheets are added by
launcher.write_settings_sheets, which also styles the configuration sheet.
"""
from __future__ import annotations

import argparse
import tempfile
from dataclasses import dataclass, field
from pathlib import Path

from .launcher import HEADING_COLOUR, PAIR_ROWS, write_settings_sheets

ROWS = "ABCDEFGH"


@dataclass
class Example:
    """The contents of one configuration sheet."""

    layout: str                       # sc | chromaplex | chromaflex
    file: str
    experiment: str = ""
    kit: str = ""
    kit_version: str = "v1"
    description: str = ""
    plate: dict[str, str] = field(default_factory=dict)          # well -> sample
    dpm: list[tuple[str, str]] = field(default_factory=list)     # (DPM, target)
    genomes: list[str] = field(default_factory=list)             # per unique sample / sample row
    samples: list[str] = field(default_factory=list)             # bulk sample names
    fastq: list[str] = field(default_factory=list)               # bulk FASTQ patterns
    flex: list[tuple[str, list[str]]] = field(default_factory=list)  # (DPMs, target per sample)


def _plate_by_columns(columns: list[str]) -> dict[str, str]:
    """A plate whose 12 columns each hold one sample, in every row."""
    return {f"{r}{c + 1}": sample for c, sample in enumerate(columns) for r in ROWS}


def _unique_in_plate_order(plate: dict[str, str]) -> list[str]:
    wells = [f"{r}{c}" for r in ROWS for c in range(1, 13)]
    return list(dict.fromkeys(plate[w] for w in wells if plate.get(w)))


def build_sheet(example: Example, path: Path) -> None:
    """The configuration sheet alone, saved to `path`."""
    import openpyxl
    from openpyxl.styles import Alignment, Font, PatternFill
    from openpyxl.worksheet.formula import ArrayFormula

    book = openpyxl.Workbook()
    ws = book.active
    flex = example.layout == "chromaflex"
    ws.title = "ChromaFlex configuration" if flex else "ChromaPlex configuration"
    title = {"sc": "ChromaPlex single-cell configuration",
             "chromaplex": "ChromaPlex bulk configuration (primary antibodies)",
             "chromaflex": "ChromaFlex bulk configuration (secondary antibodies)"}[example.layout]
    ws["A1"] = title
    ws["A1"].font = Font(bold=True, size=16)
    ws.merge_cells("A1:M1" if example.layout == "sc" else "A1:H1")
    ws["A1"].alignment = Alignment(horizontal="center", vertical="center")
    ws.row_dimensions[1].height = 28

    explain = Font(italic=True, color="FF595959")
    fields = [
        ("Experiment", example.experiment, "Name of the experiment: part of every file name and cell barcode"),
        ("Description", example.description, "Free text, for your records"),
        ("Kit", example.kit, "Barcoding kit (drop-down)"),
        ("Kit version", example.kit_version, "Version of the kit's barcodes (drop-down)"),
    ]
    for row, (label, value, text) in enumerate(fields, start=3):
        ws.cell(row, 1, label)
        ws.cell(row, 2, value or None)
        ws.cell(row, 3, text).font = explain

    heading = PatternFill("solid", fgColor=HEADING_COLOUR)
    white = Font(bold=True, color="FFFFFFFF")

    def head(cell, text):
        cell.value = text
        cell.fill, cell.font = heading, white

    if example.layout == "sc":
        ws["A8"] = "Well to sample"
        ws["B8"] = "The sample in each well of the barcoding plate (round-1 barcode). Two " \
                   "samples of different species in one well: Sample A;Sample B."
        ws["B8"].font = explain
        for c in range(1, 13):
            ws.cell(9, c + 1, c)
        for i, r in enumerate(ROWS):
            ws.cell(10 + i, 1, r)
            for c in range(1, 13):
                ws.cell(10 + i, c + 1, example.plate.get(f"{r}{c}") or None)
        top = 19
        ws.cell(top, 1, "DPM tag")
        ws.cell(top, 2, "Target")
        ws.cell(top, 4, "Sample to genome")
        head(ws.cell(top, 5), "Genome")
        ws.cell(top, 7, "Samples fill themselves from the plate; type the genome beside "
                        "each (hg38;mm10 for a barnyard or xenograft sample).").font = explain
        ws.cell(top + 1, 4).value = ArrayFormula(
            f"D{top + 1}:D{top + PAIR_ROWS}",
            f'=IFERROR(_xlfn.EXPAND(_xlfn.UNIQUE(_xlfn.TOCOL(B10:M17,1)),{PAIR_ROWS},1,""),"")')
        for i, genome in enumerate(example.genomes):
            ws.cell(top + 1 + i, 5, genome or None)
        for i, (dpm, target) in enumerate(example.dpm):
            ws.cell(top + 1 + i, 1, dpm)
            ws.cell(top + 1 + i, 2, target)
    elif example.layout == "chromaplex":
        top = 8
        ws.cell(top, 1, "DPM tag")
        ws.cell(top, 2, "Target")
        ws.cell(top, 4, "Sample to genome")
        head(ws.cell(top, 5), "Genome")
        ws.cell(top, 6, "FASTQ (optional)")
        ws.cell(top, 8, "One sample per row, each its own FASTQ pair; every sample uses the "
                        "DPM table on the left.").font = explain
        for i, (dpm, target) in enumerate(example.dpm):
            ws.cell(top + 1 + i, 1, dpm)
            ws.cell(top + 1 + i, 2, target)
        for i, sample in enumerate(example.samples):
            ws.cell(top + 1 + i, 4, sample)
            ws.cell(top + 1 + i, 5, (example.genomes[i:i + 1] or [None])[0])
            ws.cell(top + 1 + i, 6, (example.fastq[i:i + 1] or [None])[0])
    else:
        n = max(len(example.samples), 6)
        ws.cell(8, 2, "Sample(s)")
        ws.merge_cells(start_row=8, start_column=2, end_row=8, end_column=1 + n)
        ws.cell(9, 1, "DPM tag(s)")
        for j, sample in enumerate(example.samples):
            ws.cell(9, 2 + j, sample)
        rows = max(len(example.flex), 6)
        for i in range(rows):
            if i < len(example.flex):
                dpms, targets = example.flex[i]
                ws.cell(10 + i, 1, dpms)
                for j, target in enumerate(targets):
                    ws.cell(10 + i, 2 + j, target or None)
        ws.cell(10 + rows, 1, "Genome(s)")
        ws.cell(11 + rows, 1, "FASTQ (optional)")
        for j in range(len(example.samples)):
            ws.cell(10 + rows, 2 + j, (example.genomes[j:j + 1] or [None])[0])
            ws.cell(11 + rows, 2 + j, (example.fastq[j:j + 1] or [None])[0])
        ws.cell(13 + rows, 1, "A row per DPM (or comma-separated DPMs); a column per sample, "
                              "naming the target those DPMs report in that sample.").font = explain

    ws.column_dimensions["A"].width = 24
    for col in "BCDEFGHIJKLM":
        ws.column_dimensions[col].width = 16 if example.layout == "sc" else 20
    if example.layout == "sc":
        ws.column_dimensions["D"].width = 26
    book.calculation.fullCalcOnLoad = True
    book.save(path)


# ------------------------------------------------------------------ content --

DPM_MIXED = [("DPM6D8", "H3K27me3"), ("DPM6B12", "H3K36me3"), ("DPM6C4", "H3K4me3"),
                ("DPM6E5", "H3K9me3"), ("DPM6C12", "H3K4me1"), ("DPM6B7", "H3K27ac"),
                ("DPM6A1", "Free-Adapter")]
DPM_ONE_GENOME = [("DPM6B7", "H3K27ac"), ("DPM6D8", "H3K36me3"), ("DPM6C12", "H3K4me1"),
               ("DPM6C4", "H3K4me3"), ("DPM6B12", "H3K27me3"), ("DPM6F6", "H3K9me3"),
               ("DPM6H1", "LaminB1"), ("DPM6H12", "Rpb1")]
#: sCellgen's standard seven-antibody panel.
DPM_STANDARD_PANEL = [("DPM6D8", "H3K27me3"), ("DPM6B12", "H3K36me3"), ("DPM6C4", "H3K4me3"),
                      ("DPM6E5", "H3K9me3"), ("DPM6C12", "H3K4me1"), ("DPM6B7", "H3K27ac"),
                      ("DPM6H12", "RPB1")]
DPM_BARNYARD = DPM_STANDARD_PANEL
#: The sCellgen template's panel: the standard pairs in target order, without
#: RPB1 (corrected in the workbook by hand on 2026-12-03, commit e37130a).
DPM_SCELLGEN_PANEL = sorted((pair for pair in DPM_STANDARD_PANEL if pair[1] != "RPB1"),
                            key=lambda pair: pair[1])

MIXED_COLUMNS = ["mESC-3+FrA+L", "mESC-6+FrA+L", "mESC-3+FrA", "mESC-6+FrA", "mESC-3", "mESC-6",
                    "K562-3+FrA+L", "K562-6+FrA+L", "K562-3+FrA", "K562-6+FrA", "K562-3", "K562-6"]
BARNYARD_COLUMNS = [s for s in ("mESCs-7x03ug", "mESCs-7x06ug", "mESCs-7x12ug",
                                "K562-7x03ug", "K562-7x06ug", "K562-7x12ug") for _ in (0, 1)]
ONE_GENOME_COLUMNS = [f"tumour-{n}" for n in range(1, 7) for _ in (0, 1)]


def _genomes_for(plate: dict[str, str], genome_of) -> list[str]:
    return [genome_of(sample) for sample in _unique_in_plate_order(plate)]


def examples() -> list[Example]:
    out = []
    plate = _plate_by_columns(ONE_GENOME_COLUMNS)
    out.append(Example(
        "sc", "ChromaPlex_one-genome_EXP001.xlsx", "EXP001", "ChromaPlex",
        description="Six tumour cell lines, one genome", plate=plate, dpm=DPM_ONE_GENOME,
        genomes=_genomes_for(plate, lambda s: "hg38")))

    plate = _plate_by_columns(MIXED_COLUMNS)
    out.append(Example(
        "sc", "ChromaPlex_mixed-genomes_EXP002.xlsx", "EXP002", "ChromaPlex",
        description="mESC (mm10) and K562 (hg38) side by side in every plate row, free "
                    "adapter +/- ligase",
        plate=plate, dpm=DPM_MIXED,
        genomes=_genomes_for(plate, lambda s: "mm10" if s.startswith("mESC") else "hg38")))

    plate = {f"{r}{c}": ("PBMC-donor-1" if r in "ABCD" else "PBMC-donor-2")
             for r in ROWS for c in range(1, 13)}
    out.append(Example(
        "sc", "ChromaPlex_Transcriptomics_EXP003.xlsx", "EXP003-Tx",
        "ChromaPlex-Tx",
        description="PBMCs of two donors, chromatin and transcriptome (gDNA/ and cDNA/); the "
                    "reference needs a GTF",
        plate=plate, dpm=[("DPM6B7", "H3K27ac"), ("DPM6D8", "H3K36me3"), ("DPM6C12", "H3K4me1"),
                          ("DPM6C4", "H3K4me3"), ("DPM6B12", "H3K27me3")],
        genomes=["hg38", "hg38"]))

    # Barnyard: one sample per genome in A1-A2, two samples on hg38;mm10 as a
    # whole (cells of both species named once), the rest single-species.
    plate = _plate_by_columns(BARNYARD_COLUMNS)
    plate["A1"] = plate["A2"] = "mESCs-7x03ug;K562-7x03ug"
    def by_species(sample):
        if ";" in sample:
            return "mm10;hg38"
        if sample.endswith("7x12ug"):
            return "hg38;mm10"
        return "mm10" if sample.startswith("mESC") else "hg38"
    out.append(Example(
        "sc", "ChromaPlex_barnyard_EXP004.xlsx", "EXP004-BY", "ChromaPlex",
        description="Barnyard: the 7x12ug samples hold human and mouse cells (hg38;mm10); "
                    "wells A1-A2 hold two samples, told apart by species",
        plate=plate, dpm=DPM_BARNYARD, genomes=_genomes_for(plate, by_species)))

    out.append(Example(
        "chromaplex", "bulk_ChromaPlex_BULK001.xlsx", "BULK001", "bulkMAbID",
        description="Bulk, primary antibodies: four samples, one antibody panel",
        dpm=[("DPM6D8", "H3K27me3"), ("DPM6C4", "H3K4me3"), ("DPM6B12", "H3K36me3"),
             ("DPM6E5", "H3K9me3")],
        samples=["mESC-7x1ug", "mESC-7x3ug", "K562-7x1ug", "K562-7x3ug"],
        genomes=["mm10", "mm10", "hg38", "hg38"],
        fastq=["S1_L001", "S2_L001", "S3_L001", "S4_L001"]))

    out.append(Example(
        "chromaflex", "bulk_ChromaFlex_BULK002.xlsx", "BULK002", "bulkMAbID_dev",
        description="Bulk, secondary antibodies: one primary per sample, DDR panel",
        samples=["H3K27me3", "FANCD2", "RAD52", "PARP1", "gH2AX", "p-RPA"],
        flex=[("DPM6E5", ["", "", "RAD52-2nd", "PARP1-2nd", "gH2AX-2nd", ""]),
              ("DPM6D8,DPM6F1,DPM6B12", ["H3K27me3-2nd", "FANCD2-2nd", "", "", "", "p-RPA-2nd"])],
        genomes=["hg38"] * 6,
        fastq=["H3K27me3_S1", "FANCD2_S2", "RAD52_S3", "PARP1_S4", "gH2AX_S5", "p-RPA_S6"]))
    return out


TEMPLATES = [
    Example("sc", "ChromaPlex_config_template.xlsx", kit="ChromaPlex"),
    Example("sc", "sCellgen/ChromaPlex_config_template.xlsx", kit="ChromaPlex",
            dpm=DPM_SCELLGEN_PANEL),
    Example("chromaplex", "bulk_ChromaPlex_config_template.xlsx", kit="bulkMAbID"),
    Example("chromaflex", "bulk_ChromaFlex_config_template.xlsx", kit="bulkMAbID"),
]


def build(example: Example, out: Path, pipeline_dir: Path) -> None:
    with tempfile.TemporaryDirectory() as tmp:
        sheet = Path(tmp) / "sheet.xlsx"
        build_sheet(example, sheet)
        write_settings_sheets(sheet, out, pipeline_dir)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="python -m epidex.templates", description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--pipeline-dir", default=str(Path(__file__).resolve().parents[2]))
    args = parser.parse_args(argv)
    pipeline_dir = Path(args.pipeline_dir).resolve()
    target = pipeline_dir / "assets" / "workbooks"
    (target / "examples").mkdir(parents=True, exist_ok=True)
    for example in TEMPLATES:
        (target / example.file).parent.mkdir(parents=True, exist_ok=True)
        build(example, target / example.file, pipeline_dir)
        print(target / example.file)
    for example in examples():
        build(example, target / "examples" / example.file, pipeline_dir)
        print(target / "examples" / example.file)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
