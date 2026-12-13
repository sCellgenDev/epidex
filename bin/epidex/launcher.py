"""Start a run from its workbook, and keep a workbook's settings sheets.

A configuration workbook has up to three sheets:

``... configuration``   the experiment: wells, samples, antibodies, genomes
``Site``                the machine: executor, container, references, limits
``Pipeline settings``   the run: input, outdir, and every pipeline parameter

``epidex run WORKBOOK`` reads all three, checks the workbook and the FASTQs it
points at, writes a params file and starts Nextflow with it. Precedence, last
wins: nextflow.config < workbook < the command line. Only workbook values that
differ from the pipeline's own defaults are passed, so a workbook made for an
older version does not pin defaults that have since changed.

``epidex workbook WORKBOOK`` adds (or refreshes) the two settings sheets, with
the pipeline's current defaults, drop-downs where a setting has fixed choices,
a hover comment on every setting, and every cell locked except the values.
"""
from __future__ import annotations

import argparse
import difflib
import json
import os
import re
import shlex
import subprocess
import sys
import tempfile
import zipfile
from dataclasses import dataclass, field
from pathlib import Path

from .core import zip_bed_member

SITE_SHEET = "Site"
SETTINGS_SHEET = "Pipeline settings"
REPORT_SHEET = "Report"

#: Parameters that are not in the settings sheet: the workbook itself, the
#: test machinery, values Nextflow derives, the Site sheet's own, and the
#: report's (on the Report sheet; report_settings is written by `epidex run`).
NOT_IN_SETTINGS = {"config", "site_config", "test_data_dir", "test_dataset",
                   "container_bind_options", "trace", "report", "timeline",
                   "make_report", "report_settings"}


@dataclass
class Setting:
    key: str
    default: object = None
    kind: str = "str"            # bool | int | float | str | list | choice | path
    choices: list[str] = field(default_factory=list)
    section: str = ""
    description: str = ""
    param: bool = True           # False: not a pipeline parameter (profile, work dir)
    summary: str = ""            # the sheet's "What it does"; default: first sentence


#: The Site sheet: what describes the machine rather than the experiment.
SITE_SETTINGS = [
    Setting("profile", "slurm", "choice", ["slurm", "local", "local-small"], "Executor",
            "Where the tasks run. slurm: every task is a Slurm job. local: on this machine, "
            "within max_cpus/max_memory. local-small: a laptop (8 threads, 16 GB).", param=False),
    Setting("container_engine", "apptainer", "choice", ["apptainer", "singularity", "docker"],
            "Executor", "The container runtime installed here. The pipeline runs every task "
            "from one image.", param=False),
    Setting("slurm_tmp_request", "auto", "str", [], "Executor",
            "How a job asks this cluster for local temporary disk. auto (or empty): found "
            "from what the nodes advertise and checked with sbatch --test-only, nothing "
            "submitted. none: never ask. Or the form itself, with {size} for the size "
            "(e.g. 12G) or {gb} for the bare number: --gres=tmpspace:{size}, "
            "--tmp={size}, --gres=nvme:{gb}. Only the steps that write large temporary "
            "files ask, for what their input needs."),
    Setting("slurm_tmp_max", None, "str", [], "Executor",
            "Ceiling on that request, e.g. '100G'. Empty: with auto, 90 % of the most a "
            "node offers; otherwise no ceiling."),
    Setting("slurm_queue", None, "str", [], "Executor",
            "Slurm partition for -profile slurm. Leave empty: jobs then go to the cluster's "
            "default partition, which is what the task sizes are made for. Name one only when "
            "the site requires it, or for a very large reference that needs a longer partition."),
    Setting("max_cpus", None, "int", [], "Executor",
            "Ceiling on the CPUs of any one task. Empty: no ceiling beyond what the task asks. "
            "On an interactive node set this to what the session was given, since Nextflow "
            "sees the whole node.", param=False),
    Setting("max_memory", None, "str", [], "Executor",
            "Ceiling on the memory of any one task, e.g. '76 GB'. Empty: none.", param=False),
    Setting("max_time", None, "str", [], "Executor",
            "Ceiling on the run time of any one task, e.g. '72h' or '14d'. Empty: none.",
            param=False),
    Setting("work_dir", None, "path", [], "Storage",
            "Nextflow's work directory. Empty: <parent of outdir>/work.", param=False),
    Setting("tmp_dir", None, "path", [], "Storage",
            "A directory to try first for tasks' temporary files. Empty: each task finds "
            "one on the node it runs on (the job's own scratch, else the node's local "
            "disks) with room for what it needs; the work directory only when none has."),
    Setting("reference_dir", None, "path", [], "Storage",
            "The directory with one sub-directory per reference genome. The sub-directory "
            "names are the genome names used in Sample to genome / Well to genome. Each "
            "holds exactly one FASTA (*.fa.gz, *.fasta.gz), optionally one GTF (*.gtf.gz) or "
            "GFF3 (*.gff3.gz, converted to GTF on first use; required for ChromaPlex-Tx, "
            "otherwise used for gene annotation) and "
            "optionally one *blacklist*.bed.gz. The pipeline writes index/ (bgzipped FASTA, "
            ".fai, chrom.sizes, genome.mmi, STAR index) into it on first use and reuses it:\n"
            "  <reference_dir>/\n"
            "  ├── hg38/\n"
            "  │   ├── Homo_sapiens.GRCh38.dna_sm.primary_assembly.fa.gz\n"
            "  │   ├── Homo_sapiens.GRCh38.116.chr.gtf.gz   (optional)\n"
            "  │   ├── hg38-blacklist.v2.bed.gz            (optional)\n"
            "  │   └── index/                              (built by the pipeline)\n"
            "  └── mm10/\n"
            "      └── ...",
            summary="One sub-directory per genome, named as in Sample to genome: "
                    "<reference_dir>/<genome>/ holds one FASTA (*.fa.gz), optionally a GTF or GFF3 and a "
                    "*blacklist*.bed.gz; index/ is built there on first use. Hover for the tree."),
    Setting("index_dir", None, "path", [], "Storage",
            "Where the built indexes are kept and reused. Empty: <reference_dir>/<genome>/index/. "
            "Set it when the reference tree is read-only."),
    Setting("container_image", None, "path", [], "Container",
            "The pipeline image. Empty: $EPIDEX_IMAGE, else epidex-<this pipeline's version>.sif "
            "in the pipeline directory, so a pipeline never runs an image of another version; "
            "the first epidex run downloads that one from the epidex release (checksum "
            "checked) when it is missing. A configured local .sif is used as it is: nothing is "
            "downloaded, pulled or "
            "unpacked. A docker:// or oras:// address is pulled once, by the Nextflow head job, "
            "into <pipeline_dir>/.container_cache (NXF_APPTAINER_CACHEDIR moves it)."),
    Setting("container_binds", [], "list", [], "Container",
            "Extra directories to make visible inside the container, comma separated. The "
            "roots of the input, output, references and image are bound automatically."),
    Setting("email", None, "str", [], "Notification",
            "Address to mail when the run finishes (success or failure). Empty: no mail."),
    Setting("email_on_fail", None, "str", [], "Notification",
            "Address to mail only when the run fails. Empty: the email address, if set."),
]

#: The run's own location, at the top of the settings sheet. input and outdir
#: are left empty in a workbook on purpose: they belong on the command line
#: (`epidex run WORKBOOK --input DIR --outdir DIR`), so one workbook can be run
#: against another copy of the data without editing it.
RUN_SETTINGS = [
    Setting("input", None, "path", [], "Run",
            "Directory holding the library's gDNA/ (and cDNA/) FASTQ directories. Better "
            "given on the command line: epidex run WORKBOOK --input DIR. Empty: the "
            "directory of this workbook."),
    Setting("outdir", None, "path", [], "Run",
            "Where the results go. Better given on the command line: epidex run WORKBOOK "
            "--outdir DIR. Empty: <input>/results."),
    Setting("genomes", None, "str", [], "Run",
            "References to use, comma separated (hg38,mm10). Empty: every genome named in the "
            "workbook's Sample to genome / Well to genome table."),
]
SITE_KEYS = {s.key for s in SITE_SETTINGS}
RUN_KEYS = {s.key for s in RUN_SETTINGS}

#: The Report sheet: whether the QC report is rendered, and the report's own
#: settings (notebooks/R/05-settings.R). Defaults are read from that
#: file, so the sheet follows the notebook. kind "map": one value, or one per
#: genome as "hg38=...; mm10=..." (a list kind's values comma separated).
#: Settings the run fills in itself (run_dir, genome, experiment, pipeline_dir,
#: container_image) are not on the sheet.
REPORT_SETTINGS = [
    Setting("make_report", False, "bool", [], "Report",
            "Render the QC report (one HTML per genome) into <outdir>/report/ when the run "
            "has finished. FALSE: no report.", summary="Render the QC report when the run "
            "has finished (one HTML per genome in <outdir>/report/)."),
    Setting("theme_preset", None, "choice", ["report", "presentation", "print"], "Report",
            "Figure styling: report (screen), presentation (larger text), print."),
    Setting("rasterize_plots", None, "bool", [], "Report",
            "FALSE: vector (SVG) figures with selectable text. TRUE: every figure a PNG at "
            "figure_dpi (larger file)."),
    Setting("figure_dpi", None, "int", [], "Report", "PNG resolution, when rasterize_plots is TRUE."),
    Setting("gtf", None, "map", [], "Annotation",
            "Gene annotation (GTF) for the gene track under the coverage tracks, and for "
            "finding gene symbols in track_regions. One path for every genome, or one per "
            "genome: hg38=/refs/hg38/genes.gtf.gz; mm10=/refs/mm10/genes.gtf.gz. Empty: the "
            "tracks are drawn without a gene track (and gene symbols cannot be used as regions).",
            summary="GTF for the gene track: one path, or hg38=/path; mm10=/path. Empty: "
                    "tracks without genes."),
    Setting("reference_presets", None, "path", [], "Annotation",
            "CSV of reference tracks, peaks and region sets per genome and epitope (see "
            "notebooks/reference_presets_template.csv and presets/). Empty: no FRiP, "
            "reference correlations or tornado plots; the run's own tracks are still correlated."),
    Setting("cell_types", None, "map", [], "Annotation",
            "Cell type of the samples, matched against the presets' sample column: one name "
            "for every sample (mESCs), or sampleA=mESCs; sampleB=K562. Empty: a sample's type "
            "is its name."),
    Setting("sample_filter", None, "list", [], "Samples",
            "Only these samples, comma separated. Empty: every sample."),
    Setting("sample_order", None, "list", [], "Samples",
            "The samples' order in the report's figures, legends and tables, first to last, "
            "comma separated. A sample may carry a display name for the report: "
            "SampleB=cells B, SampleA (the outputs keep their names). Samples not named "
            "follow in the workbook's order. Empty: the workbook's order (a plate's samples "
            "from well A1 on, a side-by-side workbook's sample columns left to right).",
            summary="Sample order in the report, optionally with display names: "
                    "SampleB=cells B, SampleA. Empty: the workbook's order."),
    Setting("cell_method", None, "choice", ["auto", "inflection", "gmm", "whitelist", "threshold"],
            "Cells", "How the report calls cells per sample: auto (= inflection, the steepest "
            "point of the barcode-rank curve), gmm (a three-component mixture), whitelist (the "
            "pipeline's own cells), threshold (min_unique_per_cell)."),
    Setting("min_unique_per_cell", None, "int", [], "Cells",
            "threshold method: unique fragments a cell needs; also the fallback for a curve too "
            "short to fit."),
    Setting("max_unique_per_cell", None, "int", [], "Cells",
            "Optional ceiling on top of any method: more unique fragments is not a cell."),
    Setting("top_cells", None, "int", [], "Cells",
            "Cells per sample drawn in the single-cell matrices and used for FRiP."),
    Setting("duplet_fdr", None, "float", [], "Cells",
            "False discovery rate of the co-travelling test: a link (a barcode and one "
            "next-round barcode) is flagged when more barcodes went along it than a random "
            "split allows."),
    Setting("duplet_min_reads", None, "int", [], "Cells",
            "Barcodes with fewer reads are not counted by the co-travelling test."),
    Setting("duplet_deep_mads", None, "float", [], "Cells",
            "A cell is unusually deep above its sample's median by this many median absolute "
            "deviations (log scale): a clump that kept one barcode through all rounds."),
    Setting("track_regions", None, "maplist", [], "Regions and tracks",
            "Regions for the coverage tracks: chromosomes (chr1), regions "
            "(chr11:95000000-98000000) and gene symbols (SOX2, needs gtf), comma separated; per "
            "genome as hg38=chr1,SOX2; mm10=chr19."),
    Setting("region_flank", None, "int", [], "Regions and tracks",
            "Bases either side of a gene symbol in track_regions."),
    Setting("matrix_regions", None, "maplist", [], "Regions and tracks",
            "Regions for the single-cell matrices, as track_regions."),
    Setting("bin_size", None, "int", [], "Regions and tracks",
            "Bin size of the single-cell matrices. Empty: adapted to the depth of the library."),
    Setting("matrix_ligation", None, "choice", ["all", "homotone", "heterotone"],
            "Regions and tracks", "Which ligation view the single-cell matrices show."),
    Setting("ligation_views", None, "list", [], "Regions and tracks",
            "Ligation views given a tab in the tracks, correlation, FRiP and tornado sections. "
            "Empty: every view the run produced."),
    Setting("track_scale", None, "choice", ["epitope", "track"], "Regions and tracks",
            "epitope: the tracks of one epitope share a 0-1 axis; track: each its own maximum."),
    Setting("track_sparse_fraction", None, "float", [], "Regions and tracks",
            "A track with fewer than this fraction of the unique reads of its epitope's largest "
            "library does not set the epitope's scale."),
    Setting("epitope_pairing", None, "bool", [], "Regions and tracks",
            "Draw the epitope-pairing section (which epitopes ligated together)."),
    Setting("correlation_bin_size", None, "int", [], "Correlation",
            "Bin size for the track correlations. Empty: the run's bin_size (10 kb)."),
    Setting("correlation_chroms", None, "maplist", [], "Correlation",
            "Chromosomes for the correlations, comma separated. Empty: the standard chromosomes."),
    Setting("tornado_bin_size", None, "int", [], "Tornado plots",
            "Resolution the tornado tracks are rebuilt at (bp)."),
    Setting("tornado_flank", None, "int", [], "Tornado plots", "Bases either side of the anchor."),
    Setting("tornado_body", None, "int", [], "Tornado plots", "Scaled body length for scaled region sets."),
    Setting("tornado_max_regions", None, "int", [], "Tornado plots",
            "Regions per region set, randomly subsampled; 0 = every region."),
    Setting("tornado_summary", None, "str", [], "Tornado plots",
            "Summary profile: tmeanNN (mean after dropping the top NN%), sum, mean, median or pNN."),
    Setting("tornado_rows", None, "choice", ["regions", "epitopes"], "Tornado plots",
            "regions: region sets as rows; epitopes: transposed."),
    Setting("tornado_engine", None, "choice", ["epidex", "deepTools"], "Tornado plots",
            "How the tornado matrices are computed. epidex: from the bigWigs' intervals, "
            "seconds per matrix. deepTools: computeMatrix, minutes per matrix on wide "
            "windows. Both give the same numbers (to float32 rounding)."),
    Setting("fastq_r1", None, "path", [], "Raw reads",
            "R1 FASTQ (file, glob or directory) for the read-structure panels. Empty: the "
            "FASTQs the run used."),
    Setting("fastq_r2", None, "path", [], "Raw reads", "R2 FASTQ, as fastq_r1."),
    Setting("fastq_sample_size", None, "int", [], "Raw reads", "Read pairs drawn in the read-structure panels."),
    Setting("fastq_skip", None, "int", [], "Raw reads", "Reads skipped at the start of the FASTQ first."),
    Setting("threads", None, "int", [], "Advanced",
            "Threads for the report's own tools. Empty: the job's CPUs (4)."),
]
REPORT_KEYS = {s.key for s in REPORT_SETTINGS}


def _r_literal(text: str):
    """A value of the MABID_DEFAULTS list in R/05-settings.R."""
    text = text.strip().rstrip(",").strip()
    if text == "NULL":
        return None
    if text in ("TRUE", "FALSE"):
        return text == "TRUE"
    if text.startswith("c(") and text.endswith(")"):
        return [_r_literal(x) for x in re.findall(r'"[^"]*"|[^,\s]+', text[2:-1])]
    if text[:1] == '"' and text[-1:] == '"':
        return text[1:-1]
    try:
        number = float(text)
        return int(number) if number.is_integer() and "." not in text else number
    except ValueError:
        return text


def report_settings(pipeline_dir: Path) -> list[Setting]:
    """REPORT_SETTINGS with the notebook's own defaults (R/05-settings.R)."""
    from dataclasses import replace as _replace
    defaults: dict = {}
    source = pipeline_dir / "notebooks" / "R" / "05-settings.R"
    if source.exists():
        for line in source.read_text(encoding="utf-8").splitlines():
            code = line.split("#", 1)[0]
            m = re.match(r"\s*(\w+)\s*=\s*(.+?)\s*$", code)
            if m and m.group(1) in REPORT_KEYS:
                defaults[m.group(1)] = _r_literal(m.group(2))
    out = []
    for s in REPORT_SETTINGS:
        default = s.default if s.key == "make_report" else defaults.get(s.key)
        if default == "":
            default = None
        out.append(_replace(s, default=default))
    return out


def _report_value(setting: Setting, value):
    """A parsed Report-sheet cell as the YAML the notebook reads."""
    if setting.kind not in ("map", "maplist") or value is None:
        return value
    text = str(value).strip()
    split = (lambda v: [x.strip() for x in v.split(",") if x.strip()]) if setting.kind == "maplist" \
        else (lambda v: v.strip())
    if "=" in text:
        out = {}
        for part in text.split(";"):
            if "=" not in part:
                raise ValueError(f"{setting.key}: {part.strip()!r} is not genome=value "
                                 f"(write hg38=...; mm10=...)")
            key, _, val = part.partition("=")
            out[key.strip()] = split(val)
        return out
    return split(text)


# ---------------------------------------------------------------- defaults --

def _split_comment(line: str) -> tuple[str, str]:
    """`x = 'a//b'  // note` -> ("x = 'a//b'", "note"), honouring quotes."""
    quote = None
    for i, ch in enumerate(line):
        if quote:
            if ch == quote:
                quote = None
        elif ch in "'\"":
            quote = ch
        elif line.startswith("//", i):
            return line[:i].rstrip(), line[i + 2:].strip()
    return line.rstrip(), ""


def _literal(text: str):
    """A Groovy literal from nextflow.config as a Python value."""
    text = text.strip()
    if text == "null":
        return None
    if text in ("true", "false"):
        return text == "true"
    if text.startswith("[") and text.endswith("]"):
        inner = text[1:-1].strip()
        return [_literal(x) for x in re.findall(r"'[^']*'|\"[^\"]*\"|[^,\s]+", inner)] if inner else []
    if text[:1] in "'\"" and text[-1:] == text[:1]:
        return text[1:-1]
    try:
        return int(text)
    except ValueError:
        pass
    try:
        return float(text)
    except ValueError:
        return text


def pipeline_settings(pipeline_dir: Path) -> list[Setting]:
    """Every parameter of nextflow.config's params block, with its default,
    section, choices (from a `// a | b | c` comment) and documentation."""
    docs = _parameter_docs(pipeline_dir / "assets" / "parameters.md")
    out: list[Setting] = []
    section = "Basic"
    in_params = False
    # conf/overrides.config declares the settings that are derived unless set
    # (chunk_size, adapter_clip_length): Advanced, after nextflow.config's own.
    overrides = pipeline_dir / "conf" / "overrides.config"
    lines = (pipeline_dir / "nextflow.config").read_text(encoding="utf-8").splitlines()
    if overrides.exists():
        lines += ["// ---- Advanced ----"] + overrides.read_text(encoding="utf-8").splitlines()
    for raw in lines:
        line = raw.strip()
        if line.startswith("params {"):
            in_params = True
            continue
        if line.startswith("// ---- Advanced") and not in_params:
            section = "Advanced"
            continue
        if not in_params:
            continue
        if line == "}":
            in_params = False
            continue
        m = re.match(r"//\s*-+\s*([A-Za-z ]+?)\s*-*$", line)
        if m:
            section = m.group(1).strip()
            continue
        code, comment = _split_comment(line)
        m = re.match(r"(\w+)\s*=\s*(.+)$", code)
        if not m:
            continue
        key, value = m.group(1), _literal(m.group(2))
        if key in NOT_IN_SETTINGS or key in SITE_KEYS or key in RUN_KEYS:
            continue
        choices = []
        if re.fullmatch(r"[\w.-]+(\s*\|\s*[\w.-]+)+", comment):
            choices = [c.strip() for c in comment.split("|")]
        kind = ("bool" if isinstance(value, bool) else "int" if isinstance(value, int)
                else "float" if isinstance(value, float) else "list" if isinstance(value, list)
                else "choice" if choices else "str")
        if isinstance(value, str) and "${" in value:
            value = None      # derived from the pipeline's location: leave empty
        out.append(Setting(key, value, kind, choices, section,
                           docs.get(key) or comment))
    return out


def _parameter_docs(path: Path) -> dict[str, str]:
    """`**`name`** (...) -- text` paragraphs of assets/parameters.md, as plain text."""
    if not path.exists():
        return {}
    docs: dict[str, str] = {}
    for para in re.split(r"\n\s*\n", path.read_text(encoding="utf-8")):
        para = para.strip()
        if not para.startswith("**"):
            continue
        # `**`a`** (1), **`b`** (null) — text`: one paragraph can name several.
        parts = re.split(r"\s—\s", para, maxsplit=1)
        names = re.findall(r"\*\*`?(\w+)`?\*\*", parts[0])
        if not names or len(parts) < 2:
            continue
        text = parts[1]
        text = re.sub(r"\s+", " ", text).replace("`", "").replace("**", "").strip()
        for name in names:
            docs.setdefault(name, text[:900] + ("..." if len(text) > 900 else ""))
    # Table rows: | `name` | `default` | what it does |
    for m in re.finditer(r"^\|\s*`(\w+)`\s*\|[^|\n]*\|\s*([^|\n]+?)\s*\|\s*$",
                         path.read_text(encoding="utf-8"), re.M):
        docs.setdefault(m.group(1), m.group(2).replace("`", ""))
    return docs


# ------------------------------------------------------------------ values --

def _display(value) -> object:
    if value is None:
        return None
    if isinstance(value, bool):
        return "TRUE" if value else "FALSE"
    if isinstance(value, list):
        return ", ".join(str(v) for v in value)
    return value


def parse_value(setting: Setting, cell) -> object:
    """A workbook cell as the setting's type. None: the cell is empty."""
    if cell is None or (isinstance(cell, str) and not cell.strip()):
        return None
    if setting.kind == "bool":
        if isinstance(cell, bool):
            return cell
        text = str(cell).strip().lower()
        if text in ("true", "yes", "1"):
            return True
        if text in ("false", "no", "0"):
            return False
        raise ValueError(f"{setting.key}: expected TRUE or FALSE, got {cell!r}")
    if setting.kind == "int":
        return int(float(cell))
    if setting.kind == "float":
        return float(cell)
    if setting.kind == "list":
        return [x.strip() for x in re.split(r"[,;]", str(cell)) if x.strip()]
    if setting.kind in ("map", "maplist"):
        return str(cell).strip()
    text = str(cell).strip()
    if setting.choices and text not in setting.choices:
        raise ValueError(f"{setting.key}: {text!r} is not one of {', '.join(setting.choices)}")
    return text


def read_sheet_values(path: Path, sheet: str) -> dict[str, object]:
    """Setting -> raw cell value, from column A and B of a settings sheet."""
    import openpyxl
    book = openpyxl.load_workbook(path, data_only=True, read_only=True)
    if sheet not in book.sheetnames:
        return {}
    values: dict[str, object] = {}
    for row in book[sheet].iter_rows(min_row=1, max_col=2, values_only=True):
        key = row[0]
        if isinstance(key, str) and re.fullmatch(r"\w+", key.strip()):
            values[key.strip()] = row[1] if len(row) > 1 else None
    return values


# --------------------------------------------------------------- workbook --

#: Colours shared by the three sheets. Headings: dark blue with white text.
#: Values (the cells a user types in): light blue with black text.
HEADING_COLOUR = "FF0070C0"
VALUE_COLOUR = "FF0EAFEC"

#: The Pipeline settings sheet colours each row by its level -- the section
#: it sits in in nextflow.config (`// ---- Basic ---`, ...). Run belongs with
#: Basic. (row tint, section-row tint, legend text)
LEVELS = {
    "Basic": ("E2F0D9", "A9D08E", "what most runs set: outputs, read mode, MAPQ, bin size"),
    "Intermediate": ("FCE4D6", "F4B183", "analysis choices: cut sites, cis rescue, cells, "
                                         "chromosomes, normalisation"),
    "Advanced": ("F8D7DA", "E89A9F", "tool internals and adapters: change only with a reason"),
}
LEVEL_OF_SECTION = {"Run": "Basic"}


def write_settings_sheets(workbook: Path, out: Path, pipeline_dir: Path,
                          site_values: dict | None = None,
                          run_values: dict | None = None,
                          param_values: dict | None = None,
                          report_values: dict | None = None) -> None:
    """Add the Site, Pipeline settings and Report sheets to a copy of a
    workbook, and bring its configuration sheet's styling up to date.

    Values already in the workbook's settings sheets are kept; `*_values`
    override them, an empty string clearing a value. The configuration sheet's
    contents are not changed, only its colours, comments and protection.
    """
    import openpyxl
    from openpyxl.comments import Comment
    from openpyxl.styles import Alignment, Font, PatternFill, Protection
    from openpyxl.worksheet.datavalidation import DataValidation

    # Per sheet: a name can be on two (bin_size is a pipeline and a report setting).
    existing_by_sheet = {name: read_sheet_values(workbook, name)
                         for name in (SITE_SHEET, SETTINGS_SHEET, REPORT_SHEET)}
    book = openpyxl.load_workbook(workbook)
    for name in (SITE_SHEET, SETTINGS_SHEET, REPORT_SHEET):
        if name in book.sheetnames:
            del book[name]
    config = next((book[n] for n in book.sheetnames if "configuration" in n.lower()), None)
    if config is not None:
        style_configuration_sheet(config, pipeline_dir)

    def solid(colour: str) -> PatternFill:
        return PatternFill("solid", fgColor=colour if len(colour) == 8 else "FF" + colour)

    header_font = Font(bold=True, color="FFFFFFFF")
    bold = Font(bold=True)
    left = Alignment(horizontal="left", vertical="top")

    def sheet(title: str, intro: str, groups: list[tuple[str, list[Setting]]], given: dict,
              levels: bool, default_label: str = "Pipeline default"):
        ws = book.create_sheet(title)
        existing = existing_by_sheet.get(title, {})
        ws["A1"] = title
        ws["A1"].font = Font(bold=True, size=14)
        ws["A2"] = intro
        ws["A2"].alignment = Alignment(horizontal="left", wrap_text=True, vertical="top")
        ws.merge_cells("A2:D2")
        ws.row_dimensions[2].height = 48
        if levels:
            for col, (level, (_, strong, _)) in zip("ABC", LEVELS.items()):
                ws[f"{col}3"] = level
                ws[f"{col}3"].fill = solid(strong)
                ws[f"{col}3"].font = bold
                ws[f"{col}3"].alignment = Alignment(horizontal="left")
            ws["D3"] = "  ·  ".join(f"{level}: {text}" for level, (_, _, text) in LEVELS.items())
            ws["D3"].alignment = Alignment(horizontal="left", wrap_text=True, vertical="center")
            ws.row_dimensions[3].height = 30
        for col, text in zip("ABCD", ("Setting", "Value", default_label, "What it does")):
            ws[f"{col}4"] = text
            ws[f"{col}4"].font = header_font
            ws[f"{col}4"].fill = solid(HEADING_COLOUR)
            ws[f"{col}4"].alignment = left
        row = 5
        summaries = []
        for section, settings in groups:
            level = LEVEL_OF_SECTION.get(section, section)
            tint, strong = (LEVELS[level][:2] if levels and level in LEVELS
                            else ("FFFFFF", "D9D9D9"))
            ws[f"A{row}"] = section if section == level or not levels else f"{section} ({level})"
            ws[f"A{row}"].font = bold
            for col in "ABCD":
                ws[f"{col}{row}"].fill = solid(strong)
            row += 1
            for s in settings:
                ws[f"A{row}"] = s.key
                text = f"{s.key}\n\n{s.description}" if s.description else s.key
                comment = Comment(text, "epidex")
                lines = sum(1 + len(line) // 70 for line in text.splitlines())
                comment.width, comment.height = 460, 30 + 16 * lines
                ws[f"A{row}"].comment = comment
                value = given[s.key] if s.key in given else existing.get(s.key, _display(s.default))
                if isinstance(value, str) and not value.strip():
                    value = None
                cell = ws[f"B{row}"]
                cell.value = _display(value) if not isinstance(value, str) else value
                cell.protection = Protection(locked=False)
                cell.fill = solid(VALUE_COLOUR)
                ws[f"C{row}"] = _display(s.default)
                ws[f"D{row}"] = s.summary or ((s.description.split(". ")[0].rstrip(".") + ".")
                                              if s.description else "")
                summaries.append((row, len(str(ws[f"D{row}"].value or ""))))
                for col in "ABC":
                    ws[f"{col}{row}"].alignment = left
                ws[f"D{row}"].alignment = Alignment(horizontal="left", vertical="top", wrap_text=True)
                if levels:
                    for col in "ACD":
                        ws[f"{col}{row}"].fill = solid(tint)
                choices = ["TRUE", "FALSE"] if s.kind == "bool" else s.choices
                if choices:
                    dv = DataValidation(type="list", formula1='"' + ",".join(choices) + '"',
                                        allow_blank=True, showDropDown=False)
                    dv.error = f"Choose one of: {', '.join(choices)}"
                    dv.errorTitle = s.key
                    ws.add_data_validation(dv)
                    dv.add(cell)
                row += 1
            row += 1
        ws.column_dimensions["A"].width = 32
        ws.column_dimensions["B"].width = 48
        ws.column_dimensions["C"].width = 24
        # "What it does" as wide as its longest line up to a screen's width;
        # anything longer wraps, with the row made tall enough to show it.
        width = min(max([n for _, n in summaries] + [40]) + 4, 150)
        ws.column_dimensions["D"].width = width
        for r, n in summaries:
            lines = -(-n // int(width * 1.1))
            if lines > 1:
                ws.row_dimensions[r].height = 15 * lines + 2
        ws.freeze_panes = "A5"
        # Locked: the setting names, defaults and descriptions. Unlocked: the
        # values. No password, so a site can still restructure the sheet.
        ws.protection.sheet = True
        ws.protection.formatColumns = False
        return ws

    def grouped(settings: list[Setting]) -> list[tuple[str, list[Setting]]]:
        groups: dict[str, list[Setting]] = {}
        for s in settings:
            groups.setdefault(s.section, []).append(s)
        return list(groups.items())

    sheet(SITE_SHEET,
          "The machine this workbook runs on: fill it in once per machine and copy it between "
          "workbooks. Edit the blue value cells only; hover over a setting for what it does. "
          "An empty value means the pipeline's default.",
          grouped(SITE_SETTINGS), site_values or {}, levels=False)
    sheet(SETTINGS_SHEET,
          "The pipeline's parameters for this run. Edit the blue value cells only; the row "
          "colour is the level (row 3). An empty value, or one equal to the default, changes "
          "nothing. input and outdir are best given on the command line (epidex run WORKBOOK "
          "--input DIR --outdir DIR), which also overrides anything on this sheet.",
          grouped(RUN_SETTINGS + pipeline_settings(pipeline_dir)),
          {**(run_values or {}), **(param_values or {})}, levels=True)
    sheet(REPORT_SHEET,
          "The QC report: whether it is rendered after the run, and how. Edit the blue value "
          "cells only; an empty value is the report's default (column C). Where a setting can "
          "differ per genome, write hg38=...; mm10=... . epidex run writes the values that "
          "differ from the defaults to <outdir>/pipeline_info/report_settings.yml.",
          grouped(report_settings(pipeline_dir)), report_values or {}, levels=False,
          default_label="Report default")
    book.save(out)


# ------------------------------------------------------- configuration sheet --

#: Hover text for the configuration sheet's labels.
CONFIGURATION_COMMENTS = {
    "Description": "Free text about the experiment, for your own records. It is not used in "
                   "file names or barcodes.",
    "Experiment": "The name of the experiment (library). It becomes part of every output file "
                  "name, is included in every cell barcode (experiment|sample|196294339: the Round 1, "
                  "2 and 3 barcodes, three digits each) "
                  "and ends up in the metadata of the count matrices (h5ad/h5mu obs). Keep it "
                  "short and unique; letters, digits, - and _ are kept as typed, anything else "
                  "(spaces, +, /, |) becomes a dash in file names.",
    "Kit": "The barcoding kit. It selects the tag library in assets/tags/ (barcode sequences, "
           "read layout and plate map). ChromaPlex: single cell, chromatin (gDNA/). "
           "ChromaPlex-Tx: also the cDNA/ library, needs a GTF. bulkMAbID: bulk, one "
           "sample per FASTQ pair -- ChromaPlex (primary antibodies, one DPM table for all "
           "samples) or ChromaFlex (secondary antibodies, a DPM column per sample). Choose from "
           "the drop-down.",
    "Kit version": "The version of the kit's barcodes and read layout (v1 for every kit so "
                   "far). A later kit with other barcodes, other DPMs or more barcoding rounds "
                   "gets a new version, and this field keeps older experiments readable with "
                   "the barcodes they were made with.",
    "FASTQ": "Optional: a part of this sample's FASTQ file names that no other sample's files "
             "contain (e.g. S14, or FANCD2_RUN1), so the files can keep the names the "
             "sequencer gave them. Empty: the files must be named after the sample "
             "(<sample>_S1_L001_R1_001.fastq.gz, optionally prefixed with the experiment). "
             "Several lanes of one sample (L001, L002) may share a pattern.",
    "Well to sample": "The sample in each well of the barcoding plate (rows A-H, columns 1-12). "
                      "Reads are assigned to a sample through the Round 1 barcode of their well. "
                      "Sample names become part of the output file names, are included in the "
                      "cell barcodes (experiment|sample|...) and end up in the metadata of the "
                      "count matrices (obs 'sample'). Keep them short; letters, digits, - and _ "
                      "are kept as typed, anything else becomes a dash in file names. An empty "
                      "well: its reads go to 'undetermined'.",
    "Well to genome": "The reference genome of each well, a directory name under reference_dir "
                      "(hg38, mm10, ...). Use either this plate or the Sample to genome table.",
    "DPM tag": "One row per antibody barcode (DPM): its name as in the tag library (DPM6D8, ...) "
               "and the target (epitope) it reports. Target names appear in file names and as "
               "the modality names of the h5mu. Only the DPMs listed here are used. Rows turn "
               "blue as they are filled in.",
    "Sample to genome": "The reference genome per sample: a directory name under reference_dir "
                        "(hg38, mm10, ...). Single cell: the sample column fills itself from "
                        "the Well to sample plate; type the genome next to each sample. Bulk "
                        "ChromaPlex: type one sample per row (each is its own FASTQ pair). "
                        "Several genomes in one sample or well (barnyard, xenograft): "
                        "hg38;mm10. Leave the genomes empty when every sample uses the same "
                        "reference given with --genomes.",
    "DPM tag(s)": "Bulk layout: one row per DPM, or per comma-separated group of DPMs; one "
                  "column per sample, the sample names in this row. A cell gives the target "
                  "those DPMs report in that sample; blank = not used there. Sample names "
                  "become part of the output file names.",
    "Genome(s)": "The reference genome of each sample column: a directory name under "
                 "reference_dir (hg38, mm10, ...).",
}

#: How far the open-ended tables are prepared (unlocked and conditionally
#: coloured): a plate holds at most 96 samples, and a bulk sheet this many.
PAIR_ROWS = 96
BULK_COLUMNS = 24


def style_configuration_sheet(ws, pipeline_dir: Path) -> None:
    """Colours, hover comments, drop-downs and protection for the
    configuration sheet. Idempotent; values are never changed except for the
    Sample-to-genome formula, which is widened from 12 to 96 samples.

    Headings: dark blue, locked. Values: light blue, unlocked. The DPM and
    Sample-to-genome tables (and the bulk sample block) are coloured by
    conditional formatting, so a row is blue only once it is filled in (plus
    the next empty row, to show where to type).
    """
    from openpyxl.comments import Comment
    from openpyxl.formatting.rule import FormulaRule
    from openpyxl.formatting.formatting import ConditionalFormattingList
    from openpyxl.styles import Font, PatternFill, Protection
    from openpyxl.utils import get_column_letter as L
    from openpyxl.worksheet.datavalidation import DataValidation
    from openpyxl.worksheet.formula import ArrayFormula

    from openpyxl.styles import Alignment

    from .samplesheet import (BLOCKS, FASTQ_LABEL, GENOMES_LABEL, SETTING_KEYS,
                              known_kit_versions, known_kits)

    heading_fill = PatternFill("solid", fgColor=HEADING_COLOUR)
    value_fill = PatternFill("solid", fgColor=VALUE_COLOUR)
    no_fill = PatternFill(fill_type=None)
    unlocked = Protection(locked=False)

    def heading(cell):
        cell.fill = heading_fill
        cell.font = Font(bold=True, color="FFFFFFFF")

    def value(cell, fill=True):
        cell.fill = value_fill if fill else no_fill
        cell.font = Font(bold=cell.font.b, color="FF000000")
        cell.protection = unlocked

    def comment(cell, label):
        text = CONFIGURATION_COMMENTS.get(label)
        if text:
            c = Comment(f"{label}\n\n{text}", "epidex")
            c.width, c.height = 420, 40 + 16 * (len(text) // 60 + 1)
            cell.comment = c

    ws.conditional_formatting = ConditionalFormattingList()
    cf_value = dict(fill=PatternFill(start_color=VALUE_COLOUR, end_color=VALUE_COLOUR,
                                     fill_type="solid"), font=Font(color="FF000000"))
    cf_heading = dict(fill=PatternFill(start_color=HEADING_COLOUR, end_color=HEADING_COLOUR,
                                       fill_type="solid"), font=Font(bold=True, color="FFFFFFFF"))

    labels: dict[str, tuple[int, int]] = {}
    for row in ws.iter_rows():
        for cell in row:
            if isinstance(cell.value, str) and cell.value.strip() not in labels:
                labels[cell.value.strip()] = (cell.row, cell.column)
    has_plate = any(lab in labels for lab, (kind, _) in BLOCKS.items() if kind == "plate")
    kit_cell = version_cell = None

    # Everything left-aligned (numbers too), except the merged title.
    merged_starts = {str(rng).split(":")[0] for rng in ws.merged_cells.ranges}
    for row in ws.iter_rows():
        for cell in row:
            if cell.coordinate == "A1" and "A1" in merged_starts:
                cell.alignment = Alignment(horizontal="center", vertical="center")
                continue
            old = cell.alignment
            cell.alignment = Alignment(horizontal="left", vertical=old.vertical or "top",
                                       wrap_text=old.wrap_text)

    for label, (r, c) in labels.items():
        if label in SETTING_KEYS and c == 1:
            heading(ws.cell(r, c))
            value(ws.cell(r, c + 1))
            comment(ws.cell(r, c), label)
            if label == "Kit":
                kit_cell = ws.cell(r, c + 1)
            if label == "Kit version":
                version_cell = ws.cell(r, c + 1)
        elif label == GENOMES_LABEL:
            continue                      # styled with its DPM tag(s) block
        elif label in BLOCKS:
            kind, _ = BLOCKS[label]
            comment(ws.cell(r, c), label)
            if kind in ("plate", "pairs"):
                heading(ws.cell(r, c))
            if kind == "plate":
                for col in range(c, c + 13):      # the corner cell too
                    heading(ws.cell(r + 1, col))
                rr = r + 2
                while isinstance(ws.cell(rr, c).value, str) and len(ws.cell(rr, c).value.strip()) == 1:
                    heading(ws.cell(rr, c))
                    for col in range(c + 1, c + 13):
                        value(ws.cell(rr, col))
                    rr += 1
            elif label == "DPM tag":
                heading(ws.cell(r, c))
                heading(ws.cell(r, c + 1))
                a, b = L(c), L(c + 1)
                first, last = r + 1, r + PAIR_ROWS
                for rr in range(first, last + 1):
                    for col in (c, c + 1):
                        value(ws.cell(rr, col), fill=False)
                # Filled rows, and the first empty one below them.
                ws.conditional_formatting.add(
                    f"{a}{first}:{b}{last}",
                    FormulaRule(formula=[f'OR(${a}{first}<>"",${b}{first}<>"",${a}{first - 1}<>"")'],
                                **cf_value))
            elif label == "Sample to genome":
                d, e = L(c), L(c + 1)
                first, last = r + 1, r + PAIR_ROWS
                anchor = ws.cell(first, c)
                formula = anchor.value.text if isinstance(anchor.value, ArrayFormula) else None
                if formula and "TOCOL" in formula:
                    m = re.search(r"TOCOL\(([^,()]+)", formula)
                    plate = m.group(1) if m else "B9:M16"
                    anchor.value = ArrayFormula(
                        f"{d}{first}:{d}{last}",
                        f'=IFERROR(_xlfn.EXPAND(_xlfn.UNIQUE(_xlfn.TOCOL({plate},1)),'
                        f'{PAIR_ROWS},1,""),"")')
                fastq = str(ws.cell(r, c + 2).value or "").startswith(FASTQ_LABEL)
                if fastq:
                    heading(ws.cell(r, c + 2))
                    comment(ws.cell(r, c + 2), "FASTQ")
                for rr in range(first, last + 1):
                    key = ws.cell(rr, c)
                    key.fill = no_fill
                    if not formula:                 # a hand-typed table: keys editable
                        key.protection = unlocked
                    value(ws.cell(rr, c + 1), fill=False)
                    if fastq:
                        value(ws.cell(rr, c + 2), fill=False)
                f = L(c + 2)
                if formula:
                    # Filled from the plate: the samples are labels, dark blue.
                    ws.conditional_formatting.add(
                        f"{d}{first}:{d}{last}",
                        FormulaRule(formula=[f'${d}{first}<>""'], **cf_heading))
                    ws.conditional_formatting.add(
                        f"{e}{first}:{e}{last}",
                        FormulaRule(formula=[f'OR(${d}{first}<>"",${e}{first}<>"")'], **cf_value))
                else:
                    # Typed by hand (bulk): every column is input, filled rows
                    # blue plus the first empty one.
                    last_col = f if fastq else e
                    ws.conditional_formatting.add(
                        f"{d}{first}:{last_col}{last}",
                        FormulaRule(formula=[f'OR(${d}{first}<>"",${e}{first}<>"",'
                                             f'${d}{first - 1}<>"")'], **cf_value))
            elif kind == "samples":
                _style_bulk_block(ws, r, c, labels, heading, value, comment, cf_value)

    if version_cell is not None:
        kit_name = str(kit_cell.value or "") if kit_cell is not None else ""
        versions = (known_kit_versions(pipeline_dir / "assets" / "tags", kit_name)
                    if kit_name else []) or ["v1"]
        for dv in list(ws.data_validations.dataValidation):
            if version_cell.coordinate in dv.sqref:
                ws.data_validations.dataValidation.remove(dv)
        dv = DataValidation(type="list", formula1='"' + ",".join(versions) + '"', allow_blank=True)
        dv.error, dv.errorTitle = f"Choose one of: {', '.join(versions)}", "Kit version"
        ws.add_data_validation(dv)
        dv.add(version_cell)

    if kit_cell is not None:
        kits = sorted(known_kits(pipeline_dir / "assets" / "tags"))
        kits = [k for k in kits if k.lower().startswith("bulk") != has_plate] or kits
        for dv in list(ws.data_validations.dataValidation):
            if kit_cell.coordinate in dv.sqref:
                ws.data_validations.dataValidation.remove(dv)
        dv = DataValidation(type="list", formula1='"' + ",".join(kits) + '"', allow_blank=False)
        dv.error, dv.errorTitle = f"Choose one of: {', '.join(kits)}", "Kit"
        ws.add_data_validation(dv)
        dv.add(kit_cell)

    # Locked: headings, labels, explanations and the formula. No password.
    ws.protection.sheet = True
    ws.protection.formatColumns = False
    ws.protection.formatRows = False
    ws.protection.insertRows = False
    ws.protection.deleteRows = False


def _style_bulk_block(ws, r, c, labels, heading, value, comment, cf_value) -> None:
    """The bulk layout: sample names along row r, DPM rows below, a Genome(s) row."""
    from openpyxl.formatting.rule import FormulaRule
    from openpyxl.utils import get_column_letter as L

    from .samplesheet import FASTQ_LABEL, GENOMES_LABEL

    heading(ws.cell(r, c))
    if "Sample(s)" in labels:
        sr, sc = labels["Sample(s)"]
        heading(ws.cell(sr, sc))
    g = labels.get(GENOMES_LABEL)
    fq = next((pos for lab, pos in labels.items() if lab.startswith(FASTQ_LABEL) and pos[1] == c), None)
    # The DPM rows run up to the Genome(s) row (the reader stops there or at the
    # first empty row); more DPMs: insert rows above it.
    last_dpm_row = max(r + 1, g[0] - 1) if g and g[0] > r else r + PAIR_ROWS // 4
    col0, col1 = L(c + 1), L(c + BULK_COLUMNS)
    a = L(c)
    for col in range(c + 1, c + BULK_COLUMNS + 1):
        value(ws.cell(r, col), fill=False)
    # Sample names: filled columns and the next empty one.
    ws.conditional_formatting.add(
        f"{col0}{r}:{col1}{r}",
        FormulaRule(formula=[f'OR({col0}{r}<>"",{L(c)}{r}<>"")'], **cf_value))
    for rr in range(r + 1, last_dpm_row + 1):
        for col in range(c, c + BULK_COLUMNS + 1):
            value(ws.cell(rr, col), fill=False)
    ws.conditional_formatting.add(
        f"{a}{r + 1}:{a}{last_dpm_row}",
        FormulaRule(formula=[f'OR(${a}{r + 1}<>"",${a}{r}<>"")'], **cf_value))
    ws.conditional_formatting.add(
        f"{col0}{r + 1}:{col1}{last_dpm_row}",
        FormulaRule(formula=[f'AND(${a}{r + 1}<>"",{col0}${r}<>"")'], **cf_value))
    for pos, label in ((g, GENOMES_LABEL), (fq, "FASTQ")):
        if not pos:
            continue
        heading(ws.cell(*pos))
        comment(ws.cell(*pos), label)
        for col in range(c + 1, c + BULK_COLUMNS + 1):
            value(ws.cell(pos[0], col), fill=False)
        ws.conditional_formatting.add(
            f"{col0}{pos[0]}:{col1}{pos[0]}",
            FormulaRule(formula=[f'{col0}${r}<>""'], **cf_value))


# ---------------------------------------------------------------------- run --

@dataclass
class Launch:
    params: dict
    profile: str
    work_dir: str | None
    notes: list[str]
    limits: dict = field(default_factory=dict)
    #: The report's settings that differ from its defaults (Report sheet).
    report: dict = field(default_factory=dict)


def _limit(key: str, value) -> str:
    """A Site limit as a Nextflow literal: 76 GB -> 76.GB, 14d -> 14.d."""
    if key == "cpus":
        return str(int(value))
    m = re.fullmatch(r"\s*([\d.]+)\s*([A-Za-z]+)\s*", str(value))
    if not m:
        raise ValueError(f"max_{key}: cannot read {value!r} (examples: 76 GB, 72h, 14d)")
    unit = m.group(2)
    unit = unit.upper() if key == "memory" else unit.lower()
    return f"{m.group(1)}.{unit}"


def limits_config(limits: dict) -> str:
    """process.resourceLimits for a -c file: applied after the pipeline's
    profiles, so it is what clamps every task."""
    body = ", ".join(f"{k}: {_limit(k, v)}" for k, v in limits.items())
    return ("// Written by `epidex run` from the workbook's Site sheet.\n"
            f"process.resourceLimits = [ {body} ]\n")


def prepare(workbook: Path, pipeline_dir: Path, input_dir: str | None = None,
            outdir: str | None = None, site_overrides: dict[str, str] | None = None) -> Launch:
    """Everything Nextflow needs from a workbook, after checking it.

    input and outdir: the command line's, else the Pipeline settings sheet's,
    else the workbook's directory and <input>/results (with a NOTE).
    """
    from .samplesheet import convert, read_workbook, sample_order, split_multi

    workbook = workbook.resolve()
    notes: list[str] = []
    site_raw = read_sheet_values(workbook, SITE_SHEET)
    run_raw = read_sheet_values(workbook, SETTINGS_SHEET)
    if not site_raw and not run_raw:
        notes.append("the workbook has no Site or Pipeline settings sheet: "
                     "pipeline defaults throughout")

    params: dict = {"config": str(workbook)}
    site = {s.key: parse_value(s, site_raw.get(s.key)) for s in SITE_SETTINGS}
    # `epidex run X.xlsx --profile local`: the command line wins over the sheet.
    by_key = {s.key: s for s in SITE_SETTINGS}
    for key, value in (site_overrides or {}).items():
        site[key] = parse_value(by_key[key], value)
    if site_overrides:
        notes.append("Site settings from the command line: "
                     + ", ".join(f"{key} = {value}" for key, value in site_overrides.items()))
    for s in SITE_SETTINGS:
        if s.param and site[s.key] not in (None, []):
            params[s.key] = site[s.key]
    if (site["profile"] or "slurm") == "slurm" and str(site["slurm_tmp_request"] or "auto") == "auto":
        from .slurm_tmp import detect
        found = detect(site["slurm_queue"])
        notes.append(found.reason)
        params["slurm_tmp_request"] = found.request or "none"
        if found.ceiling and not site["slurm_tmp_max"]:
            params["slurm_tmp_max"] = found.ceiling

    run = {s.key: parse_value(s, run_raw.get(s.key)) for s in RUN_SETTINGS}
    params["input"] = str(Path(input_dir or run["input"] or workbook.parent).resolve())
    if not (input_dir or run["input"]):
        notes.append(f"no --input given: reading FASTQs from the workbook's directory "
                     f"{params['input']}")
    params["outdir"] = str(Path(outdir or run["outdir"] or Path(params["input"]) / "results").resolve())
    if not (outdir or run["outdir"]):
        notes.append(f"no --outdir given: writing results to {params['outdir']}")

    changed = []
    for s in pipeline_settings(pipeline_dir):
        value = parse_value(s, run_raw.get(s.key))
        if value is None or value == s.default:
            continue
        params[s.key] = value
        changed.append(f"{s.key} = {value!r} (default {s.default!r})")
    if changed:
        notes.append("settings that differ from nextflow.config:\n    " + "\n    ".join(changed))

    # The Report sheet: make_report is a pipeline parameter, the rest goes to
    # the report's settings file.
    report, make_report, report_changed = read_report_sheet(workbook, pipeline_dir)
    if make_report is not None:
        params["make_report"] = make_report
    if report_changed:
        notes.append("report settings that differ from its defaults:\n    "
                     + "\n    ".join(report_changed))

    # The workbook, the FASTQs and the genomes are checked here, before
    # anything is submitted: a typo costs seconds rather than a queue wait.
    parsed = read_workbook(workbook, pipeline_dir / "assets" / "tags")
    # The report lists the samples as the workbook does (its sample_order setting
    # can change that); the run itself does not record the order for bulk.
    report["workbook_sample_order"] = sample_order(parsed)
    if run["genomes"]:
        params["genomes"] = run["genomes"]
    else:
        named = list(parsed.well_to_genome.values()) + [s.genome for s in parsed.samples]
        genomes = sorted({g for value in named for g in split_multi(value)})
        if genomes:
            params["genomes"] = ",".join(genomes)
            notes.append(f"genomes from the workbook: {params['genomes']}")
    with tempfile.TemporaryDirectory() as tmp:
        rows = convert([workbook], Path(tmp) / "samplesheet.csv", config_dir=tmp,
                       tag_library_dir=pipeline_dir / "assets" / "tags",
                       data_dir=params["input"])
    notes.append(f"{len(rows)} FASTQ pair(s) found and matched to the workbook")
    # Several pairs of one library (lanes, or a re-sequencing) are one library.
    lanes: dict[tuple[str, str], int] = {}
    for row in rows:
        key = (row["sample"], row["modality"])
        lanes[key] = lanes.get(key, 0) + 1
    for (sample, modality), count in lanes.items():
        if count > 1:
            notes.append(f"{sample} {modality}: {count} FASTQ pairs (lanes of one run) "
                         f"are read as one library")

    # `local` is Nextflow's default executor, not a profile of its own.
    executor = site["profile"] or "slurm"
    profile = ",".join([site["container_engine"] or "apptainer"] +
                       ([executor] if executor != "local" else []))
    limits = {k: site[f"max_{k}"] for k in ("cpus", "memory", "time") if site[f"max_{k}"]}
    return Launch(params=params, profile=profile, work_dir=site["work_dir"], notes=notes,
                  limits=limits, report=report)


def read_report_sheet(workbook: Path, pipeline_dir: Path,
                      overrides: dict[str, str] | None = None) -> tuple[dict, object, list[str]]:
    """The Report sheet: the report's settings that differ from its defaults,
    make_report (None when left at its default), and a line per change.
    pipeline_dir always: the report reads the kit's plate map from it.
    overrides: values given on the command line (epidex report --gtf PATH),
    as typed; they replace the sheet's, an empty one restoring the default."""
    report_raw = read_sheet_values(workbook, REPORT_SHEET)
    overrides = overrides or {}
    report: dict = {"pipeline_dir": str(pipeline_dir)}
    make_report = None
    changed = []
    for s in report_settings(pipeline_dir):
        given = s.key in overrides
        value = _report_value(s, parse_value(s, overrides[s.key] if given
                                             else report_raw.get(s.key)))
        if given:
            value = _absolute_paths(s, value)
        if value is None or value == s.default:
            continue
        if s.key == "make_report":
            make_report = value
        else:
            report[s.key] = value
        changed.append(f"{s.key} = {value!r}" + ("  (command line)" if given else ""))
    return report, make_report, changed


#: Report settings that hold file paths, besides kind "path" (gtf may be one
#: path per genome).
_REPORT_PATH_MAPS = {"gtf"}


def _absolute_paths(setting: Setting, value):
    """A path given on the command line, made absolute against the current
    directory: the report renders elsewhere (a Slurm job, the image), and only
    absolute paths are bound into the container."""
    if value is None or not (setting.kind == "path" or setting.key in _REPORT_PATH_MAPS):
        return value
    if isinstance(value, dict):
        return {genome: str(Path(path).resolve()) for genome, path in value.items()}
    return str(Path(value).resolve())


def take_report_options(argv: list[str], pipeline_dir: Path) -> tuple[list[str], dict[str, str]]:
    """`epidex report WORKBOOK --gtf PATH ...`: take the Report sheet's
    settings out of argv, as {name: value as typed}. A TRUE/FALSE setting with
    no value after it is TRUE. make_report is not one: a render is asked for."""
    settings = {s.key: s for s in report_settings(pipeline_dir) if s.key != "make_report"}
    rest, tokens = split_pipeline_params(argv, set(settings))
    given: dict[str, str] = {}
    i = 0
    while i < len(tokens):
        name, eq, value = tokens[i][2:].partition("=")
        following = tokens[i + 1] if i + 1 < len(tokens) else None
        if not eq and following is not None and not following.startswith("--"):
            value = following
            i += 1
        elif not eq:
            if settings[name].kind != "bool":
                raise ValueError(f"--{name} needs a value, e.g. --{name} VALUE")
            value = "TRUE"
        given[name] = value
        i += 1
    return rest, given


#: `epidex workbook --set SHEET.KEY=VALUE`: the prefix that picks a sheet, for
#: a name that is on two (gtf, bin_size: a pipeline parameter and a report setting).
SET_PREFIXES = {"site": SITE_SHEET, "pipeline": SETTINGS_SHEET, "report": REPORT_SHEET}


def sort_set_values(pairs: list[str], pipeline_dir: Path) -> dict[str, dict[str, str]]:
    """`--set KEY=VALUE` values by sheet: {'site': .., 'pipeline': .., 'report': ..}.
    Each value is checked as its sheet would read it, so a typo or a wrong
    choice is an error here and not at the next run. A name on two sheets
    needs the prefix (report.gtf=PATH or pipeline.gtf=PATH)."""
    settings = {"site": {s.key: s for s in SITE_SETTINGS},
                "pipeline": {s.key: s for s in RUN_SETTINGS + pipeline_settings(pipeline_dir)},
                "report": {s.key: s for s in report_settings(pipeline_dir)}}
    out: dict[str, dict[str, str]] = {sheet: {} for sheet in settings}
    for pair in pairs:
        name, eq, value = pair.partition("=")
        name = name.strip()
        if not eq or not name:
            raise ValueError(f"--set {pair}: expected KEY=VALUE")
        prefix, dot, key = name.partition(".")
        if dot and prefix in settings:
            if key not in settings[prefix]:
                raise ValueError(f"--set {name}: the {SET_PREFIXES[prefix]} sheet has no "
                                 f"setting {key!r}")
            sheets = [prefix]
        else:
            key = name
            sheets = [sheet for sheet in settings if key in settings[sheet]]
        if not sheets:
            names = {k for keys in settings.values() for k in keys}
            close = difflib.get_close_matches(key, names, n=1)
            raise ValueError(f"--set {name}: no such setting"
                             + (f" (did you mean {close[0]}?)" if close else ""))
        if len(sheets) > 1:
            raise ValueError(
                f"--set {name}: {name} is on the "
                + " and the ".join(SET_PREFIXES[sheet] for sheet in sheets)
                + " sheets; say which: " + " or ".join(f"--set {sheet}.{name}=..."
                                                       for sheet in sheets))
        setting = settings[sheets[0]][key]
        checked = parse_value(setting, value)
        if sheets[0] == "report":
            _report_value(setting, checked)
        # Numbers as numbers, so that Excel shows them as such; None clears the cell.
        out[sheets[0]][key] = checked if setting.kind in ("int", "float") else value
    return out


def write_report_settings(report: dict, path: Path) -> Path:
    """report_settings.yml (JSON is YAML: the report reads it with yaml::read_yaml)."""
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("# Written by epidex from the workbook's Report sheet.\n"
                    + json.dumps(report, indent=2) + "\n", encoding="utf-8")
    return path


# ------------------------------------------------------------------ report --
#
# `epidex report WORKBOOK`: render the report again, from the Report sheet as
# it is now, the way the pipeline renders it (lib/Report.groovy): in the
# pipeline image, as a Slurm job of its own or here. With keep_intermediates
# the report cache of the run is still there, so only what the changed
# settings touch is recomputed.

#: report_memory 'auto': as lib/Report.groovy's autoMemory.
REPORT_BASE_GB, REPORT_GB_PER_MILLION, REPORT_FLOOR_GB, REPORT_CAP_GB = 16, 0.1, 16, 256


def report_auto_memory(outdir: Path) -> str:
    """16 GB + 0.1 GB per million reads of the reference with the most, from
    the libraries' tag statistics; within 16-256 GB, rounded up to 4 GB."""
    per_genome: dict[str, int] = {}
    for f in (outdir / "statistics").glob("*.tagstats.yaml"):
        genome = f.name[: -len(".tagstats.yaml")].split("__")[-1]
        reads = sum(int(m.group(1)) for m in re.finditer(r"(?m)^    reads: (\d+)\s*$",
                                                             f.read_text(encoding="utf-8")))
        per_genome[genome] = per_genome.get(genome, 0) + reads
    reads = max(per_genome.values(), default=0)
    gb = REPORT_BASE_GB + REPORT_GB_PER_MILLION * reads / 1e6
    rounded = int(-(-gb // 4) * 4)
    return f"{max(REPORT_FLOOR_GB, min(REPORT_CAP_GB, rounded))}G"


def _roots(paths) -> list[str]:
    """The top-level directories (/groups, /home, ...) of absolute paths."""
    out = []
    for p in paths:
        text = str(p)
        if not text.startswith("/"):
            continue
        parts = [x for x in Path(text).resolve().parts if x != "/"]
        if parts and f"/{parts[0]}" not in out:
            out.append(f"/{parts[0]}")
    return out


def _paths_in(value) -> list[str]:
    if isinstance(value, dict):
        return [p for v in value.values() for p in _paths_in(v)]
    if isinstance(value, list):
        return [p for v in value for p in _paths_in(v)]
    return [value] if isinstance(value, str) and value.startswith("/") else []


def report_command(workbook: Path, pipeline_dir: Path, outdir: str | None = None,
                   executor: str | None = None,
                   overrides: dict[str, str] | None = None) -> tuple[list[str], dict, list[str]]:
    """The render command, how to run it, and notes. Writes report_settings.yml.
    overrides: Report settings from the command line, for this render only
    (the workbook is not changed)."""
    workbook = workbook.resolve()
    notes: list[str] = []
    site_raw = read_sheet_values(workbook, SITE_SHEET)
    run_raw = read_sheet_values(workbook, SETTINGS_SHEET)
    site = {s.key: parse_value(s, site_raw.get(s.key)) for s in SITE_SETTINGS}
    run = {s.key: parse_value(s, run_raw.get(s.key)) for s in RUN_SETTINGS}
    settings = {s.key: (parse_value(s, run_raw.get(s.key)) if parse_value(s, run_raw.get(s.key))
                        is not None else s.default) for s in pipeline_settings(pipeline_dir)}
    out = Path(outdir or run["outdir"] or Path(run["input"] or workbook.parent) / "results").resolve()
    if not (out / "outs").is_dir():
        raise FileNotFoundError(f"{out} has no outs/: give the run's --outdir")

    report, _make_report, changed = read_report_sheet(workbook, pipeline_dir, overrides)
    # The samples in the workbook's order, as epidex run passes them. A workbook
    # that no longer reads is no reason not to render: the report then takes
    # the plate order from the run's adapter config, or sorts by name.
    from .samplesheet import read_workbook, sample_order
    try:
        report["workbook_sample_order"] = sample_order(
            read_workbook(workbook, pipeline_dir / "assets" / "tags"))
    except Exception as err:  # the order is a nicety; never a reason not to render
        notes.append(f"sample order not read from the workbook ({err}); the report "
                     f"uses the run's plate order, or sorts the samples by name")
    settings_file = write_report_settings(report, out / "pipeline_info" / "report_settings.yml")
    notes.append(f"report settings written to {settings_file}")
    if changed:
        notes.append("report settings that differ from its defaults:\n    " + "\n    ".join(changed))
    cache = out / "report_cache"
    keep = str(settings.get("keep_intermediates", "false")).lower() == "true"
    notes.append(f"report cache {cache}: " + ("present, reused" if cache.is_dir() else
                                              "absent, everything is computed")
                 + ("" if keep else "; its tornado data removed after a successful render"
                    " (keep_intermediates false), the section and figure caches kept"))

    notebooks = Path(str(settings.get("notebooks_dir") or pipeline_dir / "notebooks")
                     .replace("${projectDir}", str(pipeline_dir)))
    render = ["env", "LANG=C.UTF-8", "LC_ALL=C.UTF-8", "Rscript",
              str((notebooks / "render.R").resolve()), "--run-dir", str(out),
              "--settings", str(settings_file)]
    engine = site["container_engine"] or "apptainer"
    from .image import docker_image
    image = site["container_image"] or os.environ.get("EPIDEX_IMAGE") or (
        docker_image(pipeline_version(pipeline_dir)) if engine == "docker" else
        str(pipeline_dir / f"epidex-{pipeline_version(pipeline_dir)}.sif"))
    roots = _roots([out, notebooks, pipeline_dir, settings_file, image,
                    site["reference_dir"] or ""] + list(site["container_binds"] or [])
                   + _paths_in(report))
    if engine == "docker":
        command = (["docker", "run", "--rm", "-u", f"{os.getuid()}:{os.getgid()}"]
                   + [x for r in roots for x in ("-v", f"{r}:{r}")] + [image] + render)
    else:
        command = [engine, "exec"] + [x for r in roots for x in ("-B", r)] + [image] + render

    executor = executor or ("local" if (site["profile"] or "slurm") != "slurm" else "slurm")
    memory = str(settings.get("report_memory") or "auto")
    # Only the tornado data (tens of GB) goes after a successful render; the
    # section and figure caches stay so the next re-render is fast.
    job = {"executor": executor, "cache": str(cache / "tornado"), "keep_cache": keep,
           "log": str(out / "report" / "render.log"),
           "cpus": int(settings.get("report_cpus") or 4),
           "memory": report_auto_memory(out) if memory == "auto" else memory,
           "time": str(settings.get("report_time") or "4:00:00"),
           "queue": site["slurm_queue"]}
    return command, job, notes


def pipeline_version(pipeline_dir: Path) -> str:
    m = re.search(r"(?m)^\s*version\s*=\s*'([0-9.]+)'", (pipeline_dir / "nextflow.config")
                  .read_text(encoding="utf-8"))
    return m.group(1) if m else "unknown"


def _option_value(args: list[str], name: str) -> str | None:
    """The value of a Nextflow option in the arguments after --."""
    for i, arg in enumerate(args):
        if arg == name and i + 1 < len(args):
            return args[i + 1]
        if arg.startswith(name + "="):
            return arg.split("=", 1)[1]
    return None


#: The options of `epidex run` itself, which argparse handles even where a
#: pipeline parameter has the same name.
_RUN_OPTIONS = {"input", "outdir", "dry-run", "print-command", "pipeline-dir", "help"}


def pipeline_parameter_names(pipeline_dir: Path) -> set[str]:
    """Every parameter the pipeline declares (nextflow.config and
    conf/overrides.config), plus the Site sheet's."""
    names = {s.key for s in SITE_SETTINGS if s.param}
    for config in (pipeline_dir / "nextflow.config", pipeline_dir / "conf" / "overrides.config"):
        if config.exists():
            block = re.search(r"(?ms)^params \{\n(.*?)^\}", config.read_text(encoding="utf-8"))
            if block:
                names |= set(re.findall(r"(?m)^\s*([A-Za-z_]\w*)\s*=", block.group(1)))
    return names


#: Site settings that are not pipeline parameters (the profile, the container
#: engine, the limits): `epidex run` takes them too, for this run only.
SITE_OPTIONS = {s.key for s in SITE_SETTINGS if not s.param}


def run_option_names(pipeline_dir: Path) -> set[str]:
    """Every --name `epidex run` accepts besides its own options."""
    return pipeline_parameter_names(pipeline_dir) | SITE_OPTIONS


#: What may follow -resume as the run to resume: a session ID, or a run name
#: as Nextflow prints them (thirsty_einstein). Anything else after it -- the
#: workbook, an option -- is not its value.
_RESUME_TARGET = re.compile(r"[0-9a-f]{8}(-[0-9a-f]{4}){3}-[0-9a-f]{12}|[a-z]+_[a-z]+")


def take_resume(tokens: list[str]) -> tuple[list[str], list[str]]:
    """Take ``-resume`` / ``--resume`` [run] out of the launcher's own tokens.

    Nextflow's options otherwise go after ``--``; this one is common enough to
    be accepted directly. Returns (the other tokens, the Nextflow options:
    ``['-resume']`` or ``['-resume', RUN]``, or ``[]``)."""
    rest: list[str] = []
    resume: list[str] = []
    i = 0
    while i < len(tokens):
        token = tokens[i]
        name, eq, value = token.partition("=")
        if name in ("-resume", "--resume"):
            following = tokens[i + 1] if i + 1 < len(tokens) else ""
            if not eq and _RESUME_TARGET.fullmatch(following):
                value = following
                i += 1
            resume = ["-resume", value] if value else ["-resume"]
        else:
            rest.append(token)
        i += 1
    return rest, resume


def take_site_options(tokens: list[str]) -> tuple[dict[str, str], list[str]]:
    """Split the Site options (for the launcher) from the pipeline parameters
    (for Nextflow) among the tokens split_pipeline_params took out."""
    site: dict[str, str] = {}
    rest: list[str] = []
    i = 0
    while i < len(tokens):
        token = tokens[i]
        name, _, value = token[2:].partition("=") if token.startswith("--") else ("", "", "")
        if name in SITE_OPTIONS:
            if not value:
                following = tokens[i + 1] if i + 1 < len(tokens) else None
                if following is None or following.startswith("--"):
                    raise ValueError(f"--{name} needs a value, e.g. --{name} "
                                     f"{'local' if name == 'profile' else 'VALUE'}")
                value = following
                i += 1
            site[name] = value
        else:
            rest.append(token)
        i += 1
    return site, rest


#: Parameters whose value is itself a command-line flag ('--gres=tmpspace:{size}',
#: '-k 15'): the word after them is their value even when it starts with a dash,
#: and Nextflow gets them as one --name=value, which it cannot misread as a switch.
_FLAG_VALUED = {"slurm_tmp_request", "minimap2_args"}


def split_pipeline_params(argv: list[str], names: set[str]) -> tuple[list[str], list[str]]:
    """Take `--<parameter> [value]` and `--<parameter>=value` out of argv,
    for the pipeline's own parameters. A parameter with no value after it is
    a switch (Nextflow sets it to true)."""
    keep: list[str] = []
    params: list[str] = []
    i = 0
    while i < len(argv):
        token = argv[i]
        name = token[2:].split("=", 1)[0] if token.startswith("--") else None
        if (name in _FLAG_VALUED and name in names and "=" not in token
                and i + 1 < len(argv)):
            params.append(f"--{name}={argv[i + 1]}")
            i += 2
            continue
        if name and name in names and name not in _RUN_OPTIONS:
            params.append(token)
            following = argv[i + 1] if i + 1 < len(argv) else None
            if ("=" not in token and following is not None
                    and (not following.startswith("-")
                         or re.fullmatch(r"-\d+(\.\d+)?", following))):
                params.append(following)
                i += 1
        else:
            keep.append(token)
        i += 1
    return keep, params


#: How a genome directory is searched: the same globs, in the same order, as
#: lib/References.groovy, which resolves them again when the run starts.
FASTA_GLOBS = ("*.fa.gz", "*.fasta.gz", "*.fa", "*.fasta")
GTF_GLOBS = ("*.gtf.gz", "*.gtf", "*.gff3.gz", "*.gff3", "*.gff.gz", "*.gff")
BLACKLIST_GLOBS = ("*blacklist*.bed.gz", "*blacklist*.bed", "*blacklist*.zip")
#: Nextflow options after -- that may set genomes or reference_dir out of our sight.
_CONFIG_OPTIONS = ("--site_config", "-c", "-config", "-params-file", "-profile")


def _looks_like_path(value: str) -> bool:
    """A genome given as a path is used as is; a bare word is a name (References.groovy)."""
    return "/" in value or re.fullmatch(r"(?i).*\.(fa|fasta)(\.gz)?", value) is not None


def _only_match(directory: Path, globs: tuple[str, ...]) -> tuple[Path | None, str | None]:
    """The one file matching the first glob that matches anything; several is an error."""
    for glob in globs:
        hits = sorted(p for p in directory.glob(glob) if p.is_file())
        if len(hits) == 1:
            return hits[0], None
        if len(hits) > 1:
            return None, (f"{len(hits)} files match '{glob}' in {directory} "
                          f"({', '.join(h.name for h in hits)}); leave one")
    return None, None


def _blacklist_problem(path: Path) -> str | None:
    """Why a zipped blacklist cannot be read, or None.

    Checked before the run, because the pipeline first reads the blacklist
    after alignment and would otherwise fail hours in."""
    if path.suffix.lower() != ".zip":
        return None
    try:
        with zipfile.ZipFile(path) as archive:
            zip_bed_member(str(path), archive.namelist())
    except (ValueError, OSError, zipfile.BadZipFile) as error:
        return f"blacklist {error}" if isinstance(error, ValueError) else f"blacklist {path}: {error}"
    return None


def _annotation(path: Path | None) -> str:
    if path is None:
        return "none"
    if re.search(r"(?i)\.gff3?(\.gz)?$", path.name):
        return f"{path.name} (GFF3, converted to GTF on first use)"
    return path.name


def check_references(params: dict, extra: list[str], workbook: Path) -> tuple[list[str], list[str]]:
    """The reference genomes of the run, checked before anything starts.

    epidex never downloads a reference: a genome named in the workbook is
    <reference_dir>/<name>/, which must hold one FASTA. Returns notes (what
    will be used) and errors (why the run cannot start)."""
    genomes = _option_value(extra, "--genomes") or params.get("genomes")
    fasta = _option_value(extra, "--fasta") or params.get("fasta")
    reference_dir = _option_value(extra, "--reference_dir") or params.get("reference_dir")
    hidden = [o for o in _CONFIG_OPTIONS if _option_value(extra, o)] or (
        ["site_config"] if params.get("site_config") else [])
    if not isinstance(genomes, str):
        # Nothing to check here, or a map whose files the pipeline checks itself.
        if genomes or fasta or hidden:
            return [], []
        return [], ["no reference genome: the workbook names none (Sample to genome / Well to "
                    "genome), and neither genomes nor fasta is set"]
    entries = [g.strip() for g in genomes.split(",") if g.strip()]
    named = [g for g in entries if not _looks_like_path(g)]
    notes: list[str] = []
    errors: list[str] = []
    # A blacklist named outright (one path, or one per genome) rather than found.
    given = _option_value(extra, "--blacklist") or params.get("blacklist")
    for value in (given.values() if isinstance(given, dict) else [given]):
        if isinstance(value, str) and value and (problem := _blacklist_problem(Path(value).expanduser())):
            errors.append(problem)
    for path in (Path(g).expanduser() for g in entries if _looks_like_path(g)):
        if not path.exists():
            errors.append(f"reference {path} does not exist")
    if not named:
        return notes, errors

    if not reference_dir:
        if hidden:
            notes.append(f"reference_dir is not in the workbook; {hidden[0]} must set it "
                         f"(genomes {', '.join(named)})")
            return notes, errors
        errors.append(
            f"the run needs the reference genome(s) {', '.join(named)}, but reference_dir is not "
            f"set, so there is nowhere to find them (epidex does not download references). "
            f"Point it at the directory with one sub-directory per genome, in the workbook:\n"
            f"    epidex workbook {workbook.name} --set reference_dir=/path/to/references\n"
            f"  or for this run only:\n"
            f"    epidex run {workbook.name} --reference_dir /path/to/references\n"
            f"  Each <reference_dir>/<genome>/ holds one FASTA (*.fa.gz), optionally one GTF "
            f"(*.gtf.gz) or GFF3 (*.gff3.gz) and one *blacklist*.bed.gz.")
        return notes, errors

    root = Path(reference_dir).expanduser()
    if not root.is_dir():
        errors.append(f"reference_dir {root} does not exist")
        return notes, errors
    index_root = params.get("index_dir")
    index_root = None if index_root in (False, "false") else Path(index_root or root)
    available = sorted(d.name for d in root.iterdir()
                       if d.is_dir() and _only_match(d, FASTA_GLOBS)[0])
    for name in named:
        directory = root / name
        if not directory.is_dir():
            errors.append(f"genome '{name}': no directory {directory} (genomes in {root}: "
                          f"{', '.join(available) or 'none'})")
            continue
        found = {}
        for what, globs in (("FASTA", FASTA_GLOBS), ("annotation", GTF_GLOBS),
                            ("blacklist", BLACKLIST_GLOBS)):
            hit, problem = _only_match(directory, globs)
            if problem:
                errors.append(f"genome '{name}': {problem}")
            found[what] = hit
        if found["blacklist"] and (problem := _blacklist_problem(found["blacklist"])):
            errors.append(f"genome '{name}': {problem}")
        if not found["FASTA"]:
            if not any(e.startswith(f"genome '{name}'") for e in errors):
                errors.append(f"genome '{name}': no FASTA in {directory} "
                              f"(looked for {', '.join(FASTA_GLOBS)})")
            continue
        index = index_root / name / "index" if index_root else None
        built = index is not None and index.is_dir() and any(index.iterdir())
        notes.append(f"genome {name}: {found['FASTA']}"
                     f" | annotation: {_annotation(found['annotation'])}"
                     f" | blacklist: {found['blacklist'].name if found['blacklist'] else 'none'}"
                     f" | index: {'reused' if built else 'built on first use'}")
    return notes, errors


def preflight_image(pipeline_dir: Path, configured: str | None, engine: str | None,
                    dry_run: bool) -> bool:
    """Make sure the run's image exists before anything starts: the
    pipeline's own image is downloaded into the pipeline directory the first
    time (once, on this machine, checksum checked), so no task ever pulls
    one. False, after an ERROR line, when the run cannot go ahead."""
    from .image import ImageError, ensure_image
    if (engine or "apptainer") == "docker":
        return True
    try:
        _, note = ensure_image(pipeline_dir, configured or os.environ.get("EPIDEX_IMAGE"),
                               dry_run=dry_run)
    except ImageError as err:
        print(f"ERROR: {err}", file=sys.stderr)
        return False
    if note:
        print(f"NOTE: {note}", file=sys.stderr)
    return True


def run_report(command: list[str], job: dict, dry_run: bool = False,
               print_command: bool = False) -> int:
    """Submit the render (Slurm) or run it here; the cache's tornado data
    goes after success unless kept. print_command: print the host command as one shell line (the
    wrapper runs it, so sbatch and apptainer are the host's even when this
    module itself runs in the image)."""
    shell = shlex.join(command)
    if not job["keep_cache"]:
        shell += " && rm -rf " + shlex.quote(job["cache"])
    Path(job["log"]).parent.mkdir(parents=True, exist_ok=True)
    if job["executor"] == "slurm":
        sbatch = ["sbatch", "--parsable", "--job-name", "epidex-report",
                  "--cpus-per-task", str(job["cpus"]), "--mem", job["memory"],
                  "--time", job["time"], "--output", job["log"]]
        if job["queue"]:
            sbatch += ["--partition", job["queue"]]
        sbatch += ["--wrap", shell]
        if print_command:
            print(shlex.join(sbatch))
            return 0
        print(shlex.join(sbatch), file=sys.stderr)
        if dry_run:
            return 0
        done = subprocess.run(sbatch, capture_output=True, text=True)
        if done.returncode:
            print(f"ERROR: sbatch failed: {done.stderr.strip()}", file=sys.stderr)
            return done.returncode
        print(f"Report: rendering in Slurm job {done.stdout.strip()} ({job['memory']}); "
              f"log: {job['log']}", file=sys.stderr)
        return 0
    if print_command:
        print(f"( {shell} ) > {shlex.quote(job['log'])} 2>&1")
        return 0
    print(shell, file=sys.stderr)
    if dry_run:
        return 0
    with open(job["log"], "w") as log:
        code = subprocess.run(["bash", "-c", shell], stdout=log, stderr=subprocess.STDOUT).returncode
    print(f"Report: {'written' if code == 0 else f'failed (exit {code})'}; log: {job['log']}",
          file=sys.stderr)
    return code


def nextflow_command(launch: Launch, pipeline_dir: Path, params_file: Path,
                     extra: list[str], limits_file: Path | None = None) -> list[str]:
    cmd = ["nextflow", "run", str(pipeline_dir), "-params-file", str(params_file),
           "-profile", launch.profile]
    if limits_file:
        cmd += ["-c", str(limits_file)]
    if launch.work_dir:
        cmd += ["-work-dir", launch.work_dir]
    return cmd + extra


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="epidex", description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--pipeline-dir", default=str(Path(__file__).resolve().parents[2]),
                        help="the epidex checkout (default: the one this module is in)")
    sub = parser.add_subparsers(dest="command", required=True)

    r = sub.add_parser("run", help="check a workbook and start Nextflow with it")
    r.add_argument("workbook", type=Path)
    r.add_argument("--input", metavar="DIR",
                   help="directory with the gDNA/ (and cDNA/) FASTQs (default: the workbook's "
                        "directory, unless the Pipeline settings sheet names one)")
    r.add_argument("--outdir", metavar="DIR",
                   help="where the results go (default: <input>/results, unless the sheet "
                        "names one)")
    r.add_argument("--dry-run", action="store_true",
                   help="check and print the command, start nothing")
    r.add_argument("--print-command", action="store_true",
                   help="print the Nextflow command one argument per line (for the "
                        "shell wrapper) instead of running it")
    r.epilog = ("Any pipeline parameter or Site setting can be given directly (e.g. "
                "--reference_dir DIR, --profile local); it overrides the workbook. -resume (or "
                "--resume), optionally with a run name or session ID, resumes the last run. "
                "Nextflow's other options go after --, which passes everything after it on "
                "unchanged.")

    rp = sub.add_parser("report", help="render the report again from the workbook's Report sheet")
    rp.add_argument("workbook", type=Path)
    rp.add_argument("--outdir", metavar="DIR",
                    help="the run's results directory (default: as for epidex run)")
    rp.add_argument("--local", action="store_true",
                    help="render here even when the Site sheet's profile is slurm")
    rp.add_argument("--dry-run", action="store_true",
                    help="write report_settings.yml and print the command, start nothing")
    rp.add_argument("--print-command", action="store_true",
                    help="print the host command as one shell line (for the shell wrapper)")
    rp.epilog = ("Any Report sheet setting can be given directly (e.g. --gtf PATH, "
                 "--reference_presets CSV, --top_cells 500); it overrides the sheet for this "
                 "render only, the workbook is not changed. An empty value (--gtf '') is the "
                 "report's default. To keep a value, set it on the sheet: epidex workbook "
                 "WORKBOOK --set gtf=PATH.")

    w = sub.add_parser("workbook",
                       help="add or refresh the Site, Pipeline settings and Report sheets")
    w.add_argument("workbook", type=Path)
    w.add_argument("--out", type=Path, help="write here instead of over the workbook")
    w.add_argument("--set", action="append", default=[], metavar="KEY=VALUE",
                   help="fill in a setting on the sheet that has it (repeatable); a name on two "
                        "sheets needs the sheet: report.gtf=PATH, pipeline.gtf=PATH. An empty "
                        "value clears it.")

    # Everything after the first `--` goes to Nextflow untouched. Split here:
    # argparse's own handling of `--` differs between Python versions.
    argv = list(sys.argv[1:] if argv is None else argv)
    cut = argv.index("--") if "--" in argv else len(argv)
    argv, passthrough = argv[:cut], argv[cut + 1:]
    # `epidex run X.xlsx --reference_dir DIR`: the pipeline's own parameters
    # need no `--` before them. Taken out before argparse sees them, so that a
    # parameter's value is never mistaken for the workbook; anything else
    # unknown is still an error, so a typo is caught here and not in Nextflow.
    site_overrides: dict[str, str] = {}
    report_overrides: dict[str, str] = {}
    command = next((a for a in argv if a in ("run", "report", "workbook")), None)
    if command == "report":
        # `epidex report X.xlsx --gtf PATH`: the Report sheet's settings, the same way.
        try:
            argv, report_overrides = take_report_options(
                argv, Path(_option_value(argv, "--pipeline-dir")
                           or parser.get_default("pipeline_dir")))
        except ValueError as err:
            parser.error(str(err))
    if command == "run":
        argv, resume = take_resume(argv)
        if resume and "-resume" not in passthrough:
            passthrough = resume + passthrough
        pipeline_dir = Path(_option_value(argv, "--pipeline-dir")
                            or parser.get_default("pipeline_dir"))
        argv, params = split_pipeline_params(argv, run_option_names(pipeline_dir))
        try:
            site_overrides, params = take_site_options(params)
        except ValueError as err:
            parser.error(str(err))
        passthrough = params + passthrough
    args, unknown = parser.parse_known_args(argv)
    if unknown:
        hints = []
        names = (run_option_names(Path(args.pipeline_dir)) if args.command == "run" else
                 {s.key for s in report_settings(Path(args.pipeline_dir))} - {"make_report"}
                 if args.command == "report" else set())
        for token in unknown:
            close = difflib.get_close_matches(token.lstrip("-").split("=")[0], names, n=1)
            if token.startswith("--") and close:
                hints.append(f"{token}: did you mean --{close[0]}?")
        parser.error(f"unknown option(s) {' '.join(unknown)}"
                     + (f" ({'; '.join(hints)})" if hints else "")
                     + ("; Nextflow's own options (e.g. -stub) go after --"
                        if args.command == "run" else ""))
    if passthrough and args.command != "run":
        parser.error(f"epidex {args.command} passes nothing to Nextflow: "
                     f"{' '.join(['--'] + passthrough)} is not used")
    args.nextflow_args = passthrough
    pipeline_dir = Path(args.pipeline_dir).resolve()

    if args.command == "workbook":
        try:
            given = sort_set_values(args.set, pipeline_dir)
        except ValueError as err:
            print(f"ERROR: {err}", file=sys.stderr)
            return 1
        write_settings_sheets(args.workbook, args.out or args.workbook, pipeline_dir,
                              site_values=given["site"], param_values=given["pipeline"],
                              report_values=given["report"])
        print(f"wrote {args.out or args.workbook}", file=sys.stderr)
        return 0

    if args.command == "report":
        try:
            command, job, notes = report_command(args.workbook, pipeline_dir, args.outdir,
                                                 "local" if args.local else None,
                                                 report_overrides)
        except (ValueError, FileNotFoundError) as err:
            print(f"ERROR: {err}", file=sys.stderr)
            return 1
        for note in notes:
            print(f"NOTE: {note}", file=sys.stderr)
        site_raw = read_sheet_values(args.workbook.resolve(), SITE_SHEET)
        site = {s.key: parse_value(s, site_raw.get(s.key)) for s in SITE_SETTINGS}
        if not preflight_image(pipeline_dir, site["container_image"], site["container_engine"],
                               args.dry_run):
            return 1
        return run_report(command, job, args.dry_run, args.print_command)

    try:
        launch = prepare(args.workbook, pipeline_dir, args.input, args.outdir,
                         site_overrides=site_overrides)
    except (ValueError, FileNotFoundError) as err:
        print(f"ERROR: {err}", file=sys.stderr)
        return 1
    for note in launch.notes:
        print(f"NOTE: {note}", file=sys.stderr)
    extra = list(args.nextflow_args)
    # The references: a missing reference_dir or genome is found here, in
    # seconds, rather than when Nextflow starts (and never downloaded).
    reference_notes, reference_errors = check_references(launch.params, extra,
                                                         Path(args.workbook))
    for note in reference_notes:
        print(f"NOTE: {note}", file=sys.stderr)
    if reference_errors:
        for error in reference_errors:
            print(f"ERROR: {error}", file=sys.stderr)
        return 1
    # The image, before anything is written or submitted: downloaded here the
    # first time, so that no job has to.
    configured = _option_value(extra, "--container_image") or launch.params.get("container_image")
    if not preflight_image(pipeline_dir, configured, launch.profile.split(",")[0], args.dry_run):
        return 1
    # A dry run writes nowhere near the results.
    launch_dir = (Path(tempfile.mkdtemp(prefix="epidex-dry-run-")) if args.dry_run
                  else Path(launch.params["outdir"]) / "pipeline_info")
    launch_dir.mkdir(parents=True, exist_ok=True)
    if launch.report and "report_settings" not in launch.params:
        report_file = write_report_settings(launch.report, launch_dir / "report_settings.yml")
        launch.params["report_settings"] = str(report_file)
    params_file = launch_dir / "workbook_params.json"
    params_file.write_text(json.dumps(launch.params, indent=2) + "\n")
    limits_file = None
    if launch.limits:
        limits_file = launch_dir / "workbook_limits.config"
        limits_file.write_text(limits_config(launch.limits))
    cmd = nextflow_command(launch, pipeline_dir, params_file, extra, limits_file)
    if args.print_command:
        print("\n".join(cmd))
        return 0
    print(shlex.join(cmd), file=sys.stderr)
    if args.dry_run:
        return 0
    import os
    os.execvp(cmd[0], cmd)
    return 0


if __name__ == "__main__":
    sys.exit(main())
