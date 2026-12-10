"""Convert MAbID xlsx configuration workbooks into pipeline inputs.

Produces, per library directory:
  * ``<modality>_adapter_config.txt`` next to each modality's FASTQs
  * one combined ``samplesheet.csv`` describing every library/modality row

The workbook is the user-facing artefact; the .txt configs are what the
demultiplexer and taggers actually read.

Sheets
------
``Summary``                     experiment/sample names, is_single_cell
``Adapter configuration``       gDNA read layout
``Transcriptome adapter conf.`` cDNA read layout (+ UMI flanks)
``Tags``                        the barcodes themselves
``Well``                        plate position -> tag name
``Well to sample``              plate position -> (sub)sample   [blank = undetermined]
``Well to target``              plate position -> epitope       [optional]
``Well to genome``              plate position -> reference     [optional]
``DPM to target``               DPM tag -> epitope              [optional]

A workbook may instead describe several samples side by side (the
``bulkMAbID_dev`` layout): a ``DPM tag(s)`` table whose header row names one
sample per column, each row giving one or more DPMs and, per sample, the target
they report (blank = not used in that sample), and a ``Genome(s)`` row giving
each sample's reference. Every sample is then its own library, its FASTQ pair
found in the modality directory by the sample name in the file name
(``<experiment>_<sample>_S<n>_L<lane>_R1_001.fastq.gz``).
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
from dataclasses import dataclass, field, replace
from pathlib import Path

from .core import BANNED_CHARS, JOINT_SEPARATOR, NON_ENCODED_TAG_CATEGORIES, route_key, sanitize_name

MODALITY_DIRS = {
    "gDNA": "gDNA",
    "cDNA": "cDNA",
    "gDNA_negative_control": "gDNA_negative_control",
}

#: Tag categories that only ever apply to the genomic read layout. RPM is not
#: one: it is a structural token of the cDNA READ2 layout, not a tag category.
GENOMIC_ONLY_CATEGORIES = {"DPM", "LIGTAG"}

PREAMBLE_KEYS = {"Title"}

#: One row per FASTQ pair. A library sequenced on several lanes (or sequenced
#: again) has one row per pair, all with the same experiment, sample and
#: modality and a different ``lane``; the pipeline reads them as one library,
#: as if the FASTQs had been concatenated. They hold the same molecules -- in
#: single cell the same cells -- so keeping them apart would count each cell
#: twice, under two barcodes.
SAMPLESHEET_COLUMNS = [
    "experiment", "sample", "modality", "adapterConfig",
    "forceTranscriptomeMapper", "isSingleCell", "trim_n_dpm_suffix_bases",
    "R1", "R2", "lane", "description", "genome", "routes", "kit", "kitVersion",
]

#: The kit version a tag library serves when it declares none
#: (``#@layout KIT_VERSION``), and a workbook means when its field is empty.
DEFAULT_KIT_VERSION = "v1"

#: Separates several samples or genomes in one workbook cell ("HEK;NIH3T3",
#: "hg38;mm10"): a barnyard well, whose cells are told apart by the genome
#: their reads align to.
MULTI_SEPARATOR = ";"

#: Notes already given: a workbook is read more than once per command (the
#: launcher checks it, then converts it), and each note is worth reading once.
_NOTED: set[str] = set()


def _note(message: str) -> None:
    """Print a NOTE to stderr, once per process."""
    if message not in _NOTED:
        _NOTED.add(message)
        print(f"NOTE: {message}", file=sys.stderr)

#: The same list once it leaves the workbook: core.JOINT_SEPARATOR ("+").


def split_multi(value: str | None) -> list[str]:
    """'HEK; NIH3T3' -> ['HEK', 'NIH3T3'].

    Only ";" separates: "+" is common inside sample names (mESC-3+FrA+L) and
    becomes "-" when the name is sanitised, which is what frees it to join a
    barnyard well's parts once they leave the workbook.
    """
    return [part.strip() for part in str(value or "").split(MULTI_SEPARATOR) if part.strip()]


def joint_genome(value: str | None) -> str:
    """The route key of a genome cell: 'hg38;mm10' -> 'hg38+mm10', 'hg38' -> 'hg38'."""
    return JOINT_SEPARATOR.join(split_multi(value))


@dataclass
class TagRow:
    enabled: bool
    category: str
    name: str
    sequence: str
    num_mismatches: str      # kept as text: may be "2", "auto", "auto:max:2"


@dataclass
class SampleColumn:
    """One sample of a side-by-side workbook: its own antibodies and genome."""

    name: str
    genome: str = ""
    dpm_to_target: dict[str, str] = field(default_factory=dict)
    #: Part of the FASTQ file name that picks this sample's pair; empty: the
    #: pair is found by the sample name (see match_samples).
    fastq: str = ""


@dataclass
class Workbook:
    """The parsed contents of one configuration workbook."""

    path: Path
    summary: dict[str, str] = field(default_factory=dict)
    gdna_layout: dict[str, str] = field(default_factory=dict)
    cdna_layout: dict[str, str] = field(default_factory=dict)
    #: modality -> (tag library file name, its SHA-256)
    tag_library_files: dict[str, tuple[str, str]] = field(default_factory=dict)
    tags: list[TagRow] = field(default_factory=list)
    well_to_tag: dict[str, str] = field(default_factory=dict)
    well_to_sample: dict[str, str] = field(default_factory=dict)
    well_to_target: dict[str, str] = field(default_factory=dict)
    well_to_genome: dict[str, str] = field(default_factory=dict)
    dpm_to_target: dict[str, str] = field(default_factory=dict)
    sample_to_genome: dict[str, str] = field(default_factory=dict)
    #: Side-by-side samples, each its own library. Empty for the one-library
    #: layouts, which describe a single sample through the tables above.
    samples: list[SampleColumn] = field(default_factory=list)
    tag_source: str = ""
    single_cell_flag: str = "0"
    kit: str = ""
    kit_version: str = DEFAULT_KIT_VERSION

    @property
    def experiment(self) -> str:
        # Sanitised here rather than at each use: this value becomes the first
        # field of every output filename, and fields are separated by "__".
        if not self.summary.get("Experiment"):
            raise ValueError(f"{self.path}: configuration sheet has no 'Experiment'")
        return sanitize_name(self.summary["Experiment"], "Experiment")

    @property
    def sample(self) -> str:
        """The library name. Defaults to the experiment, which the new
        configuration sheet makes the only required identifier."""
        return sanitize_name(self.summary.get("Sample") or self.summary["Experiment"],
                             "Sample")

    @property
    def is_single_cell(self) -> bool:
        """Declared by the kit's tag library, not by the workbook.

        Whether an experiment resolves single cells is a property of the
        chemistry -- ChromaPlex does, bulkMAbID does not -- so it follows the kit
        rather than being a field someone can set inconsistently with it.
        """
        return str(self.single_cell_flag).strip() in ("1", "True", "true", "TRUE")

    @property
    def description(self) -> str:
        return self.summary.get("Description", "")


# --------------------------------------------------------------------- read --

def _cell(value) -> str:
    return "" if value is None else str(value).strip()


@dataclass
class TagLibrary:
    """A modality's read structure, tag sequences and plate map.

    Replaces the workbook's Tags, adapter-configuration and Well sheets. Kept in
    the pipeline's assets directory so it can be edited without touching a
    workbook or rebuilding the container image.
    """

    layout: dict[str, str] = field(default_factory=dict)
    tags: list[TagRow] = field(default_factory=list)
    well_to_tag: dict[str, str] = field(default_factory=dict)
    #: The file it was read from and its SHA-256, recorded with every output
    #: so a result names the exact barcodes it was demultiplexed with.
    file_name: str = ""
    sha256: str = ""


def read_tag_library(path: str | Path) -> TagLibrary:
    """Parse a tag library CSV.

    ``#@layout KEY = VALUE`` lines carry the read structure; the CSV body
    carries the tags. Ordinary ``#`` comments and blank lines are ignored, so
    the file stays readable and the body still opens as a spreadsheet.
    """
    import csv

    import hashlib

    library = TagLibrary(file_name=Path(path).name,
                         sha256=hashlib.sha256(Path(path).read_bytes()).hexdigest())
    body: list[str] = []
    with open(path) as handle:
        for line in handle:
            if line.startswith("#@layout"):
                key, _, value = line[len("#@layout"):].partition("=")
                library.layout[key.strip()] = value.strip()
            elif line.strip() and not line.startswith("#"):
                body.append(line)

    for record in csv.DictReader(body):
        if not record.get("CATEGORY") or not record.get("SEQUENCE"):
            continue
        name = record["NAME"].strip()
        library.tags.append(
            TagRow(
                enabled=str(record.get("ENABLED", "TRUE")).lower()
                not in ("false", "0", "no", ""),
                category=record["CATEGORY"].strip(),
                name=name,
                sequence=record["SEQUENCE"].strip().upper(),
                num_mismatches=(record.get("NUM_MISMATCHES") or "0").strip(),
            )
        )
        well = (record.get("WELL") or "").strip()
        if well:
            library.well_to_tag[well] = name

    if not library.tags:
        raise ValueError(f"{path}: no tag definitions found")
    return library


def library_kit_version(library: TagLibrary) -> str:
    """The kit version a tag library serves (``#@layout KIT_VERSION``)."""
    return library.layout.get("KIT_VERSION", "").strip() or DEFAULT_KIT_VERSION


def read_tag_libraries(directory: str | Path, kit: str,
                       version: str | None = None) -> dict[str, TagLibrary]:
    """Every library serving ``kit`` (at ``version``, if given), keyed by modality.

    Files are discovered rather than named, and each declares the kit, kit
    version and modality it serves, so adding a kit -- or a new version of one,
    with other barcodes or another number of rounds -- is a matter of dropping
    a file in.
    """
    libraries: dict[str, TagLibrary] = {}
    for path in sorted(Path(directory).glob("*_tags.csv")):
        library = read_tag_library(path)
        # A library may serve several kits, e.g. one gDNA set backing both
        # ChromaPlex and ChromaPlex-Tx.
        served = {k.strip().lower() for k in library.layout.get("KIT", "").split(",")}
        if kit.strip().lower() not in served:
            continue
        if version and library_kit_version(library).lower() != version.strip().lower():
            continue
        modality = library.layout.get("MODALITY", "gDNA")
        libraries[modality] = library
    return libraries


def known_kit_versions(directory: str | Path, kit: str) -> list[str]:
    """The versions of ``kit`` the tag libraries serve."""
    versions = set()
    for path in Path(directory).glob("*_tags.csv"):
        library = read_tag_library(path)
        served = {k.strip().lower() for k in library.layout.get("KIT", "").split(",")}
        if kit.strip().lower() in served:
            versions.add(library_kit_version(library))
    return sorted(versions)


def known_kits(directory: str | Path) -> set[str]:
    """Kits the tag libraries can serve, for error messages."""
    kits: set[str] = set()
    for path in Path(directory).glob("*_tags.csv"):
        kits.update(
            k.strip() for k in read_tag_library(path).layout.get("KIT", "").split(",")
        )
    return kits - {""}


def restrict_dpms_to_targets(tags: list[TagRow], dpm_to_target: dict[str, str]) -> list[TagRow]:
    """Keep only the DPMs the workbook assigns a target.

    The tag library ships every DPM that exists; a given experiment uses a
    handful. Narrowing the search space here means an unused antibody need not
    be switched off by hand, and the demultiplexer is not asked to
    distinguish barcodes the library never contained -- which also lets 'auto'
    mismatch tolerances be computed from the sequences actually in play.
    """
    if not dpm_to_target:
        return tags
    wanted = set(dpm_to_target)
    return [
        tag for tag in tags
        if tag.category != "DPM" or tag.name in wanted
    ]


#: Blocks recognised in the configuration sheet, by the label that opens them.
#:
#: "plate" is a grid: a numeric column header, then one row per plate row.
#: "pairs" is a two-column table read downwards until the rows run out, so it
#: can grow without the reader knowing how long it is.
#:
#: A block is found by its label wherever that label sits, not at a fixed row
#: or column -- the DPM table and Sample-to-genome table share rows in
#: different columns.
BLOCKS = {
    "Well to sample":   ("plate", "well_to_sample"),
    "Well to target":   ("plate", "well_to_target"),
    "Well to genome":   ("plate", "well_to_genome"),
    "DPM tag":          ("pairs", "dpm_to_target"),
    "Sample to genome": ("pairs", "sample_to_genome"),
    "DPM tag(s)":       ("samples", "samples"),
}

#: Label of the row giving each side-by-side sample its reference.
GENOMES_LABEL = "Genome(s)"

#: Label of the optional row (side by side) or column (bulk Sample to genome
#: table) naming a unique part of each sample's FASTQ file name.
FASTQ_LABEL = "FASTQ"

#: Key/value settings recognised outside the tables.
SETTING_KEYS = {"Description", "Experiment", "Sample", "Kit", "Kit version"}


def read_configuration_sheet(worksheet) -> tuple[dict[str, str], dict[str, dict]]:
    """Parse the configuration sheet into settings and labelled blocks.

    Everything is located by label rather than position, so blocks may be
    reordered, placed side by side, or grown without changing this reader.
    """
    rows = [list(r) for r in worksheet.iter_rows(values_only=True)]
    settings: dict[str, str] = {}
    blocks: dict[str, dict[str, str]] = {}

    for index, row in enumerate(rows):
        for column, cell in enumerate(row):
            label = _cell(cell)
            if label in BLOCKS:
                kind, attribute = BLOCKS[label]
                if kind == "samples":
                    blocks[attribute] = _read_sample_block(rows, index, column)
                    continue
                if kind == "plate":
                    blocks[attribute] = _read_plate_block(rows, index + 1, column)
                else:
                    # Raw rows too: read_workbook resolves keys a lost formula emptied.
                    pair_rows = _read_pair_rows(rows, index + 1, column)
                    blocks[attribute] = {k: v for k, v in pair_rows if k and v}
                    blocks[attribute + "_rows"] = pair_rows
                    # A FASTQ column beside Sample to genome (bulk ChromaPlex).
                    header = _cell(row[column + 2]) if len(row) > column + 2 else ""
                    if attribute == "sample_to_genome" and header.startswith(FASTQ_LABEL):
                        blocks["sample_fastq"] = {
                            _cell(r[column]): _cell(r[column + 2])
                            for r in rows[index + 1: index + 1 + len(pair_rows)]
                            if len(r) > column + 2 and _cell(r[column]) and _cell(r[column + 2])}
            elif column == 0 and label in SETTING_KEYS and len(row) > 1:
                settings[label] = _cell(row[1])

    return settings, blocks


def _read_pair_rows(rows: list[list], start: int, column: int) -> list[tuple[str, str]]:
    """The rows of a two-column table, read until both columns run out.

    A row with a value and no key is kept: it is what an array formula in the
    key column looks like once a tool that cannot evaluate formulas (openpyxl)
    has saved the workbook -- the formula's own cell loses its cached value,
    the cells it spilled into keep theirs.
    """
    out: list[tuple[str, str]] = []
    for row in rows[start:]:
        key = _cell(row[column]) if len(row) > column else ""
        value = _cell(row[column + 1]) if len(row) > column + 1 else ""
        if not key and not value:
            break
        out.append((key, value))
    return out


def _fill_sample_keys(rows: list[tuple[str, str]], well_to_sample: dict[str, str],
                      where: str) -> dict[str, str]:
    """Sample to genome, with keys a lost formula left empty filled back in.

    The template's key column is `=UNIQUE(TOCOL(plate))`: the plate's samples
    in row-major order. A missing key is therefore the sample at that position
    of the same list -- but only when every key that is present sits where the
    list says it should, so a hand-made table is never guessed at.
    """
    if all(key for key, _ in rows):
        return {k: v for k, v in rows if v}
    order = list(dict.fromkeys(well_to_sample[w] for w in sorted(well_to_sample, key=_plate_order)))
    consistent = len(rows) <= len(order) and all(
        not key or key == order[i] for i, (key, _) in enumerate(rows))
    if not consistent:
        missing = [i + 1 for i, (key, value) in enumerate(rows) if not key and value]
        raise ValueError(
            f"{where}: 'Sample to genome' has a genome without a sample on row(s) "
            f"{missing} of the table. Type the sample names in, or open and save the "
            f"workbook in Excel so its formula is evaluated again.")
    filled = {order[i] if not key else key: value
              for i, (key, value) in enumerate(rows) if value}
    restored = [order[i] for i, (key, _) in enumerate(rows) if not key]
    _note(f"{where}: 'Sample to genome' key(s) {', '.join(restored)} restored from "
          f"the plate (the workbook was saved without its formula values)")
    return filled


def _genome_of_sample(sample: str, sample_to_genome: dict[str, str]) -> str | None:
    """A well's genome(s) from Sample to genome.

    A barnyard well names several samples ("HEK;NIH3T3"). The table's key
    column lists the plate's distinct values, so it usually holds that exact
    text with "hg38;mm10" beside it; a table typed by hand may instead list
    each sample on its own row, and then the genomes are taken part by part.
    """
    if sample in sample_to_genome:
        return sample_to_genome[sample]
    parts = split_multi(sample)
    if len(parts) > 1 and all(part in sample_to_genome for part in parts):
        return MULTI_SEPARATOR.join(sample_to_genome[part] for part in parts)
    return None


def _check_barnyard_wells(workbook: Workbook) -> None:
    """A well with several samples or genomes must pair them up one to one.

    Several genomes in a well is a barnyard (or a xenograft): its reads are
    aligned to all of them at once and every cell is called by where its reads
    land. Several samples need as many genomes, in the same order, because the
    genome is the only thing that tells them apart; one sample may span
    several genomes (a xenograft is one sample of two species).
    """
    problems = []
    for well in sorted(set(workbook.well_to_sample) | set(workbook.well_to_genome), key=_plate_order):
        samples = split_multi(workbook.well_to_sample.get(well))
        genomes = split_multi(workbook.well_to_genome.get(well))
        if len(set(genomes)) != len(genomes):
            problems.append(f"{well}: genome listed twice ({'; '.join(genomes)})")
        elif len(samples) > 1 and len(samples) != len(genomes):
            problems.append(
                f"{well}: {len(samples)} samples ({'; '.join(samples)}) but "
                f"{len(genomes)} genome(s) ({'; '.join(genomes) or 'none'}). Samples in "
                f"one well are told apart by their genome, so give one genome per sample, "
                f"in the same order")
    if problems:
        raise ValueError(f"{workbook.path.name}: barnyard wells do not pair samples with "
                         f"genomes:\n  " + "\n  ".join(problems))


def _plate_order(well: str) -> tuple[str, int]:
    """A1, A2, ..., A12, B1: the order Excel's TOCOL reads a plate in."""
    m = re.match(r"([A-Za-z]+)(\d+)$", well)
    return (m.group(1), int(m.group(2))) if m else (well, 0)


def _split_dpms(text: str) -> list[str]:
    """'DPM6F1, DPM6B12 DPM6D8' -> the three names."""
    return [name for name in re.split(r"[,;\s]+", text) if name]


def _read_sample_block(rows: list[list], label_row: int, column: int) -> list[SampleColumn]:
    """Samples side by side: one column each, the DPM lists down the left.

    The label row names the samples, reading right until the first blank. Each
    row below gives one or more DPMs and, per sample, the target those DPMs
    report there; a blank cell means the sample does not use them. The block
    ends at the first row with no DPM. A ``Genome(s)`` row in the label's
    column, anywhere in the sheet, gives each sample its reference.
    """
    header = rows[label_row]
    columns: list[tuple[int, str]] = []
    for offset in range(column + 1, len(header)):
        name = _cell(header[offset])
        if not name:
            break
        columns.append((offset, name))
    if not columns:
        raise ValueError("the 'DPM tag(s)' row names no samples to its right")

    samples = {offset: SampleColumn(name=name) for offset, name in columns}
    for row in rows[label_row + 1:]:
        first = _cell(row[column]) if len(row) > column else ""
        if first == GENOMES_LABEL or first.startswith(FASTQ_LABEL):
            break
        dpms = _split_dpms(first)
        if not dpms:
            break
        for offset, sample in samples.items():
            target = _cell(row[offset]) if len(row) > offset else ""
            if not target:
                continue
            for dpm in dpms:
                known = sample.dpm_to_target.get(dpm)
                if known and known != target:
                    raise ValueError(
                        f"sample {sample.name!r}: {dpm} is listed for both {known!r} and "
                        f"{target!r}; a DPM can report one target per sample")
                sample.dpm_to_target[dpm] = target

    for row in rows:
        label = _cell(row[column]) if len(row) > column else ""
        if label == GENOMES_LABEL:
            for offset, sample in samples.items():
                sample.genome = _cell(row[offset]) if len(row) > offset else ""
        elif label.startswith(FASTQ_LABEL):
            for offset, sample in samples.items():
                sample.fastq = _cell(row[offset]) if len(row) > offset else ""
    return list(samples.values())


def _read_plate_block(rows: list[list], start: int, column: int) -> dict[str, str]:
    """A plate grid: a numeric column header, then rows keyed A, B, C..."""
    plate: dict[str, str] = {}
    if start >= len(rows):
        return plate
    columns = [_cell(c) for c in rows[start][column + 1:]]
    for row in rows[start + 1:]:
        name = _cell(row[column]) if len(row) > column else ""
        if not name or len(name) != 1 or not name.isalpha():
            break
        for header, value in zip(columns, row[column + 1:]):
            text = _cell(value)
            if header and text:
                plate[f"{name}{header}"] = text
    return plate


def read_workbook(path: str | Path, tag_library_dir: str | Path) -> Workbook:
    """Read a ChromaPlex configuration workbook.

    One sheet holds everything the experiment defines: its name, its kit, which
    sample each well holds and which antibody each DPM reports. Everything that
    is a property of the kit rather than the experiment -- read layout, tag
    sequences, plate map -- comes from the tag library instead.
    """
    import openpyxl

    path = Path(path)
    book = openpyxl.load_workbook(path, data_only=True)
    workbook = Workbook(path=path)

    sheet = _configuration_sheet(book, path)
    settings, blocks = read_configuration_sheet(sheet)
    workbook.summary = settings
    for attribute, block in blocks.items():
        if attribute.endswith("_rows") or attribute == "sample_fastq":
            continue
        setattr(workbook, attribute, block)
    if "sample_to_genome_rows" in blocks:
        workbook.sample_to_genome = _fill_sample_keys(
            blocks["sample_to_genome_rows"], workbook.well_to_sample, path.name)

    # "Sample to genome" is the per-sample form of "Well to genome": every well
    # holding a sample inherits that sample's reference. Expanding it here keeps
    # one representation downstream, since the genome is ultimately attached to
    # the Round 1 (TAG1) tag that identifies the well.
    if workbook.sample_to_genome and not workbook.well_to_genome:
        workbook.well_to_genome = {
            well: genome
            for well, sample in workbook.well_to_sample.items()
            if (genome := _genome_of_sample(sample, workbook.sample_to_genome))
        }
    _check_barnyard_wells(workbook)

    kit = settings.get("Kit", "").strip()
    if not kit:
        raise ValueError(f"{path.name}: no 'Kit' field; it selects the tag library")
    version = settings.get("Kit version", "").strip() or DEFAULT_KIT_VERSION

    libraries = read_tag_libraries(tag_library_dir, kit, version)
    if not libraries:
        versions = known_kit_versions(tag_library_dir, kit)
        if versions:
            raise ValueError(
                f"{path.name}: kit {kit!r} has no version {version!r}. Known versions: "
                f"{', '.join(versions)}")
        available = sorted(known_kits(tag_library_dir))
        raise ValueError(
            f"{path.name}: no tag library for kit {kit!r}. Available: {', '.join(available)}"
        )
    workbook.tag_source = f"{kit} {version} ({tag_library_dir})"
    workbook.kit = kit
    workbook.kit_version = version
    workbook.single_cell_flag = next(
        (lib.layout.get("IS_SINGLE_CELL", "0") for lib in libraries.values()), "0"
    )

    for modality, library in libraries.items():
        workbook.tag_library_files[modality] = (library.file_name, library.sha256)
        if modality == "cDNA":
            workbook.cdna_layout = dict(library.layout)
        else:
            workbook.gdna_layout = dict(library.layout)

    # Bulk ChromaPlex (primary antibodies): one DPM table for every sample,
    # the samples listed in Sample to genome, each its own FASTQ pair. Read as
    # side-by-side samples that all share the DPM table, so the rest of the
    # code has one bulk multi-sample path.
    if (not workbook.is_single_cell and not workbook.samples and not workbook.well_to_sample
            and blocks.get("sample_to_genome_rows")):
        fastq = blocks.get("sample_fastq", {})
        names = [key for key, _ in blocks["sample_to_genome_rows"] if key]
        workbook.samples = [
            SampleColumn(name=name, genome=workbook.sample_to_genome.get(name, ""),
                         dpm_to_target=dict(workbook.dpm_to_target), fastq=fastq.get(name, ""))
            for name in dict.fromkeys(names)]

    seen: set[tuple[str, str]] = set()
    merged: list[TagRow] = []
    for library in libraries.values():
        for tag in library.tags:
            if (tag.category, tag.name) not in seen:
                seen.add((tag.category, tag.name))
                merged.append(tag)
    workbook.tags = merged

    # The plate map is a property of the kit, so it comes from the library.
    for library in libraries.values():
        if library.well_to_tag:
            workbook.well_to_tag = dict(library.well_to_tag)
            break

    before = sum(1 for t in workbook.tags if t.category == "DPM")
    # Side by side, each sample is narrowed to its own DPMs when its config is
    # written; here only to those some sample uses.
    in_use = workbook.dpm_to_target or {
        dpm: target for sample in workbook.samples
        for dpm, target in sample.dpm_to_target.items()}
    workbook.tags = restrict_dpms_to_targets(workbook.tags, in_use)
    after = sum(1 for t in workbook.tags if t.category == "DPM")
    if after < before:
        _note(f"{path.name}: using {after} of {before} DPMs, the ones named in "
              f"the DPM-to-target table")

    _validate(workbook)
    return workbook


def _configuration_sheet(book, path: Path):
    """The configuration sheet, whatever it is named."""
    for name in book.sheetnames:
        if "configuration" in name.lower():
            return book[name]
    raise ValueError(
        f"{path.name}: no configuration sheet found (looked for a sheet whose name "
        f"contains 'configuration'; saw {', '.join(book.sheetnames)})"
    )


def _validate(workbook: Workbook) -> None:
    # Experiment is the only required identifier; Sample is optional and
    # defaults to it.
    if not workbook.summary.get("Experiment"):
        raise ValueError(f"{workbook.path}: configuration sheet has no 'Experiment'")
    for field_name in ("Experiment", "Sample"):
        value = workbook.summary.get(field_name)
        if not value:
            continue
        for banned in BANNED_CHARS:
            if banned in value:
                raise ValueError(
                    f"{workbook.path}: {field_name} contains {banned!r}, which breaks "
                    f"read groups and filenames. Got {value!r}"
                )
    if not workbook.tags:
        raise ValueError(
            f"{workbook.path}: the tag library for kit {workbook.kit!r} has no usable rows"
        )

    known = {t.name for t in workbook.tags}
    unknown = set(workbook.well_to_tag.values()) - known
    if unknown:
        raise ValueError(
            f"{workbook.path}: the kit's plate map references tags that are not in "
            f"its tag library: {sorted(unknown)}"
        )
    # Checked before the DPM narrowing would silently drop them, so a typo in
    # the table is an error rather than a quietly missing antibody.
    unknown_dpm = (set(workbook.dpm_to_target)
                   | {dpm for sample in workbook.samples for dpm in sample.dpm_to_target}) - known
    if unknown_dpm:
        raise ValueError(
            f"{workbook.path}: the DPM-to-target table names tags that are not in "
            f"the {workbook.kit} tag library: {sorted(unknown_dpm)}"
        )


# -------------------------------------------------------------------- write --

def build_tag_meta(workbook: Workbook) -> list[tuple[str, str, str, str]]:
    """Resolve every (category, tag, attribute, value) the workbook implies."""
    category_of = {t.name: t.category for t in workbook.tags}
    meta: list[tuple[str, str, str, str]] = []

    for well, tag in sorted(workbook.well_to_tag.items(), key=_well_key):
        category = category_of[tag]
        meta.append((category, tag, "WELL", well))
        for plate, attribute in [
            (workbook.well_to_sample, "SAMPLE"),
            (workbook.well_to_target, "TARGET"),
            (workbook.well_to_genome, "GENOME"),
        ]:
            value = plate.get(well)
            if value:
                # SAMPLE and TARGET end up as filename fields; GENOME is matched
                # against a key in the genomes map, so it is left verbatim. A
                # barnyard well's samples and genomes are joined with "+",
                # position by position (see split_multi).
                if attribute == "GENOME":
                    value = joint_genome(value)
                else:
                    value = JOINT_SEPARATOR.join(
                        sanitize_name(part, f"{attribute} for well {well}")
                        for part in split_multi(value))
                meta.append((category, tag, attribute, value))

    for tag, target in workbook.dpm_to_target.items():
        meta.append((category_of[tag], tag, "TARGET",
                     sanitize_name(target, f"target for DPM {tag}")))

    return meta


def genome_routes(workbook: Workbook) -> list[str]:
    """Every distinct GENOME value the library's barcodes carry, as route keys.

    These are exactly the files SPLIT_BY_GENOME writes per chunk, which is
    what the pipeline needs to know how many pieces each genome's merge waits
    for: a genome receives one from its own route and one from every barnyard
    route that includes it.
    """
    return sorted({route_key(value) for _c, _t, attribute, value in build_tag_meta(workbook)
                   if attribute == "GENOME"})


def sample_order(workbook: Workbook) -> list[str]:
    """The samples in the order the workbook lists them, named as the outputs
    name them: a side-by-side workbook's sample columns left to right; a
    plate's samples by their first well, A1, A2, ..., A12, B1 (a barnyard
    well's samples in the order written). The report's default sample order."""
    if workbook.samples:
        names = [sample.name for sample in workbook.samples]
    elif workbook.well_to_sample:
        names = [part for _well, value in sorted(workbook.well_to_sample.items(), key=_well_key)
                 for part in split_multi(value)]
    else:
        return [workbook.sample]
    order: list[str] = []
    for name in names:
        safe = sanitize_name(name, "Sample")
        if safe not in order:
            order.append(safe)
    return order


def _well_key(item: tuple[str, str]) -> tuple[str, int]:
    well = item[0]
    return well[0], int(well[1:])


def undetermined_wells(workbook: Workbook) -> list[str]:
    """Wells that carry a barcode but no sample -- these become 'undetermined'.

    Distinct from reads whose Round 1 barcode could not be identified at all, which
    are tagged as demultiplex failures instead.
    """
    if not workbook.well_to_sample:
        return []
    return sorted(
        (w for w in workbook.well_to_tag if not workbook.well_to_sample.get(w)),
        key=lambda w: (w[0], int(w[1:])),
    )


def render_adapter_config(workbook: Workbook, modality: str) -> str:
    """Render the .txt adapter configuration for one modality."""
    is_cdna = modality == "cDNA"
    layout = workbook.cdna_layout if is_cdna else workbook.gdna_layout
    if not layout:
        raise ValueError(f"{workbook.path}: no adapter layout defined for {modality}")

    read1 = layout.get("READ1", "")
    read2 = layout.get("READ2", "")
    used_categories = {
        c for c in (read1.split("|") + read2.split("|"))
        if c and c not in NON_ENCODED_TAG_CATEGORIES
    }

    lines: list[str] = [
        f"# Generated by epidex from {workbook.path.name}",
        f"#@meta is_single_cell = {1 if workbook.is_single_cell else 0}",
        f"#@meta experiment = {workbook.experiment}",
        f"#@meta kit = {workbook.kit}",
        f"#@meta kit_version = {workbook.kit_version}",
        f"#@meta modality = {modality}",
    ]
    library_file, library_sha = workbook.tag_library_files.get(modality, ("", ""))
    if library_file:
        lines += [f"#@meta tag_library = {library_file}",
                  f"#@meta tag_library_sha256 = {library_sha}"]
    lines.append("")

    lines.append(f"READ1 = {read1}" if read1 else "#READ1 =")
    lines.append(f"READ2 = {read2}" if read2 else "#READ2 =")
    if layout.get("SPACER"):
        lines.append(f"SPACER = {int(float(layout['SPACER']))}")
    if layout.get("LAXITY"):
        lines.append(f"LAXITY = {int(float(layout['LAXITY']))}")

    for key in ("TRIM_N_DPM_SUFFIX_BASES", "UMI_LENGTH"):
        if layout.get(key):
            lines.append(f"#@MAbID {key} = {int(float(layout[key]))}")

    # Passed through as written. ALLOW_ONE_DPM is deliberately not: it is a run
    # parameter (allow_one_dpm in nextflow.config), handed to the demultiplexer
    # on its command line, and a tag library cannot set it.
    for key in ("OPTIONAL_TAGS",):
        if layout.get(key):
            lines.append(f"#@MAbID {key} = {layout[key]}")
    if layout.get("ALLOW_ONE_DPM"):
        _note(f"{workbook.path.name}: the tag library sets ALLOW_ONE_DPM, "
              f"which is ignored -- set allow_one_dpm in nextflow.config instead")
    # A tag library may still name RPM AFTER_UMI_SEQUENCE; the generated config
    # always carries RPM, so downstream reads one spelling.
    for key in ("BEFORE_UMI_SEQUENCE", "RPM"):
        value = layout.get(key)
        if key == "RPM" and not value:
            value = layout.get("AFTER_UMI_SEQUENCE")
        if value:
            lines.append(f"#@MAbID {key} = {value}")

    lines += ["", "############", "# TAG META #", "############"]
    for category, tag, attribute, value in build_tag_meta(workbook):
        if category not in used_categories:
            continue
        lines.append(f"#@tagmeta {category}\t{tag}\t{attribute}\t{value}")

    lines += ["", "########", "# TAGS #", "########",
              "# CATEGORY\tNAME\tSEQUENCE\tNUM_MISMATCHES"]
    for tag in workbook.tags:
        if not tag.enabled or tag.category not in used_categories:
            continue
        if is_cdna and tag.category in GENOMIC_ONLY_CATEGORIES:
            continue
        lines.append(f"{tag.category}\t{tag.name}\t{tag.sequence}\t{tag.num_mismatches}")

    return "\n".join(lines) + "\n"


def sample_workbook(workbook: Workbook, sample: SampleColumn) -> Workbook:
    """The workbook as one of its side-by-side samples sees it.

    Its own DPMs, its own targets, its own name -- so the adapter config
    rendered from it is that sample's library, exactly as a one-sample workbook
    would have described it.
    """
    return replace(
        workbook,
        summary={**workbook.summary, "Sample": sample.name},
        dpm_to_target=dict(sample.dpm_to_target),
        tags=restrict_dpms_to_targets(workbook.tags, sample.dpm_to_target),
        samples=[],
    )


#: <experiment>_<sample>_S<n>_L<lane>_R1_001.fastq.gz, the Illumina naming.
#: The sample number, lane and chunk suffix are each optional.
_ILLUMINA_R1 = re.compile(
    r"^(?P<body>.+?)(?:_S\d+)?(?:_(?P<lane>L\d{3}))?_R1(?:_\d{3})?\.f(?:ast)?q\.gz$")


def sample_from_fastq(r1: Path, experiment: str) -> tuple[str, str]:
    """(sample, lane) named by an R1 file, the experiment prefix removed."""
    match = _ILLUMINA_R1.match(r1.name)
    if not match:
        raise ValueError(f"{r1.name}: cannot read a sample name from it; expected "
                         f"<experiment>_<sample>_S<n>_L<lane>_R1_001.fastq.gz")
    body = match.group("body")
    prefix = f"{experiment}_"
    if body.startswith(prefix):
        body = body[len(prefix):]
    return body, match.group("lane") or ""


def match_samples(workbook: Workbook, pairs: list[tuple[Path, Path]],
                  directory: Path) -> list[tuple[SampleColumn, str, Path, Path]]:
    """Each FASTQ pair with the workbook sample its file name names.

    Matched on the name as written, falling back to the sanitised spelling so
    a file named 7x1ug still finds a column headed 7x1µg. Failing both, a name
    that starts with a sample followed by ``_`` is that sample: facilities
    append a run or flowcell ID (``H3K4me3_FC0000001_S12_L007``),
    and the longest such sample wins so ``H3K4me1`` cannot claim a file of
    ``H3K4me1_ctrl``. A pair no column claims is an error -- there would be
    nothing to demultiplex it with -- and a column with no pair is reported
    and skipped.

    A sample with a FASTQ pattern (a unique part of its file name) is matched
    by that instead, so files can keep the names the sequencer gave them.
    When every sample has one, pairs no pattern picks are left out with a NOTE.
    """
    experiment = workbook.summary.get("Experiment", "")
    # A FASTQ pattern wins: it picks the sample's pair(s) by a part of the
    # file name, so Illumina's own names can stay as they are.
    pairs, claimed = _match_fastq_patterns(workbook, pairs, directory)
    patterned = {sample.name for sample, *_ in claimed}
    rest = [sample for sample in workbook.samples if sample.name not in patterned]
    by_name = {sample.name: sample for sample in rest}
    by_safe = {sanitize_name(sample.name, "Sample"): sample for sample in rest}

    def by_prefix(name: str) -> SampleColumn | None:
        safe = sanitize_name(name, "Sample")
        hits = [(len(key), sample) for table, value in ((by_name, name), (by_safe, safe))
                for key, sample in table.items() if value.startswith(f"{key}_")]
        return max(hits, key=lambda hit: hit[0])[1] if hits else None

    matched: list[tuple[SampleColumn, str, Path, Path]] = list(claimed)
    unclaimed: list[str] = []
    if not rest and pairs:
        # Every sample names its files: anything else in the directory (an
        # Undetermined pair, another experiment's) is not part of this one.
        print(f"NOTE: {workbook.path.name}: {len(pairs)} FASTQ pair(s) in {directory} match "
              f"no sample's FASTQ pattern and are not used: "
              f"{', '.join(r1.name for r1, _ in pairs)}", file=sys.stderr)
        pairs = []
    for r1, r2 in pairs:
        name, lane = sample_from_fastq(r1, experiment)
        sample = (by_name.get(name) or by_safe.get(sanitize_name(name, "Sample"))
                  or by_prefix(name))
        if sample is None:
            unclaimed.append(f"{r1.name} (sample {name!r})")
            continue
        matched.append((sample, lane, r1, r2))
    if unclaimed:
        raise ValueError(
            f"{directory}: no workbook sample for {', '.join(unclaimed)}. "
            f"The workbook's samples are: {', '.join(s.name for s in workbook.samples)}. "
            f"Name the files after the samples, or give each sample a FASTQ pattern "
            f"(a unique part of its file name).")
    found = {sample.name for sample, *_ in matched}
    for sample in workbook.samples:
        if sample.name not in found:
            print(f"NOTE: {workbook.path.name}: sample {sample.name!r} has no FASTQ pair "
                  f"in {directory}, skipping it", file=sys.stderr)
    return matched


def _lane_free(name: str) -> str:
    """An R1 file name without its lane number, so a run's lanes compare equal."""
    return re.sub(r"_L\d{3}(?=_R1)", "", name)


def check_lanes(what: str, pairs: list[tuple[Path, Path]]) -> None:
    """Several FASTQ pairs of one library must be lanes of one sequencing run.

    They are read as one library, so they are accepted only when their file
    names differ in the lane number alone (``_L001``, ``_L002``). Anything
    else -- another run (another flowcell or sample number), another library
    left in the folder -- is refused rather than merged into this one.
    """
    if len(pairs) < 2:
        return
    names = sorted(r1.name for r1, _ in pairs)
    if len({_lane_free(name) for name in names}) == 1:
        return
    raise ValueError(
        f"{what}: {len(pairs)} FASTQ pairs whose names differ in more than the lane number: "
        f"{', '.join(names)}. Only lanes of one sequencing run (names that differ in _L001, "
        f"_L002 ... alone) are read as one library. To combine separate sequencing runs of "
        f"the same library, concatenate them first, R1 with R1 and R2 with R2 in the same "
        f"order (cat run1_R1.fastq.gz run2_R1.fastq.gz > merged_R1.fastq.gz), and keep only "
        f"the merged pair in the folder. A pair of another library belongs in its own "
        f"folder. See 'Several lanes or sequencing runs' on the Workbook page.")


def _match_fastq_patterns(workbook: Workbook, pairs: list[tuple[Path, Path]], directory: Path):
    """Pairs claimed by the samples' FASTQ patterns, and the pairs left over.

    A pattern is a plain part of the R1 file name ("S14", "FANCD2_RUN1").
    It must pick exactly one pair, or several that differ only by lane (one
    sample sequenced on several lanes); two samples may not claim one pair.
    """
    claimed: list[tuple[SampleColumn, str, Path, Path]] = []
    taken: dict[Path, str] = {}
    problems: list[str] = []
    names = [r1.name for r1, _ in pairs]
    for sample in workbook.samples:
        pattern = sample.fastq.strip()
        if not pattern:
            continue
        hits = [(r1, r2) for r1, r2 in pairs if pattern in r1.name]
        if not hits:
            problems.append(f"sample {sample.name!r}: FASTQ pattern {pattern!r} matches no R1 "
                            f"file. The R1 files are: {', '.join(names) or 'none'}")
            continue
        distinct = {_lane_free(r1.name) for r1, _ in hits}
        if len(distinct) > 1:
            problems.append(f"sample {sample.name!r}: FASTQ pattern {pattern!r} matches "
                            f"{len(distinct)} different files ({', '.join(r1.name for r1, _ in hits)}); "
                            f"make it longer so it picks one")
            continue
        for r1, r2 in hits:
            if r1 in taken:
                problems.append(f"{r1.name} is claimed by both {taken[r1]!r} and {sample.name!r}")
                continue
            taken[r1] = sample.name
            lane = re.search(r"_(L\d{3})_R1", r1.name)
            claimed.append((sample, lane.group(1) if lane else "", r1, r2))
    if problems:
        raise ValueError(f"{workbook.path.name}: FASTQ patterns in {directory}:\n  "
                         + "\n  ".join(problems))
    return [(r1, r2) for r1, r2 in pairs if r1 not in taken], claimed


def find_fastq_pair(directory: Path) -> list[tuple[Path, Path]]:
    """Locate R1/R2 pairs in a modality directory.

    Filenames vary between datasets (``R1.fastq.gz`` and
    ``EXP001_gDNA_R1_sampled.fastq.gz`` both occur), so match on an R1 token
    and derive the mate by substitution rather than by sorting a flat list.
    """
    pairs = []
    for r1 in sorted(directory.glob("*.fastq.gz")) + sorted(directory.glob("*.fq.gz")):
        name = r1.name
        if "_R1" in name:
            mate = name.replace("_R1", "_R2", 1)
        elif name.startswith("R1"):
            mate = "R2" + name[2:]
        elif ".R1." in name:
            mate = name.replace(".R1.", ".R2.", 1)
        else:
            continue
        r2 = directory / mate
        if not r2.exists():
            raise FileNotFoundError(f"{r1} has no mate: expected {r2}")
        pairs.append((r1, r2))
    return pairs


def kit_record(rows: list[dict[str, str]]) -> dict:
    """What pipeline_info/kit.yml holds: the kit record of every library.

    Read back from the adapter configs the rows point at, so it is exactly
    what the tagger stamps into the BAMs. The top-level kit and kit version are
    there when every library agrees (a run is one workbook, so they do).
    """
    from . import __version__
    from .config import AdapterConfig

    libraries, seen = [], set()
    for row in rows:
        key = (row["experiment"], row["sample"], row["modality"], row["adapterConfig"])
        if key in seen:
            continue
        seen.add(key)
        record = AdapterConfig.from_file(row["adapterConfig"]).kit_record()
        record.pop("pipeline_version", None)
        libraries.append({"experiment": row["experiment"], "sample": row["sample"],
                          "modality": row["modality"], **record})
    out: dict = {"pipeline_version": __version__}
    for key in ("kit", "kit_version"):
        values = {library[key] for library in libraries if library.get(key)}
        if len(values) == 1:
            out[key] = values.pop()
    out["libraries"] = libraries
    return out


def write_kit_record(rows: list[dict[str, str]], path: str | Path) -> None:
    import yaml

    with open(path, "w") as handle:
        yaml.safe_dump(kit_record(rows), handle, sort_keys=False, default_flow_style=False)


def convert(
    xlsx_paths: list[str | Path],
    out_csv: str | Path,
    dry_run: bool = False,
    config_dir: str | Path | None = None,
    tag_library_dir: str | Path | None = None,
    data_dir: str | Path | None = None,
) -> list[dict[str, str]]:
    """Convert workbooks to a samplesheet.

    ``config_dir`` sends the generated adapter configs to one directory instead
    of writing them beside the FASTQs. The pipeline uses this so a run never
    mutates the user's data directory.

    ``data_dir`` is the directory holding the library's ``gDNA/`` and ``cDNA/``
    FASTQ directories. Without it they are looked for beside each workbook,
    which is how the libraries have been laid out so far. It names one
    library, so it takes one workbook: several workbooks each find their FASTQs
    beside themselves.
    """
    rows: list[dict[str, str]] = []

    # Excel writes a "~$name.xlsx" lock file next to any workbook that is
    # currently open. It matches an *.xlsx glob but is not a workbook, so a run
    # started while someone has the sheet open would otherwise die on a
    # confusing zip error.
    if not tag_library_dir:
        raise ValueError(
            "a tag library directory is required: read layouts, tag sequences and "
            "the plate map are kit properties and do not live in the workbook"
        )

    locked = [x for x in xlsx_paths if Path(x).name.startswith("~$")]
    for path in locked:
        print(f"NOTE: skipping Excel lock file {Path(path).name} "
              f"(the workbook is open somewhere)", file=sys.stderr)
    xlsx_paths = [x for x in xlsx_paths if Path(x).name not in
                  {Path(p).name for p in locked}]
    if not xlsx_paths:
        raise ValueError("no workbooks to convert (only Excel lock files were given)")
    if data_dir is not None:
        if len(xlsx_paths) > 1:
            raise ValueError(
                f"a data directory names one library, but {len(xlsx_paths)} workbooks "
                "were given; put each workbook beside its gDNA/cDNA directories instead")
        if not any((Path(data_dir) / subdir).is_dir() for subdir in MODALITY_DIRS.values()):
            raise ValueError(
                f"{data_dir} has no {' or '.join(f'{d}/' for d in MODALITY_DIRS.values())} "
                "directory; --input is the directory that holds them")

    for xlsx in xlsx_paths:
        workbook = read_workbook(xlsx, tag_library_dir=tag_library_dir)
        library_dir = Path(data_dir) if data_dir is not None else Path(xlsx).parent

        blank = undetermined_wells(workbook)
        if blank:
            print(
                f"NOTE: {workbook.path.name}: {len(blank)} well(s) have a barcode but no "
                f"sample and will be routed to 'undetermined': "
                f"{', '.join(blank[:8])}{'...' if len(blank) > 8 else ''}",
                file=sys.stderr,
            )

        for modality, subdir in MODALITY_DIRS.items():
            directory = library_dir / subdir
            if not directory.is_dir():
                continue

            pairs = find_fastq_pair(directory)
            if not pairs:
                print(f"WARNING: {directory} contains no FASTQ pairs, skipping", file=sys.stderr)
                continue

            if workbook.samples:
                rows += _side_by_side_rows(workbook, modality, directory, pairs,
                                           config_dir, dry_run)
                continue

            stem = 'cdna' if modality == 'cDNA' else 'gdna'
            if config_dir is not None:
                Path(config_dir).mkdir(parents=True, exist_ok=True)
                config_path = Path(config_dir) / f"{workbook.experiment}_{modality}_{stem}_adapter_config.txt"
            else:
                config_path = directory / f"{stem}_adapter_config.txt"
            text = render_adapter_config(workbook, "cDNA" if modality == "cDNA" else "gDNA")
            if dry_run:
                print(f"[dry-run] would write {config_path} ({len(text.splitlines())} lines)")
            else:
                config_path.write_text(text)

            layout = workbook.cdna_layout if modality == "cDNA" else workbook.gdna_layout
            trim = layout.get("TRIM_N_DPM_SUFFIX_BASES") or 0

            # The pairs in the directory are lanes of the one library, and
            # must be lanes of one run.
            check_lanes(f"{workbook.path.name}: {directory}", pairs)
            for index, (r1, r2) in enumerate(pairs):
                rows.append(
                    {
                        "experiment": workbook.experiment,
                        "sample": workbook.sample,
                        "lane": str(index + 1) if len(pairs) > 1 else "",
                        "modality": modality,
                        "adapterConfig": str(config_path.resolve()),
                        "forceTranscriptomeMapper": "true" if modality == "cDNA" else "false",
                        # Fragment files and cell-level matrices only make
                        # sense for single-cell libraries; bulk runs skip them.
                        "isSingleCell": "true" if workbook.is_single_cell else "false",
                        "trim_n_dpm_suffix_bases": str(int(float(trim))),
                        "R1": str(r1.resolve()),
                        "R2": str(r2.resolve()),
                        "description": workbook.description,
                        "genome": "",
                        # The keys SPLIT_BY_GENOME will route this library's
                        # reads to: each genome, and each barnyard combination.
                        "routes": " ".join(genome_routes(workbook)),
                        "kit": workbook.kit,
                        "kitVersion": workbook.kit_version,
                    }
                )

    if not rows:
        raise ValueError("No FASTQ pairs found for any workbook")

    if dry_run:
        print(f"[dry-run] would write {out_csv} with {len(rows)} rows")
    else:
        with open(out_csv, "w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=SAMPLESHEET_COLUMNS)
            writer.writeheader()
            writer.writerows(rows)
    return rows


def _side_by_side_rows(workbook: Workbook, modality: str, directory: Path,
                       pairs: list[tuple[Path, Path]], config_dir, dry_run: bool) -> list[dict]:
    """One samplesheet row, and one adapter config, per side-by-side sample.

    Each sample is its own library: its own DPM-to-target map, so its own
    config, and its own genome, carried in the row so its reads go straight to
    that reference instead of being routed by barcode.
    """
    if modality == "cDNA":
        raise ValueError(f"{workbook.path.name}: side-by-side samples are gDNA only")
    matched = match_samples(workbook, pairs, directory)
    lanes: dict[str, int] = {}
    for sample, *_ in matched:
        lanes[sample.name] = lanes.get(sample.name, 0) + 1
    for name, count in lanes.items():
        if count > 1:
            check_lanes(f"{workbook.path.name}: sample {name!r}",
                        [(r1, r2) for sample, _lane, r1, r2 in matched if sample.name == name])

    rows: list[dict] = []
    seen: dict[str, int] = {}
    for sample, lane, r1, r2 in matched:
        if not sample.dpm_to_target:
            raise ValueError(f"{workbook.path.name}: sample {sample.name!r} has FASTQs but "
                             f"no DPM with a target in its column, so nothing could "
                             f"demultiplex")
        view = sample_workbook(workbook, sample)
        name = view.sample
        # A sample's lanes share its name: the pipeline reads them as one
        # library. The lane column only tells them apart.
        seen[sample.name] = seen.get(sample.name, 0) + 1
        lane_label = (lane or str(seen[sample.name])) if lanes[sample.name] > 1 else ""
        if config_dir is not None:
            Path(config_dir).mkdir(parents=True, exist_ok=True)
            config_path = Path(config_dir) / f"{workbook.experiment}_{name}_{modality}_gdna_adapter_config.txt"
        else:
            config_path = directory / f"{name}_gdna_adapter_config.txt"
        text = render_adapter_config(view, "gDNA")
        if dry_run:
            print(f"[dry-run] would write {config_path} ({len(text.splitlines())} lines)")
        else:
            config_path.write_text(text)
        trim = view.gdna_layout.get("TRIM_N_DPM_SUFFIX_BASES") or 0
        rows.append({
            "experiment": workbook.experiment,
            "sample": name,
            "modality": modality,
            "adapterConfig": str(config_path.resolve()),
            "forceTranscriptomeMapper": "false",
            "isSingleCell": "true" if workbook.is_single_cell else "false",
            "trim_n_dpm_suffix_bases": str(int(float(trim))),
            "R1": str(r1.resolve()),
            "R2": str(r2.resolve()),
            "lane": lane_label,
            "description": workbook.description,
            "genome": route_key(joint_genome(sample.genome)) if sample.genome else "",
            "routes": route_key(joint_genome(sample.genome)) if sample.genome else "",
            "kit": workbook.kit,
            "kitVersion": workbook.kit_version,
        })
    return rows


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="epidex-samplesheet",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description="Convert MAbID xlsx configuration workbooks to a samplesheet "
                    "plus per-modality adapter configs.",
    )
    parser.add_argument("xlsx", nargs="+", help="Configuration workbook(s)")
    parser.add_argument("--out", required=True, help="Output samplesheet.csv")
    parser.add_argument("--dry-run", action="store_true",
                        help="Validate and report without writing anything")
    parser.add_argument("--tag-library",
                        help="Directory of per-modality tag library CSVs, used "
                             "for whichever sheets a workbook does not have")
    parser.add_argument("--config-dir",
                        help="Write adapter configs here instead of beside the FASTQs")
    parser.add_argument("--data-dir",
                        help="Directory holding the gDNA/ and cDNA/ FASTQ directories "
                             "(default: the workbook's own directory)")
    parser.add_argument("--kit-record",
                        help="Also write the kit, kit version and tag library of every "
                             "library to this YAML (pipeline_info/kit.yml)")
    args = parser.parse_args(argv)

    rows = convert(args.xlsx, args.out, dry_run=args.dry_run,
                   config_dir=args.config_dir, tag_library_dir=args.tag_library,
                   data_dir=args.data_dir)
    if args.kit_record and not args.dry_run:
        write_kit_record(rows, args.kit_record)
    print(f"{len(rows)} samplesheet row(s) from {len(args.xlsx)} workbook(s)", file=sys.stderr)
    for row in rows:
        print(f"  {row['experiment']}/{row['sample']}/{row['modality']}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
