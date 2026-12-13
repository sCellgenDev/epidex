"""Shared constants and small helpers for the MAbID pipeline tools."""

from __future__ import annotations

import gzip
import io
import re
import zipfile
from collections.abc import Iterable

MODALITIES = ("gDNA", "cDNA", "gDNA_negative_control")

#: Separator between tag values inside SAM tags (BC, CB). Never used in filenames.
TAG_DELIMITER = "|"

#: Separator between filename fields. Must be filesystem safe; "|" is not --
#: it breaks deeptools bamCoverage.
FILENAME_DELIMITER = "__"

#: Separator between the two epitopes of the ep tag. A single underscore, so an
#: epitope pair stays one "__"-separated filename field. Antibody target names
#: must therefore not contain "_"; they do not in any kit shipped here.
EPITOPE_PAIR_DELIMITER = "_"

#: EP placeholder for a ligation whose DPM was not resolved. Only reachable
#: with ALLOW_ONE_DPM, which is off by default: normally a fragment needs both
#: DPMs to demultiplex at all.
NO_TARGET = "None"

#: Placeholder written when a tag could not be resolved.
TAG_MISSING_VALUE = "."

#: Joins the samples and genomes of one barnyard well, position by position:
#: SAMPLE "HEK+NIH3T3" with GENOME "hg38+mm10". Not ";", which separates the
#: fields of an encoded read name, nor "|", which separates a cell id's; and
#: sanitize_name maps "+" to "-", so no sample name contains one.
JOINT_SEPARATOR = "+"


def route_key(genomes: str) -> str:
    """The reference a GENOME value is aligned to: 'mm10+hg38' -> 'hg38+mm10'.

    A barnyard well keeps its genomes in workbook order, because that order
    pairs them with its samples; the hybrid reference they are aligned to
    does not depend on it, so two wells listing the same genomes differently
    share one.
    """
    return JOINT_SEPARATOR.join(sorted(set(genomes.split(JOINT_SEPARATOR))))


def sample_for_genome(sample: str | None, genomes: str | None, genome: str | None) -> str | None:
    """The sample of a barnyard well that lives in `genome`.

    "HEK+NIH3T3" in a "hg38+mm10" well is HEK on hg38 and NIH3T3 on mm10. A
    single sample (a xenograft spans two genomes as one sample) is returned
    as it is, and so is anything that does not pair up.
    """
    if not sample or JOINT_SEPARATOR not in sample or not genomes or not genome:
        return sample
    samples = sample.split(JOINT_SEPARATOR)
    members = genomes.split(JOINT_SEPARATOR)
    if len(samples) != len(members) or genome not in members:
        return sample
    return samples[members.index(genome)]

#: Epitope label for transcriptome fragments, which carry no antibody barcode.
#: "RNA" rather than "cDNA" because it names the measurement, not the library
#: prep step, and it matches the 'rna' modality name used in h5mu and loom.
RNA_LABEL = "RNA"

#: Modality key for the transcriptome in multi-modal containers. Lowercase by
#: convention in the scverse ecosystem, where 'rna' is the expected name.
RNA_MODALITY = "rna"

#: Emitted instead of a barcode when a fragment carries no cell-identifying tags.
NO_BARCODE = "NoBarcode"

#: Barcode categories that identify a cell, in the order they appear in CB.
#: This is a deliberate choice, not the layout order: the layout reads the R2
#: construct outwards in (TAG3, TAG2, TAG1), while a cell is conventionally
#: named by its Round 1 barcode first. TAG1, TAG2 and TAG3 are the tag-library
#: categories of the Round 1, 2 and 3 tags.
CELL_BARCODE_CATEGORIES = ("TAG1", "TAG2", "TAG3")

#: Stands in for the two index digits of a round that did not resolve, after
#: the round's own digit: a cell barcode without its Round 2 tag is
#: ``1962..339``, nine characters like any other.
MISSING_ROUND_INDEX = ".."


#: Layout tokens for the cDNA molecular identifier and its two flanks. They are
#: part of the read structure and occupy bases on it, but they are not tags:
#: their widths come from the UMI settings rather than from a tag table, and the
#: UMI itself is read off the read rather than matched against a list.
#:
#: RPM is the RNA primer marker, the cDNA counterpart of the DPM, and it is what
#: sits after the UMI. Configurations naming it AFTER_UMI_SEQUENCE are read too.
UMI_CONSTRUCT_CATEGORIES = frozenset({"BEFORE_UMI_SEQUENCE", "UMI", "RPM"})

#: Layout tokens that describe structure without capturing a tag value, so they
#: get no slot in the barcode. SPACER is a fixed-width gap; the UMI construct
#: tokens are declared so a cDNA layout reads as the whole R2 construct rather
#: than stopping at the barcode triplet.
NON_ENCODED_TAG_CATEGORIES = frozenset({"SPACER"}) | UMI_CONSTRUCT_CATEGORIES

#: Tag categories the demultiplexer matches but the BC tag does not carry. The
#: LIGTAG is one constant sequence: finding it confirms the R2 construct and
#: places the DPM after it, and a read without it fails demultiplexing (OK:0),
#: but as a BC field it said the same thing on every read. It keeps its slot
#: in the read layout; it has none in BC (see AdapterConfig.barcode_layout).
UNWRITTEN_TAG_CATEGORIES = frozenset({"LIGTAG"})

#: Characters rejected in user-supplied names because they break downstream tools.
BANNED_CHARS = (
    TAG_DELIMITER,
    FILENAME_DELIMITER,
    "{", "}", "!", "(", ")", "[", "]", "#", "@", "'", '"', "\n", "\t",
)


_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def reverse_complement(sequence: str) -> str:
    """Reverse complement a DNA string, preserving case and passing N through."""
    return sequence.translate(_COMPLEMENT)[::-1]


#: Characters allowed in a name that becomes a "__"-separated filename field.
_NAME_SAFE = re.compile(r"[^A-Za-z0-9_]")
_UNDERSCORE_RUN = re.compile(r"_{2,}")


def sanitize_name(value: str, field_name: str = "name") -> str:
    """Make a name safe to use as one ``__``-separated field of a filename.

    Anything that is not a letter, digit or underscore becomes a dash. A single
    underscore is fine inside a name, but a run of two or more would look like a
    field separator, so runs collapse to one.
    """
    # The micro sign is common in sample names (7x1µg) and has an obvious ASCII
    # spelling; without this it would become a dash, 7x1-g.
    text = str(value).strip().replace("\u00b5", "u").replace("\u03bc", "u")
    text = _NAME_SAFE.sub("-", text)
    text = _UNDERSCORE_RUN.sub("_", text).strip("-")
    if not text:
        raise ValueError(f"{field_name} is empty after sanitisation (got {value!r})")
    return text


def cell_identity(read) -> str | None:
    """Name of the cell a read belongs to.

    CB already carries library, sample and the three round barcodes, so it is
    the whole identity and nothing has to be pasted together here. Bulk
    libraries have no cells -- their Round 3 tags are library complexity, not
    barcodes -- so there the sample alone names the column.
    """
    if read.has_tag("CB"):
        return str(read.get_tag("CB"))
    if read.has_tag("sm"):
        return str(read.get_tag("sm"))
    return None


def epitope_ends(read) -> list[str]:
    """The epitopes of a fragment's two ligations, in order.

    Ends whose DPM did not resolve are dropped rather than attributed to
    whatever the other end reported. A fragment with no pair at all -- cDNA,
    which has no DPM -- yields its single label.
    """
    if not read.has_tag("ep"):
        return []
    ends = str(read.get_tag("ep")).split(EPITOPE_PAIR_DELIMITER)
    return [end for end in ends if end != NO_TARGET]


# -- contig naming ----------------------------------------------------------
#
# Assemblies disagree about one prefix and nothing else: Ensembl calls a
# chromosome "1", UCSC calls it "chr1". Mixing a UCSC blacklist or GTF with an
# Ensembl FASTA is easy to do and fails silently -- every lookup misses, the
# blacklist filters nothing, no read is assigned a gene, and the output looks
# plausible. So every contig lookup in this pipeline goes through these.

def contig_variants(name: str) -> list[str]:
    """A contig's spellings, most-likely first: as given, then the other style."""
    if name.startswith("chr"):
        return [name, name[3:]]
    return [name, f"chr{name}"]


def contig_alias(name: str, known: Iterable[str]) -> str:
    """The spelling of `name` that `known` uses, or `name` if neither is there."""
    known = known if isinstance(known, (set, frozenset)) else set(known)
    for candidate in contig_variants(name):
        if candidate in known:
            return candidate
    return name


def open_bed(path) -> io.TextIOBase:
    """A BED file opened as text: plain, gzip or bgzip, or a ``.zip`` holding one.

    Compression is told from the file's first bytes rather than its name, as R's
    ``file()`` does in the report (notebooks/R/10-io.R, read_bed_lines), and a
    zip archive's BED is picked by the same rule as there.
    """
    path = str(path)
    if path.lower().endswith(".zip"):
        archive = zipfile.ZipFile(path)
        try:
            member = archive.open(zip_bed_member(path, archive.namelist()))
        finally:
            # The member keeps the archive's file open until it is closed itself.
            archive.close()
        return io.TextIOWrapper(member, encoding="utf-8")
    with open(path, "rb") as probe:
        gzipped = probe.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rt", encoding="utf-8") if gzipped else open(path, encoding="utf-8")


def zip_bed_member(path: str, names: Iterable[str]) -> str:
    """The BED inside a zip archive: its one ``.bed`` member, or its only file."""
    # Directories, and the resource forks a Mac adds to an archive it makes.
    members = [n for n in names
               if not n.endswith("/") and not re.search(r"(^|/)(__MACOSX/|\._)", n)]
    beds = [n for n in members if n.lower().endswith(".bed")]
    pick = beds if len(beds) == 1 else members if len(members) == 1 else []
    if not pick:
        raise ValueError(f"{path}: expected one .bed file in the zip archive, found "
                         f"{', '.join(members) or 'nothing'}")
    if re.search(r"\.(gz|bgz|bz2|xz|zip)$", pick[0], re.IGNORECASE):
        raise ValueError(f"{path}: {pick[0]} is compressed inside the zip archive; "
                         "give the .bed or .bed.gz itself")
    return pick[0]


def naming_style(names: Iterable[str]) -> str:
    """'ucsc', 'ensembl' or 'mixed', from how the contigs are spelled."""
    prefixed = sum(1 for name in names if str(name).startswith("chr"))
    total = sum(1 for _ in names) if not hasattr(names, "__len__") else len(names)
    if not total:
        return "unknown"
    if prefixed == total:
        return "ucsc"
    if prefixed == 0:
        return "ensembl"
    return "mixed"


#: Size classes used to summarise any fragment-length distribution. The first
#: boundary is where a fragment stops being long enough to align uniquely, the
#: last is past what a 4-cutter double digest can produce.
SIZE_CLASSES = ((0, 50), (50, 150), (150, 300), (300, 600), (600, 1000), (1000, None))


def distribution_statistics(histogram: dict[int, int]) -> dict | None:
    """Summarise a length -> count histogram.

    Quantiles are read off the cumulative counts rather than by expanding the
    histogram into a sample, so this costs the number of distinct lengths
    rather than the number of observations -- the observed distribution has a
    few thousand of the first and hundreds of millions of the second.

    Returns None for an empty histogram, which is what a single-end run
    produces: a fragment length is a property of a pair.
    """
    counts = {int(k): int(v) for k, v in histogram.items() if int(v) > 0}
    if not counts:
        return None

    lengths = sorted(counts)
    total = sum(counts.values())
    running = 0
    quantile_targets = {"q25": 0.25 * total, "median": 0.5 * total, "q75": 0.75 * total}
    quantiles: dict[str, int] = {}
    weighted = 0
    classes = {_class_label(low, high): 0 for low, high in SIZE_CLASSES}
    for length in lengths:
        count = counts[length]
        weighted += length * count
        running += count
        for name, target in quantile_targets.items():
            if name not in quantiles and running >= target:
                quantiles[name] = length
        for low, high in SIZE_CLASSES:
            if length >= low and (high is None or length < high):
                classes[_class_label(low, high)] += count
                break

    return {
        "count": total,
        "mean": round(weighted / total, 1),
        "median": quantiles.get("median", lengths[-1]),
        "q25": quantiles.get("q25", lengths[0]),
        "q75": quantiles.get("q75", lengths[-1]),
        "min": lengths[0],
        "max": lengths[-1],
        "size_classes": classes,
    }


def _class_label(low: int, high: int | None) -> str:
    return f"{low}-{high}" if high is not None else f"{low}+"


# ----------------------------------------------------------------- kit record --

#: What every output records about the barcodes it was made with.
KIT_RECORD_KEYS = ("kit", "kit_version", "tag_library", "tag_library_sha256",
                   "pipeline_version")

#: First word of the BAM header @CO line that carries the kit record.
KIT_RECORD_PREFIX = "epidex-kit"


def kit_record_comment(record: dict) -> str:
    """The @CO text: ``epidex-kit kit=ChromaPlex kit_version=v1 ...``."""
    fields = [f"{key}={str(record.get(key) or '').replace(' ', '_')}"
              for key in KIT_RECORD_KEYS if record.get(key)]
    return " ".join([KIT_RECORD_PREFIX, *fields])


def kit_record_from_header(header: dict) -> dict:
    """The kit record in a BAM header (as ``AlignmentHeader.to_dict()``), or {}."""
    for comment in header.get("CO", []) or []:
        words = str(comment).split()
        if words and words[0] == KIT_RECORD_PREFIX:
            return dict(word.split("=", 1) for word in words[1:] if "=" in word)
    return {}


def with_kit_record(header: dict, record: dict) -> dict:
    """A copy of `header` carrying `record` as its only epidex-kit @CO line."""
    out = dict(header)
    if not any(record.get(key) for key in KIT_RECORD_KEYS):
        return out
    kept = [c for c in out.get("CO", []) or []
            if not str(c).split() or str(c).split()[0] != KIT_RECORD_PREFIX]
    out["CO"] = kept + [kit_record_comment(record)]
    return out


def kit_record_from_bams(paths: Iterable) -> dict:
    """The kit record of the first BAM in `paths` that carries one, or {}."""
    import pysam

    for path in paths:
        with pysam.AlignmentFile(str(path), check_sq=False) as handle:
            record = kit_record_from_header(handle.header.to_dict())
        if record:
            return record
    return {}


def kit_record_from_uns(unses: Iterable) -> dict:
    """The first ``uns['epidex']`` kit record among AnnData ``uns`` mappings, or {}."""
    for uns in unses:
        record = uns.get(KIT_RECORD_UNS_KEY) if uns is not None else None
        if record:
            return {str(k): str(v) for k, v in dict(record).items()}
    return {}


#: Where an AnnData / MuData keeps the kit record: ``.uns['epidex']``.
KIT_RECORD_UNS_KEY = "epidex"


def merge_kit_records(records: list[dict]) -> dict:
    """One record for several: a value they share stays as it is; values that
    differ (gDNA and cDNA tag libraries) are joined with ',' in first-seen order."""
    merged = {}
    for key in dict.fromkeys(k for record in records for k in record):
        values = list(dict.fromkeys(str(r[key]) for r in records if r.get(key)))
        merged[key] = ",".join(values)
    return merged
