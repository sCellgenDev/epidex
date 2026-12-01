"""GFF3 to GTF, so a genome annotated only in GFF3 can be used as is.

The pipeline reads its annotation as GTF in two places: STAR builds its
splice-junction database from the ``exon`` lines (``gene_id``,
``transcript_id``), and the gene index behind cDNA tagging and the gene matrix
reads the ``gene`` lines (``gene_id``, ``gene_name``). A GFF3 in a genome's
directory is converted once, on first use, and the GTF is cached beside the
other indexes.

What GFF3 files differ in, and how it is read here:

* The gene layer. Ensembl and RefSeq nest exon -> transcript -> gene. Some
  files have no gene layer: a top-level mRNA with its exons is then both the
  gene and its only transcript.
* Identifiers. ``gene_id``/``transcript_id`` attributes when present (Ensembl
  has them), otherwise the ``ID`` without its type prefix (``gene:``,
  ``gene-``, ``transcript:``, ``rna-``).
* Gene names: ``Name``, else ``gene_name``, else ``gene`` (RefSeq).
* Exons. A transcript with CDS but no exon lines (common in prokaryotic and
  some draft annotations) gets its CDS as exons, so STAR still sees it.
* One exon line may name several transcripts (``Parent=t1,t2``); it is
  written for each.

    epidex-gff2gtf annotation.gff3.gz annotation.gtf.gz
"""
from __future__ import annotations

import argparse
import gzip
import sys
from sys import intern
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, Iterator
from urllib.parse import unquote

#: Feature types that carry a transcript's structure.
EXON_TYPES = {"exon"}
CDS_TYPES = {"CDS"}
#: A top-level feature of one of these types is a gene even without children.
GENE_SUFFIXES = ("gene",)
GENE_PREFIXES = ("gene:", "gene-")
#: The attributes the conversion reads; everything else is dropped on reading,
#: which keeps a whole mammalian GFF3 (millions of lines) to a few GB.
KEEP = frozenset({"ID", "Parent", "gene_id", "transcript_id", "Name", "gene_name", "gene",
                  "biotype", "gene_biotype", "gene_type", "transcript_biotype",
                  "transcript_type"})
TRANSCRIPT_PREFIXES = ("transcript:", "rna-")
PARENT_ONLY = frozenset({"Parent"})
_NO_ATTRS: dict[str, list[str]] = {}


class GffError(ValueError):
    """The file cannot be converted; the message says why."""


@dataclass(slots=True)
class Feature:
    seqid: str
    source: str
    type: str
    start: int
    end: int
    strand: str
    phase: str
    attrs: dict[str, list[str]]
    parents: tuple[str, ...]
    order: int

    @property
    def id(self) -> str | None:
        return self.attrs.get("ID", [None])[0]

    def first(self, *keys: str) -> str | None:
        for key in keys:
            if self.attrs.get(key):
                return self.attrs[key][0]
        return None


@dataclass(slots=True)
class Transcript:
    feature: Feature
    exons: list[Feature] = field(default_factory=list)
    cds: list[Feature] = field(default_factory=list)


def _open(path: str | Path, mode: str = "rt"):
    return gzip.open(path, mode) if str(path).endswith(".gz") else open(path, mode)


def _attributes(text: str, line_number: int, keep: frozenset[str] = KEEP) -> dict[str, list[str]]:
    attrs: dict[str, list[str]] = {}
    for part in text.strip().strip(";").split(";"):
        part = part.strip()
        if not part:
            continue
        if "=" not in part:
            if '"' in part:
                raise GffError(f"line {line_number} has GTF-style attributes ({part!r}): "
                               f"this file is a GTF already; name it *.gtf or *.gtf.gz")
            continue
        key, value = part.split("=", 1)
        key = unquote(key.strip())
        if key in keep:
            attrs[key] = [unquote(v) for v in value.split(",")]
    return attrs


def read_gff(path: str | Path) -> list[Feature]:
    with _open(path) as handle:
        return read_lines(handle)


def read_gff_text(text: str) -> list[Feature]:
    return read_lines(text.splitlines(keepends=True))


def read_lines(lines: Iterable[str]) -> list[Feature]:
    features: list[Feature] = []
    for number, line in enumerate(lines, 1):
        if line.startswith("##FASTA"):
            break
        if not line.strip() or line.startswith("#"):
            continue
        fields = line.rstrip("\n").split("\t")
        if len(fields) != 9:
            raise GffError(f"line {number} has {len(fields)} tab-separated columns, not 9")
        seqid, source, ftype, start, end, _score, strand, phase, attributes = fields
        try:
            begin, finish = int(start), int(end)
        except ValueError as err:
            raise GffError(f"line {number}: start and end must be numbers") from err
        # An exon or CDS needs only its parents; the rest of its line is
        # repeated from its transcript. Its attributes are one shared
        # empty dict, its parents a tuple: there are millions of them.
        part = ftype in EXON_TYPES or ftype in CDS_TYPES
        attrs = _attributes(attributes, number, PARENT_ONLY if part else KEEP)
        parents = tuple(intern(p) for p in attrs.pop("Parent", ()))
        features.append(Feature(intern(seqid), intern(source), intern(ftype), begin, finish,
                                intern(strand), intern(phase), _NO_ATTRS if part else attrs,
                                parents, len(features)))
    return features


def _strip(value: str, prefixes: tuple[str, ...]) -> str:
    for prefix in prefixes:
        if value.startswith(prefix):
            return value[len(prefix):]
    return value


def _quote(value: str) -> str:
    return value.replace('"', "'").replace(";", ",")


def _line(f: Feature, ftype: str, start: int, end: int, attrs: list[tuple[str, str]],
          phase: str = ".") -> str:
    text = " ".join(f'{key} "{_quote(value)}";' for key, value in attrs if value)
    return "\t".join([f.seqid, f.source, ftype, str(start), str(end), ".", f.strand,
                      phase, text]) + "\n"


def convert(features: list[Feature], counts: dict[str, int]) -> Iterator[str]:
    """The GTF lines for the features, one at a time (a whole genome's would
    take gigabytes as a list); counts gets what was written and skipped."""
    by_id: dict[str, Feature] = {}
    for f in features:
        # exon and CDS lines may share an ID (a discontinuous feature); only
        # the features that can be parents are looked up.
        if f.id and f.type not in EXON_TYPES | CDS_TYPES:
            by_id.setdefault(f.id, f)

    transcripts: dict[str, Transcript] = {}
    orphans = 0
    for f in features:
        if f.type not in EXON_TYPES | CDS_TYPES:
            continue
        if not f.parents:
            orphans += 1
            continue
        for parent_id in f.parents:
            parent = by_id.get(parent_id)
            if parent is None:
                orphans += 1
                continue
            transcript = transcripts.setdefault(parent_id, Transcript(parent))
            (transcript.exons if f.type in EXON_TYPES else transcript.cds).append(f)

    # Each transcript's gene: its parent, or itself when it has none.
    genes: dict[str, list[Transcript]] = {}
    gene_features: dict[str, Feature] = {}
    for tid, transcript in transcripts.items():
        parent_ids = transcript.feature.parents
        gene = by_id.get(parent_ids[0]) if parent_ids else None
        gene = gene or transcript.feature
        key = gene.id or tid
        gene_features.setdefault(key, gene)
        genes.setdefault(key, []).append(transcript)
    # Genes without any exon or CDS still belong in the gene index.
    for f in features:
        if (f.id and not f.parents and f.id not in gene_features
                and f.type.lower().endswith(GENE_SUFFIXES)):
            gene_features[f.id] = f
            genes[f.id] = []

    if not gene_features:
        raise GffError("no genes, transcripts or exons found")
    counts.update(genes=0, transcripts=0, exons=0, cds=0, orphans=orphans)
    for key in sorted(gene_features, key=lambda k: gene_features[k].order):
        gene = gene_features[key]
        members = genes[key]
        gene_id = gene.first("gene_id") or _strip(key, GENE_PREFIXES)
        name = gene.first("Name", "gene_name", "gene")
        biotype = gene.first("biotype", "gene_biotype", "gene_type")
        gene_attrs = [("gene_id", gene_id), ("gene_name", name), ("gene_biotype", biotype)]
        start = min([gene.start] + [t.feature.start for t in members])
        end = max([gene.end] + [t.feature.end for t in members])
        yield _line(gene, "gene", start, end, gene_attrs)
        counts["genes"] += 1
        for transcript in sorted(members, key=lambda t: t.feature.order):
            t = transcript.feature
            transcript_id = (t.first("transcript_id")
                             or _strip(t.id or gene_id, TRANSCRIPT_PREFIXES))
            t_attrs = gene_attrs + [("transcript_id", transcript_id),
                                    ("transcript_name", t.first("Name")),
                                    ("transcript_biotype", t.first("biotype", "transcript_biotype",
                                                                   "transcript_type"))]
            exons = transcript.exons or transcript.cds
            span = exons or [t]
            yield _line(t, "transcript", min(x.start for x in span),
                        max(x.end for x in span), t_attrs)
            counts["transcripts"] += 1
            ordered = sorted(exons, key=lambda x: x.start, reverse=t.strand == "-")
            for number, exon in enumerate(ordered, 1):
                yield _line(exon, "exon", exon.start, exon.end,
                            t_attrs + [("exon_number", str(number))])
                counts["exons"] += 1
            for cds in sorted(transcript.cds, key=lambda x: x.start):
                yield _line(cds, "CDS", cds.start, cds.end, t_attrs, cds.phase)
                counts["cds"] += 1


def gff_to_gtf(source: str | Path, target: str | Path) -> dict[str, int]:
    """Convert a GFF3 (optionally gzipped) to a GTF (gzipped when the name ends in .gz)."""
    counts: dict[str, int] = {}
    lines = convert(read_gff(source), counts)
    first = next(lines)            # raises GffError before anything is written
    with _open(target, "wt") as out:
        out.write(f"#!converted from {Path(source).name} by epidex-gff2gtf\n")
        out.write(first)
        out.writelines(lines)
    return counts


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="epidex-gff2gtf", description=__doc__.split("\n\n")[0])
    parser.add_argument("gff", help="GFF3 annotation, optionally gzipped")
    parser.add_argument("gtf", help="GTF to write (gzipped when it ends in .gz)")
    args = parser.parse_args(argv)
    try:
        counts = gff_to_gtf(args.gff, args.gtf)
    except (GffError, OSError) as err:
        print(f"ERROR: {args.gff}: {err}", file=sys.stderr)
        return 1
    print(f"{args.gff} -> {args.gtf}: {counts['genes']} genes, {counts['transcripts']} "
          f"transcripts, {counts['exons']} exons, {counts['cds']} CDS", file=sys.stderr)
    if counts["orphans"]:
        print(f"NOTE: {counts['orphans']} exon/CDS line(s) name no known parent and were "
              f"skipped", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
