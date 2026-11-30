"""Divide a barnyard chunk between the genomes its reads aligned to.

A barnyard well holds cells of several species (or a xenograft, one sample of
two). Its reads are aligned once, against a hybrid reference holding every
member genome's contigs under a ``<genome>|`` prefix, so each read lands on
whichever species it fits best: a read of a sequence the two genomes share
gets a low MAPQ there and is rejected downstream like any other multi-mapper.

This step takes that alignment and writes one BAM per member genome, contig
names back to the member's own, so tagging, merging and everything after it
runs on each genome exactly as it does for a well of a single species.

A fragment goes where its primary alignments are:

- both mates (or the one aligned mate) on one genome: that genome;
- mates on two genomes, a chimera: the genome of the mate with the higher
  MAPQ; the other mate becomes unaligned beside it. A tie goes to the first
  member, and is counted;
- nothing aligned: the first member, so the read is still counted where its
  library's reads are counted (as unaligned), not lost.

Secondary and supplementary records on another genome than their fragment's
are dropped, and SA tags keep only the entries on the fragment's genome.

A barnyard well may also hold one sample per genome (SAMPLE "HEK+NIH3T3",
GENOME "hg38+mm10"). The read name carries only the barcode; the tagger,
told the genome of its chunk, names the sample (sm, CB) from it.

For the species call, every fragment with a primary alignment at or above the
MAPQ threshold is counted per barcode and genome (and per epitope, once for
each of its two ligation events). epidex-barnyard turns those counts into a
call per cell.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import sys
from collections import Counter

import pysam

from .config import AdapterConfig
from .core import JOINT_SEPARATOR, TAG_MISSING_VALUE, sample_for_genome
from .tagger import fragment_from_barcode

#: Between the genome and the contig name in a hybrid reference: 'hg38|chr1'.
CONTIG_SEPARATOR = "|"

#: The epitope column's value on rows that count fragments, not ligations.
FRAGMENTS = "*"

#: Tags that describe an alignment, dropped when a mate is made unaligned.
ALIGNMENT_TAGS = ("NM", "MD", "AS", "ms", "nn", "tp", "cm", "s1", "s2", "de", "rl",
                  "SA", "MC", "mR", "zd")


def member_headers(header: pysam.AlignmentHeader, members: list[str]):
    """Each member's header, and hybrid tid -> (member, member tid)."""
    source = header.to_dict()
    sequences = source.get("SQ", [])
    by_member: dict[str, list[dict]] = {member: [] for member in members}
    tid_map: dict[int, tuple[str, int]] = {}
    for tid, entry in enumerate(sequences):
        genome, separator, contig = entry["SN"].partition(CONTIG_SEPARATOR)
        if not separator or genome not in by_member:
            raise ValueError(f"contig {entry['SN']!r} carries no member prefix "
                             f"({', '.join(m + CONTIG_SEPARATOR for m in members)})")
        tid_map[tid] = (genome, len(by_member[genome]))
        by_member[genome].append({**entry, "SN": contig})
    headers = {}
    for member in members:
        out = {key: value for key, value in source.items() if key != "SQ"}
        out["SQ"] = by_member[member]
        headers[member] = pysam.AlignmentHeader.from_dict(out)
    return headers, tid_map


def _strip_sa(value: str, genome: str) -> str:
    """SA entries on `genome`, prefix removed; others dropped."""
    prefix = genome + CONTIG_SEPARATOR
    kept = [entry[len(prefix):] for entry in value.split(";") if entry.startswith(prefix)]
    return "".join(entry + ";" for entry in kept)


def _make_unaligned(read: pysam.AlignedSegment, mate: pysam.AlignedSegment, mate_tid: int) -> None:
    """Turn a primary record into an unaligned mate placed beside `mate`."""
    read.is_unmapped = True
    read.is_proper_pair = False
    read.mapping_quality = 0
    read.cigartuples = None
    read.reference_id = mate_tid
    read.reference_start = mate.reference_start
    read.next_reference_id = mate_tid
    read.next_reference_start = mate.reference_start
    read.mate_is_reverse = mate.is_reverse
    read.mate_is_unmapped = False
    read.template_length = 0
    for tag in ALIGNMENT_TAGS:
        if read.has_tag(tag):
            read.set_tag(tag, None)


class BarcodeInfo:
    """What a barcode says about its fragment, resolved once per barcode."""

    __slots__ = ("barcode", "well", "joint_sample", "genomes", "targets")

    def __init__(self, barcode: str, config: AdapterConfig):
        fragment = fragment_from_barcode(barcode, config)
        cell = config.is_single_cell and fragment.has_cell_barcode
        self.barcode = fragment.cell_barcode if cell else TAG_MISSING_VALUE
        self.well = fragment.meta_value("WELL") or TAG_MISSING_VALUE
        self.joint_sample = fragment.meta_value("SAMPLE") or TAG_MISSING_VALUE
        self.genomes = fragment.meta_value("GENOME") or ""
        self.targets = [target or TAG_MISSING_VALUE for target in fragment.target_pair()]

    def sample(self, genome: str) -> str:
        return sample_for_genome(self.joint_sample, self.genomes, genome) or TAG_MISSING_VALUE


def _encoded_field(qname: str, key: str) -> str | None:
    _origin, separator, encoded = qname.partition("::")
    if not separator:
        return None
    for text in encoded.split(";"):
        if text.startswith(key + ":"):
            return text[len(key) + 1:]
    return None


def _groups(infile):
    """Records sharing a read name, in file order (aligners emit them together)."""
    group: list[pysam.AlignedSegment] = []
    name = None
    for read in infile:
        if read.query_name != name and group:
            yield group
            group = []
        name = read.query_name
        group.append(read)
    if group:
        yield group


def split(bam_in: str, out_prefix: str, members: list[str], config: AdapterConfig,
          min_mapq: int, threads: int = 1):
    """Write <out_prefix>.<member>.bam per member; return (statistics, counts)."""
    stats: Counter = Counter()
    counts: Counter = Counter()
    barcodes: dict[str, BarcodeInfo] = {}

    with pysam.AlignmentFile(bam_in, "rb", threads=threads) as infile:
        headers, tid_map = member_headers(infile.header, members)
        outputs = {
            member: pysam.AlignmentFile(f"{out_prefix}.{member}.bam", "wb",
                                        header=headers[member], threads=threads)
            for member in members
        }
        try:
            for group in _groups(infile):
                primaries = [r for r in group if not r.is_secondary and not r.is_supplementary]
                aligned = [r for r in primaries if not r.is_unmapped and r.reference_id >= 0]
                species = {tid_map[r.reference_id][0] for r in aligned}

                if not species:
                    genome, kind = members[0], "unaligned"
                elif len(species) == 1:
                    genome, kind = next(iter(species)), "one_genome"
                else:
                    ranked = sorted(aligned, key=lambda r: (-r.mapping_quality,
                                                            members.index(tid_map[r.reference_id][0])))
                    tie = ranked[0].mapping_quality == ranked[1].mapping_quality
                    genome = tid_map[ranked[0].reference_id][0]
                    kind = "cross_genome_tie" if tie else "cross_genome"
                stats[f"fragments_{kind}"] += 1
                stats[f"fragments_to_{genome}"] += 1

                # The mate that stays aligned, for placing one made unaligned.
                anchor = next((r for r in aligned if tid_map[r.reference_id][0] == genome), None)

                qname = group[0].query_name
                barcode = _encoded_field(qname, "BC") or ""
                info = barcodes.get(barcode)
                if info is None:
                    info = barcodes[barcode] = BarcodeInfo(barcode, config)
                sample = info.sample(genome)

                if any(r.mapping_quality >= min_mapq for r in aligned
                       if tid_map[r.reference_id][0] == genome):
                    key = (info.barcode, info.well, sample, genome)
                    counts[key + (FRAGMENTS,)] += 1
                    for target in info.targets:
                        counts[key + (target,)] += 1

                out = outputs[genome]
                for read in group:
                    on_other = (not read.is_unmapped and read.reference_id >= 0
                                and tid_map[read.reference_id][0] != genome)
                    if on_other:
                        if read.is_secondary or read.is_supplementary:
                            stats["records_dropped_other_genome"] += 1
                            continue
                        _make_unaligned(read, anchor, tid_map[anchor.reference_id][1])
                        stats["mates_made_unaligned"] += 1
                    elif read.reference_id >= 0:
                        member, tid = tid_map[read.reference_id]
                        # An unaligned mate placed beside its partner on the other genome.
                        read.reference_id = tid if member == genome else (
                            tid_map[anchor.reference_id][1] if anchor else -1)
                    if read.next_reference_id >= 0:
                        member, tid = tid_map[read.next_reference_id]
                        if member == genome:
                            read.next_reference_id = tid
                        else:
                            # The partner went unaligned: point at where it now sits.
                            read.mate_is_unmapped = True
                            read.is_proper_pair = False
                            read.template_length = 0
                            read.next_reference_id = read.reference_id
                            read.next_reference_start = read.reference_start
                            if read.has_tag("MC"):
                                read.set_tag("MC", None)
                    if read.has_tag("SA"):
                        kept = _strip_sa(str(read.get_tag("SA")), genome)
                        read.set_tag("SA", kept or None)
                    out.write(read)
                    stats[f"records_to_{genome}"] += 1
        finally:
            for handle in outputs.values():
                handle.close()
    return stats, counts


COUNT_COLUMNS = ("barcode", "well", "sample", "genome", "epitope", "count")


def write_counts(path: str, counts: Counter) -> None:
    with gzip.open(path, "wt", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(COUNT_COLUMNS)
        for key, count in sorted(counts.items()):
            writer.writerow([*key, count])


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="epidex-split-species",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description=__doc__.split("\n\n")[0],
    )
    parser.add_argument("--bam-in", required=True, help="Name-grouped alignment to the hybrid reference")
    parser.add_argument("--members", required=True,
                        help="The hybrid's genomes, '+'-joined in its contig-prefix names (hg38+mm10)")
    parser.add_argument("--config", required=True, help="Adapter configuration .txt")
    parser.add_argument("--out-prefix", required=True, help="Writes <prefix>.<genome>.bam per member")
    parser.add_argument("--counts", required=True, help="Per-barcode counts (.tsv.gz)")
    parser.add_argument("--min-mapping-quality", type=int, default=10)
    parser.add_argument("--statistics")
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args(argv)

    members = [m for m in args.members.split(JOINT_SEPARATOR) if m]
    config = AdapterConfig.from_file(args.config)
    stats, counts = split(args.bam_in, args.out_prefix, members, config,
                          args.min_mapping_quality, args.threads)
    write_counts(args.counts, counts)

    total = sum(v for k, v in stats.items() if k.startswith("fragments_to_"))
    for key, value in sorted(stats.items()):
        print(f"  {key:36s} {value:>10}", file=sys.stderr)
    if args.statistics:
        import yaml
        with open(args.statistics, "w") as handle:
            yaml.safe_dump({"species_split": {"members": members, "fragments": total,
                                              **{k: int(v) for k, v in sorted(stats.items())}}},
                           handle, default_flow_style=False)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
