"""Split a merged tagged BAM into one BAM per sample and epitope.

Every MAbID fragment carries two DPM ligations, and the ``EP`` tag holds both
in order. Which of those a fragment should be attributed to depends on the
question being asked, so three ligation modes are offered:

``homotone``    only fragments whose two ligations report the same epitope.
                Cleanest signal: both ends agree.
``heterotone``  only fragments whose two ligations report different epitopes.
                These are the co-occurrence events; each epitope gets a copy.
``all``         every ligation end, whatever it reports. A homotone fragment
                therefore contributes **two** records to its epitope's file and
                a heterotone fragment one record to each of two files, so the
                totals across the three modes stay consistent.

A fragment with only one resolved ligation -- which needs ``ALLOW_ONE_DPM``,
without which it does not demultiplex -- is written to ``all`` and to
``heterotone``, one record each, and **not** to ``homotone``: with one end
unread there is no evidence the two ligations agree. Every fragment therefore
still lands in exactly one of homotone and heterotone, so
``all == homotone + heterotone`` holds per epitope file. The ligation that was
read is a real event and is reported; the one that was not is not invented, so
it carries the weight of each half of a heterotone fragment, and half that of a
homotone fragment, which observed two.

Output is written in one streaming pass: the input is coordinate sorted, so
each output is sorted the moment it is written.
"""

from __future__ import annotations

import argparse
import csv
import sys
from collections import Counter
from pathlib import Path

import pysam

from .regions import Region, iter_region, plan
from .core import FILENAME_DELIMITER, TAG_MISSING_VALUE, cell_identity, epitope_ends
from .counting import counts_once
from .cut_sites import has_cut_site
from .tiles import IN_MATRIX, MatrixFootprint, read_chrom_sizes

MODES = ("homotone", "heterotone", "all")

#: Written when a read carries no sample tag at all.
UNKNOWN_SAMPLE = "unknown"

#: Rejection reason for a record on a contig outside the chromosome set.
OFF_CHROMOSOME_SET = "off_chromosome_set"


def epitopes_of(read: pysam.AlignedSegment, single_ligation: bool = False) -> list[str]:
    """The ligation ends of a fragment, in order.

    ``EP`` already names both, so a homotone fragment yields its epitope twice
    with no expansion step -- that is what makes it count twice under ``all``.
    A ligation whose DPM did not resolve is dropped rather than attributed to
    the epitope the other end reported, so the length of this list is how many
    ligations were actually observed: two normally, one under ``ALLOW_ONE_DPM``.

    ``single_ligation`` is for cDNA, which carries no DPM and so has no second
    ligation to count. Its ``EP`` tag is the modality name, and doubling it
    would simply double every transcript count.
    """
    epitopes = epitope_ends(read)
    if single_ligation:
        return epitopes[:1]
    return epitopes


def sample_of(read: pysam.AlignedSegment) -> str:
    for tag in ("sm", "LB"):
        if read.has_tag(tag):
            return str(read.get_tag(tag))
    return UNKNOWN_SAMPLE


def rejection_reason(read: pysam.AlignedSegment, mapq_threshold: int,
                     count_trans: bool = True) -> str | None:
    """Why this read produces no output, or None when it produces one.

    Every test the split applies, in one place and in the order it applies
    them, so the count of rejections and the reasons for them can never
    disagree -- they come from the same call.

    ``qcfail>...`` carries the tagger's own ``RR`` through rather than
    flattening it, because "this read failed QC" is not an answer: the useful
    distinction is between a read with no restriction site nearby, one whose
    barcode never resolved, and one the aligner placed badly.
    """
    if read.is_unmapped:
        return "unmapped"
    if read.is_secondary or read.is_supplementary:
        return "secondary_or_supplementary"
    if read.is_qcfail:
        return f"qcfail>{read.get_tag('RR') if read.has_tag('RR') else 'unknown'}"
    if read.is_duplicate:
        return "duplicate"
    if read.mapping_quality < mapq_threshold:
        return "below_mapq"
    if not counts_once(read):
        # Not a fault: the other mate of this pair represents the fragment, and
        # counting both would double every matrix entry.
        return "mate_not_counted"
    if not count_trans and read.has_tag("mT") and read.get_tag("mT") == "trans":
        # Mates on different contigs: two fragments religated, not one. Both
        # ligations would be counted at R1's cut site although DPM2 sits on the
        # R2 end, on another chromosome -- so one of the two counts is always
        # at the wrong locus. Excluded unless count_trans_pairs asks for them.
        return "trans_pair"
    if not read.has_tag("OK") or read.get_tag("OK") != 1:
        return "not_demultiplexed"
    if not read.has_tag("ep"):
        return "no_epitope"
    return None


def outputs_for(
    read: pysam.AlignedSegment,
    prefix: str,
    modes: set[str],
    mapq_threshold: int,
    single_ligation: bool = False,
    count_trans: bool = True,
) -> Counter[str]:
    """Output basenames for one read, with how many times it is written to each.

    The unit is the fragment, not the read. A fragment contributes one count per
    ligation it actually resolved -- two normally, one under ``ALLOW_ONE_DPM``
    where the second DPM was not read -- and that is independent of the read
    mode: both ligations come from demultiplexing, and the read mode only
    decides which mate places the fragment on the genome. Without the
    counts_once gate a paired run writes both mates and a homotone fragment
    lands four times instead of two.
    """
    if rejection_reason(read, mapq_threshold, count_trans) is not None:
        return Counter()

    ligations = epitopes_of(read, single_ligation)
    sample = sample_of(read)
    counts: Counter[str] = Counter()

    def add(mode: str) -> None:
        for epitope in ligations:
            name = FILENAME_DELIMITER.join([prefix, sample, epitope, mode])
            counts[f"{name}.bam"] += 1

    if "all" in modes:
        add("all")

    if single_ligation:
        # cDNA has no second ligation to agree or disagree with. Its EP tag is
        # the modality, and homotone/heterotone are not questions about it.
        return counts

    if len(ligations) == 1:
        # One DPM resolved and the other did not -- only reachable with
        # ALLOW_ONE_DPM, which lets such a fragment demultiplex at all.
        #
        # The ligation that *was* read is a real event, so it is reported: in
        # `all`, and in `heterotone`. Not in `homotone`. Homotone is the claim
        # that both ends report the same epitope, and with one end unread that
        # claim cannot be made -- the other antibody could have been anything.
        # Heterotone makes no claim about the partner beyond "not known to be
        # the same", which a half-resolved fragment satisfies.
        #
        # Exactly one count in each, never two. `add` iterates `ligations`, and
        # there is one, so the fragment contributes a single record to its
        # epitope -- one count in the matrices and one in the tracks, the weight
        # a heterotone fragment gives each of its two epitopes. Doubling it
        # would claim a second ligation that was never observed.
        #
        # This placement also keeps `all == homotone + heterotone` true per
        # epitope file, which it would not be if the fragment went into both.
        if "heterotone" in modes:
            add("heterotone")
        return counts

    if len(ligations) != 2:
        # No ligation resolved at all; there is nothing to attribute.
        return counts

    first, second = ligations
    if "heterotone" in modes and first != second:
        add("heterotone")
    if "homotone" in modes and first == second:
        add("homotone")
    return counts


#: Stands in for a sample or an epitope pair the read never carried.
UNATTRIBUTED = "unassigned"


def _attribution(read: pysam.AlignedSegment) -> str:
    """The sample and epitope pair a rejected read would have been filed under.

    The epitope is the raw ``ep`` tag, not the split pair: a rejection belongs
    to the fragment as observed, and splitting it into two ligations here would
    double-count the very reads that were dropped.
    """
    sample = str(read.get_tag("sm")) if read.has_tag("sm") else UNATTRIBUTED
    epitope = str(read.get_tag("ep")) if read.has_tag("ep") else UNATTRIBUTED
    return f"{sample}>{epitope}"


#: A transcript with no gene assigned is written to the split but counted in no
#: gene matrix; a gDNA record without a cut site is counted in no tile matrix.
NO_GENE = "no_gene"
NO_CUT_SITE = "no_cut_site"

#: Prefix of the per-cell tally keys in the statistics dict. Tallied in the
#: region workers alongside every other counter, so they sum across regions
#: exactly as those do.
CELL_KEY = "cell>"


def _placement(read: pysam.AlignedSegment, footprint: MatrixFootprint | None,
               single_ligation: bool) -> str:
    """Where this record's count ends up: in a matrix, or why not.

    The same tests the matrix builders apply, so the whitelist is decided on
    exactly the counts it is then applied to. cDNA goes to the gene matrix,
    which counts a record only when it carries a gene; gDNA goes to the tile
    matrix, which counts it at its cut site if that lies on the chromosome set
    and outside the blacklist.
    """
    if single_ligation:
        return IN_MATRIX if read.has_tag("GN") else NO_GENE
    if footprint is None:
        return IN_MATRIX
    if not has_cut_site(read):
        return NO_CUT_SITE
    return footprint.classify(read.reference_name, int(read.get_tag("DS")))


def write_cell_counts(path: str, stats: dict) -> int:
    """Per-cell counts, one row per (cell, sample, epitope, placement).

    What the cell whitelist is decided from. Long format, because a cell's
    counts by epitope and by placement are both wanted downstream and a wide
    table would be mostly empty. Returns the number of cells.
    """
    import gzip

    rows = sorted(
        (key[len(CELL_KEY):].split(">") + [count])
        for key, count in stats.items() if key.startswith(CELL_KEY)
    )
    with gzip.open(path, "wt", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["cell", "sample", "epitope", "placement", "count"])
        writer.writerows(rows)
    return len({row[0] for row in rows})


def write_statistics(path: str, stats: dict) -> None:
    """One row per output BAM, plus one per rejected (sample, epitope, reason).

    Long format, with a ``metric`` column, because the two kinds of row are
    counted at different grains and forcing them into one wide row would mean
    inventing numbers. A written count belongs to an output file, which is a
    (sample, epitope, ligation mode) triple; a rejection has no ligation mode
    -- a duplicate read is not a duplicate "in homotone" -- so it is attributed
    only as far as the sample and the epitope pair it carried.

    ``unique_reads`` are reads that survived every filter, one per fragment,
    so a paired run does not count both mates. Each rejection names itself,
    and ``qcfail>`` rows carry the tagger's own reason through.

    The totals are not rows -- they describe the whole split -- so they go in
    ``#`` comments, which pandas skips with ``comment="#"`` and awk with
    ``/^#/ {next}``.

    The filename is also decomposed into its fields here. Re-splitting
    ``<experiment>__<sample>__<epitope>__<mode>.bam`` downstream would mean
    re-implementing the naming convention in every consumer.
    """
    rows = []
    for key, count in sorted(stats.items()):
        if key.startswith("written>"):
            name = key[len("written>"):]
            fields = name[:-len(".bam")].split(FILENAME_DELIMITER) if name.endswith(".bam") else []
            # experiment__sample__epitope__mode, and an epitope may itself
            # contain the pair separator but never the field separator.
            experiment, sample, epitope, mode = (fields + [""] * 4)[:4]
            rows.append((experiment, sample, epitope, mode, name, "unique_reads", count))
        elif key.startswith("rejected>"):
            sample, epitope, reason = (key[len("rejected>"):].split(">", 2) + [""] * 3)[:3]
            rows.append(("", sample, epitope, "", "", f"rejected>{reason}", count))

    by_reason: dict[str, int] = {}
    for key, count in stats.items():
        if key.startswith("rejected>"):
            reason = key[len("rejected>"):].split(">", 2)[-1]
            by_reason[reason] = by_reason.get(reason, 0) + count

    with open(path, "w", newline="") as handle:
        handle.write("# reads: every record read, both mates of a pair included\n")
        handle.write("# unique_reads: records written, one per fragment\n")
        handle.write("# rejected>*: records written nowhere, by reason\n")
        handle.write(f"# reads,{stats.get('reads', 0)}\n")
        handle.write(f"# unique_reads,{stats.get('kept', 0)}\n")
        handle.write(f"# rejected,{stats.get('rejected', 0)}\n")
        for reason, count in sorted(by_reason.items(), key=lambda item: -item[1]):
            handle.write(f"# rejected>{reason},{count}\n")
        handle.write(f"# output_files,{sum(1 for r in rows if r[5] == 'unique_reads')}\n")
        writer = csv.writer(handle)
        writer.writerow(["experiment", "sample", "epitope", "ligation_mode",
                         "file", "metric", "reads"])
        writer.writerows(rows)


def restricted_header(header: pysam.AlignmentHeader, keep: frozenset[str] | None):
    """The header the outputs are written with, and how its contigs renumber.

    Restricted to the chromosome set, so a split BAM describes only the contigs
    it can hold reads on -- bamCoverage walks every @SQ line, and on an assembly
    with 27k scaffolds that is where its time and memory went. The kept contigs
    stay in header order, so coordinate order is unchanged.

    Returns ``(header, None)`` when nothing is dropped, and otherwise a list
    mapping each input reference id to its output id, -1 for a dropped contig.
    """
    names = header.references
    if keep is None or all(name in keep for name in names):
        return header, None
    as_dict = header.to_dict()
    as_dict["SQ"] = [line for line in as_dict.get("SQ", []) if line["SN"] in keep]
    renumbered = {line["SN"]: index for index, line in enumerate(as_dict["SQ"])}
    return (pysam.AlignmentHeader.from_dict(as_dict),
            [renumbered.get(name, -1) for name in names])


class BamWriters:
    """Lazily opened output BAMs, one per (sample, epitope, mode)."""

    def __init__(self, outdir: Path, header: pysam.AlignmentHeader, threads: int = 1,
                 tid_map: list[int] | None = None):
        self.outdir = outdir
        self.header = header
        self.threads = threads
        #: Input reference id -> output reference id, when the header was
        #: restricted; None writes records unchanged.
        self.tid_map = tid_map
        self.handles: dict[str, pysam.AlignmentFile] = {}
        #: Records written per output, counted on the way out. Reading every
        #: finished BAM back with `samtools view -c` to learn the same number
        #: took 3 to 6 minutes on hg38, single-threaded, after the split.
        self.records: Counter[str] = Counter()

    def write(self, name: str, read: pysam.AlignedSegment) -> None:
        handle = self.handles.get(name)
        if handle is None:
            handle = pysam.AlignmentFile(
                str(self.outdir / name), "wb", header=self.header, threads=self.threads
            )
            self.handles[name] = handle
        if self.tid_map is None:
            handle.write(read)
        else:
            self._write_renumbered(handle, read)
        self.records[name] += 1

    def _write_renumbered(self, handle: pysam.AlignmentFile, read: pysam.AlignedSegment) -> None:
        """Write under the restricted header's ids, then put the read back.

        Restored because the same record may be written to several outputs,
        and the tally reads its contig by name afterwards. A mate on a dropped
        contig is written as unplaced (RNEXT '*'), which is all the restricted
        header can say about it.
        """
        tid, mate_tid = read.reference_id, read.next_reference_id
        mate_start, tlen = read.next_reference_start, read.template_length
        read.reference_id = self.tid_map[tid]
        if mate_tid >= 0:
            if self.tid_map[mate_tid] < 0:
                read.next_reference_id = -1
                read.next_reference_start = -1
                read.template_length = 0
            else:
                read.next_reference_id = self.tid_map[mate_tid]
        try:
            handle.write(read)
        finally:
            read.reference_id = tid
            read.next_reference_id = mate_tid
            read.next_reference_start = mate_start
            read.template_length = tlen

    def close(self) -> list[str]:
        for handle in self.handles.values():
            handle.close()
        return sorted(self.handles)


def split_bam(
    bam_in: str,
    outdir: str | Path,
    prefix: str,
    modes: set[str],
    mapq_threshold: int = 0,
    threads: int = 1,
    index_format: str = "csi",
    single_ligation: bool = False,
    region: Region | None = None,
    index_outputs: bool = True,
    count_trans: bool = True,
    footprint: MatrixFootprint | None = None,
    tally_cells: bool = False,
    keep_contigs: frozenset[str] | None = None,
) -> dict[str, int]:
    """Split one region of the BAM, or all of it when ``region`` is None.

    ``keep_contigs`` restricts the outputs to the chromosome set: a record on
    any other contig is rejected as ``off_chromosome_set``, and the outputs'
    headers list only the kept contigs.

    A region's shards are indexed only at the end, once they have been
    concatenated -- indexing a shard would be wasted work and the index would
    describe a fragment of a contig.
    """
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    stats: Counter[str] = Counter()

    with pysam.AlignmentFile(bam_in, threads=threads) as infile:
        # One compression thread per shard, not `threads` per shard: a worker
        # writes to dozens of outputs and only one of them at a time, so the
        # pools sat idle and contended with each other.
        header, tid_map = restricted_header(infile.header, keep_contigs)
        writers = BamWriters(outdir, header, threads=1 if region else threads, tid_map=tid_map)
        for read in (iter_region(infile, region) if region else infile):
            stats["reads"] += 1
            reason = rejection_reason(read, mapq_threshold, count_trans)
            # Last, so a read that fails anything else is reported for that:
            # this names only the records the chromosome set alone removed.
            if reason is None and tid_map is not None and tid_map[read.reference_id] < 0:
                reason = OFF_CHROMOSOME_SET
            if reason is not None:
                stats["rejected"] += 1
                # Attributed to the sample and epitope pair the read carries,
                # which most rejected reads still do -- a duplicate or a
                # low-MAPQ read is fully tagged, it simply does not survive.
                # Reads rejected before that point have no pair to name.
                stats[f"rejected>{_attribution(read)}>{reason}"] += 1
                continue
            targets = outputs_for(read, prefix, modes, mapq_threshold,
                                  single_ligation, count_trans)
            stats["kept"] += 1
            if tally_cells:
                # One count per ligation -- exactly what the 'all' file holds,
                # homotone fragments twice -- whether or not 'all' is among the
                # modes being written. Which cells are real is a property of the
                # barcode, not of the ligation view, so a homotone-only run is
                # judged on the same counts as any other.
                cell = cell_identity(read)
                if cell is not None and cell != TAG_MISSING_VALUE:
                    placement = _placement(read, footprint, single_ligation)
                    sample = sample_of(read)
                    for epitope in epitopes_of(read, single_ligation):
                        stats[f"{CELL_KEY}{cell}>{sample}>{epitope}>{placement}"] += 1
            for name, copies in targets.items():
                if copies == 1:
                    writers.write(name, read)
                    continue
                # A homotone fragment contributes both of its ligations to the
                # same file; the names are made unique so the file stays valid.
                original = read.query_name
                for index in range(copies):
                    read.query_name = f"{original}{FILENAME_DELIMITER}lig{index + 1}"
                    writers.write(name, read)
                read.query_name = original
        names = writers.close()

    stats["outputs"] = len(names)
    for name in names:
        stats[f"shard>{name}"] = 1
        stats[f"records>{name}"] = writers.records[name]

    if not index_outputs:
        return dict(stats)

    # Index after every BAM is closed, so no index is ever older than its data.
    for name in names:
        pysam.index(str(outdir / name), "-c" if index_format == "csi" else "-b")
        stats[f"written>{name}"] = stats.pop(f"records>{name}")

    return dict(stats)


def _split_region(job):
    """Split one region into its own shard directory.

    One directory per region and not per contig. Both concatenate into a
    coordinate-sorted file, because a region is a contiguous run of the header
    and the directories are named by its position in that order -- but this one
    also survives an assembly with 27k contigs. Per-contig sharding made a
    directory per contig holding a file per sample and epitope, and the axolotl
    reference turned that into tens of thousands of open-and-close cycles and a
    concatenation list long enough to be killed for memory.
    """
    (bam_in, shard_root, prefix, modes, mapq, index_format,
     single_ligation, region, count_trans, footprint, tally_cells, keep_contigs) = job

    part = split_bam(
        bam_in, Path(shard_root) / f"{region.index:06d}", prefix, modes,
        mapq_threshold=mapq, threads=1, index_format=index_format,
        single_ligation=single_ligation, region=region, index_outputs=False,
        count_trans=count_trans, footprint=footprint, tally_cells=tally_cells,
        keep_contigs=keep_contigs,
    )
    merged: Counter[str] = Counter()
    for key, value in part.items():
        if key.startswith("shard>"):
            merged[key] = 1
        elif key != "outputs":
            merged[key] += value
    return dict(merged)


def _finalize(job) -> str:
    """Concatenate one output's shards in region order, then index it.

    One output per call, so the outputs finish side by side rather than one
    after another: indexing reads the whole file back, and done serially for
    54 outputs it was the single-threaded tail of the split.
    """
    import shutil
    import subprocess

    name, shards, target, index_format = job
    if len(shards) == 1:
        shutil.move(shards[0], target)
    else:
        # -h takes the header from the first shard; every shard carries the
        # same one, the input's restricted to the chromosome set.
        subprocess.run(["samtools", "cat", "-h", shards[0], "-o", target, *shards],
                       check=True)
    pysam.index(target, "-c" if index_format == "csi" else "-b")
    return name


def split_bam_parallel(
    bam_in: str,
    outdir: str | Path,
    prefix: str,
    modes: set[str],
    mapq_threshold: int = 0,
    processes: int = 1,
    index_format: str = "csi",
    single_ligation: bool = False,
    count_trans: bool = True,
    footprint: MatrixFootprint | None = None,
    tally_cells: bool = False,
    keep_contigs: frozenset[str] | None = None,
) -> dict[str, int]:
    """Split each region in its own process, then concatenate the shards.

    Concatenation is what makes this exact. The input is coordinate-sorted and
    each region is a contiguous run of the header, so appending shard after
    shard in region order reproduces the serial file's order -- `samtools cat`
    copies compressed blocks without decoding, so the records themselves are
    untouched.

    The output set is the UNION across regions: a contig with no reads for some
    sample/epitope produces no shard for it, and a file that exists in one
    region's output and not another's must still be complete.
    """
    import multiprocessing
    import shutil

    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    regions = plan(bam_in, processes)
    if not regions or len(regions) < 2:
        return split_bam(bam_in, outdir, prefix, modes, mapq_threshold,
                         threads=processes, index_format=index_format,
                         single_ligation=single_ligation, count_trans=count_trans,
                         footprint=footprint, tally_cells=tally_cells,
                         keep_contigs=keep_contigs)

    shard_root = outdir / ".shards"
    jobs = [
        (bam_in, str(shard_root), prefix, modes, mapq_threshold, index_format,
         single_ligation, region, count_trans, footprint, tally_cells, keep_contigs)
        for region in regions
    ]
    context = multiprocessing.get_context("spawn")
    with context.Pool(processes=min(processes, len(jobs))) as pool:
        parts = pool.map(_split_region, jobs)

    stats: Counter[str] = Counter()
    names: list[str] = []
    for part in parts:
        for key, value in part.items():
            if key.startswith("shard>"):
                name = key[len("shard>"):]
                if name not in names:
                    names.append(name)
            elif key != "outputs":
                stats[key] += value

    # Numeric directory names are the regions' positions in the file, so
    # sorting them is sorting the contig runs into header order.
    shard_dirs = sorted(
        (d for d in shard_root.iterdir() if d.is_dir()), key=lambda d: int(d.name)
    )
    finals = [
        (name, [str(d / name) for d in shard_dirs if (d / name).exists()],
         str(outdir / name), index_format)
        for name in sorted(names)
    ]
    # Largest first, so the longest index is not the one left running alone.
    finals.sort(key=lambda job: -sum(Path(shard).stat().st_size for shard in job[1]))
    with context.Pool(processes=min(processes, len(finals))) as pool:
        pool.map(_finalize, finals, chunksize=1)

    # The record counts were kept while writing, and a shard's records are
    # exactly its share of the output, so the sum is the file's count.
    for name in names:
        stats[f"written>{name}"] = stats.pop(f"records>{name}")

    shutil.rmtree(shard_root, ignore_errors=True)
    return dict(stats)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="epidex-split-epitope",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description=__doc__.split("\n\n")[0],
    )
    parser.add_argument("--bam-in", required=True)
    parser.add_argument("--outdir", default=".")
    parser.add_argument("--prefix", required=True, help="Leading component of every output name")
    parser.add_argument("--mode", action="append", choices=MODES, default=None,
                        help="Repeatable; defaults to homotone and all")
    parser.add_argument("--min-mapping-quality", type=int, default=0)
    parser.add_argument("--index", choices=("csi", "bai"), default="csi")
    parser.add_argument("--threads", type=int, default=1,
                        help="Worker processes. The read loop is Python, so this "
                             "splits the BAM by contig and concatenates the "
                             "shards rather than only threading the codec.")
    parser.add_argument("--single-ligation", action="store_true",
                        help="Treat the ep tag as one ligation rather than two. "
                             "Use for cDNA, which carries no DPM.")
    parser.add_argument("--exclude-trans-pairs", action="store_true",
                        help="Write no output for a pair whose mates aligned to "
                             "different contigs. Rejected as 'trans_pair'.")
    parser.add_argument("--statistics",
                        help="Path to write a CSV statistics file; run totals are "
                             "written above it as # comment lines.")
    parser.add_argument("--cell-counts",
                        help="Path to write per-cell counts of the 'all' outputs "
                             "(.tsv.gz), which the cell whitelist is decided from")
    parser.add_argument("--chrom-sizes",
                        help="Chromosome set of the tile matrices; with --bin-size "
                             "and --blacklist, marks which counts they will hold")
    parser.add_argument("--blacklist", default=None)
    parser.add_argument("--bin-size", type=int, default=None)
    parser.add_argument("--only-chromosome-set", action="store_true",
                        help="Write only records on the contigs in --chrom-sizes, "
                             "under a header listing only those contigs")
    args = parser.parse_args(argv)
    if args.chrom_sizes and not args.bin_size:
        parser.error("--chrom-sizes needs --bin-size: the blacklist excludes whole bins")
    if args.only_chromosome_set and not args.chrom_sizes:
        parser.error("--only-chromosome-set needs --chrom-sizes, which names the set")
    chrom_sizes = read_chrom_sizes(args.chrom_sizes) if args.chrom_sizes else None
    footprint = (MatrixFootprint(chrom_sizes, args.bin_size, args.blacklist)
                 if chrom_sizes else None)

    modes = set(args.mode) if args.mode else {"homotone", "all"}
    if args.single_ligation:
        modes &= {"all"}
    stats = split_bam_parallel(
        bam_in=args.bam_in,
        outdir=args.outdir,
        prefix=args.prefix,
        modes=modes,
        mapq_threshold=args.min_mapping_quality,
        processes=args.threads,
        index_format=args.index,
        single_ligation=args.single_ligation,
        count_trans=not args.exclude_trans_pairs,
        footprint=footprint,
        tally_cells=bool(args.cell_counts),
        keep_contigs=frozenset(chrom_sizes) if args.only_chromosome_set else None,
    )

    if args.cell_counts:
        cells = write_cell_counts(args.cell_counts, stats)
        print(f"{cells} cells tallied -> {args.cell_counts}", file=sys.stderr)
    if args.statistics:
        write_statistics(args.statistics, stats)
    print(f"kept {stats.get('kept', 0)} of {stats.get('reads', 0)} reads", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
