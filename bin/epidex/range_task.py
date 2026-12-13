"""One range of a library, from its tagged chunks to every per-read output.

TAG_CHUNK leaves a library as coordinate-sorted, indexed chunks. Everything
after it -- duplicate ranking, the epitope split, the read statistics, the
library profile and the fragment store -- is a pass over the library's reads
in coordinate order, and every one of them either looks only at nearby reads
(ranking) or not across reads at all (the rest). So the library is cut into
ranges, and each range goes the whole way in one task:

    plan   the ranges, from the chunks' indexes (:func:`plan_ranges`)
    run    merge one range out of every chunk, rank its duplicates, and run
           the passes over the result (:func:`run_range`)
    join   put the ranges back together: the split BAMs by concatenation,
           everything else by summing (:func:`join_split`,
           :func:`join_stats`, :func:`join_fragments`)

There is no merged library BAM on the way. The one deduplicated BAM of the
whole library is an optional extra, concatenated from the ranges' own
(``--keep-tagged-bam``) by a join of its own that nothing else waits for.

Why this is exact, pass by pass:

* Ranking carries state from read to read, but only over a window of a few
  kilobases. A range cut inside a contig merges 50 kb before it to rebuild
  that state and 30 kb after it to settle its last pairs; only the reads
  that start inside the range are written and counted (the same
  arrangement :func:`epidex.regions.iter_with_context` gives the in-process
  form).
* The split writes each read on its own, so a range's split outputs are the
  library's split outputs restricted to the range, and concatenating them in
  range order gives the library's files.
* Every statistic is a sum over reads.

A range is ``Region`` from :mod:`epidex.regions`, with one difference of
meaning: a stripe of the unplaced reads is a block of consecutive chunks
(sorted by name) rather than of records, because the merged library would
hold its unplaced reads chunk by chunk in that order.
"""

from __future__ import annotations

import argparse
import csv
import heapq
import json
import multiprocessing
import os
import subprocess
import sys
import time
from collections import Counter, defaultdict
from collections.abc import Iterator, Sequence
from pathlib import Path

import pysam
import yaml

from .config import AdapterConfig
from .regions import (Region, iter_stream_with_context, plan_chunks, range_window,
                      region_from_dict, region_to_dict)
# The context merged in around a range cut inside a contig is the in-process
# ranking's (tagger.RANGE_CONTEXT_BEFORE and _AFTER), so the two agree.
from .tagger import (RANGE_CONTEXT_AFTER, RANGE_CONTEXT_BEFORE, DedupPass, _merged_header,
                     sum_fragment_lengths, write_fragment_lengths)

#: Records per range. About 14 minutes on 4 cores for a range of a full
#: PBMC lane: ~1 to merge, ~8 to rank, ~5 for the passes side by side.
DEFAULT_RANGE_RECORDS = 20_000_000

#: What a range directory holds.
SPLIT_DIR = "split"
TAGGED_BAM = "tagged.bam"
DEDUP_JSON = "dedup.json"
SPLIT_JSON = "split.json"
READSTATS_CSV = "readstats.csv"
READ_FATE_CSV = "read_fate.csv"
OD_CSV = "od_histogram.csv"
RZ_CSV = "motif_counts.csv"
FRAGMENTS = "fragments"

#: Leading key columns of the two read-statistics tables; the rest are counts.
READSTATS_KEYS = 5
READ_FATE_KEYS = 6


def range_dir_name(index: int) -> str:
    # Zero-padded, so sorting the names is sorting the ranges into file order.
    return f"range_{index:06d}"


def ordered_chunks(chunks: Sequence[str]) -> list[str]:
    """The chunks in the one order every step uses: by file name.

    That order is what a stripe of the unplaced reads is a block of, and it
    breaks ties in the merge (equal positions come out lowest input first).
    """
    return sorted(chunks, key=lambda path: os.path.basename(str(path)))


# ---------------------------------------------------------------- planning --

def plan_ranges(chunks: Sequence[str], ranges_out: str,
                records_per_range: int = DEFAULT_RANGE_RECORDS) -> int:
    """Write the library's ranges, one JSON object per line; return how many.

    The line count is the number of :func:`run_range` tasks. A library small
    enough for one range is one line: the whole library.
    """
    regions = plan_chunks(ordered_chunks(chunks), records_per_range) or [None]
    with open(ranges_out, "w") as handle:
        for region in regions:
            handle.write(json.dumps(region_to_dict(region)) + "\n")
    return len(regions)


def load_range(ranges: str, k: int) -> Region | None:
    with open(ranges) as handle:
        lines = handle.read().splitlines()
    if not 0 <= k < len(lines):
        raise ValueError(f"range {k} is not in {ranges} ({len(lines)} ranges)")
    return region_from_dict(json.loads(lines[k]))


# ----------------------------------------------------------------- reading --

def _merged_reads(chunks: list[str], region: Region | None, workdir: str,
                  threads: int) -> Iterator[pysam.AlignedSegment]:
    """The library's reads in ``region``, merged out of the chunks in sorted order.

    A k-way merge by samtools, of only the chunks' blocks that the region's
    window touches, piped uncompressed: the reads come out exactly as the
    merged library would hold them, ties included.
    """
    if region is not None and region.contigs is None:
        # Unplaced reads sort after every contig, chunk by chunk.
        offset, count = region.stripe
        block = chunks[len(chunks) * offset // count:len(chunks) * (offset + 1) // count]
        for chunk in block:
            with pysam.AlignmentFile(chunk, threads=threads) as handle:
                yield from handle.fetch("*")
        return

    chunk_list = os.path.join(workdir, "chunks.txt")
    with open(chunk_list, "w") as handle:
        handle.writelines(f"{chunk}\n" for chunk in chunks)
    command = ["samtools", "merge", "-u", "--no-PG", "-@", str(max(1, threads)),
               "-b", chunk_list, "-o", "-"]
    if region is not None:
        with pysam.AlignmentFile(chunks[0]) as handle:
            lengths = dict(zip(handle.header.references, handle.header.lengths))
        bed = os.path.join(workdir, "window.bed")
        with open(bed, "w") as handle:
            for contig, start, end in range_window(region, lengths, RANGE_CONTEXT_BEFORE,
                                                   RANGE_CONTEXT_AFTER):
                handle.write(f"{contig}\t{start}\t{end}\n")
        command[2:2] = ["-L", bed]
    process = subprocess.Popen(command, stdout=subprocess.PIPE)
    try:
        with pysam.AlignmentFile(process.stdout) as stream:
            yield from stream
    finally:
        process.stdout.close()
        returncode = process.wait()
    if returncode != 0:
        raise subprocess.CalledProcessError(returncode, command)


# ----------------------------------------------------------------- passes --

def _split_pass(shard: str, out_dir: str, options: dict) -> None:
    from .split_epitope import split_bam
    from .tiles import MatrixFootprint, read_chrom_sizes

    chrom_sizes = read_chrom_sizes(options["chrom_sizes"]) if options["chrom_sizes"] else None
    footprint = (MatrixFootprint(chrom_sizes, options["bin_size"], options["blacklist"])
                 if chrom_sizes else None)
    stats = split_bam(
        shard, os.path.join(out_dir, SPLIT_DIR), options["prefix"], set(options["modes"]),
        mapq_threshold=options["mapq"], threads=1, index_format="csi",
        single_ligation=options["single_ligation"], index_outputs=False,
        count_trans=options["count_trans"], footprint=footprint,
        tally_cells=True,
        keep_contigs=frozenset(chrom_sizes) if options["only_chromosome_set"] else None,
    )
    with open(os.path.join(out_dir, SPLIT_JSON), "w") as handle:
        json.dump(stats, handle)


def _readstats_pass(shard: str, out_dir: str, options: dict) -> None:
    from .readstats import collect, write_csv, write_fate_csv

    rows, fate = collect(shard, AdapterConfig.from_file(options["config"]), options["mapq"])
    write_csv(rows, os.path.join(out_dir, READSTATS_CSV))
    write_fate_csv(fate, os.path.join(out_dir, READ_FATE_CSV))


def _profile_pass(shard: str, out_dir: str, _options: dict) -> None:
    from .profile import collect, write_od, write_rz

    profile = collect(shard)
    write_od(profile, os.path.join(out_dir, OD_CSV))
    write_rz(profile, os.path.join(out_dir, RZ_CSV))


def _fragments_pass(shard: str, out_dir: str, options: dict) -> None:
    from .fragment_store import collect, save_part
    from .tiles import read_chrom_sizes

    chrom_index = {name: i for i, name in enumerate(read_chrom_sizes(options["chrom_sizes"]))}
    part = collect(shard, chrom_index, options["mapq"], options["count_trans"])
    save_part(part, os.path.join(out_dir, FRAGMENTS))


PASSES = {
    "split": _split_pass,
    "readstats": _readstats_pass,
    "profile": _profile_pass,
    "fragment_store": _fragments_pass,
}


def _run_pass(job) -> str:
    name, shard, out_dir, options = job
    started = time.monotonic()
    PASSES[name](shard, out_dir, options)
    print(f"  {name}: {time.monotonic() - started:.1f}s", file=sys.stderr)
    return name


def run_range(chunks: Sequence[str], ranges: str, k: int, out_root: str = ".",
              config: AdapterConfig | None = None, modality: str = "gDNA",
              passes: Sequence[str] = ("split",), options: dict | None = None,
              keep_tagged_bam: bool = False, threads: int = 1) -> str:
    """Run range ``k`` of ``ranges``; return its output directory.

    Writes ``range_<index>/``: the range's ranking statistics
    (``dedup.json``), and what each of ``passes`` makes of the range's
    deduplicated reads. Those reads are written to ``tagged.bam`` for the
    passes to read side by side, and the file is kept only with
    ``keep_tagged_bam``.
    """
    chunks = ordered_chunks(chunks)
    region = load_range(ranges, k)
    index = region.index if region is not None else 0
    out_dir = os.path.join(out_root, range_dir_name(index))
    os.makedirs(out_dir, exist_ok=True)
    shard = os.path.join(out_dir, TAGGED_BAM)

    # Whether to deduplicate comes from the adapter configuration, which is
    # what tagging used when it was one pass.
    deduplicate = config.is_single_cell if config is not None else False
    ranker = DedupPass(transcriptomic=modality == "cDNA", deduplicate=deduplicate)
    if region is not None and region.span is not None:
        # Ranked with the reads around it, written and counted only its own.
        ranker.bounds = region.span

    started = time.monotonic()
    header = _merged_header(chunks[0], config)
    reads = _merged_reads(chunks, region, out_dir, threads)
    with pysam.AlignmentFile(shard, "wb", header=header, threads=max(1, threads)) as out:
        for read, _own in iter_stream_with_context(reads, region, RANGE_CONTEXT_BEFORE,
                                                   RANGE_CONTEXT_AFTER):
            for settled in ranker.push(read):
                out.write(settled)
        for settled in ranker.flush():
            out.write(settled)
    for scratch in ("chunks.txt", "window.bed"):
        try:
            os.unlink(os.path.join(out_dir, scratch))
        except OSError:
            pass
    statistics = {key: dict(value) for key, value in ranker.statistics.counts.items()}
    with open(os.path.join(out_dir, DEDUP_JSON), "w") as handle:
        json.dump({"index": index, "statistics": statistics}, handle)
    label = region.label if region is not None else "whole library"
    print(f"{label}: merged and ranked in {time.monotonic() - started:.1f}s",
          file=sys.stderr)

    jobs = [(name, shard, out_dir, options or {}) for name in passes]
    if len(jobs) > 1 and threads > 1:
        # spawn, not fork: forking a process that holds open htslib handles
        # is not safe, and it is the macOS default in any case.
        context = multiprocessing.get_context("spawn")
        with context.Pool(processes=min(threads, len(jobs))) as pool:
            list(pool.imap_unordered(_run_pass, jobs))
    else:
        for job in jobs:
            _run_pass(job)

    if not keep_tagged_bam:
        os.unlink(shard)
    return out_dir


# ------------------------------------------------------------------ joins --

def ordered_ranges(range_dirs: Sequence[str], expected: int | None = None) -> list[Path]:
    """The range directories in file order, after checking none is missing.

    A missing range would otherwise leave a hole in every output without a
    word.
    """
    dirs = sorted((Path(d) for d in range_dirs), key=lambda d: d.name)
    if expected is not None and len(dirs) != expected:
        raise ValueError(f"expected {expected} ranges, got {len(dirs)}")
    return dirs


def join_split(range_dirs: Sequence[str], outdir: str, index_format: str = "csi",
               processes: int = 1, expected: int | None = None) -> dict:
    """The library's split BAMs, indexed, and their summed statistics."""
    from .split_epitope import join_shards

    dirs = ordered_ranges(range_dirs, expected)
    parts = []
    for directory in dirs:
        with open(directory / SPLIT_JSON) as handle:
            parts.append(json.load(handle))
    return join_shards([d / SPLIT_DIR for d in dirs], parts, outdir, index_format, processes)


def _sum_sorted_csvs(paths: Sequence[Path], out: str, keys: int) -> int:
    """Add up CSVs sorted on their first ``keys`` columns, row by row.

    A streaming merge, so the join holds one row per part rather than the
    library's table: per-barcode rows at single-cell depth run to millions.
    """
    handles = [open(path, newline="") for path in paths]
    try:
        readers = [csv.reader(handle) for handle in handles]
        headers = [next(reader, None) for reader in readers]
        header = next((h for h in headers if h is not None), None)
        if any(h is not None and h != header for h in headers):
            raise ValueError(f"{out}: the parts disagree on their columns")
        written = 0
        with open(out, "w", newline="") as handle:
            writer = csv.writer(handle)
            if header is not None:
                writer.writerow(header)
            current, totals = None, None
            for row in heapq.merge(*readers, key=lambda row: row[:keys]):
                key, counts = row[:keys], [int(value) for value in row[keys:]]
                if key == current:
                    totals = [a + b for a, b in zip(totals, counts)]
                    continue
                if current is not None:
                    writer.writerow([*current, *totals])
                    written += 1
                current, totals = key, counts
            if current is not None:
                writer.writerow([*current, *totals])
                written += 1
        return written
    finally:
        for handle in handles:
            handle.close()


def _sum_profile(dirs: Sequence[Path]):
    from .profile import Profile

    total = Profile()
    for directory in dirs:
        with open(directory / OD_CSV, newline="") as handle:
            for row in csv.DictReader(handle):
                total.od[(row["mate"], row["motif"], row["sample"], row["epitope"],
                          row["verdict"], int(row["oD"]))] += int(row["reads"])
        with open(directory / RZ_CSV, newline="") as handle:
            for row in csv.DictReader(handle):
                total.rz[(row["sample"], row["epitope"], row["motif"],
                          row["verdict"])] += int(row["reads"])
    return total


def join_stats(range_dirs: Sequence[str], expected: int | None = None,
               tagstats: str | None = None,
               fragment_lengths: str | None = None,
               fragment_length_parts: Sequence[str] = (),
               cut_sites: str | None = None,
               readstats: str | None = None, read_fate: str | None = None,
               od_histogram: str | None = None, motif_counts: str | None = None) -> dict:
    """The library's statistics files, each the sum of its ranges'."""
    from .profile import write_od, write_rz

    dirs = ordered_ranges(range_dirs, expected)
    statistics: dict[str, Counter] = defaultdict(Counter)
    for directory in dirs:
        with open(directory / DEDUP_JSON) as handle:
            for key, counts in json.load(handle)["statistics"].items():
                statistics[key].update(counts)
    result = {"overall_statistics": {key: dict(value) for key, value in statistics.items()}}
    if tagstats:
        with open(tagstats, "w") as handle:
            yaml.safe_dump(result, handle, default_flow_style=False)
    if fragment_lengths:
        # Counted per chunk, where the pairs were still intact: ranking never
        # sees a fragment before it was counted.
        write_fragment_lengths(fragment_lengths, sum_fragment_lengths(fragment_length_parts),
                               cut_sites)
    if readstats:
        _sum_sorted_csvs([d / READSTATS_CSV for d in dirs], readstats, READSTATS_KEYS)
    if read_fate:
        _sum_sorted_csvs([d / READ_FATE_CSV for d in dirs], read_fate, READ_FATE_KEYS)
    if od_histogram or motif_counts:
        profile = _sum_profile(dirs)
        if od_histogram:
            write_od(profile, od_histogram)
        if motif_counts:
            write_rz(profile, motif_counts)
    return result


def join_fragments(range_dirs: Sequence[str], chrom_sizes: dict[str, int],
                   expected: int | None = None) -> dict:
    """The library's fragment store, from its ranges' parts."""
    from .fragment_store import load_part, merge_parts

    dirs = ordered_ranges(range_dirs, expected)
    return merge_parts([load_part(d / FRAGMENTS) for d in dirs])


# -------------------------------------------------------------------- CLI --

def _add_split_arguments(parser: argparse.ArgumentParser) -> None:
    from .split_epitope import MODES

    group = parser.add_argument_group("epitope split")
    group.add_argument("--prefix", help="Leading component of every split BAM's name")
    group.add_argument("--mode", action="append", choices=MODES, default=None,
                       help="Ligation mode to write; repeatable (default: homotone and all)")
    group.add_argument("--single-ligation", action="store_true",
                       help="Treat the ep tag as one ligation rather than two (cDNA)")
    group.add_argument("--exclude-trans-pairs", action="store_true",
                       help="Write and store no pair whose mates aligned to different contigs")
    group.add_argument("--min-mapping-quality", type=int, default=0)
    group.add_argument("--chrom-sizes",
                       help="Chromosome set of the tile matrices and the fragment store")
    group.add_argument("--blacklist", default=None)
    group.add_argument("--bin-size", type=int, default=None)
    group.add_argument("--only-chromosome-set", action="store_true",
                       help="Write only records on the contigs in --chrom-sizes")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="epidex-range",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description=__doc__.split("\n\n")[0],
    )
    commands = parser.add_subparsers(dest="command", required=True)

    plan_parser = commands.add_parser(
        "plan", formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        help="Cut a library into ranges, from its chunks' indexes")
    plan_parser.add_argument("--chunks", nargs="+", required=True,
                             help="The library's tagged chunks, indexed")
    plan_parser.add_argument("--ranges", required=True,
                             help="File to write the ranges to, one JSON object per line")
    plan_parser.add_argument("--range-records", type=int, default=DEFAULT_RANGE_RECORDS,
                             help="Records per range; a library with fewer is one range")

    run_parser = commands.add_parser(
        "run", formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        help="Merge, rank and split one range into range_<index>/")
    run_parser.add_argument("--chunks", nargs="+", required=True)
    run_parser.add_argument("--ranges", required=True)
    run_parser.add_argument("--range", type=int, required=True,
                            help="Which line of --ranges to run (0-based)")
    run_parser.add_argument("--config", required=True, help="Adapter configuration .txt")
    run_parser.add_argument("--modality", default="gDNA")
    run_parser.add_argument("--readstats", action="store_true",
                            help="Also count the per-barcode and read-fate tables")
    run_parser.add_argument("--profile", action="store_true",
                            help="Also count the oD histogram and motif table")
    run_parser.add_argument("--fragment-store", action="store_true",
                            help="Also collect the fragment store's rows (needs --chrom-sizes)")
    run_parser.add_argument("--keep-tagged-bam", action="store_true",
                            help="Keep the range's deduplicated reads as tagged.bam, "
                                 "for the library's tagged BAM")
    run_parser.add_argument("--threads", type=int, default=1,
                            help="Cores: merge and compression threads while ranking, "
                                 "then one process per pass")
    _add_split_arguments(run_parser)

    split_parser = commands.add_parser(
        "join-split", formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        help="Concatenate the ranges' split BAMs into the library's")
    split_parser.add_argument("--range-dirs", nargs="+", required=True)
    split_parser.add_argument("--expect-ranges", type=int)
    split_parser.add_argument("--outdir", default=".")
    split_parser.add_argument("--index", choices=("csi", "bai"), default="csi")
    split_parser.add_argument("--statistics", help="CSV of the split's counts")
    split_parser.add_argument("--cell-counts", help="Per-cell counts (.tsv.gz)")
    split_parser.add_argument("--threads", type=int, default=1,
                              help="Outputs concatenated and indexed side by side")

    stats_parser = commands.add_parser(
        "join-stats", formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        help="Sum the ranges' statistics into the library's")
    stats_parser.add_argument("--range-dirs", nargs="+", required=True)
    stats_parser.add_argument("--expect-ranges", type=int)
    stats_parser.add_argument("--tagstats", help="YAML of the ranking statistics")
    stats_parser.add_argument("--fragment-lengths", help="YAML fragment-length histogram")
    stats_parser.add_argument("--fragment-lengths-in", action="append", default=[],
                              help="Per-chunk histograms from TAG_CHUNK; repeatable")
    stats_parser.add_argument("--cut-sites", help="Cut-site cache, for the in-silico digest")
    stats_parser.add_argument("--readstats", help="Per-barcode read statistics CSV")
    stats_parser.add_argument("--read-fate", help="Read-fate CSV")
    stats_parser.add_argument("--od-histogram", help="oD histogram CSV")
    stats_parser.add_argument("--motif-counts", help="Motif counts CSV")

    store_parser = commands.add_parser(
        "join-fragments", formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        help="Combine the ranges' fragment-store rows into the library's store")
    store_parser.add_argument("--range-dirs", nargs="+", required=True)
    store_parser.add_argument("--expect-ranges", type=int)
    store_parser.add_argument("--chrom-sizes", required=True)
    store_parser.add_argument("--out-prefix", required=True,
                              help="Writes <prefix>.fragments.parquet and <prefix>.cells.parquet")
    store_parser.add_argument("--experiment", required=True)
    store_parser.add_argument("--genome", required=True)
    store_parser.add_argument("--pipeline-version", default="unknown")
    store_parser.add_argument("--config", help="Adapter configuration .txt, for the kit record")
    store_parser.add_argument("--min-mapping-quality", type=int, default=0)
    store_parser.add_argument("--exclude-trans-pairs", action="store_true")
    store_parser.add_argument("--allow-one-dpm", action="store_true")
    store_parser.add_argument("--statistics", help="YAML of the store's counts")

    args = parser.parse_args(argv)

    if args.command == "plan":
        count = plan_ranges(args.chunks, args.ranges, args.range_records)
        print(f"{count} ranges", file=sys.stderr)
        return 0

    if args.command == "run":
        passes = ["split"]
        if args.readstats:
            passes.append("readstats")
        if args.profile:
            passes.append("profile")
        if args.fragment_store:
            if not args.chrom_sizes:
                parser.error("--fragment-store needs --chrom-sizes")
            passes.append("fragment_store")
        if not args.prefix:
            parser.error("run needs --prefix, the split BAMs' leading name")
        if args.chrom_sizes and not args.bin_size:
            parser.error("--chrom-sizes needs --bin-size: the blacklist excludes whole bins")
        if args.only_chromosome_set and not args.chrom_sizes:
            parser.error("--only-chromosome-set needs --chrom-sizes, which names the set")
        modes = set(args.mode) if args.mode else {"homotone", "all"}
        if args.single_ligation:
            modes &= {"all"}
        options = {
            "config": args.config, "prefix": args.prefix, "modes": sorted(modes),
            "single_ligation": args.single_ligation,
            "count_trans": not args.exclude_trans_pairs,
            "mapq": args.min_mapping_quality, "chrom_sizes": args.chrom_sizes,
            "blacklist": args.blacklist, "bin_size": args.bin_size,
            "only_chromosome_set": args.only_chromosome_set,
        }
        run_range(args.chunks, args.ranges, args.range, ".",
                  config=AdapterConfig.from_file(args.config), modality=args.modality,
                  passes=passes, options=options, keep_tagged_bam=args.keep_tagged_bam,
                  threads=args.threads)
        return 0

    if args.command == "join-split":
        from .split_epitope import write_cell_counts, write_statistics

        stats = join_split(args.range_dirs, args.outdir, args.index, args.threads,
                           args.expect_ranges)
        if args.cell_counts:
            cells = write_cell_counts(args.cell_counts, stats)
            print(f"{cells} cells tallied -> {args.cell_counts}", file=sys.stderr)
        if args.statistics:
            write_statistics(args.statistics, stats)
        print(f"kept {stats.get('kept', 0)} of {stats.get('reads', 0)} reads", file=sys.stderr)
        return 0

    if args.command == "join-stats":
        result = join_stats(
            args.range_dirs, args.expect_ranges, tagstats=args.tagstats,
            fragment_lengths=args.fragment_lengths,
            fragment_length_parts=args.fragment_lengths_in, cut_sites=args.cut_sites,
            readstats=args.readstats, read_fate=args.read_fate,
            od_histogram=args.od_histogram, motif_counts=args.motif_counts,
        )
        for key, counts in result["overall_statistics"].items():
            print(f"{key}: {counts.get('reads', 0)} reads", file=sys.stderr)
        return 0

    # join-fragments
    from .fragment_store import write_store
    from .tiles import read_chrom_sizes

    chrom_sizes = read_chrom_sizes(args.chrom_sizes)
    store = join_fragments(args.range_dirs, chrom_sizes, args.expect_ranges)
    write_store(store, chrom_sizes,
                f"{args.out_prefix}.fragments.parquet", f"{args.out_prefix}.cells.parquet",
                metadata={
                    "experiment": args.experiment,
                    "genome": args.genome,
                    "pipeline_version": args.pipeline_version,
                    "mapq_threshold": args.min_mapping_quality,
                    "count_trans_pairs": not args.exclude_trans_pairs,
                    "allow_one_dpm": args.allow_one_dpm,
                    "kit": AdapterConfig.from_file(args.config).kit_record() if args.config else {},
                })
    stats = store["stats"]
    if args.statistics:
        with open(args.statistics, "w") as handle:
            yaml.safe_dump({"fragment_store": stats}, handle, default_flow_style=False)
    print(f"{stats.get('fragments', 0)} fragments, {stats.get('cells', 0)} cells",
          file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
