"""Per-bin mappability, measured with the pipeline's own aligner.

Rather than a generic mappability track, this simulates reads from the
reference at a fixed stride, aligns them with the same aligner and index the
run uses, and asks what fraction came back to where they started at the run's
own MAPQ threshold. That matching matters: mappability is a property of
(reference, read length, aligner, threshold), and a track built for a different
combination answers a different question than the one being asked of it.

The result is a mask rather than a rescaling. Measured on GRCh38 chr1 with
150 bp reads at MAPQ 10: the median bin is 1.000 and the 25th percentile is
0.980, so three quarters of the genome needs no correction at all -- but 4.1%
of bins fall below 0.5, and those are unmeasurable rather than empty. The
ENCODE blacklist catches only 31-45% of them.
"""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
import tempfile

import numpy as np
import pysam


def simulate(fasta_path: str, read_length: int, stride: int, handle) -> int:
    """Write one read per ``stride`` bases, named for where it came from."""
    written = 0
    with pysam.FastaFile(fasta_path) as fasta:
        for contig in fasta.references:
            sequence = fasta.fetch(contig).upper()
            for start in range(0, max(0, len(sequence) - read_length), stride):
                read = sequence[start : start + read_length]
                # An N-rich window is not a mappability question -- there is no
                # sequence there to place. Left out of both numerator and
                # denominator so it reads as "no data" rather than "unmappable".
                if read.count("N") > read_length * 0.2:
                    continue
                handle.write(f">{contig}|{start}\n{read}\n")
                written += 1
    return written


def measure(
    fasta_path: str,
    index_path: str,
    bin_size: int,
    read_length: int = 150,
    stride: int = 200,
    mapq_threshold: int = 10,
    threads: int = 8,
    tolerance: int = 5,
    split_prefix: str | None = None,
) -> tuple[dict[str, np.ndarray], dict]:
    """Simulate, align, and reduce to a per-bin mappable fraction.

    ``split_prefix`` must be given when the index has more than one part. A
    multi-part index emits no @SQ header and repeats every read once per part,
    so without it the stream is not valid SAM and every simulated read is
    counted several times -- measured on a forced two-part index, 20,280
    records for 10,000 reads. The caller knows how the index was built; this
    cannot tell from the file.

    Asking for it changes how the query is delivered, which is not optional.
    ``--split-prefix`` aligns the query against each index part in turn, so it
    reads the query once PER PART, and a pipe can only be read once: the second
    pass sees EOF and minimap2 dies inside its own merge
    (``hit.c:210 mm_hit_sort: Assertion `has_cigar + no_cigar == 1' failed``),
    preceded by "failed to parse the FASTA/FASTQ record next to ''". Verified
    directly on AmexG's five-part index -- a file query yields a correct 27,157
    contig header, the same reads on stdin do not. So a split index writes the
    simulated reads to a temporary file first, which costs disk roughly the size
    of the reference (~21 GB for AmexG at stride 200) and is why a single-part
    index still streams.
    """
    with pysam.FastaFile(fasta_path) as fasta:
        lengths = dict(zip(fasta.references, fasta.lengths))

    # stderr to a file, not DEVNULL. minimap2 reads the whole index into memory
    # and is the first thing to die if the task is short of it; with its output
    # discarded the only symptom is pysam reporting an empty stream, which says
    # nothing about why.
    errors = tempfile.TemporaryFile(mode="w+")
    simulated = {"n": 0}
    query_file = None

    if split_prefix:
        # Has to be a real file: see the docstring. Written beside the task's
        # other files rather than in /tmp, which on a compute node is routinely
        # a 10 GB tmpfs and this is the size of the reference.
        query_file = tempfile.NamedTemporaryFile(
            mode="w", suffix=".simulated.fa", dir=os.getcwd(), delete=False)
        simulated["n"] = simulate(fasta_path, read_length, stride, query_file)
        query_file.close()
        query_arg = query_file.name
    else:
        query_arg = "-"

    aligner = subprocess.Popen(
        ["minimap2", "-ax", "sr", "-t", str(threads), "--secondary=no"]
        + (["--split-prefix", split_prefix] if split_prefix else [])
        + [index_path, query_arg],
        stdin=subprocess.PIPE if query_arg == "-" else None,
        stdout=subprocess.PIPE, stderr=errors, text=True,
    )

    thread = None
    if query_arg == "-":
        import threading

        def feed():
            try:
                simulated["n"] = simulate(fasta_path, read_length, stride,
                                          aligner.stdin)
                aligner.stdin.close()
            except (BrokenPipeError, ValueError):
                # The aligner died or was killed; nothing to deliver to.
                pass

        thread = threading.Thread(target=feed, daemon=True)
        thread.start()

    totals = {c: np.zeros(length // bin_size + 1, dtype=np.int64) for c, length in lengths.items()}
    good = {c: np.zeros(length // bin_size + 1, dtype=np.int64) for c, length in lengths.items()}

    def aligner_failed(reason: str) -> RuntimeError:
        errors.seek(0)
        tail = "".join(errors.readlines()[-15:]).strip()
        return RuntimeError(
            f"minimap2 failed while measuring mappability ({reason}).\n"
            f"Its own output follows; an index of this size needs roughly "
            f"1.5x its bytes in RAM, so a killed process usually means the task "
            f"was given too little memory.\n{tail}"
        )

    def stop_aligner():
        """Kill the aligner, THEN release the feeder.

        Order matters: joining the feeder first is a deadlock. It is blocked
        writing into a pipe that nobody is draining any more, so it never
        returns, and a header that pysam cannot parse would hang the task
        indefinitely.
        """
        if aligner.poll() is None:
            aligner.kill()
        aligner.wait()
        if thread is not None:
            thread.join(timeout=30)
        if query_file is not None:
            try:
                os.unlink(query_file.name)
            except OSError:
                pass

    aligned = mapped_back = 0
    try:
        sam = pysam.AlignmentFile(aligner.stdout, "r")
    except ValueError as exc:
        stop_aligner()
        raise aligner_failed(str(exc)) from exc
    with sam:
        for read in sam:
            if read.is_secondary or read.is_supplementary:
                continue
            contig, _, start_text = read.query_name.rpartition("|")
            start = int(start_text)
            if contig not in totals:
                continue
            index = start // bin_size
            totals[contig][index] += 1
            aligned += 1
            if (
                not read.is_unmapped
                and read.reference_name == contig
                and abs(read.reference_start - start) <= tolerance
                and read.mapping_quality >= mapq_threshold
            ):
                good[contig][index] += 1
                mapped_back += 1
    if thread is not None:
        thread.join(timeout=30)
    status = aligner.wait()
    if query_file is not None:
        try:
            os.unlink(query_file.name)
        except OSError:
            pass
    if status != 0:
        raise aligner_failed(f"exit status {status}")
    errors.close()

    contigs, starts, ends, values, counts = [], [], [], [], []
    for contig in lengths:
        length = lengths[contig]
        for index, total in enumerate(totals[contig]):
            start = index * bin_size
            if start >= length:
                continue
            contigs.append(contig)
            starts.append(start)
            ends.append(min(start + bin_size, length))
            counts.append(int(total))
            # No simulated read means no evidence, which is not the same as
            # unmappable. NaN keeps the two apart for whoever divides by this.
            values.append(float(good[contig][index]) / total if total else np.nan)

    arrays = {
        "chrom": np.array(contigs, dtype=object),
        "start": np.array(starts, dtype=np.int64),
        "end": np.array(ends, dtype=np.int64),
        "bin_size": np.array([bin_size], dtype=np.int64),
        "mappability": np.array(values, dtype=np.float64),
        "n_simulated": np.array(counts, dtype=np.int64),
    }
    stats = summarise(arrays)
    stats.update({
        "reads_simulated": int(simulated["n"]),
        "reads_aligned": int(aligned),
        "reads_mapped_back": int(mapped_back),
        "fraction_mapped_back": round(mapped_back / aligned, 4) if aligned else 0.0,
    })
    return arrays, stats


def summarise(arrays: dict[str, np.ndarray]) -> dict:
    """Headline numbers, derivable from the arrays alone.

    Split out so a track rendered from a cached .npz reports the same figures
    as the run that measured it, without re-running the alignment.
    """
    values = np.asarray(arrays["mappability"], dtype=np.float64)
    finite = values[~np.isnan(values)]
    bin_bp = np.asarray(arrays["end"], np.int64) - np.asarray(arrays["start"], np.int64)
    with_data = ~np.isnan(values)
    total_bp = int(bin_bp[with_data].sum())
    return {
        "bins": int(len(values)),
        "bins_with_data": int(len(finite)),
        "sequence_bp": total_bp,
        "mean": round(float(finite.mean()), 4) if len(finite) else 0.0,
        "median": round(float(np.median(finite)), 4) if len(finite) else 0.0,
        "bins_below_0.8": int((finite < 0.8).sum()),
        "bins_below_0.5": int((finite < 0.5).sum()),
        "bp_below_0.5": int(bin_bp[with_data & (values < 0.5)].sum()),
        "fraction_bp_below_0.5": round(
            float(bin_bp[with_data & (values < 0.5)].sum()) / total_bp, 4
        ) if total_bp else 0.0,
    }


def load_for_bins(path: str, bin_size: int, bins) -> np.ndarray:
    """Mappability reindexed onto ``bins``, matched by coordinate.

    The cache covers the whole reference; a caller may bin only the selected
    chromosome set. Matching on (contig, start) keeps the two independent --
    lining them up by position silently shifts every value past the first
    contig the caller left out.
    """
    data = np.load(path, allow_pickle=True)
    stored = int(data["bin_size"][0])
    if stored != bin_size:
        raise ValueError(
            f"{path} was built with bin_size={stored}, but {bin_size} was requested"
        )
    position = {
        (str(contig), int(start)): index
        for index, (contig, start) in enumerate(zip(data["chrom"], data["start"]))
    }
    values = data["mappability"]
    index = np.array(
        [position.get((str(c), int(s)), -1) for c, s, _e in bins], dtype=np.int64
    )
    out = np.full(len(bins), np.nan, dtype=np.float64)
    present = index >= 0
    out[present] = values[index[present]]
    return out


def write_bigwig(arrays: dict[str, np.ndarray], chrom_sizes_path: str, out_path: str) -> None:
    """Write the track, leaving bins without evidence out rather than at zero."""
    import pyBigWig

    sizes: dict[str, int] = {}
    with open(chrom_sizes_path) as handle:
        for line in handle:
            fields = line.split()
            if len(fields) >= 2:
                sizes[fields[0]] = int(fields[1])

    chrom = np.asarray(arrays["chrom"], dtype=object)
    start = np.asarray(arrays["start"], dtype=np.int64)
    end = np.asarray(arrays["end"], dtype=np.int64)
    value = np.asarray(arrays["mappability"], dtype=np.float64)
    keep = np.array([str(c) in sizes for c in chrom]) & ~np.isnan(value)

    handle = pyBigWig.open(out_path, "w")
    try:
        order = [c for c in dict.fromkeys(str(c) for c in chrom) if c in sizes]
        handle.addHeader([(c, sizes[c]) for c in order])
        for contig in order:
            selected = keep & (chrom == contig)
            if not selected.any():
                continue
            handle.addEntries(
                [contig] * int(selected.sum()),
                start[selected].tolist(),
                ends=np.minimum(end[selected], sizes[contig]).tolist(),
                values=value[selected].tolist(),
            )
    finally:
        handle.close()


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="epidex-mappability",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description=__doc__.split("\n\n")[0],
    )
    parser.add_argument("--from-npz",
                        help="Skip measurement and render an existing .npz. Used to "
                             "publish a track from the cached measurement: a storeDir "
                             "output lives outside the task directory and the "
                             "publisher will not copy it.")
    parser.add_argument("--fasta")
    parser.add_argument("--index", help="minimap2 .mmi for the same reference")
    parser.add_argument("--split-prefix",
                        help="minimap2 --split-prefix. REQUIRED when the index has "
                             "more than one part: without it a multi-part index "
                             "emits no @SQ lines and repeats every read once per "
                             "part, so each simulated read is counted several "
                             "times and the track is silently wrong.")
    parser.add_argument("--bin-size", type=int, required=True)
    parser.add_argument("--read-length", type=int, default=150)
    parser.add_argument("--stride", type=int, default=200)
    parser.add_argument("--min-mapping-quality", type=int, default=10)
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--out", help="Output .npz")
    parser.add_argument("--bigwig", help="Also write a bigWig track here")
    parser.add_argument("--chrom-sizes", help="Required with --bigwig")
    parser.add_argument("--statistics", help="Path to write a YAML statistics file")
    args = parser.parse_args(argv)

    if args.bigwig and not args.chrom_sizes:
        parser.error("--bigwig needs --chrom-sizes")

    if args.from_npz:
        data = np.load(args.from_npz, allow_pickle=True)
        arrays = {k: data[k] for k in data.files}
        stats = summarise(arrays)
        if args.out and args.out != args.from_npz:
            np.savez_compressed(args.out, **arrays)
    else:
        if not (args.fasta and args.index):
            parser.error("--fasta and --index are required unless --from-npz is given")
        arrays, stats = measure(
            args.fasta, args.index, args.bin_size,
            read_length=args.read_length, stride=args.stride,
            mapq_threshold=args.min_mapping_quality, threads=args.threads,
            split_prefix=args.split_prefix,
        )
        np.savez_compressed(args.out, **arrays)
    if args.bigwig:
        write_bigwig(arrays, args.chrom_sizes, args.bigwig)
    if args.statistics:
        import yaml

        with open(args.statistics, "w") as handle:
            yaml.safe_dump({"mappability": stats}, handle, default_flow_style=False)
    print(
        f"{stats['bins_with_data']:,} bins, mean {stats['mean']}, "
        f"{stats['bins_below_0.5']:,} below 0.5 "
        f"({stats['bp_below_0.5']/1e6:.0f} Mb, {100*stats['fraction_bp_below_0.5']:.1f}% "
        f"of sequence) -> {args.out or args.bigwig}",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
