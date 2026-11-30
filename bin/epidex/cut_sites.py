"""Restriction cut-site assignment.

MAbID fragments are produced by digesting with AluI (AGCT) and HpyCH4V (TGCA),
so a correctly processed read should start at a cut site. The distance between
the read start and the nearest site is written as the ``oD`` tag; reads with no
site within the configured window are rejected with ``RR=no_motif_nearby``.

The motif centre is ``len(motif) // 2``. The DPM is left on the read, so the
aligner soft-clips it; that clip is adapter, not genome, and only the part of
a soft clip beyond the known adapter length is added back to the start.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pysam

from .core import distribution_statistics

#: Filenames inside a built cut-site cache.
CACHE_SITES = "sites.npy"
CACHE_LAYOUT = "layout.json"

#: CIGAR operation code for a soft clip.
CIGAR_SOFT_CLIP = 4


def read_start_position(
    read: pysam.AlignedSegment,
    adapter_clip_length: int = 0,
    use_query_end: bool = False,
) -> int:
    """Genomic coordinate of the read's 5' end, adapter-aware.

    ``adapter_clip_length`` is how much of the terminal soft clip is known
    ligated adapter (the DPM, plus any trailing bases). Only clip beyond that
    is treated as unaligned genomic sequence and added back.
    """
    cigar = read.cigartuples
    if not cigar:
        return read.reference_start

    at_end = (read.is_reverse and not use_query_end) or (
        not read.is_reverse and use_query_end
    )
    if at_end:
        clip = cigar[-1][1] if cigar[-1][0] == CIGAR_SOFT_CLIP else 0
        return read.reference_end + max(0, clip - adapter_clip_length)

    clip = cigar[0][1] if cigar[0][0] == CIGAR_SOFT_CLIP else 0
    return read.reference_start - max(0, clip - adapter_clip_length)


class CutSiteIndex:
    """Sorted positions of one restriction motif, per contig."""

    def __init__(self, motif: str, sites: dict[str, np.ndarray]):
        self.motif = motif
        self.sites = sites

    @classmethod
    def from_fasta(
        cls,
        fasta_path: str,
        motif: str,
        contig: str | None = None,
        contigs: Sequence[str] | None = None,
    ) -> "CutSiteIndex":
        """Scan a FASTA for a motif and record the centre of each occurrence.

        ``contigs`` restricts the scan to a subset, which is what lets the
        tagger run one worker per group of contigs without any of them paying
        for the whole genome: the scans partition the reference rather than
        repeating it.
        """
        offset = len(motif) // 2      # was hardcoded to 2
        pattern = re.compile(motif.upper())
        sites: dict[str, np.ndarray] = {}

        wanted = list(contigs) if contigs is not None else (
            [contig] if contig and contig != "*" else None
        )
        with pysam.FastaFile(fasta_path) as handle:
            names = wanted if wanted is not None else list(handle.references)
            for name in names:
                if name not in handle.references:
                    continue
                sequence = handle.fetch(name).upper()
                positions = [m.start() + offset for m in pattern.finditer(sequence)]
                sites[name] = np.array(sorted(positions), dtype=np.int64)
        return cls(motif, sites)

    def sites_in_range(self, contig: str, start: int, end: int) -> np.ndarray:
        positions = self.sites.get(contig)
        if positions is None or positions.size == 0:
            return np.empty(0, dtype=np.int64)
        # The bounds are built in the array's own dtype on purpose. A Python
        # int becomes an int64 array, and searchsorted resolves the mismatch
        # against an int32 index by casting the *index* -- copying every site
        # on the contig, per read. Measured at over 5 ms a call, against 2 us
        # when the dtypes agree.
        bounds = np.array([start, end + 1], dtype=positions.dtype)
        left, right = np.searchsorted(positions, bounds)
        return positions[left:right]

    def __contains__(self, contig: str) -> bool:
        return contig in self.sites


class CutSiteCache:
    """A prebuilt cut-site cache, read once and sliced per motif.

    Scanning 3.1 Gbp of FASTA for two motifs is a minute of regex, which is
    affordable once per reference and not once per read chunk. The cache is one
    flat array plus an offset table, so every motif is a view into the same
    array rather than a second copy of it.
    """

    def __init__(self, cache_dir: str):
        root = Path(cache_dir)
        self.path = root
        self.layout = json.loads((root / CACHE_LAYOUT).read_text())
        self.data = np.load(root / CACHE_SITES)

    def index(self, motif: str, contigs: Sequence[str] | None = None) -> "CutSiteIndex":
        spans = self.layout["motifs"].get(motif)
        if spans is None:
            raise KeyError(
                f"cut-site cache {self.path} holds "
                f"{sorted(self.layout['motifs'])}, not {motif!r}. It is keyed by "
                f"the motif set it was built for, so a changed --motif needs a "
                f"rebuilt cache."
            )
        wanted = set(contigs) if contigs is not None else None
        sites = {
            name: self.data[start:end]
            for name, (start, end) in spans.items()
            if wanted is None or name in wanted
        }
        return CutSiteIndex(motif, sites)


@dataclass
class CutSitePrediction:
    """The cut site assigned to one read."""

    motif: str
    position: int
    distance: int
    is_valid: bool
    rejection_reason: str | None = None

    def write_tags(self, read: pysam.AlignedSegment, counted: bool = True) -> None:
        """Write the prediction onto the read.

        ``counted`` is the ``cM`` value: in paired-end mode both mates carry a
        cut-site prediction but only one represents the fragment, otherwise
        every count matrix would be doubled.

        ``DS`` is the assigned cut position whether or not it passed: a
        rejected prediction is told apart by the qcfail flag and ``RR``, not
        by a second tag. Use :func:`has_cut_site`
        to ask whether a read counts at its ``DS``.
        """
        read.set_tag("RZ", self.motif, value_type="Z")
        read.set_tag("oD", int(self.distance), value_type="i")
        read.set_tag("DS", int(self.position), value_type="i")
        if self.is_valid:
            read.set_tag("cM", 1 if counted else 0, value_type="i")
        else:
            read.is_qcfail = True
            if self.rejection_reason:
                read.set_tag("RR", self.rejection_reason, value_type="Z")


def has_cut_site(read: pysam.AlignedSegment) -> bool:
    """Whether ``read`` has an accepted cut site: a ``DS`` and no qcfail.

    ``DS`` alone is not enough: a rejected prediction keeps its position there,
    and so does a mate failed for its partner (``mate_no_motif_nearby``).
    """
    return read.has_tag("DS") and not read.is_qcfail


class CutSiteAssigner:
    """Assign the nearest cut site within a fixed window around the read start."""

    def __init__(
        self,
        index: CutSiteIndex,
        upstream: int = 10,
        downstream: int = 4,
        adapter_clip_length: int = 0,
    ):
        self.index = index
        self.upstream = upstream
        self.downstream = downstream
        self.adapter_clip_length = adapter_clip_length

    def predict(
        self, read: pysam.AlignedSegment, adapter_clip_length: int | None = None
    ) -> CutSitePrediction | None:
        """Assign a cut site. ``adapter_clip_length`` overrides the default so
        each mate can be measured against its own 5' adapter block."""
        if read.is_unmapped or read.reference_name not in self.index:
            return None

        clip = self.adapter_clip_length if adapter_clip_length is None else adapter_clip_length
        start = read_start_position(read, clip)
        # The window is asymmetric and flips with strand: "upstream" is always
        # upstream in the read's own orientation, not the genome's.
        if read.is_reverse:
            window_start = start - self.downstream
            window_end = start + self.upstream
        else:
            window_start = start - self.upstream
            window_end = start + self.downstream

        candidates = self.index.sites_in_range(read.reference_name, window_start, window_end)
        if candidates.size == 0:
            return None

        distances = candidates - start
        nearest = int(np.argmin(np.abs(distances)))
        distance = int(distances[nearest])
        if read.is_reverse:
            distance = -distance

        demux_ok = read.has_tag("OK") and read.get_tag("OK") == 1
        return CutSitePrediction(
            motif=self.index.motif,
            position=int(candidates[nearest]),
            distance=distance,
            is_valid=demux_ok,
            rejection_reason=None if demux_ok else "demux",
        )


def best_prediction(
    assigners: Sequence["CutSiteAssigner"],
    read: pysam.AlignedSegment,
    adapter_clip_length: int | None = None,
) -> CutSitePrediction | None:
    """The closest site over every motif, preferring a valid prediction.

    Each motif costs a binary search, so the motifs are tried in turn rather
    than all up front: a read already sitting exactly on a site cannot be
    improved on, and with the oD correction in place 98.6% of reads are. A tie
    goes to the motif configured first, and validity depends on the read rather
    than on the motif, so stopping there changes no answer.
    """
    best: CutSitePrediction | None = None
    for assigner in assigners:
        prediction = assigner.predict(read, adapter_clip_length)
        if prediction is None:
            continue
        if best is None:
            best = prediction
        elif prediction.is_valid and not best.is_valid:
            best = prediction
        elif prediction.is_valid == best.is_valid and abs(prediction.distance) < abs(best.distance):
            best = prediction
        if best.is_valid and best.distance == 0:
            break
    return best


def digest_fragment_lengths(
    cache_dir: str, contigs: Sequence[str] | None = None
) -> dict[int, int]:
    """Lengths of the fragments a complete digest with every cached motif gives.

    The distance between neighbouring cut sites, over all motifs at once --
    which is what the enzymes see, since a fragment ends at whichever site
    comes next regardless of which enzyme made it. Sites shared by two motifs
    count once.

    This is the ceiling the chemistry can reach, not a prediction of the
    library: it assumes every site is cut, and nothing is lost in cleanup.

    Assembly gaps show up as single enormous "fragments". They move the mean
    and leave the quantiles alone, which is the main reason to read the
    quantiles.
    """
    cache = CutSiteCache(cache_dir)
    motifs = list(cache.layout["motifs"])
    names = set(contigs) if contigs is not None else {
        name for motif in motifs for name in cache.layout["motifs"][motif]
    }
    histogram: dict[int, int] = {}
    for name in sorted(names):
        blocks = [
            cache.index(motif, [name]).sites.get(name)
            for motif in motifs
        ]
        blocks = [b for b in blocks if b is not None and b.size]
        if len(blocks) < 1:
            continue
        sites = np.unique(np.concatenate(blocks))
        if sites.size < 2:
            continue
        lengths, counts = np.unique(np.diff(sites), return_counts=True)
        for length, count in zip(lengths.tolist(), counts.tolist()):
            if length > 0:
                histogram[int(length)] = histogram.get(int(length), 0) + int(count)
    return histogram


def digest_summary(cache_dir: str, contigs: Sequence[str] | None = None) -> dict:
    """The in-silico digest, as it goes into a statistics file."""
    cache = CutSiteCache(cache_dir)
    summary = {
        "motifs": sorted(cache.layout["motifs"]),
        "statistics": distribution_statistics(digest_fragment_lengths(cache_dir, contigs)),
    }
    summary["contigs"] = len(contigs) if contigs is not None else len({
        name for motif in cache.layout["motifs"]
        for name in cache.layout["motifs"][motif]
    })
    return summary


#: Bases fetched at a time when scanning a contig. Peak memory is this, not
#: the contig: axolotl's chr6q is 1.63 Gbp and fetching it whole cost more
#: than the rest of the build put together, because pysam builds the bytes and
#: then the str. 50 Mbp is small enough to disappear and large enough that the
#: per-window overhead is nothing next to the regex.
SCAN_WINDOW = 50_000_000


def scan_motif(fasta_path: str, motif: str) -> dict[str, np.ndarray]:
    """Every occurrence centre of `motif`, per contig, in reference order.

    Scanned in windows so that memory follows the window rather than the
    largest contig. Consecutive windows overlap by ``len(motif) - 1`` bases so
    a motif lying across a boundary is still found, and a match that begins
    inside that overlap is left for the next window rather than counted twice.

    Matching is case-insensitive rather than folding the sequence: a
    soft-masked reference is half lowercase, and ``.upper()`` on a window is a
    second copy of it for no gain.
    """
    offset = len(motif) // 2
    overlap = len(motif) - 1
    pattern = re.compile(motif, re.IGNORECASE)
    sites: dict[str, np.ndarray] = {}

    with pysam.FastaFile(fasta_path) as handle:
        lengths = dict(zip(handle.references, handle.lengths))
        for name in handle.references:
            length = lengths[name]
            blocks: list[np.ndarray] = []
            start = 0
            while start < length:
                stop = min(start + SCAN_WINDOW, length)
                # Reach past the window so a motif straddling the edge is seen
                # whole; matches starting at or past `span` belong to the next
                # window and are dropped here.
                window = handle.fetch(name, start, min(stop + overlap, length))
                span = stop - start
                base = start + offset
                blocks.append(np.fromiter(
                    (base + m.start() for m in pattern.finditer(window)
                     if m.start() < span),
                    dtype=np.int64,
                ))
                del window
                start = stop
            sites[name] = (np.concatenate(blocks) if blocks
                           else np.empty(0, dtype=np.int64))
    return sites


def build_cache(fasta_path: str, motifs: Sequence[str], out_dir: str) -> Path:
    """Write a cut-site cache for `motifs` into `out_dir`.

    One array holds every motif's positions end to end and a JSON table says
    which slice belongs to which (motif, contig). That keeps the load to a
    single array read however many motifs there are, and makes the file
    self-describing enough to be inspected without this module.

    Positions are stored as int32 where the assembly allows it, which halves a
    human cache to 96 MB. Assemblies with contigs past 2^31 -- axolotl's
    chromosomes are 2.3 Gbp -- fall back to int64 rather than silently
    wrapping.
    """
    root = Path(out_dir)
    root.mkdir(parents=True, exist_ok=True)

    scans = {motif: scan_motif(fasta_path, motif) for motif in motifs}
    # Sized against contig length rather than the last site on it: a read can
    # sit past the final motif, and the window around it is searched in this
    # dtype, so the type has to hold coordinates the index itself never
    # contains.
    with pysam.FastaFile(fasta_path) as handle:
        longest = max(handle.lengths, default=0)
    dtype = np.int32 if longest < 2 ** 31 - 1 else np.int64

    # Filled in place rather than concatenated: np.concatenate would hold the
    # per-contig arrays and the joined one at the same time, and on a 28 Gbp
    # reference each of those is most of a gigabyte.
    total = sum(int(a.size) for scan in scans.values() for a in scan.values())
    sites = np.empty(total, dtype=dtype)
    layout: dict[str, dict[str, list[int]]] = {}
    cursor = 0
    for motif, scan in scans.items():
        spans: dict[str, list[int]] = {}
        for contig in list(scan):
            array = scan.pop(contig)          # released as soon as it is copied
            if not array.size:
                continue
            spans[contig] = [cursor, cursor + int(array.size)]
            sites[cursor:cursor + array.size] = array
            cursor += int(array.size)
        layout[motif] = spans
    np.save(root / CACHE_SITES, sites)
    (root / CACHE_LAYOUT).write_text(json.dumps({
        "motifs": layout,
        "dtype": str(sites.dtype),
        "total_sites": int(sites.size),
        "fasta": Path(fasta_path).name,
    }, indent=1))
    return root


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="epidex-cutsites",
        description="Precompute restriction cut-site positions for a reference.",
    )
    parser.add_argument("--fasta", required=True, help="Reference FASTA (indexed)")
    parser.add_argument("--motif", action="append", required=True,
                        help="Restriction motif; repeatable")
    parser.add_argument("--out", required=True, help="Directory to write the cache into")
    args = parser.parse_args(argv)

    root = build_cache(args.fasta, args.motif, args.out)
    layout = json.loads((root / CACHE_LAYOUT).read_text())
    print(f"{layout['total_sites']:,} sites over {len(args.motif)} motif(s) "
          f"as {layout['dtype']} in {root}", file=sys.stderr)
    return 0


def digest_main(argv: list[str] | None = None) -> int:
    """Write the in-silico digest histogram from an existing cut-site cache.

    Separate from the cache build on purpose. The build is cached per reference
    with storeDir, so adding an output to it would change what that store is
    expected to contain and force every reference to be rescanned -- 28 Gbp of
    it for AmexG -- for a file the cache already answers in seconds.
    """
    parser = argparse.ArgumentParser(
        prog="epidex-digest",
        description="In-silico digest fragment lengths from a cut-site cache: "
                    "the distance between neighbouring sites over all cached "
                    "motifs at once, which is what a complete digest gives.",
    )
    parser.add_argument("--cache", required=True, help="A epidex-cutsites cache")
    parser.add_argument("--out", required=True, help="CSV: fragment_length,fragments")
    args = parser.parse_args(argv)

    histogram = digest_fragment_lengths(args.cache)
    with open(args.out, "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["fragment_length", "fragments"])
        for length in sorted(histogram):
            writer.writerow([length, histogram[length]])
    print(f"in-silico digest: {sum(histogram.values()):,} fragments over "
          f"{len(histogram):,} distinct lengths -> {args.out}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
