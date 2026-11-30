"""Barcode demultiplexer for MAbID libraries.

Reads the SPRITE ``BarcodeIdentification`` config format and does the read
name recoding in the same pass: it reads raw FASTQ pairs, resolves every tag in the read layout, and
writes the result straight into the QNAME in the form the BAM tagger consumes.

Matching strategy
-----------------
Each barcode is expanded once into every sequence within its allowed Hamming
distance, and those variants are stored in a dict. Recognising a tag is then a
single O(1) lookup per candidate offset instead of a scan over all barcodes.
For a 96-tag, 15 nt, 2-mismatch category that is ~95k keys -- cheap to build and
far faster to query. Categories whose expansion would be too large fall back to
a direct scan.
"""

from __future__ import annotations

import argparse
import re
import sys
from collections import Counter
from dataclasses import dataclass
from itertools import combinations, product
from pathlib import Path

from .config import AdapterConfig, Tag, TagSlot
from .library_depth import DepthKeys
from .split_genome import UNDETERMINED, genome_for_barcode, genome_lookup
from .core import MODALITIES, UMI_CONSTRUCT_CATEGORIES

BASES = "ACGT"

#: Above this many expanded variants a category uses the scan matcher instead.
MAX_VARIANTS_PER_CATEGORY = 4_000_000

#: The UMI is never expected in the barcode region at the start of the read.
#: Floor for the UMI search when the layout cannot supply one. 0 means "no
#: floor": normally the barcode stack itself provides it, per read.
DEFAULT_UMI_MIN_POS = 0

#: Sentinel stored when two different tags expand to the same variant.
AMBIGUOUS = object()


def hamming_variants(sequence: str, max_mismatches: int):
    """Yield every sequence within ``max_mismatches`` substitutions."""
    yield sequence
    if max_mismatches <= 0:
        return
    length = len(sequence)
    for k in range(1, max_mismatches + 1):
        for positions in combinations(range(length), k):
            alternatives = [[b for b in BASES if b != sequence[p]] for p in positions]
            for replacement in product(*alternatives):
                chars = list(sequence)
                for position, base in zip(positions, replacement):
                    chars[position] = base
                yield "".join(chars)


def count_variants(length: int, max_mismatches: int) -> int:
    total = 0
    for k in range(0, max_mismatches + 1):
        if k > length:
            break
        ways = 1
        for i in range(k):
            ways = ways * (length - i) // (i + 1)
        total += ways * (3 ** k)
    return total


class CategoryMatcher:
    """Recognises tags of a single category at a given offset in a read."""

    def __init__(self, category: str, tags: list[Tag]):
        self.category = category
        self.tags = tags
        self.lengths = sorted({len(t.sequence) for t in tags})
        self.ambiguous_variants = 0

        expansion = sum(count_variants(len(t.sequence), t.num_mismatches) for t in tags)
        self.use_hash = expansion <= MAX_VARIANTS_PER_CATEGORY
        # length -> variant -> (tag name, mismatch count)
        self.tables: dict[int, dict[str, tuple[str, int] | object]] = {}

        if self.use_hash:
            self._build_tables()

    def _build_tables(self) -> None:
        for length in self.lengths:
            self.tables[length] = {}
        for tag in self.tags:
            table = self.tables[len(tag.sequence)]
            for distance in range(tag.num_mismatches + 1):
                for variant in _variants_at_exactly(tag.sequence, distance):
                    existing = table.get(variant)
                    if existing is None:
                        table[variant] = (tag.name, distance)
                    elif existing is AMBIGUOUS:
                        continue
                    elif existing[0] != tag.name:
                        # Two distinct tags reach this sequence. Prefer the
                        # closer one; if equally close it is unresolvable.
                        if distance < existing[1]:
                            table[variant] = (tag.name, distance)
                        elif distance == existing[1]:
                            table[variant] = AMBIGUOUS
                            self.ambiguous_variants += 1

    def match(self, sequence: str, start: int) -> tuple[str, int] | None:
        """Best tag at exactly ``start``. Returns (tag name, consumed length).

        Ranked by fewest mismatches, then by *longest* match. The length
        tie-break matters when a category holds nested tags (one tag a prefix
        of another, as the LIGTAG once had ``TCATGTCT`` beside ``TCATGTCTT``),
        where taking the shortest match first would mean the longer, more
        specific tag never won.
        """
        best: tuple[str, int, int] | None = None  # name, length, mismatches
        for length in self.lengths:
            candidate = sequence[start : start + length]
            if len(candidate) < length:
                continue
            hit = self._lookup(candidate, length)
            if hit is None:
                continue
            name, mismatches = hit
            if best is None or (mismatches, -length) < (best[2], -best[1]):
                best = (name, length, mismatches)
        if best is None:
            return None
        return best[0], best[1]

    def _lookup(self, candidate: str, length: int) -> tuple[str, int] | None:
        if self.use_hash:
            hit = self.tables[length].get(candidate)
            if hit is None or hit is AMBIGUOUS:
                return None
            return hit  # type: ignore[return-value]
        # Scan fallback for categories too large to expand.
        best: tuple[str, int] | None = None
        for tag in self.tags:
            if len(tag.sequence) != length:
                continue
            mismatches = sum(a != b for a, b in zip(tag.sequence, candidate))
            if mismatches <= tag.num_mismatches and (best is None or mismatches < best[1]):
                best = (tag.name, mismatches)
        return best


def _variants_at_exactly(sequence: str, distance: int):
    """Variants at exactly ``distance`` substitutions (used to rank by closeness)."""
    if distance == 0:
        yield sequence
        return
    for positions in combinations(range(len(sequence)), distance):
        alternatives = [[b for b in BASES if b != sequence[p]] for p in positions]
        for replacement in product(*alternatives):
            chars = list(sequence)
            for position, base in zip(positions, replacement):
                chars[position] = base
            yield "".join(chars)


@dataclass
class UmiHit:
    sequence: str
    start: int
    mismatches: int


class UmiExtractor:
    """Locates a fixed-length UMI between two flanking sequences.

    Uses the pigeonhole principle: split each flank into ``max_edits + 1``
    chunks, at least one of which must match exactly, and build a regex over
    those alternatives. Candidates are then verified by Hamming distance --
    substitutions only, counted separately for each flank, so a hit needs both
    ``before`` and ``after`` within ``max_edits``. Indels in a flank are not
    tolerated: the UMI is found by its distance from the flanks, so a shifted
    flank would cut the wrong bases out of the read.
    """

    def __init__(
        self,
        before: str,
        after: str,
        umi_length: int,
        max_edits: int = 1,
        min_pos: int = DEFAULT_UMI_MIN_POS,
    ):
        self.before = before
        self.after = after
        self.umi_length = umi_length
        self.max_edits = max_edits
        self.min_pos = min_pos
        patterns = [
            b + "." * umi_length + a
            for b, a in product(_chunk_patterns(before, max_edits), _chunk_patterns(after, max_edits))
        ]
        self.regex = re.compile("(?=" + "|".join(patterns) + ")")

    def extract(self, sequence: str, min_pos: int | None = None) -> UmiHit | None:
        """Find the UMI, ignoring anything before ``min_pos``.

        The floor matters: the flanks are short enough to match by chance, and
        on this chemistry the UMI always sits *after* the barcode stack. The
        caller passes where that stack actually ended on this read, which
        handles tags of differing length; a fixed offset could only ever be an
        approximation of it.
        """
        floor = self.min_pos if min_pos is None else max(self.min_pos, min_pos)
        window = sequence[floor:]
        span = len(self.before) + self.umi_length + len(self.after)
        best: UmiHit | None = None
        for match in self.regex.finditer(window):
            start = match.start() + floor
            region = sequence[start : start + span]
            if len(region) < span:
                continue
            before_edits = sum(a != b for a, b in zip(region, self.before))
            if before_edits > self.max_edits:
                continue
            after_start = len(self.before) + self.umi_length
            after_edits = sum(a != b for a, b in zip(region[after_start:], self.after))
            if after_edits > self.max_edits:
                continue
            total = before_edits + after_edits
            if best is None or total < best.mismatches:
                umi = region[len(self.before) : len(self.before) + self.umi_length]
                best = UmiHit(sequence=umi, start=start, mismatches=total)
        return best


def _chunk_patterns(sequence: str, max_edits: int) -> list[str]:
    """One regex per chunk, that chunk literal and the rest wildcards."""
    n_chunks = max_edits + 1
    step = -(-len(sequence) // n_chunks)
    chunks = [sequence[i : i + step] for i in range(0, len(sequence), step)]
    patterns = []
    for index, chunk in enumerate(chunks):
        patterns.append(
            "".join(c if i == index else "." * len(c) for i, c in enumerate(chunks))
        )
    return patterns


class Demultiplexer:
    """Applies a read layout to FASTQ pairs and resolves every tag."""

    def __init__(
        self,
        config: AdapterConfig,
        umi_min_pos: int = DEFAULT_UMI_MIN_POS,
        max_flank_edits: int | None = None,
    ):
        self.config = config
        self.matchers = {
            category: CategoryMatcher(category, config.tags_in(category))
            for category in config.categories
        }
        self.umi_extractor = (
            UmiExtractor(
                config.before_umi_sequence,
                config.rpm_sequence,
                config.umi_length,
                max_edits=(config.umi_flank_mismatches
                           if max_flank_edits is None else max_flank_edits),
                min_pos=umi_min_pos,
            )
            if config.has_umi and config.umi_length
            else None
        )

    def umi_floor(self, barcode_end: int) -> int:
        """Lowest position the UMI's leading flank may start at.

        The walk can overshoot the true end of the barcodes by up to LAXITY
        when a tag matched at an offset, so the slack is given back here rather
        than rejecting real UMIs that start a base or two earlier.
        """
        return max(0, barcode_end - self.config.laxity)

    def resolve(self, r1_sequence: str, r2_sequence: str) -> dict[TagSlot, str | None]:
        """Walk both layouts, returning the tag found in each capturing slot."""
        return self.resolve_with_ends(r1_sequence, r2_sequence)[0]

    def resolve_with_ends(
        self, r1_sequence: str, r2_sequence: str
    ) -> tuple[dict[TagSlot, str | None], dict[str, int]]:
        """As :meth:`resolve`, plus where the barcode stack ended on each mate.

        That end is what bounds the UMI search: the UMI lies beyond the
        barcodes, and the barcodes vary in length, so only the walk knows where
        they stopped for this particular read. Callers should allow the
        layout's LAXITY as slack -- the walk can finish a base or two past the
        true boundary when a tag was matched at an offset.
        """
        slots: dict[TagSlot, str | None] = {}
        ends: dict[str, int] = {}
        for mate, layout, sequence in (
            ("R1", self.config.read1_layout, r1_sequence),
            ("R2", self.config.read2_layout, r2_sequence),
        ):
            found, ends[mate] = self._walk(mate, layout, sequence)
            slots.update(found)
        return slots, ends

    def _walk(self, mate: str, layout: list[str], sequence: str) -> tuple[dict[TagSlot, str | None], int]:
        sequence = sequence.upper()
        found: dict[TagSlot, str | None] = {}
        occurrence: Counter[str] = Counter()
        position = 0

        for category in layout:
            if category == "SPACER":
                position += self.config.spacer_length
                continue

            if category in UMI_CONSTRUCT_CATEGORIES:
                # Named in the layout to document the construct, and
                # deliberately not walked.
                #
                # No slot: they capture no value, and a slot with no matcher
                # behind it resolves to None, which would make every cDNA
                # barcode incomplete and empty the RNA matrix.
                #
                # No advance either, unlike SPACER: these sit *after* the
                # barcode stack, and the position this loop returns is where
                # that stack ended, which is the floor for the UMI search.
                # Stepping over the UMI would put the floor past the thing being
                # looked for. Their widths belong to the adapter block instead
                # (AdapterConfig.structural_width), which is a different
                # question about the same bases.
                continue

            index = occurrence[category]
            occurrence[category] += 1
            matcher = self.matchers.get(category)
            slot = (mate, category, index)

            if matcher is None:
                found[slot] = None
                continue

            hit = None
            # Try the expected offset first, then look ahead up to LAXITY bases.
            for offset in range(self.config.laxity + 1):
                hit = matcher.match(sequence, position + offset)
                if hit is not None:
                    name, length = hit
                    found[slot] = name
                    position += offset + length
                    break
            if hit is None:
                found[slot] = None
                # Advance by the shortest plausible length so later tags stay
                # roughly in phase even after a miss.
                position += matcher.lengths[0] if matcher.lengths else 0

        return found, position


def open_fastq(path: str | Path, mode: str = "rt"):
    """Open a possibly gzipped FASTQ."""
    path = str(path)
    if path.endswith(".gz"):
        import gzip

        return gzip.open(path, mode, compresslevel=1)
    return open(path, mode)


def iter_fastq(handle):
    """Yield (name, sequence, plus, quality) tuples."""
    while True:
        name = handle.readline()
        if not name:
            return
        sequence = handle.readline().rstrip("\n")
        plus = handle.readline().rstrip("\n")
        quality = handle.readline().rstrip("\n")
        yield name[1:].rstrip("\n"), sequence, plus, quality


def run_demux(
    r1_in: str,
    r2_in: str,
    r1_out: str,
    r2_out: str,
    config: AdapterConfig,
    library: str,
    sample_default: str | None = None,
    umi_min_pos: int = DEFAULT_UMI_MIN_POS,
    max_flank_edits: int | None = None,
    depth_keys_out: str | None = None,
    keep_incomplete: bool | None = None,
) -> Counter:
    # A single-cell read whose barcode did not resolve is never counted: every
    # step after the aligner requires OK:1. Aligning it anyway is not free --
    # its R2 keeps the unclipped construct, which minimap2 chains for ~300x
    # longer than a resolved read (20k pairs: 1,720 vs 6 CPU-s), and at ~20%
    # of a library that would be nearly all of the alignment time. It stays in the statistics below; it is only not
    # written. Bulk keeps writing it unless told otherwise.
    if keep_incomplete is None:
        keep_incomplete = not config.is_single_cell
    demux = Demultiplexer(config, umi_min_pos=umi_min_pos, max_flank_edits=max_flank_edits)
    depth_keys = DepthKeys() if depth_keys_out else None
    stats: Counter = Counter({"usable_total": 0, "unusable_total": 0})
    # On a multi-species plate a dropped read can still name its reference:
    # the Round 1 tag carries the genome, and only some other slot failed. Counting
    # the dropped reads per genome (by the same lookup SPLIT_BY_GENOME uses)
    # lets each genome's read-fate figure show its own losses. A read whose
    # genome tag did not resolve goes to "undetermined", as it would there.
    genomes = {} if keep_incomplete else genome_lookup(config)

    with (
        open_fastq(r1_in) as h1_in,
        open_fastq(r2_in) as h2_in,
        open_fastq(r1_out, "wt") as h1_out,
        open_fastq(r2_out, "wt") as h2_out,
    ):
        for (name1, seq1, _p1, qual1), (name2, seq2, _p2, qual2) in zip(
            iter_fastq(h1_in), iter_fastq(h2_in)
        ):
            # Illumina headers carry a mate-specific comment after the first
            # space ("... 1:N:0:INDEX" vs "... 2:N:0:INDEX"), so only the read
            # ID may be compared.
            id1 = name1.split(maxsplit=1)[0]
            id2 = name2.split(maxsplit=1)[0]
            if id1 != id2:
                raise ValueError(
                    f"R1/R2 are not mates: {id1!r} vs {id2!r}. "
                    "The FASTQ files are mismatched or truncated."
                )

            slots, barcode_ends = demux.resolve_with_ends(seq1, seq2)
            fragment = config.fragment_from_slots(slots)

            # The UMI sits between its two flanks, after the cell barcodes.
            # Both halves of that matter: the flanks are short enough to match
            # by chance inside the barcode region, and a read whose triplet did
            # not resolve has no cell to attribute a molecule to. Requiring the
            # triplet costs 15 of 603 UMIs on a single-cell cDNA library, all of them on reads
            # that fail demultiplexing anyway.
            if demux.umi_extractor is not None and fragment.has_cell_barcode:
                hit = demux.umi_extractor.extract(
                    seq2, min_pos=demux.umi_floor(barcode_ends["R2"])
                )
                if hit is not None:
                    fragment.umi = hit.sequence
                    fragment.umi_start = hit.start

            origin = id1.split("::")[0]
            header = fragment.encode_header(origin)

            if fragment.is_valid:
                stats["usable_total"] += 1
                # Saturation keys, gathered here because this loop already has
                # both halves of a molecule's identity: the R1 start (which
                # genomic fragment) and the cell barcode (which cell). Read R1
                # alone they are indistinguishable -- two cells cut at the same
                # restriction site give byte-identical R1 starts -- and on
                # a two-genome single-cell library that accounted for 51.7% of apparent duplicates.
                if depth_keys is not None:
                    depth_keys.add(seq1, fragment.cell_identifier(library, sample_default)
                                   if config.is_single_cell else "", origin)
            else:
                stats["unusable_total"] += 1
                stats[f"incomplete={fragment.presence_string}"] += 1
                if not keep_incomplete:
                    stats["unusable_not_written"] += 1
                    if genomes:
                        genome = genome_for_barcode(fragment.barcode, config, genomes)
                        stats[f"not_written={genome or UNDETERMINED};"
                              f"{fragment.presence_string}"] += 1
                    continue

            h1_out.write(f"@{header}\n{seq1}\n+\n{qual1}\n")
            h2_out.write(f"@{header}\n{seq2}\n+\n{qual2}\n")

    for category, matcher in demux.matchers.items():
        if matcher.ambiguous_variants:
            stats[f"ambiguous_variants={category}"] = matcher.ambiguous_variants
    if depth_keys is not None:
        depth_keys.save(depth_keys_out)
        stats["depth_keys"] = len(depth_keys)
    return stats


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="epidex-demux",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description="Resolve MAbID barcodes and encode them into the read name.",
    )
    parser.add_argument("--r1-in", required=True)
    parser.add_argument("--r2-in", required=True)
    parser.add_argument("--r1-out", required=True)
    parser.add_argument("--r2-out", required=True)
    parser.add_argument("--config", required=True, help="Adapter configuration .txt")
    parser.add_argument("--library", required=True,
                        help="Experiment/library name; becomes the LY tag and the "
                             "LB field of every read group.")
    parser.add_argument("--sample-default",
                        help="SAMPLE value for fragments whose barcode carries no "
                             "sample attribute. Single-cell plates take it from "
                             "'Well to sample', so this only applies to bulk, where "
                             "it is the workbook's Sample field. Defaults to "
                             "--library.")
    parser.add_argument("--modality", choices=MODALITIES,
                        help="Accepted for a uniform module interface; not used.")
    parser.add_argument("--stats", help="Path to write a YAML statistics file")
    parser.add_argument("--depth-keys",
                        help="Write per-read saturation keys (.npz) for "
                             "epidex-depth. Only demultiplexed reads are "
                             "recorded: the curve then describes the usable "
                             "library rather than the flowcell.")
    parser.add_argument("--umi-min-pos", type=int, default=DEFAULT_UMI_MIN_POS)
    parser.add_argument("--max-flank-edits", type=int, default=None,
                        help="Substitutions tolerated in each UMI flank. Defaults "
                             "to the tag library's UMI_FLANK_MISMATCHES.")
    parser.add_argument("--allow-one-dpm", action="store_true",
                        help="Accept a fragment when at least one of its two DPMs "
                             "resolved. Set by the run, not by the adapter "
                             "config: an ALLOW_ONE_DPM line in the config is "
                             "overridden either way.")
    parser.add_argument("--keep-incomplete", action="store_true", default=None,
                        help="Write reads whose barcode did not resolve. By "
                             "default a single-cell kit drops them here, since "
                             "nothing after the aligner counts them, and bulk "
                             "keeps them.")
    args = parser.parse_args(argv)

    config = AdapterConfig.from_file(args.config)
    # The run decides, not the kit's config: whether to count a half-resolved
    # fragment is an analysis choice, like the ligation modes, and one source
    # for it means an old config carrying the key cannot switch it on quietly.
    config.allow_one_dpm = args.allow_one_dpm
    stats = run_demux(
        r1_in=args.r1_in,
        r2_in=args.r2_in,
        r1_out=args.r1_out,
        r2_out=args.r2_out,
        config=config,
        library=args.library,
        sample_default=args.sample_default or args.library,
        umi_min_pos=args.umi_min_pos,
        max_flank_edits=args.max_flank_edits,
        depth_keys_out=args.depth_keys,
        keep_incomplete=args.keep_incomplete,
    )

    if args.stats:
        import yaml

        with open(args.stats, "w") as handle:
            yaml.safe_dump(dict(stats), handle, default_flow_style=False)

    total = stats["usable_total"] + stats["unusable_total"]
    pct = 100 * stats["usable_total"] / total if total else 0.0
    print(f"{stats['usable_total']}/{total} reads usable ({pct:.2f}%)", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
