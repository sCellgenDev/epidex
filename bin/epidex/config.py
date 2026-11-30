"""Parser for the MAbID adapter-configuration file.

The format is the GuttmanLab SPRITE ``BarcodeIdentification`` config, extended
with MAbID directives smuggled in as comments so the original Java tool ignores
them::

    #@meta is_single_cell = 1
    #@MAbID TRIM_N_DPM_SUFFIX_BASES = 2
    #@tagmeta TAG1<TAB>101<TAB>SAMPLE<TAB>A
    READ1 = DPM
    READ2 = TAG3|SPACER|TAG2|SPACER|TAG1|SPACER|LIGTAG|SPACER|DPM
    SPACER = 7
    LAXITY = 6
    DPM<TAB>DPM6A1<TAB>TGGGTGTT<TAB>2

Reads are described by a *layout*: an ordered list of tag categories per mate,
with ``SPACER`` marking fixed-width gaps that are never captured.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path

from .core import KIT_RECORD_KEYS
from .core import (
    CELL_BARCODE_CATEGORIES,
    MISSING_ROUND_INDEX,
    NON_ENCODED_TAG_CATEGORIES,
    UMI_CONSTRUCT_CATEGORIES,
    NO_BARCODE,
    TAG_DELIMITER,
    TAG_MISSING_VALUE,
    UNWRITTEN_TAG_CATEGORIES,
    reverse_complement,
)

#: A position in a read layout: which mate, which tag category, and which
#: occurrence of that category within the mate (0-based).
TagSlot = tuple[str, str, int]


@dataclass
class Tag:
    """One barcode sequence the demultiplexer can recognise.

    ``num_mismatches`` may be declared as a literal integer or as ``auto`` /
    ``auto:max:N``. "auto" derives the tolerance from how far apart the tags in
    the category actually are, so barcode sets that are close together are not
    matched so loosely that they become ambiguous.
    """

    category: str
    name: str
    sequence: str
    num_mismatches: int
    auto_max: int | None = None   # set when declared auto; resolved after load

    def __len__(self) -> int:
        return len(self.sequence)


def parse_num_mismatches(text: str) -> tuple[int, int | None]:
    """Parse a NUM_MISMATCHES cell into (literal value, auto cap).

    ``"2"`` -> (2, None); ``"auto"`` -> (0, None-capped); ``"auto:max:2"`` -> (0, 2).
    """
    value = str(text).strip().lower()
    if not value.startswith("auto"):
        return int(value), None
    parts = value.split(":")
    if len(parts) == 1:
        return 0, 1 << 30
    if len(parts) == 3 and parts[1] == "max":
        return 0, int(parts[2])
    raise ValueError(f"Cannot parse NUM_MISMATCHES {text!r} (expected N, auto, or auto:max:N)")


def hamming(a: str, b: str) -> int:
    return sum(x != y for x, y in zip(a, b))


def _index_layout(layout: list[str], mate: str) -> list[TagSlot]:
    """Annotate each category in a layout with its occurrence index."""
    seen: Counter[str] = Counter()
    slots = []
    for category in layout:
        slots.append((mate, category, seen[category]))
        seen[category] += 1
    return slots


def _after_eq(line: str) -> str:
    return line.split("=", 1)[1].strip()


def _parse_bool(text: str) -> bool:
    lowered = text.strip().lower()
    if lowered in ("true", "t", "1", "yes"):
        return True
    if lowered in ("false", "f", "0", "no"):
        return False
    raise ValueError(f"Could not parse boolean {text!r}")


class TagMeta:
    """Maps a tag to its experimental meaning (SAMPLE, WELL, TARGET, GENOME)."""

    def __init__(self) -> None:
        self._by_tag: dict[tuple[str, str], dict[str, str]] = defaultdict(dict)
        self._categories: dict[str, set[str]] = defaultdict(set)

    def add(self, category: str, name: str, key: str, value: str) -> None:
        value = str(value)
        if not value or value == "*":
            return
        self._by_tag[(category, name)][key] = value
        self._categories[key].add(category)

    def categories_for(self, key: str) -> set[str]:
        """Tag categories that can carry this meta attribute."""
        return self._categories.get(key, set())

    def get(self, key: str, category: str, name: str | None) -> str | None:
        if name is None:
            return None
        return self._by_tag.get((category, name), {}).get(key)

    def has(self, key: str) -> bool:
        return key in self._categories

    def items(self):
        return self._by_tag.items()

    def __len__(self) -> int:
        return len(self._by_tag)


@dataclass
class FragmentTags:
    """The tags resolved for one read pair, plus the derived barcode/sample."""

    slots: dict[TagSlot, str | None]
    config: "AdapterConfig"
    umi: str | None = None
    umi_start: int | None = None

    def __post_init__(self) -> None:
        self.dpm = self._resolve_dpm() if self.config.allow_one_dpm else None

    def _resolve_dpm(self) -> str:
        """With allow_one_dpm the DPM may sit on either mate; take the first found."""
        for mate in ("R1", "R2"):
            value = self.slots.get((mate, "DPM", 0))
            if value is not None:
                return value
        return TAG_MISSING_VALUE

    @property
    def is_valid(self) -> bool:
        """True when every required tag was found (and, if UMI-based, the UMI too)."""
        for (_mate, category, _index), value in self.slots.items():
            if category == "DPM" and self.config.allow_one_dpm:
                continue
            if category in self.config.optional_tags:
                continue
            if value is None:
                return False
        # "At least one DPM" only means something where the layout has DPMs.
        # cDNA has none, so without this guard a run-wide allow_one_dpm would
        # reject every transcriptome read for lacking a DPM it never carries.
        has_dpm_slots = any(category == "DPM" for (_m, category, _i) in self.slots)
        if self.config.allow_one_dpm and has_dpm_slots and self.dpm == TAG_MISSING_VALUE:
            return False
        if self.config.has_umi and self.umi is None:
            return False
        return True

    @property
    def barcode(self) -> str:
        """The tag values, pipe joined, in layout order. Written to the BC tag.

        One field per slot of ``barcode_layout``, always, including under
        ALLOW_ONE_DPM; the LIGTAG (``UNWRITTEN_TAG_CATEGORIES``) has no field.
        ``fragment_from_barcode`` zips these values back onto
        ``barcode_layout``, so a barcode with fewer fields than the layout has
        slots does not merely lose the last one -- it shifts every value onto
        the wrong slot. ALLOW_ONE_DPM relaxes ``is_valid`` only; it does not
        change the barcode format, so ``ep`` keeps which mate carried the
        surviving ligation.
        """
        values = [v if v is not None else TAG_MISSING_VALUE
                  for (_m, category, _i), v in self.slots.items()
                  if category not in UNWRITTEN_TAG_CATEGORIES]
        return TAG_DELIMITER.join(values)

    @property
    def cell_barcode(self) -> str:
        """The three round barcodes that identify a cell, Round 1 first.

        Round tags are named by number (round digit, then the tag's index in
        two digits), so the cell barcode is the three names run together:
        Round 1 ``196``, Round 2 ``294``, Round 3 ``339`` -> ``196294339``.
        Every three digits are one round, and the first digit of each says
        which. A round that did not resolve is written as its round digit
        and ``..`` (``1962..339``), so the width and the decoding hold.

        Only the rounds the layout has are written: a bulk layout carries
        just the Round 3 tag, so a bulk barcode is that tag alone (``308``),
        not ``1..2..308``.

        Ordered by category rather than by position in the read: the layout
        walks the R2 construct in (TAG3, TAG2, TAG1) order, which is the order the
        rounds were sequenced, not the order they were ligated.

        A tag library naming its round tags (``Odd2Bo96``) instead of
        numbering them gets the ``|``-joined form of before 0.3.0.
        """
        by_category = {
            category: value
            for (_m, category, _i), value in self.slots.items()
            if category in CELL_BARCODE_CATEGORIES
        }
        if not by_category:
            return NO_BARCODE
        rounds = [(round_number, by_category[category])
                  for round_number, category in enumerate(CELL_BARCODE_CATEGORIES, start=1)
                  if category in by_category]
        if all(value is None or value.isdigit() for _r, value in rounds):
            return "".join(
                value if value is not None else f"{round_number}{MISSING_ROUND_INDEX}"
                for round_number, value in rounds
            )
        return TAG_DELIMITER.join(value or TAG_MISSING_VALUE for _r, value in rounds)

    @property
    def has_cell_barcode(self) -> bool:
        """Whether every cell-identifying slot resolved.

        A fragment without a complete triplet has no cell to belong to, so a
        UMI found on it names no molecule.
        """
        slots = [
            value
            for (_m, category, _i), value in self.slots.items()
            if category in CELL_BARCODE_CATEGORIES
        ]
        return bool(slots) and all(slots)

    def cell_identifier(self, library: str | None, sample: str | None) -> str:
        """The CB value: library, sample, then the three round barcodes.

        The first two fields are reserved for the library and the sample so a
        cell name is unique once matrices from several experiments are put side
        by side -- barcodes repeat across libraries, cells do not.
        """
        prefix = [library or TAG_MISSING_VALUE, sample or TAG_MISSING_VALUE]
        return TAG_DELIMITER.join(prefix + [self.cell_barcode])

    @property
    def presence_string(self) -> str:
        """Compact record of which tags were found, e.g. ``DPM,TAG3|.|TAG1``."""
        def render(mate: str) -> str:
            return TAG_DELIMITER.join(
                category if value not in (None, TAG_MISSING_VALUE) else TAG_MISSING_VALUE
                for (m, category, _i), value in self.slots.items()
                if m == mate
            )

        parts = f"{render('R1')},{render('R2')}"
        if self.config.has_umi:
            parts += "," + ("UMI" if self.umi is not None else TAG_MISSING_VALUE)
        return parts

    def meta_value(self, key: str, default: str | None = None) -> str | None:
        """Resolve a one-to-one meta attribute (SAMPLE, WELL, GENOME) for this fragment."""
        categories = self.config.tag_meta.categories_for(key)
        if not categories:
            return default
        found: str | None = None
        for (_m, category, _i), name in self.slots.items():
            if category not in categories:
                continue
            value = self.config.tag_meta.get(key, category, name)
            if value is not None and value != found:
                if found is not None:
                    raise ValueError(f"Conflicting {key} values: {found} and {value}")
                found = value
        return found if found is not None else default

    def target_pair(self) -> tuple[str | None, str | None]:
        """The two DPM ligations in order: R1's DPM first, then R2's.

        A set of targets cannot express this. Both ligations are real events,
        so a fragment whose two DPMs report the same epitope has two counts for
        it, and one whose DPMs disagree has one count for each -- and which DPM
        came first has to survive for the pair to mean anything.
        """
        dpms = sorted(
            (
                (mate, index, name)
                for (mate, category, index), name in self.slots.items()
                if category == "DPM"
            ),
            key=lambda entry: (entry[0], entry[1]),
        )
        targets = [
            self.config.tag_meta.get("TARGET", "DPM", name) if name else None
            for _mate, _index, name in dpms
        ]
        while len(targets) < 2:
            targets.append(None)
        return targets[0], targets[1]

    def sample(self, default: str | None = None) -> str | None:
        """Value for the sm tag: the sample this fragment belongs to.

        On a single-cell plate the sample is an attribute of the barcode ("Well
        to sample"); bulk has no plate, so the caller supplies the workbook's
        Sample field as the default.
        """
        if self.config.is_single_cell:
            return self.meta_value("SAMPLE", default=TAG_MISSING_VALUE)
        return self.meta_value("SAMPLE", default=default)

    def encode_header(self, origin_header: str) -> str:
        """Render the recoded QNAME consumed by BAM_TAGS_FROM_QNAME.

        Format::

            <original>::BC:<barcode>;OK:<0|1>;[R0:<n>;RX:<umi>;]

        Only what the read itself carries: the barcode, whether it resolved,
        and a cDNA read's UMI. Everything derived from them -- sample, cell
        id, library, modality -- is written by the tagger, from the same
        configuration, which keeps the name under the 254 characters SAM
        allows.
        """
        parts = [
            f"BC:{self.barcode}",
            f"OK:{1 if self.is_valid else 0}",
        ]
        if self.umi is not None:
            parts.append(f"R0:{self.umi_start}")
            parts.append(f"RX:{self.umi}")
        header = f"{origin_header}::" + ";".join(parts) + ";"
        if len(header) > MAX_QNAME_LENGTH:
            raise ValueError(
                f"read name of {len(header)} characters, over the {MAX_QNAME_LENGTH} SAM "
                f"allows: {header[:80]}... The barcode names in the kit's tag library "
                f"are too long for this read's original name.")
        return header


#: SAM's limit on a read name (QNAME), in characters.
MAX_QNAME_LENGTH = 254


@dataclass
class AdapterConfig:
    """Everything the demultiplexer and taggers need to interpret a library."""

    path: Path | None = None
    read1_layout: list[str] = field(default_factory=list)
    read2_layout: list[str] = field(default_factory=list)
    tags: list[Tag] = field(default_factory=list)
    meta: dict[str, str] = field(default_factory=dict)
    tag_meta: TagMeta = field(default_factory=TagMeta)
    spacer_length: int = 6
    laxity: int = 6
    allow_one_dpm: bool = False
    trim_n_dpm_suffix_bases: int = 0
    optional_tags: set[str] = field(default_factory=set)
    before_umi_sequence: str | None = None
    #: The RPM: the RNA primer marker that follows the UMI on cDNA R2.
    rpm_sequence: str | None = None
    umi_length: int | None = None
    #: Substitutions tolerated in each UMI flank, counted separately for the
    #: leading and trailing one. Declared with the rest of the chemistry rather
    #: than left as a default, the same way tags declare NUM_MISMATCHES.
    umi_flank_mismatches: int = 1

    # -- derived -----------------------------------------------------------

    @property
    def indexed_layout(self) -> list[TagSlot]:
        """Every capturing slot across both mates, in order. SPACER excluded."""
        slots = _index_layout(self.read1_layout, "R1") + _index_layout(self.read2_layout, "R2")
        return [s for s in slots if s[1] not in NON_ENCODED_TAG_CATEGORIES]

    @property
    def barcode_layout(self) -> list[TagSlot]:
        """The slots of the BC tag, in order: ``indexed_layout`` without the
        categories the demultiplexer matches but BC does not carry (LIGTAG).
        Every reader of BC zips its fields onto this."""
        return [s for s in self.indexed_layout if s[1] not in UNWRITTEN_TAG_CATEGORIES]

    def kit_record(self) -> dict:
        """Kit, kit version and tag library this config was generated from,
        plus the pipeline version: recorded in every BAM, matrix and report."""
        from . import __version__

        record = {key: self.meta.get(key, "") for key in KIT_RECORD_KEYS}
        record["pipeline_version"] = __version__
        return record

    @property
    def is_single_cell(self) -> bool:
        return _parse_bool(self.meta.get("is_single_cell", "False"))

    @property
    def has_umi(self) -> bool:
        return self.before_umi_sequence is not None and self.rpm_sequence is not None

    @property
    def categories(self) -> set[str]:
        return {tag.category for tag in self.tags}

    def tags_in(self, category: str) -> list[Tag]:
        return [tag for tag in self.tags if tag.category == category]

    def adapter_prefix_length(
        self, mate: str, barcodes: dict | None = None
    ) -> int:
        """Ligated adapter at the 5' end of ``mate`` ("R1" or "R2"), in bases.

        The aligner soft-clips this block, and only clip *beyond* it is genome
        that failed to align. The two mates carry very different blocks: R1 has
        just the DPM (typically 10 bp with its trailing bases), while R2 carries
        the whole combinatorial barcode stack (~90 bp here). Using one number
        for both puts every R2 cut site tens of bases off its restriction site,
        which shows up as a wall of RR=no_motif_nearby on R2.

        **The block is not one number even for one mate.** The Round 3 (TAG3)
        barcodes come in four lengths (9-12), so a read's own stack is 86 to 89 bases
        depending on which it carries. Pass
        ``barcodes`` -- the resolved slots for that read, as
        :class:`FragmentTags` holds them -- and each slot is measured by the tag
        it actually got. Without it, every slot is measured by the longest tag
        in its category, which is right only for the quarter of reads carrying
        the longest Y.

        A slot that did not resolve falls back to the category maximum: an
        unknown barcode still occupied its space on the read.
        """
        layout = self.read1_layout if mate == "R1" else self.read2_layout
        resolved = self._barcode_lengths(mate, barcodes)
        length = 0
        counts: dict[str, int] = {}
        for category in layout:
            if category in NON_ENCODED_TAG_CATEGORIES:
                length += self.structural_width(category)
                continue
            index = counts.get(category, 0)
            counts[category] = index + 1
            found = resolved.get((category, index))
            length += found if found is not None else max(
                (len(t.sequence) for t in self.tags_in(category)), default=0)
        if "DPM" in layout:
            # The A-tailing step leaves fixed bases immediately after the DPM.
            length += self.trim_n_dpm_suffix_bases
        return length

    def structural_width(self, category: str) -> int:
        """Bases a non-capturing layout token occupies on the read.

        SPACER is the configured gap. The UMI construct tokens take their width
        from the UMI settings: declaring them in the layout is what makes an
        adapter length cover the whole R2 construct instead of stopping at the
        barcode triplet, which on the cDNA kit left 38 bases unaccounted for.
        """
        if category == "SPACER":
            return self.spacer_length
        if category == "BEFORE_UMI_SEQUENCE":
            return len(self.before_umi_sequence or "")
        if category == "UMI":
            return self.umi_length or 0
        if category == "RPM":
            return len(self.rpm_sequence or "")
        return 0

    def every_barcode_combination(self, mate: str) -> list[dict]:
        """One slot mapping per distinct tag length in each of `mate`'s slots.

        Enough to report the range of adapter lengths a library can produce
        without enumerating the whole barcode space, which is 96^3 here.
        """
        layout = self.read1_layout if mate == "R1" else self.read2_layout
        shortest, longest = {}, {}
        counts: dict[str, int] = {}
        for category in layout:
            if category in NON_ENCODED_TAG_CATEGORIES:
                continue
            index = counts.get(category, 0)
            counts[category] = index + 1
            tags = self.tags_in(category)
            if not tags:
                continue
            by_length = sorted(tags, key=lambda t: len(t.sequence))
            shortest[(mate, category, index)] = by_length[0].name
            longest[(mate, category, index)] = by_length[-1].name
        return [shortest, longest]

    def _barcode_lengths(self, mate: str, barcodes: dict | None) -> dict:
        """Length of the tag in each of ``mate``'s slots, where it resolved."""
        if not barcodes:
            return {}
        by_name = {(tag.category, tag.name): len(tag.sequence) for tag in self.tags}
        lengths = {}
        for slot, value in barcodes.items():
            slot_mate, category, index = slot
            if slot_mate != mate or value is None:
                continue
            found = by_name.get((category, value))
            if found is not None:
                lengths[(category, index)] = found
        return lengths

    # -- I/O ---------------------------------------------------------------

    @classmethod
    def from_file(cls, path: str | Path) -> "AdapterConfig":
        config = cls(path=Path(path))
        with open(path) as handle:
            for raw in handle:
                config._consume_line(raw)
        config._resolve_auto_mismatches()
        config._validate()
        return config

    def _consume_line(self, raw: str) -> None:
        line = raw.rstrip("\n")

        if line.startswith("#@MAbID"):
            setting = line.removeprefix("#@MAbID").split("#")[0].strip()
            key = setting.split("=", 1)[0].strip()
            value = _after_eq(setting)
            if key == "ALLOW_ONE_DPM":
                self.allow_one_dpm = _parse_bool(value)
            elif key == "OPTIONAL_TAGS":
                self.optional_tags = {t.strip() for t in value.split(",") if t.strip()}
            elif key == "BEFORE_UMI_SEQUENCE":
                self.before_umi_sequence = value
            elif key in ("RPM", "AFTER_UMI_SEQUENCE"):
                # AFTER_UMI_SEQUENCE named the position rather than the thing.
                # Still read, so a config generated before the rename loads.
                self.rpm_sequence = value
            elif key == "UMI_LENGTH":
                self.umi_length = int(value)
            elif key == "UMI_FLANK_MISMATCHES":
                self.umi_flank_mismatches = int(value)
            elif key == "TRIM_N_DPM_SUFFIX_BASES":
                self.trim_n_dpm_suffix_bases = int(value)
            else:
                raise ValueError(f"Unknown MAbID setting {key!r} in {self.path}")
            return

        if line.startswith("#@tagmeta"):
            parts = line.split(" ", 1)[1].split("\t")
            if len(parts) != 4:
                raise ValueError(f"Malformed #@tagmeta line: {line!r}")
            self.tag_meta.add(*parts)
            return

        if line.startswith("#@meta"):
            key, _, value = line.split(" ", 1)[1].partition("=")
            self.meta[key.strip()] = value.strip()
            return

        if line.startswith("#") or not line.strip():
            return

        if line.startswith("READ1"):
            self.read1_layout = _after_eq(line).split("|")
        elif line.startswith("READ2"):
            self.read2_layout = _after_eq(line).split("|")
        elif line.startswith("LAXITY"):
            self.laxity = int(_after_eq(line))
        elif line.startswith("SPACER"):
            self.spacer_length = int(_after_eq(line))
        else:
            parts = line.strip().split("\t")
            if len(parts) == 4:
                category, name, sequence, mismatches = parts
                literal, auto_max = parse_num_mismatches(mismatches)
                self.tags.append(
                    Tag(category, name, sequence.upper(), literal, auto_max=auto_max)
                )

    def _resolve_auto_mismatches(self) -> None:
        """Turn ``auto`` tolerances into concrete mismatch budgets.

        A barcode set can only be corrected unambiguously up to
        ``floor((d_min - 1) / 2)`` substitutions, where ``d_min`` is the
        smallest Hamming distance between any two tags of the same length in
        the category. The declared ``max`` caps that.
        """
        for category in {t.category for t in self.tags if t.auto_max is not None}:
            tags = self.tags_in(category)
            by_length: dict[int, list[Tag]] = {}
            for tag in tags:
                by_length.setdefault(len(tag.sequence), []).append(tag)

            budgets = {}
            for length, group in by_length.items():
                if len(group) < 2:
                    budgets[length] = None       # nothing to confuse it with
                    continue
                d_min = min(
                    hamming(a.sequence, b.sequence)
                    for i, a in enumerate(group)
                    for b in group[i + 1 :]
                )
                budgets[length] = (d_min - 1) // 2

            for tag in tags:
                if tag.auto_max is None:
                    continue
                budget = budgets[len(tag.sequence)]
                tag.num_mismatches = tag.auto_max if budget is None else min(budget, tag.auto_max)

    def _validate(self) -> None:
        """Fail loudly on configs the demultiplexer could not act on."""
        if not self.read1_layout and not self.read2_layout:
            raise ValueError(f"{self.path}: neither READ1 nor READ2 defines a layout")

        # A layout may name the UMI construct to document the read structure,
        # but only if the settings that give those tokens a width are present --
        # otherwise the layout claims bases the adapter length would not count.
        structural = {c for c in self.read1_layout + self.read2_layout
                      if c in UMI_CONSTRUCT_CATEGORIES}
        for category in sorted(structural):
            if self.structural_width(category) == 0:
                raise ValueError(
                    f"{self.path}: layout declares {category} but it has no width; "
                    f"set BEFORE_UMI_SEQUENCE, UMI_LENGTH and RPM"
                )

        declared = {c for c in self.read1_layout + self.read2_layout} - NON_ENCODED_TAG_CATEGORIES
        available = self.categories
        missing = declared - available
        if missing:
            raise ValueError(
                f"{self.path}: layout references {sorted(missing)} but no tags of those "
                f"categories are defined (have: {sorted(available)})"
            )

        for category in declared:
            lengths = {len(t.sequence) for t in self.tags_in(category)}
            if not lengths:
                continue
            # Variable-length categories are legal (TAG3 tags are 9-12 nt) but the
            # matcher has to try every length, so make that visible.
            if len(lengths) > 1:
                self.meta.setdefault("_variable_length_categories", "")
                current = {c for c in self.meta["_variable_length_categories"].split(",") if c}
                self.meta["_variable_length_categories"] = ",".join(sorted(current | {category}))

    def fragment_from_slots(self, slots: dict[TagSlot, str | None]) -> FragmentTags:
        return FragmentTags(slots=slots, config=self)


def readthrough_sequence(config: AdapterConfig) -> str | None:
    """The R2 construct that reads back into cDNA R1 on a short insert.

    It is the reverse complement of the ``RPM``: R1 runs
    past the insert and meets that sequence from the opposite strand. Derived
    from the library's own configuration so it cannot drift from the chemistry.

    Returns None for a library with no UMI, as a gDNA library has.
    """
    if not config.rpm_sequence:
        return None
    return reverse_complement(config.rpm_sequence)


def dpm_readthrough_sequences(config: AdapterConfig) -> list[tuple[str, str]]:
    """R1 3' read-through probes for a genomic library, as (name, sequence).

    A short genomic insert lets R1 run past it into the construct ligated at the
    far (R2) end. The first thing it meets there is the reverse complement of
    the second DPM, so trimming at that sequence removes the DPM and everything
    downstream of it.

    Only DPMs carrying a TARGET are used -- those are the antibodies the
    workbook actually declares in its "DPM to target" sheet. Including the
    undeclared ones would trim on 8-mers that the library never contained.

    The DPM is deliberately not 5'-trimmed: the cut-site distance is recovered
    from its soft clip.
    """
    if not config.read2_layout or config.read2_layout[-1] != "DPM":
        return []
    return [
        (tag.name, reverse_complement(tag.sequence))
        for tag in config.tags_in("DPM")
        if config.tag_meta.get("TARGET", "DPM", tag.name)
    ]


def main(argv: list[str] | None = None) -> int:
    """Print one derived property of an adapter configuration."""
    import argparse

    parser = argparse.ArgumentParser(
        prog="epidex-adapterinfo",
        description="Report a derived property of an adapter configuration.",
    )
    parser.add_argument("--config", required=True)
    parser.add_argument("--field", required=True,
                        choices=("readthrough", "dpm_readthrough"))
    args = parser.parse_args(argv)

    config = AdapterConfig.from_file(args.config)
    if args.field == "readthrough":
        value = readthrough_sequence(config)
        if value:
            print(value)
        return 0

    # One "name\tsequence" per line. Reported by epidex-adapters rather
    # than trimmed: see dpm_readthrough_sequences.
    for name, sequence in dpm_readthrough_sequences(config):
        print(f"{name}\t{sequence}")
    return 0
