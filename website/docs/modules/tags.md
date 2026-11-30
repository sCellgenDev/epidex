# SAM tag reference

Every tag the pipeline writes to a tagged BAM, and every value of `RR`.

---

## Identity

Written by `TAG_CHUNK` from the barcode `DEMUX` encoded into the read name,
and from the workbook.

<div class="io-table" markdown>

| Tag | Meaning |
|---|---|
| `LB` | Library / experiment, from the workbook's `Experiment` field |
| `dt` | Modality: `gDNA` or `cDNA` |
| `sm` | Sample. From `Well to sample` on a plate, from the workbook's `Sample` in bulk |
| `we` | Well (`A1`-`H12`), the plate position the Round 1 barcode names, where the kit has a plate |
| `CB` | Cell identity: `library\|sample\|196294339`. The cell barcode is the three round tags run together, Round 1 first, three digits each: the round, then the tag's index (`196` = Round 1 tag 96). A round that did not resolve is its round digit and `..` (`1962..339`), so the width and the decoding hold. **Single cell only**; bulk has no cells |
| `RX` | UMI. cDNA only, cut out by offset from its two fixed flanks |
| `R0` | Where in R2 the UMI starts. cDNA only |
| `BC` | The resolved barcode, DPMs included, in read order: `DPM6C12\|339\|294\|196\|DPM6C12` (bulk: `DPM6C12\|308\|DPM6C12`). The LIGTAG is matched but not written: it is one constant sequence |
| `OK` | `1` when every barcode slot resolved, `0` otherwise. `BC`, `OK`, `RX` and `R0` travel in the read name from `DEMUX` and are made tags by `epidex-bamtags` |
| `ep` | Epitope **pair**, `_`-joined, in ligation order — see [below](#ep-the-ligation-pair) |
| `GN` | Assigned gene id. cDNA only |
| `gn` | Assigned gene name. cDNA only |

</div>

!!! important "The separator is `|`, and that is deliberate"

    The tag libraries' legacy names contain underscores of their own
    (`NYBot56_Stg`), and sample names may too, so a `_`-separated `CB` or `BC`
    could not be split back into its parts. `|` is used for the barcode fields, `__` between the
    fields of a filename, and `_` only inside the `ep` pair — where the
    constraint is enforced the other way round, by forbidding `_` in an
    antibody target name.

---

## The cut site

<div class="io-table" markdown>

| Tag | Meaning |
|---|---|
| `DS` | The assigned restriction cut site, the genomic coordinate. A read can carry it and still be rejected (qcfail with an `RR`, e.g. `mate_no_motif_nearby`): a cut site counts only on a read that is not qcfail |
| `oD` | Signed distance in bp from the read to that site. **`0` is the expected value**: 98.2% of countable fragments, `\|oD\| <= 4` for 99.5% |
| `RZ` | Which restriction motif the site matched — `AGCT` (AluI) or `TGCA` (HpyCH4V) |

</div>

Colour by `RZ` in IGV to see the two enzymes in separate colours.

`oD` is the chemistry checking the software's work: a correctly placed,
correctly clipped ChromaPlex read starts **at** a cut site, because that is how the
fragment was made. A read whose `oD` falls outside
`[-motif_upstream, +motif_downstream]` gets `RR=no_motif_nearby`.

---

## Pair topology

<div class="io-table" markdown>

| Tag | Meaning |
|---|---|
| `mT` | Mate topology: `cis` (same contig), `trans` (different contigs), `single` (single-end, or no mate) |
| `mc` | Mate contig |
| `mD` | Mate distance, when `cis` |
| `fL` | Fragment length. **`0` is a sentinel**, not a measurement: set for religated pairs (beyond `max_fragment_length`), trans pairs, and single-end reads |
| `cM` | Whether **this** mate is the one that counts for the fragment. Exactly one mate per fragment carries it, so a paired run does not count a fragment twice |

</div>

!!! note "The proper-pair flag is never used as a filter"

    A religated pair mapping to two distant loci is real signal — that is
    Hi-C-like religation during DPM or adapter ligation, not an artefact. Such
    pairs are tagged with their topology and **kept**.

---

## Duplicates and rescue

<div class="io-table" markdown>

| Tag | Meaning |
|---|---|
| `ri` | Rank within its duplicate group. **`0` is the kept read**; everything above it also carries the duplicate flag |
| `mR` | This read was placed by the **pair constraint**, not by the aligner alone. `tie` or `better`. Absent unless `rescue_cis_ties` is on and this pair was moved |
| `mQ` | The margin behind that placement, in alignment score, capped at 255. Absent unless `mR` is present |

</div>

A read's rank is how many of its group came before it in a coordinate-sorted
stream, so it is stamped on arrival and nothing is buffered.

<div class="io-table" markdown>

| `mR` | |
|---|---|
| `tie` | The cis reading scores exactly what the aligner's own placement scored |
| `better` | It scores strictly higher. minimap2 picks the primary at the chaining stage and the final alignment score can reorder them, so the emitted placement is sometimes not the best available. Rare: 0.4% of hg38 trans pairs, 0.7% of axolotl's |

</div>

<div class="io-table" markdown>

| `mQ` | |
|---|---|
| `0` | The pair sits equally well in two different places. 70.4% of axolotl rescues, 16.2% of hg38's |
| `50` | The `rescue_min_margin` default, chosen from the `oD` calibration |
| `255` | Nothing else can hold this pair. 38.0% of hg38 rescues, 3.0% of axolotl's |

</div>

```bash
samtools view -e '![mR]' ...       # exclude everything the rescue moved
samtools view -e '[mQ] >= 50' ...  # keep only the confident rescues
```

---

## `RR`: why a read is not counted

A read carrying `RR` **also has the QC-fail flag set**, and every consumer of a
tagged BAM filters on that flag rather than on the reason — one predicate, so
two tools cannot disagree about how many reads a BAM contains. The reason is
kept for diagnosis, and counted per epitope in the tagstats.

<div class="io-table" markdown>

| `RR` | Meaning |
|---|---|
| `barcode_incomplete` | At least one barcode did not resolve |
| `umi_missing` | Every barcode resolved, but the kit declares a UMI and none was found between the flanks |
| `low_mapq` | Below `mapq_threshold`. Not applied to an `mR` read when `rescue_passes_mapq` is on |
| `no_motif_nearby` | No restriction site within the `oD` window |
| `mate_no_motif_nearby` | `pe` with `require_mate_cut_site`: this mate is on a site, its partner was tested and is not |
| `splice_evidence` | An `N` in the CIGAR of a **gDNA** read — transcript contamination |
| `no_gene` | A cDNA read that overlaps no annotated gene |

</div>

### `umi_missing` is worth watching on its own

These reads have a complete cell triplet and map perfectly well, and it is not a
demultiplexing failure. Looking at where the UMI should be:

```text
expected   ... TAG1  GTTTGACTTG  [10 bp random]      CTGACGCTAAGTGCTGAT
observed   ... TAG1  TTGACTTG    TCATGTCTT ...
                                 ^^^^^^^^^ the gDNA LIGTAG
```

**65.2% of them carry the gDNA LIGTAG exactly where the UMI cassette belongs.**
In reads that *do* have a UMI the same position is genuinely random (`TTTTTT`,
`TTTATT`, `TTTTGT`, each ≤0.3%). These are gDNA molecules amplified into the
cDNA pull-down: same cells, so every barcode resolves, but gDNA R2 architecture,
so there is no UMI cassette to find. The reciprocal test on R1 is negative — a
DPM at the R1 start appears in 0.1% of them — so the carry-over is visible on R2
only.

They are **not counted**. A gDNA fragment in a transcript matrix is not a lost
UMI, it is the wrong molecule, and keeping it would import chromatin signal into
the RNA modality. They are flagged rather than dropped: present in full in the
merged tagged BAM, excluded from everything that counts, and **counted
separately from `barcode_incomplete`** in the tagstats — which is the point. The
two used to share one name, and the carry-over rate was invisible inside a
number that also included reads whose barcodes genuinely failed.

On the gDNA + cDNA test library, 44.7% of the cDNA library is `umi_missing`. The per-library
fraction is a direct read-out of how much gDNA came across in the pull-down.

---

## `ep`: the ligation pair

A fragment carries **two** DPM ligations, and `ep` names both, in order, with
the DPM from R1 first.

<div class="io-table" markdown>

| Value | Meaning |
|---|---|
| `H3K9me3_H3K27me3` | The two DPMs reported different epitopes — **heterotone** |
| `H3K27ac_H3K27ac` | Both DPMs reported the same epitope — **homotone** |
| `H3K4me3_None` | Only the first DPM resolved — one ligation, not two |
| `RNA` | cDNA, which carries no DPM and so no pair |

</div>

The order is **not sorted**. Which DPM ligated first is an observation, and
sorting would discard it. It also keeps `H3K27ac_H3K27ac` distinguishable from
`H3K4me3_None`, which a *set* of targets could not — under the previous tag a
half-resolved fragment was counted twice for the epitope it did resolve.

!!! danger "Antibody target names must not contain `_`"

    It is the pair separator. No kit shipped here uses one.

---

## Tag naming, and one that cost real data

`LB`, `CB`, `RX` and `BC` are the **SAM spec's own** tags for library, cell
identifier, UMI and barcode, used for their intended meaning — so the
single-cell ecosystem (snapatac2, sinto, ArchR) finds them where it expects
them. Everything the pipeline defines itself is **lowercase** (`sm`, `ep`, `we`,
`dt`, `gn`, `oD`, `cM`, `mT`, `mc`, `mD`, `ri`, `fL`, `mR`, `mQ`), which is the
space the spec reserves for local use. Six uppercase tags that are not in the
spec remain: `DS`, `RZ`, `RR`, `GN`, `OK` and `R0`.

!!! danger "`SM` is a reserved SAM tag"

    It means *template-independent mapping quality*. An earlier version carried
    the **sample** there — and while it did, `samtools fixmate` silently
    stripped it from every unmapped record, treating it as an alignment score.

    Every tag above has since been checked against `samtools fixmate` and
    survives.

---

## There are no read groups

`@RG` described library, sample and epitope, all of which are per-read tags
(`LB`, `sm`, `ep`) that the pipeline's own splitting already uses. The header
entries were duplicated metadata and the `RG:Z:` string was repeated on every
record.

Dropping them also removed a whole extra pass over the BAM: the tagger used to
scan the entire file once before tagging, purely to collect the `@RG` entries,
because SAM wants a read group declared before any record cites it and the
header is written when the output is opened.

Coverage tracks are exported per sample and epitope, which is what a genome
browser actually needs.
