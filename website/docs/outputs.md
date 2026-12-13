# Outputs

```
<outdir>/
├── outs/
│   └── <genome>/                     hg38, mm10, ... one directory per reference
│       ├── bam/
│       │   ├── <library>.gDNA.tagged.bam(+.csi)   make_tagged_bam (off by default)
│       │   ├── <library>.cDNA.tagged.bam(+.csi)   make_tagged_bam
│       │   └── split/                split_outputs = true (the default)
│       ├── bigwig/                   make_bigwigs; plus the mappability track
│       ├── cells/                    the cell whitelists
│       ├── fragments/                make_fragments; single-cell
│       ├── h5ad/                     make_h5ad
│       ├── h5mu/                     make_h5mu
│       ├── loom/                     make_loom
│       │   └── split/                split_outputs = true (the default)
│       ├── stores/                   make_fragment_store (off by default): <library>.fragments.parquet
│       │                             + <library>.cells.parquet
│       └── mtx/                      make_mtx (off by default)
├── reference/                        in-silico digest, per reference
├── report/                           make_report (off by default): <experiment>-<genome>.html per
│                                     reference, render.log
├── report_cache/                     make_report: the report's precomputed pieces; its tornado/ data
│                                     is removed after the render unless keep_intermediates, the
│                                     section and figure caches stay for re-renders
├── statistics/
│   ├── *.tagstats.yaml
│   ├── *.readstats.csv               make_readstats
│   ├── *.mappability.yaml            mappability (off by default)
│   ├── <experiment>-<genome>.cells.tsv.gz   make_report: the report's cell call
│   ├── adapter_clip/
│   ├── adapters/                     adapter_scan_reads > 0
│   ├── barnyard/                     wells with several genomes: species call per barcode
│   ├── cells/<genome>/
│   ├── chemistry/                    make_library_profile
│   ├── cis_rescue/                   rescue_cis_ties, gdna_read_mode = 'pe'
│   ├── demultiplexing/
│   ├── fragment_lengths/
│   ├── fragments/
│   ├── genome_split/                 more than one reference
│   ├── library_depth/                make_library_depth
│   ├── loom/<genome>/
│   ├── matrices/
│   ├── read_fate/                    make_readstats
│   └── split_by_epitope/
├── pipeline_info/
│   ├── params.json
│   ├── software_versions.yml
│   ├── kit.yml                       the kit record
│   ├── execution_{trace.txt,report.html,timeline.html}
│   ├── adapter_configs/
│   ├── workbook_params.json          epidex run: what the workbook set
│   ├── workbook_limits.config        epidex run: the Site sheet's ceilings, when it sets any
│   └── report_settings.yml           epidex run: the Report sheet
└── adapter_trimming/                 publish_trimming_logs (off by default)
```

The genome and the modality are carried by the path or by a dotted qualifier on
the tagged BAMs — never repeated as filename fields. Derived files are named:

```
<experiment>__<sample>__<epitope>__<ligation>.<ext>
```

Per-library files — the tagged BAMs and their statistics — are named after the
library, which is the experiment: `<experiment>.gDNA.tagged.bam`,
`<experiment>__gDNA__<genome>.tagstats.yaml`. When an experiment has several
libraries of one modality (a bulk workbook with several samples), the sample
joins the name so they stay apart: `<experiment>__<sample>.gDNA.tagged.bam`,
`<experiment>__<sample>__gDNA__<genome>.tagstats.yaml`. That is what
`<library>` stands for on this page. Statistics computed before reads have a
genome (demultiplexing, genome split, adapter scan, library depth) are named
`<library>__<modality>` without one.

In the experiment and sample names, characters other than letters, digits and
underscores become dashes (`µ` becomes `u`);
the four fields are separated by double underscores, so a single underscore
inside a name is unambiguous. The transcriptome uses `RNA` in the epitope
position and `all` as its ligation, giving e.g.
`EXP001__sampleA__RNA__all.h5ad`.

## The main outputs

**`bam/<library>.<modality>.tagged.bam`** (`make_tagged_bam`, off by default)
— every read of the library routed to this reference, aligned or not, with cut
site, epitope, sample, mate topology and fragment length in its tags, and
duplicates marked. Indexed as `.csi` by default (`bam_index`). Everything else
is made from the same reads, one range of the library at a time, so nothing
waits for this file and it is only written when asked for: it is the one to
keep when you want every read, the ones the split drops included. The split
BAMs below carry the same tags.

Notable tags:

| Tag | |
|---|---|
| `LB` | library / experiment, from the workbook's `Experiment` field |
| `sm` | sample — from `Well to sample` on a plate; in bulk, from `Sample`, or from the sample's row or column when the workbook lists several |
| `we` | plate well (`A1`–`H12`) of the Round 1 tag, where the kit has a plate |
| `CB` | cell identity: `library\|sample\|196294339`. The cell barcode is the three round tags run together, Round 1 first, three digits each: the round, then the tag's index in that round (`196` = Round 1 tag 96, `294` = Round 2 tag 94, `339` = Round 3 tag 39). A round that did not resolve reads `2..`. Single-cell only; bulk has no cells. Before 0.3.0: `library\|sample\|Odd2Bo96\|Even2Bo94\|NYBot39_Stg` |
| `RX` | UMI (cDNA) |
| `BC` | the resolved barcode, DPMs included, in read order with the same round names: `DPM6C12\|339\|294\|196\|DPM6C12`. The LIGTAG is matched (a read without it fails demultiplexing, and it places the R2 DPM) but not written: it is one constant sequence. The tag libraries' `LEGACY_NAME` column maps the numbers to the lab's oligo names (`196` = `Odd2Bo96`), for reference only |
| `ep` | epitope pair, `_`-joined, in ligation order (see below) |
| `DS` | assigned restriction cut site. A read can carry it and still be rejected (qcfail with an `RR`, e.g. a mate failed for its partner, `RR=mate_no_motif_nearby`): a cut site counts only on a read that is not qcfail |
| `oD` | distance from the read to that cut site |
| `RZ` | which restriction motif the cut site matched |
| `RR` | rejection reason, when the read was not usable (see below) |
| `GN` / `gn` | gene id and gene name (cDNA) |
| `cM` | whether this mate is the one that counts for the fragment |
| `ri` | rank within its duplicate group (`0` is the kept read) |
| `mT` | mate topology: `cis`, `trans` or `single` |
| `mc` / `mD` | mate contig and mate distance |
| `fL` | fragment length; `0` for religated or single-end (a single-end fragment file uses the read's aligned span instead) |
| `mR` | this read was placed by the pair constraint, not by the aligner alone (see below). Absent otherwise |
| `mQ` | the margin behind that placement. Absent unless `mR` is present |

### `mR` and `mQ`: reads placed by their mate

Present only when `rescue_cis_ties` is on, and only on the pairs it moved.
What follows is the tag reference ([The cis rescue](dev/rescue.md) explains the
stage in full).

`trans` says the aligner put a fragment's two mates on different contigs. Where
a mate has another alignment scoring at least as well as the one that won, that
choice was not forced by the sequence; if such alignments of both mates share a
contig, neither was the `trans` call. `RESCUE_CIS` re-aligns those pairs, takes
the best cis reading that costs no alignment score, and — if it is unambiguous
— **moves the records onto it**, before the tagger runs. So the rescue reaches
the cut sites, the duplicate ranks, the coverage tracks and the matrices, not
only the statistics.

| `mR` | |
|---|---|
| `tie` | the cis reading scores exactly what the aligner's own placement scored |
| `better` | it scores strictly higher. minimap2 picks the primary at the chaining stage and the final alignment score can reorder them, so the emitted placement is sometimes not the best available. Rare: 4.7% of hg38 rescues, 2.9% of AmexG's |

`mQ` is the **margin**: how far the winning reading beats the best rival
reading of the same pair, in alignment score, capped at 255 (also the value
when nothing rivals it). It is the pair-aware analogue of MAPQ — **higher means
more confident**, and `rescue_min_margin` (default 50) is the floor below which
a pair is left as `trans`.

| `mQ` | |
|---|---|
| `0` | the pair sits equally well in two different places. 70.4% of axolotl candidate rescues, 16.2% of hg38's — rejected at any default |
| `50` | the `rescue_min_margin` default, set from an `oD` calibration ([The cis rescue](dev/rescue.md)) |
| `255` | nothing else can hold this pair |

A rescued read skips the MAPQ filter: MAPQ reflects how many equally good
placements a mate has, and the pair constraint is what resolves between them. It does **not** skip the
cut-site test: with no `AGCT`/`TGCA` at the new position it is still failed as
`no_motif_nearby`, which is what makes `oD` an independent check on the
placement.

To exclude rescued reads, filter on the tag: `samtools view -e '![mR]' ...`;
to keep only the most confident, `-e '[mQ] >= 255'`. One caveat on reproducing
an unrescued analysis this way: on single-cell data ~0.0015% of *untouched*
reads carry a different PCR-duplicate bit, because duplicate status is a group
property and relocating reads re-ranks the groups they join or leave.

### `RR`: why a read is not counted

A read carrying `RR` also has the QC-fail flag set, and every consumer of a
tagged BAM filters on that flag rather than on the reason — one predicate, so
two tools cannot disagree about how many reads a BAM contains. The reason is
kept for diagnosis, and counted per epitope in the tagstats.

| `RR` | |
|---|---|
| `barcode_incomplete` | at least one barcode did not resolve |
| `umi_missing` | every barcode resolved, but the kit declares a UMI and none was found between the flanks |
| `low_mapq` | mapped, but below `mapq_threshold` |
| `no_motif_nearby` | no restriction site within the `oD` window |
| `mate_no_motif_nearby` | `pe` with `require_mate_cut_site`: this mate is on a site, its partner was tested and is not |
| `splice_evidence` | an `N` in the CIGAR of a **gDNA** read — transcript contamination |
| `no_gene` | a cDNA read that overlaps no annotated gene |

`umi_missing` is worth watching on its own: these reads have a complete cell
triplet and map perfectly well, and most of them carry the gDNA LIGTAG exactly
where the UMI cassette belongs. They are gDNA molecules amplified into the cDNA
pull-down, and the fraction is a direct measure of how much crossed over. See
[configuration.md](configuration.md#reads-with-a-perfect-triplet-and-no-umi-umi_missing).

### `ep`: the ligation pair

A fragment carries **two** DPM ligations, and `ep` names both, in order, with
the DPM from R1 first:

| Value | Meaning |
|---|---|
| `H3K9me3_H3K27me3` | the two DPMs reported different epitopes (heterotone) |
| `H3K27ac_H3K27ac` | both DPMs reported the same epitope (homotone) |
| `H3K4me3_None` | only the first DPM resolved — one ligation, not two |
| `RNA` | cDNA, which carries no DPM and so no pair |

The order is **not** sorted: which DPM ligated first is an observation, and
sorting would discard it. It also keeps `H3K27ac_H3K27ac` distinguishable from
`H3K4me3_None`, which a set of targets could not — a set-valued tag would count
a half-resolved fragment twice for the epitope it did resolve.

Antibody target names must not contain `_`, since that is the pair separator;
no kit shipped here uses one.

### Counting: two ligations per fragment

A fragment carries two DPM ligations, so it contributes **two** counts to every
matrix, coverage track and split BAM — one per epitope named in `ep`. A
homotone fragment contributes both to the same epitope; a heterotone one
contributes one to each.

This is a property of the chemistry, not of the read mode. `gdna_read_mode`
decides which mates are *mapped*; both ligations are known from demultiplexing
either way. `cM` marks exactly one mate per fragment as the one that counts, so
a paired run does not count a fragment twice over.

Measured on the two-genome library, the same library processed both ways:

| | records in BAM | fragments | ligations | h5ad / loom counts |
|---|---|---|---|---|
| hg38 `r1` | 929,455 | 29,337 | 58,674 | 15,546 |
| hg38 `pe` | 1,844,314 | 30,882 | 61,764 | 16,928 |
| **pe / r1** | **1.98x** | **1.05x** | **1.05x** | **1.09x** |
| mm10 `r1` | 310,821 | 15,852 | 31,704 | 8,282 |
| mm10 `pe` | 618,897 | 16,045 | 32,090 | 8,276 |
| **pe / r1** | **1.99x** | **1.01x** | **1.01x** | **1.00x** |

Paired-end doubles the *records* — it maps both mates — but the counts move by
1–9%. What is left is real: a few more fragments clear the MAPQ threshold when
a mate helps place them. The matrices are not inflated by the read mode.

The ratio between ligations and fragments is exactly 2.000 in every run, in
both modes and in bulk.

### Duplicates: one molecule, however it was read

Both ends of a gDNA fragment carry a DPM and the cell's barcode chain, so
after PCR either strand can be read as R1. Copies of one molecule therefore
differ in more than position: the two strands come out as two read pairs
with the DPMs swapped (`ep` is in R1/R2 order), a mate's alignment can start
a few bases from its cut site (clipped genomic bases next to the barcode
block, or sequencing errors), and in one copy a mate may not align at all.
Since 0.1.3, single-cell gDNA is deduplicated per molecule
(`MoleculeDedup` in `bin/epidex/tagger.py`):

- **Both mates aligned, fragment length known.** Key: the forward mate's cut
  position, the reverse mate's cut position, the cell (`CB`), the two DPMs in
  either order, and haplotype. A cut position is `DS`, which is
  snapped to the restriction site, so mates a few bases apart agree; a mate
  with no cut site (low MAPQ, say) contributes its aligned 5' end. Since 0.1.4
  the pair is also ranked on its outer span (leftmost start plus `fL`, the
  interval the fragment files and store write) with the same cell, DPMs and
  haplotype, and is a duplicate when either key matches an earlier copy. Cut
  positions are estimates: one more clipped base can snap a cut to the next
  motif, and a mate without a cut site stands in its aligned end, which in
  satellites wanders from copy to copy. Both mates get the fragment's `ri` and
  duplicate flag.
- **One mate aligned, the other not.** Only one end is known. The read is a
  duplicate when an aligned mate of a complete pair, in the same cell with the
  same DPMs, has its cut at the same position on the same strand, or when an
  earlier such read does. A complete pair is always kept over it, because the
  pair also carries the fragment length the fragment files and store need.
- **Everything else** (single-end modes, `trans` pairs, pairs longer than
  `max_fragment_length`, secondary records, bulk reads without `CB`) keeps the
  per-read key: cut position, `BC`, haplotype and mate position.

The key needs both mates, so the first mate of a pair is held until its
partner arrives, and a read whose mate did not align until the stream is
200 bases past its cut. Reads still leave in arrival order, so the tagged BAM
stays coordinate-sorted without a sort. In a pileup deeper than a million
held reads (the mm10 satellites at chr2:98.66 Mb and chr9:3.02 Mb hold 3
million records in 25 kb, with bogus kilobase-long pairs keeping first mates
waiting), the oldest first mate is settled before its partner arrives, on the
span key alone, and the partner takes that rank (since 0.1.5; before, both
fell back to the per-read key). Copies there still collapse; only the
cut-site merges are skipped: in the chr2 satellite, 30,474 fragments are kept
against 27,872 with no limit, which would take 4.7 GB. Peak memory of the pass stays near
0.1 GB; the pass itself is about 1.5x slower than per-read ranking (42 s
against 28 s per 3 million records, before BAM reading and writing).

Re-ranked on chromosome 19 of a single-cell hg38 library, counted records passing
every split filter, all three versions over the same reads:

| fragments kept | 0.1.1 | 0.1.2 | 0.1.3 | 0.1.4 | 0.1.1 to 0.1.4 |
|---|---:|---:|---:|---:|---:|
| both mates aligned | 5,788,278 | 5,661,812 | 5,638,340 | 5,638,310 | −2.6 % |
| one mate aligned | 284,428 | 284,428 | 244,716 | 244,716 | −14.0 % |
| other (trans, rescued) | 44,275 | 44,275 | 44,275 | 44,275 | 0 |
| **all** | **6,116,981** | **5,990,515** | **5,927,331** | **5,927,301** | **−3.1 %** |

0.1.2 was the first step: pairs keyed on their aligned span rather than cut
sites, and no matching of one-mate reads. On the two-genome library it removed 5.3 %
of kept fragments on chromosome 19; 80–91 % of what it removed were
opposite-strand copies, 2–15 % same-strand copies trimmed differently, and
under 1 % copies differing only in `BC`. Under the old per-read key, about 75k
pairs per library had one mate flagged duplicate and the other not; now none
do.

The cut-site step merges spans whose ends lie a few bases apart: on the
chromosome 19 above, 20,652 spans (0.37 %), of which about 80 % have both ends
within 5 bases of each other. The span key that 0.1.4 adds back catches the
reverse case, copies with one span whose cut keys disagree: 30 on this
chromosome, and 833 repeated rows in a two-genome library's 0.1.3 hg38 store. Its
mm10 store had 10,664, nearly all in the two satellite pileups; 0.1.4 left
9,867 of those, which the pileup handling of 0.1.5 removed. A span that two different molecules share in
one cell, as the two alleles digest to the same fragment, is still kept twice
when the DPMs differ.

### Tag naming

`LB`, `CB`, `RX` and `BC` are the SAM spec's own tags for library, cell
identifier, UMI and barcode, so the single-cell ecosystem (snapatac2, sinto,
ArchR) finds them where it expects them. Everything the pipeline defines itself
is lowercase (`sm`, `ep`, `we`, `oD`, `cM`, `mT`, …), which is what the spec
reserves for local use.

That matters more than it sounds. `SM` is the spec's *template-independent
mapping quality*, so a sample carried there is silently stripped from every
unmapped record by `samtools fixmate`, which treats it as an alignment score —
which is why the sample is `sm`. Every tag above has been checked against
`samtools fixmate` and survives.

### There are no read groups

`@RG` described library, sample and epitope, all of which are per-read tags
(`LB`, `sm`, `ep`) that the pipeline's own splitting already uses. The header
entries were duplicated metadata and the `RG:Z:` string was repeated on every
record. Coverage tracks are exported per sample and epitope, which is what a
genome browser needs.

**`loom/`** — per genome, one epitope loom per ligation mode and one RNA loom,
because a Loom has a single row axis and the epitope matrices are genomic bins
while the RNA matrix is genes: `<experiment>__<mode>.epi.loom` (bins × cells,
one layer per epitope, `/matrix` their sum) for each mode in `ligation_modes`,
and `<experiment>.rna.loom` (genes × cells, layer `rna`; the transcriptome has
one ligation, so no modes). Both are
assembled from the h5ad matrices below rather than counted again, so a loom
layer is exactly the h5ad matrices of that epitope transposed and placed side
by side: same bins, the blacklist and the chromosome set applied once. Row
attributes `blacklisted` and `mappability` are carried over when the h5ad has
them. A loom holds **cells only** -- the barcodes with `is_cell` in the h5ad --
because a Loom layer is dense and pays for every column: with all 96,548 hg38
barcodes instead of 4,504 cells it took 55 min and 1.1 GB rather than 3 min and
290 MB. `is_cell` is still written, all true, so every container reads the same
way. The same goes for the `mtx/` export.

`loom/split/` (with `split_outputs = true`, the default) holds one loom per sample and
epitope, `<experiment>__<sample>__<epitope>__<mode>.epi.loom` per ligation mode,
one layer each, and one per sample for the transcriptome,
`<experiment>__<sample>__RNA__all.rna.loom`: the experiment's loom restricted
to that sample's matrix of that epitope. Built from the same h5ad matrices, so
it agrees with the merged loom on every cell they share and has the whitelist
and blacklist applied. The merged loom is written as well.

**`h5ad/`** — with `split_outputs = false`, one matrix per genome, epitope and
ligation mode, `<experiment>__<epitope>__<mode>.h5ad`, plus one RNA gene matrix
per genome, `<experiment>__RNA__all.h5ad`, all in the same directory. Samples
are not split there: every sample's split BAM of that epitope and mode is
counted and the rows stacked, with `obs['sample']` naming each row's sample.
With `split_outputs = true` (the default) the same matrices are published once
per sample instead, `<experiment>__<sample>__<epitope>__<mode>.h5ad` and
`<experiment>__<sample>__RNA__all.h5ad` — the stacked matrix's rows of that
sample, with the same `obs`, `var` and `uns`. Barcodes × bins:
one count per ligation event at the fragment's assigned cut site. **Every barcode is kept**, and
`obs['is_cell']` marks those that pass the fixed threshold
(`min_gdna_counts_per_cell`, `min_umis_per_cell`); `obs['n_counts']` (or
`n_umis`) is the barcode's total in that matrix. A better cell call belongs
downstream, from these and `statistics/cells/<genome>/*.cell_counts.tsv.gz`.
Keeping the background is cheap here, because the matrix is sparse: on hg38 it
adds 0.6M counts to 77M and 3.5% to the files. With `mappability = true`, `var['mappability']`
carries the per-bin mappable fraction. These are the only place anything is
counted; the looms and the h5mu are built from them, so they are made whenever
any of the three is requested. `make_h5ad = false` keeps them as intermediates
— removed once the loom and h5mu that read them are written — rather than
skipping them.

**`h5mu/`** — one MuData per genome and ligation mode, `<experiment>__<mode>.h5mu`:
a modality per epitope plus `rna`. The transcriptome has no modes, so each
mode's MuData carries the same `rna` modality and is complete on its own.
Modalities have different `var` — bins for the epitopes, genes for the
transcriptome — which is what MuData is for. Every barcode, as in the h5ad, with
`is_cell` in each modality's `obs`.

**`fragments/`** — bgzipped, tabix-indexed BED of chromatin intervals, cell
barcode from `CB`, with a `.csi` index (`.tbi` with `fragment_index = 'tbi'`,
except where a position is past what TBI can hold, as on the axolotl
assembly). With `split_outputs = true` (the default), one per split
BAM, `<experiment>__<sample>__<epitope>__<mode>.fragments.tsv.gz`; with
`false`, one per genome, epitope and ligation mode,
`<experiment>__<epitope>__<mode>.fragments.tsv.gz`, every sample combined (the
barcode names its sample). Single-cell only. Paired-end, a fragment is the
outer span of a concordant pair (pairs without a fragment length -- trans,
religated beyond `max_fragment_length`, mate unaligned -- are left out and
counted as `no_fragment_length`). In a single-end read mode each line is
instead the read's own aligned insert, the barcode block excluded.

One line per *ligation*, so a homotone fragment appears twice in its epitope's
`all` file and a heterotone fragment once in each of two epitopes' files.

**`outs/<genome>/stores/<library>.fragments.parquet`** and **`<library>.cells.parquet`**
(`make_fragment_store`, off by default) — the fragment store: every fragment of a library once,
whatever its epitopes, one file per library and genome with all samples. Taken
from the deduplicated reads with the epitope split's filters and the same interval as
the fragment files, so its rows are exactly the fragments those files count.
Single-cell gDNA only. zstd Parquet, sorted by `chrom`, `start`, `end`, `cell`.

| column | type | meaning |
|---|---|---|
| `chrom` | dictionary<uint16, string> | contig, dictionary in chromosome-set order |
| `start`, `end` | int32 | 0-based, half-open; the leftmost mate's start |
| `cell` | uint32 | row of the cells table |
| `dpm1`, `dpm2` | uint8 | epitope code of the R1 and R2 DPM (`ep`'s first and second field); 255 = did not resolve |
| `mapq` | uint8 | the record's MAPQ |

The schema metadata (JSON values) holds `format` (`mabid-fragments`),
`format_version` (1), `experiment`, `genome`, `pipeline_version`, `epitopes`
(code *i* is `epitopes[i]`, alphabetical), `unresolved_code`, `chrom_sizes`,
`mapq_threshold`, `count_trans_pairs` and `allow_one_dpm`. The cells table has
`cell`, `barcode` (the `CB` value), `sample` and `well`. Ligation classes are
filters: epitope X's `all` is `dpm1 == X or dpm2 == X`, `homotone` is
`dpm1 == dpm2 == X`, `heterotone` is one end X and the other not. Epitope X's
`all` fragment file has one line per X end of each row here.

**`bigwig/`** — one per sample, epitope and ligation mode. RPGC by default,
over the contigs selected by `include_chromosomes` and `exclude_chromosomes`, with `ignore_for_normalization` excluded from the scaling
factor and the blacklist applied if one is configured. RNA tracks use
`rna_bigwig_normalization` and no blacklist.

**`bigwig/<genome>.rl<read_length>.<bin_size>.mappability.bw`** — with
`mappability = true`, the fraction of simulated reads from each bin that align
back to their own position at the run's MAPQ threshold. A property of the
reference and the read length, not of any sample, on the same bin grid as the
coverage tracks.

Use it to **exclude** bins, not to divide by: the median bin is 1.000 and needs
no correction, while a bin at 0.05 would be inflated twentyfold by division.
Bins with no simulated reads (assembly gaps) are absent from the track rather
than zero. See
[configuration.md](configuration.md#mappability).

## Statistics

| File | |
|---|---|
| `*.tagstats.yaml` | Per library, modality and reference: reads in, cut sites assigned, rejection reasons |
| `*.readstats.csv` | Per-barcode read statistics, over the whole deduplicated library (every read once), never the split BAMs. The epitope-split BAMs duplicate homotone reads by design, so counting those would double the rows. Columns: `sample`, `barcode` (the cell barcode as in `CB`, `196294339`; in bulk the Round 3 tag alone, `308`; before 0.3.0 the round tags in read order, Round 3 first), `well` (of the Round 1 tag; `.` without a plate, and in cDNA), `epitope1`, `epitope2`, `total_reads`, `mapped_reads`, `valid_reads`, `unique_reads` — `mapped` sits between `total` and `valid` so the gap between them can be attributed to alignment rather than to QC. Every column counts fragments: in paired-end mode one record per pair (R1, or R2 when only R2 aligned), so the numbers mean the same in every read mode. Per epitope, a fragment counts once for each end naming that epitope, which is ligations |
| `read_fate/*.read_fate.csv` | Every fragment of the library, failed ones included, by where it stopped. Columns: `sample`, `epitope1`, `epitope2`, `barcode` (`complete`, `dpm1_missing`, `dpm2_missing`, `no_dpm`, `cell_barcode_incomplete` — the cell barcode and LIGTAG decide first), `outcome` (the first test failed, in pipeline order: the barcode, `unmapped`, the tagger's `RR`, `below_mapq`; else `duplicate` or `pass`), `topology` (`cis`, `trans`, `single`, `rescued`; empty in single-end modes), `fragments`. The reports draw the read-fate figure from it. On the two-genome library the `pass` fragments outside trans pairs equal the split's `unique_reads` exactly |
| `demultiplexing/` | Barcode resolution rates, summed over the library's chunks |
| `library_depth/` | Saturation curve: library percentage against duplication rate, keyed on **(R1 start, cell)** — see [configuration.md](configuration.md#library-saturation) for why the cell matters |
| `fragment_lengths/` | Three things: `fragment_lengths`, the measured histogram (concordant same-contig pairs only); `statistics`, its mean, median, quartiles and size classes, `null` in single-end mode where no fragment length is measurable; and `in_silico_digest`, the same summary for a complete digest of the reference with the configured motifs. Observed well above in-silico means under-digestion; below it means the long fragments were lost in cleanup |
| `adapters/` | What adapter-like sequence is actually in the reads. Reports only; it never changes what is trimmed |
| `adapter_clip/` | Per library and reference: how many bases each mate's 5' adapter block runs past what the layout describes (`offset`), measured from the first aligned chunk, with the evidence (`reads`, `reads_at_offset`, `fraction_at_offset`) and the oD histogram it was read from. Tagging adds the offset to every read's derived block |
| `genome_split/` | How reads were distributed across references, summed over the library's chunks. Only with more than one reference; reads whose Round 1 barcode names no genome are counted as `undetermined` and not aligned |
| `barnyard/` | Only with barnyard wells (a well listing several genomes, `hg38;mm10`). Per library and genome pair (`<library>__gDNA__hg38+mm10`): `*.species.tsv.gz`, every barcode with its call (a genome, `mixed` or `uncertain`), fraction and confidence; `*.species_epitopes.tsv.gz`, the same per epitope; `*.barnyard.yaml`, the mixed rate and doublet estimate; `*.species_split.yaml`, how the aligned reads were divided between the genomes. Thresholds: `barnyard_min_fraction`, `barnyard_min_fragments` |
| `cis_rescue/` | One YAML per aligned chunk: how many pairs looked trans, how many had a cost-free cis reading, and how many of those cleared `rescue_min_margin`. See [cis_rescue.md](dev/rescue.md) |
| `*.mappability.yaml` | With `mappability = true`: summary of the per-bin mappability track, per reference |
| `split_by_epitope/` | CSV, long format: `metric` is `unique_reads` for a written output BAM, or `rejected>...` for reads written nowhere. Rejections name their reason and carry the tagger's own `RR` through (`qcfail>no_motif_nearby`), and are attributed as far as the sample and epitope pair the read carried -- not to a ligation mode, which a rejected read never had. Run totals and the rejection breakdown are `#` comment lines above the header. Read it with `pd.read_csv(..., comment='#')` |
| `cells/<genome>/` | Which barcodes passed the whitelist thresholds, per modality (`<experiment>.epi.cells.yaml`, `.rna.cells.yaml`), and every barcode's counts (`*.cell_counts.tsv.gz`). Under the genome, because the whitelist is named for the experiment and the modality only, so a two-reference run would otherwise write the same filename twice. The barcodes themselves are `outs/<genome>/cells/<experiment>.{epi,rna}.cells.txt` |
| `chemistry/` | Two long-format CSVs over the deduplicated library — see below |
| `fragments/*.fragment_store.yaml` | The fragment store's counters: `reads` in the BAM, `fragments` written, `cells`, and the fragments left out for `no_epitope`, `no_barcode` and `no_fragment_length` |
| `matrices/`, `fragments/` | One CSV per experiment, modality and reference: `experiment, modality, genome, sample, epitope, ligation_mode, name`, then the counters. One row per written matrix or fragment file — see below |
| `loom/<genome>/` | Shape and cell counts of the merged looms, and of the per-sample looms with `split_outputs`, per reference |
| `<experiment>-<genome>.cells.tsv.gz` | Written by the QC report (`make_report`), not by the pipeline: the report's own cell call, every barcode with its counts and whether it is a cell. See [The QC report](report.md#running-one) |

### The cell whitelist and `cell_counts.tsv.gz`

A barcode is kept when the counts the matrices will hold for it, summed over
every epitope and sample of the experiment, reach `min_gdna_counts_per_cell`
(100); for the transcriptome, when its UMIs reach `min_umis_per_cell` (10).
One fixed threshold for every sample: a data-driven cell call belongs
downstream, and the table below is its input.

The counts are tallied by the epitope split while it writes the `all` BAMs, one
row per cell, sample, epitope and **placement**:

| placement | the count is |
|---|---|
| `matrix` | held by the matrices -- the only placement the threshold sees |
| `blacklisted` | in a bin the blacklist overlaps, zeroed in every matrix |
| `off_chromosome_set` | on a contig outside the chromosome set, which no matrix has a row for |
| `no_cut_site` | gDNA without an accepted cut site (`DS` on a read that is not qcfail); not expected, reported if it happens |
| `no_gene` | cDNA with no gene assigned, so in no gene matrix |

The unit is the ligation, as in the matrices: a homotone fragment counts twice.
The rows for one cell summed over all placements equal its records in the `all`
BAMs, and `*.cells.yaml` reports the non-matrix placements as
`counts_<placement>`, so a gap between a cell's reads and its matrix counts is
accounted for.

### `matrices/` and `fragments/`: one table, not one file per output

`<experiment>__<modality>__<genome>.tiles.csv`, `.genes.csv` and
`.fragments.csv` each hold one row per written output: the key columns, then the
counters that output's builder reported.

One small YAML per output would mean, on a four-sample, six-epitope,
three-ligation run, 72 fragment files of three numbers each — none of them
naming its reference, because the genome is in the process metadata rather
than in the filename. A reader would have to glob the directory, bind files
whose schemas need not agree, and then work out which reference each row
belonged to.

Nothing is summed in the collection: the numbers are the same, reshaped, with
the reference named. A counter the builder never incremented is written as the
`0` it stands for, so the schema does not depend on the read mode — in `r1` or
`r2` no fragment has a measurable length, and `fragments` reads zero rather
than disappearing from the file.

`fragments.csv`'s `reads` is the same number as `split_by_epitope.csv`'s
`unique_reads` for the same sample, epitope and ligation mode: both count the
records written to that split BAM. The columns that are only here are
`fragments` and `no_fragment_length` — how many of those records had an `fL`
span to write an interval from — and `no_barcode`, records without a `CB` to
name the cell.

### `chemistry/`: did the digest and the ligation work?

Written when `make_library_profile` is on (the default), one set per genome and
modality, counted over the deduplicated library. Both are
long-format — one row per combination with the count last — so a library total
is a `groupby` rather than a separate file, and every level the tables support
(genome, sample, epitope) is a column rather than a directory.

| File | Columns | |
|---|---|---|
| `*.od_histogram.csv` | `mate, motif, sample, epitope, verdict, oD, reads` | Distance from each read to the cut site it was assigned. It should pile up hard at `oD = 0`: the fragment was made by cutting there, so the read starts on it. Measured on the two-genome library (hg38), 99.5% of R1 and 99.0% of R2 sit at exactly 0. A shoulder means the adapter-clip correction is off for that mate |
| `*.motif_counts.csv` | `sample, epitope, motif, verdict, reads` | Which enzyme cut each read: `AGCT` (AluI), `TGCA` (HpyCH4V), or `none` where no site was found in the window. Both should be well represented; one collapsing is a digest that did not work |

There is deliberately no per-position base-composition table for a sequence
logo. Counting thirty positions per read took 25 of this stage's 39 minutes on
the full two-genome library (hg38), for a file nothing read: the reports draw their logo
from a FASTQ subsample instead, and rightly — the whole library includes the
reads that failed demultiplexing, and those never reach a BAM, so a BAM scan
cannot answer the question. A logo also wants the whole read, not the first
thirty bases. Both are properties of the raw FASTQ, and 200,000 sampled reads
pin each per-position frequency to about ±0.1 percentage points.

Reads that failed QC are **kept**, because the diagnostic question is usually
about them: a motif that is never found is a property of the rejects. Sum over
`verdict` for the unfiltered view, which is every primary record in the library
— `motif_counts.csv` accounts for all of them, which is what makes a library
total a `groupby`.

In `od_histogram.csv` the `verdict` column is `pass` or `mate_no_motif_nearby`:
an `oD` is only written when a cut site was assigned, and the tagger only looks
for one on a read that is still passing. A `mate_no_motif_nearby` read found its
own site but its partner did not (`require_mate_cut_site`), so it keeps the
`oD` it measured.

`verdict` is `pass`, `unmapped`, or the read's `RR` rejection reason — not a
bare pass/fail, and the distinction matters. `mate_no_motif_nearby` is the
paired-end rule: this read is on a site, its mate is not.

`unmapped` is separate from `low_mapq` and must stay so. An unmapped record
carries MAPQ 0 by SAM convention, so a MAPQ test that does not check the
mapped flag first tags it `RR=low_mapq` — on the two-genome library (hg38) that put 19,662
unmapped records into the `low_mapq` row, all under `motif = none`, reporting
that they found no restriction site because their placement was ambiguous when
they had no placement to examine. MAPQ says which of several placements is
right; a read with none is a different failure. The tagger therefore applies
the MAPQ test to mapped reads only. `tagstats.yaml` and `split_by_epitope.csv`
test the flag before they read `RR`. The tagger only looks for a cut site on
reads that are still passing, so `motif = none` has two quite different causes:
`verdict = no_motif_nearby` means the read reached the test and the genome had
no site there, which is a statement about the digest; `verdict =
barcode_incomplete` or `low_mapq` means it never got that far, which is not.
Collapsing the two would blame the enzymes for reads the barcode step had
already discarded.

## Reference-level outputs

| File | |
|---|---|
| `reference/*.digest.csv` | `fragment_length, fragments` — the in-silico digest: distances between neighbouring cut sites over all configured motifs at once, which is what a complete digest of this reference would give. A property of the genome and the enzymes, not of the library, so it is computed once per reference and cached beside the indexes. This is the ceiling the observed `fragment_lengths/` histogram should be read against. Assembly gaps appear as single enormous fragments — they move the mean and leave the quantiles alone |

## Run manifest

| File | |
|---|---|
| `pipeline_info/params.json` | Every **resolved** parameter the run used, not only what was typed on the command line, plus the pipeline version, revision, profile, command line, session id, Nextflow version, and an `inputs` array naming every FASTQ consumed. The FASTQ paths are not a parameter — they are discovered in the `--input` directory (or beside the workbook), one pair per modality — so they are collected from the samplesheet and recorded here explicitly |
| `pipeline_info/software_versions.yml` | Tool versions reported by the processes that ran |
| `pipeline_info/adapter_configs/` | The per-modality adapter configs generated from the workbook: every DPM, TAG1, TAG2, TAG3 and LIGTAG sequence the run used |
| `pipeline_info/execution_*` | Nextflow's trace, report and timeline (`trace`, `report`, `timeline`) |

## Index timestamps

Publishing copies a BAM and its index concurrently, stamping each with the time
its own copy finished — so a large BAM lands *after* its small index and every
downstream tool then warns that the index is out of date (measured: 103 ms for
a 400 MB BAM). Once publishing is complete the pipeline re-stamps every
published `.csi`, `.bai` and `.tbi` to postdate the file it indexes, and says
how many it touched.
