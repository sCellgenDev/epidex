# Parameters and configuration reference

<!-- The launcher reads the `**`name`** (...) — text` paragraphs below for the
workbook's Pipeline settings sheet, and the documentation site renders this
file as its parameter reference (make_parameters.py). Links are relative to
the documentation root (configuration.md, outputs.md) or to the repository
(../conf/...). -->

Every setting in [`nextflow.config`](../nextflow.config), with the reasoning
and measurements behind its default. The config itself keeps only the values
and, for settings with a fixed set of choices, those choices; explanations
belong here, not there.

Parameters are grouped in three levels:

- **Basic** — required, or changed on most runs: point the pipeline at data
  and a reference, say what to produce, and go.
- **Intermediate** — properties of the experiment rather than of the run:
  which enzymes were used, how far a cut site may sit from its motif, which
  contigs to report on, what counts as a cell. The defaults suit the standard
  ChromaPlex assay on a mammalian reference; change them when the experiment
  differs, not to tune performance.
- **Advanced** — diagnostic, chemistry internals and plumbing. Several carry
  the measurement that chose the default, which is what tells you what you
  would be trading away, and at least one (`minimap2_args`) can silently undo
  a large speedup.

A few settings are derived for every run and are not in `nextflow.config` at
all: the FASTQ chunk size and the adapter clip. They are
declared in [`conf/overrides.config`](../conf/overrides.config) and can still
be given on the command line or in a site config; see
[Overrides](#overrides-not-in-nextflowconfig). Setting one replaces a
measurement with a fixed guess.

A parameter given on the command line or in a `-params-file` that the
pipeline does not declare — a typo, or a setting that no longer exists — stops
the run at launch with its name, rather than being ignored. (A config file
declares whatever it sets, so a misspelt name in a site config or `-c` file is
not caught.)

Machine-shaped settings — where the references live, which SLURM queue, how
much memory an interactive session may use — describe the computer rather
than the experiment. They belong on the workbook's Site sheet (for
`epidex run`), or in a site config passed with `--site_config`; start from
[`conf/site.config.template`](../conf/site.config.template).

---

## Basic

### Input and output

| Parameter | Default | |
|---|---|---|
| `config` | – | The run's description: the `.xlsx` configuration workbook (or a glob of them), or a ready `.csv` samplesheet |
| `input` | – | The data: the directory holding the library's `gDNA/` and `cDNA/` FASTQ directories. Left unset, they are looked for beside the workbook. One library, so one workbook; ignored with a `.csv`, which names its FASTQs itself |
| `outdir` | – | Where results go. The work directory is created beside it, as `<parent of outdir>/work`, unless `-w` says otherwise |
| `site_config` | – | The site config: where the references live, which SLURM queue, the machine's resource ceilings. Loaded like `-c`, under a name that does not collide with `--config`; `-c` still works for any other config file |
| `trace`, `report`, `timeline` | `true` | Execution reports, written to `<outdir>/pipeline_info/`. On by default: the performance measurements were taken from them ([performance.md](performance.md)) |

**`genomes`** — which references this run uses. Any of:

| Form | Meaning |
|---|---|
| `'mm10'` | one name under `reference_dir` |
| `'hg38,mm10'` | two names — reads are split per genome |
| `['hg38', 'mm10']` | the same, as a list |
| `[hg38: '/refs/hg38']` | explicit directory per name |
| `[hg38: '/refs/hg38.fa.gz']` | explicit FASTA per name |
| `'/refs/GRCm39.fa.gz'` | a bare path, one unnamed reference |

The count is also what decides whether reads are routed to a per-genome
reference before alignment: more than one means split. There is no separate
flag, so the two cannot disagree.

**`keep_intermediates`** (`false`) — `false`: a task's work files are deleted
as soon as the task that consumes them has finished, so peak disk tracks one
generation of intermediates instead of all of them, and parallel runs stop
filling the filesystem. Outputs are unaffected — they are copied to `outdir`
before the sweep. The cost is that `-resume` cannot restart from a swept task;
the pipeline warns when the two are combined. It also sets Nextflow's
`cleanup`, which empties the work directory at the end of a successful run;
the emptied `work/ab/` directories the run used are removed afterwards, and
the work directory itself when nothing else is left in it.

### What to produce

| Parameter | Default | |
|---|---|---|
| `make_bigwigs` | `true` | Coverage tracks |
| `make_loom` | `true` | Epitope and RNA looms |
| `make_h5ad` | `true` | Whether the h5ad matrices are *published* |
| `make_h5mu` | `true` | One MuData per genome and ligation mode |
| `make_fragments` | `true` | Fragment files (single-cell gDNA) |
| `make_fragment_store` | `false` | One Parquet fragment store per library and genome (single-cell gDNA), in `outs/<genome>/stores/` |
| `make_tagged_bam` | `false` | The deduplicated library BAM, `<library>.<modality>.tagged.bam`, in `outs/<genome>/bam/`. The split BAMs are made either way |
| `make_report` | `false` | The QC report, rendered into `<outdir>/report/` once the run has succeeded |

The tagged BAM holds every read of a library and genome once, deduplicated
and tagged, the size of all the split BAMs together. Nothing in the pipeline
reads it: the split BAMs and every statistic come straight from the range
tasks (see `range_records`), and the tagged BAM, when asked for, is
concatenated from those tasks' own by a task nothing waits for. Turn it on to
keep the whole library in one indexed file, for instance to look at reads the
split drops.

The looms and the h5mu are assembled from the h5ad matrices, so those are
built whenever any of the three is on. `make_h5ad` only decides whether they
are published: off, they are intermediates, removed once the loom and h5mu
that read them are written.

`make_report` (off by default) starts the report when the run has finished and every result is
published: on Slurm as one job of its own (`report_cpus`, `report_memory`, `report_time`; its log
is `report/render.log`), locally before Nextflow exits. It runs
`notebooks/render.R --run-dir <outdir>` in the pipeline image, writes one HTML
per reference to `<outdir>/report/` and the report's cell calls to
`<outdir>/statistics/`. A report that fails to render does not fail the run;
the log line says how to render it by hand.

The heavy pieces are not left to that render. While the run is still going,
`REPORT_PREP` computes them with the Report sheet's settings into
`<outdir>/report_cache/`: one task per reference and kind of output, started
as soon as every output of that kind for the reference exists, so a few jobs
per reference rather than one per file. Inside a task the files are worked on
in parallel, as many at once as its CPUs and memory allow (8 CPUs and 16 GB
on Slurm, 4 and 6 GB in `local-small`; a larger region set only means fewer
at once).

| Task (per reference) | REPORT_PREP computes |
|---|---|
| split BAMs | each one's tornado track (bamCoverage) and matrix for every tornado region set; bulk: its read-based FRiPs. Also the presets' own data: reference bigWigs' tornado matrices and correlation bins, reference BAMs' FRiPs |
| fragment files | per-cell fragment and in-peak counts for every FRiP peak set |
| coverage bigWigs | the correlation bins of every chromosome the correlations use |

The render then mostly reads; anything missing (a failed task, a setting
changed since) it computes itself, so a `REPORT_PREP` failure never fails the
run. The render caches its own pieces there too (region reads of the tracks
and cell matrices, the tornado figures' data), keyed by their input files'
content and the settings they read. Once the report has rendered,
`report_cache/tornado/` (the bigWigs and matrices, tens of GB on a full run)
is removed unless `keep_intermediates` is on; the section and figure caches
(well under a GB) stay, and nothing is removed when the render fails. So
`epidex report <workbook> --outdir <outdir>` re-renders after a Report-sheet
change and recomputes only what the change touched; a change to the tornado
settings recomputes the tornado data from the split BAMs.

### How to read the library

**`gdna_read_mode`** (`pe` | `r1` | `r2`) — genomic libraries. `pe` maps both
mates; `r1`/`r2` exist for libraries where one mate is unusable (bad
basecalling), at the cost of that mate's barcode or DPM information.

**`cdna_read_mode`** (`pe` | `r1` | `r2`, default `r1`) — transcriptome
libraries, kept separate because the two library types put their genomic
sequence in different places. `r1` is the only setting that works with the
current chemistry: cDNA R2 is the barcode construct end to end — TAG3/TAG2/TAG1,
the UMI and its flanks, then polyT — with no genomic sequence in it, so
pairing makes a well-formed read unalignable. `pe` and `r2` are kept for
longer reads (300 bp cycles) where R2 would run past the construct into
transcript.

### The two thresholds that decide what counts

**`mapq_threshold`** (`10`) — minimum mapping quality for a read to count.

**`bin_size`** (`10000`) — one bin width for every binned output: bamCoverage
bigwigs, the loom count matrices and the h5ad tile matrices. Sharing a single
setting keeps tracks and matrices directly comparable. Cost scales inversely:
halving `bin_size` doubles the rows in every loom and h5ad. On a full
mammalian genome, 10000 gives ~273k bins per matrix. Raise it for broad marks
(H3K27me3, H3K9me3) or to keep matrices small; lower it for punctate marks
(H3K4me3) where resolution matters.

---

## Intermediate

### Restriction chemistry

| Parameter | Default | |
|---|---|---|
| `restriction_motifs` | `['TGCA', 'AGCT']` | HpyCH4V, AluI |
| `motif_upstream` | `10` | How far upstream of a read's start its cut site may lie |
| `motif_downstream` | `4` | How far downstream |
| `max_fragment_length` | `5000` | Pairs spanning more than this are treated as religated (Hi-C-like) rather than as one insert: they keep their mate tags but get the `fL=0` sentinel, so the fragment-length histogram stays a fragment-length histogram |

**`require_mate_cut_site`** (`true`) — in paired-end mode, require BOTH
aligned mates to start on a restriction site within
`motif_upstream`/`motif_downstream`, not only R1 (the mate that is counted).
The fragment was cut at both ends, so both should sit on a site. A mate that
was never tested — unaligned, or failed earlier for MAPQ — does not veto its
partner. Vetoed mates get `RR=mate_no_motif_nearby`. No effect in r1/r2 mode.

**`count_trans_pairs`** (`false`) — count pairs whose mates aligned to
different contigs (`mT=trans`) in the matrices and tracks. Off by default: a
trans pair is two fragments religated, and both of its ligations would be
counted at R1's cut site although DPM2 sits on the R2 end, on another
chromosome. Trans pairs are never in the fragment files either way (no
interval spans two contigs). Pairs the cis rescue relocates are cis, and
count regardless.

### Cis/trans rescue

**`rescue_cis_ties`** (`true`) — a pair is trans when the aligner put its
mates on different contigs, which says where they were put, not where they
could be. Where a mate has another alignment scoring at least as well as the
winner, that choice was not forced by the sequence; if such alignments of
both mates share a contig, neither was the trans call.

When this is on, a second alignment pass (RESCUE_CIS) re-aligns only the
trans-looking pairs with their near-misses kept, moves the ones that can sit
together onto that reading, and tags them `mR` (tie | better) and `mQ` (the
margin, below). It runs BEFORE the tagger, so cut sites, duplicate ranking,
coverage and the matrices all see the rescued placement.

The first alignment pass is deliberately left alone. Asking IT for the
near-misses would be cheaper, but measured on 3.6M hg38 pairs it changes
227,012 primary records (3.1%) and shifts 0.27% of counted reads — minimap2
picks its primary at the chaining stage, and keeping more candidates reorders
what wins. A run with this flag on would then not be comparable with one
without it for reasons having nothing to do with the rescue. The second pass
costs an extra alignment of the trans fraction instead: ~1.4% of reads on
hg38, ~17% on a fragmented assembly.

gDNA paired-end only; a single mate has no pair to reclassify. On by default
on every reference: `count_trans_pairs` is off, so a pair left trans is
dropped from the matrices and tracks; with the rescue off, a pair that was
trans only by a coin flip would be dropped too. See [cis_rescue.md](cis_rescue.md).

**`rescue_min_margin`** (`50`) — how much the winning cis reading must beat
the best RIVAL cis reading of the same pair by, in alignment score, before
the pair is moved. This is the pair-aware analogue of MAPQ, and it is the
setting that decides whether the rescue is a measurement or a coin flip: a
pair that sits equally well in two different places has a margin of 0.

It is measured against the other CIS readings, not against the trans
placement being replaced — at equal score the whole premise is that
proximity is the better prior, so scoring the winner against the reading it
is meant to replace would give every tie a margin of 0.

The default is set from the assay rather than from the aligner. oD is the
distance from a read to the restriction site it was assigned, and it is
evidence the rescue cannot manufacture: a correctly placed read starts AT an
AluI or HpyCH4V site. Measured on 640k hg38 trans pairs, the fraction of
rescued reads that find a site, against unrescued reads of the same MAPQ
(rescued reads are overwhelmingly MAPQ 0–9):

| rescued | finds a site | unrescued | finds a site |
|---|---|---|---|
| mQ 255 | 83.2% | MAPQ 0 | 61.4% |
| mQ 50–254 | 72.1% | MAPQ 1–9 | 42.5% |
| mQ 20–49 | 50.5% | MAPQ 10–29 | 84.1% |
| mQ 8–19 | 63.4% | MAPQ ≥30 | 93.7% |
| mQ 1–7 | 37.2% | | |
| mQ 0 | 78.2% | | |

So the rescue recovers real placement accuracy — a confidently rescued read
behaves like a MAPQ 10–29 read, not like the MAPQ 0 read it was — and 50 is
where that advantage is unambiguous. Below it the rescue is not clearly
better than leaving the read alone.

mQ 0 scoring 78.2% is not a contradiction: those are mostly segmental
duplications where the tied placements are near-identical copies, so every
candidate carries the motif and the test cannot discriminate — which is also
why choosing wrong there costs little. mQ 1–7 is the genuinely bad case,
where the alternatives really do differ.

What each threshold keeps, if a run wants more reads and can accept looser
placement (a misplaced read is still caught downstream by `no_motif_nearby`,
so the cost is a noisier cis/trans split rather than a corrupted track):

| | margin 0 | kept at 8 | kept at 20 | kept at 50 |
|---|---|---|---|---|
| hg38 | 16.2% | 79.0% | 62.9% | 49.7% |
| AmexG_v6.0-DD | 70.4% | 24.6% | 11.6% | 5.1% |

The 70% on the axolotl assembly is the case this exists for: a read that
matches a scaffold and the homologous chromosome arm equally well says
nothing about which it came from. NB the oD calibration above is hg38; the
axolotl equivalent has not been measured.

**`rescue_min_pair_score`** (`0`) — floor on the winning pair's total
alignment score, both mates together. Off by default and deliberately so:
minimap2 already drops low-scoring alignments, `rescue_min_margin` gates
ambiguity, and any number here would be arbitrary. Set it from the observed
distribution if a run needs one — hg38 pair scores run 96 / 158 / 354 / 466
(min / 5% / median / max), AmexG 90 / 204 / 462 / 574.

**`rescue_passes_mapq`** (`true`) — let a rescued read past
`mapq_threshold`. MAPQ reflects how many equally good placements a mate has,
and that is what a religated pair cannot be judged by: a read with five
equally-good placements scores 0 even when only one of them is on its mate's
contig. (minimap2 does chain the two ends together in `sr` mode, but no chain
spans two contigs, so that cannot help a religated pair.) The rescue
resolves that with the pair constraint and has already required
`rescue_min_margin`, so an `mR` read is not ambiguous — it is a read whose
ambiguity MAPQ could not see. This is what makes the rescue reach the tracks
and matrices rather than only the statistics. Without it, ~93% of rescued
axolotl reads stay failed as `low_mapq` and contribute nothing. With it, at
`rescue_min_margin` 8, about 0.7% of the axolotl library newly counts.
Rescued reads keep their `mR` tag either way, so they can be excluded again
downstream.

**`rescue_max_dinucleotide`** (`0.5`) — skip a candidate pair when either
mate's commonest 2-mer covers more than this fraction of it. Such a read
matches thousands of places equally, so it can never clear
`rescue_min_margin` — and it is minimap2's worst case, because every
high-frequency seed still has to be chained against the requested
secondaries.

The junk is mate-specific and library-specific. Among the mouse bulk library's trans
candidates, R1 is clean (median dominance 0.136, 0.5% above 0.5) while R2 is
not (median 0.289, 90th percentile 1.000, 44.4% above 0.5) — that library is
bulk, so R2 carries Round 3 tags and no Round 1/2 barcodes, and where it
holds construct rather than insert it lands arbitrarily and the pair merely
LOOKS trans. A pair is dropped on its worst mate.

Measured against the alternative, which is minimap2's own `-f` (already
1000,5000 under `-x sr`; the "mid_occ = 1000" line in every log):

| | mouse bulk rescues | time |
|---|---|---|
| unfiltered, preset `-f` | 304 | 851 s |
| this filter at 0.5, preset `-f` | 304 | 32.4 s |
| `-f 500,2000`, no filter | 196 | 20 s |

The filter drops 44.9% of that library's candidate pairs and loses NOTHING —
identical rescue count, 26× faster. Tightening `-f` reaches a similar speed
by discarding 36% of the real rescues on the mouse bulk library and 21% on hg38, because it
strips the seeds that legitimately place repeat-adjacent reads. So `-f` is
left at the preset and the filtering happens here instead. 0.5 is far above
anything genuine: the 99th percentile of dominance among real trans reads is
0.376 on hg38/mm10 and 0.322 on AmexG. Set to 1.0 to disable.

**`rescue_max_alternatives`** (`20`) — minimap2 `-N` for the SECOND pass
only: how many alternatives it reports. 20 is also what `-x sr` sets
natively; anything lower is stricter than minimap2's own default and costs
recall. Measured on hg38 trans pairs at the production margin: `-N 10` yields
12,204 rescues in 139 s, `-N 20` yields 14,036 in 159 s, so +15% rescues for
+14% time.

### Chromosome selection

**`include_chromosomes`** (`[]`) — which contigs the results describe: the
split BAMs and everything made from them (coverage tracks, fragment files,
matrices, looms, MuData). Empty keeps every contig in the reference.
Otherwise a list of any of:

| Entry | |
|---|---|
| `standard` | the canonical set, detected from the `.fai`. Naming agnostic, so it matches Ensembl (1..19, X, Y, MT) and UCSC (chr1..chr19, chrX, chrY, chrM) alike, and chromosome arms (chr1p, chr1q) as axolotl names them. Drops the random, unplaced and alt scaffolds — the ~27k unplaced contigs in assemblies like axolotl |
| a contig name | that contig, exactly as the reference names it |

Entries combine: `['standard', 'chrEBV']` is the canonical set plus one extra,
and `['chr1', 'chr2']` is those two only. On the command line, a
comma-separated string: `--include_chromosomes standard,chrEBV`. A name the
reference does not have is ignored rather than an error, so one list can
serve a two-genome run.

**`exclude_chromosomes`** (`[]`) — contig names removed from whatever
`include_chromosomes` kept: on its own, every contig but these;
with `include_chromosomes = ['standard']` and
`exclude_chromosomes = ['chrM', 'chrY']`, the canonical set without those.
This is separate from `ignore_for_normalization`, which keeps a contig in the
tracks and only leaves it out of the coverage scaling.

A read on a contig outside the selection is written to no split BAM, and the
split BAMs' headers list only the selected contigs; the split statistics
count such reads as `rejected>off_chromosome_set`. Everything downstream
therefore describes the same contigs. The tagged BAM keeps every record on
every contig either way, as the complete record of the library that the read
statistics and chemistry diagnostics are computed from.

On a scaffold-rich assembly the default (every contig) costs memory in
bamCoverage, which holds state per contig: 3.99 GB at AmexG's 27,157 contigs
against 0.23 GB at its 28 chromosome arms. It is sized for that
automatically; `include_chromosomes = ['standard']` avoids it.

**`map_only_included_chromosomes`** (`false`) — align against the selected
contigs only (`include_chromosomes` minus `exclude_chromosomes`) instead of
the whole reference. Off by default, and deliberately so: dropping the
scaffolds from the index barely shrinks it (they are 5% of AmexG) and pushes
the reads that belong on them onto whichever chromosome scored next best,
where they look like real signal. Turn it on only when the left-out contigs
must not attract reads at all. The restricted reference and every index built
from it (minimap2, STAR, mappability) are cached beside the full ones, in
`<index cache>/restricted_<digest>/`, one directory per selection, with
`contigs.txt` saying what it holds; STAR is indexed against the GTF lines of
those contigs only. Cut sites are still looked up on the whole reference,
which gives the same sites for the contigs that remain. With both lists empty
there is nothing to leave out, and the whole reference is used.

### Cells and counting

**`min_gdna_counts_per_cell`** (`100`) — the fixed cell threshold for
chromatin, per `CB`. It decides `is_cell`: the h5ad files and the h5mu keep
every barcode and mark it, the looms keep only the cells (a dense layer pays
for every column). A better cell call from
`statistics/cells/<genome>/*.cell_counts.tsv.gz` is left downstream. Counted
across ALL epitopes, not per epitope: a cell with 30 counts in each of six
epitopes is a real cell, and a per-epitope threshold would discard it from
every matrix. Only counts a matrix holds are compared with it — not those in
blacklisted bins or off the chromosome set.

**`min_umis_per_cell`** (`10`) — the transcriptome equivalent, applied to the
RNA matrices. Separate because a UMI count is not a chromatin count and they
do not scale together. A barcode is judged per modality: chromatin matrices
use the count threshold, RNA matrices the UMI one, so a cell seen in only one
of the two libraries is not lost from the modality where it has signal.

**`barnyard_min_fraction`** (`0.9`) — barnyard wells only (a well listing
several genomes, `hg38;mm10`): a barcode is called for a genome when at least
this share of its confidently aligned fragments (MAPQ >= `mapq_threshold`)
landed there. Below it the barcode is `mixed`: two cells of different species
shared it. A called barcode is kept only in its own genome's matrices, a mixed
one in none; `statistics/barnyard/*.species.tsv.gz` lists every barcode with
its call, fraction and confidence, and the h5mu carries them in `obs`.

**`barnyard_min_fragments`** (`100`) — a barcode below `barnyard_min_fraction`
with fewer fragments than this is `uncertain` rather than `mixed`, and the
mixed rate and doublet estimate in `*.barnyard.yaml` count only barcodes with
at least this many.

**`ligation_modes`** (`['all', 'homotone']`, any of `all`, `homotone`,
`heterotone`) —
how a fragment's two DPM ligations are attributed to epitopes when the merged
BAM is split:

| Mode | |
|---|---|
| `homotone` | both ligations report the same epitope (cleanest signal) |
| `heterotone` | the two ligations disagree; each epitope gets a copy (these are the co-occurrence events) |
| `all` | every ligation end, so a homotone fragment contributes two records and a heterotone one contributes one to each |

`all` replaces what the previous pipeline called `--greedy`. A list: every
mode in it gets its own split BAMs, tracks, fragment files, h5ad matrices,
looms and h5mu. The cell whitelist does not depend on it — cells are judged on
every ligation either way. The test profiles set all three. On the command
line, a comma-separated string: `--ligation_modes homotone,all`.

**`allow_one_dpm`** (`false`) — accept a fragment when only one of its two
DPMs resolved. Such a fragment counts ONE ligation: in `all` and
`heterotone`, never in `homotone` (with one end unread, agreement cannot be
claimed). So `all == homotone + heterotone` still holds. `ep` keeps the mate
order: `H3K27me3_None` (R1's DPM read), `None_H3K27me3` (R2's). Adds 9–12% of
mapped reads on the two-genome library, mostly fragments whose R1 DPM was read.

**`align_incomplete_barcodes`** (`false`) — single-cell only: also align reads
whose barcode did not resolve (`OK:0`). Off by default because nothing after
the aligner counts them — split BAMs, tracks, matrices, fragments and readstats
all require `OK:1` — while they cost nearly all of the alignment time: their
R2 keeps the unclipped construct, which minimap2 takes ~300× longer to place
(20k pairs from a single-cell library: 1,720 CPU-s against 6 for resolved reads). At
~20% of a library that made single-genome runs take 2–4 h per alignment
chunk. They are still counted in the demultiplexing statistics
(`unusable_total`, `incomplete=…`, and `unusable_not_written`); the read-fate
and tag statistics then start from the resolved reads. Bulk always aligns
them. Under `allow_one_dpm` a read missing one DPM is `OK:1` and is kept.

### Coverage tracks

**`bigwig_normalization`** (`RPGC` | `CPM` | `BPM` | `RPKM` | `None`) —
bamCoverage `--normalizeUsing`:

| Value | |
|---|---|
| `RPGC` | reads per genomic content (1× coverage). The default: comparable across libraries of different depth |
| `CPM` | counts per million mapped reads |
| `BPM` | bins per million (TPM-like) |
| `RPKM` | reads per kilobase per million |
| `None` | raw counts, no scaling |

RPGC additionally needs an effective genome size, which the pipeline computes
from the reference minus `ignore_for_normalization`.

**`rna_bigwig_normalization`** (same values, default `CPM`) — transcriptome
coverage is normalised separately: RPGC scales by genomic content, which is
meaningless when reads pile onto exons and would misreport depth. CPM is
depth-comparable without that assumption. No blacklist is applied.

**`ignore_for_normalization`** (`['X', 'Y', 'M', 'MT', 'chrX', 'chrY',
'chrM']`) — contigs excluded when computing the normalisation factor (sex and
mitochondrial chromosomes distort depth). Both naming conventions are listed
so the same default works on Ensembl and UCSC references.

**`blacklist`** (`null`, a path, or a map keyed by genome name) — blacklist
override, for references whose directory has none or whose file is named
unusually. A path applies to every genome, a map to those named. A genome
with neither is processed without one, and the run log says so. The file may
be plain, gzipped (`.bed.gz`) or a `.zip` holding one `.bed`.

### BAM and fragment indexes

**`bam_index`** (`csi` | `bai`) — CSI handles contigs over 512 Mbp, which the
axolotl assembly has; BAI cannot address them.

**`fragment_index`** (`csi` | `tbi`) — the index written beside each fragment
file. CSI, the default, handles any contig length. Choose `tbi` for tools that
look for a `.tbi` (Signac, ArchR), on genomes whose chromosomes are all under
2^29 bp (about 537 Mbp; human and mouse are). A fragment file with a position
past that, on the axolotl assembly for example, gets a `.csi` even then: TBI
cannot hold it.

### References given as paths rather than names

| Parameter | Default | |
|---|---|---|
| `fasta` | `null` | Single-reference shorthand, equivalent to `genomes = '<path>'` |
| `gtf` | `null` | Annotation override, GTF or GFF3 (a GFF3 is converted to GTF on first use). Normally discovered inside the reference directory; set this only for a single-reference run, where it applies to that one |
| `default_genome_name` | `'genome'` | Name given to the single reference when it was supplied as a bare path rather than a name; it appears in `meta.genome` and so in output paths |

### Completion email

**`email`**, **`email_on_fail`** (`null`) — a completion report is mailed to
`email`; a failure report to `email_on_fail`, falling back to `email` when
only one is set. Nextflow sends it through the local sendmail/mail binary,
which is what an HPC login node normally provides. For a host without one,
add an SMTP block to the site config:

```groovy
mail {
    smtp.host = 'smtp.example.org'
    smtp.port = 587
    smtp.user = 'someone'
    smtp.password = 'secret'
}
```

A mail that cannot be delivered is logged as a warning; it never fails an
otherwise successful run.

---

## Advanced

### Alignment

**`minimap2_args`** (`''`) — extra minimap2 flags, appended after the ones
the pipeline derives. You do NOT need this for large references. `-I` is
computed from the reference (`Sizing.minimapIndexBatch`) and `--split-prefix`
is added whenever that leaves the index in more than one part, because a
split index changes the output format and samtools rejects the stream without
it. Do not pass `'-I 8G --split-prefix ...'` by hand, as was once advised:
minimap2 takes the LAST occurrence of a repeated flag, so an `-I` here
silently replaces the derived one — and 8G measured 7.6× SLOWER than the 16G
the pipeline uses, as well as inventing alignments a single-part search does
not make ([performance.md](performance.md#index-parts-fewer-is-faster-and-more-accurate)).
Legitimate uses: a preset other than `sr`, or a scoring change. An explicit
`-K` here also wins over the derived query batch size.

What adding flags does: they are appended to
`minimap2 -ax sr -t <cpus> -K <derived> [--split-prefix ...]`, so they add to
the `sr` preset, and where they name an option already given, the later value
wins — they override it. A second `-x` preset re-applies that preset's values
over `sr`. Three things to know:

- Index-time options (`-k`, `-w`, `-H`, `-I`) have no effect. The index is
  prebuilt with `-x sr` and cached, and minimap2 takes those settings from the
  index. Changing them means rebuilding it (a new `index_dir`).
- `-t` would override the thread count the task was given; leave it out.
- The cis/trans rescue re-aligns its candidates with the same extra flags, so
  a scoring change applies to both passes.

### Range tasks

**`range_records`** (`20000000`; a whole number, 1 or more) — how many
records one range task takes. After tagging, each library and genome is cut
into ranges of about this many records, from the chunks' indexes alone:
small contigs grouped whole, large ones cut at positions, the reads with no
position in blocks of chunks, and never more than 256 ranges however many
contigs the reference has (a 27k-contig assembly is still at most 256 tasks).
Each `RANGE_TASK` merges its range out of the chunks, ranks the duplicates
and runs the epitope split, read statistics, library profile and
fragment-store collection over it; the joins then concatenate the split BAMs
and sum the statistics. The output is the same read for read whatever the
number. At the default a range of a full PBMC lane takes about 14 minutes on
4 cpus, and the lane is ~95 tasks. A library smaller than one range is one
task. `conf/local-small.config` sets 1000000.

### Chemistry diagnostics

**`make_library_profile`** (`true`) — tables from the deduplicated reads,
counted by the range tasks, for plotting downstream: the cut-site distance (oD) per mate, and which motif
(RZ) cut each read by sample and epitope. Long-format CSV, so a library total
is a sum over rows rather than a separate file.

### Optional analyses and diagnostics

**`mappability`** (`false`) — per-bin mappability: the fraction of simulated
reads from each bin that align back to their own position at
`mapq_threshold`. Annotated onto the matrices and written as a bigWig track.

This replaces an earlier "cuttability" annotation that counted restriction
sites per bin. That was dropped after measurement: at 10 kb a bin holds ~95
cut sites with a CV of 0.16, 88.5% of bins sit within ±25% of the mean, and
site density correlates 0.01 with signal. It was a rescaling
indistinguishable from noise. (An earlier 0.66 correlation was an artifact of
1.2 Mb bins; the same measure is 0.09 at 10 kb.)

Mappability behaves differently. It is a mask, not a rescale: 75% of bins are
exactly 1.0 and need no correction at all, while ~4% fall below 0.5 and are
genuinely unmeasurable. It correlates 0.19 with signal, and — the reason it
earns its place — the ENCODE blacklist catches only 31–45% of the bins it
flags. On hg38 chr1 alone that is 991 bins (9.9 Mb) below 0.8 mappability
that nothing else masks. Off by default: it costs one alignment pass over the
reference, cached per (genome, read length, bin size) beside the aligner
indexes.

**`mappability_read_length`** (`150`) — read length to simulate. Should match
the reads being mapped: shorter reads are less uniquely placeable, so a track
built at the wrong length flatters or penalises the wrong regions.

**`mappability_stride`** (`200`) — spacing between simulated reads. 200 bp
gives ~50 reads per 10 kb bin, a binomial standard error of about 0.07 on the
per-bin fraction — enough to separate 1.0 from 0.5, which is the distinction
that matters. Halving it doubles the cost and halves nothing that is being
used.

**`adapter_scan_reads`** (`200000`; `0` = no scan) — diagnostic scan of the
first this-many raw R1 reads for adapter-like sequences. Reports only; it
never changes what is trimmed. Cheap, so it is on by default.

**`make_readstats`** (`true`) — per-barcode read statistics over the whole
deduplicated library (not the split BAMs), counted in fragments, and the read-fate table
(`statistics/read_fate/`) that follows every fragment to where it stopped.

**`make_library_depth`** (`true`) — library saturation curve: duplication
rate at 10 % … 100 % of the library, keyed on (R1 start, cell barcode). The
keys are collected while demultiplexing, so only reads that demultiplex
contribute. See [configuration.md](configuration.md#library-saturation).

**`make_mtx`** (`false`) — CellRanger-style MatrixMarket triplet
(matrix/barcodes/features) for the transcriptome, alongside the h5ad. Cells
only, since the format cannot mark a barcode. Only needed for tools that read
that layout, such as Seurat's Read10X.

**`split_outputs`** (`true`) — the grain of the per-epitope results. Off,
every sample is combined; on, each sample and epitope gets its own file. Either
way there is one set per ligation mode in `ligation_modes`.

| Output | `false` | `true` |
|---|---|---|
| split BAMs | not published (intermediates) | one per sample × epitope × mode, `outs/<genome>/bam/split/` |
| fragment files | one per epitope × mode, samples combined | one per sample × epitope × mode |
| h5ad | one per epitope × mode, samples stacked (`obs['sample']`); RNA one per genome | one per sample × epitope × mode; RNA one per sample |
| loom | one per mode (epitopes as layers), plus one RNA loom | the same, plus one per sample × epitope × mode in `outs/<genome>/loom/split/` (RNA: one per sample) |
| h5mu | one per mode, every sample and epitope | the same |
| bigwig | one per sample × epitope × mode | the same |

For the two-genome library (3 samples × 6 epitopes per genome) with the three ligation
modes, `true` gives 18 h5ad, 18 fragment files, 18 split BAMs and 18 looms per
mode per genome, next to one combined loom and one h5mu per mode. Each file
names its fields as the split BAMs do:
`<experiment>__<sample>__<epitope>__<mode>`.

**`publish_trimming_logs`** (`false`) — cutadapt reports are diagnostics
rather than results, and one is produced per chunk. Off by default; when off
they are never copied out of the work directory and are removed with the
other intermediates.

**`depth_key_length`** (`32`), **`depth_max_reads`** (`null`) — settings of
`epidex-depth`, the saturation-curve tool. `depth_key_length`: bases of R1
used to tell two molecules apart (1–32). `depth_max_reads`: a read cap for
very deep libraries. Neither currently changes what the pipeline produces: the
keys are written by `DEMUX` at the full 32 bases and `LIBRARY_DEPTH` reads them
as they are, so `depth_key_length` only applies to the tool's raw-R1 mode, and
`depth_max_reads` is not passed on at all. See
[configuration.md](configuration.md#how-long-should-the-key-be) for why 32
bases.

**`report_settings`** (`null`) — a settings file for the report
(`notebooks/settings.example.yml`: reference tracks, regions, figure formats).
Without one the report uses its defaults, derived from the run itself.

**`notebooks_dir`** (`${projectDir}/notebooks`) — where the report's code
(`render.R`, `epidex_report.Rmd`, `R/`) lives.

**`report_cpus`** (`4`), **`report_memory`** (`'auto'`), **`report_time`**
(`'4:00:00'`) — the report's Slurm job. `'auto'` sizes the memory from the
reads of the largest report (reports are rendered one reference after
another): 16 GB plus 0.1 GB per million reads, rounded up to 4 GB, at most
256 GB — 20 GB for a 1M-read test, 40 GB for a two-genome library's 237M-read mm10 half.
The reads are each library's `reads:` line in `statistics/*.tagstats.yaml`.
Measured whole-job peaks: 3.9 GB (1M test), 13 GB (its 212M-read hg38 half); its
mm10 half with every region in nine tornado region sets finished in 32 GB but used
all of it. Give a size (`'64G'`) to override it. The tornado plots
do not need more memory: they work within half of whatever the job has (or
`tornado_memory_gb` in the Report sheet's settings), running fewer matrices at
a time in less. Locally the report uses the machine's memory the same way.

### cDNA read cleanup

Measured on the gDNA + cDNA test library (2000 R1 reads): TSO 7.2% at the 5' end, sequencing
read-through 32.9%, polyA 24.7%, R2-construct read-through 3.8%. Trimmed
rather than left for the aligner to soft-clip: STAR's
`outFilterMatchNminOverLread` defaults to 0.66, so a read that is a third
adapter is rejected as "too short" even when its genomic part aligns
perfectly. Trimming is safe here because, unlike gDNA, nothing downstream
recovers a cut site from the clip.

**`cdna_tso`** (`'TAAGCAGTGGTATCAACGCAGAGTACATGGG;min_overlap=10'`) — 5' of
cDNA R1: the template-switch oligo, plus the three riboguanosines the
template switch adds (present in 94% of TSO-carrying reads, and not genomic —
leaving them on costs alignments). Empty disables the search. `min_overlap`
guards against cutadapt's default 3 bp match, which would clip a few bases off
any read that merely starts with "TAA" and shift its alignment start.

**`sequencing_adapter`** (`'AGATCGGAAGAGC'`) — sequencing read-through on a
short insert. This is a property of the library prep kit, not of the
sequencer: Element AVITI runs Illumina-compatible libraries and needs no
change. MGI/BGI DNBSEQ is the real exception, because DNB circularisation uses
its own adapters: `'AAGTCGGAGGCCAAGCGGTCTTAGGAAGACAA'`. Nextera/ATAC-style
kits use `'CTGTCTCTTATACACATCT'`. Run `epidex-adapters`
(`statistics/adapters`) to confirm against the data rather than guessing from
the platform.

**`gdna_adapter`** (`'AAACACCCAAGACT'`) — constant 3' adapter on genomic R1,
carried over from the previous pipeline. It is doing real work: 104 trims in
one chunk of the gDNA + cDNA test library and 3812 in one of the two-genome library, so it is not vestigial.

**`cdna_min_length`** (`20`) — trimmed cDNA reads shorter than this carry too
little transcript to place.

### Site and execution plumbing (prefer the site config for these)

**`reference_dir`** (`null`) — where the per-genome reference directories
live. A genome named in `genomes` (or in the workbook) is looked up as
`<reference_dir>/<name>/`, and its FASTA, GTF and blacklist are discovered
inside it. Adding a genome is then a matter of adding a directory, not
editing a config:

```
references/mm10/Mus_musculus.GRCm38.dna_sm.primary_assembly.fa.gz
references/mm10/Mus_musculus.GRCm38.102.gtf.gz
references/mm10/mm10-blacklist.v2.bed.gz
```

Discovery is strict: exactly one FASTA, at most one GTF and at most one
`*blacklist*.bed[.gz]` (or `*blacklist*.zip` holding one `.bed`). Several candidates is an error naming them, because
guessing would surface much later as wrong coordinates.

**`index_dir`** (`null`, a path, or `false`) — where built aligner indexes
are kept. A STAR index costs 27 minutes and 35 GB on a mouse genome and
depends only on the reference, so it is stored outside the work directory:
deleting `work/`, starting a new run, or running a different experiment no
longer rebuilds it. The same directory is where a hand-built index goes — an
index found there is used as-is and the build never runs, which is the
practical answer for a genome too large to index inside a pipeline job.
Defaults to the reference tree, giving `<reference_dir>/<genome>/index/`. Set
this when that tree is read-only or shared with other groups. Set it to
`false` to disable caching and build into the work directory. The cache is
keyed by genome NAME only: replacing the FASTA or GTF behind an existing name
means deleting that genome's index directory; nothing detects the swap for
you.

**`test_data_dir`** (`null`) — root of the bundled test datasets, used only
by the test profiles. Kept as a parameter because the data does not live
inside the pipeline.

**`test_dataset`** (`null`) — which bundled dataset a test profile runs;
resolved against `test_data_dir` in `main.nf`. Not meaningful outside those
profiles.

**`slurm_queue`** (`null`) — SLURM partition. `null` submits without `-p`, so
the cluster's own default partition is used — which is right far more often
than any name this file could guess. A partition name that does not exist is
rejected at submission, so a wrong default would fail every task of every run
at once, with a message about the queue rather than the work. Set it in a site
config when the default partition's time limit is too
short. `conf/slurm.config` sizes every task so that three attempts fit inside
twelve hours; a reference large enough to need longer than that (a 32 Gb
genome index, say) wants a longer partition named here. It is also the
partition `slurm_tmp_request = auto` checks.

**`tmp_dir`** (`null`) — a directory to try first for tasks' temporary files
(Python's `tempfile`, deepTools, `sort`, STAR). `null` lets each task find one
on the node it runs on. Before every task, `assets/tmpdir.sh` tries, in order:
`tmp_dir`; the job's own scratch (`$SLURM_TMPDIR`, a `/scratch/<job id>`-style
directory, `$TMPDIR`, `$TMP`, `$LOCAL_SCRATCH`); then the node's local disks
(`/scratch`, `/localscratch`, `/local`, `/lscratch`, `/tmp`, `/var/tmp`, local
file systems only). It takes the first one it can write to and reserve the
step's estimate in (`ext.tmp_bytes` in `conf/modules.config`: four times the
BAM for the cis rescue, twice for fragments, once for coverage; at least
512 MB). The space is reserved with `fallocate` and freed again, so a per-user
quota that `df` does not show rules a place out too; a tmpfs (memory) place is
used only by steps that write little. The task gets a private directory there,
which the container sees as `/var/tmp` (with `TMPDIR=/var/tmp`) wherever it is
on the host, and which is removed after the task. Only when no place has room
does the task use its work directory, with a warning in its `.command.log`. A
step that still runs out of space ("No space left on device", "Disk quota
exceeded") is retried, reserving twice as much each time.

**`slurm_tmp_request`** (`auto`) — how a job asks this cluster for local
temporary disk. `auto`: `epidex run` reads what the partition's nodes advertise
(`sinfo`: a disk-like generic resource such as `tmpspace` or `nvme`, and
TmpDisk), tries each form with `sbatch --test-only`, which checks a request
without submitting anything, and uses the first one Slurm accepts; when there
is none, nothing is requested. The run's notes say what it found. `none`: never
ask. Or the form itself: `--gres=tmpspace:{size}`, `--tmp={size}`,
`--gres=nvme:{gb}`, where `{size}` becomes the size with a unit (`14G`) and
`{gb}` the bare number. Only the steps with an estimate ask, for the estimate
plus 10 % and 1 GB, doubled on each retry, at most `slurm_tmp_max`. With plain
`nextflow run`, `auto` requests nothing.

**`slurm_tmp_max`** (`null`) — the most `slurm_tmp_request` asks for, e.g.
`100G`. Empty: with `auto`, 90 % of the most any node of the partition offers;
otherwise no ceiling.

**`container_image`** (default: `$EPIDEX_IMAGE`, else
`epidex-<version>.sif` of this pipeline's own version, in the pipeline
directory) — the single pipeline image. `containers/download_image.sh` and
`containers/build_image.sh` write the `.sif` there, so a run needs no setting to find it. Pinned to the version so an
older checkout never runs a newer image, or the reverse; a missing image stops
the run before any task with a message saying which file it expected. Point it elsewhere for an image kept outside the pipeline (a path), or
at a `docker://`, `oras://` or `https://` URI to have the head job pull it once
into `epidex/.container_cache` (override with `NXF_APPTAINER_CACHEDIR`
/ `NXF_SINGULARITY_CACHEDIR`). That cache must be on storage every node sees:
a node-local `/tmp` would make every job pull and unpack the image again, which
is what filled the 10 GB job tmp space in the old pipeline.

**`container_binds`** (`[]`) — extra bind paths, added to the ones derived
from the configured paths (see `conf/binds.config`). Normally empty: the
derivation covers the config, input, references, outputs and the image
itself. The usual exception is a symlink inside the input directory that
points to another root (`/home/...` from a directory under `/shared`): only
the directory itself is resolved, not the links in it. A list in a config file
(`container_binds = ['/home']`), or comma-separated on the command line
(`--container_binds /home,/scratch`).

---

## Overrides (not in `nextflow.config`)

Derived for every run, so they are declared in
[`conf/overrides.config`](../conf/overrides.config) rather than in
`nextflow.config`. Give one on the command line or in a site config only to
replace the derived value.

**`chunk_size`** (`null`; reads per chunk) — reads per FASTQ chunk. `null`
derives it from the size of R1: aim for 32 chunks, clamped to 1–10M reads.
Measured to suit both GRCh38 (the two-genome library: 7.96M × 32) and the 28 Gbp axolotl
assembly (the axolotl library: 3.2M × 32) ([performance.md](performance.md)). A
subsampled library falls under the floor and becomes a single chunk, so
`conf/local-small.config` sets 500000 to exercise chunking.

**`adapter_clip_length`** (`null`, a number, or `'R1=10,R2=93'`) — how much
of the 5' soft clip is ligated adapter rather than genome, which is what keeps
oD honest. Reads are aligned untrimmed and the aligner soft-clips the adapter
and barcode block; this is how much of that clip to step back over to reach
the cut site. A number applies to both mates; `'R1=10,R2=93'` sets them apart.
Either replaces the measurement below for every read.

`null` (the default) derives it per read and measures what the layout misses:

1. Each read's block is derived from the barcodes it carries — the Round 3
   (TAG3) barcodes come in four lengths, so R2's block is 86–89 bases on the
   shipped kit depending on the read.
2. A construct can put bases between the last barcode and the genome that no
   layout token describes, and every such base moves the read start one base
   off its cut site. So the pipeline measures it: `MEASURE_CLIP` reads the
   first ~400,000 records of each library's first aligned chunk (per genome)
   with the tagger itself, a ±30 bp window and the layout's own lengths, and
   takes the most common distance to the nearest cut site per mate. On
   the two-genome library that is 4 for R2 — rigidly 4 for every TAG3 and LIGTAG
   combination — and 0 for R1. Every chunk of the library is then tagged with
   the layout's block plus that offset.
3. The offset moves only on evidence: at least 500 reads at the most common
   distance, otherwise the layout's answer (0) stands. Ties go to the smaller
   correction.

The result, with the oD histogram it was read from, is published as
`statistics/adapter_clip/<library>__<modality>__<genome>.adapter_clip.yaml`
(`<library>` is the experiment name; see [outputs.md](outputs.md)).
cDNA has no cut sites and is not measured.

---

## Configuration outside `params`

**Why the config avoids certain constructs.** It is deliberately free of what
breaks under Nextflow 26: no dynamic Groovy in the params scope, no
`System.getenv`, no nf-core `custom_config_base` fetched over the network, no
igenomes. Everything the pipeline needs is in the repository.

**`process.container`** is a closure, `{ params.container_image }`, not a
plain reference: config statements interpolate as the file is parsed, so a
bare `params.container_image` would freeze the default and silently ignore an
override from the site config or the command line. Evaluated per task, it
sees the resolved value. It checks `params.containsKey('container_image')`
first: Nextflow also evaluates it once while setting up the session, before
the params exist, and would otherwise warn about an undefined parameter. Every process runs in the single pipeline image, with
`bash -euo pipefail`.

**`workDir`** sits beside the output directory — `<parent of outdir>/work` —
so a run's two directories live on the same filesystem and are found
together. Nextflow creates it if it is missing; `-w` overrides it for one run.
A `workDir` set in the site config overrides it for every run.

**`outputDir`** bridges `params.outdir` to `workflow.outputDir`, which is
where Nextflow 26 publishes workflow outputs; the two are separate settings,
and bridging them keeps `--outdir` working the way users expect.
`workflow.output.mode` is `copy`: outputs outlive the work directory and get
moved between machines, and copying lets the work directory be emptied
without touching anything under `outdir`.

**`cleanup`** (`!keep_intermediates`) is the backstop for whatever the
per-task sweeps in the workflow do not cover — the split BAMs, which have too
many optional consumers to sweep safely, and every task's `.command.*` files.
Nextflow only applies it once the run has finished, and only when it
succeeded, so a failed run keeps everything for inspection.

**The site config** is included with `includeConfig params.site_config`
BEFORE the profiles, on purpose: the apptainer profile derives its bind paths
from `reference_dir` and `container_image`, which the site config sets. Its
own `slurm` profile block (`resourceLimits`) is applied alongside the
pipeline's — the pipeline's slurm profile sets no `resourceLimits`, so nothing
is overwritten. With `-c` instead, the binds were computed before the site
config was read.

**Profiles.** `docker`, `singularity`, `apptainer` (auto-mounts, derived bind
paths, 2 h pull timeout), `local-small` (8 cpu / 14 GB ceiling), `slurm`
(SLURM executor, queue from `slurm_queue`), and the test profiles `test`,
`test_bulk`, `test_multigenome`. For `singularity`, `cacheDir` is created on
demand but `libraryDir` is deliberately not set: it refers to a Singularity
*library* this pipeline never uses, and Nextflow fails outright if that
directory does not already exist — even when the image is a local `.sif` that
needs no cache at all.

**Execution reports** are overwritten rather than refused on a `-resume`:
without `overwrite` a resumed run refuses to write the trace and carries on,
so the run that matters — the one that finished — would be the one with no
record of what it did. They are written into the run's own output directory,
on by default, because the times one actually wants are the ones from the run
nobody thought to ask about — a failed task's exit status, a peak RSS that
explains an OOM, the task that held up the critical path. `--trace false`
(or `--report`, `--timeline`) switches one off; `-with-trace` and friends
still work and override the file name. The file paths are plain strings: a
closure there is not evaluated, and its name would be used as the file name,
in the launch directory. The trace columns are listed explicitly in
`nextflow.config` and include `peak_rss`, `peak_vmem`, `rchar` and `wchar`,
which the sizing in `conf/slurm.config` was read from.

