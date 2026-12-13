# Configuration options

Every setting lives in [`nextflow.config`](https://github.com/scellgendev/epidex/blob/main/nextflow.config), apart from the
two derived overrides in [`conf/overrides.config`](https://github.com/scellgendev/epidex/blob/main/conf/overrides.config);
the reasoning and measurements behind each default are in
[parameters.md](modules/parameters.md), which is the reference. This page groups the
same settings by what they affect, and carries the longer write-ups. Anything
here can also be given on the command line (`--bin_size 5000`), in a site
config or in a profile.

### A note on boolean flags

Nextflow hands a value given on the command line to the *script* as a String,
and in Groovy every non-empty String is truthy - so a plain
`if (params.make_bigwigs)` is true for `--make_bigwigs false`. Every boolean
parameter here is read through `Flags.on()`
([`lib/Flags.groovy`](https://github.com/scellgendev/epidex/blob/main/lib/Flags.groovy)), which accepts
`true/false`, `yes/no`, `on/off`, `1/0`, and rejects anything else with an
error rather than silently picking a default. A value set in a config file or
profile arrives as a real boolean and is read the same way.

There is deliberately **no `nextflow_schema.json`**. Schema validation needs the
`nf-schema` plugin, which Nextflow downloads on first use — and the pipeline is
required to run without network access. `main.nf` validates the same things
directly instead: every enumerated parameter is checked at startup and rejected
with the list of allowed values, and inconsistent combinations
(an empty or misspelt `ligation_modes`, for instance) are reported before any
task is submitted. List parameters
(`ligation_modes`, `include_chromosomes`, `exclude_chromosomes`) take a
comma-separated string on the command line, `--ligation_modes homotone,all`.
A command-line parameter the pipeline does not declare stops the run at
launch with its name, rather than being silently ignored.

Per-process resources and tool flags are in
[`conf/modules.config`](https://github.com/scellgendev/epidex/blob/main/conf/modules.config). Memory that has to be derived
from the data — the aligners and their indexes — is declared in the module
itself instead, because config closures cannot reach `lib/`.

## Input and output

| Parameter | Default | |
|---|---|---|
| `config` | – | `.xlsx` workbook, a glob of them, or a ready `samplesheet.csv` |
| `input` | beside the workbook | Directory holding the library's `gDNA/` and `cDNA/` FASTQ directories |
| `outdir` | – | Results directory. The work directory is created beside it, `<parent>/work`, unless `-w` is given |
| `site_config` | – | The machine's config file (references, queue, ceilings); loaded like `-c` |
| `trace`, `report`, `timeline` | `true` | Execution reports in `<outdir>/pipeline_info/` |
| `keep_intermediates` | `false` | `false` deletes work files as soon as they are consumed. See [performance.md](dev/performance.md#disk-keep_intermediates) |

## Reference

| Parameter | Default | |
|---|---|---|
| `reference_dir` | `null` | Where the per-genome directories live. A genome *name* resolves to `<reference_dir>/<name>/` |
| `genomes` | `null` | Which references this run uses: a name, `'hg38,mm10'`, a list, a map, or a bare path |
| `fasta` | `null` | Single-reference shorthand, equivalent to `genomes = '<path>'` |
| `gtf` | `null` | Override, GTF or GFF3. Normally discovered in the reference directory; set only for a single-reference run |
| `blacklist` | `null` | Override: a path for every genome, or a map keyed by genome name |
| `default_genome_name` | `genome` | Name for a reference given as a bare path; appears in `meta.genome` and in output paths |

### One directory per genome

The workbook's `Well to genome` or `Sample to genome` table (or, with samples
side by side, its `Genome(s)` row) names a genome, and that name is resolved to
a directory:

```
references/
├── hg38/  Homo_sapiens.GRCh38.dna_sm.primary_assembly.fa.gz
│          Homo_sapiens.GRCh38.116.chr.gtf.gz
│          hg38-blacklist.v2.bed.gz
└── mm10/  Mus_musculus.GRCm38.dna_sm.primary_assembly.fa.gz
           Mus_musculus.GRCm38.102.gtf.gz
           mm10-blacklist.v2.bed.gz
```

```bash
--reference_dir /refs --genomes hg38,mm10
```

Adding a genome means adding a directory — no config to edit. The FASTA, GTF
and blacklist are discovered inside it, and each genome keeps **its own**: a
two-species run has two annotations, and they are threaded through the
aligners, the tagger and the matrices by genome name.

Discovery is strict on purpose: exactly one FASTA, at most one annotation, at
most one `*blacklist*.bed[.gz]` (or `*blacklist*.zip` holding one `.bed`). Two candidates is an error that names them, because
guessing would surface much later as wrong coordinates. The run log states what
each genome resolved to.

**The annotation may be GTF or GFF3.** A GTF (`*.gtf.gz`, `*.gtf`) is used as
it is; a GFF3 (`*.gff3.gz`, `*.gff3`, `*.gff.gz`, `*.gff`) is converted to GTF
once, on the genome's first run, and cached as `index/annotation.gtf.gz`. When a
directory holds both, the GTF is used. The conversion reads Ensembl, GENCODE and
RefSeq layouts: gene names come from `Name`, `gene_name` or `gene`, a
transcript with CDS but no exon lines gets its CDS as exons, and a file without
a gene layer makes each top-level transcript its own gene. On Ensembl's mouse
annotation it reproduces Ensembl's own GTF gene for gene and exon for exon.

`genomes` also takes a list, a map of names to directories or FASTAs, or a bare
FASTA path; every form is listed in [parameters.md](modules/parameters.md#input-and-output).

### Built indexes are cached beside the reference

A STAR index for a mouse genome is 27 minutes of CPU and 35 GB of RAM, and it
depends on nothing but the reference. Building it inside the work directory
meant paying for it again after every `rm -rf work`, and for every experiment
processed separately.

Indexes therefore live outside the work directory, next to the reference they
were built from:

```
references/mm10/Mus_musculus.GRCm38.dna_sm.primary_assembly.fa.gz
references/mm10/Mus_musculus.GRCm38.102.gtf.gz
references/mm10/index/genome.fa.gz          bgzipped + faidx'd reference (.fai, .gzi)
references/mm10/index/chrom.sizes           contig lengths
references/mm10/index/genome.mmi            minimap2 (genome.I16G.mmi when the index is split)
references/mm10/index/star_index/           STAR
references/mm10/index/cut_sites/AGCT-TGCA/  restriction motif positions
references/mm10/index/mappability/          per-bin mappability, when enabled
references/mm10/index/restricted_<digest>/  with map_only_included_chromosomes
```

The cut-site directory is named for the motifs it holds, sorted and joined, so
changing `restriction_motifs` builds a new one rather than reusing an index of
the wrong enzymes. Every read chunk loads it, because a chunk's reads are
spread across the whole genome; scanning the FASTA instead costs about a minute
per 3 Gbp, per chunk.

Nothing needs to be enabled. The run log names the directory it will use:

```
genome 'mm10': .../references/mm10/Mus_musculus.GRCm38.dna_sm.primary_assembly.fa.gz
         index cache: .../references/mm10/index
```

| setting | effect |
| --- | --- |
| `index_dir = null` (default) | cache under `<reference_dir>/<genome>/index` |
| `index_dir = '/scratch/indexes'` | cache there instead, for a read-only reference tree |
| `index_dir = false` | no cache; indexes are rebuilt in the work directory |

Two consequences worth knowing:

**A prebuilt index put there by hand is used as-is.** If `star_index/` already
exists, the build process does not run at all. That is the only practical route
for a reference too large to index inside a pipeline job — build it once with
whatever resources it takes, drop it in, and every run afterwards just uses it.

**The cache is keyed by genome name, not by content.** Replacing the FASTA,
GTF or GFF3 behind a name that already has an index means deleting that genome's
`index/` directory; nothing detects the swap. The alternative — a content hash
in the path — would make the directory unguessable, and an unguessable
directory cannot be populated by hand, which is the more valuable property.
Each index records what it was built from in `star_index/mabid_index_source.txt`.

Do not start two runs against the same not-yet-built genome at the same time:
they will both build into the same directory. Build once (any single run will
do), then fan out.

### There is no `split_by_genome`

How many references the run uses is what decides whether reads are routed to
their own genome before alignment: more than one means split. It is derived,
not configured, because a flag that disagreed with the reference count would
map reads against the wrong genome and produce plausible-looking output.

### Contig naming: UCSC or Ensembl, either way

Assemblies disagree about one prefix and nothing else — Ensembl calls a
chromosome `1`, UCSC calls it `chr1`. Mixing a UCSC blacklist or GTF with an
Ensembl FASTA is easy to do, and every failure it causes is silent: the
blacklist filters nothing, no read is assigned a gene, and the output looks
entirely plausible.

Every place two files' contig names meet therefore reconciles them:

| | |
|---|---|
| blacklist vs reference | `BAM_COVERAGE` and `tiles.py`, against the reference's own contig list |
| GTF vs alignments | `GeneIndex` indexes each gene under both spellings |
| `include_chromosomes = ['standard']` | detects the canonical set by contig *core*, so it works on either |
| `ignore_for_normalization` | ships both spellings by default |

The reference is always the authority — names are translated onto its spelling,
never the reverse.

**It warns when it has to.** If the GTF's naming differs from the alignments',
the tagger prints:

```
WARNING: contig naming differs -- alignments are ensembl, the GTF is ucsc.
Names are reconciled automatically; check that the GTF matches this assembly.
```

Reconciling is the right default, but a prefix difference usually means the two
files came from different sources, and they may disagree about more than a
prefix — a GTF built against a different assembly patch will line up by name
and still be wrong.

Blacklists get one further normalisation in `BAM_COVERAGE`: they are
decompressed if gzipped and cut to three columns, because deepTools 4's Rust
backend does neither and panics with `Invalid BED format` on a stock ENCODE
file, which ships gzipped with four columns.

## Read handling

| Parameter | Default | |
|---|---|---|
| `gdna_read_mode` | `pe` | `pe` \| `r1` \| `r2`. Which mates are **mapped**. `r1`/`r2` exist for libraries where one mate is unusable |
| `cdna_read_mode` | `r1` | The only working value for 150 bp chemistry: cDNA R2 is barcode construct end to end and carries no transcript |
| `max_fragment_length` | `5000` | Pairs spanning more are treated as religated: they keep their mate tags but get the `fL=0` sentinel |
| `rescue_cis_ties` | `true` | Master switch for the cis/trans rescue: a second alignment pass over the trans-looking pairs only, which relocates the ones that can sit together at no cost in alignment score and tags them `mR`/`mQ`. gDNA paired-end only. Costs +7% wall clock on hg38/mm10 and +43% on a fragmented assembly. See [cis_rescue.md](dev/rescue.md) |
| `rescue_min_margin` | `50` | How far the winning cis reading must beat the next-best reading of the same pair, in alignment score. **Higher is stricter** — it is a floor, unlike the AS deficit (fixed at 0), where lower is stricter |
| `rescue_min_pair_score` | `0` | Floor on the winning pair's total alignment score. Inactive by default |
| `rescue_passes_mapq` | `true` | Let a rescued read past `mapq_threshold`. MAPQ reflects how many equally good placements a mate has; the pair constraint is what resolves between them |
| `rescue_max_alternatives` | `20` | minimap2 `-N` for the second pass only |
| `rescue_max_dinucleotide` | `0.5` | Skip a candidate pair when either mate's commonest 2-mer covers more than this fraction of it; `1.0` disables |
| `chunk_size` | `null` | Not in `nextflow.config` (an override in `conf/overrides.config`). Reads per chunk; `null` derives it from the size of R1 |

`gdna_read_mode` decides what is **mapped**, never what is **counted**. A
fragment carries two DPM ligations, and both are counted in every read mode:
the second DPM is known from demultiplexing whether or not its mate was
aligned.

## Alignment and filtering

| Parameter | Default | |
|---|---|---|
| `mapq_threshold` | `10` | Applied consistently by the tagger, the splitter, fragments and matrices |
| `restriction_motifs` | `['TGCA', 'AGCT']` | HpyCH4V, AluI |
| `motif_upstream` | `10` | Maximum `oD` upstream of the assigned cut site |
| `motif_downstream` | `4` | …and downstream |
| `require_mate_cut_site` | `true` | `pe` only: **both** aligned mates must start on a restriction site, not only R1 — see below |
| `count_trans_pairs` | `false` | Count pairs whose mates aligned to different contigs in the matrices and tracks ([The cis rescue](dev/rescue.md#what-a-pair-that-stays-trans-contributes)) |
| `allow_one_dpm` | `false` | Accept fragments with one resolved DPM — see [below](#allow_one_dpm-counting-a-fragment-whose-second-dpm-did-not-resolve) |
| `align_incomplete_barcodes` | `false` | Single-cell: also align reads whose barcode did not resolve (never counted, and slow to align) — see [parameters](modules/parameters.md) |
| `minimap2_args` | `''` | Extra flags, appended after the derived ones: they add to the `sr` preset and override any option given twice. Not needed for large references, whose `-I` and `--split-prefix` are derived. See [parameters.md](modules/parameters.md#alignment) |
| `adapter_clip_length` | `null` | Not in `nextflow.config` (an override in `conf/overrides.config`). `null` derives it per read from the barcodes it carries (R1's DPM block, R2's whole barcode stack) and adds the offset measured per library by `MEASURE_CLIP`. See [parameters.md](modules/parameters.md#overrides-not-in-nextflowconfig) |

### The cut-site test in each read mode

Every aligned read is tested: is there an AluI or HpyCH4V site within
`motif_upstream`/`motif_downstream` of its corrected 5′ end? None, and it fails
with `RR=no_motif_nearby`. Each mate is corrected by its **own** adapter block —
R1's DPM, R2's whole barcode stack — so the test means the same on either:

| mode | reads tested | clip used | at `oD = 0` (two-genome library, hg38) |
|---|---|---|---|
| `r1` | R1 | R1's block | 99.5% |
| `r2` | R2 | R2's block | 99.1% |
| `pe` | both mates, separately | each its own | R1 99.4%, R2 99.1% |

In `pe` both mates are tested, but counting follows **R1 alone**, so without
more a fragment whose R2 found no site would still be counted on R1's strength.
`require_mate_cut_site` (default on) makes the pair answer for both ends — the
fragment was cut at both, so both should sit on a site. When exactly one mate
fails, the other is failed too, with its own reason, `RR=mate_no_motif_nearby`,
so the loss is attributed to this rule and not to the enzymes.

What it costs, measured on the two-genome library: **25,696 of hg38's 528,176 counted
fragments (4.9%)** and 10,635 of mm10's 154,679 (6.9%). The failures are nearly
symmetric — on hg38, 25,696 pairs have R1 on a site and R2 not, 26,012 the other
way round — so this is not R2's adapter clip being off; about one pair in twenty
has an end that is simply not at a cut site. The second group was never counted
anyway, because counting follows R1.

Only a mate that was *tested and failed* can veto. One that was never tested —
unaligned, or already failed for MAPQ or its barcode — says nothing about the
digest, so it does not sink its partner. A vetoed mate keeps the `RZ`/`oD` of
the site it did find and its `DS`, but is qcfail and carries no `cM`, so
nothing counts it, and duplicate ranking skips it.

The check needs both mates side by side, which is only true straight out of the
aligner, so it runs in the per-chunk tagger (`epidex-tag --stage chunk`).
The whole-file `--stage all` refuses the flag rather than silently skip it.

## Adapter trimming

Only 3' read-through is removed. The 5' DPM stays on the read so the aligner
soft-clips it and the tagger can recover the cut site.

| Parameter | Default | |
|---|---|---|
| `cdna_tso` | `TAAGCAGTGGTATCAACGCAGAGTACATGGG;min_overlap=10` | Template-switch oligo plus the three riboguanosines the switch adds |
| `sequencing_adapter` | `AGATCGGAAGAGC` | Illumina read-through. MGI/DNBSEQ needs `AAGTCGGAGGCCAAGCGGTCTTAGGAAGACAA`; Nextera `CTGTCTCTTATACACATCT` |
| `gdna_adapter` | `AAACACCCAAGACT` | Constant 3' adapter on genomic R1 |
| `cdna_min_length` | `20` | |
| `publish_trimming_logs` | `false` | Per-chunk cutadapt reports. When off they are deleted with the other intermediates |

The adapter scan (`adapter_scan_reads`, on by default) checks the raw reads against these
settings rather than guessing from the platform. The scan reports; it never
changes what is trimmed.

## Chromosome selection

| Parameter | Default | |
|---|---|---|
| `include_chromosomes` | `[]` | Empty keeps every contig. Otherwise any of `standard` and contig names, combined: `['standard', 'chrEBV']` |
| `exclude_chromosomes` | `[]` | Contig names removed from what `include_chromosomes` kept |
| `map_only_included_chromosomes` | `false` | Align against the selected contigs only, instead of the whole reference |

The selection applies to the split BAMs — their reads and their headers — and
so to everything made from them: coverage tracks, fragment files, matrices,
looms and MuData. The tagged BAM (`make_tagged_bam`) keeps every record. Alignment uses the whole
reference unless `map_only_included_chromosomes` is set.

`standard` detects the canonical set from the `.fai` and is naming-agnostic, so
it matches Ensembl (`1..19,X,Y,MT`) and UCSC (`chr1..chr19,chrX,chrY,chrM`)
alike, where a `^chr` pattern would select **nothing** on an Ensembl
reference. This is what keeps the tens of thousands of unplaced contigs of
assemblies like axolotl out of the results. It is separate from `ignore_for_normalization`, which only
affects coverage scaling. See [parameters.md](modules/parameters.md#chromosome-selection).

## Indexing

| Parameter | Default | |
|---|---|---|
| `bam_index` | `csi` | BAI cannot address contigs over 512 Mbp, which the axolotl assembly exceeds |
| `fragment_index` | `csi` | `tbi` for tools that look for one (Signac, ArchR); a file with a position past 2^29 bp (axolotl) still gets a `.csi` |
| `index_dir` | `null` | Where built aligner indexes are cached — see [Built indexes are cached beside the reference](#built-indexes-are-cached-beside-the-reference) |

STAR's own sizing parameters (`--genomeSAindexNbases`, `--genomeChrBinNbits`,
`--genomeSAsparseD`, `--limitGenomeGenerateRAM`) are **not** configuration.
They are computed per reference in `modules/star_genomegenerate`, because STAR
validates none of them and a value chosen for a mammalian genome silently
produces a broken index on anything else. Set `ext.args` for
`STAR_GENOMEGENERATE` to override any of them; an explicitly supplied flag
suppresses the computed one rather than being appended alongside it.

## Library saturation

| Parameter | Default | |
|---|---|---|
| `make_library_depth` | `true` | Write the saturation curve to `statistics/library_depth/` |
| `depth_key_length` | `32` | Bases of R1 used to tell two molecules apart, alongside the cell barcode. Only read by `epidex-depth --r1`; the keys `DEMUX` writes are always 32 bases, so it does not change a pipeline run |
| `depth_max_reads` | `null` | Read cap for `epidex-depth`. Not passed on by the pipeline, so it has no effect on a run |

The curve reports, at 10 % … 100 % of the library, what fraction of reads are
duplicates. Flat by 100 % means deeper sequencing buys little; still rising
means there is complexity left. Subsamples are nested — a read's bucket is a
hash of its name — so 10 % ⊂ 20 %, as real deeper sequencing would be.

**A molecule is `(R1 start, cell barcode)`, not R1 alone.** That distinction is
not cosmetic on this assay. R1 begins at a restriction cut site, so two
molecules from *different cells* cut at the same AluI/HpyCH4V site have
byte-identical R1 starts. Measured on the two-genome library:

| keyed on | duplication at 100 % |
|---|---|
| R1 start only | 77.7 % |
| **R1 start + cell** | what the pipeline reports (see the key-length table below) |
| the tagger's own dedup (position + barcode) | 54.6 % (hg38) |

Of the reads an R1-only key called duplicates, **51.7 % span more than one cell
barcode** — they are provably different cells. The R1-only curve also saturates
against the number of restriction fragments in the genome (~55M for GRCh38,
against 58.7M "unique" reads observed) rather than against library complexity.
On a 1M-read subsample the two keys give 10.1 % and 1.5 % respectively.

The cell barcode is only known after demultiplexing, so the keys are collected
*during* it (`epidex-demux --depth-keys`), in the pass that is already
reading every read. Two consequences:

- Only reads that demultiplex contribute, so the curve describes the **usable**
  library rather than the flowcell. On the two-genome library that is 80.3 % of reads.
- Nothing re-reads the FASTQs, which matters because they are swept as soon as
  `SPLIT_BY_GENOME` consumes them. The keys are ~9 stored bytes per read.

### What it still does not correct

Sequence matching is exact, so a sequencing error in the first
`depth_key_length` bases splits a duplicate off as a new molecule. At Q30 that
is `1 − 0.999³² ≈ 3.1 %` of reads, and the 5′ bases are the highest-quality
part of a read, so realistically 1–3 % relative. It **understates**
duplication — the opposite direction to the cut-site collision it replaced,
and roughly twenty times smaller.

### How long should the key be?

Measured on the full two-genome library (211.5M demultiplexed R1 reads, both
references), duplication at 100% for a key of `(first k bases of R1, cell)`,
hashed rather than packed so `k` is not capped at 32:

| key | duplication |
|---|---|
| R1[:32], **no cell** | 78.34% |
| R1[:12] + cell | 99.34% |
| R1[:16] + cell | 93.55% |
| R1[:20] + cell | 75.06% |
| R1[:24] + cell | 71.63% |
| R1[:28] + cell | 70.81% |
| **R1[:32] + cell** (default, and the packing's maximum) | **70.28%** |
| R1[:40] + cell | 69.18% |
| R1[:48] + cell | 68.28% |
| R1[:64] + cell | 67.14% |
| R1[:96] + cell | 65.07% |
| *the tagger's dedup: cut position + barcode + mate* | *69.76%* |

The reconstruction at k = 32 gives 70.28% against the pipeline's own curve's
70.31% on the same library, so the table measures what the pipeline reports.

Three regimes:

- **Below ~24 bases the key is too short.** The first twelve are the DPM, its
  common T, the A-tailing T and the cut-site remnant (`TTC(A/T)`), three of
  which are fixed in >96% of reads; what is left cannot tell molecules apart.
- **Around 24–32 it has converged.** 32 bases sit 0.5 points from the tagger's
  position-based answer, an independent measure that never looks at sequence.
- **Beyond 32 it keeps falling at a steady ~0.1 point per base, and that is
  sequencing error, not precision.** A duplicate is split off whenever one of
  its extra bases is miscalled. Going from 32 to 96 bases splits 7.4% of the
  duplicates, ~0.12% per added base — the Q29–Q30 error rate. Genuinely
  resolving distinct molecules would plateau once the key is unique in the
  genome; this does not plateau, it drifts.

So a longer key buys at most about half a point of genuine separation, less
than it then loses to errors, and needs a 128-bit key to get it. The **cell
barcode** is what matters: leaving it out moves the number by 8 points. The key
length beyond 32 moves it by less than one.

## Mappability

`mappability = true` measures, per bin, the fraction of simulated reads that
align back to where they came from — using **this run's own aligner, index and
MAPQ threshold**, because the question is not "is this region unique in
principle" but "would a read from here have survived this pipeline".

It is written as `var['mappability']` on the h5ad (and so the h5mu), as a
`mappability` row attribute on the looms, and as a bigWig beside the coverage
tracks on the same bin grid.

| Parameter | Default | |
|---|---|---|
| `mappability` | `false` | Off: it costs one alignment pass over the reference |
| `mappability_read_length` | `150` | Match the reads being mapped |
| `mappability_stride` | `200` | ~50 simulated reads per 10 kb bin |

Cached beside the aligner indexes under
`<reference>/index/mappability/rl<read_length>/<bin_size>/`, so it is built once
per reference and read length. Measured on the full GRCm39: 13.3M simulated
reads, **under 5 minutes** at 12 threads.

### It is a mask, not a rescaling

On GRCm39 at 10 kb with 150 bp reads, the median bin is **1.000** — three
quarters of the genome needs no correction at all. But 12.0% of bins fall below
0.8 and 6.8% below 0.5, and those are unmeasurable rather than empty.

So the useful operation is usually to **exclude** low-mappability bins, not to
divide by the value. Dividing a bin at 0.05 by 0.05 turns twenty reads into
four hundred and manufactures a peak. A bin with no simulated reads at all —
an assembly gap — is `NaN`, deliberately distinct from 0.0.

### Why it is not redundant with the blacklist

The ENCODE blacklist catches only part of what this flags. On GRCh38
chromosome 1:

| | bins flagged | already blacklisted | **missed** |
|---|---|---|---|
| mappability < 0.8 | 1,443 | 31.3% | **991 (9.9 Mb)** |
| < 0.5 | 946 | 44.6% | 524 |
| < 0.25 | 593 | 58.9% | 244 |

### What this replaced, and why

An earlier version annotated **cuttability** — restriction sites per bin — as a
normalisation denominator. It was removed after measurement:

- At 10 kb a bin holds ~95 AluI+HpyCH4V sites with a CV of **0.161**, and
  **88.5%** of bins sit within ±25% of the mean. The correction was
  indistinguishable from noise.
- Site density correlates **0.01** with observed signal at 10 kb (per-enzyme:
  AluI +0.11, HpyCH4V −0.11).
- An earlier reported correlation of 0.66 was an **artifact of 1.2 Mb bins**.
  The same measure is 0.38 at 249 kb, 0.21 at 50 kb and **0.09 at 10 kb**.
- Counting fragments from an in-silico digest is not a separate option:
  fragments = cuts + 1, so per-bin fragment count and cut-site count correlate
  **1.0000**. Only a *size-filtered* fragment count differs — and the double
  digest is fine enough (median fragment 67 bp, 39.5% under 50 bp) that the
  filtered count is nearly unrelated to the unfiltered one.

Cuttability would matter at sub-kb bins, where site density is genuinely lumpy.
At 10 kb it does not.

## Outputs

| Parameter | Default | |
|---|---|---|
| `make_bigwigs` | `true` | |
| `make_loom` | `true` | Assembled from the h5ad matrices, which are built for it even when `make_h5ad` is off |
| `make_h5ad` | `true` | Whether the h5ad matrices are *published*. Off, they are still built when a loom or h5mu needs them, and removed once those are written |
| `make_h5mu` | `true` | One MuData per genome and ligation mode, from the same h5ad matrices |
| `make_fragments` | `true` | Single-cell gDNA. In `r1`/`r2` mode each line is the read's own aligned insert rather than a whole fragment |
| `make_fragment_store` | `false` | Every fragment once, with both ends' epitopes, as Parquet; single-cell gDNA. See [outputs](outputs.md) |
| `make_tagged_bam` | `false` | The deduplicated library BAM, every read once, in `outs/<genome>/bam/`. Nothing else needs it; the split BAMs are made either way. See [outputs](outputs.md) |
| `make_report` | `false` | Render the QC report when the run has succeeded. See [QC report](#qc-report) |
| `make_mtx` | `false` | CellRanger-style MatrixMarket triplet for the transcriptome |
| `mappability` | `false` | Per-bin mappable fraction, annotated onto every matrix and written as a track. See [Mappability](#mappability) |
| `adapter_scan_reads` | `200000` | Raw R1 reads scanned for adapter-like sequence; `0` skips the scan |
| `make_readstats` | `true` | Per-barcode read statistics over the whole deduplicated library, `statistics/*.readstats.csv`, and the read-fate table, `statistics/read_fate/*.read_fate.csv` |
| `make_library_depth` | `true` | Saturation curve, see [Library saturation](#library-saturation) |
| `make_library_profile` | `true` | The `statistics/chemistry/` tables: cut-site distance per mate, and restriction motif per sample and epitope, over the deduplicated library |
| `split_outputs` | `true` | `true` publishes the split BAMs and makes the fragment files, h5ad and looms one per sample × epitope × ligation mode; `false` combines the samples (one per epitope × mode). The combined loom and the h5mu are made either way. See [parameters.md](modules/parameters.md#optional-analyses-and-diagnostics) |
| `ligation_modes` | `['all', 'homotone']` | The ligation views to produce. Each mode listed gets its own split BAMs, tracks, fragment files, h5ad matrices, looms and h5mu. The test profiles run all three. `all` replaces the old pipeline's `--greedy`. The cell whitelist does not depend on it |
| `publish_trimming_logs` | `false` | Per-chunk cutadapt reports, see [Adapter trimming](#adapter-trimming) |

`ligation_modes` describes how a fragment's two DPM ligations are attributed:
`homotone` when both report the same epitope, `heterotone` when they disagree
(each epitope gets a copy — these are the co-occurrence events), `all` for every
ligation end exactly once, which is the only additive view
(`all == homotone + heterotone`) and the one the cell whitelist is tallied
from.

## Matrices and coverage

| Parameter | Default | |
|---|---|---|
| `bin_size` | `10000` | One width for bigwigs, looms and h5ad, so tracks and matrices stay comparable. Halving it doubles every matrix |
| `min_gdna_counts_per_cell` | `100` | Sets `is_cell` for gDNA: counts per `CB` summed over **all** epitopes, only those a matrix holds (not blacklisted, on the chromosome set). The h5ad/h5mu keep every barcode and mark it; the looms keep the cells |
| `min_umis_per_cell` | `10` | The RNA equivalent, in UMIs (reads with a gene, after UMI deduplication). A barcode is judged per modality, so a cell with signal in only one library is not lost from the other |
| `barnyard_min_fraction` | `0.9` | Barnyard wells only (a well listing several genomes, `hg38;mm10`): a barcode is called for a genome when at least this share of its confidently aligned fragments landed there; below it, it is `mixed`. A called barcode is kept only in its own genome's matrices, a mixed one in none |
| `barnyard_min_fragments` | `100` | A barcode below `barnyard_min_fraction` with fewer fragments than this is `uncertain` rather than `mixed`; the mixed rate in `*.barnyard.yaml` counts only barcodes with at least this many |
| `bigwig_normalization` | `RPGC` | `RPGC` \| `CPM` \| `BPM` \| `RPKM` \| `None` |
| `rna_bigwig_normalization` | `CPM` | RPGC scales by genomic content, which is meaningless for reads piling onto exons |
| `ignore_for_normalization` | `['X','Y','M','MT','chrX','chrY','chrM']` | Both naming conventions, so one default serves both reference styles |

## Barcodes and demultiplexing

### The tag libraries

`assets/tags/*_tags.csv` hold the barcode sequences per kit and modality, with a
`#@layout` block declaring the read structure. They live outside the container
image, so editing one needs no rebuild.

Columns: `CATEGORY, NAME, SEQUENCE, NUM_MISMATCHES, WELL, LEGACY_NAME`.

Categories: `DPM` (antibody barcodes), `LIGTAG` (the constant ligation tag),
and `TAG1`, `TAG2`, `TAG3`, the tags of split-pool Rounds 1, 2 and 3. TAG1 is
the plate well of the sample (its `WELL` column); a bulk library carries only
`TAG3` tags, for library complexity. The single-cell gDNA R2 reads
`TAG3|SPACER|TAG2|SPACER|TAG1|SPACER|LIGTAG|SPACER|DPM` from its 5′ end.
`LEGACY_NAME` is the tag's name before 0.3.0, kept for diagnostics only; the
pipeline does not read it.

There is **no `ENABLED` column**. Every tag in these files is in play; to take
one out, delete its row. The column existed to switch antibodies off by hand,
and every row of the shipped files read `TRUE`, so it was noise in
the one place a reader looks for the sequences. Two narrower mechanisms cover
what it was for, and both still apply:

- **DPMs are restricted to those the workbook names** in its `DPM tag`
  table. A run prints what it kept — `using 6 of 96 DPMs, the ones named in the
  DPM-to-target table`. This is the mechanism to use for an unused antibody, and
  it also lets `auto` mismatch tolerances be computed from the sequences
  actually in play rather than from all 96.
- **Categories not named in `READ1`/`READ2`** never reach the generated config.

A workbook that carries its own `ENABLED` column in `Adapter configuration` is
still honoured — that sheet is user-supplied, and the reader defaults a missing
column to enabled.

### `allow_one_dpm`: counting a fragment whose second DPM did not resolve

A run parameter, off by default:

```
params.allow_one_dpm = true      // or --allow_one_dpm true
```

It is a run parameter rather than a tag-library key (`#@layout
ALLOW_ONE_DPM`, where it once lived) because everything else in that file is a
fact about the kit — layout, sequences, UMI flanks — while counting a
half-resolved fragment is a choice about the analysis, like `ligation_modes`.
As a tag-library key it could only be tried by editing a tracked file, and a
run killed mid-way left it switched on for every later run. The demultiplexer
takes it on its command line and overrides any `ALLOW_ONE_DPM` an adapter
config still carries; a tag library that sets it gets a note saying it is
ignored.

It is safe on a cDNA library, which has no DPM: a fragment is only required to
have "at least one DPM" where the layout has DPM slots.

A ChromaPlex fragment carries two DPM ligations. Normally both must resolve for the
fragment to demultiplex at all, so a fragment with one readable DPM is rejected
as `barcode_incomplete`. Measured on the two-genome library, that is **9.4%** of mapped
reads on hg38 (127,314 of 1,355,833) and **11.8%** on mm10 (53,427 of 451,317).
A further 3,089 and 1,060 resolved neither DPM and stay invalid either way.

With the flag on, a fragment demultiplexes when **at least one** DPM resolved.
The `ep` tag still names the two ends by mate, so which end survived is not
lost: `H3K27me3_None` is a fragment whose R1 DPM was read and whose R2 DPM was
not, and `None_H3K27me3` the reverse. `None_None` remains invalid.

**How it is counted.** A half-resolved fragment goes to `all` and to
`heterotone`, **one** record each, and not to `homotone`:

| fragment | `all` | `homotone` | `heterotone` |
|---|---|---|---|
| `H3K4me3_H3K4me3` | 2 × H3K4me3 | 2 × H3K4me3 | — |
| `H3K27ac_H3K4me3` | 1 each | — | 1 each |
| `H3K4me3_None` | **1** × H3K4me3 | — | **1** × H3K4me3 |
| `None_None` | — | — | — |

Not `homotone`, because that mode is the claim that both ends report the same
epitope, and with one end unread the other antibody could have been anything.
`heterotone` makes no such claim beyond "not known to be the same".

Every fragment therefore lands in exactly one of `homotone` and `heterotone`, so
**`all == homotone + heterotone`** holds per epitope file with the flag on as
well as off. Putting half-resolved fragments in both modes breaks that: on
the two-genome library (hg38), sampleA H3K9me3 it made the sum 151,013 against an `all` of
148,649, over-counting by exactly the 2,364 half-resolved fragments.

The ligation that was read is a real event, so it is reported; the one that was
not is not invented. It therefore weighs the same in a matrix or a track as each
half of a heterotone fragment, and half as much as a homotone fragment, which
observed two ligations.

**A caveat before turning it on.** These fragments are, by construction, ones
where a barcode read failed, and the failures are not symmetric. On
the two-genome library (hg38) the surviving DPM is R1's in 100,498 fragments and R2's in only
26,816 — close to 4:1. That is where the two DPMs sit rather than anything about
the antibodies: R2's DPM is last in its construct, roughly 93 bases in, so it is
read at the worst quality in the pair. Enabling the flag therefore adds
predominantly fragments whose R1 DPM was read.

Whether it is also *epitope*-biased is not something the pipeline can tell you:
if one DPM sequence is harder to read than the others, its epitope gains counts
disproportionately. Compare the `X_None` and `None_X` counts per epitope in
`tagstats.yaml` against each epitope's fully-resolved total before trusting the
extra 9%.

### The UMI search (cDNA)

The UMI sits between two fixed flanks, `BEFORE_UMI_SEQUENCE` and `RPM`,
declared in the kit's tag library — and it sits *after* the cell barcodes. Both
facts are used, because the flanks are short enough to match by chance inside
the barcode region.

`RPM` is the RNA primer marker, the cDNA counterpart of the DPM. The older
name `AFTER_UMI_SEQUENCE` is still read, so a configuration generated before
the rename loads unchanged.

The cDNA `READ2` layout names the whole construct, not just the barcode stack:

```
#@layout READ2 = TAG3|SPACER|TAG2|SPACER|TAG1|BEFORE_UMI_SEQUENCE|UMI|RPM
```

`BEFORE_UMI_SEQUENCE`, `UMI` and `RPM` are **structural** tokens: like `SPACER`
they occupy bases on the read but capture no value, so they take no slot in the
`BC` tag — the cDNA barcode is still `TAG3|TAG2|TAG1`. Their widths come from
`BEFORE_UMI_SEQUENCE`, `UMI_LENGTH` and `RPM` rather than from a tag table, and
a layout that names one without the setting behind it is refused rather than
silently claiming bases.

Naming them is what makes the computed 5′ adapter block cover the whole of R2.
A layout that stopped at `TAG1` would be short by all three — 38 bases on the
shipped kit, 56 against the true 94. That block is the cut-site clip
correction, and it is only consulted for a *mapped* R2, so it matters only with
`cdna_read_mode` `pe` or `r2`.

The floor for the search is derived per read from where the barcode walk
actually ended, minus the layout's `LAXITY` (the walk can overshoot the true
boundary by a base or two when a tag matched at an offset — on the gDNA + cDNA test library it
does so for 606 of 609 reads). A UMI is only taken from a fragment whose
triplet resolved completely: without a cell there is no molecule for it to
name.

Each flank is matched with a **Hamming distance** tolerance — substitutions
only, counted separately for the leading and trailing flank, so a hit needs
both within the limit. Indels are deliberately not tolerated: the UMI is cut
out by its offset from the flanks, so a shifted flank would take the wrong
bases. The tolerance is declared per kit in the tag library
(`#@layout UMI_FLANK_MISMATCHES = 1`), alongside the flank sequences
themselves, the same way tags declare `NUM_MISMATCHES`.

Measured on 2000 cDNA reads of the gDNA + cDNA test library: 609 UMIs with no floor at all, 603
with the floor, 588 once the triplet is required. The UMI limiter is the flanks
themselves, not the search window — 76% of reads resolve a full triplet but
only 38% of those carry a findable UMI.

#### Reads with a perfect triplet and no UMI: `umi_missing`

That gap is large — on the gDNA + cDNA test library, 44.7% of the library has a complete cell
barcode and no UMI — and it is not a demultiplexing failure. Looking at where
the UMI should be:

```
expected   ... TAG1  GTTTGACTTG  [10 bp random]      CTGACGCTAAGTGCTGAT
observed   ... TAG1  TTGACTTG    TCATGTCTT ...
                                 ^^^^^^^^^ the gDNA LIGTAG
```

65.2% of those reads carry the same constant sequence there, and it is the gDNA
LIGTAG. In reads that *do* have a UMI the same position is genuinely random
(`TTTTTT`, `TTTATT`, `TTTTGT`, each ≤0.3%). These are gDNA molecules amplified
into the cDNA pull-down: same cells, so every barcode resolves, but gDNA R2
architecture, so there is no UMI cassette to find. (The reciprocal test on R1
is negative — a DPM at the R1 start appears in 0.1% of them — so the carry-over
is visible on R2 only.)

They are **not** counted. A gDNA fragment in a transcript matrix is not a
lost UMI, it is the wrong molecule, and keeping it would import chromatin
signal into the RNA modality. They are flagged rather than dropped:

- `RR:umi_missing` in the tagged BAM, QC-fail set, so they are excluded from
  loom, h5ad, h5mu, bigwigs, fragment files and the split-by-epitope BAMs —
  everything that counts.
- present in full in the tagged BAM (`make_tagged_bam`), so nothing is thrown away.
- counted separately from `RR:barcode_incomplete` in the tagstats, which is the
  point: sharing one name would hide the carry-over rate inside a number that
  also includes reads whose barcodes genuinely failed.

The per-library `umi_missing` fraction is a direct read-out of how much gDNA
came across in the pull-down.

## QC report

| Parameter | Default | |
|---|---|---|
| `make_report` | `false` | Render the QC report into `<outdir>/report/` once the run has succeeded: on Slurm as a job of its own, locally before Nextflow exits. A report that fails to render does not fail the run |
| `report_settings` | `null` | The report's settings file. `epidex run` writes the workbook's Report sheet to `pipeline_info/report_settings.yml` and sets this; `null` uses the report's defaults |
| `notebooks_dir` | `${projectDir}/notebooks` | Where the report's code lives |
| `report_cpus` | `4` | CPUs of the report's Slurm job |
| `report_memory` | `'auto'` | Memory of the report's Slurm job. `'auto'`: 16 GB plus 0.1 GB per million reads of the largest report, at most 256 GB; or a size such as `'64G'` |
| `report_time` | `'4:00:00'` | Time limit of the report's Slurm job |

While the run is going, `REPORT_PREP` precomputes the report's heavy pieces
into `<outdir>/report_cache/`. See [The QC report](report.md) and
[parameters.md](modules/parameters.md#what-to-produce).

## Notification and execution

| Parameter | Default | |
|---|---|---|
| `email` | `null` | Completion report goes here |
| `email_on_fail` | `null` | Failure report goes here; falls back to `email` |
| `slurm_queue` | `null` | SLURM partition; `null` uses the cluster's default |
| `container_image` | `$EPIDEX_IMAGE`, else `epidex-<this version>.sif` beside `main.nf` | A local `.sif` is used in place; a `docker://`, `oras://` or `https://` URI is pulled once, by the head job, into `epidex/.container_cache` (`NXF_APPTAINER_CACHEDIR` or `NXF_SINGULARITY_CACHEDIR` overrides) |
| `container_binds` | `[]` | Extra bind paths, on top of those derived from the configured paths |
| `test_data_dir`, `test_dataset` | `null` | Root and name of a bundled test dataset; only read by the test profiles |

The email settings are the pipeline's only deliberate use of the network. See
[parameters.md](modules/parameters.md#site-and-execution-plumbing-prefer-the-site-config-for-these)
for the reasoning behind each.
