# Splitting and matrices

Each library is split into one BAM per sample, epitope and ligation mode,
and every count matrix is built from those. Nine processes.

The order matters: `CELL_WHITELIST` runs **before** the matrix builders and its
result is handed to all of them, so the looms, the h5ad files and the h5mu
agree on which barcodes are cells instead of each applying its own threshold.

The matrices are counted **once**, by `TILES` (chromatin) and `GENE_MATRIX`
(transcriptome). The looms and the MuData are assembled from those h5ad files
rather than counted again, so every container holds the same numbers. They are
built whenever any of `make_h5ad`, `make_loom` or `make_h5mu` is on;
`make_h5ad` only decides whether the h5ad files themselves are published.

---

## JOIN_EPITOPE_BAMS

`modules/ranges/main.nf` · calls `epidex-range join-split`

The split itself runs inside each [range task](tagging.md#range-tasks-range_plan-range_task-and-the-joins):
the range's deduplicated reads are split into one BAM per sample and epitope,
in each ligation view `params.ligation_modes` asks for, with per-cell counts
tallied while it writes. `JOIN_EPITOPE_BAMS` concatenates each output's shards
in range order (`samtools cat`, which copies compressed blocks without
decoding them), indexes it, and sums the counts. The ranges are contiguous
stretches of the library in file order, so every output is coordinate sorted
and the same read for read as splitting the whole library in one pass. The
output set is the union over the ranges: a range with no reads for some
sample and epitope has no shard for it.

It also applies the **chromosome set**: a record on a contig outside
`CHROMOSOME_SET`'s selection is written nowhere (`off_chromosome_set`), and the
outputs' headers list only the selected contigs, with mate references to a
dropped contig blanked. So the split BAMs, tracks, fragment files and matrices
all describe the same contigs.

<div class="io-table" markdown>

| Input | |
|---|---|
| `meta` `parts` `ranges` | Every `RANGE_TASK` directory of the library, and how many there should be. A missing range is an error |
| `chrom_sizes` | (`RANGE_TASK`) `selected.chrom.sizes` from `CHROMOSOME_SET` |
| `blacklist` | (`RANGE_TASK`) The genome's blacklist, or the `NO_BLACKLIST` sentinel. It does **not** filter the BAMs: it only marks which tallied counts a matrix will hold |

</div>

<div class="io-table" markdown>

| Output | |
|---|---|
| `bams` `***` | `<experiment>__<sample>__<epitope>__<mode>.bam` + index. Published to `outs/<genome>/bam/split/` with `split_outputs`. `optional`: a library where nothing survives QC produces no split BAMs, which is a result worth reporting rather than a pipeline failure |
| `stats` `***` | `<library>__<modality>__<genome>.split_by_epitope.csv` → `statistics/split_by_epitope/` |
| `cell_counts` `***` | `<library>__<modality>__<genome>.cell_counts.tsv.gz` — every barcode's counts by sample and epitope, and whether a matrix holds them. The input to `CELL_WHITELIST`; published to `statistics/cells/<genome>/` for cell calling beyond the fixed threshold |

</div>

<div class="io-table" markdown>

| Setting | Default | |
|---|---|---|
| `params.ligation_modes` | `['all','homotone']` | Repeated `--mode`; any of `all`, `homotone`, `heterotone`. Every mode listed gets its own tracks, matrices and looms |
| `params.count_trans_pairs` | `false` | Off: `--exclude-trans-pairs`. A trans pair's second ligation would be counted at the wrong locus |
| `params.mapq_threshold` | `10` | |
| `params.bin_size` | `10000` | For the per-cell tally: the blacklist excludes whole bins |
| `params.bam_index` | `csi` | |
| `params.split_outputs` | `true` | Publish the split BAMs to `outs/<genome>/bam/split/`. They are made either way, because everything below is built from them |
| *(resources)* | | `cpus = 4`, `memory = 4 GB` × attempt, the outputs concatenated and indexed side by side. SLURM: `cpus = 8`, `memory = 8 GB` × attempt |

</div>

### The three ligation modes

A fragment carries **two** DPM ligations, and they need not report the same
antibody:

<div class="io-table" markdown>

| Mode | |
|---|---|
| `homotone` | Both ligations name the same epitope. The cleanest signal |
| `heterotone` | They disagree; each epitope gets a copy. **These are the co-occurrence events** — the thing multiplexed ChromaPlex exists to measure |
| `all` | Every ligation end exactly once: a homotone fragment contributes two records, a heterotone one contributes one to each. The only **additive** view. This is what the previous pipeline called `--greedy` |

</div>

cDNA carries no DPM, so it has **one** ligation, not two: `--single-ligation`
writes it once to `<experiment>__<sample>__RNA__all.bam` rather than counting
it twice.

!!! important "Each mode is its own set of outputs"

    `homotone` and `heterotone` are views of the same reads as `all`, so they
    are never added together. Every mode in `ligation_modes` gets complete
    outputs of its own — tracks, tile matrices, looms and a MuData — named by
    the mode. `main.nf` refuses to start when `ligation_modes` is empty or
    names an unknown mode, rather than writing a results directory with
    nothing in it.

### The statistics CSV

Long format. `metric` is `unique_reads` for a written output BAM, or
`rejected>...` for reads written nowhere. Rejections name their reason and carry
the tagger's own `RR` through (`qcfail>no_motif_nearby`), and are attributed as
far as the sample and epitope pair the read carried — **not** to a ligation
mode, which a rejected read never had.

Run totals and the rejection breakdown are `#` comment lines above the header:

```python
pd.read_csv('..._split_by_epitope.csv', comment='#')
```

!!! note "Output naming, and why it is flat"

    The BAMs are written into the task directory rather than a subdirectory,
    because the publish step preserves the relative path and would otherwise
    nest every output under an extra `split/` level. The mode suffix is a
    closed set, so the glob cannot pick up the input BAM by accident.

The workflow then pairs each split BAM with its own index **by name**; relying
on the order of two independent globs would silently mismatch them.

---

## CELL_WHITELIST

`modules/cell_whitelist/main.nf` · calls `epidex-cells`

Decides which cell barcodes are real, once per experiment, genome and assay,
and hands the answer to every matrix builder below.

Instantiated twice: `CELL_WHITELIST` for the chromatin counts and
`CELL_WHITELIST_RNA` for the transcriptome.

It reads the per-cell tables `JOIN_EPITOPE_BAMS` wrote, not the BAMs: summing a
few hundred thousand rows takes seconds, where reading the BAMs back took five
minutes on hg38. Only counts a matrix will hold are compared with the
threshold. It starts as soon as the experiment's last library for that genome
has been split.

<div class="io-table" markdown>

| Input | |
|---|---|
| `meta` | The experiment and genome, carrying `assay`: `epi` or `rna` |
| `counts` | Every library's `cell_counts.tsv.gz` for that experiment, genome and assay |
| `species` | `BARNYARD_CALL`'s calls, or empty for a run without barnyard wells. A barnyard barcode is kept only on the genome it is called for |

</div>

<div class="io-table" markdown>

| Output | |
|---|---|
| `cells` `***` | `<experiment>.<assay>.cells.txt` — one barcode per line → `outs/<genome>/cells/` |
| `stats` `***` | `<experiment>.<assay>.cells.yaml` → `statistics/cells/<genome>/` |

</div>

<div class="io-table" markdown>

| Setting | Default | |
|---|---|---|
| `params.min_gdna_counts_per_cell` | `100` | Used when `assay == 'epi'` |
| `params.min_umis_per_cell` | `10` | Used when `assay == 'rna'` |
| *(resources)* | | `process_medium`. SLURM: `cpus = 1`, `memory = 4 GB` |

</div>

!!! important "Chromatin counts are summed across **all** epitopes"

    Which is why the input is gathered rather than per-BAM. A cell with 30
    counts in each of six epitopes is a real cell, and a per-epitope threshold
    would discard it from every matrix.

    A barcode is filtered **per modality**: chromatin matrices use the count
    threshold, RNA matrices the UMI one. So a cell seen in only one of the two
    libraries is not lost from the modality where it has signal.

The h5ad files keep **every** barcode and mark the whitelist in
`obs['is_cell']`; the looms and the `mtx` export take the cells only.


---

## TILES

`modules/tiles/main.nf` · calls `epidex-tiles`

Builds the chromatin count matrix: **cells × genomic bins**, one h5ad per
genome, epitope and ligation mode, `<experiment>__<epitope>__<mode>.h5ad`.
Every sample's split BAM of that epitope and mode is counted and the rows
stacked, each keeping its sample in `obs['sample']`.

Counted straight from the epitope-split BAMs at each fragment's assigned cut
site (`DS`). The looms and the MuData are assembled from these files, so they
hold the same counts rather than a second measurement.

<div class="io-table" markdown>

| Input | |
|---|---|
| `meta` `bams` `indexes` | Every sample's split BAM of one epitope and ligation mode |
| `chrom_sizes` | `selected.chrom.sizes` from `CHROMOSOME_SET` |
| `cells` | `<experiment>.epi.cells.txt` from `CELL_WHITELIST` |
| `blacklist` | The genome's blacklist, or the `NO_BLACKLIST` sentinel. Blacklisted bins are zeroed and marked in `var['blacklisted']`, not removed, so the bin axis is the same in every matrix |
| `mappability` | `mappability.npz`, or the `NO_MAPPABILITY` sentinel |

</div>

<div class="io-table" markdown>

| Output | |
|---|---|
| `h5ad` `***` | `<experiment>__<epitope>__<mode>.h5ad` → `outs/<genome>/h5ad/` when `make_h5ad` is on and `split_outputs` is off |
| `split_h5ad` `***` | With `split_outputs` (and `make_h5ad`): the same matrix once per sample, `<experiment>__<sample>__<epitope>__<mode>.h5ad`, published **instead** of the stacked one |
| `stats` | `<name>.tiles.yaml`, collected by `COLLECT_TILE_STATS` into `<experiment>__gDNA__<genome>.tiles.csv` → `statistics/matrices/` |

</div>

<div class="io-table" markdown>

| Setting | Default | |
|---|---|---|
| `params.bin_size` | `10000` | The same width as the bigwigs |
| `params.mapq_threshold` | `10` | |
| `params.mappability` | `false` | When on, adds `var['mappability']` |
| `cpus` | `1` | Single-threaded Python |
| `memory` | *derived* | `Sizing.tilesMemory(bams)` — 2 GB + 1 GB per GB of BAM. **No resource label**. SLURM: `time = 4 h` |

</div>

The workflow groups the split BAMs by epitope, parsed out of the **filename**
and counted from the end, because the prefix ahead of it contains underscores
of its own:

```groovy
def modeOf     = { bam -> (bam.name - '.bam').split('__')[-1] }
def by_epitope = bams.groupBy { bam -> (bam.name - '.bam').split('__')[-2] }
```

!!! warning "`split('__')`, not `tokenize('__')`"

    Groovy's `tokenize` treats its argument as a **set of delimiter
    characters**, so it would split on every single underscore — which is
    exactly what the double-underscore convention exists to avoid.

!!! note "It counts from the BAM, not from fragment files"

    An earlier version went via the fragment files. That counted *both ends*
    of every fragment and needed a mate to have a length at all, which made
    the two containers disagree by a factor of two and emptied the h5ad in
    single-end runs.

Its memory follows the reads counted, not the bin count: even AmexG's 27k
scaffolds are 5.2% of the assembly — 2.83M bins against 2.67M.

---

## GENE_MATRIX

`modules/gene_matrix/main.nf` · calls `epidex-genes`

The transcriptome equivalent: **cells × genes**, one per experiment and genome,
`<experiment>__RNA__all.h5ad`, every sample's cDNA split BAM stacked.

<div class="io-table" markdown>

| Input | |
|---|---|
| `meta` `bams` `indexes` | Every sample's `__RNA__all` split BAM |
| `cells` | `<experiment>.rna.cells.txt` from `CELL_WHITELIST_RNA` |
| `gtf` | The genome's own annotation |

</div>

<div class="io-table" markdown>

| Output | |
|---|---|
| `h5ad` `***` | `<experiment>__RNA__all.h5ad` → `outs/<genome>/h5ad/` when `make_h5ad` is on and `split_outputs` is off |
| `split_h5ad` `***` | With `split_outputs`: `<experiment>__<sample>__RNA__all.h5ad`, published instead |
| `mtx` `***` | `mtx/<experiment>__RNA__all/` (`matrix.mtx.gz`, `barcodes.tsv.gz`, `features.tsv.gz`), published under `outs/<genome>/mtx/`. `optional`, only with `make_mtx`. Cells only |
| `stats` | `<name>.genes.yaml`, collected by `COLLECT_GENE_STATS` into `<experiment>__cDNA__<genome>.genes.csv` → `statistics/matrices/` |

</div>

<div class="io-table" markdown>

| Setting | Default | |
|---|---|---|
| `params.make_mtx` | `false` | CellRanger-style MatrixMarket triplet, for tools that read that layout (Seurat's `Read10X`) |
| `params.mapq_threshold` | `10` | |
| *(resources)* | | `process_medium`, `cpus = 2`. SLURM: `memory = 8 GB` |

</div>

Counts are **already UMI-deduplicated**: the tagger marks duplicates on
`(gene, UMI, cell)` and the shared QC predicate drops them, so nothing here
deduplicates again.

!!! note "Contig naming is reconciled, and it warns"

    `GeneIndex` indexes each gene under **both** spellings, so a UCSC GTF works
    against an Ensembl FASTA. When the two differ the tagger says so:

    ```text
    WARNING: contig naming differs -- alignments are ensembl, the GTF is ucsc.
    Names are reconciled automatically; check that the GTF matches this assembly.
    ```

    Reconciling is the right default, but a prefix difference usually means the
    two files came from different sources, and they may disagree about more
    than a prefix — a GTF built against a different assembly patch will line up
    by name and still be wrong.

---

## MUDATA

`modules/mudata/main.nf` · calls `epidex-mudata`

One MuData per experiment, genome and ligation mode: **a modality per epitope,
plus `rna`** when the experiment has a transcriptome. The RNA matrix has no
mode, so each mode's MuData carries the same one — every file is complete on
its own. An experiment with only cDNA gets one MuData of its RNA alone.

<div class="io-table" markdown>

| Input | |
|---|---|
| `meta` | The experiment, genome and ligation mode |
| `h5ads` | That mode's `TILES` matrices, plus the `GENE_MATRIX` one when there is cDNA. Sorted by name, so the cell order does not depend on which task finished first |
| `species` | `BARNYARD_CALL`'s calls, added to `obs` as `species_call` and friends; empty without barnyard wells |

</div>

<div class="io-table" markdown>

| Output | |
|---|---|
| `h5mu` `***` | `<experiment>__<mode>.h5mu` (RNA only: `<experiment>.h5mu`) → `outs/<genome>/h5mu/` |

</div>

<div class="io-table" markdown>

| Setting | Default | |
|---|---|---|
| `params.make_h5mu` | `true` | |
| *(resources)* | | `process_medium`, `cpus = 2`. SLURM: `memory = 16 GB` |

</div>

Modalities have different `var` — bins for the epitopes, genes for the
transcriptome — which is exactly what MuData is for, and why this cannot be one
AnnData. It is the same shape the manual analysis produced, without the
intermediate dataframe.

---

## LOOM_EPITOPES

`modules/merged_loom/main.nf` · calls `epidex-loom-merge`

The experiment's chromatin loom, one per genome and ligation mode: **bins ×
cells**, one layer per epitope, with `/matrix` their sum.

Assembled from that mode's `TILES` matrices rather than counted again, so the
loom and the h5ad cannot disagree. The h5ad keeps every barcode; the loom takes
the cells only, because a dense layer pays for every column. Each matrix names
its own epitope (`uns['epitope']`), and several samples sharing an epitope
become extra **cells** in that layer, not extra layers.

<div class="io-table" markdown>

| Input | |
|---|---|
| `meta` | The experiment, genome and ligation mode |
| `h5ads` | Every `TILES` matrix of that mode |

</div>

<div class="io-table" markdown>

| Output | |
|---|---|
| `loom` `***` | `<experiment>__<mode>.epi.loom` → `outs/<genome>/loom/` |
| `stats` `***` | `<experiment>__<mode>.epi.loomstats.yaml` → `statistics/loom/<genome>/` |

</div>

<div class="io-table" markdown>

| Setting | Default | |
|---|---|---|
| `params.make_loom` | `true` | |
| *(resources)* | | `process_medium`. SLURM: `cpus = 8`, `memory = 12 GB`, `time = 4 h`. The cost is the dense gzip write, which compresses in `--threads ${task.cpus}` threads into a byte-identical file |

</div>

!!! tip "The loom writer no longer densifies a whole layer"

    A Loom is dense on disk, so a matrix has to be materialised to be written.
    Doing that a layer at a time was the pipeline's memory ceiling: at 10 kb
    on GRCh38 one layer is 310,096 bins × 2,178 cells × 4 bytes = **2.7 GB**,
    and the epitope loom holds one per epitope plus their sum — seven live at
    once.

    `write_loom` now accepts sparse input and fills the HDF5 dataset a block of
    rows at a time (~64 MB per block), so peak memory no longer depends on the
    cell count at all:

    | | peak RSS | runtime |
    |---|---|---|
    | before | **17 GB** / 6.4 GB | 5m 26s / 3m 42s |
    | after | **437 MB** / 385 MB | 1m 36s / 40s |

    Byte-identical output. Lowering `bin_size` or running a larger plate is now
    safe.

---

## LOOM_RNA

`modules/merged_loom/main.nf` · calls `epidex-loom-rna`

The experiment's transcriptome loom: **genes × cells**, layer `rna`. Assembled
from the `GENE_MATRIX` h5ad, for the same reason the epitope loom uses `TILES`.

<div class="io-table" markdown>

| Input | |
|---|---|
| `meta` | The experiment and genome |
| `h5ads` | The `GENE_MATRIX` matrix |

</div>

<div class="io-table" markdown>

| Output | |
|---|---|
| `loom` `***` | `<experiment>.rna.loom` → `outs/<genome>/loom/` |
| `stats` `***` | `<experiment>.rna.loomstats.yaml` → `statistics/loom/<genome>/` |

</div>

<div class="io-table" markdown>

| Setting | |
|---|---|
| *(resources)* | `process_medium`. SLURM: `cpus = 4`, `memory = 8 GB`, `time = 4 h` |

</div>

!!! note "Two loom files, not one"

    A Loom has a **single row axis**, and the epitope matrices are genomic bins
    while the RNA matrix is genes. They cannot be layers of the same file. The
    h5mu is where the two modalities do live together, because that is what
    MuData is for.

---

## LOOM_EPITOPES_PER_SAMPLE

`modules/merged_loom/main.nf` · calls `epidex-loom-merge --per-sample --per-epitope`

The **per-sample, per-epitope** chromatin looms. Only with `split_outputs`
(and `make_loom`), because these multiply with samples × epitopes × ligation
modes.

Built from the same `TILES` matrices as the experiment's loom, restricted to
one sample's matrix of one epitope, so the two agree on every cell they share:
cells only, blacklist applied, as the h5ad already is.

<div class="io-table" markdown>

| Input | |
|---|---|
| `meta` `h5ads` | The same group `LOOM_EPITOPES` gets: every `TILES` matrix of one experiment, genome and ligation mode |

</div>

<div class="io-table" markdown>

| Output | |
|---|---|
| `loom` `***` | `<experiment>__<sample>__<epitope>__<mode>.epi.loom` → `outs/<genome>/loom/split/`. `optional` |
| `stats` `***` | `<experiment>__<mode>.per_sample.epi.loomstats.yaml` → `statistics/loom/<genome>/` |

</div>

<div class="io-table" markdown>

| Setting | Default | |
|---|---|---|
| `params.split_outputs` | `true` | Must be on |
| `params.make_loom` | `true` | Must be on |
| *(resources)* | | `process_medium`. SLURM: `cpus = 8`, `memory = 12 GB`, `time = 4 h` |

</div>

---

## LOOM_RNA_PER_SAMPLE

`modules/merged_loom/main.nf` · calls `epidex-loom-rna --per-sample`

The transcriptome's per-sample looms, with `split_outputs` and `make_loom`.

<div class="io-table" markdown>

| Input | |
|---|---|
| `meta` `h5ads` | The `GENE_MATRIX` matrix |

</div>

<div class="io-table" markdown>

| Output | |
|---|---|
| `loom` `***` | `<experiment>__<sample>__RNA__all.rna.loom` → `outs/<genome>/loom/split/`. `optional` |
| `stats` `***` | `<experiment>.per_sample.rna.loomstats.yaml` → `statistics/loom/<genome>/` |

</div>

<div class="io-table" markdown>

| Setting | |
|---|---|
| *(resources)* | `process_medium`. SLURM: `cpus = 4`, `memory = 12 GB`, `time = 4 h` |

</div>
