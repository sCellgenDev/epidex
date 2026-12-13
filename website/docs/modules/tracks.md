# Tracks and fragments

Three processes producing files that a genome browser or a single-cell
toolkit reads directly. `BAM_COVERAGE` and `FRAGMENTS` work from the
epitope-split BAMs; `JOIN_FRAGMENT_STORE` from the rows the range tasks
collected.

---

## BAM_COVERAGE

`modules/bam_coverage/main.nf` · `bamCoverage` (and `awk` for the blacklist)

One bigWig per split BAM — sample, epitope and ligation mode, and one per
sample for the transcriptome. RPGC by default, so tracks are comparable across
libraries of different depth. Made whatever `split_outputs` says: the tracks
are per sample either way.

<div class="io-table" markdown>

| Input | |
|---|---|
| `meta` `bam` `index` | One split BAM. `meta.normalization` and `meta.skip_blacklist` are set by the workflow, which is how RNA tracks get their own treatment |
| `chromosomes` | `chromosomes.txt` — the selected contigs, from `CHROMOSOME_SET`. Used to reconcile the blacklist's contig naming |
| `effective_size` | `EFFECTIVE_GENOME_SIZE`, a value. Passed to `--effectiveGenomeSize` only under RPGC |
| `contig_count` | `CONTIG_COUNT`, a value. **This is what the task sizes itself from** |
| `blacklist` | The genome's blacklist, or the `NO_BLACKLIST` sentinel |

</div>

<div class="io-table" markdown>

| Output | |
|---|---|
| `bigwig` `***` | `<experiment>__<sample>__<epitope>__<mode>.bw`, named after its BAM → `outs/<genome>/bigwig/` |
| `versions` | `bamCoverage --version` |

</div>

<div class="io-table" markdown>

| Setting | Default | |
|---|---|---|
| `params.make_bigwigs` | `true` | |
| `params.bigwig_normalization` | `RPGC` | `RPGC` \| `CPM` \| `BPM` \| `RPKM` \| `None` |
| `params.rna_bigwig_normalization` | `CPM` | Used for RNA tracks instead |
| `params.bin_size` | `10000` | The same width as the looms and h5ad |
| `params.mapq_threshold` | `10` | `--minMappingQuality` |
| `params.ignore_for_normalization` | `['X','Y','M','MT','chrX','chrY','chrM']` | `--ignoreForNormalization` |
| `params.include_chromosomes`, `exclude_chromosomes` | `[]` | Which contigs the tracks cover, applied when the BAMs are split; see [CHROMOSOME_SET](reference.md#chromosome_set) |
| `cpus` | `3` | Measured at 3.0 cores, 0.19 GB. SLURM: `time = 2 h` |
| `memory` | *derived* | `Sizing.coverageMemory(contig_count)` — 1.8 GB + 0.15 MB per contig. **No resource label** |

</div>

### Memory is set by the contig count, not by the reads

deepTools holds per-chromosome state for **every contig in the header**, not
per base. The same BAM measured:

<div class="io-table" markdown>

| | peak RSS | wall |
|---|---|---|
| filtered to AmexG's 28 chromosome arms | **0.23 GB** | 45 s |
| unfiltered at 27,157 contigs | **3.99 GB** | 69 s |

</div>

**17× the memory for 5% more sequence.** A fixed figure is right for one of
those and wrong for the other, so it is derived from the contig list instead:
2 GB at GRCh38's 194 contigs and at a `standard` axolotl selection, 6 GB
unfiltered.

The bigWig itself roughly doubles too — 3.8 MB to 7.3 MB — on bigWig's own
per-chromosome B-tree.

!!! danger "Why `contig_count` is a value and not a file read in the directive"

    A `memory {}` closure is handed a `nextflow.processor.TaskPath`: its
    `toString()` is the staged name, and `java.nio.file.Files` rejects it with
    `ProviderMismatchException`. Reading `chromosomes.txt` there returned 0,
    `coverageMemory` fell back to its floor, and **all nine tasks were killed
    at 2 GB while asking for the 6 GB the function exists to give them**.

    Every sizing helper catches and returns a floor rather than failing, so a
    broken read is invisible in the logs and shows up only as an OOM that more
    memory does not explain. `CHROMOSOME_SET` therefore emits the count as an
    `env` value.

### Filtering the contigs is three operations, not one

Restricting to the selected contigs means dropping the reads, dropping the
`@SQ` lines, **and** blanking mate references that point at a dropped contig —
otherwise the records are invalid. The epitope split does all three while it
writes the split BAMs (`--only-chromosome-set`), so they arrive here holding
only the selected contigs, reads and header alike, and this process filters
nothing itself. That is also what keeps the contig count, and so the memory,
down on a scaffold-rich assembly.

### The blacklist is normalised, not used as-is

Three things are wrong with a stock ENCODE file here, and each fails either
quietly or loudly:

<div class="io-table" markdown>

| Problem | What happens |
|---|---|
| It is **gzipped** | deepTools 4's Rust backend does not decompress |
| It has **four columns** (chrom, start, end, reason) | That backend accepts 3, 6 or 12 and **panics** with `Invalid BED format` |
| It is **UCSC-named** (`chr1`) while an Ensembl reference is not (`1`) | Every interval silently matches no contig at all |

</div>

So the module decompresses it if needed, cuts it to three columns, and
reconciles the naming against `chromosomes.txt` — the reference's **own** contig
list, which settles the convention without guessing at it. If nothing matches it
says so and continues without:

```text
blacklist: 636 intervals kept
blacklist: no interval matched a selected contig; continuing without
```

### RNA tracks are treated differently

<div class="io-table" markdown>

| | |
|---|---|
| Normalisation | `rna_bigwig_normalization` (CPM). RPGC scales by **genomic content**, which is meaningless when reads pile onto exons and would misreport depth |
| Blacklist | Not applied. The workflow substitutes the `NO_BLACKLIST` sentinel |

</div>

!!! note "`--minMappingQuality` repeats a filter the input already passed"

    The epitope split writes these BAMs through the same
    `alignment_passes()` predicate, so a read below the threshold never
    reaches here. It is stated anyway so the **track carries the guarantee
    itself** rather than inheriting it — point this process at a tagged
    library BAM and the bigwigs would otherwise disagree with every matrix about which
    reads count.

---

## FRAGMENTS

`modules/fragments/main.nf` · calls `epidex-fragments`

Writes bgzipped, tabix-indexed BED of chromatin intervals — the standard
fragment-file format that `snapatac2`, `ArchR` and `sinto` read: one line per
fragment, `chrom start end barcode count`. The index is CSI by default: TBI, the older
format, cannot hold a position past 2^29 (about 537 Mbp), and several axolotl
chromosomes are longer. With `fragment_index = 'tbi'` a file gets a `.tbi`,
for tools that look for one, unless it holds such a position; then it gets a
`.csi`, and the task log says so.

**Single cell and gDNA only.** A spliced cDNA pair spans its introns, which
would make the interval describe sequence the fragment never contained.

The interval is read off the counted mate alone: the tagger already wrote the
outer span of every concordant pair into `fL`. Records with `fL = 0` — trans
pairs, religated pairs beyond `max_fragment_length`, reads whose mate never
aligned — have no meaningful span and are skipped, and counted. In a
single-end read mode (`gdna_read_mode` `r1` or `r2`) nothing is paired, so the
interval is each read's own aligned insert instead; the run says so in its log
when it starts.

<div class="io-table" markdown>

| Input | |
|---|---|
| `meta` `bams` `indexes` | With `split_outputs`: one split BAM. Without: every sample's split BAM of one epitope and ligation mode, combined into one file — the barcode carries the sample, so nothing is lost |

</div>

<div class="io-table" markdown>

| Output | |
|---|---|
| `fragments` `***` | `<experiment>__<sample>__<epitope>__<mode>.fragments.tsv.gz` + `.csi` (`.tbi` with `fragment_index = 'tbi'`; without `split_outputs`: `<experiment>__<epitope>__<mode>.fragments.tsv.gz`) → `outs/<genome>/fragments/` |
| `stats` | `<name>.fragments.yaml`, collected by `COLLECT_FRAGMENT_STATS` into `<library>__gDNA__<genome>.fragments.csv` (without `split_outputs`: `<experiment>__gDNA__<genome>.fragments.csv`; counters `reads`, `fragments`, `no_fragment_length`, `no_barcode`) → `statistics/fragments/` |

</div>

<div class="io-table" markdown>

| Setting | Default | |
|---|---|---|
| `params.make_fragments` | `true` | |
| `params.split_outputs` | `true` | One file per split BAM, or one per epitope and mode with the samples combined |
| `params.mapq_threshold` | `10` | `--min-mapping-quality` |
| `params.fragment_index` | `csi` | `--index`: `csi` or `tbi` (`tbi` becomes `csi` past 2^29 bp) |
| `--sort-memory` | *derived* | Half the task's memory |
| *(resources)* | | `process_medium`, `cpus = 2`. SLURM: `cpus = 2`, `memory = 4 GB` — measured at 1.5 cores, 1.3 GB |

</div>

The cell barcode comes from the same join every matrix and whitelist uses
(`epidex.core.cell_identity`), so the fragment files **share their cell
axis** with the h5ad and the loom rather than having a similar-looking one.

!!! note "No name-sorted pass"

    The input is already coordinate sorted and each fragment is read off one
    record, so nothing needs a `sort -n` over the BAM first.

!!! tip "Reading them"

    ```python
    import snapatac2 as snap
    adata = snap.pp.import_fragments(
        'EXP001__sampleA__H3K27me3__all.fragments.tsv.gz',
        chrom_sizes=..., is_paired=True, min_num_fragments=100)
    ```

    The tile matrices in `outs/<genome>/h5ad/` are the pipeline's own answer to
    the same question, counted straight from the BAM at each fragment's cut
    site. Going via fragment files counted both ends of every fragment, which
    is why [`TILES`](matrices.md#tiles) no longer does.

---

## JOIN_FRAGMENT_STORE

`modules/ranges/main.nf` · calls `epidex-range join-fragments`

Every fragment of a library **once**, with the epitope of both ends, as one
zstd Parquet file per library and genome. The per-epitope fragment files hold a
fragment once per ligation and per epitope, which suits tools that count
ligations; the store is for anything that wants the fragments themselves, for
example to see which fragments are heterotone and what the partner was.

Off by default. Single-cell gDNA only. Each
[range task](tagging.md#range-tasks-range_plan-range_task-and-the-joins)
collects its range's rows from its deduplicated reads, before the split, so
each fragment is there once; this task renumbers the cells and epitopes into
one coding for the library, sorts the rows and writes the files. The filters
are the split's, the chromosome set included, and the interval is the
fragment files' — so the rows are exactly the fragments those files count.

<div class="io-table" markdown>

| Input | |
|---|---|
| `meta` `parts` `ranges` | Every `RANGE_TASK` directory of the library, and how many there should be |
| `adapter_config` | For the kit record in the metadata |
| `chrom_sizes` | `selected.chrom.sizes` from `CHROMOSOME_SET` |

</div>

<div class="io-table" markdown>

| Output | |
|---|---|
| `store` `***` | `<library>.fragments.parquet` (`chrom`, `start`, `end`, `cell`, `dpm1`, `dpm2`, `mapq`) and `<library>.cells.parquet` (`cell`, `barcode`, `sample`, `well`) → `outs/<genome>/stores/` |
| `stats` `***` | `<library>__gDNA__<genome>.fragment_store.yaml` → `statistics/fragments/` |

</div>

<div class="io-table" markdown>

| Setting | Default | |
|---|---|---|
| `params.make_fragment_store` | `false` | |
| `params.mapq_threshold` | `10` | |
| `params.count_trans_pairs` | `false` | As for the split |
| `params.allow_one_dpm` | `false` | As for demultiplexing |
| *(resources)* | | `cpus = 2`, `memory = 8 GB` × attempt: it holds every fragment of the library to sort them. SLURM: `memory = 24 GB` × attempt |

</div>

A ligation class is a filter on the two codes: `all` is `dpm1 == X or dpm2 == X`,
`homotone` is `dpm1 == dpm2 == X`, `heterotone` exactly one end `X`. `dpm2 = 255`
means the R2 DPM did not resolve.
