# Statistics and bookkeeping

The processes that exist only to report: one sums the read statistics the
range tasks counted, two gather other processes' statistics into one file per
library, and three keep
the run's records — tool versions, the resolved settings, and the QC report's
precomputed pieces.

Most statistics files in `<outdir>/statistics/` come from the process that
produced the data rather than from a separate measuring step — `DEMUX`,
`SPLIT_BY_GENOME`, `RESCUE_CIS`, `SPLIT_BY_SPECIES`, `BARNYARD_CALL`,
`MEASURE_CLIP`, `JOIN_EPITOPE_BAMS`, `CELL_WHITELIST`, `TILES`,
`GENE_MATRIX`, `FRAGMENTS`, `JOIN_FRAGMENT_STORE`, the looms, `LIBRARY_DEPTH` and
`ADAPTER_SCAN` all emit their own.

---

## Read statistics (JOIN_STATS)

`modules/ranges/main.nf` · calls `epidex-range join-stats`

The per-barcode read statistics, the read fate and the chemistry diagnostics
are counted inside each [range task](tagging.md#range-tasks-range_plan-range_task-and-the-joins),
over the range's deduplicated reads, and `JOIN_STATS` sums the ranges. Every
count is a sum over reads, so the result is exactly what one pass over the
whole library gives. The same task writes the ranking statistics
(`tagstats.yaml`) and the fragment lengths (see
[tagging](tagging.md#the-fragment-length-file)).

**Read statistics** (`make_readstats`): how many reads each barcode carried,
how many mapped, how many were duplicates, how many passed; and the read fate,
every fragment by where it stopped. The ranges' tables are sorted, so they are
summed by a streaming merge that holds one row per range, however many
barcodes a single-cell library has.

**Library profile** (`make_library_profile`): where reads sit relative to
their cut site (`oD`), and which enzyme cut them (`RZ`). Counted on the
deduplicated reads, so the verdict column reflects every verdict the pipeline
makes, duplicate ranking included.

<div class="io-table" markdown>

| Input | |
|---|---|
| `meta` `parts` `ranges` | Every `RANGE_TASK` directory of the library, and how many there should be |
| `cut_sites` `fragment_length_parts` | For the fragment-length file |

</div>

<div class="io-table" markdown>

| Output | |
|---|---|
| `tagstats` `***` | `<library>__<modality>__<genome>.tagstats.yaml` → `statistics/` |
| `fragment_lengths` `***` | `<library>__<modality>__<genome>.fragment_lengths.yaml` → `statistics/fragment_lengths/` |
| `readstats` `***` | `<library>__<modality>__<genome>.readstats.csv` → `statistics/` |
| `read_fate` `***` | `<library>__<modality>__<genome>.read_fate.csv` — where the library's reads ended up → `statistics/read_fate/` |
| `od` `***` | `<library>__<modality>__<genome>.od_histogram.csv` — the `oD` distribution → `statistics/chemistry/` |
| `motifs` `***` | `<library>__<modality>__<genome>.motif_counts.csv` — reads per `RZ` motif → `statistics/chemistry/` |

</div>

<div class="io-table" markdown>

| Setting | Default | |
|---|---|---|
| `params.make_readstats` | `true` | The read statistics and read fate |
| `params.make_library_profile` | `true` | The two chemistry tables |
| `params.mapq_threshold` | `10` | |
| *(resources)* | | `cpus = 1`, `memory = 2 GB`. SLURM: `memory = 4 GB` × attempt, `time = 1 h` |

</div>

!!! important "The whole library, never the epitope splits"

    The epitope-split BAMs duplicate homotone reads **by design** — a homotone
    fragment contributes both of its ligations to the same epitope — so
    counting those would double those rows. The range tasks count the
    deduplicated reads before the split, each record exactly once.

Before the range tasks these were `READSTATS` and `LIBRARY_PROFILE`, each a
pass over the merged tagged BAM: on a full PBMC lane 69.5 and 55.2 minutes
respectively, and `READSTATS` needed 40 GB because each of its 12 workers held
its own copy of the row table. A third table, the read-start base composition,
was dropped earlier: it cost 25 of the profile's 39 minutes at full depth and
nothing read it. The reports draw their sequence logo from a FASTQ subsample
instead.

---

## MERGE_STATS

`modules/merge_stats/main.nf` · calls `epidex-mergestats`

Sums a library's per-chunk YAML counters into one file. Instantiated three
times: `MERGE_STATS` for the demultiplexing statistics, `MERGE_GENOME_STATS`
for the genome-split ones and `MERGE_SPECIES_STATS` for the barnyard species
split.

<div class="io-table" markdown>

| Input | |
|---|---|
| `meta` | The **library** key — `meta.origin`, with the chunk index dropped, so the merged file sits beside the other per-library statistics rather than in a directory of its own. `stem` is `<library>__<modality>` (`<library>__<modality>__<hybrid>` for the species split) |
| `suffix` | `demux.stats`, `genome_split` or `species_split`, which names the output |
| `parts` | Every chunk's YAML |

</div>

<div class="io-table" markdown>

| Output | |
|---|---|
| `stats` `***` | `<stem>.<suffix>.yaml` → `statistics/demultiplexing/`, `statistics/genome_split/` or `statistics/barnyard/` |

</div>

<div class="io-table" markdown>

| Setting | |
|---|---|
| *(resources)* | `process_single` |

</div>

One file per library instead of one per chunk. The per-chunk files are **pure
counters**, so the total is their sum and nothing is lost — and thirty-seven
files that have to be added up before they mean anything is a chore pushed onto
the reader. A reader who wants the per-chunk detail can still get it from the
work directory with `--keep_intermediates`.

!!! note "An empty channel simply produces no task"

    A single-reference run leaves the genome-split channel empty, and Nextflow
    creates no task for it — so there is no branch in the workflow for the
    single-genome case.

---

## COLLECT_STATS

`modules/collect_stats/main.nf` · calls `epidex-collectstats`

Reshapes the many small per-output YAMLs of one library (or experiment) and
genome into one CSV, with the experiment, modality and genome named in every
row. Nothing is summed: the rows are the same numbers, reshaped. Counters to
add up across chunks go through `MERGE_STATS` instead.

Instantiated three times:

<div class="io-table" markdown>

| Instance | Collects | Output → `statistics/` |
|---|---|---|
| `COLLECT_FRAGMENT_STATS` | `FRAGMENTS`' `*.fragments.yaml` | `<library>__gDNA__<genome>.fragments.csv` (without `split_outputs`: `<experiment>__gDNA__<genome>`) → `fragments/` |
| `COLLECT_TILE_STATS` | `TILES`' `*.tiles.yaml`, every mode | `<experiment>__gDNA__<genome>.tiles.csv` → `matrices/` |
| `COLLECT_GENE_STATS` | `GENE_MATRIX`'s `*.genes.yaml` | `<experiment>__cDNA__<genome>.genes.csv` → `matrices/` |

</div>

<div class="io-table" markdown>

| Input | |
|---|---|
| `meta` | `stem`, `experiment`, `modality`, `genome` |
| `suffix` | `fragments`, `tiles` or `genes`, which names the output |
| `counters` | The columns to expect, when declared (`reads,fragments,no_fragment_length,no_barcode` for fragments) |
| `parts` | The YAMLs |

</div>

<div class="io-table" markdown>

| Setting | |
|---|---|
| *(resources)* | `process_single` |

</div>

Tile and gene statistics are separate tables because their counters are not the
same columns: a single table would be half empty in both directions.

---

## COLLECT_VERSIONS

`modules/collect_versions/main.nf` · `exec:` block, no container command

Collects every tool version reported on the `versions` topic channel and writes
one YAML.

<div class="io-table" markdown>

| Input | |
|---|---|
| `versions` | `channel.topic('versions').collect(flat: false)`, deduplicated and sorted here |

</div>

<div class="io-table" markdown>

| Output | |
|---|---|
| `yaml` `***` | `software_versions.yml` → `pipeline_info/` |

</div>

<div class="io-table" markdown>

| Setting | |
|---|---|
| *(resources)* | `process_single`, `cpus = 1`, `memory = 1.GB` |

</div>

### One version mechanism, not three

The previous pipeline carried all of: per-process `versions.yml` files, a
`ch_versions` channel threaded by hand through every subworkflow, and a topic
channel. This uses only the **topic channel**: a process declares

```groovy
tuple val(meta), eval('echo minimap2 $(minimap2 --version)'), topic: versions
```

and nothing has to be wired. `eval()` runs the command in the task's own
container, so the version reported is the one that actually ran.

!!! note "The cached processes cannot report a version"

    `storeDir` accepts only `val` and `path` outputs, so `BGZIP_FASTA`,
    `RESTRICT_FASTA`, `MINIMAP2_INDEX`, `STAR_GENOMEGENERATE`,
    `CUT_SITE_INDEX`, `HYBRID_REFERENCE` and `MAPPABILITY` have no `eval()`
    channel — and a cached index would have no command to evaluate anyway.
    The version comes from the process that *uses* the tool:
    `MINIMAP2_ALIGN`, `STAR_ALIGN` and `JOIN_EPITOPE_BAMS`, the last of which
    always runs.

---

## RUN_MANIFEST

`modules/run_manifest/main.nf` · `cat`

Writes `params.json`: the pipeline name, version and commit, the run's name,
session, profile, command line and container engine, the FASTQs it actually
consumed (sample, modality, mate, path), and **every resolved parameter** —
the defaults the run used, not only what was typed. Called from `main.nf`.

<div class="io-table" markdown>

| Input | |
|---|---|
| `manifest` | The JSON, rendered in `main.nf` |

</div>

<div class="io-table" markdown>

| Output | |
|---|---|
| `json` `***` | `params.json` → `pipeline_info/` |

</div>

A process rather than an `onComplete` write, so it is published like
everything else and a resumed run regenerates it. The FASTQ paths are here and
nowhere else: they are not a parameter, but discovered in the `--input`
directory or beside the workbook.

---

## REPORT_PREP

`modules/report_prep/main.nf` · `Rscript notebooks/prep.R`

The QC report's heavy pieces, computed while the run is still going, so the
render after a successful run mostly assembles. Only with `make_report`. One
task per genome and kind of output, started once every output of that kind for
the genome exists:

<div class="io-table" markdown>

| Kind | |
|---|---|
| `split_bam` | Every split BAM's tornado track and matrices; bulk: read-based FRiPs; the presets' own data. Only with `split_outputs`, since only then are the split BAMs published |
| `fragments` | Per-cell FRiP counts |
| `bigwig` | Correlation bins |

</div>

<div class="io-table" markdown>

| Input | |
|---|---|
| `genome` `kind` `single_cell` | The task's key |
| `inputs` | Every output of that kind for the genome, with its index |
| `settings` | `params.report_settings`, or empty for the defaults |

</div>

<div class="io-table" markdown>

| Output | |
|---|---|
| `cache` `***` | `report_cache/**` → `<outdir>/report_cache/`, keyed by file content. Removed after a successful render unless `keep_intermediates` |

</div>

<div class="io-table" markdown>

| Setting | Default | |
|---|---|---|
| `params.make_report` | `false` | |
| `params.report_settings` | `null` | |
| `params.notebooks_dir` | `<projectDir>/notebooks` | Where `prep.R` lives |
| `params.bin_size` | `10000` | |
| *(resources)* | | `cpus = 8`, `memory = 16 GB × task.attempt` (`local-small`: 4 CPUs, 6 GB) |
| `errorStrategy` | | Retried on running out of memory or time; any other failure is **ignored** — the render computes whatever is missing from the cache itself |

</div>

The render itself is not a process: it runs from `onComplete` once publishing
has finished (`lib/Report.groovy`), as a Slurm job of its own on a cluster.
See [The QC report](../report.md).

---

## There is no MultiQC

The previous pipeline ran MultiQC, and its report listed the software versions
and nothing else — because none of the pipeline's own statistics are in a format
MultiQC parses.

That is now `software_versions.yml` — the same information, without carrying
MultiQC in the image for it or shipping a report that implies more than it
contains. What replaced the rest of it is the `statistics/` tree, where each
file answers one question in a format meant to be read by a script:

<div class="io-table" markdown>

| | |
|---|---|
| YAML | Counters and summaries — `tagstats`, `demultiplexing`, `genome_split`, `cis_rescue`, `adapter_clip`, `cells`, `fragment_lengths`, `library_depth`, `adapters`, `loom`, `barnyard` |
| CSV | Per-row records and collected tables — `readstats`, `read_fate`, `split_by_epitope`, `chemistry`, and the `matrices` and `fragments` tables from `COLLECT_STATS` |
| HTML | Nextflow's own `execution_report.html` and `execution_timeline.html`, which cover the resource side better than MultiQC did |

</div>
