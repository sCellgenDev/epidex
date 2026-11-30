# Modules

Every process in the pipeline, grouped by the stage it belongs to. For each
one: what it does, its inputs and outputs, and the settings in
`nextflow.config` that change its behaviour.

**Why it is shaped that way** lives in the [Developers](../dev/index.md) tab.
This tab is the interface; that one is the argument.

---

## How to read these pages

Each module is documented with up to four two-column tables.

<div class="io-table" markdown>

| Table | |
|---|---|
| **Inputs** | Each element of the process's `input:` block. A `path` is a staged file, a `val` is a plain value |
| **Outputs** | Each `emit:` channel, with the filename pattern it produces. `***` marks one that is published to `<outdir>` |
| **Settings** | The `params.*` entries this module reads, and the `conf/modules.config` resources it is given |
| **Notes** | Anything that changes what the output means |

</div>

File and parameter names are code-styled in the left column throughout, so a
table can be scanned for a name without reading it.

---

## The processes

<div class="io-table" markdown>

| Stage | Processes |
|---|---|
| [Input preparation](input.md) | `SAMPLESHEET_FROM_XLSX` `ADAPTER_SCAN` |
| [Reference preparation](reference.md) | `BGZIP_FASTA` `RESTRICT_FASTA` `MINIMAP2_INDEX` `STAR_GENOMEGENERATE` `CUT_SITE_INDEX` `DIGEST_HISTOGRAM` `CHROMOSOME_SET` `HYBRID_REFERENCE` `MAPPABILITY` `MAPPABILITY_TRACK` |
| [Read processing](reads.md) | `SEQKIT_SPLIT` `DEMUX` `SPLIT_BY_GENOME` `CUTADAPT` `LIBRARY_DEPTH` |
| [Alignment](alignment.md) | `MINIMAP2_ALIGN` `STAR_ALIGN` `RESCUE_CIS` `SPLIT_BY_SPECIES` `BARNYARD_CALL` |
| [Tagging and merging](tagging.md) | `MEASURE_CLIP` `TAG_CHUNK` `SAMTOOLS_MERGE` `DEDUP_READS` |
| [Splitting and matrices](matrices.md) | `SPLIT_BY_EPITOPE` `CELL_WHITELIST` `TILES` `GENE_MATRIX` `MUDATA` `LOOM_EPITOPES` `LOOM_RNA` `LOOM_EPITOPES_PER_SAMPLE` `LOOM_RNA_PER_SAMPLE` |
| [Tracks and fragments](tracks.md) | `BAM_COVERAGE` `FRAGMENTS` `FRAGMENT_STORE` |
| [Statistics and bookkeeping](statistics.md) | `READSTATS` `LIBRARY_PROFILE` `MERGE_STATS` `COLLECT_STATS` `COLLECT_VERSIONS` `RUN_MANIFEST` `REPORT_PREP` |

</div>

Two reference pages sit alongside them:

<div class="io-table" markdown>

| | |
|---|---|
| [SAM tag reference](tags.md) | Every tag the pipeline writes, what it means, and every `RR` rejection reason |
| [Parameter reference](parameters.md) | Every `params.*` entry with its default and the module that reads it |

</div>

---

## Where the modules live

One directory per process under `modules/`, each holding a single `main.nf`.
There is no `local/` versus `nf-core/` split: the previous pipeline carried
one, and it meant that finding a process required knowing its provenance
first. Nothing here is imported from nf-core, so the distinction had nothing
left to describe.

```text
epidex/
├── main.nf                       entry point, parameter validation, output {} block
├── workflows/epidex.nf           the wiring: every channel join and every sweep
├── modules/<name>/main.nf        one process each, or a few that share a concern
├── conf/                         base, modules, slurm, local-small, binds, overrides,
│                                 the test profiles, site.config.template
├── lib/*.groovy                  Sizing, References, Cleanup, Flags, Outputs, Notify, Report
├── bin/epidex/                   the Python package, installed INTO the image
└── assets/tags/*.csv             barcode sequences and read layouts
```

A few processes that share a concern live in one file, and a few are included
more than once under another name (`MERGE_STATS as MERGE_GENOME_STATS`), which
is why the directory count is smaller than the process count:

<div class="io-table" markdown>

| File | Holds |
|---|---|
| `modules/prepare_genome/main.nf` | `BGZIP_FASTA` `MINIMAP2_INDEX` `CHROMOSOME_SET` `RESTRICT_FASTA` `HYBRID_REFERENCE` |
| `modules/mappability/main.nf` | `MAPPABILITY` `MAPPABILITY_TRACK` |
| `modules/merged_loom/main.nf` | `LOOM_EPITOPES` `LOOM_RNA` `LOOM_EPITOPES_PER_SAMPLE` `LOOM_RNA_PER_SAMPLE` |

</div>

<div class="io-table" markdown>

| Included as | From |
|---|---|
| `MINIMAP2_INDEX_HYBRID` | `MINIMAP2_INDEX`, for barnyard hybrid references |
| `MERGE_GENOME_STATS` `MERGE_SPECIES_STATS` | `MERGE_STATS` |
| `COLLECT_FRAGMENT_STATS` `COLLECT_TILE_STATS` `COLLECT_GENE_STATS` | `COLLECT_STATS` |
| `CELL_WHITELIST_RNA` | `CELL_WHITELIST` |

</div>

`SAMPLESHEET_FROM_XLSX`, `RUN_MANIFEST` and `REPORT_PREP` are called from
`main.nf`; every other process from `workflows/epidex.nf`.

---

## Two conventions that apply everywhere

### `meta`, and the two names in it

Every read-carrying channel is a tuple whose first element is a `meta` map. Two
of its keys matter when reading these pages:

<div class="io-table" markdown>

| Key | |
|---|---|
| `meta.id` | Names **work-directory intermediates**. Unique per task, so it carries the chunk index: `EXP001_gDNA.part_007.mm10` |
| `meta.stem` | Names **published statistics**, and follows the `__`-separated output convention: `EXP001__gDNA__part_007` |

</div>

Others in common use: `sample`, `experiment`, `modality` (`gDNA`/`cDNA`),
`genome`, `single_cell`, `origin` — the sample id every chunk of a library
carries, which is what regroups the chunks afterwards — and `library`, which
names a library's own published files: the experiment, or
`<experiment>__<sample>` once an experiment has several libraries of one
modality.

### Publishing is not in the modules

No process declares `publishDir`. Every published path is declared once, in
the `output {}` block at the bottom of `main.nf`:

```groovy
output {
    tagged      { path { meta, _bam, _index -> "outs/${meta.genome}/bam" } }
    tag_stats   { path { _meta, _f -> 'statistics' } }
    ...
}
```

That is a Nextflow 26 feature and the reason the pipeline requires 26.04. It
means the results layout can be read in one place rather than reconstructed
from thirty `publishDir` directives, and that a module has no opinion about
where its output ends up.

### Resources: where the number comes from

<div class="io-table" markdown>

| Source | Used for |
|---|---|
| `conf/base.config` | The `process_low` / `process_medium` / `process_high` labels. `process_single` is defined only in `conf/slurm.config`; elsewhere it gets the process defaults (1 CPU, 4 GB) |
| `conf/modules.config` | Per-process `cpus` and fixed `memory`, with the measurement that chose it |
| `conf/slurm.config` | Everything again, sized from one measured full run, with `task.attempt` escalation |
| `conf/local-small.config` | `resourceLimits` ceilings for a 16 GB laptop |
| **the module body** | `memory` that has to be **derived from the data** |

</div>

!!! warning "Eleven processes carry no resource label, deliberately"

    `MINIMAP2_ALIGN`, `MINIMAP2_INDEX`, `STAR_ALIGN`, `STAR_GENOMEGENERATE`,
    `RESCUE_CIS`, `CUT_SITE_INDEX`, `MAPPABILITY`, `MAPPABILITY_TRACK`,
    `BAM_COVERAGE`, `TILES` and `LIBRARY_DEPTH`. Their memory is a
    `memory {}` directive in the module, computed from the reference or the
    input size by `lib/Sizing.groovy` (a fixed 8 GB for `MAPPABILITY_TRACK`).
    (`REPORT_PREP` has no label either, but for another reason: its
    resources are set by name in `conf/modules.config`.)

    A `withLabel` selector **outranks** a process-body directive, so a label
    carrying a fixed `memory` would silently override the estimate — which it
    did, until it was found. And `memory` cannot be moved into
    `conf/modules.config` either, because config closures resolve names
    through the task context, which has no access to `lib/`.

    See [Resource sizing](../dev/sizing.md).
