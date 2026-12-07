# Quick start

From a filled-in workbook to a finished run. This page assumes the
[installation](installation.md) is done: Nextflow, Apptainer, the epidex
clone, its image, and a reference directory.

## 1. Pick a template

The blank templates are in `epidex/assets/workbooks/`:

| Template | For |
|---|---|
| `sCellgen/ChromaPlex_config_template.xlsx` | sCellgen's standard seven-antibody panel already in the DPM table |
| `ChromaPlex_config_template.xlsx` | Single cell: kit `ChromaPlex`, or `ChromaPlex-Tx` with the transcriptome |
| `bulk_ChromaPlex_config_template.xlsx` | Bulk, primary antibodies: one DPM panel for every sample |
| `bulk_ChromaFlex_config_template.xlsx` | Bulk, secondary antibodies: a DPM can report a different target per sample |

Copy one next to your data and name it after the experiment, outside of the `epidex/` directory:

```bash
mkdir -p <project_dir>
cp epidex/assets/workbooks/ChromaPlex_config_template.xlsx <project_dir>/<experiment>_config.xlsx
```

Filled-in examples of every kind of experiment are in
`assets/workbooks/examples/` and on [Examples](examples.md).

## 2. Fill in the configuration sheet

Open the workbook in Excel or LibreOffice. On the first sheet, the light-blue
cells are the ones to fill in; hover over a label for what it means.

| Field | What to enter |
|---|---|
| Experiment | A short name, e.g. `EXP001`. It starts every output file name |
| Kit | `ChromaPlex`, `ChromaPlex-Tx` or a bulk kit, from the drop-down |
| Well to sample | Single cell: the sample in each well of the Round 1 plate. Leave a well empty if it was not used |
| DPM tag / Target | Which DPM barcode was on which antibody. The templates in `sCellgen/` are already filled-in |
| Sample to genome | The reference genome of each sample, named as its directory under `reference_dir/` |

The sample list in *Sample to genome* fills itself from the plate. Every field
is explained in [The configuration workbook](workbook.md).

## 3. Put the FASTQs in place

The pipeline looks for the FASTQs in a `gDNA/` directory (and `cDNA/` for
`ChromaPlex-Tx`) under the input directory, which by default is the
workbook's own directory:

```text
<project_dir>/                                  = --input
├── <experiment>_config.xlsx
├── gDNA/
│   ├── <experiment>_S1_L001_R1_001.fastq.gz
│   └── <experiment>_S1_L001_R2_001.fastq.gz
└── cDNA/                                       ChromaPlex-Tx only
    ├── ..._R1_001.fastq.gz
    └── ..._R2_001.fastq.gz
```

Any file names ending in `_R1...fastq.gz` and `_R2...fastq.gz` work. Lanes
of one sequencing run (`_L001`, `_L002`) are read as one library. Separate
sequencing runs of the same library are concatenated first
([Several lanes or sequencing runs](workbook.md#several-lanes-or-sequencing-runs)).
Bulk experiments have one FASTQ pair per sample,
matched to the sample by name ([Bulk FASTQs](workbook.md)).

## 4. Compile the `epidex run` command

Pick your setup; the command follows. Every choice is an option of
`epidex run` and overrides the workbook's Site sheet for this run. Leave out
`--reference_dir` if the Site sheet already sets it. [Where to start it](running.md#where-to-start-it) explains each place Nextflow can run.

<div class="cmd-builder" markdown>

```bash
cd <project_dir>
screen -S <experiment>     # detach: Ctrl-a d; reattach: screen -r <experiment>
epidex run <experiment>_config.xlsx \
    --profile slurm \
    --container_engine apptainer \
    --reference_dir <reference_dir>
```

</div>

Adding the `--dry-run` will read the workbook, find and match the FASTQs, check the genomes, and print the Nextflow command without starting it. Fix anything it reports as an `ERROR`; a `NOTE` is information.

The very first run also downloads the pipeline's image into
`epidex/` (about 450 MB, checksum checked), unless you built it; see
[Getting the image](container.md#automatic-download).

Without `--outdir` the results go to `<input>/results`; without `--input` the
FASTQs are read from the workbook's directory. Both are printed as a `NOTE`.
Nextflow's work directory is created beside the results, as
`<parent of outdir>/work`.

If the run stops, fix the cause and resume it: run the same command again with
`-resume` added (`--resume` works too).

```bash
epidex run <experiment>_config.xlsx <other parameters> -resume
```

`-resume` only skips finished steps when `keep_intermediates` was set to TRUE.

## 5. The results

```text
<project_dir>/results/
├── outs/<genome>/        BAMs, bigWigs, fragments, h5ad, loom, h5mu, cells
├── statistics/           what happened to every read
├── reference/            the in-silico digest per genome
├── pipeline_info/        parameters, versions, execution report
└── report/               the QC report, when make_report is TRUE
```

The [Workflow](workflow.md#the-output-tree) page shows the tree in full, and
[Outputs](outputs.md) explains every file.

## What each kit needs

| | `ChromaPlex` | `ChromaPlex-Tx` | bulk (`bulkMAbID`) |
|---|---|---|---|
| FASTQs under `<input>/` | `gDNA/` R1 + R2 | `gDNA/` **and** `cDNA/`, a pair each | `gDNA/`, one pair per sample |
| In `<reference_dir>/<genome>/` | one FASTA | one FASTA **and** one GTF or GFF3 | one FASTA |
| Optional there | a GTF or GFF3, a `*blacklist*.bed.gz` | a `*blacklist*.bed.gz` | a GTF or GFF3, a `*blacklist*.bed.gz` |
| Built on first use, in `index/` | bgzipped FASTA, `.fai`, `chrom.sizes`, minimap2 index, cut sites | the same plus the STAR index | the same as ChromaPlex |

**The GTF/GFF.** Only `ChromaPlex-Tx` needs it: STAR's index and the gene counts
use it. It is still worth keeping one for every genome, because the (optional) QC
report draws its gene track from a GTF/GFF (the Report sheet's `gtf`/`gff` setting).

**The blacklist** is optional for every kit. When present, its regions are
left out of the coverage tracks and the matrices.

**The first run on a genome** builds its indexes: a few minutes for minimap2,
and about half an hour and 35 GB of memory for a mammalian STAR index. Later
runs reuse them.
