# Quick start

From a filled-in workbook to a finished run. This page assumes the
[installation](installation.md) is done: Nextflow, Apptainer, the epidex
clone, its image, and a reference directory.

Values you fill in are written `<like this>`.

## 1. Pick a template

The blank templates are in `<pipeline_dir>/assets/workbooks/`:

| Template | For |
|---|---|
| `ChromaPlex_config_template.xlsx` | Single cell: kit `ChromaPlex`, or `ChromaPlex-Tx` with the transcriptome |
| `sCellgen/ChromaPlex_config_template.xlsx` | The same, with sCellgen's standard seven-antibody panel already in the DPM table |
| `bulk_ChromaPlex_config_template.xlsx` | Bulk, primary antibodies: one DPM panel for every sample |
| `bulk_ChromaFlex_config_template.xlsx` | Bulk, secondary antibodies: a DPM can report a different target per sample |

Copy one next to your data and name it after the experiment:

```bash
mkdir -p <project_dir>
cp <pipeline_dir>/assets/workbooks/ChromaPlex_config_template.xlsx <project_dir>/<experiment>_config.xlsx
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
| DPM tag / Target | Which DPM barcode was on which antibody |
| Sample to genome | The reference genome of each sample, named as its directory under `reference_dir` |

The sample list in *Sample to genome* fills itself from the plate. Every field
is explained on [The configuration workbook](workbook.md).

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

Any file names ending in `_R1...fastq.gz` and `_R2...fastq.gz` work, and
several lanes are fine. Bulk experiments have one FASTQ pair per sample,
matched to the sample by name ([Bulk FASTQs](workbook.md)).

## 4. Describe the machine: the Site sheet

```bash
epidex workbook <project_dir>/<experiment>_config.xlsx \
    --set profile=slurm \
    --set reference_dir=/path/to/references
```

`epidex workbook` adds three sheets to the workbook, or refreshes them:

- **Site**: the machine. `profile` is `slurm` (every task a Slurm job),
  `local` (this machine) or `local-small` (a laptop with 8 threads and 16 GB).
  `reference_dir` is the directory holding one sub-directory per genome.
- **Pipeline settings**: every pipeline setting with its default. Change only
  what this run needs.
- **Report**: the optional QC report. Set `make_report` to TRUE to render it.

`--set` fills in a value from the command line; you can also type it into the
sheet. The Site sheet is the same for every run on a machine, so copy it
between workbooks.

## 5. Check everything

```bash
epidex run <project_dir>/<experiment>_config.xlsx --dry-run
```

This reads the workbook, finds and matches the FASTQs, checks the genomes, and
prints the Nextflow command without starting it. Fix anything it reports as
an `ERROR`; a `NOTE` is information.

## 6. Run

=== "On a Slurm cluster"

    Nextflow keeps running for the whole run, so start it as a job of its
    own. It submits every task as a further job:

    ```bash
    cd <project_dir>
    sbatch -c 2 --mem 8G -t 3-00:00:00 -o epidex_%j.log --wrap \
        "epidex run <experiment>_config.xlsx --outdir <project_dir>/results"
    ```

    Load the environment or modules that provide `nextflow` in the job, for
    example by adding `source ~/.bashrc; micromamba activate epidex;` at the
    start of `--wrap`.

=== "On this machine"

    ```bash
    cd <project_dir>
    epidex run <experiment>_config.xlsx --outdir <project_dir>/results
    ```

    With `profile` set to `local` or `local-small` on the Site sheet. Start it
    inside `screen` or `tmux` so it survives a closed terminal.

The very first run also downloads the pipeline's image into
`<pipeline_dir>` (about 450 MB, checksum checked), unless you built it; see
[Getting the image](container.md#automatic-download).

Without `--outdir` the results go to `<input>/results`; without `--input` the
FASTQs are read from the workbook's directory. Both are printed as a `NOTE`.
Nextflow's work directory is created beside the results, as
`<parent of outdir>/work`.

If the run stops, fix the cause and resume it: anything after `--` goes to
Nextflow.

```bash
epidex run <experiment>_config.xlsx --outdir <project_dir>/results -- -resume
```

`-resume` only skips finished steps when `keep_intermediates` is TRUE on the
Pipeline settings sheet; set it for a first run of a new kind of library.

## 7. The results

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
| In `<reference_dir>/<genome>/` | one FASTA | one FASTA **and** one GTF | one FASTA |
| Optional there | a GTF, a `*blacklist*.bed.gz` | a `*blacklist*.bed.gz` | a GTF, a `*blacklist*.bed.gz` |
| Built on first use, in `index/` | bgzipped FASTA, `.fai`, `chrom.sizes`, minimap2 index, cut sites | the same plus the STAR index | the same as ChromaPlex |

**The GTF.** Only `ChromaPlex-Tx` needs it: STAR's index and the gene counts
use it. It is still worth keeping one for every genome, because the QC
report draws its gene track from a GTF (the Report sheet's `gtf` setting).

**The blacklist** is optional for every kit. When present, its regions are
left out of the coverage tracks and the matrices.

**The first run on a genome** builds its indexes: a few minutes for minimap2,
and about half an hour and 35 GB of memory for a mammalian STAR index. Later
runs reuse them.
