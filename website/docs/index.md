# epidex

**epidex** (<u>e</u>pitope <u>de</u>multiple<u>x</u>er) processes ChromaPlex sequencing libraries: antibody-barcoded chromatin
(gDNA) and, optionally, the matched transcriptome (cDNA), from single cells
(ChromaPlex, ChromaPlex-Tx) or in bulk.

In a ChromaPlex experiment every antibody carries its own DNA barcode, a DPM, which
is ligated into the chromatin next to the epitope the antibody bound. Many
antibodies are incubated together and separated afterwards by their barcode,
so one library reports many histone marks and chromatin proteins at once. In
single-cell libraries, three rounds of combinatorial barcoding also name the
cell.

epidex reads those barcodes off every read pair, maps the pair to its sample's
genome, finds the restriction site it was cut at and counts each ligation. It
produces tagged BAMs, a BAM per sample and epitope, coverage tracks, fragment
files, count matrices (h5ad, loom, h5mu), statistics on every read, and an
optional QC report. One spreadsheet workbook describes the experiment, and one
command runs it:

```bash
epidex run EXP001_config.xlsx --input /data/EXP001
```

<div class="metro">
--8<-- "includes/workflow-diagram.svg"
</div>

The [Workflow](workflow.md) page explains the technology and every step in
more detail, with the output tree.

## Get started

<div class="io-table" markdown>

| | |
|---|---|
| **1. [Install](installation.md)** | Nextflow and Apptainer on the host, then clone epidex |
| **2. [The image](container.md)** | Downloaded by the first run, checksum checked; or build it beforehand |
| **3. [Quick start](quickstart.md)** | Fill in a workbook, check it with a dry run, start the run |
| **4. [Examples](examples.md)** | One genome, transcriptome, several genomes, barnyard, bulk, laptop and cluster runs |

</div>

## At a glance

| | |
|---|---|
| **Input** | One `.xlsx` workbook per experiment, plus a `gDNA/` and optional `cDNA/` directory of FASTQ pairs |
| **Reference** | A FASTA per genome (bgzipped or plain gzip), optionally a GTF or GFF3 and a blacklist |
| **Kits** | `ChromaPlex` (single cell), `ChromaPlex-Tx` (single cell plus transcriptome), `bulkMAbID` (bulk) |
| **Genomes per run** | One or several. Reads are routed to their own reference *before* alignment; wells holding two species are aligned to both and called per cell |
| **Aligners** | minimap2 for gDNA (paired-end by default), STAR for cDNA |
| **Main outputs** | per-epitope BAMs, `*.tagged.bam` (opt-in), bigWig, fragment files, h5ad, loom, h5mu, statistics, an HTML QC report (opt-in) |
| **Requires** | Nextflow 26.04 or later, Java 17 or later, Apptainer, Singularity or Docker; the container image comes by itself |
| **Platforms** | Linux and Slurm clusters with Apptainer; macOS and other Docker-only machines with Docker (see [Installation](installation.md#platforms)). Windows is not supported |
| **Network** | Only to build the image. Runs are offline, apart from the optional completion e-mail |

## Where to look

<div class="io-table" markdown>

| | |
|---|---|
| [Workflow](workflow.md) | The technology, every step, the output tree and annotated diagrams |
| [Installation](installation.md) | Host software, the pipeline, references |
| [Getting the image](container.md) | Downloading or building the container image, and Apptainer problems |
| [Quick start](quickstart.md) | From an empty workbook to a finished run |
| [The configuration workbook](workbook.md) | The workbook, its settings sheets, kits and tag libraries |
| [Running epidex](running.md) | `epidex run`, `workbook` and `report`; profiles; Slurm; resuming |
| [Examples](examples.md) | Complete runs for each kind of experiment |
| [Configuration options](configuration.md) | The settings that change results, explained |
| [Outputs](outputs.md) | The results tree, file by file, and what each statistics file answers |
| [The QC report](report.md) | The report per reference, its settings and figures |
| [Troubleshooting](troubleshooting.md) | Container, workbook and resource problems |
| [Modules](modules/index.md) | Every process: its inputs, outputs, parameters and what it does |

</div>

!!! tip "Hover text"

    Abbreviations on this site carry their expansion as hover text: try
    DPM, oD, RPGC or homotone. Every term is also on the
    [Glossary](glossary.md) page.
