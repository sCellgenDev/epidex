# epidex

**epidex** processes MAbID sequencing libraries: antibody-barcoded chromatin
(gDNA) and, optionally, the matched transcriptome (cDNA), from single cells
(ChromaPlex, ChromaPlex-Tx) or in bulk.

In a MAbID experiment every antibody carries its own DNA barcode, a DPM, which
is ligated into the chromatin next to the epitope the antibody bound. Many
antibodies are incubated together and separated afterwards by their barcode,
so one library reports many histone marks and chromatin proteins at once. In
ChromaPlex, three rounds of combinatorial barcoding also name the cell.

epidex reads those barcodes off every read pair, maps the pair to its sample's
genome, finds the restriction site it was cut at and counts each ligation. It
produces tagged BAMs, a BAM per sample and epitope, coverage tracks, fragment
files, count matrices (h5ad, loom, h5mu), statistics on every read, and an
optional QC report. One Excel workbook describes the experiment, and one
command runs it:

```bash
epidex run EXP001_config.xlsx --input /data/EXP001 --outdir /data/EXP001/results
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
| **2. [Build the image](container.md)** | One command builds the container that holds every tool |
| **3. [Quick start](quickstart.md)** | Fill in a workbook, check it with a dry run, start the run |
| **4. [Examples](examples.md)** | One genome, transcriptome, several genomes, barnyard, bulk, laptop and cluster runs |

</div>

## At a glance

| | |
|---|---|
| **Input** | One `.xlsx` workbook per experiment, plus a `gDNA/` and optional `cDNA/` directory of FASTQ pairs |
| **Reference** | A FASTA per genome (bgzipped or plain gzip), optionally a GTF and a blacklist |
| **Kits** | `ChromaPlex` (single cell), `ChromaPlex-Tx` (single cell plus transcriptome), `bulkMAbID` (bulk) |
| **Genomes per run** | One or several. Reads are routed to their own reference *before* alignment; wells holding two species are aligned to both and called per cell |
| **Aligners** | minimap2 for gDNA (paired-end by default), STAR for cDNA |
| **Main outputs** | `*.tagged.bam`, per-epitope BAMs, bigWig, fragment files, h5ad, loom, h5mu, statistics, an HTML QC report (opt-in) |
| **Requires** | Nextflow 26.04 or later, Java 17 or later, Apptainer or Singularity, one container image |
| **Platforms** | Linux and Slurm clusters. macOS through a Linux virtual machine, or Docker with an image you build yourself (see [Installation](installation.md#platforms)). Windows is not supported |
| **Network** | Only to build the image. Runs are offline, apart from the optional completion e-mail |

## Key design points

These are the decisions that most change what the output means. Each is argued
out with its measurement in the [Developers](dev/index.md) tab.

<div class="io-table" markdown>

| | |
|---|---|
| **The 5' DPM is never trimmed.** | It is left on the read for the aligner to soft-clip, and the tagger subtracts its known length to recover the restriction cut site. Hard-trimming it is what made `oD` distances too large in the previous pipeline and rejected good reads as `RR=no_motif_nearby`. Now 98.2% of countable fragments sit at `oD = 0`. |
| **Every read pair contributes two ligation events.** | A fragment carries two DPMs, and both are counted — in every read mode. `gdna_read_mode` decides what gets *mapped*, never what gets *counted*. Verified at exactly 2.000 ligations per fragment in every run. |
| **The proper-pair flag is never a filter.** | Religated pairs mapping to distant loci are real signal, not artefacts, so they are tagged with mate contig and cis/trans topology and kept. |
| **Reads are split by genome before alignment.** | A multi-species plate maps each well's reads against the reference that well belongs to, rather than mapping everything against one and filtering afterwards. |
| **One container, no network.** | Every tool, the report included, runs from a single image, and nothing is fetched at run time once it exists. |
| **Nothing is sized for one genome.** | Chunk size, index memory, aligner batch size, STAR's index parameters and coverage memory are all derived from the reference and the data, so a laptop test and a 28 Gbp axolotl assembly use the same estimators. |

</div>

## Where to look

<div class="io-table" markdown>

| | |
|---|---|
| [Workflow](workflow.md) | The technology, every step, the output tree and annotated diagrams |
| [Installation](installation.md) | Host software, the pipeline, references |
| [Building the image](container.md) | Building or copying the container image, and Apptainer problems |
| [Quick start](quickstart.md) | From an empty workbook to a finished run |
| [The configuration workbook](workbook.md) | The workbook, its settings sheets, kits and tag libraries |
| [Running epidex](running.md) | `epidex run`, `workbook` and `report`; profiles; Slurm; resuming |
| [Examples](examples.md) | Complete runs for each kind of experiment |
| [Configuration options](configuration.md) | The settings that change results, explained |
| [Outputs](outputs.md) | The results tree, file by file, and what each statistics file answers |
| [The QC report](report.md) | The report per reference, its settings and figures |
| [Troubleshooting](troubleshooting.md) | Container, workbook and resource problems |
| [Modules](modules/index.md) | Every process: its inputs, outputs, parameters and what it does |
| [Developers](dev/index.md) | Why each module is shaped the way it is, with the measurements |

</div>

!!! tip "Hover text"

    Abbreviations on this site carry their expansion as hover text: try
    DPM, oD, RPGC or homotone. Every term is also on the
    [Glossary](glossary.md) page.
