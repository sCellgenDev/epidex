# epidex

A Nextflow pipeline for ChromaPlex libraries. ChromaPlex libraries carry
antibody-barcoded chromatin (gDNA) and, optionally, the matched transcriptome
(cDNA), in single-cell or bulk format.

epidex takes the sequencer's FASTQ pairs and the experiment's `.xlsx`
configuration workbook. It produces:

- tagged BAMs
- per-epitope coverage tracks
- fragment files
- count matrices (h5ad, h5mu, loom)
- statistics on what happened to every read
- a QC report per reference genome

**Documentation:** <https://scellgendev.github.io/epidex>, with installation,
a quick start and worked examples. Its source is in `website/`.

## Requirements

- Linux or macOS. Runs locally or on a SLURM cluster.
- [Nextflow](https://www.nextflow.io/) 26.04 or later, with Java 17 or later.
- [Apptainer](https://apptainer.org/) or Singularity, or Docker.
- Python 3 on the host, with `openpyxl`, to read the workbook. Without it, the
  launcher reads the workbook inside the image.

`environment.yml` creates a host environment with all of these except the
container runtime:

```bash
micromamba create -f environment.yml    # or: conda env create -f environment.yml
micromamba activate epidex
```

## Installation

```bash
git clone https://github.com/scellgendev/epidex.git
```

The pipeline image is downloaded by the first `epidex run` (x86_64 Linux,
about 450 MB, checksum checked) into the clone, next to `main.nf`. To build
it yourself instead, run `containers/build_image.sh` before the first run
(needs `apptainer build --fakeroot`). With Docker instead of Apptainer (macOS,
or a Linux machine without Apptainer), set `container_engine` to `docker`:
Docker pulls the published image `ghcr.io/scellgendev/epidex:<version>`
(Intel and Apple silicon) by itself. The documentation describes every route
and the Apptainer setup.

## Quick start

```bash
epidex/epidex workbook <experiment>_config.xlsx      # once: add the Site, Pipeline settings and Report sheets
epidex/epidex run <experiment>_config.xlsx --input <fastq_dir> --outdir <results> --dry-run   # check the workbook, FASTQs and genomes
epidex/epidex run <experiment>_config.xlsx --input <fastq_dir> --outdir <results>             # start Nextflow
```

Blank workbook templates for each kit are in `assets/workbooks/`, and
filled-in examples in `assets/workbooks/examples/`. `<fastq_dir>` holds a
`gDNA/` directory and, for ChromaPlex-Tx, a `cDNA/` directory. Each
reference genome is a directory under `--reference_dir`, holding one FASTA and
optionally a GTF (or GFF3) and a blacklist. The pipeline builds its indexes on first use.

Settings are applied in this order, later ones winning:

1. `nextflow.config`
2. the workbook
3. the command line

Any pipeline parameter can be given on the command line, for this run only
(`epidex run X.xlsx --mapq_threshold 20`). `-resume` (or `--resume`) resumes
the last run. Nextflow's other options go after `--`, which passes everything
after it to `nextflow run`.

## What the pipeline does

```
xlsx workbook ──▶ samplesheet + adapter configs
FASTQ pair    ──▶ split into chunks
                     │
                     ▼
                  demultiplex          barcodes resolved and written into the QNAME
                     │
                     ▼
                  split by genome      only with more than one reference
                     │
                     ▼
                  trim                 3' read-through only; the 5' DPM is kept
                     │
                     ▼
                  align                minimap2 (gDNA) / STAR (cDNA)
                     │
                     ▼
                  cis rescue           gDNA paired-end: re-place coin-flip trans pairs
                     │
                     ▼
                  tag, per chunk       cut sites, epitopes, mate topology, QC
                     │
                     ▼
                  merge ──▶ dedup      duplicate ranking over the whole library
                     │
                     ▼
                  split by epitope     per sample, epitope and ligation mode
                     │
        ┌────────────┼────────────┐
        ▼            ▼            ▼
     bigwig      fragments      h5ad ──▶ loom, h5mu
                     │
                     ▼
                  QC report            one HTML per reference genome
```

## Citation

See [CITATION.cff](CITATION.cff).

## Licence

epidex is released under the [MIT licence](LICENSE). The container
image bundles third-party software under its own licences. The full list, and
how to obtain the corresponding source, is in
[containers/THIRD_PARTY_LICENSES.md](containers/THIRD_PARTY_LICENSES.md).
