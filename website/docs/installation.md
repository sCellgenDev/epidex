# Installation

epidex needs four things on the machine that runs it:

1. **The pipeline:** a clone of the epidex repository.
2. **Host software:** Nextflow (with Java) and a container runtime.
3. **The container image**, which holds every tool the pipeline runs.
4. **A reference** for each genome you map to.

Nothing else is installed on the host. Each step takes a few minutes, apart
from building the image (10 to 30 minutes) and downloading references.

## Platforms

| Platform | Status |
|---|---|
| Linux | Supported, with Apptainer or Singularity |
| Slurm cluster | Supported: the `slurm` profile submits every task as a job |
| macOS | With [Docker Desktop](https://www.docker.com/products/docker-desktop/): set `container_engine` to `docker`, and the published image (Intel and Apple silicon) is pulled by itself. Apptainer does not run on macOS |
| Linux without Apptainer | Docker works the same way: [Docker](container.md#docker) |
| Windows | Not supported |

## 1. The pipeline

```bash
git clone https://github.com/scellgendev/epidex.git
```

The clone holds the pipeline, its launcher `epidex` and the workbook
templates. It holds no test data and no references. The `website/` directory
is the source of this site and is not needed to run anything. The rest of
this documentation writes `epidex/` for the clone, wherever you put it.

Put the launcher on your `PATH`, so `epidex` works from any directory, in
Slurm jobs too:

=== "Linux and clusters (bash)"

    ```bash
    cd epidex
    echo "export PATH=\"$PWD:\$PATH\"" >> ~/.bashrc
    source ~/.bashrc
    ```

    On most clusters a login shell reads `~/.bashrc` through
    `~/.bash_profile`. If `epidex` is not found after logging in again, add
    the same line to `~/.bash_profile`.

=== "macOS (zsh)"

    ```bash
    cd epidex
    echo "export PATH=\"$PWD:\$PATH\"" >> ~/.zshrc
    source ~/.zshrc
    ```

`$PWD` is written out as the clone's full path when the line is added, so it
keeps working from anywhere. Check with `command -v epidex`.

## 2. Host software

| Software | Version | Why |
|---|---|---|
| [Nextflow](https://www.nextflow.io/) | 26.04 or later | Runs the pipeline. Older versions lack the workflow `output {}` blocks and the strict config parser epidex uses |
| Java | 17 or later | Nextflow's own requirement |
| [Apptainer](https://apptainer.org/) or Singularity | any recent | Runs the container image. On a cluster, use the one the site installed ([why](container.md#failed-to-create-user-namespace-operation-not-permitted)) |
| Python 3 with `openpyxl` | optional | Reads the workbook on the host. Without it, the launcher reads the workbook inside the image |

=== "micromamba or conda"

    The clone's `environment.yml` holds Nextflow, Java 17 and Python with
    openpyxl. The container runtime is not in it: install that system-wide,
    or load the cluster's module.

    ```bash
    micromamba create -f epidex/environment.yml     # or: conda env create -f ...
    micromamba activate epidex
    nextflow -version
    ```

=== "Without conda"

    ```bash
    java -version                          # 17 or later
    curl -s https://get.nextflow.io | bash # writes ./nextflow
    mv nextflow ~/bin/                     # anywhere on PATH
    export NXF_VER=26.04.6                 # pin the version; add this to ~/.bashrc
    nextflow -version
    ```

=== "Cluster modules"

    Most clusters provide Java, Nextflow and Apptainer as modules. The names
    differ per site:

    ```bash
    module avail nextflow apptainer singularity java
    module load java/17 nextflow apptainer
    nextflow -version
    ```

    Load the same modules in the job that runs Nextflow (see
    [Running epidex](running.md#on-a-slurm-cluster)).

## 3. The container image

Every task runs in one image, `epidex-<version>.sif`, kept in the pipeline
directory.

**Nothing to do on x86_64 Linux** (almost every cluster and workstation;
`uname -m` prints `x86_64`): the first `epidex run` downloads the image of
its version from the epidex release on GitHub (about 450 MB, a minute or
two), checks its SHA-256 checksum, and puts it next to `main.nf`. That
happens once, on the machine that starts the run and before Nextflow starts,
so no job ever downloads or unpacks an image. Every later run uses the same
file.

Do something only in these cases, and before the first run:

=== "Build it instead"

    For another architecture, after changing the pipeline's Python code, or
    to build it yourself. Takes 10 to 30 minutes and needs
    `apptainer build --fakeroot`:

    ```bash
    cd epidex/
    containers/build_image.sh            # writes epidex-0.3.0.sif next to main.nf
    ```

    A run finds it there and downloads nothing.

=== "Download ahead of time"

    When the machine that starts runs has no internet access (a compute node
    on some clusters), download it once on a machine that has, such as a
    login node:

    ```bash
    cd epidex/
    containers/download_image.sh         # the same download and checksum check
    ```

[Getting the image](container.md) has the details, an image kept elsewhere,
and the Apptainer problems a new installation can run into.

## 4. References

One directory per genome under a reference directory. The directory name is
the genome's name in the workbook (`hg38`, `mm10`, ...):

```text
<reference_dir>/
├── hg38/
│   ├── Homo_sapiens.GRCh38.dna_sm.primary_assembly.fa.gz
│   ├── Homo_sapiens.GRCh38.116.chr.gtf.gz     needed for cDNA; optional otherwise
│   └── hg38-blacklist.v2.bed.gz               optional
└── mm10/
    └── ...
```

A FASTA is all that is required. Plain gzip, as Ensembl distributes it, is
recompressed with bgzip automatically. The `.fai`, `chrom.sizes`, the minimap2
index, the cut-site index and, for cDNA, the STAR index are built by the first
run that uses the genome, and cached in `<reference_dir>/<genome>/index/` for
every later run. UCSC (`chr1`) and Ensembl (`1`) contig names both work
([Configuration options](configuration.md#contig-naming-ucsc-or-ensembl-either-way)).

Each genome directory must hold **exactly one** FASTA, **at most one** GTF (or GFF3) and
**at most one** `*blacklist*.bed[.gz]`. Two candidates is an error that names
them, not a guess. To add a genome, add a directory.

=== "Download from Ensembl"

    ```bash
    mkdir -p references/mm39 && cd references/mm39
    curl -O https://ftp.ensembl.org/pub/release-116/fasta/mus_musculus/dna/Mus_musculus.GRCm39.dna_sm.primary_assembly.fa.gz
    curl -O https://ftp.ensembl.org/pub/release-116/gtf/mus_musculus/Mus_musculus.GRCm39.116.gtf.gz
    ```

=== "A blacklist"

    Optional, and skipped when absent. A stock ENCODE file works: its contig
    names are matched to the reference's, so a UCSC-named blacklist works
    against an Ensembl FASTA.

    ```bash
    curl -OL https://github.com/Boyle-Lab/Blacklist/raw/master/lists/hg38-blacklist.v2.bed.gz
    ```

=== "A small test reference"

    Two chromosomes are enough to try the pipeline on a laptop. The script
    runs in the image, so it needs nothing on the host, but the image has to
    be there already: `containers/download_image.sh` (or build it) first.

    ```bash
    apptainer exec -B /refs epidex-0.3.0.sif env CHROMS="1 2" \
        FASTA_IN=/refs/Mus_musculus.GRCm39.dna_sm.primary_assembly.fa.gz \
        GTF_IN=/refs/Mus_musculus.GRCm39.116.gtf.gz \
        OUT_DIR=references/mm39_small \
        bin/prepare_test_reference.sh
    ```

    It streams the named contigs out of a full Ensembl assembly (no `chr`
    prefix) into a bgzipped FASTA and a matching GTF. `-B /refs` makes the
    directory of the full assembly visible in the container.

Tell the pipeline where the references are with `reference_dir` on the
workbook's Site sheet. A single reference can also be given by path:
`--fasta /refs/GRCm39.fa.gz --gtf /refs/GRCm39.116.gtf.gz`.

## 5. Check the installation

The launcher is on your `PATH`:

```bash
epidex --help
```

The image, once a run has downloaded it (or you built it):

```bash
apptainer exec epidex/epidex-0.3.0.sif epidex-demux --help > /dev/null && echo "image OK"
```

The launcher, with one of the example workbooks and two empty placeholder
FASTQs. `--dry-run` checks the workbook, the files and the references, prints
the Nextflow command and starts nothing (it also says whether the image will
be downloaded). The example names `hg38`, so the reference directory needs
`hg38/` with its FASTA (step 4). From the directory that holds `epidex/`:

```bash
mkdir -p /tmp/epidex-check/gDNA
cp epidex/assets/workbooks/examples/ChromaPlex_one-genome_EXP001.xlsx /tmp/epidex-check/
cd /tmp/epidex-check
touch gDNA/EXP001_S1_L001_R1_001.fastq.gz gDNA/EXP001_S1_L001_R2_001.fastq.gz
epidex run ChromaPlex_one-genome_EXP001.xlsx --dry-run --reference_dir /path/to/references
```

It lists the files each genome will use, and ends with the command it would
run:

```text
NOTE: genomes from the workbook: hg38
NOTE: 1 FASTQ pair(s) found and matched to the workbook
NOTE: genome hg38: /path/to/references/hg38/Homo_sapiens.GRCh38.dna_sm.primary_assembly.fa.gz | annotation: none | blacklist: none | index: built on first use
nextflow run /path/to/epidex -params-file /tmp/epidex-dry-run-.../workbook_params.json -profile apptainer,slurm --reference_dir /path/to/references
```

An `ERROR` instead says what is missing: no `reference_dir`, or a genome
without its directory or its FASTA. epidex never downloads a reference.

Next: the [Quick start](quickstart.md).

## Updating

```bash
cd epidex/
git pull
```

The pipeline runs the image of its own version (`manifest.version` in
`nextflow.config`), so after an update that changes the version, the next
`epidex run` downloads the new image by itself. Images of older versions can
then be deleted. The Python package
in `bin/epidex/` is installed **into the image**, so a change there also needs
a rebuild. Changes to `.nf` and `.config` files, the tag libraries in
`assets/tags/` and the report's R code in `notebooks/` take effect at once.
