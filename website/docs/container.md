# Building the image

Every task of the pipeline, the QC report included, runs from **one**
Apptainer image, `epidex-<version>.sif`. It is built from the recipe
[`containers/epidex.def`](https://github.com/scellgendev/epidex/blob/main/containers/epidex.def)
and holds every tool, so nothing else is installed on the host and nothing is
downloaded at run time.

The pipeline uses the image of its own version, looked up in this order:

1. `container_image` on the workbook's Site sheet (or `--container_image`);
2. the environment variable `EPIDEX_IMAGE`;
3. `epidex-<version>.sif` in the pipeline directory, which is where
   `build_image.sh` writes it.

## Which route

| Your situation | Do this |
|---|---|
| Linux or a cluster login node, `apptainer build --fakeroot` works | [Build it](#build-it) |
| No `--fakeroot` (unprivileged user namespaces are disabled) | [Copy an image built elsewhere](#without-fakeroot), or ask the administrator |
| A shared image already exists on the cluster | Point `container_image` at it: [an image kept elsewhere](#an-image-kept-elsewhere) |
| macOS | Build and run inside a Linux virtual machine, or see [Docker](#docker) |

To test whether `--fakeroot` works:

```bash
apptainer build --fakeroot /tmp/fakeroot-test.sif docker://alpine:3.20 && echo "fakeroot OK"
rm -f /tmp/fakeroot-test.sif
```

## Build it

From the pipeline directory, on the machine (or cluster) that will run the
pipeline:

```bash
cd <pipeline_dir>
containers/build_image.sh
```

- **Where:** natively on the architecture that runs it. A Mac builds arm64 and
  a cluster node is x86_64; an image of one does not run on the other.
- **Needs:** `apptainer build --fakeroot` and network access to GitHub, PyPI
  and the Debian mirrors. On a cluster, build on a node that has both; a login
  node usually does.
- **Takes:** 10 to 30 minutes. It compiles htslib, samtools, minimap2 and STAR.
- **Scratch:** about 10 GB, in `<pipeline_dir>/.container_cache/tmp` by default.
  Set `APPTAINER_TMPDIR` to put it elsewhere, but not on a small `/tmp`.
- **Writes:** `<pipeline_dir>/epidex-<version>.sif`, about 450 MB. The
  version comes from `nextflow.config`; `--version X` overrides it. An
  existing image of that name is replaced.

Then check it:

```bash
apptainer exec epidex-0.3.0.sif epidex-demux --help > /dev/null && echo "image OK"
```

Nothing needs configuring afterwards: the pipeline finds the image in its own
directory.

### On a Slurm cluster

The build takes a while and needs memory, so a busy login node may stop it.
Run it as a job on a node with network access instead:

```bash
sbatch -c 4 --mem 16G -t 2:00:00 -o build_image.log \
    --wrap "cd <pipeline_dir> && containers/build_image.sh"
```

### After changing the code

The Python package in `bin/epidex/` is installed into the image, so a change
there needs a rebuild. So does a new pipeline version. Changes to `.nf` and
`.config` files, the tag libraries in `assets/tags/` and the report's R code in
`notebooks/` take effect without one.

## Without `--fakeroot`

`--fakeroot` needs unprivileged user namespaces, which some clusters disable.
Three ways around it:

- **Copy a built image.** Have someone build it once on a machine of the same
  architecture and copy the `.sif` over. It is one self-contained file and
  needs nothing on the receiving machine but Apptainer.
- **Remote build.** `apptainer build --remote epidex-0.3.0.sif containers/epidex.def`
  builds on the Sylabs cloud builder. It needs an account and a token, but no
  local privileges.
- **Ask the administrator** to enable user namespaces, or to build the image
  with root (`sudo apptainer build epidex-0.3.0.sif containers/epidex.def`).

Put the `.sif` in the pipeline directory, or tell the pipeline where it is.

## An image kept elsewhere

Any of these works, and the first one found wins (see the order above):

```bash
epidex workbook EXP001_config.xlsx --set container_image=/shared/images/epidex-0.3.0.sif   # on the Site sheet
export EPIDEX_IMAGE=/shared/images/epidex-0.3.0.sif                                         # for every run
nextflow run <pipeline_dir> ... --container_image /shared/images/epidex-0.3.0.sif           # Nextflow directly
```

A local `.sif` is used as it is: nothing is pulled, unpacked or cached. A
`docker://` or `oras://` address is pulled once, by the Nextflow head job,
into `<pipeline_dir>/.container_cache`; see
["no space left on device"](#no-space-left-on-device-when-jobs-start) before
using one.

## Docker

The `docker` profile runs the pipeline under Docker, for machines without
Apptainer. The repository has no Dockerfile, so it needs a Docker image built
from `containers/epidex.def` by other means, passed with `--container_image`
and `container_engine = docker` on the Site sheet. On macOS a Linux virtual
machine with Apptainer is usually simpler.

## What is in the image

| | |
|---|---|
| Base | `python:3.13-slim-trixie` (Debian trixie, glibc) |
| Size | about 450 MB `.sif` (compressed) |
| Tools | samtools/htslib, minimap2, STAR, seqkit, cutadapt, deepTools 4 (Rust backend) |
| Python | pysam, numpy, scipy, pandas, pyarrow, anndata, mudata, h5py, pyBigWig, openpyxl, PyYAML, and the pipeline's own `epidex` package |
| Report | R with the packages the report loads (ggplot2, data.table, ComplexHeatmap, rtracklayer, ...), and pandoc |
| Not included | a JVM (Nextflow runs on the host), MultiQC, snapatac2, loompy (looms are written with h5py) |

Versions are pinned in
[`containers/requirements.txt`](https://github.com/scellgendev/epidex/blob/main/containers/requirements.txt)
and at the top of
[`containers/epidex.def`](https://github.com/scellgendev/epidex/blob/main/containers/epidex.def).

The image ignores Python packages in `~/.local` (`PYTHONNOUSERSITE=1`) and R
packages in the user's library (`R_LIBS_USER` points at an empty directory).
Apptainer mounts `$HOME` by default, and a different pysam or pyBigWig there
would otherwise be loaded before the image's pinned one.

Alpine (musl) was considered and rejected: several required Python wheels are
built for glibc only, and building them against musl costs more than the
roughly 60 MB it would save.

## Licences

epidex is MIT-licensed. The image bundles third-party software under its own
licences, listed with versions in
[`THIRD_PARTY_LICENSES.md`](https://github.com/scellgendev/epidex/blob/main/containers/THIRD_PARTY_LICENSES.md). The image keeps the
notices that have to travel with it: every Debian package's
`/usr/share/doc/<package>/copyright`, the licence files of the tools built from
source in `/opt/tools/share/licenses/`, and epidex's own `LICENSE` and
`THIRD_PARTY_LICENSES.md` in `/usr/share/licenses/epidex/`.

- **Building the image yourself** from the recipe: you obtain each package
  under its own licence; the repository distributes only the recipe and
  epidex's own code.
- **Distributing a built image** (a registry, Zenodo, a shared `.sif`): that
  redistributes every package in it. Keep the notices above in place, and for
  the GPL and LGPL components offer the corresponding source; the package names
  and versions in `THIRD_PARTY_LICENSES.md` together with
  <https://sources.debian.org> and the upstream URLs serve for that. No
  component restricts redistribution or commercial use.

## Apptainer / Singularity troubleshooting

Apptainer cannot run on macOS at all. Everything below applies to Linux and
HPC.

### "no space left on device" when jobs start

The classic symptom: dozens of SLURM jobs start at once and most die
immediately. It happens only when Nextflow has to **pull** an image (a
`docker://` or `library://` `container_image`): converting an OCI image to a
`.sif` unpacks every layer into a temporary directory first, and the default is
`/tmp`, which on a compute node is routinely a 10 GB tmpfs. A ~1 GB image needs
several times that in scratch.

With the default `container_image`, a local `.sif`, none of this applies:
nothing is pulled and nothing is unpacked. If you do pull:

1. **Materialise the image once, before submitting anything** — build it with
   `containers/build_image.sh`, or convert a registry image by hand:
   ```bash
   export APPTAINER_TMPDIR=/scratch/$USER/apptainer-tmp
   mkdir -p "$APPTAINER_TMPDIR"
   apptainer build /shared/images/epidex-0.3.0.sif docker://<registry>/epidex:0.3.0
   ```
   Then set `--container_image` to that `.sif`. Nothing is pulled at runtime.

2. **Give the cache somewhere with room that every node sees.** The
   `singularity`/`apptainer` profiles set `cacheDir` to
   `<pipeline_dir>/.container_cache`; the head job pulls into it once and the
   tasks read the `.sif` from there. (`libraryDir` is deliberately not set:
   Nextflow fails if that directory does not exist, even for a local `.sif`.)
   Move it with an environment variable in the launching shell:
   ```bash
   export NXF_APPTAINER_CACHEDIR=/scratch/$USER/apptainer-cache    # or NXF_SINGULARITY_CACHEDIR
   ```
   Not a node-local `/tmp`: the compute nodes would not find the pulled image.

3. **Export a tmpdir with room**, in the shell that launches Nextflow — this is
   the one the conversion actually uses:
   ```bash
   export APPTAINER_TMPDIR=/scratch/$USER/apptainer-tmp
   export SINGULARITY_TMPDIR="$APPTAINER_TMPDIR"
   ```

`pullTimeout` is set to 2 h in both profiles; Nextflow's 20-minute default is
not enough for a large image on a busy filesystem.

### "Failed to create user namespace" / "operation not permitted"

Unprivileged Apptainer needs user namespaces, which not every kernel allows.
Check:

```bash
unshare -r true && echo "user namespaces OK"
cat /proc/sys/user/max_user_namespaces        # 0 means disabled
cat /proc/sys/kernel/unprivileged_userns_clone 2>/dev/null   # Debian/Ubuntu; 0 means disabled
```

If they are disabled, either:

- ask the administrator to enable them
  (`sysctl -w kernel.unprivileged_userns_clone=1`, `sysctl -w user.max_user_namespaces=15000`);
- **or** use a setuid-mode Apptainer/Singularity installed by the
  administrator, which does not need them. This is what the site-installed
  binary on most clusters is;
- **or** run the pipeline under Docker on a machine where you have it.

A Singularity installed from conda is **not** setuid, so it falls back to user
namespaces and hits exactly this. It is also the cause of the next problem.

### Files outside the project directory are "not found" inside the container

Only some paths are visible inside a container by default. Nextflow's
`autoMounts` (enabled in both profiles) binds the work directory and the
pipeline directory, but a reference genome in `/data` or a colleague's
directory is not covered.

The `singularity` and `apptainer` profiles therefore derive bind paths from
the run's own settings ([`conf/binds.config`](https://github.com/scellgendev/epidex/blob/main/conf/binds.config)): the
config, input, output, reference, index and test-data directories, `fasta`,
`gtf`, `blacklist`, the genomes given as paths and the image itself. Symlinks
are resolved first, and only the **top-level** directory is bound (`/shared`,
not `/shared/x/refs/mm10`), because an unprivileged runtime can only bind onto
a mount point that exists inside the image, and a top-level directory almost
always does. A setuid Singularity can bind a path that does not exist inside
the image; an unprivileged one cannot, which is why a conda-installed build
fails on paths the site-installed one handles.

For anything the derivation misses, add it to `container_binds` in the site
config:

```groovy
params.container_binds = ['/extra', '/other']
```

or, outside the pipeline's settings, bind it in the environment:

```bash
export APPTAINER_BINDPATH=/data,/scratch,/refs
export SINGULARITY_BIND="$APPTAINER_BINDPATH"
```

Setting `singularity.runOptions`/`apptainer.runOptions` in your own config
would replace the derived binds rather than add to them, so prefer
`container_binds`. With this in place, references do not have to be copied
into the project's `references/` directory.

### Checking the image

```bash
apptainer exec epidex-0.3.0.sif bash -c '
    samtools --version | head -1
    minimap2 --version
    STAR --version
    seqkit version
    cutadapt --version
    bamCoverage --version
    python -c "import pysam, numpy, scipy, anndata, mudata, h5py; print(\"python stack OK\")"
    epidex-demux --help > /dev/null && echo "epidex OK"
'
```

If a reference path is the problem, this shows it directly:

```bash
apptainer exec -B /refs epidex-0.3.0.sif ls -l /refs/GRCm39.fa.gz
```
