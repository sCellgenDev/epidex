# Running epidex

A run is started from its workbook with the launcher, `epidex`, in the
pipeline directory. It has three commands:

| Command | Does |
|---|---|
| `epidex run WORKBOOK` | Check the workbook and its FASTQs, then start Nextflow |
| `epidex workbook WORKBOOK` | Add or refresh the Site, Pipeline settings and Report sheets |
| `epidex report WORKBOOK` | Render the QC report again from the Report sheet |

Each run is described step by step in the [Quick start](quickstart.md), and
for each kind of experiment in [Examples](examples.md).

## `epidex run`

```bash
epidex run EXP001_config.xlsx --input /data/EXP001 --outdir /data/EXP001/results
epidex run EXP001_config.xlsx --dry-run          # check everything, start nothing
epidex run EXP001_config.xlsx --mapq_threshold 20   # any pipeline parameter, this run only
epidex run EXP001_config.xlsx -resume           # resume the last run (also --resume)
epidex run EXP001_config.xlsx -- -stub          # after --: passed to nextflow run
```

| Option | |
|---|---|
| `--input DIR` | The directory holding `gDNA/` (and `cDNA/`). Default: the workbook's directory, unless the Pipeline settings sheet names one |
| `--outdir DIR` | Where the results go. Default: `<input>/results`, unless the sheet names one |
| `--dry-run` | Check the workbook, the FASTQs and the genomes; print the Nextflow command; start nothing |
| `--<parameter> VALUE` | Any [pipeline parameter](modules/parameters.md), for this run only; it overrides the workbook: `--reference_dir /refs`, `--gdna_read_mode r1`. A misspelt one is refused, with the closest name suggested |
| `--<Site setting> VALUE` | Any Site sheet setting, for this run only: `--profile local`, `--container_engine docker`, `--slurm_queue long`, `--max_cpus 16`, `--max_memory '64 GB'`, `--max_time 2d`, `--work_dir DIR`, `--tmp_dir DIR` |
| `-resume` | Resume the last run from this folder: finished tasks are reused. `--resume` works too. Follow it with a run name or session ID (`-resume thirsty_einstein`) to resume an earlier one; `nextflow log` lists them |
| `-- ...` | Everything after `--` goes to `nextflow run` unchanged, and wins. Nextflow's other options (one dash) go here: `-- -stub`, `-- -profile slurm,apptainer,test` |

The launcher reads the workbook, checks it and the FASTQs it points at, makes
sure the image is there (the first run
[downloads it](container.md#automatic-download), once), writes the settings
to `<outdir>/pipeline_info/workbook_params.json`, and starts Nextflow on the
host. It reads the workbook with the host's `python3` when that has
`openpyxl`, and inside the image otherwise.

### Where to start it

Nextflow keeps running for as long as the run does, hours or for a large
library days, and the run stops when Nextflow stops. Start it somewhere that
outlives your terminal. With the Site sheet's `profile` set to `slurm`,
Nextflow itself does little: it submits every task as a job of its own and
waits for them.

=== "Job wrap"

    The way to run on a cluster: Nextflow runs in a small Slurm job of its
    own (`sbatch --wrap`) and submits the tasks from there. Set `profile`
    to `slurm` on the Site sheet.

    ```bash
    cd /data/EXP001
    sbatch -J EXP001 -c 2 --mem 8G -t 3-00:00:00 -o epidex_%j.log \
        --wrap "epidex run EXP001_config.xlsx"
    ```

    | | |
    |---|---|
    | Follow it | `tail -f epidex_<jobid>.log` |
    | See its jobs | `squeue -u $USER` |
    | Stop it | `scancel <jobid>` of this job: Nextflow then cancels the jobs it submitted |
    | Resume it | Submit again with `-resume` added to the `epidex run` command in `--wrap` |

    `sbatch` passes your current environment on to the job, so activate
    whatever provides `epidex`, `nextflow` and `apptainer` before submitting.
    If your cluster does not pass it on, load it in the job itself:
    `--wrap "source ~/.bashrc; micromamba activate epidex; epidex run ..."`, or
    `module load nextflow apptainer; epidex run ...`.

    `-t` is the longest the whole run may take; `sinfo -o "%P %l"` shows each
    partition's limit. With `profile` set to `local` instead, every task runs
    inside this one job: then ask for what the whole run needs (for example
    `-c 16 --mem 64G`) and set `max_cpus` and `max_memory` to match.

=== "screen"

    ```bash
    cd /data/EXP001
    screen -S EXP001
    epidex run EXP001_config.xlsx
    ```

    | | |
    |---|---|
    | Detach (the run continues) | ++ctrl+a++ then ++d++ |
    | Reattach | `screen -r EXP001` |
    | List sessions | `screen -ls` |
    | Close the session | `exit`, once the run has finished |

    The session lives on the machine you started it on; reattach from that
    machine.

=== "Local (foreground)"

    ```bash
    cd /data/EXP001
    epidex run EXP001_config.xlsx
    ```

    The run lives in this terminal: closing it, or losing the connection,
    stops the run (start it again with `-resume`). Fine for a test, or on
    a laptop with `profile` set to `local-small`. To keep it running after you
    log out without `screen`, send it to the background with its
    output in a log:

    ```bash
    nohup epidex run EXP001_config.xlsx > epidex.log 2>&1 &
    tail -f epidex.log
    ```

On a cluster, `screen` and the foreground both keep Nextflow on the
node you are logged in to. A login node often limits or ends long-running
processes, and a session inside an interactive job (`srun --pty`, `salloc`)
ends with that job, taking the run with it. The job wrap is the safe choice
there.

### Where settings come from

Later sources win:

1. the pipeline's defaults in `nextflow.config`;
2. the workbook's Site, Pipeline settings and Report sheets;
3. the command line.

Only workbook values that differ from the pipeline's defaults are passed, so a
workbook made for an older version does not pin defaults that have changed
since. The settings that change results are explained on
[Configuration options](configuration.md); every one is listed in the
[Parameter reference](modules/parameters.md).

## `epidex workbook`

```bash
epidex workbook EXP001_config.xlsx                                   # add or refresh the sheets
epidex workbook EXP001_config.xlsx --set profile=local-small --set reference_dir=/refs
epidex workbook EXP001_config.xlsx --set report.gtf=/refs/mm10/genes.gtf.gz --set top_cells=500
epidex workbook EXP001_config.xlsx --out EXP001_config.v2.xlsx       # write a copy
```

It adds the Site, Pipeline settings and Report sheets to a workbook that lacks
them, with the pipeline's current defaults, a drop-down where the choices are
fixed and a description on every setting. On an existing workbook it brings
colours, comments and drop-downs up to date and keeps every value.
`--set KEY=VALUE` fills in a value on the sheet that has the setting (Site,
Pipeline settings or Report; repeatable), and `--set KEY=` clears it. Each
value is checked first, so a misspelt name or a choice that does not exist is
an error. Two names are on two sheets, `gtf` and `bin_size`: they are a
pipeline parameter (the run's annotation, its tile size) and a report setting
(the report's gene track, its matrices' bin size). Name the sheet for them:
`--set report.gtf=PATH` or `--set pipeline.gtf=PATH`.

The Site sheet holds what describes the machine rather than the experiment:

| Setting | |
|---|---|
| `profile` | `slurm`, `local` or `local-small` (see [Profiles](#profiles)) |
| `container_engine` | `apptainer` (default), `singularity` or `docker` |
| `slurm_queue` | A Slurm partition; empty uses the cluster's default |
| `slurm_tmp_request`, `slurm_tmp_max` | How a job asks this cluster for local temporary disk, and the most to ask for. `auto` (default) finds out from Slurm; `none` never asks; or give the form, e.g. `--gres=tmpspace:{size}` ([how it works](troubleshooting.md#disk-quota-exceeded-or-no-space-left-on-device-in-a-task)) |
| `max_cpus`, `max_memory`, `max_time` | Ceilings for any one task; empty for none |
| `work_dir` | Nextflow's work directory; empty puts it beside `outdir` |
| `tmp_dir` | A directory to try first for temporary files; empty lets each task find local disk with room on its node ([how it works](troubleshooting.md#disk-quota-exceeded-or-no-space-left-on-device-in-a-task)) |
| `reference_dir`, `index_dir` | Where the genomes are, and where their indexes are kept when the reference tree is read-only |
| `container_image`, `container_binds` | The image, and extra directories to make visible inside it |
| `email`, `email_on_fail` | Mail when the run finishes, or only when it fails |

## `epidex report`

The QC report is off by default. With `make_report` set to TRUE on the Report
sheet, it is rendered when the run finishes. To render it again after changing
the Report sheet (a region added, a tornado plot set):

```bash
epidex report EXP001_config.xlsx --outdir /data/EXP001/results
epidex report EXP001_config.xlsx --gtf /refs/mm10/genes.gtf.gz --reference_presets presets.csv
```

Any Report sheet setting can also be given on the command line, as
`--<setting> VALUE`: it overrides the sheet for this render only, and the
workbook is not changed. A relative path is taken from the current directory.
`--gtf ''` falls back to the report's default, and a TRUE/FALSE setting given
alone (`--rasterize_plots`) is TRUE. To keep a value for the next renders, put
it on the sheet: `epidex workbook EXP001_config.xlsx --set report.gtf=PATH`.

It rewrites `<outdir>/pipeline_info/report_settings.yml` and renders the way
the run does: as a Slurm job of its own when the Site sheet's profile is
`slurm` (`--local` renders on this machine instead), with `report_cpus`,
`report_memory` and `report_time`. The run's `report_cache/` is reused, so
only the parts the change touched are computed again. `--dry-run` prints the
command and starts nothing. See [The QC report](report.md).

## Profiles

The Site sheet's `profile` and `container_engine` choose the Nextflow profiles
`epidex run` passes. With Nextflow directly, combine them yourself:
`-profile slurm,apptainer`.

| Profile | Use |
|---|---|
| `slurm` | Every task is a Slurm job, in `slurm_queue` or the cluster's default partition |
| `local` | Every task runs on this machine, within `max_cpus` and `max_memory`. (Not a Nextflow profile: it is Nextflow's default executor) |
| `local-small` | A laptop or small workstation: 8 CPUs and 14 GB at most, smaller chunks. Aligner memory is still derived from the reference |
| `apptainer`, `singularity` | The container runtime: bind paths derived from the run's settings, a 2 h pull timeout |
| `docker` | Docker, with the published image `ghcr.io/scellgendev/epidex:<version>`, pulled once per machine (see [Docker](container.md#docker)) |
| `test`, `test_multigenome`, `test_bulk` | End-to-end test runs on a dataset found under `--test_data_dir`: single cell gDNA + cDNA on mm10, single cell on hg38 + mm10, and bulk on mm10. The test datasets are not distributed with the pipeline |

## On this machine

Set `profile` to `local`, or `local-small` on a laptop, and start the run in
`screen` or the foreground (see [Where to start it](#where-to-start-it)).

On a shared interactive node, set `max_cpus` and `max_memory` to what your
session was given: Nextflow otherwise sees the whole node.

## On a Slurm cluster

Set `profile` to `slurm`. Nextflow then submits each task as a job and runs
itself for as long as the run does, so start it in a small job of its own
rather than on the login node: the **Job wrap** tab under
[Where to start it](#where-to-start-it) has the command, and how to follow,
stop and resume it.

Where things go:

| | |
|---|---|
| `--outdir` | The results |
| work directory | Nextflow's intermediates, by far the largest. Created beside the results, as `<parent of outdir>/work`, so it lands on the same filesystem. `work_dir` on the Site sheet or `-- -work-dir DIR` moves it |
| `<reference_dir>/<genome>/index/` | Indexes built on a genome's first run, reused afterwards |

All three must be on storage every node sees, not on a node-local `/tmp` and
preferably not in a quota-limited home directory. By default intermediates
are deleted as soon as nothing downstream needs them (`keep_intermediates`).

## Resuming

```bash
epidex run EXP001_config.xlsx --outdir /data/EXP001/results -resume
```

`-resume` reuses finished tasks only when `keep_intermediates` is TRUE. By
default each task's files are deleted once the tasks that read them have
finished, so a resumed run starts those tasks again; the pipeline warns when
the two are combined. For a first run of a new kind of library, set
`keep_intermediates` to TRUE, then delete the work directory once the results
are right.

## Multiple reference genomes

Name them. The names come from the workbook's `Well to genome` or `Sample to
genome` table and resolve to directories under `--reference_dir`:

```bash
--reference_dir /refs --genomes hg38,mm10
```

Reads are routed by their Round 1 barcode to the reference they belong to
*before* alignment, so nothing is mapped against the wrong genome and then
filtered afterwards. Reads with no genome assignment are counted as
`undetermined` in `statistics/genome_split/` and not aligned — a distinct
category from a demultiplexing failure.

Naming more than one reference is what turns the split on — there is no
separate flag. Each genome keeps its own GTF and blacklist. See the
[Parameter reference](modules/parameters.md#input-and-output) for the other forms `genomes`
accepts.

## Barnyard wells and xenografts: several genomes in one well

A well whose cells come from more than one species lists its genomes with
`;` in `Sample to genome` (or `Well to genome`): `hg38;mm10`. Its reads cannot
be routed by barcode, so they are aligned once to a hybrid of both references
(contigs named `hg38|chr1`, `mm10|chr1`, built and cached as
`<reference_dir>/hg38+mm10/index/` on first use; for hg38 + mm10 that is about
twice a single index). Each fragment then goes to the genome it aligned to,
with its own contig names, and is tagged, merged and counted with that
genome's other reads, so everything after alignment is unchanged.

Every barcode of those wells gets a species call from its confidently aligned
fragments (MAPQ >= `mapq_threshold`): the genome holding at least
`barnyard_min_fraction` (0.9) of them, otherwise `mixed` (two cells of
different species shared the barcode) or, below `barnyard_min_fragments`,
`uncertain`. A barcode is kept only in its own genome's matrices, a mixed one
in none. The h5mu of each genome stays separate and carries the call in `obs`
(`species_call`, `species_fraction`, `species_confidence` and fragments per
genome); merging genomes is left to the analysis.

- **One sample, two genomes** (a xenograft, a co-culture named once):
  `Well to sample` says `PDX1`, `Sample to genome` says `PDX1` → `hg38;mm10`.
  Human cells are `PDX1` in the hg38 matrices, mouse cells `PDX1` in mm10.
- **One sample per genome** (cells of two lines sorted into one well):
  `Well to sample` says `HEK;NIH3T3`, and the genomes pair with the samples in
  order, `hg38;mm10` — given in the table for that exact text, or by listing
  `HEK` → `hg38` and `NIH3T3` → `mm10` on rows of their own. A cell called
  hg38 is then `HEK`, one called mm10 `NIH3T3`.

Outputs: `statistics/barnyard/<library>__gDNA__hg38+mm10.species.tsv.gz` (every
barcode: call, fraction, confidence, fragments per genome, and the cell id it
has in each genome's matrices), `.species_epitopes.tsv.gz` (the same per
epitope, in ligation events), `.barnyard.yaml` (cells per call, the mixed
rate, and the doublet rate it implies, mixed / 2pq) and `.species_split.yaml`
(how the alignment was divided: chimeric pairs, records dropped). cDNA of
barnyard wells is not aligned yet.

## Nextflow directly

`epidex run` builds an ordinary `nextflow run` command, and `--dry-run` prints
it. The pipeline can be started without the launcher too:

```bash
nextflow run epidex/ \
    -profile slurm,apptainer \
    --config /data/EXP001/EXP001_config.xlsx \
    --input  /data/EXP001 \
    --outdir /data/EXP001/results \
    --reference_dir /refs --genomes hg38
```

- `--site_config FILE` loads a machine's settings from a config file instead
  of a Site sheet: the reference directory, Slurm queue and resource ceilings.
  Start from `conf/site.config.template`.
- A single reference can be given by path: `--fasta /refs/GRCh38.fa.gz
  --gtf /refs/GRCh38.116.gtf.gz`. It is then named `genome` in output paths.
- The execution trace, report and timeline go to `<outdir>/pipeline_info/`;
  `--trace false`, `--report false` or `--timeline false` switches one off.

## Deploying to a new cluster

1. **Copy the pipeline** (a `git clone`), the references and the data. Nothing
   ties the three to each other's location, and workbooks contain no absolute
   paths.
2. **The image** comes by itself with the first `epidex run`. Run
   `containers/download_image.sh` on a login node beforehand only if the node
   that starts runs has no internet access, or build it on the cluster (not
   on a laptop: a Mac builds arm64 and a cluster is x86_64). See
   [Getting the image](container.md).
3. **Fill in a Site sheet** once (`profile`, `reference_dir`, perhaps
   `slurm_queue`, `max_time`) and copy it into each workbook, or write a
   `--site_config` file.
4. **Start small**: one of your libraries at low depth, or a test profile,
   before a full run.

References and data can be anywhere on shared storage: the apptainer and
singularity profiles bind the top-level directory of every path the run
names (input, output, references, image), with symlinks resolved first.
Add `container_binds` on the Site sheet for anything else. Details are in
[Getting the image](container.md#files-outside-the-project-directory-are-not-found-inside-the-container).

A local `.sif` is used in place, so no container cache and no
`APPTAINER_TMPDIR` are needed to run. Both matter only when the image is
pulled from a registry, see
["no space left on device"](container.md#no-space-left-on-device-when-jobs-start).

## Offline operation

Once the image exists, a run needs no network access: no configs, references
or test data are fetched. The exceptions are the first run, which downloads
the image (or download or build it beforehand), and the optional completion
e-mail.
