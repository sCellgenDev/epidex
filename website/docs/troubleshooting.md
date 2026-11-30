# Troubleshooting

Problems that come up when setting up or running epidex, roughly in the order
a new installation meets them.

## Apptainer / Singularity

The container problems have their own section on
[The container image](container.md#apptainer-singularity-troubleshooting):

- [jobs die with "no space left on device"](container.md#no-space-left-on-device-when-jobs-start)
  when an image is pulled at run time;
- ["Failed to create user namespace" / "operation not permitted"](container.md#failed-to-create-user-namespace-operation-not-permitted)
  on a kernel without unprivileged user namespaces, which is also what a
  Singularity installed from conda runs into;
- [files outside the project directory are "not found"](container.md#files-outside-the-project-directory-are-not-found-inside-the-container),
  and how the bind paths are derived.

Apptainer does not run on macOS; use the `docker` profile there, with an image
passed as `--container_image`.

## The workbook does not match the FASTQs

`epidex run WORKBOOK --dry-run` checks the workbook and the FASTQs without
starting anything, and names what does not match:

- **"no workbook sample for ..."**: a FASTQ's file name does not contain any
  of the workbook's sample names. Name the files after the samples
  (`<experiment>_<sample>_S<n>_L<lane>_R1_001.fastq.gz`), or give the sample a
  `FASTQ` pattern, a unique part of its file name.
- **"... has no mate"**: every `_R1_` file needs its `_R2_` beside it.
- **"has no gDNA/ or cDNA/ directory"**: `--input` is the directory that
  *holds* `gDNA/` and `cDNA/`, not one of them.
- **"no tag library for kit ..."**: the workbook's `Kit` is not one the tag
  libraries serve; the message lists those that are. The single-cell kits are
  `ChromaPlex` and `ChromaPlex-Tx`; older names are not accepted. See
  [Kits](workbook.md#kits).

### Sample names with non-ASCII characters on a non-UTF-8 host

A sample such as `7x3µg` matches its FASTQs only when file names are read as
UTF-8. On a host whose locale is not UTF-8 (`LANG=en_US`, which is
ISO-8859-1), Python would read the file name as `7x3Âµg` and report "no
workbook sample". The `epidex` script exports `PYTHONUTF8=1` (keeping a value
you set), and every pipeline task runs with `PYTHONUTF8=1` and
`LC_ALL=C.UTF-8` whatever the host's locale. Only when calling the launcher
directly (`python -m epidex.launcher`) on such a host do you need to export
`PYTHONUTF8=1` yourself.

In output file names, sample names keep letters, digits and underscores; other
characters become a dash and `µ` becomes `u` (`7x1µg` becomes `7x1ug`).

## `-resume` re-runs everything

`-resume` works only with `--keep_intermediates true`. By default each task's
work files are deleted as soon as the task consuming them has finished, so a
cached task whose inputs are gone runs again. The pipeline warns when the two
are combined. For a first run on a new machine or a new kind of library, keep
the intermediates so a failure can be inspected and resumed.

## Tasks are killed for memory or time

Memory for the heavy steps (alignment, STAR, tile matrices, coverage, library
depth) is derived from the reference and the data rather than fixed, and a task
killed for memory or time is retried twice, asking for more each time
([Resource sizing](dev/sizing.md)). If a task still fails on its last attempt:

- look at `<outdir>/pipeline_info/execution_trace.txt` for its peak memory
  (`peak_rss`) against what it asked for;
- raise the ceiling (`max_memory`, `max_time` on the Site sheet or in the site
  config); a task never asks for more than the ceiling;
- on Slurm, check that the partition's time limit fits `max_time`.

## The run finished, but Nextflow printed `[FAILED]`

A task that failed and then succeeded on a retry still appears as failed in
Nextflow's own closing line. The pipeline prints the real outcome first
(completed, failed, and how many tasks were retried); trust that line, and the
execution trace.

## The report says to process the run again

The QC report reads results of pipeline 0.3.0 and later only: the barcodes of
earlier runs are named differently ([Changes and legacy formats](changes.md)).
Run the library again with the current version.

## The report is missing a section

Sections are drawn only from what the run produced and the Report sheet asks
for. Tornado plots and FRiP need region sets for the genome (the
`reference_presets` file), coverage tracks need `track_regions`, gene names
need the genome's GTF. See [The QC report](report.md).

## Index files are older than their BAM

Tools warn when an index is older than its data file. Publishing copies a file
and its index side by side, so a large BAM can land after its index; once
publishing is complete the pipeline re-stamps every published `.csi`, `.bai`
and `.tbi` to postdate its file. The warning therefore only appears for files
copied afterwards without preserving times (use `cp -p` or `rsync -t`).
