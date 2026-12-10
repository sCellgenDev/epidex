# Changelog

All notable changes to epidex are listed here. Versions follow
[Semantic Versioning](https://semver.org/); the pipeline version is
`manifest.version` in `nextflow.config`, and the image is named after it
(`epidex-<version>.sif`).

## [Unreleased]

### Added

- `epidex report` takes the Report sheet's settings on the command line
  (`epidex report X.xlsx --gtf PATH --reference_presets CSV`), for that render
  only; the workbook is not changed.
- `epidex workbook --set` fills in Report sheet settings too. A name on two
  sheets (`gtf`, `bin_size`) needs the sheet: `--set report.gtf=PATH`.
- The report lists samples in the workbook's order (a plate's samples from
  well A1 on, a side-by-side workbook's columns left to right) instead of
  alphabetically, in every figure, legend, tab and table; sample colours follow
  that order. The Report sheet's new `sample_order` sets another order and can
  give samples display names (`SampleB=cells B, SampleA`) without renaming
  anything or rerunning the pipeline.

### Changed

- `epidex workbook --set` checks each value before writing: an unknown name or
  an invalid choice is an error. An unknown name used to be ignored without a
  word.
- `epidex report` and `epidex workbook` refuse arguments after `--`, which
  only `epidex run` passes on (to Nextflow).
- The chunks are merged in parallel, one group of whole contigs per task
  (`SAMTOOLS_MERGE_GROUP`, 16 by default, set with the new `merge_groups`), and
  then joined and indexed (`SAMTOOLS_MERGE_CONCAT`). The merged BAM is the same
  read for read. On a 98-chunk library (188 GB) the merge went from 55.5 to
  18.5 minutes. On a cluster with slow storage the single merge had timed out
  at 4, 8 and 12 hours.
- `TAG_CHUNK` writes a CSI index beside each chunk BAM, made by the sort as it
  writes. The merge groups use it to read only their own contigs.
- The merge's time limits follow the size of the chunks instead of a fixed
  4 hours that doubled on each retry, so a large library gets enough time on
  its first attempt (at most 12 hours per attempt).

### Fixed

- The report's single-cell matrices failed with "TabixFile: file(s) do not
  exist: ...fragments.tsv.gz.tbi" on results of 0.3.1 and later, whose
  fragment files have a `.csi` index. The report now uses whichever index is
  there, `.csi` or `.tbi`. No new image needed; re-render with `epidex report`.

## [0.3.2] - 2026-12-07

### Fixed

- Lanes of one sequencing run are one library. Each FASTQ pair used to become
  a library of its own (`<sample>_L1`, `<sample>_L2`). In single cell that failed in the tile matrices ("input file
  name collision": both lanes wrote the same split BAM names), and it would
  have counted every cell twice, under two barcodes. In bulk a sample's lanes
  gave separate results. The lanes are now read one after another as one
  stream, as if the FASTQs had been concatenated, without writing a merged
  copy. Only pairs whose names differ in the lane number alone are combined;
  pairs of separate runs, chunked files or another library in the folder stop
  `epidex run` with a message. Separate sequencing runs of one library are
  concatenated beforehand (Workbook page, "Several lanes or sequencing runs").
  The samplesheet keeps one row per pair, with a new `lane` column, and
  `epidex run` notes which libraries have several pairs. Needs the 0.3.2
  image.
- The pipeline version recorded in `kit.yml` and the software versions said
  0.3.0 in 0.3.1 runs: the Python package had its own copy of the version.
  It now reads the one in `pyproject.toml`.
- The `epidex` launcher is executable again ("Permission denied" after
  pulling the previous commit).
- `-resume` no longer starts again from demultiplexing when the run is
  launched from the workbook's folder. The first step was given that whole
  folder as input, and Nextflow keys a folder on its modification time, which
  changes whenever a file in it is created, removed or renamed (the log
  rotating at every launch, results, a clean-up). That step then ran again,
  and with its new output files so did every step after it. It now gets only
  the workbook(s) and the `gDNA/`, `cDNA/` and `gDNA_negative_control/`
  FASTQ folders, so it reruns only when the workbook is edited or FASTQs are
  added, removed or renamed. The first run with this fix starts over once.

### Changed

- `epidex run` takes `-resume` (or `--resume`) directly, optionally followed by
  a run name or session ID: `epidex run X.xlsx -resume`. The `--` is no longer
  needed for it. Nextflow's other options still go after `--`.

## [0.3.1] - 2026-12-04

### Fixed

- Fragment files on genomes with chromosomes over 2^29 bp (about 537 Mbp,
  such as the axolotl assembly) no longer fail with "cannot be stored in a tbi
  index". Fragment files now get a CSI index (`.csi`) by default. Needs the
  0.3.1 image.
- `epidex run`, with or without `--dry-run`, checks the reference genomes
  before anything starts: an unset `reference_dir`, a genome without its
  directory under it, or a directory without exactly one FASTA is an `ERROR`
  that says what to set. For each genome it notes the FASTA, GTF and blacklist
  it will use, and whether the index is reused or built on first use. epidex
  never downloads a reference.
- Notes about the workbook ("using N of 96 DPMs", "'Sample to genome' key(s)
  restored from the plate") are printed once, not twice.
- No more "Access to undefined parameter `container_image`" warning at the
  start of every run.
- No more "Process 'EPIDEX:COLLECT_VERSIONS' cannot be executed by 'slurm'
  executor" warning: that process runs inside Nextflow and now says so.
- Tasks no longer write their temporary files to a small, quota-limited
  `/tmp` by accident. A job's own `$TMPDIR` (`/scratch/<jobid>`) was not bound
  into the container, so programs fell back to the node's `/tmp` ("Disk quota
  exceeded" in the cis rescue). Now each task picks its temporary directory on
  the node it runs on, from the job's own scratch and the node's local disks,
  by reserving the space its step needs (which also meets a quota `df` does
  not show). The container sees the choice as `/var/tmp`, wherever it is. The
  work directory is used only when no local disk has room, with a warning. A
  task that still runs out of space is retried, reserving twice as much.

### Added

- `fragment_index` (`csi` | `tbi`): `tbi` writes the `.tbi` that some R tools
  (Signac, ArchR) look for. A fragment file with a position past what TBI can
  hold still gets a `.csi`, and the task log says so.
- GFF3 annotation: a genome directory may hold a `*.gff3(.gz)` (or `*.gff`)
  instead of a GTF. It is converted to GTF once, on the genome's first run
  (`epidex-gff2gtf`, new in the image), and cached as `index/annotation.gtf.gz`.
  Ensembl, GENCODE and RefSeq layouts are read; on Ensembl's mouse annotation
  the result matches Ensembl's own GTF gene for gene and exon for exon. A GTF
  beside a GFF3 is preferred. Needs the 0.3.1 image.
- `tmp_dir` (Site sheet, site config, or `epidex run --tmp_dir DIR`): a
  directory to try first for temporary files.
- `slurm_tmp_request` and `slurm_tmp_max`: the steps that write large
  temporary files ask Slurm for the local disk they need. With the default
  `auto`, `epidex run` finds how this cluster takes such a request
  (`--gres=tmpspace:{size}`, `--tmp={size}`, ...) from `sinfo` and checks it
  with `sbatch --test-only`, which submits nothing; where there is none,
  nothing is requested. `none` turns it off; a form can also be given.

### Changed

- `epidex run` takes the pipeline's own parameters directly:
  `epidex run X.xlsx --reference_dir DIR`, no `--` needed. Only parameters the
  pipeline declares are accepted; a misspelt one is refused with the closest
  name suggested. Nextflow's own options (`-resume`) still go after `--`.
- `epidex run` also takes the Site sheet's settings, for that run only:
  `--profile`, `--container_engine`, `--slurm_queue`, `--max_cpus`,
  `--max_memory`, `--max_time`, `--work_dir`.
- The Quick start's step 4 builds the run command from a few choices (OS,
  container, profile, where Nextflow runs), one option per line, and says
  what the chosen profile does. The Running page's "Where to start it" drops
  its tmux tab.

## [0.3.0] - 2026-12-01

First public release.

### Pipeline

- Processes ChromaPlex (single-cell chromatin), ChromaPlex-Tx
  (chromatin and transcriptome from the same cells) and bulkMAbID libraries.
  The input is FASTQ pairs plus one `.xlsx` configuration workbook per
  experiment.
- `epidex run WORKBOOK --input DIR --outdir DIR` checks the workbook and the
  FASTQs it names, then starts Nextflow. `epidex workbook` adds the Site,
  Pipeline settings and Report sheets. `epidex report` renders the QC report
  again.
- Demultiplexing is configurable: the barcode layout and the tag libraries are
  data files, not code, so kits with other adapters, spacers or numbers of
  barcoding rounds need no code changes. Cell barcodes are numeric: round
  digit, then tag index (`196294339`).
- Reads can be split by reference genome per well, for plates that mix
  organisms, barnyard wells and xenografts.
- gDNA is aligned paired-end with minimap2 against a prebuilt `.mmi` index.
  R1-only and R2-only modes cover a mate that failed sequencing. cDNA is
  aligned with STAR.
- The 5' DPM is never hard-trimmed. Restriction cut sites are recovered from
  the soft clip, so the cut-site distance test reflects the real digest.
- Pairs that religated across loci are kept and tagged with their mate contig
  and cis/trans topology. A cis rescue re-places pairs whose trans placement
  was a coin flip.
- Duplicates are marked across the whole library. The tagged BAM records the
  fragment length, and fragment-length and library-depth (saturation)
  statistics are written alongside it.
- Outputs per sample, epitope and ligation mode: split BAMs, fragment files and
  stores, bigWig tracks (RPGC by default, with an optional blacklist and
  standard chromosomes only), tile matrices as h5ad/h5mu, and loom files.
- BAMs are indexed with CSI by default, so very large genomes work (BAI is
  optional). Each index is written after its BAM, so its timestamp is never
  older.
- Intermediate files can be removed as soon as no later step needs them
  (`keep_intermediates = false`).
- Optional e-mail on completion and on failure.
- The pipeline image is published with each GitHub release. The first
  `epidex run` downloads it into the pipeline directory, checks its SHA-256
  and reuses it from then on; no task downloads an image.
  `containers/download_image.sh` does the same ahead of time, and
  `containers/build_image.sh` builds it instead. A plain `nextflow run`
  downloads it too, in the head job before any task.
- `containers/Dockerfile`: a Docker image for machines where Docker is the
  only container runtime (macOS, Linux without Apptainer), published as
  `ghcr.io/scellgendev/epidex:<version>` for linux/amd64 and linux/arm64 and
  used by the `docker` profile. Both recipes run the same build scripts.

### Report

- A QC report per reference genome is rendered at the end of the run: read
  fates, chemistry (digest and ligation), cell calling, duplets and
  co-travelling barcodes, saturation, tracks, tornado plots, FRiP and
  correlation with reference profiles. Section and figure caches make a
  re-render fast.

### Packaging

- One container image holds every tool the pipeline and the report run. It is
  built from `containers/epidex.def` with `containers/build_image.sh`. Once it
  is built, no network access is needed.
- Runs locally (Linux, macOS) and on SLURM. Nextflow 26.04 or later is
  required.
