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
- `make_tagged_bam` (workbook, `nextflow.config` or `--make_tagged_bam true`)
  publishes the deduplicated library BAM, `<library>.<modality>.tagged.bam`,
  as before. It is off by default; see "Changed".
- `range_records` (20M by default): records per range task after tagging.

### Changed

- `epidex workbook --set` checks each value before writing: an unknown name or
  an invalid choice is an error. An unknown name used to be ignored without a
  word.
- `epidex report` and `epidex workbook` refuse arguments after `--`, which
  only `epidex run` passes on (to Nextflow).
- The FASTQs are split by a new `SPLIT_FASTQ` (python-isal, GNU `split` and
  `bgzip`) instead of `SEQKIT_SPLIT`: 13 minutes instead of 25 on a 129 GB
  lane. seqkit decompressed each file on one thread, which more threads did not
  help. The chunks are about 11% larger (bgzip level 1), and the task now fails
  when R1 and R2 do not hold the same number of reads.
- Everything after tagging runs one range of each library per task, and no
  merged BAM is written. `RANGE_PLAN` cuts the library into ranges of about
  `range_records` records from the chunks' indexes; each `RANGE_TASK` merges
  its range out of the chunks, ranks the duplicates (with the reads 50 kb
  before and 30 kb after a range cut inside a contig), and runs the epitope
  split, read statistics, library profile and fragment-store collection over
  it; `JOIN_EPITOPE_BAMS`, `JOIN_STATS` and `JOIN_FRAGMENT_STORE` put the
  ranges back together. This replaces `SAMTOOLS_MERGE`, `DEDUP_READS`,
  `SPLIT_BY_EPITOPE`, `READSTATS`, `LIBRARY_PROFILE` and `FRAGMENT_STORE`.
  Every output is the same read for read and count for count (checked against
  the previous stages' on a test library). On a full PBMC lane the stretch from tagging to
  the split BAMs is expected to take about 20 minutes instead of about 2 hours.
  A library is at most 256 ranges however many contigs the reference has:
  small contigs are grouped, so a 27k-contig assembly is not 27k tasks.
- The tagged BAM is no longer published unless asked for (`make_tagged_bam`).
  Nothing in the pipeline reads it any more, and on a full PBMC lane it is
  about 125 GB. When asked for, it is concatenated from the range
  tasks' own by `JOIN_TAGGED_BAM`, which nothing waits for. Its header carries
  the first chunk's program lines rather than every chunk's. The report and
  `notebooks/tools/combine_runs.py` find a run's libraries from its
  `statistics/*.tagstats.yaml` instead, and read contig sizes from a split
  BAM when there is no tagged BAM.
- Intermediates that a task emits as a directory (the range tasks'
  `range_<k>/`) are removed during the run like single files, once every join
  that reads them has written. Before, only regular files were removed.
- New `epidex-range` (`plan`, `run`, `join-split`, `join-stats`,
  `join-fragments`). `epidex-tag --stage dedup` is gone.
  `epidex-split-epitope`, `epidex-readstats`, `epidex-profile` and
  `epidex-fragment-store` run in one process when used on their own:
  `--threads` is htslib threads, `epidex-profile --processes` and
  `epidex-fragment-store --threads` are gone.
- `epidex-fragment-store` on its own counted every record as `reads`; it now
  counts the records on the chromosome set, as the pipeline's store always
  has.
- The unplaced unmapped reads at the end of the tagged BAM (and of the split
  BAMs) are in chunk order. They were interleaved in an order that depended
  on how many workers took them; the reads themselves and every count are the
  same.
- `TAG_CHUNK` writes a CSI index beside each chunk BAM, made by the sort as it
  writes. The range tasks use it to read only their own range of each chunk.
- The report reads the presets' BED files gzipped (`.bed.gz`, bgzip
  included) or as a `.zip` holding one `.bed`, as well as plain, without
  unpacking them to disk. A gzipped one was decompressed into the temporary
  directory before, which a compute node may cap well below a genome-wide
  peak set; a zipped one could not be read.
- The blacklist may be a `.zip` holding one `.bed`, as well as plain or
  gzipped: given as `blacklist`, or found in a genome directory as
  `*blacklist*.zip`. `epidex run` checks a zipped one before the run starts.
- Development builds can be published as GitHub pre-releases with a `-dev`
  version (`0.3.3-dev`), image included, so they can be tested outside the
  cluster; see `containers/RELEASING.md`. The Docker image of a pre-release is
  tagged with its version only; `:latest` stays on the last full release.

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
