# Report settings: defaults, the settings file, and command-line overrides.
#
# Three layers, later winning: the defaults below, then a YAML settings file,
# then anything passed as an Rmd parameter. So a site keeps one settings file
# and the render driver only has to say which run and which genome.

MABID_DEFAULTS <- list(
  # -- what to report on ---------------------------------------------------
  run_dir           = NULL,   # pipeline results directory (required)
  genome            = NULL,   # NULL: the first reference found
  experiment        = NULL,   # NULL: the first experiment found
  sample_filter     = NULL,   # NULL: every sample
  # Cell type of each sample, matched against the presets' `sample` column so
  # references follow the biology rather than the sample's name: one name for
  # every sample (`mESCs`), or a map {sample: type}. NULL: a sample's type is
  # its name.
  cell_types        = NULL,
  # The samples' order in figures, legends and tables, first to last. An entry
  # may be `name=label`: the report shows the label (files keep the name).
  # Samples not named follow in the workbook's order. NULL: the workbook's order.
  sample_order      = NULL,
  # Written by epidex (run and report): the workbook's samples, in its order.
  # NULL: the plate order of the run's adapter config, else by name.
  workbook_sample_order = NULL,

  # -- appearance ----------------------------------------------------------
  theme_preset      = "report",   # report | presentation | print
  # FALSE: figures are SVG with real (selectable, searchable) text; see
  # R/02-figures.R. TRUE: every figure is a PNG at figure_dpi, text included.
  rasterize_plots   = FALSE,
  # PNG resolution when rasterize_plots is TRUE, and of the data layers of the
  # figures the checklist marks `png`.
  figure_dpi        = 300,
  # Which figures keep their data layers as an image inside the SVG (`png`)
  # and which stay fully vector (`svg`). The checklist is a CSV of figure ids;
  # `figure_formats` overrides single ids, e.g. {cell-scatter: svg}.
  figure_formats_file = "",   # empty: presets/figure_formats.csv
  figure_formats    = NULL,
  # Keep drawn figures in the report cache (report_cache/figures/), so a
  # re-render shows a figure whose data, settings and code did not change
  # without drawing it again. FALSE: draw every figure every time.
  cache_figures     = TRUE,

  # -- annotation ----------------------------------------------------------
  # GTF for the gene track. The pipeline does not currently record which GTF a
  # run used, so this has to be given; when a later version publishes its
  # params the reader picks it up and this can stay empty.
  gtf               = "",     # "" : the GTF beside the run's reference, if any; "none": no gene panel
  # Pipeline checkout, used to find assets/tags/*.csv. The tag library is what
  # maps a Round 1 tag to a plate well.
  pipeline_dir      = "",
  tag_library       = "",     # explicit path, overrides pipeline_dir

  # -- raw reads (optional) ------------------------------------------------
  # FASTQ files for the read-structure and base-composition panels, which draw
  # R1 and R2 against each other. Give the pair, or either mate alone and the
  # other is found by swapping _R1_ and _R2_ in the name. A glob or directory
  # is fine. Both empty: the FASTQs the run recorded as its inputs.
  fastq_r1          = "",
  fastq_r2          = "",
  fastq_sample_size = 2000,
  fastq_skip        = 2e6,

  # -- reference comparisons (optional) ------------------------------------
  reference_presets = "",     # CSV; see reference_presets_template.csv

  # -- analysis choices ----------------------------------------------------
  matrix_ligation   = "all",  # which view the single-cell matrices show
  # Ligation views that get a tab in the tracks, correlation, FRiP and tornado
  # sections, e.g. "all" alone. NULL: every view the run produced.
  ligation_views    = NULL,
  # The "Epitope pairing" section (which epitopes ligated together).
  epitope_pairing   = TRUE,
  cell_method       = "auto", # auto (= inflection) | inflection | gmm | whitelist | threshold
  min_unique_per_cell = 100,  # method threshold, and the fallback for a curve too short to fit
  max_unique_per_cell = NULL, # optional ceiling on top of any method; NULL: none
  top_cells         = 200,    # per sample, for the single-cell matrices
  # Duplets. A link (a barcode and one next-round barcode) is co-travelling
  # when more barcodes went along it than a random split allows: a binomial
  # test on the number of barcodes, false discovery rate duplet_fdr. Barcodes
  # under duplet_min_reads reads, or under 1% of the link's largest barcode
  # (its one-base error copies), are not counted.
  duplet_fdr        = 0.01,
  duplet_min_reads  = 30,
  # A cell is unusually deep when its fragments exceed its sample's median by
  # more than this many median absolute deviations, on a log scale.
  duplet_deep_mads  = 3,
  bin_size          = NULL,   # cell matrices; NULL: adaptive to depth (adaptive_bin_size(), 600-3000 bins)

  # -- regions -------------------------------------------------------------
  # Gene symbols or explicit regions, mixed freely. Symbols are padded by
  # region_flank on each side.
  track_regions     = c("chr1", "chr19"),
  # Padding either side of a GENE, not of an explicit region. 2 Mb puts the
  # gene in its neighbourhood: at the pipeline's 10 kb bins a 50 kb flank is
  # five bins, which shows the gene and nothing around it.
  region_flank      = 2e6,
  matrix_regions    = c("chr1"),
  # Coverage tracks on a 0-1 axis, divided by the strongest track of their
  # epitope ("epitope") or each by its own maximum ("track").
  track_scale       = "epitope",
  # With track_scale "epitope": a track whose library has fewer than this
  # fraction of the unique reads of its epitope's largest library (a
  # free-adapter control in a sample without the adapter, a failed sample)
  # does not set the epitope's scale; it is drawn capped at 1 and marked sparse.
  track_sparse_fraction = 0.01,

  # -- correlation ---------------------------------------------------------
  # NULL: the run's own bin_size (pipeline parameter, the bins of its bigWigs
  # and matrices; 10 kb by default).
  correlation_bin_size = NULL,
  correlation_chroms   = NULL,  # NULL: the standard chromosomes in the BAM header

  # -- tornado plots -------------------------------------------------------
  # Tracks are rebuilt from the split BAMs at this resolution: the pipeline's
  # own bigWigs are 10 kb, which is one bin across most peaks.
  # A presets row can set its own flank, body and bin; these are the fallbacks.
  tornado_bin_size     = 1000,
  tornado_flank        = 10000,  # either side of the anchor (or of the body)
  tornado_body         = 10000,  # scaled body length for `scale` region sets
  tornado_max_regions  = 1000,   # rows per region set, randomly subsampled; 0 = all
  # Summary profile: tmeanNN (mean once the top NN% of regions per bin are
  # dropped), sum, mean, median, or pNN (e.g. p90).
  tornado_summary      = "tmean5",
  # Layout of the summary and heatmap grids: "regions" puts region sets in rows
  # (epitopes, or a heatmap's tracks, in columns); "epitopes" transposes it.
  tornado_rows         = "regions",
  # How the matrices are computed: "epidex" (in R from the bigWigs' intervals,
  # seconds per matrix) or "deepTools" (computeMatrix, minutes per matrix on
  # large windows). The two agree to float32 rounding. Case does not matter.
  tornado_engine       = "epidex",
  # Memory the tornado matrices may use at once, in GB. NULL: half the memory
  # limit of the job (Slurm) or of the machine. Lower it to share a machine.
  tornado_memory_gb    = NULL,

  # -- external tools and caching ------------------------------------------
  # deepTools and samtools run from the pipeline's container. Empty: the
  # image the run itself used, from its params.json.
  container_image      = "",
  # Extra paths to bind; the directories of the files a command reads and
  # writes are bound already (container_bind_roots()).
  container_binds      = NULL,
  # Derived files (tornado tracks and matrices, FRiPs, binned tracks, the
  # sections' data) live in <run_dir>/report_cache, where the pipeline's
  # REPORT_PREP tasks also put what they compute during the run. Internal:
  # prep.R points it at its task directory.
  cache_dir            = "",
  threads              = NULL    # NULL: SLURM_CPUS_PER_TASK, else 4
)

#' Merge the three settings layers.
mabid_settings <- function(params = list(), settings_file = NULL) {
  s <- MABID_DEFAULTS
  if (!is.null(settings_file) && nzchar(settings_file)) {
    if (!file.exists(settings_file)) stop("settings file not found: ", settings_file)
    s <- utils::modifyList(s, yaml::read_yaml(settings_file))
  }
  params <- params[!vapply(params, is.null, logical(1))]
  params <- params[names(params) != "settings"]
  s <- utils::modifyList(s, params)
  if (is.null(s$run_dir) || !nzchar(s$run_dir)) stop("run_dir is required")
  if (is.null(s$threads)) {
    s$threads <- suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4")))
    if (is.na(s$threads)) s$threads <- 4L
  }
  s
}

#' Pick a genome's value out of a setting that may be given per genome.
#'
#' A multi-reference run needs a different GTF and different regions for each
#' reference -- hg38 coordinates mean nothing on mm10. Any of these settings
#' may therefore be written either as one value for every genome:
#'
#'     gtf: /refs/hg38.gtf.gz
#'
#' or as a mapping keyed on the genome name:
#'
#'     gtf:
#'       hg38: /refs/hg38.gtf.gz
#'       mm10: /refs/mm10.gtf.gz
#'
#' A mapping with no entry for this genome means "nothing for this one", which
#' is how a reference with no annotation renders without browser tracks while
#' its sibling keeps them.
per_genome <- function(value, genome, default = NULL) {
  if (is.null(value)) return(default)
  if (!is.list(value) || is.null(names(value)) || !any(nzchar(names(value)))) {
    return(value)
  }
  if (genome %in% names(value)) value[[genome]] else default
}

#' Resolve every genome-aware setting for one genome.
resolve_for_genome <- function(settings, genome) {
  for (key in c("gtf", "track_regions", "matrix_regions", "correlation_chroms",
                "bin_size", "region_flank", "tornado_bin_size", "tornado_flank",
                "tornado_body", "tornado_max_regions", "tornado_summary", "tornado_rows")) {
    settings[[key]] <- per_genome(settings[[key]], genome,
                                  default = MABID_DEFAULTS[[key]])
  }
  if (is.null(settings$gtf)) settings$gtf <- ""
  settings
}

#' Locate the tag library for a modality.
#'
#' Prefers an explicit path, then the pipeline checkout. Which of the three
#' shipped libraries applies is decided by the layout each declares rather than
#' by the filename, so a renamed or added kit file still resolves.
find_tag_library <- function(settings, single_cell, modality = "gDNA") {
  if (nzchar(settings$tag_library %||% "")) return(settings$tag_library)
  if (!nzchar(settings$pipeline_dir %||% "")) return(NULL)
  dir <- file.path(settings$pipeline_dir, "assets", "tags")
  if (!dir.exists(dir)) return(NULL)
  files <- list.files(dir, pattern = "\\.csv$", full.names = TRUE)
  for (f in files) {
    lib <- try(read_tag_library(f), silent = TRUE)
    if (inherits(lib, "try-error")) next
    if (identical(lib$layout$MODALITY, modality) &&
        identical(lib$layout$IS_SINGLE_CELL == "1", single_cell)) return(f)
  }
  NULL
}

#' Expand a glob or directory into FASTQ paths of one mate.
resolve_fastq <- function(spec, mate = "R1") {
  if (is.null(spec) || !length(spec) || !any(nzchar(spec))) return(character())
  out <- unlist(lapply(spec[nzchar(spec)], function(x) {
    if (dir.exists(x)) list.files(x, pattern = paste0("_", mate, "[_.].*f(ast)?q(\\.gz)?$"),
                                  full.names = TRUE)
    else Sys.glob(x)
  }))
  sort(unique(out[file.exists(out)]))
}

#' The FASTQ pairs named by the settings, or NULL when neither mate is set.
#'
#' Either mate alone finds the other by swapping `_R1_`/`_R2_` in its name;
#' both given are paired in sorted order, which is how a glob of each lists
#' them.
settings_fastq_pairs <- function(r1_spec, r2_spec, sample) {
  r1 <- resolve_fastq(r1_spec, "R1"); r2 <- resolve_fastq(r2_spec, "R2")
  swap <- function(x, from, to) ifelse(grepl(paste0("_", from, "_"), x, fixed = TRUE),
                                       sub(paste0("_", from, "_"), paste0("_", to, "_"), x,
                                           fixed = TRUE), NA_character_)
  if (!length(r1) && !length(r2)) return(NULL)
  if (!length(r2)) r2 <- swap(r1, "R1", "R2")
  if (!length(r1)) r1 <- swap(r2, "R2", "R1")
  if (length(r1) != length(r2)) {
    stop("fastq_r1 and fastq_r2 name ", length(r1), " and ", length(r2),
         " files; give them as pairs")
  }
  data.frame(sample = sample, modality = "", R1 = r1, R2 = r2, stringsAsFactors = FALSE)
}

#' Standard chromosomes from a set of contig sizes.
#'
#' Matches the pipeline's own `chromosome_mode = 'standard'`: the canonical
#' autosomes plus the sex and mitochondrial chromosomes under either naming
#' convention, so a 27,000-contig assembly does not put 27,000 rows into a
#' correlation matrix.
#'
#' The optional `p`/`q` suffix is for assemblies whose chromosomes are
#' published as arms rather than whole — the axolotl AmexG build names them
#' `chr10p`, `chr10q`, and without it every one of its real chromosomes would
#' be classed as an unplaced contig.
#'
#' Where nothing matches at all (a reference with no canonical naming), the
#' largest `fallback_n` contigs are used instead: an arbitrary choice, but a
#' far better one than every scaffold in the assembly.
standard_chromosomes <- function(chrom_sizes, fallback_n = 24) {
  bare <- bare_chrom(names(chrom_sizes))
  keep <- grepl("^([0-9]{1,2}|[IVXLC]+|[XYZW]|MT?)[pq]?$", bare)
  if (any(keep)) return(names(chrom_sizes)[keep])
  names(sort(chrom_sizes, decreasing = TRUE))[seq_len(min(fallback_n,
                                                          length(chrom_sizes)))]
}
