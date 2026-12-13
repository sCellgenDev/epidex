# Reference comparisons: correlation between tracks, FRiP, and the reference
# data behind both (and behind the tornado plots in 85-tornado.R).
#
# Reference data comes from one presets CSV. Correlation between a run's own
# tracks needs none; FRiP, reference tracks and tornado region sets appear only
# where a preset row applies, so a genome or sample with no published data
# simply has fewer panels.

#' Read a reference presets CSV.
#'
#' Columns:
#'   genome           which reference these rows describe
#'   sample           the sample they apply to; blank applies to every sample
#'                    on that genome
#'   label            display name of the reference set
#'   epitope          the epitope it is compared against; blank for a set that
#'                    is not one epitope (genome features, expressed genes)
#'   bam, bed, bigwig paths; blank where not available. A bed may be plain,
#'                    gzipped (.gz) or a .zip holding one BED
#'   anchor           how the tornado plots place the `bed` regions: `center`,
#'                    `start` (strand-aware, e.g. a TSS) or `scale` (scaled to
#'                    a common body length, for genes and domains)
#'   use_frip         use this row's `bed` as a FRiP peak set
#'   use_correlation  include this row's `bigwig` in the correlation
#'   use_tracks       draw this row's `bigwig` under its epitope
#'   use_tornado      use this row's `bed` as a tornado region set
#'
#' Missing files are reported and dropped rather than failing the render: a
#' presets file is usually shared between projects and lists references that a
#' given machine does not have.
read_reference_presets <- function(path, genome = NULL, quiet = FALSE) {
  if (is.null(path) || !nzchar(path)) return(NULL)
  if (!file.exists(path)) {
    warning("reference presets not found: ", path); return(NULL)
  }
  # The template carries its documentation as leading `#` lines, which is the
  # only place a user reads it; strip them rather than requiring a bare CSV.
  lines <- grep("^\\s*#", readLines(path, warn = FALSE), value = TRUE, invert = TRUE)
  lines <- lines[nzchar(trimws(lines))]
  d <- data.table::fread(text = paste(lines, collapse = "\n"), showProgress = FALSE,
                         na.strings = c("", "NA"))
  missing <- setdiff(c("genome", "label"), names(d))
  if (length(missing)) stop("presets file is missing column(s): ",
                            paste(missing, collapse = ", "))
  # `use_profile` is the earlier name of `use_tornado`.
  if (!"use_tornado" %in% names(d) && "use_profile" %in% names(d)) {
    d$use_tornado <- d$use_profile
  }
  for (col in c("sample", "epitope", "bam", "bed", "bigwig", "anchor")) {
    # An all-empty column is read as logical, and file.exists() refuses a
    # logical vector, so every text column is forced to character first.
    d[[col]] <- if (!col %in% names(d)) NA_character_ else as.character(d[[col]])
  }
  d$anchor[is.na(d$anchor)] <- "center"
  bad <- !d$anchor %in% c("center", "start", "scale")
  if (any(bad)) stop("presets: anchor must be center, start or scale, not ",
                     paste(unique(d$anchor[bad]), collapse = ", "))
  for (col in c("use_frip", "use_correlation", "use_tracks", "use_tornado")) {
    if (!col %in% names(d)) d[[col]] <- TRUE
    d[[col]] <- as.logical(d[[col]])
    d[[col]][is.na(d[[col]])] <- FALSE
  }
  # A plain data.frame from here: inside a data.table's `[`, `genome` and
  # `epitope` would resolve to the columns of that name rather than to the
  # arguments the callers pass, and every filter would match every row.
  d <- as.data.frame(d, stringsAsFactors = FALSE)
  if (!is.null(genome)) d <- d[d$genome %in% genome, , drop = FALSE]
  if (!nrow(d)) return(NULL)

  for (col in c("bam", "bed", "bigwig")) {
    have <- !is.na(d[[col]])
    gone <- have
    gone[have] <- !file.exists(d[[col]][have])
    if (any(gone)) {
      if (!quiet) message("reference presets: dropping ", sum(gone), " missing ",
                          col, " path(s): ",
                          paste(basename(d[[col]][gone]), collapse = ", "))
      d[[col]][gone] <- NA_character_
    }
  }
  d
}

#' Each sample's cell type, for matching reference presets.
#'
#' `cell_types` is the setting: NULL (each sample is its own type), one name
#' for every sample (`cell_types: mESCs`), or a map of sample to type. A sample
#' the map leaves out is its own type.
sample_cell_types <- function(samples, cell_types = NULL) {
  types <- stats::setNames(samples, samples)
  if (is.null(cell_types)) return(types)
  if (is.null(names(cell_types)) && length(cell_types) == 1) {
    types[] <- as.character(cell_types)
    return(types)
  }
  mapped <- unlist(cell_types)
  hit <- intersect(names(mapped), samples)
  types[hit] <- as.character(mapped[hit])
  types
}

#' The preset rows that apply to any of `samples`: rows for every sample, and
#' rows whose `sample` names one of them or its cell type.
presets_for_samples <- function(presets, samples, cell_types = sample_cell_types(samples)) {
  if (is.null(presets)) return(NULL)
  d <- presets[is.na(presets$sample) | presets$sample %in% c(samples, cell_types), ,
               drop = FALSE]
  if (!nrow(d)) NULL else d
}

#' The samples one preset row applies to.
preset_row_samples <- function(row_sample, samples, cell_types = sample_cell_types(samples)) {
  if (is.na(row_sample)) return(samples)
  samples[samples == row_sample | cell_types[samples] == row_sample]
}

#' Named path vector for one column of the presets, missing entries dropped.
preset_paths <- function(presets, column, flag = NULL) {
  if (is.null(presets)) return(character())
  d <- presets
  if (!is.null(flag)) d <- d[d[[flag]] == TRUE, ]
  d <- d[!is.na(d[[column]]), ]
  if (!nrow(d)) return(character())
  stats::setNames(d[[column]], d$label)
}

#' BED region sets to draw under the coverage tracks, keyed by label: rows with
#' `use_tracks` and a `bed` but no `bigwig` (a row with a bigWig is drawn as
#' that track instead).
preset_features <- function(presets) {
  if (is.null(presets)) return(character())
  d <- presets[which(presets$use_tracks == TRUE & !is.na(presets$bed) & is.na(presets$bigwig)), ]
  if (!nrow(d)) return(character())
  d <- d[!duplicated(d$bed), ]
  stats::setNames(d$bed, d$label)
}

#' Reference bigWigs keyed by epitope, as `track_table(extra = )` takes them.
preset_tracks <- function(presets, flag) {
  if (is.null(presets)) return(character())
  d <- presets[presets[[flag]] == TRUE & !is.na(presets$bigwig) & !is.na(presets$epitope), ]
  if (!nrow(d)) return(character())
  d <- d[!duplicated(d$bigwig), ]
  stats::setNames(d$bigwig, d$epitope)
}

# ------------------------------------------------------------- container ----

#' Run a tool from the pipeline's container.
#'
#' deepTools and samtools are not part of the R environment; the pipeline image
#' carries both, at the versions that made the data. The image comes from
#' `container_image` in the settings or, failing that, from the run's own
#' params.json. Inside that image already -- the pipeline's own render step --
#' the tools are on PATH and are run directly.
container_exec <- function(settings, run, args, stdout = TRUE) {
  if (in_container()) {
    out <- system2(args[1], args[-1], stdout = stdout,
                   stderr = if (isTRUE(stdout)) FALSE else "")
    status <- attr(out, "status") %||% 0
    if (status != 0) stop("command failed (", status, "): ", paste(args, collapse = " "))
    return(out)
  }
  image <- settings$container_image %||% ""
  if (!nzchar(image)) image <- run$params$params$container_image %||% ""
  if (!nzchar(image) || !file.exists(image)) {
    stop("no container image: set container_image in the settings")
  }
  binds <- unique(c(unlist(settings$container_binds), container_bind_roots(args)))
  binds <- unlist(lapply(binds, function(b) c("-B", b)))
  out <- system2("apptainer", c("exec", binds, image, args),
                 stdout = stdout, stderr = if (isTRUE(stdout)) FALSE else "")
  status <- attr(out, "status") %||% 0
  if (status != 0) stop("container command failed (", status, "): ",
                        paste(args, collapse = " "))
  out
}

#' The top-level directories a container command reaches: those of every
#' absolute path among its arguments, before and after resolving symlinks,
#' and of the working directory. System directories come from the image.
container_bind_roots <- function(args) {
  paths <- grep("^/", unlist(strsplit(as.character(args), "[=,:]")), value = TRUE)
  resolved <- normalizePath(dirname(paths), mustWork = FALSE)
  roots <- unique(sub("^(/[^/]+).*$", "\\1", c(paths, resolved, getwd())))
  setdiff(roots, c("/", "/bin", "/sbin", "/lib", "/lib64", "/usr", "/etc", "/opt",
                   "/proc", "/sys", "/dev", "/var", "/run"))
}

#' TRUE when this R runs inside an Apptainer/Singularity container.
in_container <- function() {
  nzchar(Sys.getenv("APPTAINER_CONTAINER")) || nzchar(Sys.getenv("SINGULARITY_CONTAINER"))
}

# report_cache_dir() and cache_key() are in R/08-cache.R.

# ---------------------------------------------------------------- peaks -----

#' Load a BED as GRanges, merged, on the contigs the data uses.
#'
#' Contig names are stored bare (no `chr`), which is the form everything here
#' compares in; `match_contigs()` puts a query back into whatever naming a
#' particular bigWig uses.
load_peaks <- function(path, keep_chroms = NULL) {
  d <- read_bed(path)
  if (!nrow(d)) return(GenomicRanges::GRanges())
  gr <- GenomicRanges::GRanges(bare_chrom(as.character(d[[1]])),
                               IRanges::IRanges(as.integer(d[[2]]) + 1L, as.integer(d[[3]])))
  if (!is.null(keep_chroms)) {
    gr <- gr[as.character(GenomicRanges::seqnames(gr)) %in% bare_chrom(keep_chroms)]
  }
  if (!length(gr)) return(gr)
  GenomeInfoDb::seqlevels(gr) <- GenomeInfoDb::seqlevelsInUse(gr)
  GenomicRanges::reduce(gr)
}

#' Fraction of the genome a peak set covers.
#'
#' The baseline a FRiP has to beat: a peak set covering 30% of the genome gets
#' a FRiP of 0.3 from random reads, and a FRiP quoted without it says nothing.
#' The denominator is the whole genome, as the FRiP's is every fragment: a set
#' on a few chromosomes (a capture panel) is not measured against those alone.
expected_frip <- function(peaks, chrom_sizes) {
  denom <- sum(as.numeric(chrom_sizes), na.rm = TRUE)
  if (!denom) return(NA_real_)
  sum(as.numeric(BiocGenerics::width(peaks))) / denom
}

# ----------------------------------------------------------- FRiP, cells ----

#' Every cell's fragments and fragments in peaks, per peak set: what a FRiP
#' is computed from, for all cells, so the cell call can be applied after.
#' Every peak set is evaluated in one pass over the data: a tabix query per
#' peak costs far more than reading the file once.
interval_peak_counts <- function(d, peak_sets) {
  gr <- GenomicRanges::GRanges(bare_chrom(d$chrom), IRanges::IRanges(d$start + 1L, d$end))
  totals <- d[, list(fragments = .N), by = "cell"]
  lapply(peak_sets, function(peaks) {
    hit <- IRanges::overlapsAny(gr, peaks)
    inside <- d[hit, list(in_peaks = .N), by = "cell"]
    res <- merge(totals, inside, by = "cell", all.x = TRUE)
    res$in_peaks[is.na(res$in_peaks)] <- 0L
    res
  })
}

#' FRiP per cell from the counts, for the given cells with enough fragments.
frip_from_counts <- function(counts, peak_set, cells = NULL, min_fragments = 10) {
  if (is.null(counts)) return(NULL)
  res <- if (is.null(cells)) data.table::copy(counts) else counts[counts$cell %in% cells, ]
  res <- res[res$fragments >= min_fragments, ]
  if (!nrow(res)) return(NULL)
  res$frip <- res$in_peaks / res$fragments
  res$peak_set <- peak_set
  res
}

#' A fragment file's peak counts for every peak set, cached per input file and peak BED.
#'
#' Peaks are not limited to the run's contigs: a fragment cannot overlap a
#' peak on a contig it is not on, so the counts are the same either way --
#' which lets the pipeline's REPORT_PREP tasks compute them from the file
#' alone, while the run is still going.
peak_counts_cached <- function(settings, path, beds) {
  dir <- report_cache_dir(settings, "frip", "cells")
  out <- lapply(beds, function(bed) file.path(dir, paste0(cache_key(c(path, bed)), ".rds")))
  missing <- !vapply(out, file.exists, logical(1))
  if (any(missing)) {
    d <- read_fragment_intervals(path)
    peaks <- lapply(beds[missing], load_peaks)
    counts <- if (nrow(d)) interval_peak_counts(d, peaks) else
      lapply(peaks, function(p) data.table::data.table(cell = character(), fragments = integer(),
                                                       in_peaks = integer()))
    for (i in seq_along(counts)) {
      target <- out[missing][[i]]
      saveRDS(counts[[i]], paste0(target, ".tmp"))
      file.rename(paste0(target, ".tmp"), target)
    }
  }
  lapply(out, readRDS)
}

#' The intervals of a fragment file: one per fragment, so a molecule counts
#' once however many mates it had.
read_fragment_intervals <- function(path) {
  data.table::fread(cmd = paste("gzip -dc", shQuote(path)), sep = "\t", header = FALSE,
                    showProgress = FALSE,
                    col.names = c("chrom", "start", "end", "cell", "count"))[, 1:4]
}

#' Whether a fragment file holds any fragment.
fragment_file_has_data <- function(path) {
  con <- gzfile(path, "r"); on.exit(close(con))
  length(readLines(con, n = 1, warn = FALSE)) > 0
}

#' Per-cell FRiP across every sample and epitope, against every peak set.
#'
#' Reads the fragment files.
collect_frip <- function(settings, run, genome, peak_beds, called, experiment,
                         ligation = "all", top_n = NULL, min_fragments = 10) {
  if (!length(peak_beds)) return(NULL)
  frags <- parse_output_name(run_files(run, "fragments", genome = genome))
  meta <- frags[frags$ligation %in% ligation, , drop = FALSE]
  if (!nrow(meta)) return(NULL)
  stem <- function(m) paste(m$sample, m$epitope, m$ligation, sep = "__")
  frag_path <- stats::setNames(frags$path, stem(frags))

  keep <- top_cells(called, n = top_n)
  cells_by_sample <- split(cell_key_to_cb(keep$cell, experiment), keep$sample)

  rows <- lapply(seq_len(nrow(meta)), function(i) {
    cells <- cells_by_sample[[meta$sample[i]]]
    if (is.null(cells)) return(NULL)
    fp <- frag_path[stem(meta[i, ])]
    if (is.na(fp) || !fragment_file_has_data(fp)) return(NULL)
    counts <- peak_counts_cached(settings, fp, peak_beds)
    res <- data.table::rbindlist(lapply(names(peak_beds), function(name)
      frip_from_counts(counts[[name]], name, cells = cells, min_fragments = min_fragments)))
    if (is.null(res) || !nrow(res)) return(NULL)
    res$sample <- meta$sample[i]
    res$epitope <- meta$epitope[i]
    res$ligation <- meta$ligation[i]
    res
  })
  rows <- Filter(Negate(is.null), rows)
  if (!length(rows)) return(NULL)
  data.table::rbindlist(rows)
}

#' Read-based FRiP of a reference BAM against one peak set.
#'
#' Primary, mapped reads overlapping a peak over all mapped reads -- the bulk
#' FRiP a published dataset is quoted with. Counted with samtools from the
#' pipeline container, and cached, since a reference BAM is gigabytes and the
#' answer does not change between renders.
reference_frip <- function(settings, run, bam, bed) {
  cache <- file.path(report_cache_dir(settings, "frip", "reads"),
                     paste0(cache_key(c(bam, bed)), ".rds"))
  if (file.exists(cache)) return(readRDS(cache))
  # Every peak of the BED: contigs the BAM lacks drop out below, so limiting
  # them to the run's first makes no difference.
  peaks <- load_peaks(bed)

  header <- container_exec(settings, run, c("samtools", "view", "-H", bam))
  contigs <- sub("^@SQ\tSN:([^\t]+).*", "\\1", grep("^@SQ", header, value = TRUE))
  lookup <- stats::setNames(contigs, bare_chrom(contigs))
  chrom <- lookup[as.character(GenomicRanges::seqnames(peaks))]
  keep <- !is.na(chrom)
  if (!any(keep)) return(NA_real_)
  bed <- tempfile(fileext = ".bed"); on.exit(unlink(bed))
  data.table::fwrite(data.table::data.table(
    chrom[keep], GenomicRanges::start(peaks)[keep] - 1L, GenomicRanges::end(peaks)[keep]),
    bed, sep = "\t", col.names = FALSE)

  threads <- as.character(settings$threads %||% 4)
  inside <- as.numeric(container_exec(settings, run, c(
    "samtools", "view", "-c", "-F", "0x904", "-@", threads, "-L", bed, bam)))
  stats <- container_exec(settings, run, c("samtools", "idxstats", bam))
  total <- sum(as.numeric(vapply(strsplit(stats, "\t"), `[`, "", 3)))
  frip <- if (total > 0) inside / total else NA_real_
  saveRDS(frip, paste0(cache, ".tmp"))
  file.rename(paste0(cache, ".tmp"), cache)
  frip
}

#' Bulk FRiP: one read-based value per split BAM and peak set.
#'
#' A bulk library has no cells, so each sample and epitope has one FRiP: its
#' split BAM's reads in peaks over all its reads, counted exactly as the
#' published references are (`reference_frip`), so the two compare directly.
#' Cached per BAM and peak set.
bulk_frip <- function(settings, run, genome, peak_beds, ligation = "all", samples = NULL) {
  bams <- parse_output_name(run_files(run, "split_bam", genome = genome))
  bams <- bams[bams$ligation %in% ligation, , drop = FALSE]
  if (!is.null(samples)) bams <- bams[bams$sample %in% samples, , drop = FALSE]
  if (!nrow(bams) || !length(peak_beds)) return(NULL)
  jobs <- expand.grid(b = seq_len(nrow(bams)), p = seq_along(peak_beds))
  one <- settings; one$threads <- 1
  values <- parallel::mclapply(seq_len(nrow(jobs)), function(k)
    tryCatch(reference_frip(one, run, bams$path[jobs$b[k]], peak_beds[[jobs$p[k]]]),
             error = function(e) NA_real_),
    mc.cores = max(1L, as.integer(settings$threads %||% 4)))
  data.table::data.table(sample = bams$sample[jobs$b], epitope = bams$epitope[jobs$b],
                         ligation = bams$ligation[jobs$b],
                         peak_set = names(peak_beds)[jobs$p], frip = unlist(values))
}

#' FRiP per sample and epitope against one peak set, with its enrichment.
#'
#' Top: per-cell FRiP, one violin per sample within each epitope, with the
#' median's value above it. Bottom: the median's log2 enrichment over the
#' fraction of the genome the peak set covers -- the FRiP that randomly placed
#' fragments would reach -- so peak sets of very different sizes can be read
#' on one scale. Dashed lines mark that expectation and the published
#' reference's own FRiP.
#'
#' `nrow` wraps the epitope panels onto further rows, as for the per-epitope
#' violins (`epitope_facet_layout`); with four or more samples to a panel,
#' every other sample's number drops a line so neighbours do not touch.
plot_frip <- function(frip_table, peaks_name, expected = NULL, reference = NULL,
                      title = NULL, nrow = 1) {
  # Neither argument is named after a column of the table. data.table evaluates
  # the `i` expression inside the table's own frame, so an argument called
  # `frip` or `peak_set` would resolve to the column instead and either error
  # or silently match every row.
  d <- frip_table[frip_table[["peak_set"]] == peaks_name & is.finite(frip_table[["frip"]]), ]
  if (!nrow(d)) return(NULL)
  med <- d[, list(frip = stats::median(frip)), by = c("sample", "epitope")]
  stagger <- data.table::uniqueN(med$sample) >= 4
  med$lane <- if (stagger) (match(med$sample, sort_samples(med$sample)) + 1L) %% 2L else 0L
  dodge <- ggplot2::position_dodge(width = 0.85)
  # Bulk: one value per sample and epitope, so a bar rather than a violin.
  bulk <- nrow(med) == nrow(d)

  lines <- data.frame(what = character(), value = numeric())
  if (!is.null(expected) && is.finite(expected)) {
    lines <- rbind(lines, data.frame(what = "expected (peak coverage)", value = expected))
  }
  if (!is.null(reference) && is.finite(reference)) {
    lines <- rbind(lines, data.frame(what = "published reference", value = reference))
  }
  line_colours <- c(`expected (peak coverage)` = "#B2182B",
                    `published reference` = ACCENT_COLOUR)

  top <- ggplot2::ggplot(d, ggplot2::aes(x = .data$sample, y = .data$frip,
                                         fill = .data$epitope)) +
    (if (bulk) ggplot2::geom_col(width = 0.75) else list(
      ggplot2::geom_violin(colour = NA, scale = "width", position = dodge),
      ggplot2::geom_point(data = med, size = 1, shape = 21, fill = "white",
                          colour = "black", position = dodge))) +
    # The median's value, in the margin above its own violin, as everywhere
    # else a violin carries a marked point.
    ggplot2::geom_text(
      data = med, ggplot2::aes(y = Inf, label = scales::percent(.data$frip, accuracy = 0.1),
                               vjust = 1.4 + 1.2 * .data$lane),
      position = dodge, size = theme_spec()$base_size / .pt * 0.8,
      colour = "black") +
    ggplot2::facet_wrap(~ epitope, nrow = nrow, scales = if (bulk) "free_x" else "fixed",
                        labeller = ggplot2::as_labeller(function(x)
                          ifelse(nchar(x) > 9, sub("-", "-\n", x, fixed = TRUE), x))) +
    scale_fill_epitope(unique(d$epitope), guide = "none") +
    # Up to the highest value drawn, not to 100%: FRiP is rarely above a third,
    # and a full axis leaves the bars a sliver at the bottom.
    ggplot2::scale_y_continuous(
      limits = c(0, min(1, 1.15 * max(c(d$frip, lines$value), 0.05, na.rm = TRUE))),
      # Padded, as is the panel below: the peak sets are tabs of one another,
      # and "10%" against "2.5%" would move the panels between them.
      # One decimal always: padding evens out digits but not glyphs, and a tab
      # whose range needs "7.5%" would otherwise sit wider than one with "5%".
      labels = pad_labels(scales::label_percent(accuracy = 0.1), width = 6),
      expand = ggplot2::expansion(mult = c(0.02, if (stagger) 0.20 else 0.12))) +
    ggplot2::labs(title = title %||% paste0("FRiP: ", peaks_name), x = NULL,
                  y = if (bulk) "reads in peaks" else "fragments in peaks, per cell") +
    mabid_theme() +
    # Plain and a size down: a facet is one or two bars wide, and a target such
    # as H3K27me3-2nd would otherwise run past its strip.
    ggplot2::theme(axis.text.x = ggplot2::element_blank(),
                   axis.ticks.x = ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(size = theme_spec()$base_size * 0.85,
                                                      face = "plain"))

  enrichment <- function(x) log2(x / expected)
  have_expected <- !is.null(expected) && is.finite(expected) && expected > 0
  if (nrow(lines)) {
    top <- top +
      ggplot2::geom_hline(data = lines,
                          ggplot2::aes(yintercept = .data$value, colour = .data$what),
                          linewidth = 0.3, linetype = 2) +
      ggplot2::scale_colour_manual(values = line_colours, name = NULL)
  }
  if (!have_expected) return(top + rotate_x(90))

  med$enrichment <- enrichment(med$frip)
  bottom <- ggplot2::ggplot(med, ggplot2::aes(x = .data$sample, y = .data$enrichment,
                                              fill = .data$epitope)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = 0.25) +
    ggplot2::geom_col(width = 0.75) +
    # Staggered as above: a second line away from the bar end for every other
    # sample, outward from zero.
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", .data$enrichment),
                                    vjust = ifelse(.data$enrichment >= 0,
                                                   -0.4 - 1.2 * .data$lane,
                                                   1.3 + 1.2 * .data$lane)),
                       size = theme_spec()$base_size / .pt * 0.8, colour = "black") +
    ggplot2::facet_wrap(~ epitope, nrow = nrow, scales = if (bulk) "free_x" else "fixed") +
    scale_fill_epitope(unique(d$epitope), guide = "none") +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = if (stagger) 0.25 else 0.15),
                                labels = pad_labels(scales::label_number(accuracy = 0.1))) +
    ggplot2::labs(x = NULL, y = if (bulk) "log2 FRiP / expected" else "log2 median FRiP / expected",
                  caption = pad_caption(lines = 3, wrap_text(paste0(
                    "Expected: the fraction of the genome the peak set covers (",
                    scales::percent(expected, accuracy = 0.1), ")",
                    if (!is.null(reference) && is.finite(reference))
                      paste0("; the published reference reaches ",
                             scales::percent(reference, accuracy = 0.1),
                             " (log2 enrichment ", sprintf("%.2f", enrichment(reference)), ")")
                    else "",
                    if (bulk) ". Each bar is one sample's split BAM, counted as the reference is."
                    else ". Cells: the strongest per sample, as for the matrices.")))) +
    mabid_theme() + rotate_x(90) +
    ggplot2::theme(strip.text = ggplot2::element_blank())
  if (!is.null(reference) && is.finite(reference)) {
    bottom <- bottom + ggplot2::geom_hline(yintercept = enrichment(reference),
                                           colour = ACCENT_COLOUR, linewidth = 0.3,
                                           linetype = 2)
  }
  # The legend below the figure rather than beside it: a peak set with a
  # published reference has two entries and one without has one, and a
  # legend at the side changes the panel width with them.
  top / bottom + patchwork::plot_layout(heights = c(3, 2), guides = "collect") &
    ggplot2::theme(legend.position = "bottom")
}

# ----------------------------------------------------------- correlation ----

#' Binned signal matrix across a set of bigWigs.
#'
#' Every track is read onto one bin grid, which is what makes them comparable.
#' Contig names are matched with the `chr` prefix removed, so a UCSC-named
#' reference track and an Ensembl-named sample track land on the same bins
#' without the caller converting either. Capping the top 0.1% stops a handful
#' of pile-up bins from setting a Pearson correlation on their own.
#'
#' Work is done one contig at a time: a whole-genome import of a dozen tracks
#' at once is the only part of these reports that can run a machine out of
#' memory.
bigwig_matrix <- function(files, chrom_sizes, bin_size = 1e4, chroms = NULL,
                          cap = 0.999, settings = NULL) {
  sizes <- stats::setNames(as.numeric(chrom_sizes), bare_chrom(names(chrom_sizes)))
  if (!is.null(chroms)) sizes <- sizes[intersect(bare_chrom(chroms), names(sizes))]
  sizes <- sizes[!is.na(sizes) & sizes > bin_size]
  if (!length(sizes)) stop("no contigs left to bin")

  n_bins <- vapply(sizes, function(x) as.integer(ceiling(x / bin_size)), integer(1))
  offset <- c(0, cumsum(utils::head(n_bins, -1)))
  names(offset) <- names(n_bins)
  total_bins <- sum(n_bins)

  mat <- matrix(0, nrow = total_bins, ncol = length(files),
                dimnames = list(NULL, names(files)))

  for (j in seq_along(files)) {
    path <- files[[j]]
    available <- try(names(rtracklayer::seqinfo(rtracklayer::BigWigFile(path))),
                     silent = TRUE)
    if (inherits(available, "try-error")) next
    lookup <- stats::setNames(available, bare_chrom(available))

    for (chrom in names(sizes)) {
      # [[ on a named vector errors on a missing name rather than giving NULL,
      # and a reference track need not cover every contig of the run.
      if (!chrom %in% names(lookup)) next
      v <- bigwig_chrom_bins_cached(settings, path, lookup[[chrom]], sizes[[chrom]], bin_size)
      if (!is.null(v)) mat[offset[[chrom]] + seq_along(v), j] <- v
    }

    if (!is.null(cap) && cap < 1) {
      limit <- stats::quantile(mat[, j], cap, na.rm = TRUE)
      if (is.finite(limit) && limit > 0) mat[, j] <- pmin(mat[, j], limit)
    }
  }

  # Bins with no signal in any track carry no information and pull every
  # correlation towards 1.
  mat[rowSums(mat, na.rm = TRUE) > 0, , drop = FALSE]
}


#' One contig of a bigWig as the mean signal per `bin_size` bin (0 where it
#' has none): one column block of `bigwig_matrix`.
bigwig_chrom_bins <- function(path, actual, size, bin_size) {
  starts <- seq(1, size, by = bin_size)
  out <- numeric(length(starts))
  target <- GenomicRanges::GRanges(
    actual, IRanges::IRanges(starts, pmin(starts + bin_size - 1, size)))
  gr <- try(rtracklayer::import.bw(path, which = target), silent = TRUE)
  if (inherits(gr, "try-error") || !length(gr)) return(out)
  hits <- IRanges::findOverlaps(target, gr, ignore.strand = TRUE)
  if (!length(hits)) return(out)
  w <- BiocGenerics::width(IRanges::pintersect(
    target[S4Vectors::queryHits(hits)], gr[S4Vectors::subjectHits(hits)]))
  num <- tapply(gr$score[S4Vectors::subjectHits(hits)] * w,
                S4Vectors::queryHits(hits), sum)
  den <- tapply(w, S4Vectors::queryHits(hits), sum)
  out[as.integer(names(num))] <- num / den
  out
}

#' `bigwig_chrom_bins`, cached per bigWig, contig and bin size: what the
#' REPORT_PREP tasks compute for every bigWig of the run while it is going.
#' Without settings (no cache to use) it is computed.
bigwig_chrom_bins_cached <- function(settings, path, actual, size, bin_size) {
  if (is.null(settings)) return(bigwig_chrom_bins(path, actual, size, bin_size))
  cached(settings, "bins", files = path,
         values = list(bare_chrom(actual), as.numeric(size), as.numeric(bin_size)),
         bigwig_chrom_bins(path, actual, size, bin_size))
}

#' Correlation heatmap across tracks, labels coloured by epitope.
#'
#' Every part has a fixed size -- the square body, the label strips, the
#' dendrogram -- so cells are square and the figure has the same layout in
#' every ligation tab, however long the labels or how many tracks a view has.
plot_correlation <- function(mat, method = "pearson", title = NULL, epitope_of = NULL,
                             body_cm = 11, label_cm = 5.5) {
  cm <- stats::cor(mat, use = "pairwise.complete.obs", method = method)
  fs <- theme_spec()$base_size

  label_colour <- function(labels) {
    if (is.null(epitope_of)) return(rep("black", length(labels)))
    cols <- epitope_colours(unique(stats::na.omit(epitope_of)))
    out <- unname(cols[epitope_of[labels]])
    out[is.na(out)] <- "black"
    out
  }

  limits <- range(cm, na.rm = TRUE)
  col_fun <- if (limits[1] < 0) {
    circlize::colorRamp2(c(limits[1], 0, limits[2]), DIVERGING_RAMP)
  } else {
    circlize::colorRamp2(c(limits[1], mean(limits), limits[2]), DIVERGING_RAMP)
  }
  label_gp <- function(x) grid::gpar(fontsize = fs - 2, col = label_colour(x))

  ComplexHeatmap::Heatmap(
    cm, name = "r", col = col_fun, border = "black",
    width = grid::unit(body_cm, "cm"), height = grid::unit(body_cm, "cm"),
    show_row_names = FALSE, show_column_names = FALSE,
    right_annotation = ComplexHeatmap::rowAnnotation(
      label = ComplexHeatmap::anno_text(rownames(cm), gp = label_gp(rownames(cm)),
                                        width = grid::unit(label_cm, "cm"))),
    bottom_annotation = ComplexHeatmap::HeatmapAnnotation(
      label = ComplexHeatmap::anno_text(colnames(cm), gp = label_gp(colnames(cm)), rot = 90,
                                        just = "right", location = grid::unit(1, "npc"),
                                        height = grid::unit(label_cm, "cm"))),
    show_column_dend = FALSE,
    row_dend_width = grid::unit(1.2, "cm"),
    column_title = title,
    column_title_gp = grid::gpar(fontsize = fs + 1),
    heatmap_legend_param = list(title_gp = grid::gpar(fontsize = fs - 1),
                                labels_gp = grid::gpar(fontsize = fs - 2),
                                legend_height = grid::unit(3, "cm")))
}

#' Correlation of every sample track against each reference track.
#'
#' One panel per reference, bars sorted by correlation within the panel, so
#' the matching epitope should come out on the left of its own reference.
plot_correlation_to_references <- function(mat, references, epitope_of = NULL) {
  cm <- stats::cor(mat, use = "pairwise.complete.obs")
  references <- intersect(references, colnames(cm))
  tracks <- setdiff(colnames(cm), references)
  if (!length(references) || !length(tracks)) return(NULL)
  d <- do.call(rbind, lapply(references, function(ref) {
    data.frame(reference = ref, track = tracks, r = cm[tracks, ref])
  }))
  d$epitope <- if (is.null(epitope_of)) NA_character_ else unname(epitope_of[d$track])
  # Order within each panel: a per-panel key, printed back as the track name.
  d <- d[order(d$reference, -d$r), ]
  d$key <- factor(paste(d$track, d$reference, sep = "\r"),
                  levels = unique(paste(d$track, d$reference, sep = "\r")))

  ggplot2::ggplot(d, ggplot2::aes(x = .data$key, y = .data$r, fill = .data$epitope)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = 0.25) +
    ggplot2::geom_col(width = 0.75) +
    ggplot2::facet_wrap(~ reference, scales = "free_x", ncol = 2) +
    ggplot2::scale_x_discrete(labels = function(x) sub("\r.*$", "", x)) +
    scale_fill_epitope(unique(stats::na.omit(d$epitope)), name = NULL) +
    ggplot2::scale_y_continuous(limits = c(min(0, d$r), 1),
                                expand = ggplot2::expansion(mult = c(0.02, 0.05))) +
    ggplot2::labs(title = "Correlation to each reference track", x = NULL,
                  y = "Pearson r") +
    # Fixed panels: a view whose labels are longer gets a taller figure, not
    # shorter bars, so the tabs read the same.
    ggh4x::force_panelsizes(rows = grid::unit(3.5, "cm"), cols = grid::unit(8, "cm")) +
    mabid_theme() + rotate_x(90)
}

#' Figure height, in inches, for `n_references` correlation panels two abreast.
correlation_to_references_height <- function(n_references) 1 + 3.4 * ceiling(n_references / 2)

# ---------------------------------------------------------------- contigs ---

#' Rename a GRanges' contigs to whatever the bigWig calls them, dropping any
#' it does not have.
#'
#' Pipeline references are Ensembl-styled and most public annotation is UCSC,
#' so this is the difference between a profile and an empty plot. Renaming has
#' to go through `pruning.mode` first: `seqlevels<-` needs a replacement of the
#' same length as the current levels, and subsetting a GRanges does not drop
#' the levels it no longer uses.
match_contigs <- function(gr, bw_path) {
  available <- try(names(rtracklayer::seqinfo(rtracklayer::BigWigFile(bw_path))),
                   silent = TRUE)
  if (inherits(available, "try-error")) return(NULL)
  lv <- GenomeInfoDb::seqlevels(gr)
  mapped <- available[match(bare_chrom(lv), bare_chrom(available))]
  keep <- lv[!is.na(mapped)]
  if (!length(keep)) return(NULL)
  GenomeInfoDb::seqlevels(gr, pruning.mode = "coarse") <- keep
  GenomeInfoDb::seqlevels(gr) <- unname(
    available[match(bare_chrom(GenomeInfoDb::seqlevels(gr)), bare_chrom(available))])
  gr
}
