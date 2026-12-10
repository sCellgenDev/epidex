# Single-cell signal over a region.
#
# Built from the published fragment files rather than from per-epitope BAMs:
# they are already split by sample, epitope and ligation view, carry the cell
# barcode in column 4, and are tabix-indexed, so a region query costs a seek
# instead of a scan of a 20 GB BAM.

#' Fragments overlapping a region, for one fragment file.
#'
#' @param cells optional character vector of cell barcodes (the `CB` form) to
#'   keep. Filtering here rather than after binning keeps the memory flat on a
#'   whole-chromosome query.
read_fragments_region <- function(path, region, cells = NULL) {
  settings <- report_cache_settings()
  if (is.null(settings)) return(read_fragments_region_uncached(path, region, cells))
  cached(settings, "cell-matrix-region", files = path,
         values = list(region$chrom, region$start, region$end, sort(unique(cells))),
         read_fragments_region_uncached(path, region, cells))
}

#' The index beside a fragment file.
#'
#' `.csi` since epidex 0.3.1 (the default `fragment_index`; TBI cannot hold
#' positions past 2^29, which axolotl chromosomes have), `.tbi` for earlier
#' results or `fragment_index = 'tbi'`. Rsamtools looks for `.tbi` unless told.
fragment_index <- function(path) {
  for (ext in c("csi", "tbi")) {
    index <- paste0(path, ".", ext)
    if (file.exists(index)) return(index)
  }
  stop("no index (.csi or .tbi) beside ", path, call. = FALSE)
}

read_fragments_region_uncached <- function(path, region, cells = NULL) {
  tbx <- Rsamtools::TabixFile(path, index = fragment_index(path))
  contigs <- Rsamtools::seqnamesTabix(tbx)
  chrom <- region$chrom
  if (!chrom %in% contigs) {
    alt <- c(bare_chrom(chrom), paste0("chr", bare_chrom(chrom)))
    chrom <- alt[alt %in% contigs][1]
    if (is.na(chrom)) return(data.table::data.table(start = integer(), cell = character()))
  }
  query <- GenomicRanges::GRanges(chrom, IRanges::IRanges(region$start, region$end))
  lines <- unlist(Rsamtools::scanTabix(tbx, param = query), use.names = FALSE)
  if (!length(lines)) return(data.table::data.table(start = integer(), cell = character()))

  d <- data.table::fread(text = paste(lines, collapse = "\n"), sep = "\t",
                         header = FALSE, showProgress = FALSE,
                         col.names = c("chrom", "start", "end", "cell", "count"))
  if (!is.null(cells)) d <- d[d$cell %in% cells, ]
  d
}

#' Rank cells within each sample and keep the strongest.
#'
#' The panel exists to show whether signal is structured across cells, and a
#' cell with three fragments contributes noise, not structure. `n = NULL` keeps
#' every called cell.
top_cells <- function(called, n = 200) {
  d <- data.table::as.data.table(called$cells)
  d <- d[d$is_cell == TRUE, ]
  if (!is.null(n)) {
    d <- d[order(d$sample, -d$unique_reads), ]
    d <- d[, utils::head(.SD, n), by = "sample"]
  }
  d
}

#' Convert the readstats cell key back to the `CB` form used in the fragment
#' files and the BAM, which is `<experiment>|<sample>|<cell barcode>`, the
#' barcode `196294339` (Round 1, 2, 3).
#' `experiment` is one name, or a vector named by sample for a combined run.
#' A combined run that renamed its samples (combine_runs.py, runs sharing
#' sample names) maps each to `<experiment>|<original sample>` instead, and
#' that prefix replaces the renamed sample in the key.
cell_key_to_cb <- function(cell, experiment) {
  if (is.null(names(experiment))) return(paste(experiment, cell, sep = TAG_SEP))
  prefix <- unname(experiment[sub("\\|.*$", "", cell)])
  renamed <- grepl(TAG_SEP, prefix, fixed = TRUE)
  ifelse(renamed, paste(prefix, sub("^[^|]*\\|", "", cell), sep = TAG_SEP),
         paste(prefix, cell, sep = TAG_SEP))
}

#' Bin fragments into a cells x bins matrix.
#'
#' @param d fragments of one file in the region (read_fragments_region()), or
#'   a path to read them from.
#' @param binary collapse counts to presence. At the bin sizes these panels
#'   use, a single cell contributes at most a handful of fragments per bin, so
#'   the count carries almost no information and the few high bins dominate the
#'   colour scale.
fragment_matrix <- function(d, region, cells, bin_size, binary = TRUE) {
  if (is.character(d)) d <- read_fragments_region(d, region, cells = cells)
  if (!nrow(d)) return(NULL)

  edges <- seq(region$start, region$end + bin_size, by = bin_size)
  n_bins <- length(edges) - 1L
  d$bin <- findInterval(d$start, edges, rightmost.closed = TRUE)
  d <- d[d$bin >= 1 & d$bin <= n_bins, ]
  if (!nrow(d)) return(NULL)

  present_cells <- intersect(cells, unique(d$cell))
  m <- matrix(0, nrow = length(present_cells), ncol = n_bins,
              dimnames = list(present_cells, NULL))
  idx <- cbind(match(d$cell, present_cells), d$bin)
  tab <- table(idx[, 1], idx[, 2])
  m[cbind(as.integer(rownames(tab))[row(tab)], as.integer(colnames(tab))[col(tab)])] <-
    as.vector(tab)
  if (binary) m[m > 0] <- 1

  # Order cells by how much of the region they cover, so the structure in the
  # block is visible rather than scattered.
  m[order(rowSums(m), decreasing = TRUE), , drop = FALSE]
}

#' Bin size for a cell matrix, from how deep the drawn cells are.
#'
#' A presence matrix saturates when a typical cell has a fragment in most
#' bins: a deep library on 600 fixed bins turned every row solid. The bins are
#' therefore sized so that the median drawn cell has `per_bin` fragments per
#' bin on average (0.15: about one bin in seven present, 1 - exp(-0.15)),
#' between `min_bins` (the old fixed resolution, for shallow libraries) and
#' `max_bins` (about what the figure can resolve), rounded to one significant
#' figure.
#'
#' @param counts fragments in the region per drawn cell.
#' @return list(bin_size, bins, per_bin = the median cell's fragments per bin
#'   at that size, median = the median cell's fragments in the region).
adaptive_bin_size <- function(counts, width, per_bin = 0.15, min_bins = 600, max_bins = 3000) {
  med <- if (length(counts)) stats::median(counts) else 0
  bins <- min(max_bins, max(min_bins, ceiling(med / per_bin)))
  bin_size <- max(1000, signif(width / bins, 1))
  list(bin_size = bin_size, bins = ceiling(width / bin_size),
       per_bin = med / ceiling(width / bin_size), median = med)
}

#' Stacked per-sample single-cell heatmap over one region.
#'
#' One block per sample, all blocks on the same per-row thickness so a block's
#' height is proportional to its cell count and two samples can be compared by
#' eye. ComplexHeatmap is used rather than ggplot because vertical
#' concatenation with independent row counts and shared rasterisation is what
#' it is for.
#'
#' @param files named character vector: names become block labels.
#' @param width_cm the block width. NULL, the default, lets ComplexHeatmap
#'   expand the blocks to fill the figure, which is what a genomic axis wants:
#'   the wider it is, the more of the region it resolves.
#' Figure height, in inches, that a `plot_cell_matrix` figure needs.
#'
#' The blocks have a fixed physical row height, so the figure has to follow
#' them: a fixed fig.height left most of the page empty for three samples of
#' 200 cells, and would crowd a run with many more. Computed from the cells to
#' be drawn, before any file is read, with the same row-height rule as the
#' plot; the constants are the title (two lines plus its 12 mm padding), the
#' 2 mm gaps between blocks and the coordinate axis underneath.
cell_matrix_height_in <- function(cells_by_sample, row_cm = 0.012, max_block_cm = 8) {
  n <- lengths(cells_by_sample)
  n <- n[n > 0]
  if (!length(n)) return(2)
  unit_row <- min(row_cm, max_block_cm / max(n))
  body_cm <- sum(pmax(0.3, n * unit_row)) + 0.2 * (length(n) - 1)
  max(2, (body_cm + 2.6 + 1.4) / 2.54)
}

plot_cell_matrix <- function(files, region, cells_by_sample, bin_size = NULL,
                             binary = TRUE, title = NULL, max_block_cm = 8,
                             row_cm = 0.012, width_cm = NULL) {
  # ComplexHeatmap's raster and package hints are not report content.
  # ht_opt is a settings function, not a list, so it is set by calling it.
  ComplexHeatmap::ht_opt(message = FALSE)

  # Every block is read before any is binned: the bin size follows from how
  # deep the drawn cells are in this region (adaptive_bin_size()), unless the
  # settings fix it.
  reads <- lapply(stats::setNames(names(files), names(files)), function(label) {
    cells <- cells_by_sample[[label]]
    if (is.null(cells) || !length(cells)) return(NULL)
    read_fragments_region(files[[label]], region, cells = cells)
  })
  counts <- unlist(lapply(reads, function(d)
    if (is.null(d) || !nrow(d)) NULL else as.numeric(table(d$cell))), use.names = FALSE)
  binning <- if (is.null(bin_size)) adaptive_bin_size(counts, region$width) else
    list(bin_size = bin_size, bins = ceiling(region$width / bin_size),
         per_bin = stats::median(counts) / ceiling(region$width / bin_size),
         median = stats::median(counts))
  bin_size <- binning$bin_size

  blocks <- lapply(names(files), function(label) {
    d <- reads[[label]]
    if (is.null(d)) return(NULL)
    m <- fragment_matrix(d, region, cells_by_sample[[label]], bin_size, binary = binary)
    if (is.null(m) || !nrow(m)) return(NULL)
    list(label = label, matrix = m)
  })
  blocks <- Filter(Negate(is.null), blocks)
  if (!length(blocks)) return(invisible(NULL))

  # One shared row thickness across blocks: sizing each block independently
  # stretches a small block's rows and makes it look denser than it is.
  max_rows <- max(vapply(blocks, function(b) nrow(b$matrix), 0L))
  unit_row <- min(row_cm, max_block_cm / max_rows)

  # Binary blocks get a two-value discrete mapping rather than a ramp, so the
  # legend reads "absent / present" instead of implying a gradient between them.
  colours <- if (binary) {
    c("0" = "white", "1" = "#123F6D")
  } else {
    top <- max(vapply(blocks, function(b) max(b$matrix), 0))
    circlize::colorRamp2(seq(0, top, length.out = length(SEQUENTIAL_RAMP)), SEQUENTIAL_RAMP)
  }

  fs <- theme_spec()$base_size
  hts <- lapply(seq_along(blocks), function(i) {
    b <- blocks[[i]]
    ComplexHeatmap::Heatmap(
      # Names must be unique across the stacked blocks or ComplexHeatmap
      # renames them and warns; the legend is drawn from the first block only.
      if (binary) matrix(as.character(b$matrix), nrow = nrow(b$matrix),
                         dimnames = dimnames(b$matrix)) else b$matrix,
      name = paste0("block", i),
      col = colours,
      show_heatmap_legend = i == 1,
      cluster_rows = FALSE, cluster_columns = FALSE,
      show_row_names = FALSE, show_column_names = FALSE,
      row_title = paste0(sample_label(b$label), "\n(", nrow(b$matrix), " cells)"),
      row_title_rot = 0,
      row_title_gp = grid::gpar(fontsize = fs - 1),
      height = grid::unit(max(0.3, nrow(b$matrix) * unit_row), "cm"),
      width = if (is.null(width_cm)) NULL else grid::unit(width_cm, "cm"),
      border = TRUE,
      # One raster pixel or more per bin at the adaptive maximum of 3000 bins.
      use_raster = TRUE, raster_quality = 5,
      heatmap_legend_param = if (binary) list(
        title = "fragment", title_gp = grid::gpar(fontsize = fs - 1),
        labels_gp = grid::gpar(fontsize = fs - 2),
        at = c("0", "1"), labels = c("absent", "present"),
        border = "grey40"
      ) else list(
        title = "fragments", title_gp = grid::gpar(fontsize = fs - 1),
        labels_gp = grid::gpar(fontsize = fs - 2))
    )
  })

  combined <- Reduce(`%v%`, hts)
  ComplexHeatmap::draw(
    combined,
    column_title = paste0(title %||% "", if (nzchar(title %||% "")) "\n" else "",
                          region$label, "   (", format_bp(bin_size), " bins)"),
    column_title_gp = grid::gpar(fontsize = fs + 1),
    merge_legends = TRUE,
    heatmap_legend_side = "right",
    padding = grid::unit(c(12, 2, 2, 2), "mm"))

  # A coordinate axis under the last block. ComplexHeatmap draws no genomic
  # axis of its own, and a matrix without one cannot be lined up against the
  # track figure above it.
  last <- hts[[length(hts)]]@name
  ComplexHeatmap::decorate_heatmap_body(last, {
    grid::grid.lines(x = grid::unit(c(0, 1), "npc"), y = grid::unit(c(-2, -2), "mm"),
                     gp = grid::gpar(lwd = 0.7))
    at <- c(0, 0.5, 1)
    pos <- region$start + at * region$width
    unit_div <- if (region$width >= 5e6) 1e6 else 1e3
    suffix <- if (unit_div == 1e6) "Mb" else "kb"
    for (j in seq_along(at)) {
      grid::grid.lines(x = grid::unit(rep(at[j], 2), "npc"),
                       y = grid::unit(c(-2, -3.5), "mm"), gp = grid::gpar(lwd = 0.7))
      grid::grid.text(paste0(round(pos[j] / unit_div, 2), " ", suffix),
                      x = grid::unit(at[j], "npc"), y = grid::unit(-6, "mm"),
                      just = c(c("left", "centre", "right")[j], "centre"),
                      gp = grid::gpar(fontsize = fs - 2))
    }
    grid::grid.text(region$chrom, x = grid::unit(0.5, "npc"), y = grid::unit(-10, "mm"),
                    gp = grid::gpar(fontsize = fs - 1, fontface = "bold"))
  })
  occupancy <- mean(vapply(blocks, function(b) mean(b$matrix > 0), 0))
  invisible(c(binning, list(occupancy = occupancy, blocks = blocks)))
}

#' The caption under a cell matrix: how its bins were sized and how full the
#' result is.
cell_matrix_caption <- function(info, fixed = FALSE) {
  if (is.null(info)) return("")
  paste0(
    "One row per cell, one column per ", format_bp(info$bin_size), " bin; a bin is ",
    "coloured when the cell has a fragment in it. ",
    if (fixed) "The bin size is fixed by the bin_size setting. " else paste0(
      "The bin size adapts to depth: bins are sized so that the median drawn cell ",
      "(", label_exact()(round(info$median)), " fragments in this region) has about ",
      "0.15 fragments per bin, between 600 and 3000 bins across the region, so a deep ",
      "library is drawn at a finer resolution rather than as solid rows. "),
    "Here ", scales::percent(info$occupancy, accuracy = 0.1), " of the cell x bin ",
    "entries are filled (", sprintf("%.2f", info$per_bin), " fragments per bin for the median cell).")
}

#' Base pairs in the shortest sensible unit.
format_bp <- function(x) {
  if (x >= 1e6) paste0(signif(x / 1e6, 3), " Mb")
  else if (x >= 1e3) paste0(signif(x / 1e3, 3), " kb")
  else paste0(x, " bp")
}

#' Fragment files for one epitope, keyed by sample.
fragment_files_for <- function(run, genome, epitope, ligation = "all", samples = NULL) {
  files <- run_files(run, "fragments", genome = genome)
  d <- parse_output_name(files)
  keep <- d$epitope == epitope & d$ligation == ligation
  d <- d[keep, , drop = FALSE]
  if (!is.null(samples)) d <- d[d$sample %in% samples, , drop = FALSE]
  d <- d[order(sample_rank(d$sample)), , drop = FALSE]
  stats::setNames(d$path, d$sample)
}
