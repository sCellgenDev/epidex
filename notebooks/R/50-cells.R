# Cell calling and per-cell statistics.
#
# Which barcodes are cells is decided in ONE place and every downstream panel
# uses that answer, so the cell count under "read statistics" and the cell
# count under "matrices" cannot disagree.

#' Collapse the per-epitope read statistics to one row per barcode.
cell_totals <- function(readstats) {
  d <- data.table::as.data.table(readstats)
  out <- d[, list(
    total_reads  = sum(total_reads),
    valid_reads  = sum(valid_reads),
    unique_reads = sum(unique_reads)
  ), by = c("sample", "barcode", "cell")]
  out$duplicate_rate <- ifelse(out$valid_reads > 0,
                               1 - out$unique_reads / out$valid_reads, NA_real_)
  out$valid_fraction <- ifelse(out$total_reads > 0,
                               out$valid_reads / out$total_reads, NA_real_)
  out$unique_fraction <- ifelse(out$total_reads > 0,
                                out$unique_reads / out$total_reads, NA_real_)
  out[order(-out$unique_reads), ]
}

#' The barcode-rank curve with one point per distinct count.
#'
#' Ties make flat steps: hundreds of barcodes share a count of 1 or 2, and on
#' a log-log curve those steps are as steep as the cliff between cells and
#' background. Collapsing each count to its mid rank removes them.
rank_curve <- function(u) {
  u <- sort(u[u > 0], decreasing = TRUE)
  d <- data.table::data.table(u = u, r = seq_along(u))
  d[, list(r = mean(r)), by = "u"]
}

#' Where the barcode-rank curve falls fastest.
#'
#' The slope of log rank against log count is the barcode density at that
#' count divided by the number of barcodes above it. Dividing by the rank is
#' what makes this work where a mixture model on the counts does not: the tens
#' of thousands of background barcodes dominate any density of the counts
#' themselves, but not this ratio, whose minimum sits on the cliff between the
#' cell plateau and the background.
#'
#' `df` sets how much the spline smooths. Cells called on a single-cell library
#' move by under 4% between df 8 and 60, because the cliff is steep; the
#' threshold itself moves more, along the cliff, where few barcodes sit.
#' Returns NA when the curve has too few distinct counts to fit.
inflection_threshold <- function(u, df = 20) {
  m <- rank_curve(u)
  if (nrow(m) < 2 * df) return(NA_real_)
  fit <- stats::smooth.spline(log10(m$r), log10(m$u), df = df)
  slope <- stats::predict(fit, log10(m$r), deriv = 1)$y
  m$u[which.min(slope)]
}

#' The lowest count in the top component of a mixture on log counts.
#'
#' Three components, not two: the background is itself bimodal (a spike at
#' one or two fragments and a shoulder of ambient barcodes), and a
#' two-component fit splits it rather than separating the cells. Counts are
#' dequantised (count + U[0, 1)) before the log, or the spike of singletons
#' collapses a variable-variance component onto one value. Seeded, so a
#' re-render gives the same answer.
gmm_threshold <- function(u, components = 3) {
  u <- u[u > 0]
  if (length(unique(u)) < 10 * components) return(NA_real_)
  # Mclust() calls mclustBIC() unqualified, so it fails unless the package is
  # attached -- which is how the old `gmm` method silently fell back to the
  # fixed threshold on every run.
  if (!"package:mclust" %in% search()) {
    suppressPackageStartupMessages(attachNamespace("mclust"))
  }
  set.seed(1)
  x <- log10(u + stats::runif(length(u)))
  fit <- tryCatch(mclust::Mclust(x, G = components, modelNames = "V", verbose = FALSE),
                  error = function(e) {
                    message("gmm_threshold: mixture fit failed: ", conditionMessage(e))
                    NULL
                  })
  if (is.null(fit)) return(NA_real_)
  top <- which.max(fit$parameters$mean)
  min(u[fit$classification == top])
}

#' Decide which barcodes are cells.
#'
#' One answer per run, made here, so every panel after the barcode-rank plot
#' -- per-barcode statistics, per-epitope counts, the plate, the single-cell
#' matrices and FRiP -- describes the same cells.
#'
#' Methods:
#'
#' - `auto` / `inflection` (default) -- per sample, the steepest point of the
#'   barcode-rank curve (`inflection_threshold`). Needs no number from anyone,
#'   and follows the library: at half the sequencing depth its threshold
#'   halves and the cells called stay the same. A mixture model
#'   (`gmm_threshold`) is fitted alongside as an independent check, and both
#'   answers are reported.
#' - `gmm` -- the mixture model as the call, the inflection as the check.
#' - `whitelist` -- the pipeline's published barcodes. That list is a floor
#'   (`min_gdna_counts_per_cell` matrix counts, about half as many fragments),
#'   chosen to keep the matrices complete rather than to call cells, so it
#'   lets in the top of the background.
#' - `threshold` -- a fixed `min_unique` unique fragments.
#'
#' A sample whose curve cannot be fitted falls back to `min_unique`, and the
#' per-sample table says so.
#'
#' `max_unique`, when set, is a ceiling on top of whichever method made the
#' call: a barcode with more unique fragments than that is not a cell. Off by
#' default; it is for libraries where the top of the curve holds doublets or
#' clumps (FFPE nuclei, say) rather than the best cells.
call_cells <- function(totals, whitelist = NULL,
                       method = c("auto", "inflection", "gmm", "whitelist", "threshold"),
                       min_unique = 100, max_unique = NULL) {
  called <- call_cells_floor(totals, whitelist, method, min_unique)
  if (is.null(max_unique) || !is.finite(max_unique)) return(called)

  over <- called$cells$is_cell & called$cells$unique_reads > max_unique
  called$cells$is_cell[over] <- FALSE
  capped <- called$cells[over, list(capped = .N), by = "sample"]
  kept <- called$cells[, list(cells = sum(is_cell)), by = "sample"]
  called$calls$cells <- kept$cells[match(called$calls$sample, kept$sample)]
  called$calls$capped <- capped$capped[match(called$calls$sample, capped$sample)]
  called$calls$capped[is.na(called$calls$capped)] <- 0L
  called$max_unique <- max_unique
  called$note <- paste0(called$note, ", and at most ", label_exact()(max_unique),
                        " unique fragments (", label_exact()(sum(over)),
                        " barcode(s) above that left out)")
  called
}

call_cells_floor <- function(totals, whitelist = NULL,
                             method = c("auto", "inflection", "gmm", "whitelist", "threshold"),
                             min_unique = 100) {
  method <- match.arg(method)
  d <- data.table::copy(data.table::as.data.table(totals))

  if (method == "whitelist") {
    if (is.null(whitelist) || !nrow(whitelist)) {
      stop("method = 'whitelist' but the run publishes no barcode list")
    }
    # The whitelist is keyed on the CB barcode, which carries the experiment;
    # totals are keyed on the readstats barcode, which does not. Dropping the
    # experiment is what makes the two comparable -- passing a sample in here
    # instead would key every whitelist entry to the same sample.
    keys <- if ("cell" %in% names(whitelist)) whitelist$cell else
      cb_to_cell_key(whitelist$barcode)
    d$is_cell <- d$cell %in% keys
    calls <- d[, list(method = "whitelist", threshold = NA_real_,
                      cells = sum(is_cell)), by = "sample"]
    return(list(cells = d, method = "whitelist", calls = calls,
                note = paste0("the pipeline's cell whitelist (",
                              label_exact()(sum(d$is_cell)), " of ",
                              label_exact()(length(keys)),
                              " published barcodes seen here)")))
  }
  if (method == "threshold") {
    d$is_cell <- d$unique_reads >= min_unique
    calls <- d[, list(method = "threshold", threshold = min_unique,
                      cells = sum(is_cell)), by = "sample"]
    return(list(cells = d, method = "threshold", calls = calls,
                note = paste0("at least ", min_unique, " unique fragments")))
  }

  primary <- if (method == "gmm") "gmm" else "inflection"
  calls <- d[, {
    u <- unique_reads
    inflection <- inflection_threshold(u)
    gmm <- gmm_threshold(u)
    chosen <- if (primary == "gmm") gmm else inflection
    used <- if (is.finite(chosen)) primary else "fallback"
    if (!is.finite(chosen)) chosen <- min_unique
    # Doubles throughout: a sample that falls back to min_unique would
    # otherwise return a different type than the others, which data.table
    # refuses when it binds the groups.
    list(method = used, threshold = as.numeric(chosen), cells = sum(u >= chosen),
         inflection = as.numeric(inflection), inflection_cells = sum(u >= inflection),
         gmm = as.numeric(gmm), gmm_cells = sum(u >= gmm))
  }, by = "sample"]
  d$is_cell <- d$unique_reads >= calls$threshold[match(d$sample, calls$sample)]

  check <- if (primary == "gmm") "inflection" else "gmm"
  note <- paste0(
    if (primary == "gmm") "a three-component mixture on log unique fragments"
    else "the steepest point of each sample's barcode-rank curve",
    ", per sample (", check, " as a check)",
    if (any(calls$method == "fallback"))
      paste0("; ", sum(calls$method == "fallback"), " sample(s) fell back to ",
             min_unique, " unique fragments"))
  list(cells = d, method = primary, calls = calls, note = note)
}

#' Thin a barcode-rank curve to the vertices that change its drawn path.
#'
#' A curve with a vertex per barcode is hundreds of thousands of points, and
#' as a vector figure several MB. On log-log axes almost all of them fall on a
#' run of equal counts (a horizontal step) or on top of their neighbours. Each
#' sample is snapped to a grid of 1/`resolution` decade, consecutive points in
#' one grid cell are merged, and points inside a straight horizontal or
#' vertical run are dropped. At 1/500 decade the thinned curve is
#' indistinguishable from the full one at any size the report draws it.
decimate_loglog <- function(d, resolution = 500) {
  d <- data.table::as.data.table(d)
  keep <- d[, {
    gx <- round(log10(rank) * resolution)
    gy <- round(log10(unique_reads) * resolution)
    n <- length(gx)
    new_cell <- c(TRUE, gx[-1] != gx[-n] | gy[-1] != gy[-n])
    idx <- which(new_cell | seq_len(n) == n)
    sx <- gx[idx]; sy <- gy[idx]; m <- length(idx)
    interior <- if (m > 2) c(FALSE, (sy[-c(1, m)] == sy[-c(m - 1, m)] & sy[-c(1, m)] == sy[-c(1, 2)]) |
                                    (sx[-c(1, m)] == sx[-c(m - 1, m)] & sx[-c(1, m)] == sx[-c(1, 2)]), FALSE)
                else rep(FALSE, m)
    list(row = .I[idx[!interior]])
  }, by = "sample"]
  d[keep$row, ]
}

#' Barcode-rank ("knee") plot.
#'
#' The single most useful cell-calling diagnostic: a real single-cell library
#' has a shoulder, and where the call was made should sit on it. Each sample's
#' call is marked where its curve crosses its own threshold, labelled with the
#' cells it gave and the threshold that gave them; a single shared threshold
#' is drawn once as a line instead.
plot_cell_knee <- function(called, title = NULL) {
  d <- data.table::as.data.table(called$cells)
  d <- d[d$unique_reads > 0, ]
  d <- d[order(d$sample, -d$unique_reads), ]
  d$rank <- stats::ave(d$unique_reads, d$sample, FUN = seq_along)

  # Cells counted rather than read off the rank: with a ceiling the called
  # barcodes need not start at rank 1.
  cut_at <- d[d$is_cell == TRUE, list(rank = max(rank), unique_reads = min(unique_reads),
                                      cells = .N),
              by = "sample"]
  thresholds <- sort(unique(cut_at$unique_reads))
  cut_at$label <- if (length(thresholds) == 1) {
    paste0(label_exact()(cut_at$cells), " cells")
  } else {
    # \u2265 rather than the character itself: an R session in a non-UTF-8
    # locale reads a literal "≥" in the source as Latin-1 and prints "â‰¥".
    paste0(label_exact()(cut_at$cells), " cells, \u2265", label_counts()(cut_at$unique_reads))
  }

  p <- ggplot2::ggplot(decimate_loglog(d), ggplot2::aes(x = .data$rank, y = .data$unique_reads,
                                                        colour = .data$sample))
  if (length(thresholds) == 1) {
    p <- p +
      ggplot2::geom_hline(yintercept = thresholds, linetype = 2, linewidth = 0.3,
                          colour = ANNOTATION_COLOUR) +
      ggplot2::annotate("text", x = 1, y = thresholds, hjust = 0, vjust = -0.5,
                        colour = ANNOTATION_COLOUR,
                        size = theme_spec()$base_size / .pt * 0.85,
                        label = paste0(label_counts()(thresholds),
                                       " unique fragments"))
  }

  if (!is.null(called$max_unique)) {
    p <- p +
      ggplot2::geom_hline(yintercept = called$max_unique, linetype = 2, linewidth = 0.3,
                          colour = ANNOTATION_COLOUR) +
      ggplot2::annotate("text", x = 1, y = called$max_unique, hjust = 0, vjust = -0.5,
                        colour = ANNOTATION_COLOUR,
                        size = theme_spec()$base_size / .pt * 0.85,
                        label = paste0("at most ", label_counts()(called$max_unique),
                                       " unique fragments"))
  }

  p +
    ggplot2::geom_line(linewidth = 0.5) +
    ggplot2::geom_point(data = cut_at, size = 1.6, shape = 21, fill = "white") +
    ggrepel::geom_text_repel(
      data = cut_at, ggplot2::aes(label = .data$label),
      size = theme_spec()$base_size / .pt * 0.8, direction = "both",
      nudge_x = 0.4, nudge_y = 0.3, hjust = 0, box.padding = 0.35,
      segment.size = 0.2, min.segment.length = 0.2, show.legend = FALSE) +
    ggplot2::scale_x_log10(labels = label_counts()) +
    ggplot2::scale_y_log10(labels = label_counts()) +
    ggplot2::scale_colour_manual(values = sample_palette(d$sample, labelled = TRUE), name = NULL) +
    ggplot2::annotation_logticks(sides = "bl", linewidth = 0.2,
                                 short = grid::unit(1, "pt"), mid = grid::unit(2, "pt"),
                                 long = grid::unit(3, "pt")) +
    ggplot2::labs(title = title, x = "barcode rank", y = "unique fragments",
                  caption = paste0("cells: ", called$note, "; circles mark the call")) +
    mabid_theme()
}

#' Reads against unique fragments, one point per barcode.
plot_cell_scatter <- function(called, x = c("total_reads", "valid_reads"), title = NULL) {
  x <- match.arg(x)
  d <- data.table::as.data.table(called$cells)
  d <- d[d[[x]] > 0 & d$unique_reads > 0, ]
  d$class <- ifelse(d$is_cell, "cell", "background")
  # Background first, so the cells are drawn over it rather than under it.
  d <- d[order(d$is_cell), ]
  xlab <- c(total_reads = "fragments with this barcode",
            valid_reads = "fragments passing alignment QC")[x]

  ggplot2::ggplot(d, ggplot2::aes(x = .data[[x]], y = .data$unique_reads,
                                  colour = .data$sample, alpha = .data$class)) +
    ggplot2::geom_abline(slope = 1, linetype = 3, linewidth = 0.25, colour = "grey40") +
    # Rasterised by show_fig() (figure format `png` in the checklist).
    ggplot2::geom_point(size = theme_spec()$point_size, stroke = 0) +
    ggplot2::scale_x_log10(labels = label_counts()) +
    ggplot2::scale_y_log10(labels = label_counts()) +
    ggplot2::scale_colour_manual(values = sample_palette(d$sample, labelled = TRUE), name = NULL) +
    # Background faint enough that its density does not read as cells: tens of
    # thousands of background barcodes at 0.15 drew a solid cloud.
    ggplot2::scale_alpha_manual(values = c(cell = 0.85, background = 0.04), name = NULL) +
    # Both legends at one key size, the alpha keys in neutral grey at full
    # strength for a cell and a visible tint for background (keys in break order).
    ggplot2::guides(
      colour = ggplot2::guide_legend(override.aes = list(size = 2, alpha = 1), order = 1),
      alpha = ggplot2::guide_legend(override.aes = list(size = 2, colour = "grey20",
                                                        alpha = c(background = 0.2, cell = 0.85)), order = 2)) +
    ggplot2::labs(title = title, x = xlab, y = "unique fragments") +
    ggplot2::coord_fixed() +
    mabid_theme()
}

#' Cells called per sample.
plot_cell_counts <- function(called, title = NULL) {
  d <- data.table::as.data.table(called$cells)
  agg <- d[, list(cells = sum(is_cell), barcodes = .N), by = "sample"]
  agg$fraction <- agg$cells / agg$barcodes

  p1 <- ggplot2::ggplot(agg, ggplot2::aes(x = .data$sample, y = .data$cells,
                                          fill = .data$sample)) +
    ggplot2::geom_col(width = 0.7) +
    ggplot2::geom_text(ggplot2::aes(label = label_exact()(.data$cells)), vjust = -0.4,
                       size = theme_spec()$base_size / .pt * 0.85) +
    ggplot2::scale_fill_manual(values = sample_palette(agg$sample, labelled = TRUE), guide = "none") +
    ggplot2::scale_y_continuous(expand = expand_for_labels(), labels = label_counts()) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(x = NULL, y = "cells", subtitle = "cells called") +
    mabid_theme() + auto_rotate_x(agg$sample, panel_width_pt = 200)

  p2 <- ggplot2::ggplot(agg, ggplot2::aes(x = .data$sample, y = .data$fraction,
                                          fill = .data$sample)) +
    ggplot2::geom_col(width = 0.7) +
    ggplot2::geom_text(ggplot2::aes(label = scales::percent(.data$fraction, accuracy = 0.1)),
                       vjust = -0.4, size = theme_spec()$base_size / .pt * 0.85) +
    ggplot2::scale_fill_manual(values = sample_palette(agg$sample, labelled = TRUE), guide = "none") +
    ggplot2::scale_y_continuous(limits = c(0, 1), expand = expand_for_labels(),
                                labels = label_pct()) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(x = NULL, y = NULL, subtitle = "of barcodes seen") +
    mabid_theme() + auto_rotate_x(agg$sample, panel_width_pt = 200)

  (p1 | p2) + patchwork::plot_annotation(title = title, theme = mabid_theme())
}

#' Distribution of a per-cell quantity, cells only.
#'
#' One function rather than six near-identical chunks; `metric` picks the
#' column and the axis follows from it.
plot_cell_distribution <- function(called, metric = c("unique_reads", "valid_reads",
                                                      "total_reads", "valid_fraction",
                                                      "unique_fraction", "duplicate_rate"),
                                   title = NULL) {
  metric <- match.arg(metric)
  d <- data.table::as.data.table(called$cells)
  d <- d[d$is_cell == TRUE, ]
  is_fraction <- grepl("fraction|rate", metric)
  labels <- c(
    unique_reads = "unique fragments per cell", valid_reads = "QC-passing fragments per cell",
    total_reads = "fragments per cell", valid_fraction = "fragments passing QC",
    unique_fraction = "fragments that are unique", duplicate_rate = "duplication rate")

  # A count axis is logarithmic, and a cell with zero of something cannot be
  # drawn on one. Dropping those rows here keeps the violin honest rather than
  # letting the scale discard them with a warning half way through the render.
  if (!is_fraction) d <- d[d[[metric]] > 0, ]
  if (!nrow(d)) return(NULL)

  med <- d[, list(value = as.numeric(stats::median(as.numeric(get(metric)),
                                                   na.rm = TRUE))), by = "sample"]

  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$sample, y = .data[[metric]],
                                       fill = .data$sample)) +
    ggplot2::geom_violin(colour = NA, scale = "width", width = 0.85) +
    ggplot2::geom_point(data = med, ggplot2::aes(y = .data$value), size = 1.2,
                        shape = 21, fill = "white", colour = "black") +
    # Along the top of the panel, above its own violin: a label beside the
    # median point sits on the distribution, and the rightmost one runs off the
    # panel edge.
    ggplot2::geom_text(
      data = med,
      ggplot2::aes(y = Inf, label = if (is_fraction)
        scales::percent(.data$value, accuracy = 0.1) else label_median()(.data$value)),
      size = theme_spec()$base_size / .pt * 0.85, vjust = 1.4) +
    ggplot2::scale_fill_manual(values = sample_palette(d$sample, labelled = TRUE), guide = "none") +
    ggplot2::labs(title = title, x = NULL, y = labels[[metric]],
                  caption = "white point is the median; the number above each violin is its value") +
    mabid_theme() + auto_rotate_x(d$sample)

  if (is_fraction) {
    p + ggplot2::scale_y_continuous(
      limits = c(0, 1), labels = label_pct(),
      expand = ggplot2::expansion(mult = c(0.02, 0.10)))
  } else {
    p + ggplot2::scale_y_log10(
      labels = label_counts(),
      expand = ggplot2::expansion(mult = c(0.05, 0.14)))
  }
}

#' Per-cell counts split by epitope.
#'
#' `readstats` keeps the two ligation epitopes in separate columns; expanding
#' them to long form counts a fragment once for each epitope it reports, which
#' is how the pipeline counts into the matrices.
cell_epitope_totals <- function(readstats, called) {
  d <- data.table::as.data.table(readstats)
  long <- data.table::rbindlist(list(
    d[, list(sample, cell, epitope = epitope1, total_reads, valid_reads, unique_reads)],
    d[, list(sample, cell, epitope = epitope2, total_reads, valid_reads, unique_reads)]
  ))
  long <- long[long$epitope != "None", ]
  agg <- long[, list(total_reads = sum(total_reads),
                     valid_reads = sum(valid_reads),
                     unique_reads = sum(unique_reads)),
              by = c("sample", "cell", "epitope")]
  cells <- called$cells[called$cells$is_cell == TRUE, "cell"]
  agg[agg$cell %in% cells$cell, ]
}

#' Axis wording for the two per-epitope panels, so the tab label, the title
#' and the axis cannot drift apart. Per epitope the unit is the ligation: a
#' fragment counts once for each end that names the epitope, as in the split
#' BAMs and the matrices.
EPITOPE_METRIC_LABELS <- c(unique_reads = "unique ligation events per cell",
                           valid_reads  = "QC-passing ligation events per cell",
                           total_reads  = "ligation events per cell")

# `[[` on a named vector errors on a name that is not there; `[` gives NA.
metric_label <- function(metric) {
  known <- unname(EPITOPE_METRIC_LABELS[metric])
  if (is.na(known)) sub("_", " ", metric) else known
}

#' Rows of epitope panels, and the figure height that goes with them.
#'
#' Each panel holds one violin per sample with its median printed above it.
#' Past about two dozen violins across the figure's width those numbers run
#' into each other, so the panels wrap onto further rows instead, and each row
#' adds its own height so the violins keep theirs.
epitope_facet_layout <- function(epitope_totals, max_violins_per_row = 24) {
  d <- data.table::as.data.table(epitope_totals)
  n_samples <- max(data.table::uniqueN(d$sample), 1L)
  n_epitopes <- max(data.table::uniqueN(d$epitope), 1L)
  per_row <- max(floor(max_violins_per_row / n_samples), 1L)
  rows <- ceiling(n_epitopes / min(per_row, n_epitopes))
  list(nrow = rows, height = 1.5 + 3 * rows)
}

plot_cell_epitope_distribution <- function(epitope_totals, metric = "unique_reads",
                                           title = NULL, nrow = 1) {
  d <- data.table::as.data.table(epitope_totals)
  d <- d[d[[metric]] > 0, ]
  if (!nrow(d)) return(NULL)
  med <- d[, list(value = as.numeric(stats::median(as.numeric(get(metric)),
                                                   na.rm = TRUE))),
           by = c("sample", "epitope")]
  # With four or more samples to a panel, neighbouring medians ("1,895.5"
  # beside "2,059.5") touch even on two rows of panels: every other sample's
  # number drops a line, so each has twice the width.
  stagger <- data.table::uniqueN(d$sample) >= 4
  med$lane <- if (stagger) (match(med$sample, sort_samples(med$sample)) + 1L) %% 2L else 0L

  ggplot2::ggplot(d, ggplot2::aes(x = .data$sample, y = .data[[metric]],
                                  fill = .data$epitope)) +
    ggplot2::geom_violin(colour = NA, scale = "width", width = 0.85) +
    ggplot2::geom_point(data = med, ggplot2::aes(y = .data$value), size = 1,
                        shape = 21, fill = "white", colour = "black") +
    # Along the top of the panel, above its own violin. These facets hold
    # several violins in a couple of inches: a label placed next to the point
    # runs into the neighbouring violin, and one placed just above it sits on
    # the distribution it is describing.
    ggplot2::geom_text(
      data = med,
      ggplot2::aes(y = Inf, label = label_median()(.data$value),
                   vjust = 1.4 + 1.2 * .data$lane),
      colour = "black", size = theme_spec()$base_size / .pt * 0.8,
      inherit.aes = TRUE) +
    ggplot2::facet_wrap(~ epitope, nrow = nrow) +
    scale_fill_epitope(unique(d$epitope), guide = "none") +
    # Padded labels: the two tabs span different decades ("100K" against
    # "10M"), and an unpadded axis moves the panels when the tab changes.
    ggplot2::scale_y_log10(labels = pad_labels(label_counts()),
                           expand = ggplot2::expansion(
                             mult = c(0.05, if (stagger) 0.24 else 0.16))) +
    ggplot2::labs(title = title, x = NULL,
                  y = metric_label(metric),
                  caption = "white point is the median; the number above each violin is its value") +
    mabid_theme() + rotate_x(90)
}

# ------------------------------------------------------------- the plate ----

#' Map each barcode to its plate well using the pipeline's own tag library.
#'
#' The `WELL` of the Round 1 tag, from the run's adapter configuration or the
#' tag library, is the authority; a tag it does not list gets kit v1's
#' row-by-row numbering (tag_well(): 101 = A1, 113 = B1).
add_wells <- function(totals, tag_library) {
  d <- data.table::copy(data.table::as.data.table(totals))
  wells <- tag_library$wells
  if (!length(wells)) {
    d$well <- NA_character_; d$plate_row <- NA_character_; d$plate_col <- NA_integer_
    return(d)
  }
  round1 <- barcode_rounds(sub("^[^|]*\\|", "", d$cell))$round1
  well <- unname(wells[round1])
  gap <- is.na(well) & !is.na(round1)
  well[gap] <- tag_well(round1[gap])
  d$round1 <- round1
  d$well <- well
  coords <- well_coordinates(d$well)
  d$plate_row <- coords$row
  d$plate_col <- coords$col
  d
}

#' Signal per plate well.
#'
#' Wells are the first round of barcoding, so a gradient across the plate is a
#' handling artefact and an empty well is a pipetting one. Neither is visible
#' in any per-sample summary.
#' Per-well values, one row per sample and well.
#'
#' Shared by the heatmap and the variation panel so the two cannot disagree
#' about what a well holds.
plate_values <- function(totals_with_wells, metric = "unique_reads",
                         stat = c("sum", "median", "cells", "mean")) {
  stat <- match.arg(stat)
  d <- data.table::as.data.table(totals_with_wells)
  d <- d[!is.na(d$plate_row) & !is.na(d$plate_col), ]
  if (!nrow(d)) return(NULL)
  by <- c("sample", "plate_row", "plate_col")
  switch(stat,
    sum    = d[, list(value = sum(as.numeric(get(metric)))), by = by],
    median = d[, list(value = as.numeric(stats::median(as.numeric(get(metric))))), by = by],
    cells  = d[, list(value = as.numeric(.N)), by = by],
    mean   = d[, list(value = mean(as.numeric(get(metric)))), by = by])
}

#' How evenly a sample's wells were loaded.
#'
#' The map above says where a well sits on the plate's own colour scale, which
#' is dominated by whichever sample ran deepest. This one takes each well
#' relative to its own sample's mean across wells, so every sample is drawn on
#' the same scale and a gradient, an edge effect or a missed well is visible
#' whatever the sample's depth. The coefficient of variation beside each sample
#' name is that spread as a single number, and the one to read when asking
#' whether one sample was handled worse than another.
#' The colour bar of every plate map: below the plates and one size, so the
#' four plate tabs keep their panels in place. Beside the plates, its width
#' followed its title and labels ("10K" against "+50%"), and with the plates
#' at a fixed aspect ratio a wider legend shrank them.
plate_colourbar <- function() {
  ggplot2::guide_colourbar(title.position = "top", title.hjust = 0.5,
                           barwidth = grid::unit(7, "cm"),
                           barheight = grid::unit(0.3, "cm"))
}

#' What a plate map's value is, for its legend.
plate_value_label <- function(metric, stat) {
  # `[`, not `[[`: an unlisted metric gives NA rather than an error.
  what <- unname(c(unique_reads = "unique fragments", valid_reads = "QC-passing fragments",
                   total_reads = "fragments")[metric])
  if (is.na(what)) what <- sub("_", " ", metric)
  switch(stat, sum = paste(what, "per well"), median = paste("median", what, "per cell"),
         cells = "cells per well", mean = paste(what, "per cell (well mean)"))
}

#' Plates per row, and the figure height that keeps every plate at full width.
#'
#' The wells are square (`coord_fixed`), so a plate's size is set by whichever
#' of the figure's width and height runs out first. At a fixed height, two rows
#' of plates were held to the height and drawn small; here the height follows
#' from the number of rows instead. Three plates to a row: a single row of six
#' fits the report's page column at less than half their width.
plate_facet_layout <- function(totals_with_wells, width = 10, max_per_row = 3) {
  d <- data.table::as.data.table(totals_with_wells)
  d <- d[!is.na(d$plate_row) & !is.na(d$plate_col), ]
  n <- max(data.table::uniqueN(d$sample), 1L)
  ncol <- if (n == 4) 2L else min(n, max_per_row)
  rows <- ceiling(n / ncol)
  aspect <- max(data.table::uniqueN(d$plate_row), 1L) /
    max(data.table::uniqueN(d$plate_col), 1L)
  # Inches outside the plates: the row axis on the left; the strip above each
  # plate; title, column axis, colour bar and caption around the whole.
  plate_width <- (width - 0.7 - 0.1 * (ncol - 1)) / ncol
  list(ncol = ncol, height = rows * (plate_width * aspect + 0.35) + 1.9)
}

plot_plate_cv <- function(totals_with_wells, metric = "unique_reads",
                          stat = c("sum", "median", "cells", "mean"), title = NULL,
                          ncol = NULL) {
  stat <- match.arg(stat)
  agg <- plate_values(totals_with_wells, metric, stat)
  if (is.null(agg) || !nrow(agg)) return(NULL)

  per_sample <- agg[, list(mean = mean(value), sd = stats::sd(value),
                           wells = .N), by = "sample"]
  per_sample$cv <- ifelse(per_sample$mean > 0, per_sample$sd / per_sample$mean, NA_real_)
  agg <- merge(agg, per_sample[, list(sample, mean)], by = "sample")
  agg$deviation <- ifelse(agg$mean > 0, (agg$value - agg$mean) / agg$mean, NA_real_)
  agg <- agg[!is.na(agg$deviation), ]
  if (!nrow(agg)) return(NULL)

  rows <- sort(unique(agg$plate_row), decreasing = TRUE)
  agg$plate_row <- factor(agg$plate_row, levels = rows)

  # A single hot well would otherwise set the limits and flatten the rest of
  # the plate to white, so the scale ends at the 98th percentile and anything
  # past it is drawn at the end of the ramp.
  limit <- max(stats::quantile(abs(agg$deviation), 0.98, na.rm = TRUE), 0.1)
  clipped <- sum(abs(agg$deviation) > limit)

  strips <- stats::setNames(
    paste0(sample_label(per_sample$sample), "  (CV ",
           scales::percent(per_sample$cv, accuracy = 1), ")"),
    sample_label(per_sample$sample))

  ggplot2::ggplot(agg, ggplot2::aes(x = factor(.data$plate_col), y = .data$plate_row,
                                    fill = .data$deviation)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.3) +
    ggplot2::facet_wrap(~ sample, ncol = ncol,
                        labeller = ggplot2::as_labeller(strips)) +
    ggplot2::scale_fill_gradient2(
      low = DIVERGING_RAMP[1], mid = DIVERGING_RAMP[2], high = DIVERGING_RAMP[3],
      midpoint = 0, limits = c(-limit, limit), oob = scales::squish,
      labels = label_pct(), name = paste(plate_value_label(metric, stat), "vs sample mean"),
      guide = plate_colourbar()) +
    ggplot2::coord_fixed() +
    ggplot2::labs(title = title, x = "plate column", y = "plate row",
                  caption = pad_caption(wrap_text(paste0(
                    "each well as the difference between its ", stat, " and its own ",
                    "sample's mean across wells, in units of that mean; white is a ",
                    "well exactly at the mean. CV beside each sample is the spread ",
                    "over all of its wells",
                    if (clipped) paste0(". ", clipped, " well(s) beyond \u00b1",
                                        scales::percent(limit, accuracy = 1),
                                        " are drawn at the end of the scale") else ""),
                    110), 4)) +
    mabid_theme() +
    ggplot2::theme(panel.grid = ggplot2::element_blank(), legend.position = "bottom")
}

plot_plate <- function(totals_with_wells, metric = "unique_reads",
                       stat = c("sum", "median", "cells", "mean"), title = NULL,
                       ncol = NULL) {
  stat <- match.arg(stat)
  agg <- plate_values(totals_with_wells, metric, stat)
  if (is.null(agg) || !nrow(agg)) return(NULL)

  rows <- sort(unique(agg$plate_row), decreasing = TRUE)
  agg$plate_row <- factor(agg$plate_row, levels = rows)

  ggplot2::ggplot(agg, ggplot2::aes(x = factor(.data$plate_col), y = .data$plate_row,
                                    fill = .data$value)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.3) +
    ggplot2::facet_wrap(~ sample, ncol = ncol) +
    ggplot2::scale_fill_gradientn(colours = SEQUENTIAL_RAMP, labels = label_counts(),
                                  name = plate_value_label(metric, stat),
                                  guide = plate_colourbar()) +
    ggplot2::coord_fixed() +
    ggplot2::labs(title = title, x = "plate column", y = "plate row",
                  caption = pad_caption(
                    "well comes from the Round 1 tag's WELL field in the run's kit", 4)) +
    mabid_theme() +
    ggplot2::theme(panel.grid = ggplot2::element_blank(), legend.position = "bottom")
}

#' Bulk libraries have Round 3 tags rather than cells; this is their
#' equivalent of the per-cell panels.
plot_terminal_tags <- function(readstats, metric = "unique_reads", title = NULL) {
  d <- data.table::as.data.table(readstats)
  agg <- d[, list(value = sum(as.numeric(get(metric)))), by = c("sample", "barcode")]
  agg$barcode <- stats::reorder(agg$barcode, -agg$value, sum)
  wells <- tag_label(levels(agg$barcode))

  ggplot2::ggplot(agg, ggplot2::aes(x = .data$barcode, y = .data$value, fill = .data$sample)) +
    ggplot2::geom_col(width = 0.75) +
    ggplot2::scale_fill_manual(values = sample_palette(agg$sample, labelled = TRUE), name = NULL) +
    ggplot2::scale_y_continuous(expand = expansion_zero(), labels = label_counts()) +
    ggplot2::scale_x_discrete(labels = stats::setNames(wells, levels(agg$barcode))) +
    ggplot2::labs(title = title, x = "Round 3 tag (plate well)", y = sub("_", " ", metric),
                  caption = "Round 3 (terminal) tags carry library complexity in bulk MAbID; even use is what you want") +
    mabid_theme() + rotate_x(90)
}
