# Library-level statistics: demultiplexing, saturation, fragment lengths,
# epitope accounting. All of it comes from the pipeline's own YAML/CSV output,
# so nothing here reopens a BAM.

#' Where the library's reads went overall.
#'
#' Two numbers the pipeline reports directly: how many reads carried a barcode
#' it could resolve, and how many it could not. The per-slot breakdown below
#' explains the second group.
plot_demux_overview <- function(demux, title = NULL) {
  s <- demux$summary
  usable <- unname(s[["usable_total"]] %||% 0)
  unusable <- unname(s[["unusable_total"]] %||% 0)
  d <- data.frame(
    outcome = factor(c("barcode resolved", "barcode unusable"),
                     levels = c("barcode unusable", "barcode resolved")),
    reads = c(usable, unusable)
  )
  d$fraction <- d$reads / sum(d$reads)

  ggplot2::ggplot(d, ggplot2::aes(x = .data$fraction, y = "", fill = .data$outcome)) +
    ggplot2::geom_col(width = 0.5) +
    ggplot2::geom_text(
      ggplot2::aes(label = paste0(label_counts()(.data$reads), "\n",
                                  scales::percent(.data$fraction, accuracy = 0.1))),
      position = ggplot2::position_stack(vjust = 0.5),
      size = theme_spec()$base_size / .pt * 0.9, colour = "white", lineheight = 0.95) +
    ggplot2::scale_fill_manual(
      # The same grey as the per-slot panel below, so "unusable" is one colour
      # throughout the demultiplexing section.
      values = c(`barcode resolved` = ACCENT_COLOUR, `barcode unusable` = "grey35"),
      name = NULL, breaks = c("barcode resolved", "barcode unusable")) +
    ggplot2::scale_x_continuous(expand = c(0, 0), labels = label_pct()) +
    ggplot2::labs(title = title, x = "fragments", y = NULL) +
    mabid_theme() +
    ggplot2::theme(axis.ticks.y = ggplot2::element_blank(),
                   panel.grid = ggplot2::element_blank(),
                   legend.position = "bottom")
}

#' How often each barcode slot still resolved, among the reads that failed.
#'
#' The pipeline enumerates only the unusable reads slot by slot -- a read it
#' could use has every slot resolved by definition. So this is not a resolution
#' rate for the library: it is, of the reads that could not be used, how many
#' nonetheless got each slot. A slot low here is the one that tends to be
#' missing when a read fails.
plot_demux_slots <- function(demux, title = NULL) {
  d <- demux$slot_rates
  if (is.null(d)) return(NULL)
  ggplot2::ggplot(d, ggplot2::aes(x = .data$slot, y = .data$fraction)) +
    # Every read in this panel is one the overview counted as unusable, so it
    # takes that panel's grey rather than the accent.
    ggplot2::geom_col(fill = "grey35", width = 0.7) +
    ggplot2::geom_text(ggplot2::aes(label = scales::percent(.data$fraction, accuracy = 0.1)),
                       vjust = -0.4, size = theme_spec()$base_size / .pt * 0.85) +
    ggplot2::scale_y_continuous(limits = c(0, 1), expand = expand_for_labels(),
                                labels = label_pct()) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(title = title, x = "barcode slot", y = "slot resolved",
                  caption = wrap_text(paste0(
                    "of the ", label_counts()(d$total[1]),
                    " fragments whose barcode could not be used, the share that ",
                    "still resolved each slot"), 60)) +
    mabid_theme()
}

#' How many of the barcode slots a failed read did resolve.
plot_demux_completeness <- function(demux, title = NULL) {
  d <- demux$detail
  if (is.null(d)) return(NULL)
  # The bars count the R2 slots, and the fill carries whatever else a read
  # needed: R1's DPM on a gDNA library, the UMI on a cDNA one. Without that
  # split the cDNA panel says a large population resolved every slot and
  # leaves the reader wondering why those reads failed.
  has_r1 <- demux$has_r1 %||% TRUE
  extra <- if (has_r1) "r1_resolved" else if (isTRUE(demux$has_umi)) "umi_resolved" else NULL
  labels <- if (has_r1) c("DPM1 found", "no DPM1") else c("UMI found", "no UMI")
  if (is.null(extra)) {
    d$extra_resolved <- TRUE
  } else {
    d$extra_resolved <- d[[extra]]
  }
  agg <- stats::aggregate(reads ~ slots_resolved + extra_resolved, d, sum)
  agg$R1 <- ifelse(agg$extra_resolved, labels[1], labels[2])

  # The x axis counts slots, and a bare "3" gives the reader no way to know
  # three of what. The tick labels say so, and the caption names the slots.
  n <- d$n_slots[1]
  slots <- demux$r2_slots %||% order_slots(
    setdiff(names(d), c("R1", "reads", "r1_resolved", "slots_resolved",
                        "n_slots", "complete")), R2_SLOT_ORDER)
  agg$slots_resolved <- factor(agg$slots_resolved, levels = 0:n,
                               labels = paste0(0:n, " of ", n))

  fill_values <- stats::setNames(c(ACCENT_COLOUR, "grey65"), labels)
  ggplot2::ggplot(agg, ggplot2::aes(x = .data$slots_resolved, y = .data$reads,
                                    fill = .data$R1)) +
    ggplot2::geom_col(position = "stack", width = 0.75) +
    ggplot2::scale_fill_manual(values = fill_values, breaks = labels,
                               guide = if (is.null(extra)) "none" else "legend",
                               name = NULL) +
    ggplot2::scale_x_discrete(drop = FALSE) +
    ggplot2::scale_y_continuous(expand = expand_for_labels(0.05), labels = label_counts()) +
    ggplot2::labs(title = title, x = "barcode slots resolved on R2", y = "fragments",
                  caption = wrap_text(paste0(
                    "every fragment here failed demultiplexing -- a usable one has ",
                    "every slot -- so this is how far the incomplete barcodes ",
                    "got. R2 slots: ", paste(slots, collapse = ", "),
                    if (is.null(extra)) "."
                    else paste0(". The fill says whether ",
                                if (has_r1) "R1's DPM1" else "the UMI",
                                " was found as well.")), 60)) +
    mabid_theme()
}

#' Fit of unique fragments against fragments sequenced, for extrapolation.
#'
#' The Hill form U(N) = Umax * N^h / (K^h + N^h): Michaelis-Menten with a
#' free exponent. Plain Michaelis-Menten (h = 1) has one saturation scale,
#' while a library mixes keys that fill up at very different depths -- a
#' satellite repeat's key by 1% depth, an ordinary fragment's not at all --
#' so it bends over too early and over-predicts saturation. Tested:
#'
#' - on 15 libraries (single-cell and bulk; mouse, human and axolotl), fitted on 10-50% and predicting 100%: mean error 0.20
#'   duplication points (at most 0.70), against 1.13 (at most 2.12) for
#'   Michaelis-Menten;
#' - on one bulk library, fitted on a nested third of the library and predicting
#'   the whole -- a real 3x deeper run: 25.5% against the true 25.2% (+0.3),
#'   where Michaelis-Menten gave 28.0% (+2.7).
#'
#' Both pass through the origin by construction. Falls back to Michaelis-
#' Menten when the three-parameter fit does not converge or gives an
#' implausible exponent, and returns NULL when neither fits; the plot then
#' shows the observed curve without an extrapolation.
fit_saturation <- function(depth) {
  N <- as.numeric(depth$reads); U <- as.numeric(depth$unique_reads)
  ok <- is.finite(N) & is.finite(U) & N > 0
  if (sum(ok) < 4) return(NULL)
  N <- N[ok]; U <- U[ok]
  mm <- tryCatch(stats::nls(U ~ Umax * N / (K + N),
                            start = list(Umax = 2 * max(U), K = max(N))),
                 error = function(e) NULL)
  if (is.null(mm)) return(NULL)
  start <- as.list(stats::coef(mm))
  hill <- if (sum(ok) >= 5) tryCatch(
    stats::nls(U ~ Umax * N^h / (K^h + N^h), start = c(start, h = 1),
               control = stats::nls.control(maxiter = 500)),
    error = function(e) NULL) else NULL
  cf <- if (!is.null(hill)) stats::coef(hill) else NULL
  use_hill <- !is.null(cf) && all(cf > 0) && cf[["h"]] > 0.3 && cf[["h"]] < 3
  fit <- if (use_hill) hill else mm
  cf <- stats::coef(fit)
  if (any(cf <= 0)) return(NULL)
  h <- if (use_hill) cf[["h"]] else 1
  list(form = if (use_hill) "hill" else "mm", Umax = cf[["Umax"]], K = cf[["K"]], h = h,
       max_error = max(abs(stats::predict(fit) - U) / U),
       unique = function(n) cf[["Umax"]] * n^h / (cf[["K"]]^h + n^h))
}

#' Library saturation.
#'
#' The pipeline subsamples the library by R1 (one read per fragment) and
#' counts distinct fragments at each depth. Both panels come from that one
#' table: the saturation (duplication rate) says how much of what is sequenced
#' has been seen before, the complexity how many unique fragments that leaves.
#' A fit of the complexity (`fit_saturation`) extends both to `extend` times
#' the sequenced depth, dashed, and the values at 100% and at `extend` are
#' marked. Returns the two plots, which the report shows as tabs, and a note
#' on how fragments were identified.
#' @param read_mode the run's read mode for this modality, which the fragment
#'   key ought to follow: the pipeline builds it from R1 whatever the mode is,
#'   so in `r2` or `pe` the key is not the read that was mapped.
plot_library_saturation <- function(depth, read_mode = NA_character_, extend = 3) {
  d <- depth
  d$percentage <- as.numeric(d$percentage)
  d$reads <- as.numeric(d$reads)
  d$unique_reads <- as.numeric(d$unique_reads)
  full <- d[which.max(d$percentage), ]
  # The origin is exact rather than measured: nothing sequenced, nothing seen,
  # nothing duplicated. It is drawn with the subsamples but not fitted -- the
  # fitted form passes through it by construction, so it would add nothing.
  observed <- rbind(data.frame(percentage = 0, reads = 0, unique_reads = 0,
                               duplication_rate = 0),
                    d[, c("percentage", "reads", "unique_reads", "duplication_rate")])
  depth_100 <- full$reads / (full$percentage / 100)
  # Fitted on 10-100 % only: the shallow points (1-5 %) are for display, showing where keys shared by many reads fill
  # up. The extrapolation was validated on 10-100 %, and shallow points did
  # not change it (one bulk library: 25.5 against 25.6 % at 3x).
  fit <- fit_saturation(d[d$percentage >= 10, ])
  shallow <- any(d$percentage < 10)

  label_size <- theme_spec()$base_size / .pt * 0.85
  # Observed data and its 100% mark in the accent; the extrapolation and its
  # mark in black, so what was measured and what was modelled never share a
  # colour.
  OBSERVED <- ACCENT_COLOUR
  MODELLED <- "black"
  marks <- function(p, values, labels, colours) {
    p +
      ggplot2::geom_hline(yintercept = values, linetype = 2, linewidth = 0.3,
                          colour = colours) +
      ggplot2::annotate("text", x = 0, y = values, label = labels, hjust = 0,
                        vjust = -0.45, colour = colours, size = label_size)
  }
  extend_pct <- scales::percent(extend, accuracy = 1)

  if (!is.null(fit)) {
    n <- seq(depth_100, extend * depth_100, length.out = 200)
    model <- data.frame(depth = n / depth_100, reads = n, unique_reads = fit$unique(n))
    model$duplication_rate <- 1 - model$unique_reads / model$reads
    at_end <- model[nrow(model), ]
  }

  p1 <- ggplot2::ggplot(observed, ggplot2::aes(x = .data$percentage / 100,
                                                y = .data$duplication_rate))
  p1 <- marks(p1,
              c(full$duplication_rate, if (!is.null(fit)) at_end$duplication_rate),
              c(paste0(scales::percent(full$duplication_rate, accuracy = 0.1), " at 100%"),
                if (!is.null(fit)) paste0(scales::percent(at_end$duplication_rate, accuracy = 0.1),
                                          " at ", extend_pct)),
              c(OBSERVED, if (!is.null(fit)) MODELLED))
  if (!is.null(fit)) {
    p1 <- p1 + ggplot2::geom_line(data = model, ggplot2::aes(x = .data$depth),
                                  colour = MODELLED, linetype = 2, linewidth = 0.5)
  }
  p1 <- p1 +
    ggplot2::geom_line(colour = OBSERVED, linewidth = 0.5) +
    ggplot2::geom_point(ggplot2::aes(shape = .data$percentage > 0 & .data$percentage < 10),
                        colour = OBSERVED, fill = "white", size = theme_spec()$point_size,
                        show.legend = FALSE) +
    ggplot2::scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 21)) +
    ggplot2::scale_x_continuous(labels = label_pct(), expand = c(0.02, 0),
                                limits = c(0, if (is.null(fit)) NA else extend)) +
    # Padded: the two tabs have "100%" and "75M" on their y axes, and the
    # panel must not move between them.
    ggplot2::scale_y_continuous(limits = c(0, 1), labels = pad_labels(label_pct())) +
    ggplot2::labs(x = "library sequenced", y = "saturation (duplication rate)",
                  title = "Saturation",
                  caption = paste0(
                    "How much of what you sequence you have already seen. The ",
                    "pipeline subsamples the library to ",
                    if (shallow) "1% ... 5% (open circles, shown but not fitted) and " else "",
                    "10%, 20% ... 100% and counts distinct fragments in each; the origin is exact. ",
                    if (is.null(fit)) "No model could be fitted, so the curve stops at 100%."
                    else paste0("Dashed: a fit of the complexity (see the Complexity tab), ",
                                "extended to ", extend_pct, " of the sequenced depth: what a run ",
                                "of that many reads from this library would reach."))) +
    mabid_theme()

  p2 <- ggplot2::ggplot(observed, ggplot2::aes(x = .data$reads, y = .data$unique_reads)) +
    ggplot2::geom_abline(slope = 1, linetype = 3, linewidth = 0.25, colour = "grey40")
  p2 <- marks(p2,
              c(full$unique_reads, if (!is.null(fit)) at_end$unique_reads),
              c(paste0(label_counts(accuracy = 0.1)(full$unique_reads), " at 100%"),
                if (!is.null(fit)) paste0(label_counts(accuracy = 0.1)(at_end$unique_reads),
                                          " at ", extend_pct)),
              c(OBSERVED, if (!is.null(fit)) MODELLED))
  if (!is.null(fit)) {
    p2 <- p2 + ggplot2::geom_line(data = model, colour = MODELLED, linetype = 2,
                                  linewidth = 0.5)
  }
  p2 <- p2 +
    ggplot2::geom_line(colour = OBSERVED, linewidth = 0.5) +
    ggplot2::geom_point(ggplot2::aes(shape = .data$percentage > 0 & .data$percentage < 10),
                        colour = OBSERVED, fill = "white", size = theme_spec()$point_size,
                        show.legend = FALSE) +
    ggplot2::scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 21)) +
    ggplot2::scale_x_continuous(labels = label_counts(), expand = c(0.03, 0),
                                limits = c(0, if (is.null(fit)) NA else extend * depth_100)) +
    ggplot2::scale_y_continuous(labels = pad_labels(label_counts()), limits = c(0, NA)) +
    ggplot2::coord_cartesian(ylim = c(0, if (is.null(fit)) NA else
      1.12 * max(at_end$unique_reads, full$unique_reads))) +
    ggplot2::labs(x = "fragments sequenced", y = "unique fragments",
                  title = "Complexity",
                  caption = paste0(
                    "The same numbers as fragments rather than as a rate. The ",
                    "dotted line is one new fragment per fragment sequenced, which ",
                    "a library only tracks while nothing is duplicated. ",
                    if (!is.null(fit)) paste0(
                      "Dashed: ",
                      if (fit$form == "hill") paste0(
                        "U = Umax N^h / (K^h + N^h), Michaelis-Menten with a free exponent (h = ",
                        sprintf("%.2f", fit$h), "), ")
                      else "U = Umax N / (K + N) (the three-parameter form did not fit), ",
                      "fitted within ", scales::percent(fit$max_error, accuracy = 0.1),
                      " of every subsample. ",
                      if (fit$form == "hill") paste0(
                        "Checked by refitting on part of a library: 2x deeper predicted ",
                        "within 0.7 points (15 libraries), 3x within 0.3.")
                      else "This form saturates early, so it over-predicts saturation by 1-3 points.")
                    else "")) +
    mabid_theme()

  identity <- d$molecule_identity[1]
  # The key the pipeline writes is R1-based whatever the run's read mode is.
  # In r2 the mapped read is the other mate, and in pe a molecule is the pair,
  # so the curve counts molecules by a read that is not the evidence. Say so
  # here rather than letting the number be read as though it were right.
  mismatch <- !is.na(read_mode) && !is.na(identity) &&
    grepl("^R1", identity) && read_mode %in% c("r2", "pe")
  caution <- if (!mismatch) "" else if (read_mode == "pe") paste0(
    "  Note: this run was processed in pe mode, where a fragment is the pair, ",
    "so the key should be R1_start+R2_start+cell. Built from R1 alone it ",
    "merges fragments that differ only in their R2 start, so the duplication ",
    "rate is an overestimate.")
  else paste0(
    "  Note: this run was processed in r2 mode, so the key should be ",
    "R2_start+cell. Built from R1 it identifies fragments by the mate the run ",
    "does not map -- a different quantity, not a bound in either direction.")

  # The captions go under the figures as text (show_fig() reads them from the
  # "caption" attribute), so the plots are aligned without them: aligning with
  # the captions in place kept their height as empty space under the panel.
  captions <- list(p1$labels$caption, p2$labels$caption)
  p1 <- p1 + ggplot2::labs(caption = NULL)
  p2 <- p2 + ggplot2::labs(caption = NULL)

  # Padded labels leave a hairline ("%" is wider than a digit); aligning the
  # two removes it, so the panel does not move at all between the tabs.
  aligned <- patchwork::align_patches(p1, p2)
  attr(aligned[[1]], "caption") <- captions[[1]]
  attr(aligned[[2]], "caption") <- captions[[2]]
  list(saturation = aligned[[1]], complexity = aligned[[2]],
       note = paste0("Both are the same measurement: fragments identified by `",
                     identity, "`.", caution))
}

#' Observed fragment lengths against a complete in-silico digest.
#'
#' The digest is the length distribution the chemistry would give if every site
#' were cut and nothing were lost. Observed lengths above it mean
#' under-digestion; below it means the long fragments were lost in cleanup, and
#' the two have to share one pair of axes for that comparison to be readable.
#'
#' @param digest the per-length digest histogram, from `read_digest()`. When a
#'   run publishes one, the digest is drawn as a curve at the same resolution
#'   as the observed distribution. Older runs published only size classes, and
#'   those are drawn as one block per class instead -- a fallback, and it looks
#'   like one.
#'
#' Both distributions are normalised over their whole range, including the part
#' beyond `max_length`, so the areas stay comparable rather than each summing
#' to one over whatever happens to be in view.
# The two distributions overlap over most of their range, so both are drawn
# translucent: an opaque one on top hides whatever it covers, and which of
# them that is depends only on which was drawn second. The medians stay
# opaque -- a line is a single value, and a faded one reads as uncertainty
# about where it sits.
FRAGMENT_AREA_ALPHA <- 0.7

plot_fragment_lengths <- function(fraglen, digest = NULL, max_length = 1000,
                                  title = NULL) {
  obs <- fraglen$observed
  if (!nrow(obs)) return(NULL)
  observed <- data.frame(length = obs$length, density = obs$count / sum(obs$count))
  observed <- observed[observed$length <= max_length, , drop = FALSE]

  per_length <- NULL
  classes <- NULL
  if (!is.null(digest) && nrow(digest)) {
    per_length <- data.frame(length = digest$length,
                             density = digest$count / sum(digest$count))
    per_length <- per_length[per_length$length <= max_length, , drop = FALSE]
  } else {
    classes <- size_class_density(fraglen$in_silico$statistics$size_classes, max_length)
  }

  stat_lines <- data.frame(
    what = c("observed median", "in-silico median"),
    value = c(fraglen$summary$median %||% NA_real_,
              fraglen$in_silico$statistics$median %||% NA_real_),
    stringsAsFactors = FALSE
  )
  stat_lines <- stat_lines[!is.na(stat_lines$value), , drop = FALSE]

  p <- ggplot2::ggplot()
  if (!is.null(classes)) {
    p <- p + ggplot2::geom_rect(
      data = classes,
      ggplot2::aes(xmin = .data$from, xmax = .data$to, ymin = 0, ymax = .data$density,
                   fill = "in-silico digest"),
      colour = "grey45", linewidth = 0.2, alpha = FRAGMENT_AREA_ALPHA)
  } else if (!is.null(per_length) && nrow(per_length)) {
    p <- p + ggplot2::geom_area(
      data = per_length,
      ggplot2::aes(x = .data$length, y = .data$density, fill = "in-silico digest"),
      colour = NA, alpha = FRAGMENT_AREA_ALPHA)
  }
  p +
    ggplot2::geom_area(
      data = observed,
      ggplot2::aes(x = .data$length, y = .data$density, fill = "observed"),
      colour = NA, alpha = FRAGMENT_AREA_ALPHA) +
    ggplot2::geom_vline(data = stat_lines,
                        ggplot2::aes(xintercept = .data$value, colour = .data$what),
                        linetype = 2, linewidth = 0.35) +
    # Both legends list observed first and the digest second. Left to itself
    # the colour scale sorts alphabetically and puts the in-silico median on
    # top, so the two legends disagree about which row is which.
    ggplot2::scale_fill_manual(
      values = c(observed = ACCENT_COLOUR, `in-silico digest` = "grey75"),
      breaks = c("observed", "in-silico digest"), name = NULL) +
    # The median is the observed distribution's own number, so it is drawn in
    # the observed colour itself -- opaque, against the same colour at alpha,
    # which is what makes the line read as the line rather than as a third
    # series.
    ggplot2::scale_colour_manual(
      values = c(`observed median` = ACCENT_COLOUR, `in-silico median` = "grey30"),
      breaks = c("observed median", "in-silico median"), name = NULL) +
    # The areas' legend above the medians', always: without an order ggplot2
    # (4.0) sorts the two legends by a hash that differs between R sessions,
    # so two renders of the same data drew them in either order.
    ggplot2::guides(fill = ggplot2::guide_legend(order = 1),
                    colour = ggplot2::guide_legend(order = 2)) +
    ggplot2::scale_x_continuous(expand = c(0, 0), limits = c(0, max_length)) +
    ggplot2::scale_y_continuous(expand = expansion_zero(), labels = label_pct(accuracy = 0.1)) +
    ggplot2::labs(title = title, x = "fragment length (bp)",
                  y = "fraction of fragments per bp",
                  caption = fragment_length_caption(fraglen, !is.null(per_length))) +
    # The caption is a small table: show_fig() writes it under the figure as
    # an HTML table.
    mabid_theme()
}

expansion_zero <- function() ggplot2::expansion(mult = c(0, 0.05))

#' Turn the digest's size classes into a per-base-pair density.
#'
#' The fallback for runs that published no per-length digest. Classes are named
#' `0-50`, `50-150`, ... `1000+`; the open-ended last class is dropped rather
#' than given an arbitrary right edge, since inventing a width would invent a
#' height.
size_class_density <- function(classes, max_length) {
  if (!length(classes)) return(NULL)
  names_v <- names(classes)
  counts <- as.numeric(unlist(classes))
  total <- sum(counts)
  if (!is.finite(total) || total == 0) return(NULL)
  bounded <- !grepl("\\+$", names_v)
  if (!any(bounded)) return(NULL)
  from <- as.numeric(sub("-.*$", "", names_v[bounded]))
  to <- as.numeric(sub("^.*-", "", names_v[bounded]))
  d <- data.frame(from = from, to = to,
                  density = counts[bounded] / total / (to - from))
  d <- d[d$from < max_length, , drop = FALSE]
  if (!nrow(d)) return(NULL)
  d$to <- pmin(d$to, max_length)
  d[order(d$from), , drop = FALSE]
}

#' The fragment-length caption, laid out as a table.
#'
#' Rows are the two distributions and columns the summary statistics, in the
#' same order as the legends above. Run together on one line the six numbers
#' are a puzzle; in a table the comparison is the point of the figure.
fragment_length_caption <- function(fraglen, per_length = FALSE) {
  s <- fraglen$summary; i <- fraglen$in_silico$statistics
  if (is.null(s)) return("single-end run: no fragment length is measurable")

  rows <- data.frame(
    what   = c("", "observed", "in-silico digest"),
    median = c("median", format(s$median), format(i$median)),
    iqr    = c("IQR", paste0(s$q25, "-", s$q75), paste0(i$q25, "-", i$q75)),
    stringsAsFactors = FALSE)
  pad <- function(x) formatC(x, width = max(nchar(x)), flag = "-")
  lines <- paste0(pad(rows$what), "   ", pad(rows$median), "   ", pad(rows$iqr))

  paste(c(lines,
          if (per_length) NULL else
            c("", paste0("the digest was published as size classes only, so it is",
                         " drawn one block per class"))),
        collapse = "\n")
}

#' Is a fragment length measurable for this run?
#'
#' Only a paired-end run has one: a single mate gives an alignment start, not
#' an insert. The pipeline says so by writing `statistics: null` into the
#' fragment-length file, and that is the signal used here rather than a setting
#' the report would have to be told separately.
has_fragment_lengths <- function(fraglen) {
  !is.null(fraglen) && !is.null(fraglen$summary) && nrow(fraglen$observed) > 0
}

#' Fragments routed to each reference, for a multi-genome run.
plot_genome_split <- function(split, title = NULL) {
  split$fraction <- split$reads / sum(split$reads)
  split$genome <- stats::reorder(split$genome, -split$reads)

  ggplot2::ggplot(split, ggplot2::aes(x = .data$genome, y = .data$reads,
                                      fill = .data$genome == "undetermined")) +
    ggplot2::geom_col(width = 0.7) +
    ggplot2::geom_text(
      ggplot2::aes(label = paste0(label_counts()(.data$reads), "\n",
                                  scales::percent(.data$fraction, accuracy = 0.1))),
      vjust = -0.3, lineheight = 0.95, size = theme_spec()$base_size / .pt * 0.85) +
    # A named reference is signal; the undetermined pool is what did not fit,
    # and reads as background rather than as another genome.
    ggplot2::scale_fill_manual(values = c(`FALSE` = ACCENT_COLOUR, `TRUE` = "grey35"),
                               guide = "none") +
    ggplot2::scale_y_continuous(expand = expand_for_labels(0.18), labels = label_counts()) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(title = title, x = NULL, y = "fragments") +
    mabid_theme()
}

#' Counted fragments per epitope pair, one row per sample and pair.
#'
#' From `readstats.csv`, which counts fragments (one record per pair) and keeps
#' the sample, rather than from the tag statistics, which count records -- two
#' per fragment in paired-end mode -- and only per library. `unique_reads` is
#' the counted fragment: complete barcode, aligned, past QC and MAPQ, not a
#' duplicate.
epitope_pair_counts <- function(readstats) {
  d <- data.table::as.data.table(readstats)
  agg <- d[, list(reads = sum(unique_reads)), by = c("sample", "epitope1", "epitope2")]
  as.data.frame(agg[agg$reads > 0, ])
}

#' The same table from a library's tag statistics, for a run without
#' readstats. It has no sample, and counts records rather than fragments.
tagstats_pair_counts <- function(tagstats) {
  d <- tagstats$detail[tagstats$detail$outcome == "pass", , drop = FALSE]
  if (!nrow(d)) return(NULL)
  d <- stats::aggregate(reads ~ epitope1 + epitope2, d, sum)
  d$sample <- tagstats$library
  d
}

#' The epitopes of a pair table in plotting order, most counted first, so the
#' tabs of one library share an order.
pair_epitopes <- function(pairs) {
  long <- rbind(data.frame(epitope = pairs$epitope1, reads = pairs$reads),
                data.frame(epitope = pairs$epitope2, reads = pairs$reads))
  long <- long[!long$epitope %in% c("None", "RNA"), , drop = FALSE]
  totals <- tapply(long$reads, long$epitope, sum)
  names(sort(totals, decreasing = TRUE))
}

#' Which epitope pairs the two DPM ligations produced.
#'
#' The matrix is deliberately not symmetrised: which DPM ligated first is an
#' observation, and `H3K27ac_H3K4me1` is a different event from
#' `H3K4me1_H3K27ac`. A strong diagonal is homotone signal; off-diagonal mass
#' is co-occurrence.
#'
#' @param pairs a table from [epitope_pair_counts()] (or a tagstats list).
#' @param epitopes axis order; sibling tabs pass the same one.
#' @param fill_max top of the colour scale; sibling tabs pass the same one so
#'   a colour means the same share in each.
plot_epitope_pair_matrix <- function(pairs, epitopes = NULL, fill_max = NULL, title = NULL) {
  if (!is.null(pairs$detail)) pairs <- tagstats_pair_counts(pairs)
  if (is.null(pairs)) return(NULL)
  d <- stats::aggregate(reads ~ epitope1 + epitope2, pairs, sum)
  d <- d[!d$epitope1 %in% c("None", "RNA") & !d$epitope2 %in% c("None", "RNA"), , drop = FALSE]
  if (!nrow(d)) return(NULL)
  d$fraction <- d$reads / sum(d$reads)
  # Both axes in the same order, so the homotone diagonal runs from the
  # bottom-left corner to the top-right one. Sorted alphabetically: the order
  # is for finding an epitope, and the diagonal carries the comparison.
  levels_e <- sort(epitopes %||% unique(c(d$epitope1, d$epitope2)))
  d <- d[d$epitope1 %in% levels_e & d$epitope2 %in% levels_e, , drop = FALSE]
  d$epitope1 <- factor(d$epitope1, levels = levels_e)
  d$epitope2 <- factor(d$epitope2, levels = levels_e)
  fill_max <- fill_max %||% max(d$fraction)

  ggplot2::ggplot(d, ggplot2::aes(x = .data$epitope1, y = .data$epitope2, fill = .data$fraction)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.4) +
    ggplot2::geom_text(ggplot2::aes(label = scales::percent(.data$fraction, accuracy = 0.1),
                                    colour = .data$fraction > fill_max * 0.6),
                       size = theme_spec()$base_size / .pt * 0.75) +
    ggplot2::scale_colour_manual(values = c(`FALSE` = "grey20", `TRUE` = "white"),
                                 guide = "none") +
    ggplot2::scale_fill_gradientn(colours = SEQUENTIAL_RAMP, limits = c(0, fill_max),
                                  labels = pad_labels(label_pct()),
                                  name = "of counted\nfragments") +
    # A discrete scale pads by 0.6 of a tile at each end, which on a matrix
    # reads as a margin between the data and its frame. The limits keep an
    # epitope one sample lacks as an empty row rather than a smaller matrix.
    ggplot2::scale_x_discrete(limits = levels_e, expand = c(0, 0)) +
    ggplot2::scale_y_discrete(limits = levels_e, expand = c(0, 0)) +
    ggplot2::coord_fixed() +
    ggplot2::labs(title = title, x = "epitope of the first ligation (R1 DPM)",
                  y = "epitope of the second ligation (R2 DPM)") +
    mabid_theme() +
    ggplot2::theme(panel.grid = ggplot2::element_blank()) +
    rotate_x(45)
}

#' Per-epitope ligation events among the counted fragments, by ligation class.
#'
#' @param pairs a table from [epitope_pair_counts()] (or a tagstats list).
#' @param epitopes bar order; sibling tabs pass the same one.
plot_epitope_fractions <- function(pairs, epitopes = NULL, title = NULL) {
  if (!is.null(pairs$detail)) pairs <- tagstats_pair_counts(pairs)
  if (is.null(pairs) || !nrow(pairs)) return(NULL)
  d <- pairs
  d$class <- ligation_class(d$epitope1, d$epitope2)
  long <- rbind(
    data.frame(epitope = d$epitope1, class = d$class, reads = d$reads),
    data.frame(epitope = d$epitope2, class = d$class, reads = d$reads))
  long <- long[long$epitope != "None", , drop = FALSE]
  if (!nrow(long)) return(NULL)
  agg <- stats::aggregate(reads ~ epitope + class, long, sum)
  order_e <- epitopes %||% pair_epitopes(pairs)
  order_e <- c(order_e, setdiff(unique(agg$epitope), order_e))
  agg$epitope <- factor(agg$epitope, levels = order_e)

  ggplot2::ggplot(agg, ggplot2::aes(x = .data$epitope, y = .data$reads, fill = .data$epitope,
                                    alpha = .data$class)) +
    ggplot2::geom_col(width = 0.75) +
    scale_fill_epitope(order_e, guide = "none") +
    ggplot2::scale_x_discrete(limits = order_e) +
    # Homotone and heterotone always have a key, so the legend -- and with it
    # the panel -- keeps its width in a sample tab that lacks one of them.
    ggplot2::scale_alpha_manual(values = c(homotone = 1, heterotone = 0.55,
                                           `one ligation` = 0.3, RNA = 1), name = NULL,
                                limits = union(c("homotone", "heterotone"),
                                               as.character(unique(agg$class)))) +
    # The legend keys would otherwise take the fill of whichever epitope drew
    # last and read as six identical swatches.
    ggplot2::guides(alpha = ggplot2::guide_legend(
      override.aes = list(fill = "grey25"))) +
    # Each tab has its own count range; padded labels keep the panel still.
    ggplot2::scale_y_continuous(expand = expansion_zero(), labels = pad_labels(label_counts())) +
    ggplot2::labs(title = title, x = NULL, y = "counted ligation events",
                  caption = "each fragment contributes two ligation events, one per DPM") +
    mabid_theme() + rotate_x(45)
}

#' Per-sample read accounting, from the epitope-split statistics.
#'
#' Two panels, because the file holds two quantities in different units and
#' stacking them together would be wrong:
#'
#'   rejected rows  are RECORDS the splitter wrote nowhere, attributed to the
#'                  sample and epitope pair the record carried. Exact, and they
#'                  sum to the run total in the file's header.
#'   unique_reads   are records WRITTEN, one per ligation event, so a counted
#'                  fragment appears once for each epitope its `ep` names. The
#'                  three ligation views overlap by construction
#'                  (`all` = `homotone` + `heterotone`), so only one view can
#'                  be summed at a time.
#'
#' @param ligation which ligation view the counted panel uses.
plot_sample_outcomes <- function(split_epitope, normalise = FALSE, ligation = "all",
                                 title = NULL) {
  rows <- data.table::as.data.table(split_epitope$rows)

  rejected <- rows[grepl("^rejected", rows$metric), ]
  p1 <- NULL
  if (nrow(rejected)) {
  rejected$reason <- sub("^rejected>(qcfail>)?", "", rejected$metric)
  agg <- stats::aggregate(reads ~ sample + reason, rejected, sum)
  order_reason <- c("duplicate", "mate_not_counted", "low_mapq", "below_mapq",
                    "no_motif_nearby", "barcode_incomplete", "umi_missing",
                    "no_gene", "unmapped", "secondary_or_supplementary")
  agg$reason <- factor(agg$reason, levels = rev(intersect(order_reason, agg$reason)))
  palette <- c(mate_not_counted = "#C7E9C0", secondary_or_supplementary = "grey80",
               below_mapq = "#FDBF6F", QC_PALETTE)

  p1 <- ggplot2::ggplot(agg, ggplot2::aes(x = .data$sample, y = .data$reads,
                                          fill = .data$reason)) +
    ggplot2::geom_col(position = if (normalise) "fill" else "stack", width = 0.75) +
    # The reasons are the pipeline's field names; underscores belong in a tag,
    # not in a legend. Relabelled at the scale so the palette still keys on the
    # original names.
    ggplot2::scale_fill_manual(values = palette, name = NULL,
                               breaks = rev(levels(agg$reason)),
                               labels = function(x) gsub("_", " ", x)) +
    ggplot2::scale_y_continuous(
      expand = expansion_zero(),
      # Counts on one tab and percentages on the other: padded to the same
      # width so the panel does not move when the reader switches.
      labels = pad_labels(if (normalise) label_pct() else label_counts())) +
    ggplot2::labs(x = NULL, subtitle = "alignment records written nowhere",
                  y = if (normalise) "of rejected records" else "alignment records") +
    mabid_theme() + rotate_x(45)
  }

  counted <- rows[rows$metric == "unique_reads" & rows$ligation_mode == ligation, ]
  # `epitope` is the pair (`H3K27ac_H3K4me1`); coloured by its first epitope.
  counted$epitope_first <- sub("_.*$", "", counted$epitope)
  agg2 <- stats::aggregate(reads ~ sample + epitope_first, counted, sum)

  p2 <- ggplot2::ggplot(agg2, ggplot2::aes(x = .data$sample, y = .data$reads,
                                           fill = .data$epitope_first)) +
    ggplot2::geom_col(position = if (normalise) "fill" else "stack", width = 0.75) +
    scale_fill_epitope(unique(agg2$epitope_first), name = NULL) +
    ggplot2::scale_y_continuous(
      expand = expansion_zero(),
      # Counts on one tab and percentages on the other: padded to the same
      # width so the panel does not move when the reader switches.
      labels = pad_labels(if (normalise) label_pct() else label_counts())) +
    ggplot2::labs(x = NULL, subtitle = paste0("counted ligation events (", ligation, ")"),
                  y = if (normalise) "of counted events" else "ligation events") +
    mabid_theme() + rotate_x(45)

  if (is.null(p1)) {
    return(p2 + ggplot2::labs(
      title = title,
      caption = "this run predates the per-sample rejection accounting"))
  }
  (p1 | p2) + patchwork::plot_annotation(
    title = title,
    caption = paste0("left: alignment records, exact. right: ligation events -- a fragment ",
                     "contributes one event per epitope in its `ep` pair"),
    theme = mabid_theme())
}

#' How the aligner placed each fragment's two mates.
#'
#' The `pairs>*` counters partition every record exactly -- cis + trans +
#' single is the library's record count -- and nothing else in the report uses
#' them, although they are what the cis rescue below operates on. A trans
#' fraction well above a percent or two on a good assembly means either
#' religation during ligation (the Hi-C-like events the assay produces) or a
#' placement problem the rescue may be able to undo.
plot_mate_topology <- function(tagstats, title = NULL) {
  get <- function(name) stat_value(tagstats$totals, name)
  d <- data.frame(
    topology = c("cis", "trans", "single"),
    reads = c(get("pairs>cis"), get("pairs>trans"), get("pairs>single")),
    stringsAsFactors = FALSE)
  d <- d[d$reads > 0, , drop = FALSE]
  if (!nrow(d)) return(NULL)
  d$fraction <- d$reads / sum(d$reads)
  d$topology <- factor(d$topology, levels = rev(c("cis", "trans", "single")))

  rescued <- get("pairs>cis>rescued>tie") + get("pairs>cis>rescued>better")
  caption <- paste0(
    "cis: both mates on one contig.  trans: the aligner put them on two.  ",
    "single: only one mate was mapped.",
    if (rescued > 0) paste0("\n", label_counts()(rescued),
                            " of the cis records were placed there by the ",
                            "rescue rather than by the aligner.") else "")

  ggplot2::ggplot(d, ggplot2::aes(x = .data$topology, y = .data$fraction,
                                  fill = .data$topology)) +
    ggplot2::geom_col(width = 0.7) +
    ggplot2::geom_text(
      ggplot2::aes(label = paste0(label_counts()(.data$reads), "   ",
                                  scales::percent(.data$fraction, accuracy = 0.1))),
      hjust = -0.1, size = theme_spec()$base_size / .pt * 0.85) +
    ggplot2::scale_fill_manual(
      values = c(cis = ACCENT_COLOUR, trans = "#B2182B", single = "grey55"),
      guide = "none") +
    ggplot2::coord_flip(clip = "off") +
    # The expansion is headroom for the value labels, not data: without an
    # explicit break set the axis advertises 125%, which no fraction reaches.
    ggplot2::scale_y_continuous(limits = c(0, 1), expand = expand_for_labels(0.3),
                                breaks = seq(0, 1, by = 0.25), labels = label_pct()) +
    ggplot2::labs(title = title, x = NULL, y = "of records",
                  caption = wrap_text(caption, 110)) +
    mabid_theme()
}

#' What the cis rescue did, when it was switched on.
#'
#' Drawn as a flow rather than as a bar chart, because the counters are a
#' funnel and the question a reader has is "of the pairs that were considered,
#' where did each one end up" -- which a set of independent bars cannot answer.
#'
#' Two identities hold in the pipeline's counters and the flow relies on them:
#'
#'     candidate_trans_pairs = cis_reading_found + no_free_cis_reading
#'     cis_reading_found     = accepted_tie + accepted_better + rejected_low_margin
#'
#' Where they do not, the difference is
#' shown as an `unaccounted` node rather than silently absorbed, so the diagram
#' never implies a precision the numbers do not have.
sankey_cis_rescue <- function(rescue) {
  get <- function(name) {
    v <- rescue$count[rescue$metric == name]
    if (!length(v)) 0 else as.numeric(v[1])
  }
  candidates <- get("candidate_trans_pairs")
  if (!candidates) return(NULL)

  found <- get("cis_reading_found")
  none <- get("no_free_cis_reading")
  links <- data.frame(
    from_stage = "trans-looking pairs",
    from = "considered",
    to_stage = "is there a cis reading?",
    to = c("cis reading found", "no cis reading"),
    value = c(found, none),
    stringsAsFactors = FALSE
  )
  residual <- candidates - found - none
  if (residual > 0) {
    links <- rbind(links, data.frame(
      from_stage = "trans-looking pairs", from = "considered",
      to_stage = "is there a cis reading?", to = "unaccounted", value = residual))
  }

  outcomes <- c(`moved (tie)` = get("accepted_tie"),
                `moved (better)` = get("accepted_better"),
                `margin too small` = get("rejected_low_margin"))
  gap <- found - sum(outcomes)
  if (gap > 0) outcomes <- c(outcomes, unaccounted = gap)
  outcomes <- outcomes[outcomes > 0]
  if (length(outcomes)) {
    links <- rbind(links, data.frame(
      from_stage = "is there a cis reading?", from = "cis reading found",
      to_stage = "outcome", to = names(outcomes), value = unname(outcomes),
      stringsAsFactors = FALSE))
  }
  links[links$value > 0, , drop = FALSE]
}

CIS_RESCUE_PALETTE <- c(
  considered          = "grey25",
  `cis reading found` = "#4D7FA8",
  `no cis reading`    = "grey65",
  `moved (tie)`       = "#1B7837",
  `moved (better)`    = "#5AAE61",
  `margin too small`  = "#F1A340",
  unaccounted         = "grey80"
)

plot_cis_rescue <- function(rescue, title = NULL) {
  if (is.null(rescue)) return(NULL)
  links <- sankey_cis_rescue(rescue)
  if (is.null(links) || !nrow(links)) return(NULL)

  get <- function(name) {
    v <- rescue$count[rescue$metric == name]
    if (!length(v)) NA_real_ else as.numeric(v[1])
  }
  # Record-level counters, which do not divide the pair-level flow above:
  # a moved pair tags both of its mates, so they are quoted rather than drawn.
  notes <- c(
    tagged = get("tagged"),
    relocated = get("relocated"),
    `relocated, counted mate` = get("relocated_counted_mate"),
    `dropped, stale alignment` = get("dropped_stale_alignment"))
  notes <- notes[!is.na(notes)]
  caption <- wrap_text(paste0(
    "records rather than pairs, so they do not divide the flow above: ",
    paste(paste0(names(notes), " ", label_counts()(unname(notes))), collapse = ",  ")),
    110)

  plot_sankey(
    sankey_layout(links), palette = CIS_RESCUE_PALETTE,
    # Few enough nodes that every one can carry its number, including the
    # `better` outcome, which is a fraction of a percent and is the interesting
    # one -- it is the aligner's primary being wrong rather than merely tied.
    label_min_frac = 0,
    title = title,
    subtitle = paste0("of ", label_counts()(get("candidate_trans_pairs")),
                      " pairs the aligner placed on two contigs")) +
    ggplot2::labs(caption = caption)
}

#' Ligations in the tile matrices, one row per epitope.
#'
#' The pipeline writes one matrix per epitope and ligation view, across every
#' sample, so the views of one epitope belong side by side in one row rather
#' than in a row each. Counts are ligations: a homotone fragment counts twice
#' for its epitope, which is the unit the matrices hold. With a homotone view,
#' the homotone share says how much of an epitope's signal both ends agree on.
matrix_epitope_table <- function(tiles) {
  if (is.null(tiles) || !nrow(tiles)) return(NULL)
  d <- data.table::as.data.table(tiles)[, list(counts = sum(as.numeric(counts))),
                                         by = c("epitope", "ligation")]
  views <- intersect(c("all", "homotone", "heterotone"), unique(d$ligation))
  wide <- data.table::dcast(d, epitope ~ ligation, value.var = "counts")
  out <- data.frame(epitope = wide$epitope, check.names = FALSE)
  for (v in views) out[[v]] <- label_exact()(wide[[v]])
  if (all(c("all", "homotone") %in% views)) {
    out[["homotone share"]] <- scales::percent(wide$homotone / wide$all, accuracy = 0.1)
  }
  out <- out[order(tolower(out$epitope)), , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' What each sample and epitope put into the outputs, as one grid.
#'
#' Replaces a table with a row per file: the eye finds a thin sample or a weak
#' epitope in a grid far faster than in thirty-six rows of numbers. `value` is
#' drawn on a log colour scale, since epitopes differ by an order of
#' magnitude, and every tile carries its number.
plot_output_grid <- function(d, value, unit, title = NULL, caption = NULL) {
  if (is.null(d) || !nrow(d)) return(NULL)
  d <- data.table::as.data.table(d)
  d$value <- as.numeric(d[[value]])
  d$sample[is.na(d$sample)] <- "all samples"
  views <- intersect(c("all", "homotone", "heterotone"), unique(d$ligation))
  d$ligation <- factor(d$ligation, levels = views)
  d$epitope <- factor(d$epitope, levels = rev(sort(unique(d$epitope))))
  d$label <- label_counts(accuracy = 0.1)(d$value)
  # White text on the dark end of the scale, black on the light end.
  shade <- log10(pmax(d$value, 1))
  d$dark <- shade > stats::median(range(shade))

  ggplot2::ggplot(d, ggplot2::aes(x = .data$sample, y = .data$epitope, fill = .data$value)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.6) +
    ggplot2::geom_text(ggplot2::aes(label = .data$label, colour = .data$dark),
                       size = theme_spec()$base_size / .pt * 0.8, show.legend = FALSE) +
    ggplot2::scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black"), guide = "none") +
    ggplot2::scale_fill_gradient(low = "#E3F5FC", high = ACCENT_DARK, trans = "log10",
                                 labels = label_counts(), name = unit) +
    ggplot2::facet_wrap(~ ligation, nrow = 1) +
    ggplot2::scale_x_discrete(expand = c(0, 0)) +
    ggplot2::scale_y_discrete(expand = c(0, 0)) +
    ggplot2::labs(title = title, x = NULL, y = NULL, caption = caption) +
    mabid_theme() + auto_rotate_x(unique(d$sample), panel_width_pt = 250) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(),
                   panel.border = ggplot2::element_blank(),
                   legend.key.height = grid::unit(1.2, "cm"))
}
