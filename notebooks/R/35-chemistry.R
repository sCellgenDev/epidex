# Cut-site chemistry: where a read starts relative to the restriction site it
# was assigned, and which motif that site matched.
#
# A correctly placed MAbID read starts AT an AluI or HpyCH4V site, because that
# is how the fragment was made. `oD` is the distance from the read to the site
# the tagger gave it, so the shape of its distribution is the most direct
# evidence there is that the reads are where the chemistry says they should be
# -- and the `motif_upstream` / `motif_downstream` window is what turns a read
# that misses into a `no_motif_nearby` rejection.

#' Distance from a read to its assigned cut site.
#'
#' Split by mate, which is the comparison that matters: R1 and R2 have
#' different adapter clips, and `adapter_clip_length` is exact for R1 but
#' derived for R2. A distribution centred on 0 says the clip is right; one
#' sitting at +1..+4 says R2's clip is a few bases short, which is exactly the
#' case `nextflow.config` warns about on a new kit.
#'
#' @param od the `od_histogram` table.
#' @param by optional column to facet within each mate -- `"sample"` to check
#'   whether one library is misplaced, NULL to pool them.
#' @param window the `motif_upstream`/`motif_downstream` pair the tagger used,
#'   which is also the range this histogram covers.
#' @param within share of the reads that reached the cut-site check and found
#'   a site inside that window; it cannot be computed from this table, whose
#'   reads are the ones that did.
plot_cut_site_offsets <- function(od, by = NULL, title = NULL,
                                  window = NULL, within = NA_real_) {
  if (is.null(od) || !nrow(od)) return(NULL)
  d <- data.table::as.data.table(od)
  group <- c("mate", "motif", "oD", by)
  agg <- d[, list(reads = sum(as.numeric(reads))), by = group]
  # A fraction within each motif, not across them. This figure asks where a
  # motif's reads sit relative to their site, so each motif's points should
  # add to 100% on their own; how the reads divide between the two motifs is
  # the stacked bars' question, and sharing a denominator here made the two
  # curves look like halves of one distribution.
  totals <- agg[, list(total = sum(reads)), by = c("mate", "motif", by)]
  agg <- merge(agg, totals, by = c("mate", "motif", by), sort = FALSE)
  agg$fraction <- agg$reads / agg$total

  # The count at 0 belongs in the panel rather than in the caption: it is the
  # number the figure exists to report, and it is per motif. One block per
  # facet, in the empty top-left corner, so the two motifs can be read against
  # each other without hunting for the points they label.
  zero <- agg[agg$oD == 0, ]
  if (nrow(zero)) {
    zero <- zero[order(zero$motif), ]
    # Set in the report's sans face, so the columns are aligned with figure
    # spaces (U+2007, the width of a digit, which Helvetica and Arial draw at
    # one fixed width): the motifs are the same four letters, and numbers
    # padded to one digit count end at one x.
    figure_pad <- function(x) {
      w <- max(nchar(x))
      paste0(strrep("\u2007", w - nchar(x)), x)
    }
    zero$line <- paste0(zero$motif, "   ",
                        figure_pad(scales::percent(zero$fraction, accuracy = 0.1)), "   ",
                        figure_pad(label_counts()(zero$reads)))
    corner <- zero[, list(label = paste(.SD$line, collapse = "\n")),
                   by = c("mate", by), .SDcols = "line"]
  } else {
    corner <- NULL
  }

  # A healthy run puts ~99% of its reads at exactly 0, which on a linear axis
  # is one bar and nothing else. The interesting part is the tail -- a shifted
  # mode at +1..+4 is the signature of an R2 adapter clip a few bases short --
  # and only a log axis shows the spike and the tail in one figure. Bars are
  # dodged rather than stacked, because stacked bars on a log axis would put a
  # segment's top at a value that is not its own.
  # Drawn as a lollipop rather than as bars. A bar's baseline is y = 0, which
  # on a log axis is -Inf: ggplot clamps it to the panel and every bar then
  # hangs from the top of the plot. A segment from an explicit floor is the
  # same reading without that artefact.
  floor <- min(agg$fraction[agg$fraction > 0], na.rm = TRUE) / 2
  dodge <- ggplot2::position_dodge(width = 0.6)

  # Room above the spike for the corner block, with the axis stopping at 100%:
  # a share cannot exceed it, and letting the expansion run past it printed
  # tick labels like "1 000%".
  top_expand <- if (is.null(corner)) 0.08 else 0.02
  top_limit <- if (is.null(corner)) NA else 1

  p <- ggplot2::ggplot(agg, ggplot2::aes(x = .data$oD, y = .data$fraction,
                                         colour = .data$motif)) +
    # Black rather than the callout colour: the motif colours already carry
    # meaning here, and a coloured rule reads as a third series.
    ggplot2::geom_vline(xintercept = 0, linetype = 2, linewidth = 0.3,
                        colour = "black") +
    ggplot2::geom_linerange(ggplot2::aes(ymin = floor, ymax = .data$fraction),
                            position = dodge, linewidth = 0.6) +
    ggplot2::geom_point(position = dodge, size = 1.4) +
    ggplot2::scale_colour_manual(values = MOTIF_PALETTE, name = "motif") +
    ggplot2::scale_x_continuous(breaks = scales::breaks_width(2)) +
    ggplot2::scale_y_log10(labels = label_pct_decade(),
                           limits = c(floor, top_limit),
                           expand = ggplot2::expansion(mult = c(0, top_expand))) +
    ggplot2::annotation_logticks(sides = "l", linewidth = 0.2,
                                 short = grid::unit(1, "pt"),
                                 mid = grid::unit(2, "pt"),
                                 long = grid::unit(3, "pt")) +
    ggplot2::labs(title = title, x = "distance from the read to its cut site (bp)",
                  y = "share of that motif's reads (log scale)",
                  subtitle = if (is.na(within)) NULL else wrap_text(paste0(
                    scales::percent(within, accuracy = 0.1),
                    " of the reads that reached the cut-site check found a site ",
                    "inside the window", if (is.null(window)) "" else paste0(
                      " (-", window[1], " to +", window[2], " bp)"),
                    "; the rest were rejected as no_motif_nearby and are not here"),
                    100),
                  caption = wrap_text(paste0(
                    "each motif is a share of its own reads, so the two curves ",
                    "are comparable whatever the digest balance; the block ",
                    "gives the share and the count at oD 0. A mode away ",
                    "from 0 means the mate's adapter clip is off by that many ",
                    "bases. The window is set by motif_upstream and ",
                    "motif_downstream", if (is.null(window)) "" else paste0(
                      ", here -", window[1], " to +", window[2], " bp"),
                    "; a read falling outside it is rejected as no_motif_nearby ",
                    "and is not in this figure."), 110)) +
    mabid_theme()

  if (!is.null(corner)) {
    p <- p + ggplot2::geom_text(
      data = corner, inherit.aes = FALSE,
      ggplot2::aes(x = -Inf, y = Inf, label = .data$label),
      hjust = -0.05, vjust = 1.15, lineheight = 1.05,
      size = theme_spec()$base_size / .pt * 0.75, colour = "grey20")
  }

  if (is.null(by)) {
    p + ggplot2::facet_grid(rows = ggplot2::vars(.data$mate))
  } else {
    p + ggplot2::facet_grid(rows = ggplot2::vars(.data$mate),
                            cols = ggplot2::vars(.data[[by]]))
  }
}

#' The two restriction motifs, in the counted reads and in the rejected ones.
#'
#' AluI and HpyCH4V are used together, so a roughly even split is what a
#' complete double digest looks like; a lopsided one means one enzyme
#' underperformed. `none` is the reads for which no site was found at all, and
#' is the same population the tagger rejects as `no_motif_nearby`.
MOTIF_PALETTE <- c(AGCT = "#00ADEF", TGCA = "#F1A340", none = "grey60")

#' What the cut-site check made of each sample's reads.
#'
#' `motif` is `none` for two quite different populations: reads that were
#' looked at and had no site inside the window, and reads that never reached
#' the check because they had already been rejected -- no barcode, low MAPQ.
#' Drawing both as "no site found" makes a digest look far worse than it is:
#' on a single-cell test library that category is 37% of reads, of which only 3.6% is a
#' genuine miss. They are split here, and the caption gives the balance among
#' the reads that were actually checked.
MOTIF_UNCHECKED <- "not checked"
MOTIF_NO_SITE   <- "no site in window"

motif_category <- function(motif, verdict) {
  real <- motif %in% setdiff(names(MOTIF_PALETTE), "none")
  ifelse(real, motif,
         ifelse(verdict == "no_motif_nearby", MOTIF_NO_SITE, MOTIF_UNCHECKED))
}

motif_category_palette <- function() {
  c(MOTIF_PALETTE[setdiff(names(MOTIF_PALETTE), "none")],
    stats::setNames(c("grey55", "grey80"), c(MOTIF_NO_SITE, MOTIF_UNCHECKED)))
}

plot_motif_balance <- function(motifs, title = NULL) {
  if (is.null(motifs) || !nrow(motifs)) return(NULL)
  d <- data.table::as.data.table(motifs)
  d$category <- motif_category(d$motif, d$verdict)
  agg <- d[, list(reads = sum(as.numeric(reads))), by = c("sample", "category")]
  agg <- agg[, fraction := reads / sum(reads), by = "sample"]
  levels_here <- names(motif_category_palette())
  agg$category <- factor(agg$category, levels = levels_here)

  checked <- d[d$category != MOTIF_UNCHECKED,
               list(reads = sum(as.numeric(reads))), by = "category"]
  balance <- if (nrow(checked)) paste0(
    "; of the reads that were checked, ",
    paste(sprintf("%s %s", checked$category,
                  scales::percent(checked$reads / sum(checked$reads), accuracy = 0.1)),
          collapse = ", ")) else ""

  ggplot2::ggplot(agg, ggplot2::aes(x = .data$sample, y = .data$fraction,
                                    fill = .data$category)) +
    ggplot2::geom_col(width = 0.7) +
    # White on the light grey of `not checked` is unreadable, so the label
    # takes its colour from the segment it sits on.
    ggplot2::geom_text(
      data = agg[agg$fraction >= 0.04, ],
      ggplot2::aes(label = scales::percent(.data$fraction, accuracy = 0.1),
                   colour = .data$category == MOTIF_UNCHECKED),
      position = ggplot2::position_stack(vjust = 0.5),
      size = theme_spec()$base_size / .pt * 0.8, show.legend = FALSE) +
    ggplot2::scale_colour_manual(values = c(`TRUE` = "grey20", `FALSE` = "white"),
                                 guide = "none") +
    ggplot2::scale_fill_manual(values = motif_category_palette(), name = NULL,
                               drop = FALSE,
                               labels = c(AGCT = "AGCT (AluI)",
                                          TGCA = "TGCA (HpyCH4V)",
                                          stats::setNames(
                                            c(MOTIF_NO_SITE, MOTIF_UNCHECKED),
                                            c(MOTIF_NO_SITE, MOTIF_UNCHECKED)))) +
    ggplot2::scale_y_continuous(expand = expansion_zero(), labels = label_pct()) +
    ggplot2::labs(title = title, x = NULL, y = "share of reads",
                  caption = paste0("the two enzymes are used together, so an even ",
                                   "split is a complete double digest", balance)) +
    mabid_theme() + auto_rotate_x(agg$sample, panel_width_pt = 200) +
    ggplot2::theme(legend.position = "bottom")
}

#' The key of plot_motif_balance as a table: colour, category, reads, meaning.
motif_balance_table <- function(motifs) {
  if (is.null(motifs) || !nrow(motifs)) return(NULL)
  d <- data.table::as.data.table(motifs)
  d$category <- motif_category(d$motif, d$verdict)
  agg <- d[, list(reads = sum(as.numeric(reads))), by = "category"]
  pal <- motif_category_palette()
  explain <- c(
    AGCT = "The read starts at an AluI site (AG^CT), inside the motif window.",
    TGCA = "The read starts at an HpyCH4V site (TG^CA), inside the motif window.",
    stats::setNames(c(
      paste0("Checked, but no site within motif_upstream/motif_downstream of the ",
             "read start: rejected as no motif nearby."),
      paste0("Rejected before the cut-site check (incomplete barcode, low MAPQ, ",
             "unmapped); says nothing about the digest.")),
      c(MOTIF_NO_SITE, MOTIF_UNCHECKED)))
  agg <- agg[match(intersect(names(pal), agg$category), agg$category), ]
  legend_table(colour = pal[agg$category],
               category = c(AGCT = "AGCT (AluI)", TGCA = "TGCA (HpyCH4V)",
                            stats::setNames(c(MOTIF_NO_SITE, MOTIF_UNCHECKED),
                                            c(MOTIF_NO_SITE, MOTIF_UNCHECKED)))[agg$category],
               reads = agg$reads, explanation = explain[agg$category])
}

#' What each verdict of the read-fate check means, for the verdict table.
VERDICT_EXPLANATION <- c(
  pass                 = "Counted: barcode complete, mapped above the MAPQ threshold, at a cut site, not a duplicate.",
  duplicate            = "Same molecule as a read already counted (same cut positions, cell, DPMs).",
  low_mapq             = "Mapped below the MAPQ threshold: the position is not unique enough to trust.",
  no_motif_nearby      = "Checked, and no AluI/HpyCH4V site within the motif window of the read start.",
  mate_no_motif_nearby = "This read had a site; its mate did not, so the pair is rejected.",
  barcode_incomplete   = "One or more barcode slots did not resolve.",
  umi_missing          = "cDNA read without a UMI: a gDNA molecule carried into the cDNA library.",
  no_gene              = "cDNA read outside any annotated gene.",
  splice_evidence      = "Read carries splice evidence.",
  unmapped             = "The aligner placed the read nowhere.",
  not_demultiplexed    = "Barcode not resolved, so never aligned.")

#' The key of plot_motif_verdicts as a table, with reads per verdict over all
#' motifs.
motif_verdict_table <- function(motifs) {
  if (is.null(motifs) || !nrow(motifs)) return(NULL)
  d <- data.table::as.data.table(motifs)
  agg <- d[, list(reads = sum(as.numeric(reads))), by = "verdict"]
  order_verdict <- c(intersect(names(QC_PALETTE), agg$verdict),
                     sort(setdiff(agg$verdict, names(QC_PALETTE))))
  agg <- agg[match(order_verdict, agg$verdict), ]
  colour <- QC_PALETTE[agg$verdict]
  colour[is.na(colour)] <- "grey40"
  explain <- VERDICT_EXPLANATION[agg$verdict]
  explain[is.na(explain)] <- ""
  legend_table(colour = colour, category = gsub("_", " ", agg$verdict),
               reads = agg$reads, explanation = explain)
}

#' A figure key as an HTML table: a colour swatch, the category, its reads and
#' share, and what it means.
legend_table <- function(colour, category, reads, explanation) {
  hex <- vapply(colour, function(c) {
    v <- grDevices::col2rgb(c)
    sprintf("#%02X%02X%02X", v[1], v[2], v[3])
  }, character(1))
  swatch <- sprintf(paste0("<span style=\"display:inline-block;width:1.1em;height:1.1em;",
                           "border:1px solid #888;background:%s;vertical-align:middle\"></span>"),
                    hex)
  data.frame(Colour = swatch, Category = unname(category),
             Reads = label_exact()(reads),
             Share = scales::percent(reads / sum(reads), accuracy = 0.1),
             Explanation = unname(explanation), check.names = FALSE)
}

#' Print a legend_table() in an asis chunk.
print_legend_table <- function(tab) {
  if (is.null(tab) || !nrow(tab)) return(invisible())
  cat("\n\n", knitr::kable(tab, format = "html", escape = FALSE, row.names = FALSE,
                            align = c("c", "l", "r", "r", "l"),
                            table.attr = "class=\"table table-condensed legend-table\""),
      "\n\n", sep = "")
}

#' Which verdict the reads of each motif received.
#'
#' Separates a digestion problem from a mapping one: reads that found a site
#' and still failed did so for a reason that has nothing to do with the
#' chemistry.
plot_motif_verdicts <- function(motifs, title = NULL) {
  if (is.null(motifs) || !nrow(motifs)) return(NULL)
  d <- data.table::as.data.table(motifs)
  agg <- d[, list(reads = sum(as.numeric(reads))), by = c("motif", "verdict")]
  agg <- agg[, fraction := reads / sum(reads), by = "motif"]
  # Every verdict present gets a level: one left out of the order becomes NA
  # and is drawn as an unlabelled grey block, which is how
  # mate_no_motif_nearby and unmapped went missing from this figure.
  present <- unique(agg$verdict)
  order_verdict <- c(intersect(names(QC_PALETTE), present),
                     sort(setdiff(present, names(QC_PALETTE))))
  agg$verdict <- factor(agg$verdict, levels = rev(order_verdict))
  agg$motif <- factor(agg$motif, levels = names(MOTIF_PALETTE))

  ggplot2::ggplot(agg, ggplot2::aes(x = .data$motif, y = .data$fraction,
                                    fill = .data$verdict)) +
    ggplot2::geom_col(width = 0.7) +
    ggplot2::scale_fill_manual(values = QC_PALETTE, na.value = "grey40", name = NULL,
                               breaks = rev(levels(agg$verdict)),
                               labels = function(x) gsub("_", " ", x)) +
    ggplot2::scale_y_continuous(expand = expansion_zero(), labels = label_pct()) +
    ggplot2::labs(title = title, x = "motif the assigned site matched",
                  y = "share of reads with that motif",
                  caption = paste0(
                    "`none` is every read that was never assigned a site; most of ",
                    "them failed before the cut-site check ran")) +
    mabid_theme() +
    ggplot2::theme(legend.position = "bottom")
}
