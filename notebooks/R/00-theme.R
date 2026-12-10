# Theming and palettes shared by every MAbID report.
#
# One theme object drives every panel, including the ComplexHeatmap ones, so a
# preset change moves the whole report rather than the ggplot half of it.

# ---------------------------------------------------------------- presets ----

#' Theming presets.
#'
#' Each preset is a plain list so a report can copy one and override a field
#' without reaching into theme() internals. `base_size` is the body text size
#' in points; everything else scales off it.
MABID_THEME_PRESETS <- list(
  report = list(
    base_size = 9, base_family = "", title_size = 11, strip_size = 9,
    line_width = 0.25, point_size = 0.7, grid = TRUE, panel_border = TRUE,
    legend_position = "right", rasterise_dpi = 300
  ),
  presentation = list(
    base_size = 13, base_family = "", title_size = 16, strip_size = 13,
    line_width = 0.5, point_size = 1.4, grid = TRUE, panel_border = TRUE,
    legend_position = "right", rasterise_dpi = 300
  ),
  print = list(
    base_size = 7, base_family = "", title_size = 8, strip_size = 7,
    line_width = 0.25, point_size = 0.4, grid = FALSE, panel_border = TRUE,
    legend_position = "right", rasterise_dpi = 600
  )
)

#' The preset in force. Set once in the settings chunk with `use_theme()`.
.mabid_theme_env <- new.env(parent = emptyenv())
.mabid_theme_env$preset <- MABID_THEME_PRESETS$report

use_theme <- function(preset = "report", ...) {
  spec <- if (is.character(preset)) {
    if (!preset %in% names(MABID_THEME_PRESETS)) {
      stop("unknown theme preset: ", preset, ". Known: ",
           paste(names(MABID_THEME_PRESETS), collapse = ", "))
    }
    MABID_THEME_PRESETS[[preset]]
  } else {
    preset
  }
  spec <- utils::modifyList(spec, list(...))
  .mabid_theme_env$preset <- spec
  ggplot2::theme_set(mabid_theme())
  invisible(spec)
}

theme_spec <- function() .mabid_theme_env$preset

# ------------------------------------------------------------------ theme ----

#' The report theme.
#'
#' `clip = "off"` is deliberate and applies report-wide: every value label in
#' these plots sits just outside its bar or point, and the default clipping
#' silently eats the topmost one. The margin is generous for the same reason --
#' rotated axis text and right-hand legends are what get cut otherwise.
mabid_theme <- function(base_size = NULL, base_family = NULL) {
  s <- theme_spec()
  base_size <- base_size %||% s$base_size
  base_family <- base_family %||% s$base_family

  ggplot2::theme_bw(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      text              = ggplot2::element_text(colour = "black"),
      plot.title        = ggplot2::element_text(size = s$title_size, hjust = 0,
                                                margin = ggplot2::margin(b = 4)),
      plot.subtitle     = ggplot2::element_text(size = base_size, hjust = 0,
                                                colour = "grey30",
                                                margin = ggplot2::margin(b = 4)),
      plot.caption      = ggplot2::element_text(size = base_size - 1, colour = "grey40",
                                                hjust = 0),
      plot.title.position = "plot",
      plot.caption.position = "plot",
      axis.title.x      = ggplot2::element_text(margin = ggplot2::margin(t = 5)),
      axis.title.y      = ggplot2::element_text(margin = ggplot2::margin(r = 5)),
      axis.text         = ggplot2::element_text(colour = "black"),
      axis.ticks        = ggplot2::element_line(linewidth = s$line_width),
      panel.border      = if (s$panel_border) {
        ggplot2::element_rect(colour = "black", fill = NA, linewidth = s$line_width)
      } else ggplot2::element_blank(),
      panel.grid.major  = if (s$grid) {
        ggplot2::element_line(linewidth = s$line_width, colour = "grey92")
      } else ggplot2::element_blank(),
      panel.grid.minor  = ggplot2::element_blank(),
      strip.background  = ggplot2::element_rect(fill = "grey95", colour = NA),
      strip.text        = ggplot2::element_text(size = s$strip_size, face = "bold",
                                                margin = ggplot2::margin(3, 3, 3, 3)),
      legend.position   = s$legend_position,
      legend.background = ggplot2::element_blank(),
      legend.key        = ggplot2::element_blank(),
      legend.key.size   = grid::unit(base_size + 2, "pt"),
      legend.title      = ggplot2::element_text(size = base_size),
      legend.text       = ggplot2::element_text(size = base_size - 1),
      plot.margin       = ggplot2::margin(6, 12, 6, 6)
    )
}

`%||%` <- function(x, y) if (is.null(x)) y else x

# ----------------------------------------------------------- axis helpers ----

#' Rotate x axis text.
#'
#' The three angles the reports use, with the hjust/vjust that actually keeps
#' the label under its tick. Getting these wrong is the usual cause of labels
#' drifting off-centre, so they are set here once.
rotate_x <- function(angle = 45) {
  stopifnot(angle %in% c(0, 45, 90))
  just <- switch(as.character(angle),
    "0"  = list(hjust = 0.5, vjust = 1),
    "45" = list(hjust = 1,   vjust = 1),
    "90" = list(hjust = 1,   vjust = 0.5))
  ggplot2::theme(axis.text.x = ggplot2::element_text(
    angle = angle, hjust = just$hjust, vjust = just$vjust))
}

#' Rotate x labels only when they would collide.
#'
#' `n` labels of `width` characters need roughly n * width * 0.6 * base_size
#' points of horizontal room; past the panel width they have to turn.
auto_rotate_x <- function(labels, panel_width_pt = 400) {
  labels <- as.character(unique(labels))
  if (!length(labels)) return(rotate_x(0))
  needed <- length(labels) * max(nchar(labels)) * 0.6 * theme_spec()$base_size
  if (needed <= panel_width_pt) rotate_x(0)
  else if (needed <= panel_width_pt * 2.5) rotate_x(45)
  else rotate_x(90)
}

#' Headroom above the tallest bar so a value label is not clipped.
expand_for_labels <- function(mult = 0.12) {
  ggplot2::expansion(mult = c(0, mult))
}

# --------------------------------------------------------------- palettes ----

#' Epitope colours. Kept identical to the previous reports so old and new
#' figures can be laid side by side, extended with the values the new pipeline
#' can emit (`RNA`, `None`, `undetermined`).
EPITOPE_PALETTE <- c(
  H3K4me1      = "#D55E00",
  H3K27ac      = "#E69F00",
  H3K36me3     = "#CC79A7",
  H3K4me3      = "#AA4455",
  H3K27me3     = "#009E73",
  H3K9me3      = "#0072B2",
  LaminB1      = "#9059FC",  # not near-black: has to read on dark, apart from Rpb1
  Rpb1         = "#80029D",
  RNA          = "#56B4E9",
  None         = "grey60",
  Other_DPM    = "grey70",
  undetermined = "grey85"
)

#' Colours for the barcode-resolution and QC categories, shared by the funnel,
#' the sankey and the per-category bar charts so one category is one colour
#' everywhere in the report.
QC_PALETTE <- c(
  pass               = "#1B7837",
  duplicate          = "#A6DBA0",
  low_mapq           = "#F1A340",
  no_motif_nearby    = "#D8B365",
  mate_no_motif_nearby = "#F0DFA8",
  barcode_incomplete = "#C51B7D",
  umi_missing        = "#DE77AE",
  no_gene            = "#E7D4E8",
  splice_evidence    = "#9970AB",
  unmapped           = "grey55",
  not_demultiplexed  = "grey75"
)

#' Ligation views. Ordered dark to light: `homotone` is the cleanest signal and
#' reads as the most saturated, `all` sits between the two by construction.
LIGATION_PALETTE <- c(homotone = "#2B2B2B", all = "#7A7A7A", heterotone = "#BDBDBD")
LIGATION_ALPHA   <- c(homotone = 1.00, all = 0.75, heterotone = 0.50)

#' Colour for callouts drawn inside a plot's geometry.
#'
#' Used where a label or a reference line sits on top of the data and has to
#' stay legible over it -- the cell-calling threshold, for instance. Value
#' labels that sit in the margin above a panel are plain black instead; they
#' have nothing behind them to contend with.
ANNOTATION_COLOUR <- "#00ADEF"

#' The house accent, used wherever one series is "ours" and the rest are
#' context: the reads that resolved, the observed fragment lengths, the reads
#' that were routed to a named reference.
ACCENT_COLOUR <- "#00ADEF"

#' The accent, darkened. For a line drawn *on* an accent-filled area -- the
#' observed median over the observed distribution -- where the mark has to
#' belong to the series it describes and still be legible against it.
ACCENT_DARK <- "#00587A"

#' What the pipeline writes in the sample field of a record whose barcode
#' never resolved to a sample, and what the reports call it instead. A bare
#' "." in an axis reads as a missing label rather than as a population.
UNASSIGNED_SAMPLE_CODE <- "."
UNASSIGNED_SAMPLE <- "unassigned"

#' Give the unassigned population its name wherever a sample column is read.
#'
#' Applied in the readers rather than in each figure, so every panel that
#' splits by sample agrees, and so the label a reader sees is the one the
#' caption can talk about.
relabel_samples <- function(x) {
  x <- as.character(x)
  x[is.na(x) | !nzchar(x) | x == UNASSIGNED_SAMPLE_CODE] <- UNASSIGNED_SAMPLE
  x
}

#' Nucleotides, matching vomit_v5.py: N, a base called as nothing, is white
#' in both the read structure and the composition, and its legend key is
#' plain white like the others are plain colour, with no outline.
NUCLEOTIDE_PALETTE <- c(A = "#109648", C = "#255C99", G = "#F7B32B",
                        T = "#D62839", N = "white")

#' The nucleotide legend, the same in both panels so the read structure and
#' composition tabs carry identical legends.
nucleotide_guide <- function(show = TRUE) if (show) "legend" else "none"

#' Qualitative colours for samples and libraries, which have no fixed identity
#' across experiments. Okabe-Ito first (colour-blind safe), then Tableau.
discrete_palette <- function(n) {
  base <- unname(grDevices::palette.colors(8, "Okabe-Ito"))
  if (n <= length(base)) return(base[seq_len(n)])
  extra <- unname(grDevices::palette.colors(10, "Tableau 10"))
  pool <- unique(c(base, extra))
  if (n <= length(pool)) return(pool[seq_len(n)])
  grDevices::colorRampPalette(pool)(n)
}

#' Named sample colours, stable for a given set of sample names: in sample
#' order (sort_samples()), the first sample the first colour. `labelled`:
#' named by display label instead, for a ggplot scale -- show_fig() turns a
#' plot's `sample` column into its labels (order_samples_in_plot()).
sample_palette <- function(samples, labelled = FALSE) {
  samples <- sort_samples(samples)
  # The unassigned population is not a sample and does not get a sample's
  # colour: grey, like every other "these are not your data" category in the
  # report.
  named <- setdiff(samples, UNASSIGNED_SAMPLE)
  out <- stats::setNames(discrete_palette(length(named)), named)
  if (UNASSIGNED_SAMPLE %in% samples) out[[UNASSIGNED_SAMPLE]] <- "grey60"
  out <- out[samples]
  if (labelled) names(out) <- sample_label(names(out))
  out
}

# ---------------------------------------------------------- sample order ----
#
# Samples appear in one order everywhere -- axes, facets, legends, tabs,
# tables -- and may carry a display name. The order is the workbook's
# (workbook_sample_order, written by epidex) unless sample_order says
# otherwise; a run rendered without epidex takes its plate order from the
# adapter config. Kept with the theme, so a cached figure is redrawn when
# either changes (show_fig_cached() keys on .mabid_theme_env).
.mabid_theme_env$sample_order <- character()
.mabid_theme_env$sample_labels <- character()

#' Parse sample_order: "SampleB=cells B, SampleA", or a list of such entries.
#' Returns list(order = names, labels = c(name = label)).
parse_sample_order <- function(x) {
  entries <- trimws(unlist(strsplit(as.character(unlist(x)), "[,;]")))
  entries <- entries[nzchar(entries)]
  names <- trimws(sub("=.*$", "", entries))
  labelled <- grepl("=", entries, fixed = TRUE)
  labels <- stats::setNames(trimws(sub("^[^=]*=", "", entries[labelled])), names[labelled])
  labels <- labels[nzchar(labels) & labels != names(labels)]
  list(order = unique(names[nzchar(names)]), labels = labels)
}

#' Set the order and labels once, in the configure chunk.
#'
#' @param settings the report settings (sample_order, workbook_sample_order).
#' @param plate_order the samples in plate order (the adapter config's Round 1
#'   tags), used when the workbook's order was not passed.
#' @param samples the samples this report shows, to warn about names in
#'   sample_order that match none of them.
use_sample_order <- function(settings, plate_order = character(), samples = character()) {
  given <- parse_sample_order(settings$sample_order)
  workbook <- as.character(unlist(settings$workbook_sample_order))
  if (!length(workbook)) workbook <- unique(unlist(strsplit(as.character(plate_order), "+",
                                                             fixed = TRUE)))
  # Every sample of the run, not only this reference's: a sample on another
  # genome is not a typo.
  known <- unique(c(samples, workbook))
  if (length(known)) {
    unknown <- setdiff(c(given$order, names(given$labels)), known)
    if (length(unknown)) warning("sample_order names sample(s) this run does not have: ",
                                 paste(unknown, collapse = ", "), call. = FALSE)
  }
  # A label must stay one sample's: two samples under one label, or a label
  # that is another sample's name, would be drawn as one.
  labels <- given$labels
  taken <- c(labels[duplicated(labels)],
             labels[labels %in% setdiff(c(known, given$order), names(labels))])
  if (length(taken)) {
    warning("sample_order label(s) ", paste(unique(taken), collapse = ", "), " would name two ",
            "samples; those samples keep their names", call. = FALSE)
    labels <- labels[!labels %in% taken]
  }
  .mabid_theme_env$sample_order <- unique(c(given$order, workbook))
  .mabid_theme_env$sample_labels <- labels
  invisible(.mabid_theme_env$sample_order)
}

#' Rank of each sample in the report's order: the configured samples first,
#' anything else after them by name, the unassigned population last.
sample_rank <- function(x) {
  x <- as.character(x)
  known <- .mabid_theme_env$sample_order
  others <- sort(setdiff(unique(x[!is.na(x)]), c(known, UNASSIGNED_SAMPLE)))
  levels <- c(known, others, UNASSIGNED_SAMPLE)
  match(x, levels)
}

#' The distinct samples of `x`, in the report's order.
sort_samples <- function(x) {
  x <- unique(as.character(x))
  x <- x[!is.na(x)]
  x[order(sample_rank(x))]
}

#' Display names: a sample's label, anything else unchanged.
sample_label <- function(x) {
  x <- as.character(x)
  labels <- .mabid_theme_env$sample_labels
  hit <- !is.na(x) & x %in% names(labels)
  x[hit] <- unname(labels[x[hit]])
  x
}

#' Samples as a factor of their display names, in the report's order.
#' `all`: every configured sample a level, also those not in `x`, so that the
#' layers of one plot share one order (a discrete scale takes the levels of
#' its layers first come, first served; unused levels are dropped when drawn).
sample_factor <- function(x, all = FALSE) {
  levels <- sort_samples(c(if (all) .mabid_theme_env$sample_order, as.character(x)))
  factor(as.character(x), levels = levels, labels = sample_label(levels))
}

#' Put every `sample` column of a plot (and of each patchwork panel) in the
#' report's order, under its display names. A column that is already a factor
#' was ordered on purpose and is left alone.
order_samples_in_plot <- function(p) {
  if (inherits(p, "patchwork")) {
    for (i in seq_along(p$patches$plots)) {
      p$patches$plots[[i]] <- order_samples_in_plot(p$patches$plots[[i]])
    }
  }
  if (!inherits(p, "ggplot")) return(p)
  fix <- function(d) {
    if (is.data.frame(d) && "sample" %in% names(d) && !is.factor(d$sample)) {
      d$sample <- sample_factor(d$sample, all = TRUE)
    }
    d
  }
  p$data <- fix(p$data)
  for (layer in p$layers) layer$data <- fix(layer$data)
  p
}

#' Look up epitope colours, falling back to grey for anything unknown rather
#' than dropping the row, which is what scale_*_manual does by default.
epitope_colours <- function(epitopes) {
  epitopes <- unique(as.character(epitopes))
  # Case-insensitive (`RPB1` is `Rpb1`), and a variant named after a known mark
  # (`H3K27me3-2nd`, a secondary-antibody control) takes a darker shade of that
  # mark: recognisably related, never mistaken for it.
  key <- stats::setNames(names(EPITOPE_PALETTE), toupper(names(EPITOPE_PALETTE)))
  exact <- key[toupper(epitopes)]
  base <- key[toupper(sub("[-_.].*$", "", epitopes))]
  darker <- function(col) grDevices::rgb(t(grDevices::col2rgb(col) * 0.62), maxColorValue = 255)
  out <- ifelse(!is.na(exact), EPITOPE_PALETTE[exact],
                ifelse(!is.na(base), darker(EPITOPE_PALETTE[base]), NA_character_))
  names(out) <- epitopes
  unknown <- epitopes[is.na(out)]
  out <- out[!is.na(out)]
  if (length(unknown)) {
    out <- c(out, stats::setNames(
      grDevices::colorRampPalette(c("grey30", "grey80"))(length(unknown)), unknown))
  }
  out
}

scale_fill_epitope <- function(epitopes = names(EPITOPE_PALETTE), ...) {
  ggplot2::scale_fill_manual(values = epitope_colours(epitopes), ...)
}

#' Sequential and diverging ramps, used by the heatmaps so ggplot and
#' ComplexHeatmap panels agree.
SEQUENTIAL_RAMP <- c("#FFFFFF", "#D9E7F5", "#87B3DC", "#2E6DA4", "#123F6D")
DIVERGING_RAMP  <- c("#0571B0", "#FFFFFF", "#CA0020")

# ---------------------------------------------------------------- labels ----

#' Panel labels for the two mates, carrying the direction the reads run.
#'
#' Which glyph is a matter of measurement, not taste. Rendering each candidate
#' beside "R1" and comparing the ink centres: U+2192, U+21D2 and U+27F6 all sit
#' about a quarter of the cap height below the text's centre, which is what
#' reads as "not aligned"; U+2B62/U+2B60 sit within 3% of it. U+2B05, the
#' obvious partner for U+2B95, comes out of this font as a colour emoji, and
#' U+25B6 as a placeholder box, so neither is an option.
MATE_ARROW_FORWARD <- "\u2B62"
MATE_ARROW_BACK    <- "\u2B60"

mate_label <- function(mate = "R1", reversed = FALSE) {
  if (reversed) paste(MATE_ARROW_BACK, mate) else paste(mate, MATE_ARROW_FORWARD)
}

#' Hard-wrap a caption.
#'
#' ggplot draws a caption as a single line and lets it run off the device;
#' there is no wrapping and no warning, so a sentence-long caption silently
#' overlaps the next panel. Every caption longer than a few words goes through
#' this.
wrap_text <- function(x, width = 90) {
  paste(strwrap(x, width = width), collapse = "\n")
}

#' Short-scale number labels (1.2M rather than 1200000), used on every count
#' axis in the report.
#'
#' Right for read counts, where three significant figures is all anyone reads
#' off an axis. Wrong for a number someone will quote -- a cell count of 2,195
#' becomes "2K" -- so use `label_exact()` for those.
label_counts <- function(...) scales::label_number(scale_cut = scales::cut_short_scale(), ...)

#' Full numbers with thousands separators, for counts that are read as values
#' rather than as a magnitude: cells called, barcodes published, matrices
#' written.
label_exact <- function(...) scales::label_comma(accuracy = 1, ...)
label_pct    <- function(...) scales::label_percent(...)

#' Pad axis labels to a fixed width with U+2007, the figure space, which is a
#' digit wide by definition.
#'
#' Two tabs showing the same panel with different units -- counts on one,
#' percentages on the other -- give their y axes different widths, so the
#' panel moves when the reader switches tabs. Padding both to the same number
#' of digit widths holds the panel still. Not exact, because "%" is a little
#' wider than a digit, but it turns a jump into a hairline.
pad_labels <- function(labeller, width = 5) {
  function(x) {
    out <- labeller(x)
    short <- !is.na(out) & nchar(out) < width
    out[short] <- paste0(strrep("\u2007", width - nchar(out[short])), out[short])
    out
  }
}

#' Hold a figure's caption to a fixed number of lines.
#'
#' A caption is part of the figure, so a two-line one and a four-line one
#' give the same panel two different heights. Where several figures are tabs
#' of one another, that makes the panel jump as the reader switches; padding
#' to a fixed height stops it.
pad_caption <- function(text, lines = 3) {
  n <- length(strsplit(text, "\n", fixed = TRUE)[[1]])
  if (n >= lines) text else paste0(text, strrep("\n", lines - n))
}

#' Percent labels for a log axis, one decimal where one decimal means
#' something.
#'
#' A log axis puts its breaks on decades, and a fixed accuracy has to serve
#' all of them: 0.001 turns 100% into "100.000%", and 0.1 turns 0.01% into
#' "0.0%". This keeps one decimal from 0.1% up, where that is the resolution
#' anyone reads, and prints the smaller decades exactly.
label_pct_decade <- function() {
  function(x) {
    p <- x * 100
    out <- ifelse(is.na(p), NA_character_,
                  ifelse(abs(p) >= 0.1 | p == 0,
                         formatC(p, format = "f", digits = 1),
                         formatC(p, format = "fg", digits = 1)))
    ifelse(is.na(out), NA_character_, paste0(out, "%"))
  }
}

#' Medians of integer counts, which fall either on an integer or halfway
#' between two of them.
#'
#' A median of 12 reads "12" and a median of 12.5 reads "12.5": the decimal
#' appears only where it carries information, rather than on every label.
label_median <- function() {
  function(x) {
    out <- ifelse(abs(x - round(x)) < 1e-8,
                  scales::comma(round(x), accuracy = 1),
                  scales::comma(x, accuracy = 0.1))
    out[is.na(x)] <- NA_character_
    out
  }
}
