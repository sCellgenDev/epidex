# Plots made from the raw reads: read structure and base composition.
#
# These are the only sections that need the FASTQ files. They render when a
# fastq path is available (from the pipeline's params or from the report
# settings) and are skipped silently otherwise.

#' Sample reads from a FASTQ pair.
#'
#' @param r1 path to the R1 FASTQ (plain or gzipped).
#' @param r2 path to R2; inferred by substituting `_R1_` when not given.
#' @param n number of read pairs to sample.
#' @param skip read pairs to skip first. The head of a lane is unrepresentative
#'   -- low diversity, tile edge effects -- which is why the default is deep
#'   into the file rather than at the start.
sample_fastq_pair <- function(r1, r2 = NULL, n = 2000, skip = 2e6) {
  if (is.null(r2)) {
    if (!grepl("_R1_", r1, fixed = TRUE)) {
      stop("cannot infer the R2 path from ", basename(r1), "; pass r2 explicitly")
    }
    r2 <- sub("_R1_", "_R2_", r1, fixed = TRUE)
  }
  stopifnot(file.exists(r1), file.exists(r2))
  grab <- function(path, from) {
    Biostrings::readDNAStringSet(path, format = "fastq", nrec = n, skip = from)
  }
  a <- grab(r1, skip)
  b <- grab(r2, skip)
  # The default skip walks past the start of the flowcell, where the reads are
  # not representative. A file shorter than the skip -- a subsampled test set,
  # a small run -- would otherwise yield nothing at all, so fall back to the
  # start rather than losing the panel.
  used_skip <- skip
  if (!length(a) || !length(b)) {
    used_skip <- 0
    a <- grab(r1, 0)
    b <- grab(r2, 0)
  }
  if (!length(a) || !length(b)) stop("no reads in ", basename(r1), " / ", basename(r2))
  keep <- seq_len(min(length(a), length(b)))
  structure(list(R1 = a[keep], R2 = b[keep]), skip = used_skip)
}

#' Read-structure plot ("vomit plot").
#'
#' An R port of vomit_v5.py: R1 and R2 side by side, one row per read pair,
#' bases coloured, rows ordered by hierarchical clustering so reads sharing a
#' barcode layout sit together and the construct becomes visible as vertical
#' bands.
#'
#' @param reads output of `sample_fastq_pair`.
#' @param r2_direction one of `reverse` (default, as in vomit_v5.py),
#'   `reverse_complement`, or `R1` to leave R2 as sequenced. Reversing R2 puts
#'   the genomic end of both mates on the outside of the figure, which is what
#'   makes the barcode stack line up down the middle.
#' @param cluster_on which mate the row order is computed from.
#' The read-structure heatmap: every sampled read pair, clustered, with each
#' base coloured.
#'
#' R2 is drawn reversed so that the pair reads as one fragment across the two
#' panels: R1 runs 5' to 3' left to right, R2 runs back towards it. The arrow
#' in each panel label says which way its reads run, and R2's axis counts down
#' to its 5' end so a position on the axis is a position in the read rather
#' than a column in the picture.
plot_vomit <- function(reads, title = NULL, r2_direction = c("reverse", "reverse_complement", "R1"),
                       cluster_on = c("both", "R1", "R2"), max_reads = 2000) {
  r2_direction <- match.arg(r2_direction)
  cluster_on <- match.arg(cluster_on)

  r1 <- reads$R1
  # The bases are transformed, the coordinates are not: R2 keeps its own
  # positions and the panel is flipped by the scale, which is what lets the
  # axis run 150 -> 0 with the reads still drawn towards R1.
  r2 <- switch(r2_direction,
    reverse            = reads$R2,
    reverse_complement = Biostrings::complement(reads$R2),
    R1                 = reads$R2)
  flip_r2 <- r2_direction != "R1"
  r2_title <- switch(r2_direction,
    reverse = "R2 (reversed)", reverse_complement = "R2 (reverse complement)",
    R1 = "R2")
  r2_title <- mate_label(r2_title, reversed = flip_r2)

  # Ragged reads would make an uneven matrix; truncate to the common length.
  r1 <- Biostrings::subseq(r1, 1, min(BiocGenerics::width(r1)))
  r2 <- Biostrings::subseq(r2, 1, min(BiocGenerics::width(r2)))
  if (length(r1) > max_reads) {
    keep <- sort(sample.int(length(r1), max_reads))
    r1 <- r1[keep]; r2 <- r2[keep]
  }

  m1 <- as.matrix(r1)
  m2 <- as.matrix(r2)
  levels_dna <- names(NUCLEOTIDE_PALETTE)
  code <- function(m) matrix(match(m, levels_dna, nomatch = length(levels_dna)),
                             nrow = nrow(m))

  # Clustering sees R2 the way it is drawn, so the rows of the two panels line
  # up on the fragment rather than on the raw read.
  cluster_r2 <- code(m2)[, rev(seq_len(ncol(m2))), drop = FALSE]
  cluster_matrix <- switch(cluster_on,
    R1 = code(m1), R2 = cluster_r2, both = cbind(code(m1), cluster_r2))
  order_rows <- stats::hclust(stats::dist(cluster_matrix), method = "average")$order

  panel <- function(m, label) {
    m <- m[order_rows, , drop = FALSE]
    data.frame(
      row   = rep(seq_len(nrow(m)), times = ncol(m)),
      pos   = rep(seq_len(ncol(m)), each = nrow(m)),
      base  = factor(as.vector(m), levels = levels_dna),
      panel = label,
      stringsAsFactors = FALSE
    )
  }

  # Only the left panel carries the key. patchwork's `guides = "collect"`
  # merges two identical legends into one, but "identical" is not guaranteed
  # -- on a library whose mates differ in length, it drew both -- and the
  # scale is the same by construction, so there is nothing to lose.
  one <- function(d, reverse_axis, legend = TRUE) {
    d$base[is.na(d$base)] <- "N"
    p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$pos, y = .data$row,
                                         fill = .data$base)) +
      ggplot2::geom_raster(key_glyph = "rect") +
      ggplot2::facet_wrap(~ panel, nrow = 1) +
      ggplot2::scale_fill_manual(values = NUCLEOTIDE_PALETTE, drop = FALSE,
                                 name = NULL, guide = nucleotide_guide(legend)) +
      # An invisible y axis, carrying the widest label the base-composition
      # panel uses. The two are tabs of one another and have to line up, and
      # this one has nothing to put on that axis: 2,000 clustered reads have
      # no order a number could name.
      ggplot2::scale_y_reverse(expand = c(0, 0), breaks = 1, labels = "100%") +
      ggplot2::labs(x = "read position (bp)",
                    y = if (legend) "base frequency" else NULL) +
      mabid_theme() +
      ggplot2::theme(
        panel.grid = ggplot2::element_blank(),
        axis.text.y = if (legend) ggplot2::element_text(colour = NA)
                      else ggplot2::element_blank(),
        axis.title.y = if (legend) ggplot2::element_text(colour = NA)
                       else ggplot2::element_blank(),
        axis.ticks.y = if (legend) ggplot2::element_line(colour = NA)
                       else ggplot2::element_blank(),
        plot.margin = if (legend) ggplot2::margin(5.5, 1, 5.5, 5.5, "pt")
                      else ggplot2::margin(5.5, 5.5, 5.5, 1, "pt"))
    # A reversed scale puts the read's 3' end on the left and counts down to
    # its 5' end on the right, which is both the direction the read runs and
    # the axis the reader asked for.
    if (reverse_axis) p + ggplot2::scale_x_reverse(expand = c(0, 0),
                                                   breaks = scales::breaks_width(20))
    else p + ggplot2::scale_x_continuous(expand = c(0, 0),
                                         breaks = scales::breaks_width(20))
  }

  p1 <- one(panel(m1, mate_label("R1")), FALSE)
  p2 <- one(panel(m2, r2_title), flip_r2, legend = FALSE)

  # Two plots rather than two facets: a facet cannot carry its own axis
  # labelling, and R2's has to count the other way.
  (p1 | p2) +
    patchwork::plot_layout(guides = "collect", axis_titles = "collect",
                           widths = c(ncol(m1), ncol(m2))) +
    patchwork::plot_annotation(
      title = title,
      caption = pad_caption(paste0(length(r1), " read pairs, clustered on ",
                                   cluster_on), 2),
      theme = mabid_theme())
}

#' Per-position base composition of the sampled reads.
#'
#' Laid out like the read-structure panel it sits beside: the same two mates,
#' the same arrows, the same breaks, and R2's axis counting back to its 5'
#' end. Whole read, which is what the pipeline's own scan cannot give -- it
#' covers the first 30 bases.
plot_base_composition <- function(reads, positions = NULL, title = NULL,
                                  r2_reversed = TRUE) {
  one <- function(seqs) {
    n <- min(c(positions, min(BiocGenerics::width(seqs))))
    freq <- Biostrings::consensusMatrix(Biostrings::subseq(seqs, 1, n),
                                        as.prob = TRUE, baseOnly = TRUE)
    # Built from the matrix dimensions rather than as.table(): consensusMatrix
    # leaves the columns unnamed, and parsing the names back into positions
    # gives NAs.
    data.frame(
      base      = rep(rownames(freq), times = ncol(freq)),
      pos       = rep(seq_len(ncol(freq)), each = nrow(freq)),
      frequency = as.vector(freq),
      stringsAsFactors = FALSE
    )
  }

  panel <- function(d, label, reverse_axis, legend = TRUE) {
    # consensusMatrix calls the fifth row "other"; it is the reads' N, and
    # naming it N keeps this legend and the read-structure one the same.
    d$base[d$base == "other"] <- "N"
    d$base <- factor(as.character(d$base), levels = c("A", "C", "G", "T", "N"))
    d$base[is.na(d$base)] <- "N"
    d$panel <- label
    p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$pos, y = .data$frequency,
                                         fill = .data$base)) +
      # The same solid key glyph as the read-structure panel, which sits in
      # the same tabset: identical legends keep the panels from shifting. A
      # bar's default key is inset by its linewidth, leaving white margins.
      ggplot2::geom_col(width = 1, key_glyph = "rect") +
      ggplot2::facet_wrap(~ panel, nrow = 1) +
      ggplot2::scale_fill_manual(values = NUCLEOTIDE_PALETTE, name = NULL,
                                 drop = FALSE, guide = nucleotide_guide(legend)) +
      ggplot2::scale_y_continuous(expand = c(0, 0), labels = label_pct()) +
      ggplot2::labs(x = "read position (bp)",
                    y = if (legend) "base frequency" else NULL) +
      mabid_theme() +
      ggplot2::theme(
        panel.grid.major.x = ggplot2::element_blank(),
        # The right panel shares the left one's axis, so repeating the ticks
        # only costs it width; the two panels then sit almost against each
        # other, which is how a pair of mates should read.
        plot.margin = if (legend) ggplot2::margin(5.5, 1, 5.5, 5.5, "pt")
                      else ggplot2::margin(5.5, 5.5, 5.5, 1, "pt"),
        axis.text.y = if (legend) ggplot2::element_text() else ggplot2::element_blank(),
        axis.ticks.y = if (legend) ggplot2::element_line() else ggplot2::element_blank())
    if (reverse_axis) p + ggplot2::scale_x_reverse(expand = c(0, 0),
                                                   breaks = scales::breaks_width(20))
    else p + ggplot2::scale_x_continuous(expand = c(0, 0),
                                         breaks = scales::breaks_width(20))
  }

  d1 <- one(reads$R1)
  d2 <- one(reads$R2)
  p1 <- panel(d1, mate_label("R1"), FALSE)
  p2 <- panel(d2, mate_label("R2 (reversed)", reversed = r2_reversed), r2_reversed,
              legend = FALSE)

  (p1 | p2) +
    patchwork::plot_layout(guides = "collect", axis_titles = "collect",
                           widths = c(max(d1$pos), max(d2$pos))) +
    patchwork::plot_annotation(
      title = title,
      caption = pad_caption(paste0(length(reads$R1), " read pairs"), 2),
      theme = mabid_theme())
}

plot_adapter_scan <- function(scan, top = 10, title = NULL, what = "5' prefix",
                              known = scan$known, tags = NULL, min_percent = 0.05) {
  d <- scan$table
  if (is.null(d) || !nrow(d)) return(NULL)
  if (!is.null(what)) d <- d[d$what %in% what, , drop = FALSE]
  if (!is.null(min_percent)) d <- d[d$percent >= min_percent, , drop = FALSE]
  if (!nrow(d)) return(NULL)
  d <- do.call(rbind, lapply(split(d, d$what), function(x)
    utils::head(x[order(-x$reads), , drop = FALSE], top)))

  # The name goes on a second line under the sequence, so the axis stays
  # readable when nothing matches and gains the answer when something does.
  named <- name_sequence(d$sequence, known, tags)
  d$label <- ifelse(nzchar(named), paste0(d$sequence, "\n(", named, ")"), d$sequence)

  # Most frequent at the top. coord_flip() draws the first factor level at the
  # bottom, so the levels run from least to most frequent.
  d <- d[order(d$what, d$reads), , drop = FALSE]
  d$label <- factor(d$label, levels = unique(d$label))

  ggplot2::ggplot(d, ggplot2::aes(x = .data$label, y = .data$percent / 100)) +
    ggplot2::geom_col(fill = "grey35") +
    ggplot2::geom_text(ggplot2::aes(label = scales::percent(.data$percent / 100, accuracy = 0.01)),
                       hjust = -0.15, size = theme_spec()$base_size / .pt * 0.8) +
    ggplot2::facet_wrap(~ what, scales = "free_y", ncol = 1, drop = TRUE) +
    ggplot2::coord_flip(clip = "off") +
    ggplot2::scale_y_continuous(expand = expand_for_labels(0.25), labels = label_pct()) +
    ggplot2::labs(title = title, x = NULL, y = "reads",
                  caption = wrap_text(paste0(
                    "scanned ", label_counts()(scan$reads_scanned),
                    " reads; the name in brackets is the adapter or tag the ",
                    "sequence contains",
                    if (!is.null(min_percent))
                      paste0("; sequences under ",
                             scales::percent(min_percent / 100, accuracy = 0.01),
                             " of reads are not shown") else ""), 110)) +
    mabid_theme() +
    ggplot2::theme(axis.text.y = ggplot2::element_text(family = "mono",
                                                       size = theme_spec()$base_size - 1,
                                                       lineheight = 0.9))
}

#' The adapters the scan looked for by name, and how many reads carried each.
#'
#' The top-sequence panel above is whatever happened to be frequent; this is
#' the question the pipeline actually asked. A read-through entry at a percent
#' or more is adapter reaching into the insert.
plot_known_adapters <- function(scan, title = NULL, min_percent = 0.05) {
  d <- scan$known
  if (is.null(d) || !nrow(d)) return(NULL)
  # An adapter the scan looked for and did not find is worth knowing about, but
  # only as an absence: drawing a zero-length bar for each of them fills the
  # panel with nothing.
  absent <- sum(d$percent < min_percent)
  d <- d[d$percent >= min_percent, , drop = FALSE]
  if (!nrow(d)) return(NULL)
  d$label <- paste0(sub("^dpm_readthrough_", "DPM read-through: ", d$name),
                    "\n", d$sequence)
  d <- d[order(d$percent), , drop = FALSE]
  d$label <- factor(d$label, levels = unique(d$label))

  ggplot2::ggplot(d, ggplot2::aes(x = .data$label, y = .data$percent / 100)) +
    ggplot2::geom_col(fill = ACCENT_COLOUR) +
    ggplot2::geom_text(ggplot2::aes(label = scales::percent(.data$percent / 100, accuracy = 0.01)),
                       hjust = -0.15, size = theme_spec()$base_size / .pt * 0.8) +
    ggplot2::coord_flip(clip = "off") +
    ggplot2::scale_y_continuous(expand = expand_for_labels(0.25), labels = label_pct()) +
    ggplot2::labs(title = title, x = NULL, y = "reads containing it",
                  caption = wrap_text(paste0(
                    "scanned ", label_counts()(scan$reads_scanned), " reads",
                    if (absent) paste0("; ", absent, " adapter(s) under ",
                      scales::percent(min_percent / 100, accuracy = 0.01),
                      " are not shown") else ""), 110)) +
    mabid_theme() +
    ggplot2::theme(axis.text.y = ggplot2::element_text(size = theme_spec()$base_size - 1,
                                                       lineheight = 0.9))
}
