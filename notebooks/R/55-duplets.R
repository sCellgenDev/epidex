# Duplets: barcodes that hold more than one cell.
#
# Three views, none of which needs a second genome:
#
#   - expected collisions. Split-pool barcoding hands each cell a random
#     Round 1 x Round 2 x Round 3 combination inside its Round 1 well, so two
#     cells can draw the same one by chance. With n cells in a well and R2 x R3
#     combinations available, the number of cells per combination is Poisson
#     with lambda = n / (R2 R3); the share of barcodes holding two or more
#     cells follows directly. This is the floor: what a perfect split gives.
#   - co-travelling links. Cells that stay stuck together through a pooling
#     step go into the next round's well together, so more barcodes of one
#     Round 1 barcode end up in one Round 2 barcode (or of one Round 2 barcode
#     in one Round 3 barcode) than a random split puts there. The test counts
#     barcodes, not reads, so one deeply sequenced cell cannot make a link
#     look sticky.
#   - unusually deep cells. A clump that stays together through all three
#     rounds keeps a single barcode: it is one "cell" with the fragments of
#     several, an outlier in depth within its sample.

#' Per-barcode duplet statistics.
#'
#' @param called output of call_cells(): every barcode, cell or background.
#' @param fdr false discovery rate of the co-travelling test (Benjamini-
#'   Hochberg over the links of a round).
#' @param min_reads barcodes with fewer reads are not counted on a link,
#'   called cells included.
#' @param deep_mads a cell is unusually deep above its sample's median by this
#'   many median absolute deviations of log10 unique fragments.
#' @param rel_floor background barcodes under this fraction of their link's
#'   largest one are not counted: they are its one-base error copies. A called
#'   cell is a cell, whatever its neighbours.
duplet_data <- function(called, fdr = 0.01, min_reads = 30, deep_mads = 3, rel_floor = 0.01,
                        pooled = NULL) {
  with_rounds <- function(cells) {
    d <- data.table::as.data.table(cells)
    d$is_cell <- d$is_cell %in% TRUE
    d <- cbind(d, barcode_rounds(d$barcode)[, c("round1", "round2", "round3")])
    d[!is.na(d$round1) & !is.na(d$round2) & !is.na(d$round3) & d$total_reads > 0, ]
  }
  # Called cells per sample before any is set aside, so the barcode flow can
  # say how many of them it shows (a cell whose round did not resolve sits on
  # no link).
  all_cells <- data.table::as.data.table(called$cells)
  called_cells <- all_cells[all_cells$is_cell %in% TRUE, list(n = .N), by = "sample"]
  d <- with_rounds(called$cells)
  if (!nrow(d)) return(NULL)
  # The links are tested over the whole library: the pooling did not know
  # which reference a cell would align to. A barcode with reads in two
  # references (a barnyard well) is one barcode, its reads summed, and a cell
  # if either reference called it.
  p <- if (is.null(pooled)) d else with_rounds(pooled)
  p <- p[, list(total_reads = sum(as.numeric(total_reads)), is_cell = any(is_cell)),
         by = c("round1", "round2", "round3")]
  links <- link_test(p, fdr = fdr, min_reads = min_reads, rel_floor = rel_floor)

  # Which of this reference's barcodes the test counted (its "units"): at
  # least min_reads reads in the whole library, and -- unless it is a called
  # cell -- at least rel_floor of the largest barcode on both of its links.
  # The barcode-flow sankey draws these.
  lib <- p[, c("round1", "round2", "round3", "total_reads", "is_cell")]
  data.table::setnames(lib, c("total_reads", "is_cell"), c("library_reads", "library_cell"))
  d <- merge(d, lib, by = c("round1", "round2", "round3"), all.x = TRUE, sort = FALSE)
  top12 <- links[links$from_stage == "Round 1", c("from", "to", "top_reads")]
  data.table::setnames(top12, c("round1", "round2", "top_12"))
  top23 <- links[links$from_stage == "Round 2", c("from", "to", "top_reads")]
  data.table::setnames(top23, c("round2", "round3", "top_23"))
  d <- merge(d, top12, by = c("round1", "round2"), all.x = TRUE, sort = FALSE)
  d <- merge(d, top23, by = c("round2", "round3"), all.x = TRUE, sort = FALSE)
  d$unit <- ((d$library_reads >= min_reads) %in% TRUE) &
    ((d$library_cell %in% TRUE) |
       ((d$library_reads >= rel_floor * d$top_12 & d$library_reads >= rel_floor * d$top_23) %in% TRUE))

  # Each barcode sits on one link of each round.
  first <- links[links$from_stage == "Round 1", c("from", "to", "sticky")]
  data.table::setnames(first, c("round1", "round2", "link_12"))
  second <- links[links$from_stage == "Round 2", c("from", "to", "sticky")]
  data.table::setnames(second, c("round2", "round3", "link_23"))
  d <- merge(d, first, by = c("round1", "round2"), all.x = TRUE, sort = FALSE)
  d <- merge(d, second, by = c("round2", "round3"), all.x = TRUE, sort = FALSE)
  d$co_travelled <- d$link_12 %in% TRUE | d$link_23 %in% TRUE

  # Depth outliers among each sample's called cells.
  d$is_cell <- d$is_cell %in% TRUE
  d[, deep_limit := {
    u <- log10(pmax(as.numeric(unique_reads[is_cell]), 1))
    spread <- if (length(u) >= 3) stats::mad(u) else 0
    if (spread > 0) 10^(stats::median(u) + deep_mads * spread) else Inf
  }, by = "sample"]
  d$deep <- d$is_cell & d$unique_reads > d$deep_limit

  cells <- d[d$is_cell, ]
  n_round2 <- data.table::uniqueN(cells$round2)
  n_round3 <- data.table::uniqueN(cells$round3)
  list(barcodes = d, links = links, called_cells = called_cells,
       pooled = !is.null(pooled), fdr = fdr, min_reads = min_reads,
       deep_mads = deep_mads, rel_floor = rel_floor,
       n_round2 = n_round2, n_round3 = n_round3, expected = 1 / max(n_round2, 1))
}

#' Every barcode of the library over all of the run's references.
#'
#' The report is rendered per reference; the pooling rounds were not. This
#' reads the other references' readstats (cells are called there as in their
#' own report) and adds them to `called`, this reference's barcodes.
library_barcodes <- function(run, experiment, genome, called, settings) {
  others <- setdiff(run$genomes, genome)
  rows <- lapply(others, function(g) {
    f <- run_files(run, "readstats", experiment = experiment, genome = g, modality = "gDNA")
    if (!length(f) || !file.exists(f[1])) return(NULL)
    rs <- read_readstats(f, sample_filter = settings$sample_filter)
    wl <- read_cells(run, experiment, assay = "epi", genome = g)
    data.table::as.data.table(call_cells(cell_totals(rs), whitelist = wl$barcodes,
                                         method = settings$cell_method,
                                         min_unique = settings$min_unique_per_cell,
                                         max_unique = settings$max_unique_per_cell)$cells)
  })
  data.table::rbindlist(c(list(data.table::as.data.table(called$cells)), rows), fill = TRUE)
}

#' Every link of both pooling rounds, tested for co-travelling barcodes.
#'
#' A link is (source barcode, next-round barcode): Round 1 -> Round 2, or
#' Round 2 -> Round 3. Over every barcode with reads -- every sample, cells
#' and background -- because that is what the pooling acted on.
#'
#' `units` counts the full barcodes on the link that travelled on their own,
#' cells or clumps, whatever their depth: at least `min_reads` reads, and at
#' least `rel_floor` of the link's largest barcode unless it is a called cell
#' (column `is_cell`, when `b` has one) -- a called cell of 300 reads beside a
#' 40,000-read barcode on its link is a cell, not an error copy. The relative
#' floor matters: a barcode of 1M reads brings dozens of 40-150-read copies of
#' itself with a one-base error in another tag (on one library, 46 next to one
#' 1.09M-read barcode), which share its link and would otherwise count as
#' dozens of travellers.
#'
#' Under a random split, a source's units go to each target in proportion to
#' the target's share of all units of the round (tags are not equally
#' efficient, so not 1/96 each): Binomial(source units, target share). A link
#' with at least two units and more than that allows (Benjamini-Hochberg
#' q < `fdr` over the round's links) is co-travelling (`sticky`).
link_test <- function(b, fdr = 0.01, min_reads = 30, rel_floor = 0.01) {
  b <- data.table::copy(data.table::as.data.table(b))
  b$is_cell <- if ("is_cell" %in% names(b)) b$is_cell %in% TRUE else FALSE
  one <- function(from, to, from_stage, to_stage) {
    l <- b[, list(reads = sum(as.numeric(total_reads)),
                  top_reads = max(as.numeric(total_reads)),
                  barcodes = .N,
                  units = sum(total_reads >= min_reads &
                                (is_cell | total_reads >= rel_floor * max(total_reads)))),
           by = c(from, to)]
    data.table::setnames(l, c(from, to), c("from", "to"))
    l[, `:=`(source_reads = sum(reads), source_units = sum(units)), by = "from"]
    l[, target_units := sum(units), by = "to"]
    l$p_target <- l$target_units / max(sum(l$units), 1)
    l$share <- l$reads / l$source_reads
    l$expected_units <- l$source_units * l$p_target
    l$p <- stats::pbinom(l$units - 1, l$source_units, l$p_target, lower.tail = FALSE)
    l$q <- stats::p.adjust(l$p, "BH")
    l$sticky <- l$units >= 2 & l$q < fdr
    l$from_stage <- from_stage; l$to_stage <- to_stage
    l$targets <- data.table::uniqueN(l$to)
    l
  }
  rbind(one("round1", "round2", "Round 1", "Round 2"),
        one("round2", "round3", "Round 2", "Round 3"))
}

#' Expected barcode collisions per sample, and the flagged cells, as a table.
#'
#' Short column names, explained by duplet_table_legend(): the long ones
#' wrapped every header over three lines.
duplet_table <- function(dd) {
  cells <- dd$barcodes[dd$barcodes$is_cell, ]
  if (!nrow(cells)) return(NULL)
  space <- dd$n_round2 * dd$n_round3
  per_well <- cells[, list(n = .N), by = c("sample", "round1")]
  per_well$lambda <- per_well$n / space
  per_well$occupied <- space * (1 - exp(-per_well$lambda))
  per_well$multi <- space * (1 - exp(-per_well$lambda) - per_well$lambda * exp(-per_well$lambda))
  per_well$shared <- per_well$n * (1 - exp(-per_well$lambda))
  agg <- per_well[, list(cells = sum(n), wells = .N, multi = sum(multi),
                         occupied = sum(occupied), shared = sum(shared)), by = "sample"]
  flags <- cells[, list(co = sum(co_travelled), deep = sum(deep),
                        flagged_reads = sum(as.numeric(unique_reads)[co_travelled | deep]),
                        reads = sum(as.numeric(unique_reads))), by = "sample"]
  agg <- merge(agg, flags, by = "sample")
  agg <- agg[order(sample_rank(agg$sample)), ]
  count_pct <- function(n, of) paste0(label_exact()(n), " (", scales::percent(n / of, accuracy = 0.1), ")")
  data.frame(
    sample = agg$sample,
    cells = label_exact()(agg$cells),
    wells = agg$wells,
    `chance: barcodes` = scales::percent(agg$multi / agg$occupied, accuracy = 0.01),
    `chance: cells` = scales::percent(agg$shared / agg$cells, accuracy = 0.01),
    `co-travelling` = count_pct(agg$co, agg$cells),
    deep = count_pct(agg$deep, agg$cells),
    `flagged fragments` = scales::percent(agg$flagged_reads / agg$reads, accuracy = 0.1),
    check.names = FALSE)
}

#' What the columns of duplet_table() mean, as a list for under the table.
duplet_table_legend <- function(dd) {
  c(wells = "Round 1 wells of the sample",
    `chance: barcodes` = paste0("expected share of the sample's barcodes that hold two or more cells ",
                                "by chance alone (", label_exact()(dd$n_round2 * dd$n_round3),
                                " Round 2 x Round 3 barcodes per Round 1 well)"),
    `chance: cells` = "expected share of the sample's cells that share their barcode by chance",
    `co-travelling` = "called cells on a co-travelling link (number and share of the cells)",
    deep = paste0("unusually deep called cells, more than ", dd$deep_mads,
                  " median absolute deviations above the sample's median"),
    `flagged fragments` = "share of the sample's unique fragments in cells with either flag")
}

#' How many links each round has, and how many the test flags.
link_test_table <- function(dd) {
  l <- dd$links
  agg <- l[, list(links = .N, `2+ barcodes` = sum(units >= 2),
                  `co-travelling` = sum(sticky),
                  `their barcodes` = sum(units[sticky]),
                  `their reads` = scales::percent(sum(reads[sticky]) / sum(reads), accuracy = 0.01)),
           by = c("from_stage", "to_stage")]
  agg$round <- paste0(agg$from_stage, " → ", agg$to_stage)
  agg$links <- label_exact()(agg$links)
  agg$`2+ barcodes` <- label_exact()(agg$`2+ barcodes`)
  as.data.frame(agg[, c("round", "links", "2+ barcodes", "co-travelling", "their barcodes",
                        "their reads")], check.names = FALSE)
}

#' The co-travelling links themselves, with the called cells of this
#' reference that sit on them; NULL when there are none. At most `max_rows`.
sticky_links_table <- function(dd, max_rows = 20) {
  l <- dd$links[dd$links$sticky, ]
  if (!nrow(l)) return(NULL)
  l <- l[order(l$q), ]
  cells <- dd$barcodes[dd$barcodes$is_cell, ]
  on_link <- function(stage, from, to) {
    hit <- if (stage == "Round 1") cells$round1 == from & cells$round2 == to else
      cells$round2 == from & cells$round3 == to
    smp <- sample_label(sort_samples(cells$sample[hit]))
    paste0(sum(hit), if (length(smp)) paste0(" (", paste(smp, collapse = ", "), ")") else "")
  }
  l <- utils::head(l, max_rows)
  data.frame(
    link = paste0(tag_label(l$from, with_round = TRUE), " → ", tag_label(l$to, with_round = TRUE)),
    barcodes = l$units,
    expected = formatC(l$expected_units, format = "f", digits = 1),
    q = formatC(l$q, format = "e", digits = 1),
    `called cells` = mapply(on_link, l$from_stage, l$from, l$to, USE.NAMES = FALSE),
    check.names = FALSE)
}

FLAG_COLOURS <- c(`not flagged` = "grey35", `co-travelling link` = "#E67E22",
                  `unusually deep` = "#2C7FB8", both = "#C0392B")

#' Each cell's depth within its sample, coloured by its duplet flags.
plot_duplet_flags <- function(dd, title = NULL) {
  d <- data.table::copy(dd$barcodes[dd$barcodes$is_cell, ])
  if (!nrow(d)) return(NULL)
  d$flag <- factor(ifelse(d$co_travelled & d$deep, "both",
                   ifelse(d$deep, "unusually deep",
                   ifelse(d$co_travelled, "co-travelling link", "not flagged"))),
                   levels = names(FLAG_COLOURS))
  d$sample <- sample_factor(d$sample)
  limits <- unique(d[, c("sample", "deep_limit")])
  limits <- limits[is.finite(limits$deep_limit), ]
  limits$x <- as.numeric(limits$sample)
  d <- d[order(d$flag), ]
  ggplot2::ggplot(d, ggplot2::aes(x = .data$sample, y = .data$unique_reads)) +
    ggplot2::geom_violin(fill = "grey90", colour = "grey55", linewidth = 0.25, scale = "width") +
    ggplot2::geom_jitter(ggplot2::aes(colour = .data$flag), width = 0.25, height = 0,
                         size = 0.5, alpha = 0.6, stroke = 0, show.legend = TRUE) +
    ggplot2::geom_segment(data = limits, ggplot2::aes(x = .data$x - 0.45, xend = .data$x + 0.45,
                                                      y = .data$deep_limit, yend = .data$deep_limit),
                          inherit.aes = FALSE, linetype = 2, colour = "#2C7FB8", linewidth = 0.4) +
    # Every flag keeps its legend key, also when no cell has it.
    ggplot2::scale_colour_manual(values = FLAG_COLOURS, name = NULL, drop = FALSE) +
    ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(
      size = 2.5, alpha = 1, colour = unname(FLAG_COLOURS)))) +
    ggplot2::scale_y_log10(labels = label_counts()) +
    ggplot2::labs(title = title, x = NULL, y = "unique fragments per cell",
                  caption = paste0(
                    "one point per called cell. Dashed: the sample's median plus ", dd$deep_mads,
                    " median absolute deviations (log scale); a cell above it is unusually deep, ",
                    "as a clump that kept one barcode through all three rounds is. Orange: the ",
                    "cell's Round 1 -> Round 2 or Round 2 -> Round 3 link carries more barcodes ",
                    "than a random split allows (false discovery rate ",
                    scales::percent(dd$fdr), ")")) +
    mabid_theme() + rotate_x(45) +
    ggplot2::theme(legend.position = "bottom")
}

#' What a sample's barcode flow shows, reconciled with the cell call.
#'
#' The flow draws called cells only. Returns the subtitle ("1,066 called
#' cells", or which called cells it leaves out and why: under min_reads
#' reads, or a round that did not resolve, which puts a barcode on no link)
#' and the number of background barcodes of the sample that the
#' co-travelling test counted but the flow does not draw.
flow_count_text <- function(dd, sample) {
  # The masks outside [ ]: inside, data.table reads `sample` as the column.
  of_sample <- dd$barcodes$sample == sample
  mine <- dd$barcodes[of_sample & dd$barcodes$is_cell, ]
  called <- dd$called_cells$n[dd$called_cells$sample == sample]
  called <- if (length(called)) called[1] else nrow(mine)
  shown <- sum(mine$unit)
  shallow <- sum(!mine$unit)
  unresolved <- called - nrow(mine)
  fmt <- label_exact()
  why <- c(if (shallow) paste0(fmt(shallow), " under ", dd$min_reads, " reads"),
           if (unresolved) paste0(fmt(unresolved), " with a round that did not resolve"))
  list(subtitle = if (shown == called) paste0(fmt(called), " called cells")
                  else paste0(fmt(shown), " of the ", fmt(called), " called cells (",
                              paste(why, collapse = ", "), " left out)"),
       background = sum(of_sample & !dd$barcodes$is_cell & dd$barcodes$unit))
}

#' Called cells travelling Round 1 -> Round 2 -> Round 3, for one sample.
#'
#' Drawn in barcodes, the unit the co-travelling test counts, but only the
#' sample's called cells (with at least `duplet_min_reads` reads): each ribbon
#' is as wide as the number of cells that went along the link. The test
#' itself runs over every barcode of the library, background included; a link
#' it calls co-travelling is red and drawn on top. At a random split every
#' ribbon of a source is about as wide as the target's share predicts. Every
#' link is drawn, so each stage holds the same cells and the ribbons are
#' rasterised (there can be thousands). The node blocks take the sample's
#' colour.
plot_barcode_flow <- function(dd, sample, title = NULL, colours = NULL) {
  # Not `sample == sample` inside [ ]: data.table reads that as the column
  # compared with itself, and every sample got the pooled barcodes.
  keep <- dd$barcodes$sample == sample & dd$barcodes$is_cell & dd$barcodes$unit
  d <- dd$barcodes[keep, ]
  if (!nrow(d)) return(NULL)
  l1 <- d[, list(value = .N), by = c("round1", "round2")]
  data.table::setnames(l1, c("round1", "round2"), c("from", "to"))
  l1$from_stage <- "Round 1"; l1$to_stage <- "Round 2"
  l2 <- d[, list(value = .N), by = c("round2", "round3")]
  data.table::setnames(l2, c("round2", "round3"), c("from", "to"))
  l2$from_stage <- "Round 2"; l2$to_stage <- "Round 3"
  links <- rbind(l1, l2)
  links <- merge(links, dd$links[, c("from_stage", "from", "to", "sticky")],
                 by = c("from_stage", "from", "to"), all.x = TRUE, sort = FALSE)
  # Nodes by plate well (A1-H12); the column says the round.
  links$from <- tag_label(links$from)
  links$to <- tag_label(links$to)
  links$fill <- ifelse(links$sticky %in% TRUE, "co-travelling", "random")
  # Co-travelling ribbons last: drawn on top of the others.
  links <- links[order(links$fill == "co-travelling", -links$value), ]
  stages <- c("Round 1", "Round 2", "Round 3")
  links$from_stage <- factor(links$from_stage, levels = stages)
  links$to_stage <- factor(links$to_stage, levels = stages)
  layout <- sankey_layout(as.data.frame(links), gap_total = 0.12)
  colour <- (colours %||% sample_palette(sample))[[sample]]
  n_sticky <- sum(links$fill == "co-travelling")
  counts <- flow_count_text(dd, sample)
  fmt <- label_exact()
  p <- plot_sankey(layout, palette = c(`co-travelling` = "#C0392B", random = "grey70"),
                   fill_by = "link", node_colours = colour, label_min_frac = 0.03,
                   value_format = fmt, title = title,
                   subtitle = paste0(counts$subtitle, "; ",
                                     if (n_sticky) paste0(n_sticky, " co-travelling link",
                                                          if (n_sticky > 1) "s", " (red)")
                                     else "no co-travelling link"))
  # Thousands of ribbons as vectors make a figure of megabytes: the checklist
  # (presets/figure_formats.csv, duplet-flow) draws them as an image.
  p + ggplot2::labs(caption = paste0(
    "Ribbons: called cells of this sample with at least ", dd$min_reads, " reads in the library. ",
    "Nodes: plate wells of each round. Red: a link along which more barcodes went than ",
    "a random split allows (false discovery rate ", scales::percent(dd$fdr), ", tested over ",
    if (isTRUE(dd$pooled)) "the combined library" else "the library",
    ", background barcodes included).",
    if (counts$background) paste0(
      " The co-travelling test also counted ", fmt(counts$background), " background barcode",
      if (counts$background > 1) "s", " of this sample (at least ", dd$min_reads,
      " reads, not a one-base error copy), not drawn.")))
}

#' Link share against the source's number of barcodes, flagged links in red.
plot_link_test <- function(dd, title = NULL) {
  r <- data.table::copy(dd$links[dd$links$source_units > 0, ])
  if (!nrow(r)) return(NULL)
  r$round <- factor(paste0(r$from_stage, " -> ", r$to_stage),
                    levels = c("Round 1 -> Round 2", "Round 2 -> Round 3"))
  r$call <- factor(ifelse(r$sticky, "co-travelling", "random"), levels = c("random", "co-travelling"))
  expected <- unique(r[, list(expected = 1 / targets[1]), by = "round"])
  r <- r[order(r$call), ]
  ggplot2::ggplot(r, ggplot2::aes(x = .data$source_units, y = .data$share)) +
    ggplot2::geom_point(ggplot2::aes(colour = .data$call), size = 0.8, alpha = 0.6, stroke = 0) +
    ggplot2::geom_hline(data = expected, ggplot2::aes(yintercept = .data$expected),
                        linetype = 3, colour = "#2C7FB8") +
    ggplot2::facet_wrap(~round, scales = "free_x") +
    ggplot2::scale_x_log10(labels = label_counts()) +
    ggplot2::scale_y_log10(labels = label_pct()) +
    ggplot2::scale_colour_manual(values = c(random = "grey70", `co-travelling` = "#C0392B"),
                                 name = NULL, drop = FALSE) +
    ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
    ggplot2::labs(title = title,
                  x = paste0("barcodes the source barcode sent on (under ", dd$min_reads,
                             " reads or 1% of their link's largest barcode left out)"),
                  y = "share of the source's reads on the link",
                  caption = paste0(
                    "one point per link; blue dots: 1/targets, the average share of a random split; ",
                    "red: more barcodes on the link than Binomial(barcodes sent on, the target's ",
                    "share of the round) allows, false discovery rate ", scales::percent(dd$fdr))) +
    mabid_theme() + ggplot2::theme(legend.position = "bottom")
}

#' Barcode codes in natural order (209 before 210).
barcode_order <- function(x) {
  u <- unique(as.character(x))
  key <- vapply(u, function(s) {
    parts <- regmatches(s, gregexpr("[0-9]+|[^0-9]+", s))[[1]]
    num <- grepl("^[0-9]+$", parts)
    parts[num] <- formatC(as.numeric(parts[num]), width = 9, flag = "0", format = "d")
    paste(parts, collapse = "")
  }, "")
  u[order(key)]
}

#' The links of one pooling round as a source x target heatmap.
#'
#' Each row is a source barcode (Round 1, or Round 2 for the second round);
#' each tile is the share of that barcode's reads that went to one next-round
#' barcode. A random split spreads a row evenly at about 1 / n targets;
#' outlined in red: a link the test calls co-travelling.
#'
#' By default the shares are over every barcode with reads, cells and
#' background, as the pooling saw them. A Round 2 well holds the cells of
#' every sample, so the Round 2 x Round 3 round is drawn for all samples
#' together (`sample = NULL`); a Round 1 well belongs to one sample.
#' `cells_only = TRUE` restricts to called cells.
plot_link_heatmap <- function(dd, sample = NULL, round = c("round1_round2", "round2_round3"),
                              cells_only = FALSE, title = NULL) {
  round <- match.arg(round)
  from <- if (round == "round1_round2") "round1" else "round2"
  to <- if (round == "round1_round2") "round2" else "round3"
  stage <- c(round1 = "Round 1", round2 = "Round 2", round3 = "Round 3")
  keep <- rep(TRUE, nrow(dd$barcodes))
  if (!is.null(sample)) keep <- keep & dd$barcodes$sample == sample
  if (cells_only) keep <- keep & dd$barcodes$is_cell
  d <- dd$barcodes[keep, ]
  if (!nrow(d)) return(NULL)
  l <- d[, list(reads = sum(as.numeric(total_reads))), by = c(from, to)]
  data.table::setnames(l, c(from, to), c("from", "to"))
  l[, share := reads / sum(reads), by = "from"]
  # The mask outside [ ]: inside, data.table reads `from` as the links' column.
  this_round <- dd$links$from_stage == stage[[from]] & dd$links$sticky
  flagged <- dd$links[this_round, c("from", "to")]
  l$sticky <- paste(l$from, l$to) %in% paste(flagged$from, flagged$to)
  l$from <- factor(l$from, levels = rev(barcode_order(l$from)))
  l$to <- factor(l$to, levels = barcode_order(l$to))
  well_labels <- function(x) tag_label(x)
  n_to <- nlevels(l$to)
  ggplot2::ggplot(l, ggplot2::aes(x = .data$to, y = .data$from, fill = .data$share)) +
    ggplot2::geom_tile() +
    ggplot2::geom_tile(data = l[l$sticky, ], fill = NA, colour = "#C0392B", linewidth = 0.5) +
    ggplot2::scale_fill_gradientn(
      colours = SEQUENTIAL_RAMP,
      trans = "log10", limits = c(min(l$share), 1), oob = scales::squish,
      labels = label_pct_decade(), name = paste0("share of the\n", stage[[from]], " barcode's\nreads")) +
    ggplot2::scale_x_discrete(position = "top", labels = well_labels) +
    ggplot2::scale_y_discrete(labels = well_labels) +
    ggplot2::labs(title = title, x = paste0(stage[[to]], " barcode"), y = paste0(stage[[from]], " barcode"),
                  caption = paste0(
                    "one row per ", stage[[from]], " barcode, one column per ", stage[[to]],
                    " barcode; colour: the share of the row's reads (", if (cells_only) "called cells" else "every barcode, cells and background", ") in that ",
                    stage[[to]], " barcode. A random split gives about 1/", n_to,
                    " (", scales::percent(1 / n_to, accuracy = 0.1), ") per tile; outlined: ",
                    "more barcodes on the link than a random split allows.")) +
    mabid_theme() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 0, vjust = 0.5,
                                                       size = theme_spec()$base_size - 4),
                   axis.text.y = ggplot2::element_text(size = theme_spec()$base_size - 4),
                   panel.grid = ggplot2::element_blank())
}
