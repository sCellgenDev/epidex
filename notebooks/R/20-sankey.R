# A sankey that conserves its counts.
#
# The previous reports drew this with ggsankey, which lays out every node at
# full height regardless of how much flow reaches it and carries every stream
# to the last stage whether or not it exists there. Reads that end at
# `unmapped` have no QC outcome, so those streams were invented.
#
# This draws the diagram from an explicit link table instead: a node is as tall
# as the flow through it, and a node with no outgoing links simply ends.

#' Lay out a sankey from a link table.
#'
#' @param links data.frame with `from_stage`, `from`, `to_stage`, `to`, `value`.
#'   Stages must be given in plotting order as a factor, or they are ordered by
#'   first appearance.
#' @param gap fraction of the total flow left blank between nodes of one stage.
#' @param gap_total instead of `gap`: the fraction of the total flow left blank
#'   in each stage, shared out over its gaps, so a stage of 96 nodes and one
#'   of 8 span the same height.
#' @return list(nodes, ribbons) ready for `geom_rect` and `geom_polygon`.
sankey_layout <- function(links, gap = 0.02, node_order = NULL, gap_total = NULL) {
  links <- as.data.frame(links)
  stages <- unique(c(as.character(links$from_stage), as.character(links$to_stage)))
  if (!is.factor(links$from_stage)) {
    links$from_stage <- factor(links$from_stage, levels = stages)
    links$to_stage   <- factor(links$to_stage,   levels = stages)
  }
  stages <- levels(links$from_stage)

  # A node's height is the flow through it: incoming where there is incoming,
  # outgoing otherwise (the first stage has no incoming).
  incoming <- stats::aggregate(value ~ to_stage + to, links, sum)
  names(incoming) <- c("stage", "node", "value")
  outgoing <- stats::aggregate(value ~ from_stage + from, links, sum)
  names(outgoing) <- c("stage", "node", "value")
  nodes <- merge(incoming, outgoing, by = c("stage", "node"), all = TRUE,
                 suffixes = c("_in", "_out"))
  nodes$value <- pmax(nodes$value_in, nodes$value_out, na.rm = TRUE)
  nodes$stage <- factor(as.character(nodes$stage), levels = stages)

  total <- max(stats::aggregate(value ~ stage, nodes, sum)$value)
  pad <- gap * total

  # Stack the nodes of each stage from the top down, in the requested order.
  nodes <- do.call(rbind, lapply(split(nodes, nodes$stage), function(d) {
    if (!nrow(d)) return(d)
    ord <- if (!is.null(node_order)) {
      order(match(d$node, node_order), -d$value)
    } else {
      order(-d$value)
    }
    d <- d[ord, , drop = FALSE]
    if (!is.null(gap_total)) pad <- gap_total * total / max(nrow(d) - 1, 1)
    d$ymax <- cumsum(d$value + pad) - pad
    d$ymin <- d$ymax - d$value
    d$rank <- seq_len(nrow(d))
    d
  }))
  rownames(nodes) <- NULL
  nodes$x <- as.integer(nodes$stage)

  key <- function(stage, node) paste(stage, node, sep = "\r")
  node_index <- stats::setNames(seq_len(nrow(nodes)), key(nodes$stage, nodes$node))
  rank_of <- stats::setNames(nodes$rank, names(node_index))

  links$from_key <- key(links$from_stage, links$from)
  links$to_key   <- key(links$to_stage,   links$to)
  links$from_rank <- rank_of[links$from_key]
  links$to_rank   <- rank_of[links$to_key]

  # Allocate each link a band inside its source node and inside its target
  # node. Sorting the source's links by the target's rank (and vice versa) is
  # what stops the ribbons crossing each other unnecessarily.
  links$.row <- seq_len(nrow(links))
  allocate <- function(df, group_key, sort_by, ymin_col, ymax_col) {
    out <- do.call(rbind, lapply(split(df, df[[group_key]]), function(d) {
      d <- d[order(d[[sort_by]]), , drop = FALSE]
      base <- nodes$ymin[node_index[d[[group_key]][1]]]
      offs <- c(0, utils::head(cumsum(d$value), -1))
      d[[ymin_col]] <- base + offs
      d[[ymax_col]] <- base + offs + d$value
      d
    }))
    out[order(out$.row), , drop = FALSE]
  }
  links <- allocate(links, "from_key", "to_rank", "y0min", "y0max")
  links <- allocate(links, "to_key", "from_rank", "y1min", "y1max")

  # Draw each ribbon as a polygon whose two edges follow a sigmoid, so the
  # ribbon leaves and meets its nodes horizontally.
  t <- seq(0, 1, length.out = 40)
  smooth <- 1 / (1 + exp(-12 * (t - 0.5)))
  ribbons <- do.call(rbind, lapply(seq_len(nrow(links)), function(i) {
    l <- links[i, ]
    x <- as.integer(l$from_stage) + t * (as.integer(l$to_stage) - as.integer(l$from_stage))
    upper <- l$y0min + smooth * (l$y1min - l$y0min)
    lower <- l$y0max + smooth * (l$y1max - l$y0max)
    data.frame(
      id    = i,
      x     = c(x, rev(x)),
      y     = c(upper, rev(lower)),
      from  = l$from,
      to    = l$to,
      value = l$value,
      stringsAsFactors = FALSE
    )
  }))

  list(nodes = nodes, ribbons = ribbons, links = links, total = total,
       stages = stages)
}

#' Draw a laid-out sankey.
#'
#' @param layout output of `sankey_layout`.
#' @param fill_by `"auto"` (the default) colours each ribbon by whichever of
#'   its two endpoints sits in the busier stage, which is the one carrying the
#'   information: flows out of a single library node take their colour from the
#'   epitope they go to, flows into a single `mapped` node from the epitope
#'   they came from. `"from"` and `"to"` force one or the other; `"link"`
#'   takes a `fill` column the caller put on the links.
#' @param palette named colour vector covering the node names used for fill.
#' @param node_width half-width of a node rectangle, in stage units.
plot_sankey <- function(layout, palette, fill_by = c("auto", "to", "from", "link"),
                        node_width = 0.06, label_min_frac = 0.02,
                        title = NULL, subtitle = NULL, value_format = label_counts(),
                        node_colours = NULL) {
  fill_by <- match.arg(fill_by)
  nodes <- layout$nodes
  ribbons <- layout$ribbons
  # node_colours: a colour per node name (or one colour for every node), for
  # when the nodes mean something other than the link categories -- the
  # duplet flow colours them by sample. Keyed apart from the link fills so a
  # node name can never collide with a link category.
  node_fill <- as.character(nodes$node)
  if (!is.null(node_colours)) {
    lookup <- if (length(node_colours) == 1 && is.null(names(node_colours)))
      stats::setNames(rep(node_colours, length(node_fill)), node_fill) else node_colours
    node_fill <- paste0("node::", nodes$node)
    palette <- c(palette, stats::setNames(unname(lookup[as.character(nodes$node)]), node_fill))
  }
  nodes$fill_key <- node_fill

  if (fill_by == "link") {
    # The caller classified the links itself (a `fill` column on the links).
    ribbons$fill <- layout$links$fill[ribbons$id]
  } else if (fill_by == "auto") {
    per_stage <- table(nodes$stage)
    links <- layout$links
    from_wins <- per_stage[as.character(links$from_stage)] >=
      per_stage[as.character(links$to_stage)]
    choice <- ifelse(from_wins, links$from, links$to)
    ribbons$fill <- choice[ribbons$id]
  } else {
    ribbons$fill <- ribbons[[fill_by]]
  }

  colour_for <- function(x) {
    x <- as.character(x)
    out <- unname(palette[x])
    out[is.na(out)] <- "grey70"
    stats::setNames(out, x)
  }

  nodes$frac <- nodes$value / layout$total
  nodes$label <- paste0(nodes$node, "\n", value_format(nodes$value),
                        "  (", scales::percent(nodes$frac, accuracy = 0.1), ")")
  nodes$show <- nodes$frac >= label_min_frac

  ggplot2::ggplot() +
    ggplot2::geom_polygon(
      data = ribbons,
      ggplot2::aes(x = .data$x, y = .data$y, group = .data$id, fill = .data$fill),
      alpha = 0.45, colour = NA) +
    ggplot2::geom_rect(
      data = nodes,
      ggplot2::aes(xmin = .data$x - node_width, xmax = .data$x + node_width,
                   ymin = .data$ymin, ymax = .data$ymax, fill = .data$fill_key),
      colour = "grey20", linewidth = 0.2) +
    ggrepel::geom_text_repel(
      data = nodes[nodes$show, , drop = FALSE],
      ggplot2::aes(x = .data$x + node_width, y = (.data$ymin + .data$ymax) / 2,
                   label = .data$label),
      hjust = 0, direction = "y", nudge_x = 0.04, box.padding = 0.15,
      min.segment.length = 0.2, segment.size = 0.2, segment.colour = "grey50",
      size = theme_spec()$base_size / .pt * 0.85, lineheight = 0.95) +
    ggplot2::scale_fill_manual(
      values = colour_for(unique(c(as.character(nodes$fill_key), as.character(ribbons$fill)))),
      guide  = "none") +
    ggplot2::scale_x_continuous(
      breaks = seq_along(layout$stages), labels = layout$stages,
      # The stage names are centred on their nodes, so the first one hangs half
      # its width to the left of x = 1 and the value labels hang to the right of
      # the last node. Both ends need room or one of them is silently cropped.
      expand = ggplot2::expansion(mult = c(0.10, 0.26))) +
    ggplot2::scale_y_reverse() +
    ggplot2::labs(title = title, subtitle = subtitle, x = NULL, y = NULL) +
    mabid_theme() +
    ggplot2::theme(
      # Both levels have to be blanked: mabid_theme() sets panel.grid.major,
      # and the broader panel.grid does not override the more specific element.
      panel.grid = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      panel.border = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(face = "bold")
    )
}

# ------------------------------------------------- MAbID-specific builders ---

#' Classify an epitope pair into the ligation classes the chemistry produces.
ligation_class <- function(epitope1, epitope2) {
  ifelse(epitope1 == "RNA" | epitope2 == "RNA", "RNA",
    ifelse(epitope2 == "None" | epitope1 == "None", "one ligation",
      ifelse(epitope1 == epitope2, "homotone", "heterotone")))
}

#' Read fate, counted in reads and conserved exactly.
#'
#' Stages: library -> ligation class -> alignment -> outcome. Reads that do not
#' align stop at `unmapped`; nothing is carried past the stage where it ends.
sankey_read_fate <- function(tagstats) {
  d <- tagstats$detail
  d$class <- ligation_class(d$epitope1, d$epitope2)
  d$aligned <- ifelse(d$stage == "unmapped", "unmapped", "mapped")

  lib <- tagstats$library
  agg <- function(formula, data) stats::aggregate(formula, data, sum)

  l1 <- agg(reads ~ class, d)
  l1 <- data.frame(from_stage = "library", from = lib,
                   to_stage = "ligation", to = l1$class, value = l1$reads)

  l2 <- agg(reads ~ class + aligned, d)
  l2 <- data.frame(from_stage = "ligation", from = l2$class,
                   to_stage = "alignment", to = l2$aligned, value = l2$reads)

  # Only mapped reads have an outcome; unmapped is where that stream ends.
  mapped <- d[d$aligned == "mapped", , drop = FALSE]
  l3 <- agg(reads ~ outcome, mapped)
  l3 <- data.frame(from_stage = "alignment", from = "mapped",
                   to_stage = "outcome", to = l3$outcome, value = l3$reads)

  rbind(l1, l2, l3)
}

#' Read fate per epitope, counted in ligation events.
#'
#' A fragment carries two DPM ligations and contributes one count to each
#' epitope named in `ep`, which is how the pipeline itself counts into the
#' matrices. Totals here are therefore twice the read count, and the subtitle
#' says so rather than leaving it to be discovered.
sankey_epitope_fate <- function(tagstats, epitopes = NULL) {
  d <- tagstats$detail
  long <- rbind(
    data.frame(epitope = d$epitope1, outcome = d$outcome, stage = d$stage, reads = d$reads),
    data.frame(epitope = d$epitope2, outcome = d$outcome, stage = d$stage, reads = d$reads)
  )
  long <- long[long$epitope != "None", , drop = FALSE]
  if (!is.null(epitopes)) long <- long[long$epitope %in% epitopes, , drop = FALSE]
  long$aligned <- ifelse(long$stage == "unmapped", "unmapped", "mapped")

  lib <- tagstats$library
  l1 <- stats::aggregate(reads ~ epitope, long, sum)
  l1 <- data.frame(from_stage = "library", from = lib,
                   to_stage = "epitope", to = l1$epitope, value = l1$reads)

  l2 <- stats::aggregate(reads ~ epitope + aligned, long, sum)
  l2 <- data.frame(from_stage = "epitope", from = l2$epitope,
                   to_stage = "alignment", to = l2$aligned, value = l2$reads)

  mapped <- long[long$aligned == "mapped", , drop = FALSE]
  l3 <- stats::aggregate(reads ~ epitope + outcome, mapped, sum)
  l3 <- data.frame(from_stage = "alignment", from = "mapped",
                   to_stage = "outcome", to = l3$outcome, value = l3$reads)
  l3 <- stats::aggregate(value ~ from_stage + from + to_stage + to, l3, sum)

  rbind(l1, l2, l3)
}

#' Palette covering every node either builder can produce.
sankey_palette <- function(library_name, epitopes = character()) {
  fixed <- c(
    stats::setNames("grey25", library_name),
    homotone       = unname(LIGATION_PALETTE["homotone"]),
    heterotone     = unname(LIGATION_PALETTE["heterotone"]),
    `one ligation` = "#8C8C8C",
    RNA            = unname(EPITOPE_PALETTE["RNA"]),
    mapped         = "#4D7FA8",
    QC_PALETTE
  )
  # The caller usually passes every node name rather than only the epitopes,
  # and epitope_colours() would then hand `mapped` and `duplicate` a grey.
  # Indexing a named vector returns the FIRST match, so the stage and QC
  # colours have to be the ones that survive.
  extra <- epitope_colours(setdiff(epitopes, names(fixed)))
  c(fixed, extra)
}
