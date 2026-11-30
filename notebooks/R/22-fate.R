# Read fate as stage blocks: where every ligation went, stage by stage.
#
# Drawn from the pipeline's read-fate table (statistics/read_fate), which
# follows each fragment, failed ones included, to the first test it failed.
# The tag statistics cannot give this: they count records rather than
# fragments, and test the alignment before the barcode, so a read that never
# aligned has no barcode verdict there.
#
# The unit is the ligation. A fragment has two ligation sites, DPM1 and DPM2,
# so the library is twice the fragment count, and a block's height is the
# number of sites it holds. A fragment with one DPM missing puts its found
# ligation in "DPM1 missing" or "DPM2 missing" and its empty site in "No DPM".
# A fragment whose cell barcode is incomplete is lost with both its sites.

#' The run's read-fate table, or NULL without one (make_readstats off).
read_fate <- function(path) {
  if (!length(path) || !file.exists(path[1])) return(NULL)
  d <- data.table::fread(path[1], showProgress = FALSE, na.strings = NULL)
  d$topology[is.na(d$topology)] <- ""
  as.data.frame(d)
}

#' Fragments the demultiplexer did not write, by barcode class.
#'
#' A single-cell run drops reads whose barcode did not resolve before the
#' aligner (align_incomplete_barcodes off), so they are absent from the
#' read-fate table but still counted, by which slots resolved, in the demux
#' statistics. Classified as the pipeline's `barcode_class` does: any missing
#' non-DPM slot (cell barcode, ligation tag, UMI) is `cell_barcode_incomplete`
#' whatever the DPMs did; otherwise by the two DPMs. NULL when nothing was
#' dropped.
#'
#' On a multi-genome plate the demultiplexer also counts the dropped reads per
#' genome, by the Round 1 tag that names it (`not_written=<genome>;<presence>`),
#' and `genome` selects that reference's share. A run from before those
#' counts has none, and gives NULL rather than another genome's reads.
#'
#' @param demux a [read_demux()] result.
#' @param genome the reference to count for, or NULL for the whole library.
demux_not_aligned <- function(demux, genome = NULL) {
  dropped <- stat_value(demux$summary, "unusable_not_written")
  d <- demux$detail
  if (!dropped || is.null(d) || !nrow(d)) return(NULL)
  meta <- c("R1", "r1_resolved", "umi_resolved", "reads", "slots_resolved",
            "n_slots", "complete")
  slots <- setdiff(names(d), meta)
  other <- setdiff(slots, "DPM")
  cell_missing <- !d$umi_resolved |
    (if (length(other)) rowSums(as.matrix(d[, other, drop = FALSE]) == ".") > 0 else FALSE)
  dpm1 <- d$R1 != "."
  dpm2 <- if ("DPM" %in% slots) d$DPM != "." else rep(TRUE, nrow(d))
  class <- ifelse(cell_missing, "cell_barcode_incomplete",
             ifelse(!dpm1 & !dpm2, "no_dpm",
               ifelse(!dpm1, "dpm1_missing",
                 ifelse(!dpm2, "dpm2_missing", "cell_barcode_incomplete"))))
  if (!is.null(genome)) {
    keys <- names(demux$summary)
    prefix <- paste0("not_written=", genome, ";")
    mine <- startsWith(keys, prefix)
    if (!any(mine)) return(NULL)
    row_of <- match(substring(keys[mine], nchar(prefix) + 1), demux$spec)
    return(tapply(unname(demux$summary[mine]), class[row_of], sum))
  }
  counts <- tapply(d$reads, class, sum)
  # Every unresolved read is dropped on a single-cell run; the scale only
  # matters if a run ever wrote some of them.
  counts * dropped / sum(d$reads)
}

#' Blocks per stage, in the order they stack from the bottom up. Blocks that
#' carry ligations on to the next stage come first, so the surviving flow sits
#' on the baseline of every column.
FATE_STAGES <- list(
  Total        = "Library",
  Demultiplex  = c("BC complete", "DPM1 missing", "DPM2 missing", "No DPM",
                   "BC incomplete"),
  Alignment    = c("Mapped", "Low MAPQ", "Spliced", "Unmapped"),
  Motif        = c("Motif", "No motif", "Mate no motif", "Other QC"),
  Topology     = c("Cis", "Mate unaligned", "Rescued cis", "Trans"),
  Deduplication = c("Unique", "Duplicate")
)

#' Ligation events per stage and block, by epitope.
#'
#' @param fate the read-fate table.
#' @param allow_one_dpm whether the run counts a fragment with one DPM (the
#'   pipeline's allow_one_dpm): its found ligation then carries on, drawn grey.
#' @param count_trans whether trans pairs are counted (count_trans_pairs).
#' @param not_aligned fragments the demultiplexer did not pass on to the
#'   aligner, by barcode class (see [demux_not_aligned()]): single-cell runs
#'   since align_incomplete_barcodes drop unresolved barcodes before the
#'   aligner, so they never reach the read-fate table, which is built from the
#'   BAM. Added to the same Demultiplex blocks the table's own rows fill, so a
#'   run looks the same either way -- except that the found ligation of a
#'   one-DPM fragment has no epitope here, the demux statistics not recording
#'   which DPM it was.
#' @return data.frame with stage, block, epitope (NA where there is none),
#'   events and status: library, pass, optional (counted only by a setting:
#'   one-DPM ligations, rescued pairs), duplicate, or fail.
fate_events <- function(fate, allow_one_dpm = FALSE, count_trans = FALSE,
                        not_aligned = NULL) {
  if (is.null(fate) || !nrow(fate)) return(NULL)
  f <- fate
  n <- f$fragments
  demux_failed <- f$outcome %in% c("barcode_incomplete", "umi_missing", "not_demultiplexed")
  one_dpm <- f$barcode %in% c("dpm1_missing", "dpm2_missing")
  cell_lost <- f$barcode == "cell_barcode_incomplete" |
    (f$barcode == "complete" & demux_failed)
  one_dpm_counted <- one_dpm & !demux_failed & allow_one_dpm

  # A block with no rows (no one-DPM fragments, say, once a run stops
  # aligning unresolved barcodes) is simply absent, not a one-row frame
  # built from zero-length columns.
  row <- function(stage, block, epitope, events, status) {
    if (!length(block) || !length(events)) return(NULL)
    data.frame(stage = stage, block = block, epitope = epitope, events = events,
               status = status, stringsAsFactors = FALSE)
  }

  # Ligations that clear demultiplexing, one unit per (fragment row, end).
  ok <- f$barcode == "complete" & !demux_failed
  units <- rbind(
    data.frame(i = which(ok), epitope = f$epitope1[ok], events = n[ok]),
    data.frame(i = which(ok), epitope = f$epitope2[ok], events = n[ok]),
    data.frame(i = which(one_dpm_counted),
               epitope = ifelse(f$barcode[one_dpm_counted] == "dpm1_missing",
                                f$epitope2[one_dpm_counted], f$epitope1[one_dpm_counted]),
               events = n[one_dpm_counted]))
  units$outcome <- f$outcome[units$i]
  units$topology <- f$topology[units$i]
  units$optional <- one_dpm_counted[units$i]

  na <- function(class) {
    v <- if (is.null(not_aligned)) NA else not_aligned[class]
    if (!length(v) || is.na(v)) 0 else unname(v)
  }
  na_dpm1 <- na("dpm1_missing")
  na_dpm2 <- na("dpm2_missing")
  found_end <- ifelse(f$barcode == "dpm1_missing", f$epitope2, f$epitope1)
  out <- list(
    row("Total", "Library", NA, 2 * (sum(n) + sum(not_aligned)), "library"),
    row("Demultiplex", "BC complete", units$epitope[!units$optional],
        units$events[!units$optional], "pass"),
    row("Demultiplex", ifelse(f$barcode[one_dpm] == "dpm1_missing", "DPM1 missing", "DPM2 missing"),
        found_end[one_dpm], n[one_dpm], ifelse(one_dpm_counted[one_dpm], "optional", "fail")),
    if (na_dpm1 > 0) row("Demultiplex", "DPM1 missing", NA, na_dpm1, "fail"),
    if (na_dpm2 > 0) row("Demultiplex", "DPM2 missing", NA, na_dpm2, "fail"),
    row("Demultiplex", "No DPM", NA,
        sum(2 * n[f$barcode == "no_dpm" & !cell_lost]) + sum(n[one_dpm]) +
          2 * na("no_dpm") + na_dpm1 + na_dpm2, "fail"),
    row("Demultiplex", "BC incomplete", NA,
        sum(2 * n[cell_lost]) + 2 * na("cell_barcode_incomplete"), "fail"))

  # The rest is one ladder: each stage keeps what the one before passed.
  stage <- function(name, block, status, keep) {
    out[[length(out) + 1]] <<- row(name, block, units$epitope, units$events,
                                   ifelse(units$optional & status == "pass", "optional", status))
    units <<- units[keep, , drop = FALSE]
  }
  o <- units$outcome
  stage("Alignment",
        ifelse(o == "unmapped", "Unmapped",
          ifelse(o %in% c("low_mapq", "below_mapq"), "Low MAPQ",
            ifelse(o == "splice_evidence", "Spliced", "Mapped"))),
        ifelse(o %in% c("unmapped", "low_mapq", "below_mapq", "splice_evidence"), "fail", "pass"),
        !o %in% c("unmapped", "low_mapq", "below_mapq", "splice_evidence"))
  o <- units$outcome
  motif_fail <- !o %in% c("pass", "duplicate")
  stage("Motif",
        ifelse(o == "no_motif_nearby", "No motif",
          ifelse(o == "mate_no_motif_nearby", "Mate no motif",
            ifelse(motif_fail, "Other QC", "Motif"))),
        ifelse(motif_fail, "fail", "pass"), !motif_fail)
  if (any(nzchar(units$topology))) {
    t <- units$topology
    block <- c(cis = "Cis", single = "Mate unaligned", rescued = "Rescued cis",
               trans = "Trans")[t]
    block[is.na(block)] <- "Mate unaligned"
    status <- ifelse(t == "rescued", "optional",
                     ifelse(t == "trans" & !count_trans, "fail", "pass"))
    stage("Topology", unname(block), status, status != "fail")
    # A rescued pair carries on as optional, whatever its barcode did.
    units$optional <- units$optional | units$topology == "rescued"
  }
  # A library that was not deduplicated (bulk: no cell barcode to tell two
  # molecules at one cut site apart) has no duplicate outcome at all, and a
  # column calling everything "Unique" would claim a test that never ran.
  if (any(f$outcome == "duplicate")) {
    dup <- units$outcome == "duplicate"
    out[[length(out) + 1]] <- row("Deduplication", ifelse(dup, "Duplicate", "Unique"),
                                  units$epitope, units$events,
                                  ifelse(dup, "duplicate", ifelse(units$optional, "optional", "pass")))
  }

  d <- do.call(rbind, out)
  d <- stats::aggregate(events ~ stage + block + epitope + status,
                        transform(d, epitope = ifelse(is.na(epitope), "", epitope)), sum)
  d$epitope[d$epitope == ""] <- NA
  d[d$events > 0, , drop = FALSE]
}

#' Stack the blocks of every stage from the baseline up.
fate_layout <- function(events, width = 0.5, pad = 0.004) {
  stages <- intersect(names(FATE_STAGES), unique(events$stage))
  total <- sum(events$events[events$stage == "Total"])
  blocks <- stats::aggregate(events ~ stage + block, events, sum)
  # A block is optional or failed as a whole; a block mixing counted and
  # optional ligations (rescued pairs further on) is drawn as counted.
  rank <- c(library = 0, pass = 1, optional = 2, duplicate = 3, fail = 4)
  key <- paste(events$stage, events$block)
  best <- tapply(rank[events$status], key, min)
  blocks$status <- names(rank)[best[paste(blocks$stage, blocks$block)] + 1]
  blocks$x <- match(blocks$stage, stages)
  blocks$order <- vapply(seq_len(nrow(blocks)), function(i)
    match(blocks$block[i], FATE_STAGES[[blocks$stage[i]]]), integer(1))
  blocks <- blocks[order(blocks$x, blocks$order), ]
  blocks$h <- blocks$events / total
  blocks <- do.call(rbind, lapply(split(blocks, blocks$x), function(d) {
    d$ymax <- cumsum(d$h + pad) - pad
    d$ymin <- d$ymax - d$h
    d
  }))
  blocks$xmin <- blocks$x - width / 2
  blocks$xmax <- blocks$x + width / 2
  list(blocks = blocks, stages = stages, total = total, width = width)
}

#' The headline numbers of a read-fate figure, as the "All" tab draws them:
#' the library in ligations (two per fragment) and what the last stage keeps.
fate_summary <- function(events) {
  if (is.null(events) || !nrow(events)) return(NULL)
  lay <- fate_layout(events)
  last <- lay$blocks[lay$blocks$x == max(lay$blocks$x), ]
  c(ligations = lay$total, fragments = lay$total / 2,
    kept = sum(last$events[last$status == "pass"]),
    kept_by_setting = sum(last$events[last$status == "optional"]))
}

#' Fill colours: the report's own, black for what is lost, grey for what only
#' a setting lets through.
FATE_FILL <- c(library = ACCENT_DARK, pass = unname(QC_PALETTE["pass"]),
               optional = "grey62", duplicate = unname(QC_PALETTE["duplicate"]),
               fail = "black")

#' What each fill means, for the legend of the tab that has no epitope legend.
FATE_STATUS_LABELS <- c(library = "library", pass = "kept", optional = "kept by a setting",
                        duplicate = "duplicate", fail = "lost")

#' Both tabs carry a two-row legend at the bottom, so their panels are the
#' same size and do not jump when switching between them.
fate_legend <- function() ggplot2::guide_legend(nrow = 2, byrow = TRUE)

#' The per-epitope key for ligations whose DPM, and so epitope, is unknown.
NO_EPITOPE <- "epitope unknown"

#' Stage blocks for read fate.
#'
#' @param events output of `fate_events`.
#' @param by_epitope split every block from demultiplexing on into epitope
#'   segments. Kept ligations are drawn in their epitope's colour; optional,
#'   duplicate and lost ones in a lighter shade of it; ligations whose epitope
#'   is not known (a DPM that never resolved) in black.
plot_read_fate <- function(events, by_epitope = FALSE, title = NULL, caption = NULL) {
  if (is.null(events) || !nrow(events)) return(NULL)
  lay <- fate_layout(events)
  b <- lay$blocks
  w <- lay$width
  base <- theme_spec()$base_size

  # Bands between columns: what one stage hands to the next.
  cont <- b[b$status %in% c("library", "pass", "optional"), ]
  tops <- tapply(cont$ymax, cont$x, max)
  heights <- tapply(b$ymax, b$x, max)
  bands <- do.call(rbind, lapply(seq_len(length(lay$stages) - 1), function(i) {
    if (is.na(tops[as.character(i)])) return(NULL)
    data.frame(id = i, x = c(i + w / 2, i + 1 - w / 2, i + 1 - w / 2, i + w / 2),
               y = c(0, 0, heights[as.character(i + 1)], tops[as.character(i)]))
  }))

  p <- ggplot2::ggplot() +
    ggplot2::geom_polygon(data = bands, ggplot2::aes(.data$x, .data$y, group = .data$id),
                          fill = "grey88", colour = NA)

  if (by_epitope) {
    seg <- events[events$stage != "Total", ]
    seg$epitope[is.na(seg$epitope)] <- NO_EPITOPE
    seg <- stats::aggregate(events ~ stage + block + epitope, seg, sum)
    seg <- merge(seg, b[, c("stage", "block", "ymin", "xmin", "xmax", "status")],
                 by = c("stage", "block"))
    seg <- seg[order(seg$stage, seg$block, seg$epitope), ]
    seg <- do.call(rbind, lapply(split(seg, paste(seg$stage, seg$block)), function(d) {
      d$top <- d$ymin + cumsum(d$events) / lay$total
      d$bottom <- d$top - d$events / lay$total
      d
    }))
    seg$alpha <- ifelse(seg$status %in% c("optional", "duplicate", "fail") &
                          seg$epitope != NO_EPITOPE, 0.45, 1)
    epitopes <- sort(setdiff(unique(seg$epitope), NO_EPITOPE))
    colours <- c(epitope_colours(epitopes),
                 if (any(seg$epitope == NO_EPITOPE)) stats::setNames("grey15", NO_EPITOPE))
    segmented <- paste(b$stage, b$block) %in% paste(seg$stage, seg$block)
    whole <- b[!segmented, ]
    p <- p +
      ggplot2::geom_rect(data = whole, ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax,
                                                    ymin = .data$ymin, ymax = .data$ymax),
                         fill = FATE_FILL[whole$status], colour = NA) +
      # A white base under the translucent segments, so a lighter shade reads
      # as lighter rather than as the band behind it.
      ggplot2::geom_rect(data = b[segmented, ], ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax,
                                                             ymin = .data$ymin, ymax = .data$ymax),
                         fill = "white", colour = NA) +
      ggplot2::geom_rect(data = seg, ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax,
                                                  ymin = .data$bottom, ymax = .data$top,
                                                  fill = .data$epitope, alpha = .data$alpha),
                         colour = NA) +
      ggplot2::scale_fill_manual(values = colours, breaks = names(colours), name = NULL,
                                 guide = fate_legend()) +
      ggplot2::scale_alpha_identity()
  } else {
    b$meaning <- factor(FATE_STATUS_LABELS[b$status], levels = FATE_STATUS_LABELS)
    p <- p + ggplot2::geom_rect(data = b, ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax,
                                                       ymin = .data$ymin, ymax = .data$ymax,
                                                       fill = .data$meaning),
                                colour = NA) +
      ggplot2::scale_fill_manual(values = stats::setNames(FATE_FILL, FATE_STATUS_LABELS),
                                 name = NULL, guide = fate_legend())
  }
  p <- p + ggplot2::geom_rect(data = b, ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax,
                                                     ymin = .data$ymin, ymax = .data$ymax),
                              fill = NA, colour = "grey15", linewidth = 0.25)

  # Labels inside a block that can hold two lines, beside it otherwise.
  b$label <- paste0(b$block, "\n", label_counts()(b$events), " (",
                    scales::percent(b$h, accuracy = 0.1), ")")
  inside <- b$h >= 0.045
  dark <- b$status %in% c("library", "pass", "fail")
  label_size <- base / ggplot2::.pt * 0.72
  # Over epitope segments a label needs a box to stay legible; over a block of
  # one colour it does not.
  boxed <- inside & by_epitope & b$stage != "Total" &
    paste(b$stage, b$block) %in% if (by_epitope) paste(seg$stage, seg$block) else character()
  plain <- inside & !boxed
  p <- p + ggplot2::geom_text(
    data = b[plain, ], ggplot2::aes(x = .data$x, y = (.data$ymin + .data$ymax) / 2,
                                    label = .data$label),
    colour = ifelse(dark[plain], "white", "black"), size = label_size, lineheight = 0.9)
  if (any(boxed)) {
    p <- p + ggplot2::geom_label(
      data = b[boxed, ], ggplot2::aes(x = .data$x, y = (.data$ymin + .data$ymax) / 2,
                                      label = .data$label),
      size = label_size, lineheight = 0.9, linewidth = 0, fill = "white", alpha = 0.8)
  }
  if (any(!inside)) {
    p <- p + ggrepel::geom_text_repel(
      data = b[!inside, ], ggplot2::aes(x = .data$xmax, y = (.data$ymin + .data$ymax) / 2,
                                        label = .data$label),
      hjust = 0, direction = "y", nudge_x = 0.05, lineheight = 0.85,
      size = label_size * 0.85, segment.size = 0.2, segment.colour = "grey40",
      min.segment.length = 0, box.padding = 0.06, max.overlaps = Inf, seed = 1)
  }

  p +
    ggplot2::scale_x_continuous(breaks = seq_along(lay$stages), labels = lay$stages,
                                expand = ggplot2::expansion(add = c(0.3, 0.6))) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.02))) +
    ggplot2::labs(title = title, caption = if (!is.null(caption)) wrap_text(caption),
                  x = NULL, y = NULL) +
    mabid_theme() +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(), panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(), panel.border = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(face = "bold"),
      legend.position = "bottom")
}

#' The caption the two read-fate tabs share. `paired` adds the settings that
#' only a paired-end run has: the cis rescue and the trans pairs.
fate_caption <- function(allow_one_dpm, count_trans, paired, deduplicated = TRUE,
                         not_aligned = FALSE) {
  paste0(
    "Counted in ligation events: a fragment has two ligation sites, so the library is ",
    "twice its fragments. A fragment with one DPM missing puts its found ligation ",
    "in DPM1 or DPM2 missing and its empty site in No DPM. Black is lost; grey is ",
    "kept only by a setting. ",
    if (allow_one_dpm) "allow_one_dpm is on, so one-DPM ligation events carry on (grey)." else
      "allow_one_dpm is off, so one-DPM ligation events are lost (black).",
    if (paired) paste0(
      " Rescued cis pairs are grey; trans pairs are ",
      if (count_trans) "counted." else "excluded (count_trans_pairs is off).") else "",
    if (deduplicated) "" else
      " This library is not deduplicated (bulk), so there is no deduplication stage.",
    if (!not_aligned) "" else paste0(
      " Fragments whose barcode did not resolve were not aligned; their Demultiplex ",
      "blocks come from the demultiplexing statistics, which do not record a DPM's ",
      "epitope."),
    " Per epitope, every block from demultiplexing on is split by epitope: kept ",
    "ligation events in the epitope's colour, optional, duplicate and lost ones in a ",
    "lighter shade of it, and ligation events whose DPM never resolved (so whose ",
    "epitope is unknown) in black.")
}
