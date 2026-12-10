# Genome browser tracks, drawn with ggplot.
#
# Replaces the Gviz/plotgardener track code. Everything is a ggplot, so the
# report's theme controls the track panels as well, the axis labels obey the
# same rotation rules as every other figure, and nothing is rendered to a
# temporary PNG and read back in.

# --------------------------------------------------------------- regions ----

#' Strip or add the `chr` prefix so two objects can be compared.
#'
#' Pipeline references are Ensembl-styled (`1`), most public annotation is UCSC
#' (`chr1`). Rather than decide which is right, everything is compared with the
#' prefix removed.
bare_chrom <- function(x) sub("^chr", "", as.character(x))

#' Resolve a region specification.
#'
#' @param x either a region string (`chr1:1,000,000-1,200,000`, commas and the
#'   `chr` prefix both optional), a whole contig (`chr19`), or a gene symbol.
#' @param genes a GRanges of gene models, needed only to resolve a symbol.
#' @param flank bases added either side of a GENE. A single number pads both
#'   ends; a pair pads upstream and downstream. It is what turns "Sox2" into a
#'   usable window, and it is deliberately not applied to an explicit region:
#'   coordinates someone typed are the region they meant.
#' @param chrom_sizes named integer vector, used to clamp the window to the
#'   contig.
#' @return list(chrom, start, end, label, gene)
resolve_region <- function(x, genes = NULL, flank = 0, chrom_sizes = NULL) {
  stopifnot(length(x) == 1)
  flank <- rep_len(flank, 2)
  clean <- gsub(",", "", x)

  # A bare contig name (`chr19`, or `19` on an Ensembl reference) is the whole
  # contig. Checked against the reference rather than by pattern, so a gene
  # symbol can never be mistaken for one.
  contig <- if (is.null(chrom_sizes)) NA_integer_ else
    match(bare_chrom(clean), bare_chrom(names(chrom_sizes)))
  if (!is.na(contig)) {
    return(list(chrom = names(chrom_sizes)[contig], start = 1,
                end = as.numeric(chrom_sizes[[contig]]), label = x, gene = NA_character_,
                width = as.numeric(chrom_sizes[[contig]])))
  }

  if (grepl("^[^:]+:[0-9]+-[0-9]+$", clean)) {
    chrom <- sub(":.*$", "", clean)
    start <- as.numeric(sub("^[^:]+:([0-9]+)-.*$", "\\1", clean))
    end   <- as.numeric(sub("^.*-([0-9]+)$", "\\1", clean))
    label <- x
    gene <- NA_character_
    flank <- c(0, 0)
  } else {
    if (is.null(genes)) stop("cannot resolve '", x, "' without a gene annotation")
    sym <- S4Vectors::mcols(genes)$gene_name %||% S4Vectors::mcols(genes)$gene_id
    hit <- which(!is.na(sym) & toupper(sym) == toupper(x))
    if (!length(hit)) stop("gene not found in the annotation: ", x)
    # A symbol can appear on a patch contig as well; take the longest model,
    # which is the primary assembly copy in every case we have met.
    hit <- hit[which.max(BiocGenerics::width(genes[hit]))]
    g <- genes[hit]
    chrom <- as.character(GenomicRanges::seqnames(g))
    start <- GenomicRanges::start(g)
    end   <- GenomicRanges::end(g)
    label <- paste0(x, " (", chrom, ":", format(start, big.mark = ","), "-",
                    format(end, big.mark = ","), ")")
    gene <- x
  }

  start <- max(1, start - flank[1])
  end <- end + flank[2]
  if (!is.null(chrom_sizes)) {
    # `[[` errors on a missing name rather than returning NULL, so the lookup
    # has to be by match() -- the contig may be named either way round.
    idx <- match(c(chrom, bare_chrom(chrom), paste0("chr", bare_chrom(chrom))),
                 names(chrom_sizes))
    idx <- idx[!is.na(idx)]
    if (length(idx)) end <- min(end, chrom_sizes[[idx[1]]])
  }
  list(chrom = chrom, start = start, end = end, label = label, gene = gene,
       width = end - start + 1)
}

region_granges <- function(region, style = c("as-is", "bare", "chr")) {
  style <- match.arg(style)
  chrom <- switch(style,
    `as-is` = region$chrom,
    bare    = bare_chrom(region$chrom),
    chr     = paste0("chr", bare_chrom(region$chrom)))
  GenomicRanges::GRanges(chrom, IRanges::IRanges(region$start, region$end))
}

#' Format a genomic axis in whichever unit keeps the labels short.
genome_axis_scale <- function(region) {
  span <- region$width
  unit <- if (span >= 5e6) 1e6 else if (span >= 5e3) 1e3 else 1
  suffix <- c("bp", "kb", "Mb")[log10(unit) / 3 + 1]
  ggplot2::scale_x_continuous(
    name = paste0(region$chrom, " (", suffix, ")"),
    limits = c(region$start, region$end),
    expand = c(0, 0),
    labels = function(b) format(round(b / unit, if (unit == 1) 0 else 2),
                                trim = TRUE, scientific = FALSE))
}

# ------------------------------------------------------------- bigwig IO ----

#' Coverage bins as one step-shaped outline per track.
#'
#' The same shape as a bar per bin, but one polygon instead of thousands of
#' rectangles: in a vector figure every rectangle is its own path, and a
#' chromosome-wide window of twenty tracks became a 40 MB SVG. The outline
#' runs along the top of each bin and drops to zero only where bins are not
#' contiguous, so gaps in the coverage stay gaps.
coverage_outline <- function(signal) {
  do.call(rbind, lapply(split(signal, signal$label, drop = TRUE), function(d) {
    d <- d[order(d$start), , drop = FALSE]
    n <- nrow(d)
    gap <- c(FALSE, d$start[-1] > d$end[-n] + 1)
    x <- y <- vector("list", n)
    for (k in seq_len(n)) {
      # Down to zero at the end of the previous run, up again at this bin.
      if (gap[k]) { x[[k]] <- c(d$end[k - 1], d$start[k]); y[[k]] <- c(0, 0) }
      x[[k]] <- c(x[[k]], d$start[k], d$end[k])
      y[[k]] <- c(y[[k]], d$score[k], d$score[k])
    }
    data.frame(x = c(d$start[1], unlist(x), d$end[n]),
               y = c(0, unlist(y), 0),
               label = d$label[1])
  }))
}

#' Read one bigWig over a region, at no more than the panel's resolution.
#'
#' The pipeline's tracks are already binned (`bin_size`, 10 kb by default), so
#' a small window holds fewer intervals than a panel has pixels. Re-binning
#' those onto a finer grid leaves most target bins with no interval starting in
#' them and draws a comb of spikes separated by zeros, which is an artefact of
#' the regridding rather than anything in the data.
#'
#' So: return the intervals as they are when there are few enough to draw
#' directly, and only aggregate when the region genuinely holds more intervals
#' than the panel can resolve. Aggregation is by overlap and width-weighted, so
#' an interval spanning several target bins contributes to all of them.
read_bigwig_region <- function(path, region, bins = 2000) {
  settings <- report_cache_settings()
  if (is.null(settings)) return(read_bigwig_region_uncached(path, region, bins))
  cached(settings, "track-region", files = path,
         values = list(region$chrom, region$start, region$end, bins),
         read_bigwig_region_uncached(path, region, bins))
}

read_bigwig_region_uncached <- function(path, region, bins = 2000) {
  empty <- data.frame(start = numeric(), end = numeric(), score = numeric())
  available <- try(names(rtracklayer::seqinfo(rtracklayer::BigWigFile(path))),
                   silent = TRUE)
  if (inherits(available, "try-error")) return(empty)

  gr <- NULL
  for (style in c("as-is", "bare", "chr")) {
    query <- region_granges(region, style)
    if (!as.character(GenomicRanges::seqnames(query)) %in% available) next
    gr <- rtracklayer::import.bw(path, which = query)
    break
  }
  if (is.null(gr)) {
    warning("no matching contig for ", region$chrom, " in ", basename(path))
    return(empty)
  }
  if (!length(gr)) return(empty)

  if (length(gr) <= bins) {
    return(data.frame(
      start = pmax(GenomicRanges::start(gr), region$start),
      end   = pmin(GenomicRanges::end(gr), region$end),
      score = gr$score))
  }

  edges <- seq(region$start, region$end, length.out = bins + 1)
  target <- GenomicRanges::GRanges(
    as.character(GenomicRanges::seqnames(gr))[1],
    IRanges::IRanges(utils::head(edges, -1), utils::tail(edges, -1) - 1))
  hits <- IRanges::findOverlaps(target, gr)
  score <- numeric(bins)
  if (length(hits)) {
    w <- BiocGenerics::width(IRanges::pintersect(
      target[S4Vectors::queryHits(hits)], gr[S4Vectors::subjectHits(hits)]))
    num <- tapply(gr$score[S4Vectors::subjectHits(hits)] * w,
                  S4Vectors::queryHits(hits), sum)
    den <- tapply(w, S4Vectors::queryHits(hits), sum)
    score[as.integer(names(num))] <- num / den
  }
  data.frame(start = utils::head(edges, -1), end = utils::tail(edges, -1),
             score = score)
}

#' Clip a coverage track's top tail.
#'
#' A handful of pile-up bins otherwise set the y-scale and flatten every real
#' feature. Clipping is per track and happens before any scaling, so one
#' track's artefact cannot drag a whole epitope's scale with it.
clip_track <- function(df, cap = 0.999) {
  if (!nrow(df) || is.null(cap) || cap >= 1) return(df)
  limit <- stats::quantile(df$score, cap, na.rm = TRUE)
  if (is.finite(limit) && limit > 0) df$score <- pmin(df$score, limit)
  df
}

#' Put tracks on a common 0-1 axis, one group at a time.
#'
#' Scaling every track by its own maximum makes each one fill its panel, which
#' is the wrong comparison: a weak sample then looks exactly like a strong one.
#' Dividing instead by the strongest track in its GROUP -- the epitope, across
#' every sample -- keeps the samples of one mark comparable with each other,
#' while each mark still spans 0 to 1 so marks of very different absolute
#' coverage can share a figure.
#'
#' @param group a vector naming each row's group; rows with `NA` are scaled on
#'   their own.
#' @param sets_scale logical per row: whether that row may set its group's
#'   scale. Rows that may not are divided by the same scale and capped at 1.
#'   A group none of whose rows may set it falls back to all of them.
scale_within_group <- function(df, group, sets_scale = NULL) {
  if (!nrow(df)) return(df)
  key <- ifelse(is.na(group), paste0("row", seq_len(nrow(df))), as.character(group))
  if (is.null(sets_scale)) sets_scale <- rep(TRUE, nrow(df))
  tops <- tapply(seq_len(nrow(df)), key, function(i) {
    use <- i[sets_scale[i]]
    max(df$score[if (length(use)) use else i], na.rm = TRUE)
  })
  top <- tops[key]
  df$score <- ifelse(is.finite(top) & top > 0, pmin(df$score / top, 1), df$score)
  df
}

#' Tracks too sparse to set their epitope's scale.
#'
#' A library with almost no reads for an epitope -- a free-adapter control in
#' a sample that never got the adapter, or a sample that failed -- is a
#' scatter of single reads, and RPGC/CPM normalisation of so few reads gives
#' each one a very high value. Left to set the scale, that track presses every
#' real track of its epitope flat against the baseline. A track is sparse when
#' its library has fewer than `min_fraction` of the unique reads of the
#' largest library of its group. It is still drawn, on the group's scale,
#' capped at 1.
#'
#' Judged by read count, not by how much of the region has signal: at a
#' chromosome's resolution (100 kb bins) twenty thousand scattered reads still
#' touch three quarters of the bins and look like coverage.
#'
#' @param tracks a `track_table`, with the `reads` column (NA: unknown, never
#'   sparse).
#' @return named logical, label -> TRUE for a sparse track.
sparse_tracks <- function(tracks, min_fraction = 0.01) {
  reads <- tracks$reads %||% rep(NA_real_, nrow(tracks))
  key <- ifelse(is.na(tracks$group), tracks$label, tracks$group)
  best <- ave(ifelse(is.na(reads), -Inf, reads), key, FUN = max)
  stats::setNames(!is.na(reads) & best > 0 & reads < min_fraction * best,
                  tracks$label)
}

#' Unique reads behind each track, from the pipeline's split_by_epitope table.
#'
#' A track's bigwig and the BAM it was made from share a name, which is how
#' the two are joined. NA where the table is missing or does not list the BAM.
track_reads <- function(run, genome, paths) {
  files <- run_files(run, "split_epitope", genome = genome)
  out <- rep(NA_real_, length(paths))
  if (!length(files)) return(out)
  rows <- read_split_epitopes(files)$rows
  if (!all(c("file", "metric", "reads") %in% names(rows))) return(out)
  rows <- rows[rows$metric == "unique_reads" & nzchar(rows$file), ]
  counts <- stats::setNames(as.numeric(rows$reads), sub("\\.bam$", "", basename(rows$file)))
  unname(counts[sub("\\.(bw|bigwig)$", "", basename(paths), ignore.case = TRUE)])
}

# ----------------------------------------------------------- gene models ----

.gtf_cache <- new.env(parent = emptyenv())

#' Where parsed gene models are cached between renders.
gene_model_cache_dir <- function() {
  dir <- Sys.getenv("MABID_CACHE_DIR",
                    file.path(path.expand("~"), ".cache", "mabid-reports"))
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  dir
}

#' Metadata columns the track code actually uses.
#'
#' A GTF import keeps every attribute in the file -- around 25 columns for
#' GENCODE, most of them tags and support levels that nothing here reads.
#' Dropping them makes the cached object several times smaller and the render
#' that reads it correspondingly faster.
GENE_MODEL_COLUMNS <- c("type", "gene_id", "gene_name", "gene_type",
                        "gene_biotype", "exon_number")

#' Load gene models, once per session and once per machine.
#'
#' Only genes and exons are imported. A full GENCODE or Ensembl GTF is mostly
#' transcript, CDS and UTR records that no track here draws, and skipping them
#' cuts both the import time and the memory several-fold.
#'
#' Parsing is still around a minute and a multi-reference run renders one
#' report per reference, so the slimmed result is cached on disk, keyed on the
#' file's name, size and mtime. Set MABID_CACHE_DIR to move the cache.
load_gene_models <- function(gtf_path, types = c("gene", "exon"), use_cache = TRUE) {
  path <- normalizePath(gtf_path, mustWork = TRUE)
  info <- file.info(path)
  key <- paste(path, info$size, as.integer(info$mtime), paste(types, collapse = ","))
  if (!is.null(.gtf_cache[[key]])) return(.gtf_cache[[key]])

  cache_file <- file.path(
    gene_model_cache_dir(),
    sprintf("%s-%s-%s-%s.rds",
            gsub("[^A-Za-z0-9._-]", "_", basename(path)),
            format(info$size, scientific = FALSE),
            as.integer(info$mtime),
            paste(substr(types, 1, 2), collapse = "")))

  if (use_cache && file.exists(cache_file)) {
    gr <- try(readRDS(cache_file), silent = TRUE)
    if (!inherits(gr, "try-error")) {
      .gtf_cache[[key]] <- gr
      return(gr)
    }
  }
  gr <- rtracklayer::import(path, format = "gtf", feature.type = types)
  keep <- intersect(GENE_MODEL_COLUMNS, names(S4Vectors::mcols(gr)))
  S4Vectors::mcols(gr) <- S4Vectors::mcols(gr)[, keep, drop = FALSE]
  .gtf_cache[[key]] <- gr
  if (use_cache) try(saveRDS(gr, cache_file), silent = TRUE)
  gr
}

#' The gene records only, for symbol lookup.
gene_index <- function(models) models[S4Vectors::mcols(models)$type == "gene"]

#' Pack overlapping genes into as few rows as possible.
#'
#' Greedy interval packing: walk the genes left to right and put each on the
#' first row whose last gene ends before it starts. Labels need room, so the
#' gene's footprint is padded by an estimate of its label width.
pack_rows <- function(start, end, label_pad = 0) {
  ord <- order(start)
  row <- integer(length(start))
  row_end <- numeric(0)
  for (i in ord) {
    free <- which(row_end < start[i])
    r <- if (length(free)) free[1] else length(row_end) + 1
    row[i] <- r
    row_end[r] <- end[i] + label_pad
  }
  row
}

#' Gene model panel.
#'
#' Dense mode (one row, no labels) past `dense_above` genes: a 250 Mb window
#' holds thousands of genes and drawing each with a symbol produces a black
#' band, not information.
plot_gene_track <- function(models, region, dense_above = 60, gene_types = "protein_coding",
                            max_rows = 8) {
  want <- bare_chrom(region$chrom)
  keep <- bare_chrom(GenomicRanges::seqnames(models)) == want &
    GenomicRanges::end(models) >= region$start &
    GenomicRanges::start(models) <= region$end
  sub <- models[keep]
  meta <- S4Vectors::mcols(sub)
  # GENCODE calls it gene_type, Ensembl gene_biotype; both are in use here.
  biotype_col <- intersect(c("gene_type", "gene_biotype"), names(meta))[1]
  if (!is.null(gene_types) && !is.na(biotype_col)) {
    sub <- sub[meta[[biotype_col]] %in% gene_types]
    meta <- S4Vectors::mcols(sub)
  }
  genes <- sub[meta$type == "gene"]
  exons <- sub[meta$type == "exon"]

  base <- ggplot2::ggplot() +
    genome_axis_scale(region) +
    mabid_theme() +
    ggplot2::theme(panel.grid.major = ggplot2::element_blank(),
                   panel.grid.minor = ggplot2::element_blank(),
                   axis.text.y = ggplot2::element_blank(),
                   axis.ticks.y = ggplot2::element_blank(),
                   axis.title.y = ggplot2::element_blank())

  if (!length(genes)) {
    return(base + ggplot2::annotate("text", x = mean(c(region$start, region$end)), y = 0,
                                    label = "no annotated genes in this window",
                                    size = theme_spec()$base_size / .pt * 0.9,
                                    colour = "grey50") +
             ggplot2::scale_y_continuous(limits = c(-1, 1)))
  }

  gdf <- data.frame(
    start  = pmax(GenomicRanges::start(genes), region$start),
    end    = pmin(GenomicRanges::end(genes), region$end),
    strand = as.character(BiocGenerics::strand(genes)),
    symbol = {
      nm <- S4Vectors::mcols(genes)$gene_name
      if (is.null(nm)) S4Vectors::mcols(genes)$gene_id
      else ifelse(is.na(nm) | !nzchar(nm), S4Vectors::mcols(genes)$gene_id, nm)
    },
    gene_id = S4Vectors::mcols(genes)$gene_id,
    stringsAsFactors = FALSE
  )
  dense <- nrow(gdf) > dense_above

  if (dense) {
    gdf$row <- 1L
  } else {
    # Reserve horizontal room for the symbol, in base pairs, so labels do not
    # overlap the neighbouring gene.
    pad <- nchar(gdf$symbol) * region$width / 140
    gdf$row <- pack_rows(gdf$start, gdf$end, label_pad = pad)
    if (max(gdf$row) > max_rows) {
      # Too crowded to label: fall back to dense rather than produce a wall of
      # overlapping text.
      dense <- TRUE
      gdf$row <- 1L
    }
  }

  p <- base +
    ggplot2::geom_segment(
      data = gdf,
      ggplot2::aes(x = .data$start, xend = .data$end, y = .data$row, yend = .data$row),
      colour = "#5B5BA8", linewidth = 0.3)

  if (length(exons)) {
    edf <- data.frame(
      start = pmax(GenomicRanges::start(exons), region$start),
      end   = pmin(GenomicRanges::end(exons), region$end),
      gene_id = S4Vectors::mcols(exons)$gene_id,
      stringsAsFactors = FALSE)
    edf$row <- gdf$row[match(edf$gene_id, gdf$gene_id)]
    edf <- edf[!is.na(edf$row), , drop = FALSE]
    # Isoforms repeat their exons, and across a multi-megabase window most
    # exons are narrower than a pixel. Merging, per row, exons that overlap or
    # sit closer than 1/4000 of the window changes nothing visible and turns
    # ~100k rectangles -- each a path in a vector figure -- into a few
    # thousand.
    if (nrow(edf)) {
      gap <- max(1L, as.integer(ceiling(region$width / 4000)))
      edf <- do.call(rbind, lapply(split(edf, edf$row), function(d) {
        merged <- IRanges::reduce(IRanges::IRanges(d$start, d$end), min.gapwidth = gap)
        data.frame(start = IRanges::start(merged), end = IRanges::end(merged), row = d$row[1])
      }))
    }
    if (nrow(edf)) {
      p <- p + ggplot2::geom_rect(
        data = edf,
        ggplot2::aes(xmin = .data$start, xmax = .data$end,
                     ymin = .data$row - 0.22, ymax = .data$row + 0.22),
        fill = "#5B5BA8", colour = NA)
    }
  }

  if (!dense) {
    # ASCII chevrons rather than the geometric-shape arrows: U+25B6 has a font
    # fallback on this machine but U+25C0 does not, and a missing glyph renders
    # as an orange placeholder box beside every minus-strand gene.
    gdf$label <- ifelse(gdf$strand == "-", paste0("< ", gdf$symbol),
                        paste0(gdf$symbol, " >"))
    # A gene is a speck in a multi-megabase window, so its label is far wider
    # than the feature and runs off the panel at either edge. Anchor the ones
    # near an edge to that edge instead of to the gene's midpoint.
    mid <- (gdf$start + gdf$end) / 2
    frac <- (mid - region$start) / region$width
    gdf$label_x <- ifelse(frac < 0.06, region$start,
                   ifelse(frac > 0.94, region$end, mid))
    gdf$label_hjust <- ifelse(frac < 0.06, 0, ifelse(frac > 0.94, 1, 0.5))
    p <- p + ggplot2::geom_text(
      data = gdf,
      ggplot2::aes(x = .data$label_x, y = .data$row - 0.45, label = .data$label,
                   hjust = .data$label_hjust),
      size = theme_spec()$base_size / .pt * 0.8, vjust = 1, colour = "grey15")
  }

  p <- p +
    ggplot2::scale_y_reverse(expand = ggplot2::expansion(add = c(0.7, 0.4))) +
    ggplot2::labs(caption = if (dense)
      paste0(nrow(gdf), " genes in view; symbols omitted") else NULL)
  # How tall the panel needs to be, so the caller can size it to the number of
  # stacked rows instead of giving a six-row cluster and a single gene the same
  # strip of white space.
  attr(p, "gene_rows") <- max(gdf$row)
  # Whether the panel is showing gene symbols or only their footprints. The
  # caller sizes the panel from this: a dense band needs one track's worth of
  # height, a labelled stack needs a row per row.
  attr(p, "dense") <- dense
  p
}

# ------------------------------------------------------------ the tracks ----

#' Build a track table from the pipeline's bigwigs.
#'
#' @param run a `mabid_run`.
#' @param genome which reference.
#' @param ligation which ligation views to include.
#' @param samples,epitopes optional filters.
#' @param extra named character vector of additional bigwigs (reference tracks).
track_table <- function(run, genome, ligation = "all", samples = NULL, epitopes = NULL,
                        extra = NULL) {
  files <- run_files(run, "bigwig", genome = genome)
  d <- parse_output_name(files)
  d <- d[!is.na(d$ligation), , drop = FALSE]
  if (!is.null(ligation)) d <- d[d$ligation %in% ligation, , drop = FALSE]
  if (!is.null(samples))  d <- d[d$sample %in% samples, , drop = FALSE]
  if (!is.null(epitopes)) d <- d[d$epitope %in% epitopes, , drop = FALSE]
  d <- d[order(d$epitope, sample_rank(d$sample), d$ligation), , drop = FALSE]
  d$label <- paste(sample_label(d$sample), d$epitope, d$ligation, sep = " | ")
  d$colour <- unname(epitope_colours(d$epitope)[d$epitope])
  d$group <- d$epitope
  d$kind <- "sample"
  d$reads <- track_reads(run, genome, d$path)

  if (length(extra)) {
    e <- data.frame(path = unname(extra), experiment = NA_character_,
                    sample = NA_character_,
                    epitope = names(extra), ligation = NA_character_,
                    label = paste0("reference | ", names(extra)),
                    stringsAsFactors = FALSE)
    e$colour <- unname(epitope_colours(e$epitope)[e$epitope])
    # A group of its own: each reference is scaled on its own. A published
    # track is in another normalisation and usually far higher, so sharing the
    # epitope's scale would press the run's own tracks flat against the
    # baseline.
    e$group <- paste0("reference:", e$label)
    e$kind <- "reference"
    e$reads <- NA_real_
    d <- rbind(d, e)
    # Each reference sits directly under its epitope's sample tracks, which is
    # the comparison the figure exists to make. Ordering by (epitope, kind)
    # does that in one step: within a group the samples come first because
    # "reference" sorts after "sample" only by the explicit rank below.
    d <- d[order(factor(d$epitope, levels = unique(d$epitope)),
                 d$kind == "reference", d$sample), , drop = FALSE]
  }
  rownames(d) <- NULL
  d
}

# ------------------------------------------------------------ feature rows ---

#' Region sets from BED files, for the feature rows under the coverage tracks.
#'
#' @param beds named character vector, label -> BED path (plain or gzipped).
#' @return a named list of data.frames (chrom, start, end; 1-based, closed), or
#'   NULL when there are none.
read_feature_beds <- function(beds) {
  if (!length(beds)) return(NULL)
  lapply(as.list(beds), function(path) {
    lines <- readLines(path, warn = FALSE)
    lines <- lines[nzchar(lines) & !grepl("^(#|track|browser)", lines)]
    f <- strsplit(lines, "\t")
    data.frame(chrom = vapply(f, `[`, "", 1),
               start = as.numeric(vapply(f, `[`, "", 2)) + 1,
               end   = as.numeric(vapply(f, `[`, "", 3)),
               stringsAsFactors = FALSE)
  })
}

#' One row per region set, its regions drawn as marks.
#'
#' A region narrower than `min_frac` of the window (a cut site is one base) is
#' widened to that, centred, so it stays visible in a chromosome-wide view.
#' Each row is labelled inside its panel, with the number of regions in view.
plot_feature_track <- function(features, region, min_frac = 0.002, colour = "grey20") {
  sets <- names(features)
  d <- do.call(rbind, lapply(sets, function(name) {
    f <- features[[name]]
    f <- f[bare_chrom(f$chrom) == bare_chrom(region$chrom) &
             f$end >= region$start & f$start <= region$end, , drop = FALSE]
    data.frame(set = rep(name, nrow(f)), start = f$start, end = f$end,
               stringsAsFactors = FALSE)
  }))
  half <- pmax((d$end - d$start) / 2, min_frac * region$width / 2)
  mid <- (d$start + d$end) / 2
  d$xmin <- pmax(mid - half, region$start)
  d$xmax <- pmin(mid + half, region$end)
  d$set <- factor(d$set, levels = sets)
  n <- table(d$set)
  labels <- data.frame(set = factor(sets, levels = sets),
                       text = paste0(sets, "   ", as.integer(n[sets]), " in view"))
  ggplot2::ggplot() +
    ggplot2::geom_rect(data = d, ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax,
                                              ymin = 0, ymax = 1), fill = colour) +
    ggplot2::geom_text(
      data = labels,
      ggplot2::aes(x = region$start + 0.004 * region$width, y = Inf, label = .data$text),
      hjust = 0, vjust = 1.35, size = theme_spec()$base_size / .pt * 0.85,
      colour = "grey15") +
    ggplot2::facet_grid(rows = ggplot2::vars(.data$set), drop = FALSE) +
    genome_axis_scale(region) +
    ggplot2::scale_y_continuous(limits = c(0, 1), expand = ggplot2::expansion(mult = c(0, 1))) +
    ggplot2::labs(y = NULL) +
    mabid_theme() +
    ggplot2::theme(
      strip.text = ggplot2::element_blank(),
      strip.background = ggplot2::element_blank(),
      panel.spacing.y = grid::unit(1, "pt"),
      panel.grid = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank(),
      axis.title.x = ggplot2::element_blank())
}

#' Genome browser figure: coverage tracks over a gene model.
#'
#' @param tracks a `track_table`.
#' @param region output of `resolve_region`.
#' @param models gene models from `load_gene_models`, or NULL for no gene panel.
#' @param rescale put every track on a common 0-1 axis (shape comparison) or
#'   leave each on its own scale (magnitude comparison).
#' @param scale_by with `rescale`, what a track is divided by: the strongest
#'   track of its epitope (samples of one mark stay comparable), or its own
#'   maximum (every track fills its panel, for samples of very different depth
#'   in the region, such as a capture library next to a whole-genome one).
#' @param track_cm the physical height of one coverage track. Fixed, not a
#'   share of the figure: a track has to be the same height whether the run
#'   has three of them or thirty, or the same signal looks different between
#'   two reports. The figure grows instead, and the height it needs comes back
#'   on the returned plot as the `height_in` attribute for the caller to set.
#' @param gene_base_cm,gene_row_cm the gene panel's height, which unlike the
#'   coverage tracks does depend on its contents. A window too crowded to label
#'   collapses to a single dense band and is given one coverage track's height,
#'   because that is all a band needs. A window zoomed in far enough to name
#'   its genes gets `gene_row_cm` for each row they stack into, so the symbols
#'   and their direction have somewhere to go.
#' @param overhead_cm room for the title, the coordinate axis and the caption.
#' @param features named list of region sets (`read_feature_beds`), drawn as
#'   one row each between the coverage tracks and the gene panel.
#' @param feature_cm the physical height of one feature row.
plot_tracks <- function(tracks, region, models = NULL, bins = 2000, cap = 0.999,
                        rescale = TRUE, scale_by = c("epitope", "track"),
                        title = NULL, subtitle = NULL,
                        track_cm = 0.85, gene_base_cm = 0.55, gene_row_cm = 0.52,
                        overhead_cm = 3.4, features = NULL, feature_cm = 0.6,
                        sparse_fraction = 0.01) {
  scale_by <- match.arg(scale_by)
  if (scale_by == "track") tracks$group <- tracks$label
  signal <- do.call(rbind, lapply(seq_len(nrow(tracks)), function(i) {
    df <- read_bigwig_region(tracks$path[i], region, bins = bins)
    if (!nrow(df)) return(NULL)
    # Clip per track; scale afterwards, once every track is in hand, because
    # the scale is a property of the epitope rather than of one track.
    df <- clip_track(df, cap = cap)
    df$label <- tracks$label[i]
    df$colour <- tracks$colour[i]
    df$group <- tracks$group[i] %||% NA_character_
    df
  }))
  # A region with no coverage in any track is a legitimate answer on a
  # fragmented assembly; it should not take the render down with it.
  if (is.null(signal) || !nrow(signal)) {
    warning("no coverage in ", region$label, "; skipping the track figure")
    return(NULL)
  }
  signal$label <- factor(signal$label, levels = tracks$label[tracks$label %in% signal$label])
  # Per epitope, a near-empty track must not set the scale (see sparse_tracks).
  sparse <- stats::setNames(rep(FALSE, nrow(tracks)), tracks$label)
  if (rescale && scale_by == "epitope") sparse <- sparse_tracks(tracks, sparse_fraction)
  if (rescale) {
    signal <- scale_within_group(signal, signal$group,
                                 sets_scale = !sparse[as.character(signal$label)])
  }

  # One label per track, drawn inside the panel: a left-hand strip wide enough
  # for "sampleA | H3K27me3 | heterotone" would take a third of the figure.
  peaks <- stats::aggregate(score ~ label, signal, max)
  # Scaled per epitope, a track's own maximum is how far it reaches against the
  # strongest sample of its mark -- worth printing, because the shared axis
  # deliberately does not let each track fill its panel.
  peaks$text <- if (rescale && scale_by == "epitope") {
    is_sparse <- sparse[as.character(peaks$label)] %in% TRUE
    reads <- tracks$reads[match(as.character(peaks$label), tracks$label)]
    ifelse(is_sparse,
           paste0(peaks$label, "   sparse: ", format(reads, big.mark = ",", trim = TRUE),
                  " reads, not used for the scale, capped at 1"),
           paste0(peaks$label, "   peak ", scales::percent(peaks$score, accuracy = 1)))
  } else if (rescale) {
    peaks$label
  } else {
    paste0(peaks$label, "   [0, ", signif(peaks$score, 3), "]")
  }
  scale_note <- if (rescale && scale_by == "track") {
    paste0("tracks are clipped at the ", scales::percent(cap, accuracy = 0.1),
           " quantile, then each is scaled to its own maximum -- shapes are ",
           "comparable between tracks, heights are not")
  } else if (rescale) {
    paste0("tracks are clipped at the ", scales::percent(cap, accuracy = 0.1),
           " quantile, then scaled by the strongest sample of their own ",
           "epitope -- so samples of one mark are comparable with each other, ",
           "and every mark spans 0 to 1",
           if (any(startsWith(as.character(signal$group), "reference:"), na.rm = TRUE))
             "; reference tracks are each scaled on their own" else "",
           if (any(sparse[levels(signal$label)]))
             paste0("; a track with under ", scales::percent(sparse_fraction, accuracy = 0.1),
                    " of the unique reads of its epitope's largest library ",
                    "(marked sparse: so few reads that each is normalised to a ",
                    "high value) does not set the scale and is capped at 1") else "")
  } else {
    paste0("tracks are clipped at the ", scales::percent(cap, accuracy = 0.1),
           " quantile; each keeps its own scale, shown in brackets")
  }

  colours <- stats::setNames(tracks$colour[match(levels(signal$label), tracks$label)],
                             levels(signal$label))

  coverage <- ggplot2::ggplot(coverage_outline(signal)) +
    ggplot2::geom_polygon(
      ggplot2::aes(x = .data$x, y = .data$y, group = .data$label, fill = .data$label)) +
    ggplot2::geom_text(
      data = peaks,
      ggplot2::aes(x = region$start + 0.004 * region$width, y = Inf, label = .data$text),
      hjust = 0, vjust = 1.35, size = theme_spec()$base_size / .pt * 0.85,
      colour = "grey15") +
    # One shared y axis when the tracks have been put on a common scale. With
    # `free_y` every panel stretches to its own maximum, so a track scaled to a
    # quarter of its epitope's strongest sample still fills its panel and the
    # scaling shows up only as a different number on the axis.
    ggplot2::facet_grid(rows = ggplot2::vars(.data$label),
                        scales = if (rescale) "fixed" else "free_y") +
    ggplot2::scale_fill_manual(values = colours, guide = "none") +
    genome_axis_scale(region) +
    (if (rescale) {
      ggplot2::scale_y_continuous(limits = c(0, 1), breaks = c(0, 1),
                                  expand = ggplot2::expansion(mult = c(0, 0.35)))
    } else {
      ggplot2::scale_y_continuous(
        expand = ggplot2::expansion(mult = c(0, 0.35)),
        breaks = function(lims) c(0, signif(lims[2] / 1.35, 2)))
    }) +
    ggplot2::labs(title = title, subtitle = subtitle, x = NULL,
                  y = if (!rescale) "coverage" else if (scale_by == "track")
                    "coverage, scaled per track" else "coverage, scaled per epitope") +
    mabid_theme() +
    ggplot2::theme(
      strip.text = ggplot2::element_blank(),
      strip.background = ggplot2::element_blank(),
      panel.spacing.y = grid::unit(1, "pt"),
      panel.grid.major.y = ggplot2::element_blank(),
      # The coordinate axis is drawn once, under the gene panel; repeating its
      # title over the coverage panel says the same thing twice.
      axis.text.x = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank(),
      axis.title.x = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_text(size = theme_spec()$base_size - 2))

  n_tracks <- nlevels(signal$label)
  feat <- if (length(features)) plot_feature_track(features, region) else NULL
  feature_total <- if (is.null(feat)) 0 else length(features) * feature_cm

  if (is.null(models) && !is.null(feat)) {
    # The feature rows are the bottom panel, so they carry the coordinate axis.
    feat <- feat + ggplot2::theme(
      axis.text.x = ggplot2::element_text(),
      axis.ticks.x = ggplot2::element_line(linewidth = theme_spec()$line_width),
      axis.title.x = ggplot2::element_text())
    out <- patchwork::wrap_plots(coverage, feat, ncol = 1,
                                 heights = c(n_tracks * track_cm, feature_total)) +
      patchwork::plot_annotation(caption = wrap_text(scale_note, 120),
                                 theme = mabid_theme())
    attr(out, "height_in") <- (n_tracks * track_cm + feature_total + overhead_cm) / 2.54
    return(out)
  }

  if (is.null(models)) {
    out <- coverage +
      ggplot2::labs(caption = wrap_text(scale_note, 120)) +
      ggplot2::theme(
        axis.text.x = ggplot2::element_text(),
        axis.ticks.x = ggplot2::element_line(linewidth = theme_spec()$line_width),
        axis.title.x = ggplot2::element_text())
    attr(out, "height_in") <- (n_tracks * track_cm + overhead_cm) / 2.54
    return(out)
  }

  genes <- plot_gene_track(models, region)
  gene_total <- if (isTRUE(attr(genes, "dense"))) {
    track_cm
  } else {
    gene_base_cm + gene_row_cm * (attr(genes, "gene_rows") %||% 1)
  }

  # Relative heights that match the physical ones, plus a figure exactly that
  # tall: the two together give each coverage track its `track_cm` whatever the
  # run contains, and the gene panel exactly the room its contents need.
  panels <- c(list(coverage), if (!is.null(feat)) list(feat), list(genes))
  out <- patchwork::wrap_plots(
    panels, ncol = 1,
    heights = c(n_tracks * track_cm, if (!is.null(feat)) feature_total, gene_total)) +
    patchwork::plot_annotation(caption = wrap_text(scale_note, 120),
                               theme = mabid_theme())
  attr(out, "height_in") <- (n_tracks * track_cm + feature_total + gene_total +
                               overhead_cm) / 2.54
  out
}

#' Draw one figure per region, from gene names or region strings.
#'
#' The single entry point item 19 asks for: `regions` may mix
#' `"chr1:1-2000000"` and `"Sox2"`, and `flank` applies to the gene forms.
plot_track_regions <- function(tracks, regions, models = NULL, flank = 50e3,
                               chrom_sizes = NULL, ...) {
  genes <- if (is.null(models)) NULL else gene_index(models)
  lapply(regions, function(r) {
    region <- try(resolve_region(r, genes = genes, flank = flank,
                                 chrom_sizes = chrom_sizes), silent = TRUE)
    if (inherits(region, "try-error")) {
      warning("cannot resolve region ", r, ": ", conditionMessage(attr(region, "condition")))
      return(NULL)
    }
    plot_tracks(tracks, region, models = models, subtitle = region$label, ...)
  })
}

#' Contig sizes from a tagged BAM header, so regions can be clamped without a
#' separate chrom.sizes file.
chrom_sizes_from_bam <- function(bam_path) {
  info <- Rsamtools::scanBamHeader(bam_path)[[1]]$targets
  stats::setNames(as.numeric(info), names(info))
}
