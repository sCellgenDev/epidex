#!/usr/bin/env Rscript
# The barcode-flow views of the duplet section, side by side for review,
# outside the report: the Round 1 -> Round 2 -> Round 3 sankey, the Round 1 x
# Round 2 (and Round 2 x Round 3) heatmaps, and the co-travelling test. One SVG and one PNG per figure, and an
# index.html that shows them all.
#
#   Rscript duplet_review.R --run-dir <results> --genome hg38 --out-dir <dir> [--settings s.yml]

suppressPackageStartupMessages({
  library(ggplot2)
  library(data.table)
})

parse_args <- function(argv) {
  out <- list(); i <- 1
  while (i <= length(argv)) {
    key <- sub("^--", "", argv[i])
    if (i == length(argv) || startsWith(argv[i + 1], "--")) { out[[key]] <- TRUE; i <- i + 1 }
    else { out[[key]] <- argv[i + 1]; i <- i + 2 }
  }
  out
}
args <- parse_args(commandArgs(trailingOnly = TRUE))
here <- dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
`%||%` <- function(x, y) if (is.null(x)) y else x
for (f in sort(list.files(file.path(here, "..", "R"), pattern = "\\.R$", full.names = TRUE))) source(f)

settings <- mabid_settings(list(run_dir = args$`run-dir`, genome = args$genome),
                           settings_file = args$settings %||% "")
use_theme(settings$theme_preset)
run <- mabid_run(settings$run_dir)
genome <- settings$genome %||% run$genomes[1]
experiment <- settings$experiment %||% run$experiments[1]
out_dir <- args$`out-dir` %||% "duplet-review"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Every reference of the run: the pooling did not know which genome a cell
# would align to, so a barcode's outgoing reads are all of its reads.
genomes <- if (isTRUE(args$`all-genomes`) || is.null(args$genome)) run$genomes else genome
cells <- data.table::rbindlist(lapply(genomes, function(g) {
  rs_file <- run_files(run, "readstats", experiment = experiment, genome = g, modality = "gDNA")
  if (!length(rs_file) || !file.exists(rs_file[1])) return(NULL)
  readstats <- read_readstats(rs_file, sample_filter = settings$sample_filter)
  whitelist <- read_cells(run, experiment, assay = "epi", genome = g)
  called <- call_cells(cell_totals(readstats), whitelist = whitelist$barcodes,
                       method = settings$cell_method, min_unique = settings$min_unique_per_cell,
                       max_unique = settings$max_unique_per_cell)
  data.table::as.data.table(called$cells)
}), fill = TRUE)
dd <- duplet_data(list(cells = cells), fdr = settings$duplet_fdr,
                  min_reads = settings$duplet_min_reads, deep_mads = settings$duplet_deep_mads)
if (is.null(dd)) stop("no barcodes with all three rounds")
colours <- sample_palette(dd$barcodes$sample[dd$barcodes$is_cell])

# Helvetica in the PNGs too: plain "sans" resolves to Liberation Mono in the
# image, Helvetica to its metric twin Liberation Sans.
font <- "Helvetica"
ggplot2::update_geom_defaults("text", list(family = font))
ggplot2::update_geom_defaults(ggrepel::GeomTextRepel, list(family = font))

save_fig <- function(p, name, width, height) {
  caption <- plot_caption(p)
  p <- drop_caption(p)
  svg <- file.path(out_dir, paste0(name, ".svg"))
  svglite::svglite(svg, width = width, height = height, fix_text_size = FALSE,
                   system_fonts = list(sans = "Liberation Sans", mono = "Liberation Mono"))
  print(p); grDevices::dev.off()
  # Helvetica first, as in the report.
  txt <- readLines(svg, warn = FALSE, encoding = "UTF-8")
  txt <- gsub("font-family: \"Liberation Sans\"",
              "font-family: Helvetica, Arial, Liberation Sans, sans-serif", txt, fixed = TRUE)
  writeLines(txt, svg, useBytes = TRUE)
  ragg::agg_png(file.path(out_dir, paste0(name, ".png")), width = width, height = height,
                units = "in", res = 200)
  print(p + ggplot2::theme(text = ggplot2::element_text(family = font))); grDevices::dev.off()
  list(name = name, caption = caption)
}

figs <- list()
samples <- sort(unique(dd$barcodes$sample[dd$barcodes$is_cell]))
for (smp in samples) {
  key <- gsub("[^A-Za-z0-9._-]+", "_", smp)
  figs[[length(figs) + 1]] <- c(save_fig(
    plot_barcode_flow(dd, smp, colours = colours,
                      title = paste0(smp, " - barcodes from Round 1 to Round 2 to Round 3")),
    paste0(key, "-sankey"), 10, 7), sample = smp, kind = "Sankey")
  n_round1 <- uniqueN(dd$barcodes$round1[dd$barcodes$sample == smp])
  figs[[length(figs) + 1]] <- c(save_fig(
    plot_link_heatmap(dd, smp, "round1_round2", title = paste0(smp, " - Round 1 x Round 2")),
    paste0(key, "-heatmap-round1-round2"), 12, 2.2 + 0.13 * n_round1),
    sample = smp, kind = "Heatmap, Round 1 x Round 2")
}
# Round 2 wells hold every sample's cells, so the second round is one figure.
figs[[length(figs) + 1]] <- c(save_fig(
  plot_link_heatmap(dd, NULL, "round2_round3", title = "All samples - Round 2 x Round 3"),
  "all-samples-heatmap-round2-round3", 12, 2.2 + 0.13 * dd$n_round2),
  sample = "All samples (Round 2 x Round 3)", kind = "Heatmap, Round 2 x Round 3")
samples <- c(samples, "All samples (Round 2 x Round 3)")

# The co-travelling test over every barcode (no cell calling involved), and
# the per-cell flags.
figs[[length(figs) + 1]] <- c(save_fig(plot_link_test(dd, title = "Links the test calls co-travelling"),
                                       "link-test", 12, 6),
                              sample = "Duplet flags", kind = "Link share against barcodes per source")
figs[[length(figs) + 1]] <- c(save_fig(plot_duplet_flags(dd, title = "Duplet flags of each cell"),
                                       "duplet-flags", 10, 6),
                              sample = "Duplet flags", kind = "Cells by depth and flag")
samples <- c(samples, "Duplet flags")
flagged <- dd$links[dd$links$sticky, ]
flagged <- flagged[order(flagged$q), ][seq_len(min(20, nrow(flagged))), ]

html_table <- function(df) {
  head <- paste0("<tr>", paste0("<th>", esc(names(df)), "</th>", collapse = ""), "</tr>")
  rows <- apply(df, 1, function(r) paste0("<tr>", paste0("<td>", esc(r), "</td>", collapse = ""), "</tr>"))
  paste0("<table>", head, paste(rows, collapse = ""), "</table>")
}
rules_text <- paste0(
  "<h3>The rules</h3>",
  "<p><b>Co-travelling link</b>: counts the barcodes on a link (at least ", dd$min_reads, " reads; ",
  "a background barcode also at least 1% of the link's largest barcode, which removes ",
  "its one-base error copies) ",
  "and tests that count against a binomial with the target's share of the round, Benjamini-Hochberg at ",
  scales::percent(dd$fdr), " over the round's links. Depth does not enter, so one very deep barcode cannot ",
  "make a link sticky. This replaces the flat rule (a link carrying more than 10% of its source's reads), ",
  "which flagged deep barcodes surrounded by their own error copies.</p>",
  "<p><b>Unusually deep cell</b>: more unique fragments than the sample's median plus ", dd$deep_mads,
  " median absolute deviations on a log scale. A clump that kept one barcode through all three rounds is ",
  "one such cell.</p>")
esc <- function(x) gsub("<", "&lt;", gsub("&", "&amp;", x, fixed = TRUE), fixed = TRUE)
sections <- vapply(samples, function(smp) {
  mine <- Filter(function(f) identical(f$sample, smp), figs)
  paste0("<h2>", esc(smp), "</h2>", paste(vapply(mine, function(f) paste0(
    "<figure><figcaption class='kind'>", esc(f$kind), " &middot; <a href='", f$name,
    ".svg'>SVG</a> &middot; <a href='", f$name, ".png'>PNG</a></figcaption>",
    "<a href='", f$name, ".svg'><img src='", f$name, ".svg' alt='", esc(f$kind), "'></a>",
    "<p class='caption'>", esc(gsub("\\s*\n\\s*", " ", f$caption)), "</p></figure>"), ""),
    collapse = "\n"))
}, "")
writeLines(c(
  "<!doctype html><html><head><meta charset='utf-8'>",
  "<meta name='viewport' content='width=device-width, initial-scale=1'>",
  paste0("<title>Duplet views - ", esc(experiment), " ", genome, "</title>"),
  "<style>body{font-family:Helvetica,Arial,'Liberation Sans',sans-serif;max-width:1200px;margin:24px auto;padding:0 16px;color:#222;background:#fff}",
  "figure{margin:0 0 28px 0}img{max-width:100%;height:auto;border:1px solid #eee}",
  ".kind{font-weight:bold;margin-bottom:4px}.caption{color:#555;font-size:0.9em;margin:4px 0 0 0}",
  "table{border-collapse:collapse;margin:8px 0 20px 0;font-size:0.9em}td,th{border-bottom:1px solid #ddd;padding:3px 10px;text-align:left}td{text-align:right}</style></head><body>",
  paste0("<h1>Duplet views for review: ", esc(experiment), " (", genome, ")</h1>"),
  paste0("<p>How barcodes travel between pooling rounds. ",
         "Every Round 1 well of a sample is drawn; the Round 2 and Round 3 columns have ", dd$n_round2, ". ",
         "The sankey's ribbons are the barcodes the test counts (cells and background), every link; ",
         "a link is red, and a heatmap tile outlined, when the test calls it co-travelling ",
         "(over every sample and genome, cells and background). Node blocks take the sample's colour. ",
         "Random split: about 1/", dd$n_round2, " per Round 2 barcode. Click a figure to open it on its own.</p>"),
  sections,
  "<h3>Links per round</h3>", html_table(link_test_table(dd)),
  "<h3>Cells per sample</h3>", html_table(duplet_table(dd)),
  if (nrow(flagged)) c("<h3>Co-travelling links</h3>",
    html_table(data.frame(round = paste0(flagged$from_stage, " -> ", flagged$to_stage),
                          from = tag_label(flagged$from), to = tag_label(flagged$to),
                          `barcodes on it` = flagged$units,
                          `expected` = sprintf("%.1f", flagged$expected_units),
                          `q` = signif(flagged$q, 2),
                          `share of the source's reads` = scales::percent(flagged$share, accuracy = 0.1),
                          check.names = FALSE))),
  rules_text,
  "</body></html>"), file.path(out_dir, "index.html"), useBytes = TRUE)
message("wrote ", length(figs), " figures to ", out_dir)
