#!/usr/bin/env Rscript
# Render one epidex report per reference in a pipeline run.
#
#   Rscript render.R --run-dir <results>                      # -> <results>/report/
#   Rscript render.R --run-dir <results> --settings settings.yml --genome hg38
#   Rscript render.R --settings settings.yml --out-dir <test dir> --stats-dir <test dir>
#   Rscript render.R --settings settings.yml --run-dir <results> --tag m-c001-pe
#
# --run-dir    the pipeline's results directory (or run_dir in the settings).
# --out-dir    where the HTML goes; default <run-dir>/report.
# --stats-dir  where the report's cell call (<name>.cells.tsv.gz) goes;
#              default <run-dir>/statistics. Never beside the HTML.
# --settings   optional settings file (settings.example.yml); without one the
#              defaults in R/05-settings.R apply.
# --genome     one reference only; default every reference of the run.
#
# `--tag` names the report after the run rather than after the experiment, and
# repeats the tag in the title. Without it, two runs of the same experiment --
# the same data through different read modes, say -- write to the same file.
#
# A multi-reference run gives one self-contained HTML per reference, from the
# same template: a reference with reference presets simply has more sections
# than one without.

suppressPackageStartupMessages({
  library(rmarkdown)
  library(yaml)
})

parse_args <- function(argv) {
  out <- list()
  i <- 1
  while (i <= length(argv)) {
    key <- sub("^--", "", argv[i])
    if (i == length(argv) || startsWith(argv[i + 1], "--")) {
      out[[key]] <- TRUE; i <- i + 1
    } else {
      out[[key]] <- argv[i + 1]; i <- i + 2
    }
  }
  out
}

args <- parse_args(commandArgs(trailingOnly = TRUE))
here <- dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
if (!length(here) || is.na(here)) here <- getwd()

settings_file <- args$settings %||% ""
source(file.path(here, "R", "00-theme.R"))   # for %||%
source(file.path(here, "R", "05-settings.R"))
source(file.path(here, "R", "10-io.R"))

base <- MABID_DEFAULTS
if (nzchar(settings_file)) base <- utils::modifyList(base, yaml::read_yaml(settings_file))
if (!is.null(args$`run-dir`)) base$run_dir <- args$`run-dir`
if (is.null(base$run_dir)) stop("give --run-dir or set run_dir in the settings file")

run <- mabid_run(base$run_dir)
genomes <- if (!is.null(args$genome)) args$genome else base$genome %||% run$genomes
experiments <- base$experiment %||% run$experiments

out_dir <- args$`out-dir` %||% file.path(base$run_dir, "report")
stats_dir <- args$`stats-dir` %||% file.path(base$run_dir, "statistics")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(stats_dir, showWarnings = FALSE, recursive = TRUE)

tag <- if (is.character(args$tag)) args$tag else NULL

for (experiment in experiments) {
  for (genome in genomes) {
    name <- paste0(tag %||% experiment, "-", genome)
    message("=== rendering ", name)
    # Each report gets its own intermediates directory: rendering two in the
    # same directory lets knitr caches and figure paths collide.
    rmarkdown::render(
      input = file.path(here, "epidex_report.Rmd"),
      output_file = paste0(name, ".html"),
      output_dir = out_dir,
      intermediates_dir = file.path(tempdir(), name),
      knit_root_dir = here,
      params = list(
        settings = if (nzchar(settings_file)) normalizePath(settings_file) else "",
        run_dir = base$run_dir,
        genome = genome,
        experiment = experiment,
        title = paste0(experiment, " · ", genome,
                       if (is.null(tag)) "" else paste0(" · ", tag)),
        code_dir = file.path(here, "R"),
        cells_out = file.path(normalizePath(stats_dir), paste0(name, ".cells.tsv.gz"))
      ),
      envir = new.env(parent = globalenv()),
      quiet = FALSE
    )
    message("    -> ", file.path(out_dir, paste0(name, ".html")))
  }
}
