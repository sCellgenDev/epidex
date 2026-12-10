# The report cache: derived data kept between renders, under
# <run_dir>/report_cache/.
#
# Two kinds of entry, both keyed by their inputs:
#
# - per input file (a tornado track rebuilt from a split BAM, its matrices, a
#   fragment file's FRiP counts, a bigWig binned for the correlations), which
#   the pipeline's REPORT_PREP tasks compute while the run is still going,
#   in their own task directories, and publish here;
# - per piece of a section (`cached()`), which make a re-render after a
#   settings change recompute only what the change touched.
#
# Keys are made from the CONTENT of the input files -- name, size and the
# first and last MB -- not from their path or time stamp: a prep task sees a
# staged copy of a split BAM in its work directory, the render the published
# one in outs/, and the two must give the same key.

#' Where derived files for one run are kept between renders.
report_cache_dir <- function(settings, ...) {
  root <- settings$cache_dir %||% ""
  if (!nzchar(root)) root <- file.path(settings$run_dir, "report_cache")
  d <- file.path(root, ...)
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
  d
}

#' A file's identity by content: its name, size and an MD5 of its first and
#' last MB. Reading 2 MB costs milliseconds; a whole BAM would cost minutes.
#' Remembered per path, size and mtime for the rest of the session.
file_fingerprint <- function(path) {
  if (is.na(path) || !nzchar(path) || !file.exists(path)) return(paste0("missing:", basename(path)))
  info <- file.info(path)
  memo <- paste(normalizePath(path), info$size, as.numeric(info$mtime))
  # Looked up rather than defined at the top of the file: the tornado workers
  # get the report's functions only (worker_lapply), not its other objects.
  prints <- get0(".fingerprints", envir = globalenv(), inherits = FALSE)
  if (is.null(prints)) {
    prints <- new.env(parent = emptyenv())
    assign(".fingerprints", prints, envir = globalenv())
  }
  hit <- prints[[memo]]
  if (!is.null(hit)) return(hit)
  mb <- 2^20
  head <- digest::digest(file = path, algo = "md5", length = mb)
  tail <- if (info$size > mb) digest::digest(file = path, algo = "md5", skip = info$size - mb) else ""
  out <- paste(basename(path), format(info$size, scientific = FALSE), head, tail, sep = ":")
  assign(memo, out, envir = prints)
  out
}

#' A short, stable key for a set of input files plus any other values.
#'
#' The values are serialised, so a vector, a list of settings or a set of
#' cell barcodes key as they are; NULL is a value like any other.
cache_key <- function(paths = character(), ...) {
  prints <- vapply(as.character(paths), file_fingerprint, "", USE.NAMES = FALSE)
  substr(digest::digest(list(prints, list(...)), algo = "md5"), 1, 16)
}

#' The value of `expr`, computed once per distinct set of inputs.
#'
#' `files` are the input files the piece reads and `values` everything else
#' it depends on -- only the settings it actually reads, so a change to an
#' unrelated setting leaves it cached. Stored as
#' report_cache/sections/<label>/<key>.rds, written under a temporary name
#' and renamed, so an interrupted render leaves nothing half-written for the
#' next one to trust.
cached <- function(settings, label, files = character(), values = list(), expr) {
  key <- cache_key(files, label, values)
  dir <- report_cache_dir(settings, "sections", label)
  path <- file.path(dir, paste0(key, ".rds"))
  if (file.exists(path)) {
    value <- tryCatch(readRDS(path), error = function(e) NULL)
    if (!is.null(value)) return(value)
  }
  value <- expr
  if (!is.null(value)) {
    tmp <- paste0(path, ".tmp", Sys.getpid())
    saveRDS(value, tmp)
    file.rename(tmp, path)
  }
  value
}

#' The settings whose cache the region readers of the tracks and the cell
#' matrices use (`read_bigwig_region`, `read_fragments_region`), set once by
#' the report's configure chunk. Unset -- a function called on its own -- they
#' read without caching.
use_report_cache <- function(settings) options(epidex.report_cache = settings)
report_cache_settings <- function() getOption("epidex.report_cache")

# ---------------------------------------------------------------- figures ----
#
# The drawn figures themselves, so a re-render does not draw again what it
# drew before: report_cache/figures/<key>.svg, with the caption beside it.
# Drawing is most of what an unchanged re-render still costs (the tornado
# heatmaps above all). Only figures shown with show_fig(plot_x(...), id,
# cache = TRUE) are cached, and only in the vector mode (not with
# rasterize_plots).
#
# The key is everything the figure can depend on: the plotting function's
# name and the VALUES of its arguments (evaluated, so the data a figure shows
# are part of its key), the figure id and size, the device arguments and
# figure_dpi, the theme (report preset and ggplot2's), the svglite version, and
# a hash of the report's R code -- any change to R/ draws every cached figure
# again rather than trusting that a function did not change. A plotting
# function may therefore read only its arguments and the report's constants;
# one that reads other global state must not be cached.
#
# Data that are expensive to make can be passed as lazy_data(): the figure key
# then holds the data's own key (made from their input files and settings)
# instead of their values, and the data are made only when a figure has to be
# drawn. The tornado data are passed so (tornado_view()): a re-render with
# every tornado figure cached does not touch them, also after
# report_cache/tornado/ was removed.

#' Data made only when needed, identified by `key` until then.
lazy_data <- function(key, make) {
  env <- new.env(parent = emptyenv())
  env$make <- make
  structure(list(key = key, env = env), class = "lazy_data")
}

#' The value of lazy_data() (made once), or `x` itself when it is not lazy.
force_data <- function(x) {
  if (!inherits(x, "lazy_data")) return(x)
  if (is.null(x$env$value)) x$env$value <- x$env$make()
  x$env$value
}

#' Remember the report's code, for the figure keys. Called once, after the
#' R/ files are sourced.
set_report_code <- function(files) {
  .figure_env$code_hash <- digest::digest(lapply(sort(files), readLines, warn = FALSE), algo = "md5")
  invisible()
}

figure_cache_enabled <- function() {
  s <- .figure_env$settings
  !is.null(s) && !isTRUE(as.logical(s$rasterize_plots)) && !isFALSE(s$cache_figures) &&
    (nzchar(s$cache_dir %||% "") || nzchar(s$run_dir %||% ""))
}

#' show_fig() for a call `plot_x(...)`: the figure from the cache, or drawn,
#' cached and shown. `call` is the unevaluated plotting call, `env` where its
#' arguments live.
show_fig_cached <- function(call, env, id) {
  fun <- eval(call[[1]], env)
  args <- lapply(as.list(call)[-1], eval, envir = env)
  # Lazy data key by their key, not their values (which may not exist yet).
  key_args <- lapply(args, function(a) if (inherits(a, "lazy_data")) list(lazy_data = a$key) else a)
  opts <- knitr::opts_current$get()
  width <- as.numeric(opts$fig.width %||% 7)
  height <- as.numeric(opts$fig.height %||% 5)
  theme_state <- get0(".mabid_theme_env", envir = globalenv(), inherits = FALSE)
  key <- substr(digest::digest(list(
    fun = paste(deparse(call[[1]]), collapse = ""), args = key_args, id = id,
    size = c(width, height), dev_args = opts$dev.args,
    format = figure_format(id), dpi = figure_dpi_of(id),
    theme = if (is.environment(theme_state)) as.list(theme_state, all.names = TRUE),
    ggtheme = ggplot2::theme_get(), code = .figure_env$code_hash,
    svglite = as.character(utils::packageVersion("svglite"))), algo = "md5"), 1, 20)
  dir <- report_cache_dir(.figure_env$settings, "figures")
  svg <- file.path(dir, paste0(key, ".svg"))
  cap <- file.path(dir, paste0(key, ".caption"))
  if (!file.exists(svg) || !file.exists(cap)) {
    p <- do.call(fun, lapply(args, force_data))
    if (is.null(p)) return(invisible())
    caption <- ""
    if (inherits(p, "ggplot")) {
      p <- order_samples_in_plot(p)
      caption <- plot_caption(p)
      p <- drop_caption(p)
      p <- apply_figure_format(p, id)
    }
    tmp <- paste0(svg, ".tmp", Sys.getpid())
    current <- grDevices::dev.cur()
    do.call(svglite::svglite, c(list(filename = tmp, width = width, height = height), opts$dev.args))
    drawn <- tryCatch({ print(p); TRUE }, finally = grDevices::dev.off())
    if (current > 1) grDevices::dev.set(current)
    writeLines(caption %||% "", paste0(cap, ".tmp", Sys.getpid()), useBytes = TRUE)
    file.rename(paste0(cap, ".tmp", Sys.getpid()), cap)
    file.rename(tmp, svg)
  }
  # Named as knitr's plot hook names a figure: the chunk label, numbered after
  # the first in the same chunk.
  label <- opts$label %||% id
  .figure_env$shown <- union(.figure_env$shown, label)
  n <- (.figure_env$names[[label]] %||% 0L) + 1L
  .figure_env$names[[label]] <- n
  cat(inline_svg(svg, name = paste0(label, if (n > 1) paste0("-", n))))
  caption <- paste(readLines(cap, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  if (nzchar(caption)) cat(caption_html(caption))
  invisible()
}
