#!/usr/bin/env Rscript
# Precompute the report's heavy pieces for one genome, while the pipeline is
# still running (the REPORT_PREP processes): one call per genome and kind of
# output, once every output of that kind exists.
#
#   Rscript prep.R --kind split_bam --genome hg38 --settings report_settings.yml \
#                  --cache-dir report_cache --threads 8 --memory-gb 16 \
#                  [--single-cell true] <split BAMs>
#   Rscript prep.R --kind fragments ... <fragment files>
#   Rscript prep.R --kind bigwig    ... --bin-size '10000' <bigWigs>
#
# What each kind computes, with the same functions the report uses, into the
# report cache layout (R/08-cache.R) under --cache-dir:
#
#   split_bam  every BAM's tornado track (bamCoverage) and its matrix for
#              every tornado region set; for bulk, the read-based FRiP against
#              every FRiP peak set. Also the presets' own data, once: the
#              reference bigWigs' tornado matrices and correlation bins and the
#              reference BAMs' FRiPs (the split BAMs' header gives the contigs).
#   fragments  per-cell fragment and in-peak counts for every FRiP peak set
#   bigwig     the correlation bins of every chromosome the correlations use
#
# The pieces of one call are independent jobs (one input file, or one preset
# file), run over forked workers: at most --threads of them, and fewer when
# the biggest job's estimated memory times the number of workers would exceed
# --memory-gb. Forks are fine here, unlike in the report (worker_lapply): this
# process holds nothing but the loaded packages. A job that fails is reported
# and skipped; the others stand, and the render computes whatever is missing.
#
# The keys are made from the files' content, so what is computed here from a
# staged copy is found by the render for the published file. Anything this
# does not compute -- or computes for settings that changed since -- the
# render computes itself.
#
# Region sets and peak sets come from every preset row for the genome, not
# only those of the report's samples: a superset, so the cache holds
# everything the report can ask for.

suppressPackageStartupMessages({
  library(data.table)
  library(GenomicRanges)
  library(rtracklayer)
  library(Rsamtools)
  library(yaml)
  library(ggplot2)
  library(parallel)
})

parse_args <- function(argv) {
  out <- list(files = character())
  i <- 1
  while (i <= length(argv)) {
    if (startsWith(argv[i], "--")) {
      out[[sub("^--", "", argv[i])]] <- argv[i + 1]
      i <- i + 2
    } else {
      out$files <- c(out$files, argv[i])
      i <- i + 1
    }
  }
  out
}

args <- parse_args(commandArgs(trailingOnly = TRUE))
here <- dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
for (f in sort(list.files(file.path(here, "R"), pattern = "\\.R$", full.names = TRUE))) source(f)

settings_file <- args$settings %||% ""
if (!file.exists(settings_file)) settings_file <- ""
settings <- mabid_settings(list(run_dir = "."), settings_file = settings_file)
settings$cache_dir <- normalizePath(args$`cache-dir` %||% "report_cache", mustWork = FALSE)
genome <- args$genome
settings <- resolve_for_genome(settings, genome)
invisible(tornado_engine(settings))  # an unknown engine fails here, not in the render
run <- list(params = list())        # container_exec runs tools directly in the image
single_cell <- identical(tolower(args$`single-cell` %||% "false"), "true")
kind <- args$kind
if (!kind %in% c("split_bam", "fragments", "bigwig")) stop("unknown --kind ", kind)

cores <- max(1L, as.integer(args$threads %||% settings$threads %||% 1))
gb <- 1024^3
# The process's own share (packages, the job list) comes off the top.
budget <- max(1, as.numeric(args$`memory-gb` %||% 4) - 1) * gb

presets <- if (nzchar(settings$reference_presets %||% "")) {
  read_reference_presets(settings$reference_presets, genome, quiet = TRUE)
} else NULL
sets <- tornado_sets(presets, settings)
has_sets <- !is.null(sets) && nrow(sets) > 0
frip_rows <- if (is.null(presets)) NULL else presets[presets$use_frip == TRUE & !is.na(presets$bed), ]
frip_beds <- if (is.null(frip_rows) || !nrow(frip_rows)) character() else
  stats::setNames(frip_rows$bed, frip_rows$label)

# The correlation bin size: the settings', else the run's bin_size.
correlation_bin <- settings$correlation_bin_size %||% {
  b <- run_bin_size(list(params = list(bin_size = args$`bin-size`)))
  if (is.null(b)) 1e4 else b[["default"]]
}

#' Whether the report draws this output (its ligation view and sample).
wanted <- function(path) {
  meta <- parse_output_name(path)
  if (!nrow(meta)) return(TRUE)
  if (length(settings$ligation_views) && !meta$ligation %in% settings$ligation_views) return(FALSE)
  if (length(settings$sample_filter) && !is.na(meta$sample) &&
      !meta$sample %in% settings$sample_filter) return(FALSE)
  TRUE
}

#' Every region set's regions, for a genome's contigs. Written here, before
#' any worker starts: the region files are shared by every job, and two
#' workers writing the same one would race.
regions_for <- function(keep_chroms) {
  lapply(seq_len(nrow(sets)), function(i)
    tornado_regions(settings, sets$label[i], sets$bed[i], keep_chroms,
                    min_width = if (sets$anchor[i] == "scale") sets$bin[i] else 1))
}

#' Bytes the largest matrix of these regions takes while it is written: the
#' values, their row sums and the serialised copy.
matrix_cost <- function(regions) {
  if (!has_sets) return(0)
  n <- vapply(regions, function(r) length(readLines(r[["bare"]], warn = FALSE)), numeric(1))
  max(n * (2 * sets$flank + sets$body) / sets$bin * 8 * 3)
}

matrices_for <- function(bigwig, regions) {
  for (i in seq_len(nrow(sets))) {
    t0 <- proc.time()[["elapsed"]]
    tornado_matrix(settings, run, bigwig, regions[[i]], sets[i, ])
    message(sprintf("  matrix %s x %s: %.1f s", basename(bigwig), sets$label[i],
                    proc.time()[["elapsed"]] - t0))
  }
}

#' The correlation bins of one bigWig, for the chromosomes the report uses.
correlation_bins <- function(bigwig, chrom_sizes) {
  sizes <- stats::setNames(as.numeric(chrom_sizes), bare_chrom(names(chrom_sizes)))
  chroms <- settings$correlation_chroms %||% standard_chromosomes(chrom_sizes)
  sizes <- sizes[intersect(bare_chrom(chroms), names(sizes))]
  sizes <- sizes[!is.na(sizes) & sizes > correlation_bin]
  available <- names(rtracklayer::seqinfo(rtracklayer::BigWigFile(bigwig)))
  lookup <- stats::setNames(available, bare_chrom(available))
  for (chrom in intersect(names(sizes), names(lookup))) {
    bigwig_chrom_bins_cached(settings, bigwig, lookup[[chrom]], sizes[[chrom]], correlation_bin)
  }
}

# -- the jobs: a label, an estimated peak memory and what to run -------------
jobs <- list()
add_job <- function(label, cost, fun) {
  jobs[[length(jobs) + 1]] <<- list(label = label, cost = max(cost, 0.5 * gb), fun = fun)
}

files <- args$files
skipped <- !vapply(files, wanted, logical(1))
for (path in files[skipped]) message("skipped (not in the report's views or samples): ", basename(path))
files <- files[!skipped]

if (kind == "split_bam") {
  region_cache <- list()
  regions_of <- function(keep) {
    id <- paste(keep, collapse = ",")
    if (is.null(region_cache[[id]])) region_cache[[id]] <<- regions_for(keep)
    region_cache[[id]]
  }
  for (path in files) {
    if (has_sets) local({
      p <- path
      r <- regions_of(names(chrom_sizes_from_bam(p)))
      add_job(paste("tornado", basename(p)), max(1 * gb, matrix_cost(r)), function(threads) {
        settings$threads <- threads
        bigwig <- tornado_bigwig(settings, run, genome, p)
        matrices_for(bigwig, r)
      })
    })
    if (!single_cell && length(frip_beds)) local({
      p <- path
      add_job(paste("FRiP", basename(p)), 1.5 * gb, function(threads) {
        for (bed in unique(frip_beds)) reference_frip(settings, run, p, bed)
      })
    })
  }

  # The presets' own data, once per genome: contigs from the first split BAM.
  if (!is.null(presets) && length(args$files)) {
    chrom_sizes <- chrom_sizes_from_bam(args$files[1])
    refs <- presets[presets$use_tornado == TRUE & !is.na(presets$bigwig) & !is.na(presets$epitope), ]
    if (has_sets && nrow(refs)) {
      regions <- regions_of(names(chrom_sizes))
      for (bw in unique(refs$bigwig)) local({
        b <- bw
        add_job(paste("tornado", basename(b)), max(1 * gb, matrix_cost(regions)),
                function(threads) matrices_for(b, regions))
      })
    }
    for (bw in unique(preset_tracks(presets, "use_correlation"))) local({
      b <- bw
      add_job(paste("correlation bins", basename(b)), 1 * gb,
              function(threads) correlation_bins(b, chrom_sizes))
    })
    if (length(frip_beds)) {
      for (i in seq_len(nrow(frip_rows))) {
        row <- frip_rows[i, ]
        bam <- if (!is.na(row$bam)) row$bam else {
          same <- presets$bam[!is.na(presets$bam) & !is.na(presets$epitope) &
                                presets$epitope %in% row$epitope]
          if (length(same)) same[1] else NA_character_
        }
        if (!is.na(bam)) local({
          b <- bam
          bed <- row$bed
          add_job(paste("reference FRiP", basename(b), row$label), 1.5 * gb,
                  function(threads) reference_frip(settings, run, b, bed))
        })
      }
    }
  } else if (is.null(presets)) {
    message("no reference presets for ", genome)
  }
} else if (kind == "fragments") {
  if (length(frip_beds)) for (path in files) local({
    p <- path
    # The table is read whole: about ten times its compressed size.
    add_job(paste("FRiP", basename(p)), 10 * file.size(p), function(threads) {
      if (fragment_file_has_data(p)) peak_counts_cached(settings, p, frip_beds[!duplicated(frip_beds)])
    })
  })
} else if (kind == "bigwig") {
  for (path in files) local({
    p <- path
    add_job(paste("correlation bins", basename(p)), 1 * gb, function(threads) {
      lengths <- GenomeInfoDb::seqlengths(rtracklayer::seqinfo(rtracklayer::BigWigFile(p)))
      correlation_bins(p, lengths)
    })
  })
}

# -- run them ----------------------------------------------------------------
run_one <- function(job, threads) {
  t0 <- proc.time()[["elapsed"]]
  out <- tryCatch({ job$fun(threads); "ok" },
                  error = function(e) paste("FAILED:", conditionMessage(e)))
  message(sprintf("%s: %s, %.1f s", job$label, out, proc.time()[["elapsed"]] - t0))
  identical(out, "ok")
}

if (length(jobs)) {
  cost <- vapply(jobs, `[[`, 0, "cost")
  workers <- min(cores, length(jobs), max(1, floor(budget / max(cost))))
  threads <- max(1L, cores %/% workers)
  message(sprintf("%s %s: %d jobs on %d workers (%d threads each, %.1f GB budget, biggest job %.1f GB)",
                  genome, kind, length(jobs), workers, threads, budget / gb, max(cost) / gb))
  order <- order(-cost)
  ok <- if (workers > 1) {
    mclapply(jobs[order], run_one, threads = threads, mc.cores = workers, mc.preschedule = FALSE)
  } else {
    lapply(jobs[order], run_one, threads = threads)
  }
  # A worker killed outright (out of memory) comes back as an error object.
  failed <- sum(!vapply(ok, isTRUE, logical(1)))
  if (failed) message(failed, " of ", length(jobs), " jobs failed; the render computes those itself")
} else {
  message(genome, " ", kind, ": nothing to compute")
}

# The regions are written by every task that needs them and recomputed by the
# render in its own cache; only what is specific to these inputs is published.
unlink(file.path(settings$cache_dir, "tornado", "regions"), recursive = TRUE)
