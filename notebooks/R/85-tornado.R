# Tornado plots: signal of every track around a set of regions, as deepTools
# draws them -- a summary profile per track and region set, and one row per
# region in the heatmaps.
#
# bamCoverage (from the pipeline's container) makes the tracks. The matrices
# are computeMatrix's, computed in R by default (`tornado_engine: epidex`,
# `epidex_matrix`: the same numbers in seconds rather than minutes;
# `tornado_engine: deepTools` runs computeMatrix itself). Every matrix is reduced to what the figures draw in a
# worker process, within a memory budget, so the report never holds all of
# them (`tornado_data`). The drawing is ggplot so the figures share the
# report's theme and epitope colours.
#
# The pipeline's own bigWigs are binned at 10 kb, which flattens anything at a
# TSS or a peak, so tornado tracks are rebuilt from the split BAMs at
# `tornado_bin_size`. Everything is cached under the report cache: a re-render
# recomputes only what a changed input invalidated.
#
# Strand is honoured: a region with `-` in the BED's sixth column is read
# right to left, so "upstream" is upstream of the feature (a TSS, a gene)
# rather than to its left. Regions without a strand are read as given.

#' Tornado-resolution bigWigs for the split BAMs of one genome and ligation.
#'
#' CPM-normalised, so samples of different depth can be compared.
#' `build = FALSE` leaves `path` empty and builds nothing: tornado_view()
#' builds the tracks only if a figure has to be drawn. `bam` is the split BAM.
tornado_tracks <- function(settings, run, genome, ligation, samples = NULL, build = TRUE) {
  bams <- parse_output_name(run_files(run, "split_bam", genome = genome))
  bams <- bams[bams$ligation %in% ligation, , drop = FALSE]
  if (!is.null(samples)) bams <- bams[bams$sample %in% samples, , drop = FALSE]
  if (!nrow(bams)) return(NULL)
  bams$bigwig <- if (build) vapply(bams$path, function(p) tornado_bigwig(settings, run, genome, p), "")
                 else NA_character_
  data.frame(label = bams$sample, sample = bams$sample, epitope = bams$epitope,
             path = bams$bigwig, kind = "sample", bam = bams$path, stringsAsFactors = FALSE)
}

#' One split BAM's tornado track (cached): CPM at `tornado_bin_size`. Keyed
#' by the BAM's content, so the track a REPORT_PREP task built from its staged
#' copy is the one the render finds for the published BAM.
tornado_bigwig <- function(settings, run, genome, bam) {
  bin <- settings$tornado_bin_size
  dir <- report_cache_dir(settings, "tornado", genome, "bigwig")
  out <- file.path(dir, paste0(sub("\\.bam$", "", basename(bam)), ".",
                               cache_key(bam, bin), ".bw"))
  if (file.exists(out)) return(out)
  message("tornado: bamCoverage ", basename(bam))
  tmp <- sub("\\.bw$", ".tmp.bw", out)
  container_exec(settings, run, c(
    "bamCoverage", "-b", bam, "-o", tmp,
    "--binSize", as.character(bin), "--normalizeUsing", "CPM",
    "-p", as.character(settings$threads %||% 4)),
    stdout = FALSE)
  file.rename(tmp, out)
  out
}

#' Region sets from the presets, with their matrix geometry.
#'
#' Every set is scored for every epitope. `flank`, `body` and `bin` come from
#' the preset row where given -- an H3K27me3 domain wants a far wider window
#' than an H3K4me3 peak -- and from the settings otherwise.
tornado_sets <- function(presets, settings) {
  if (is.null(presets)) return(NULL)
  d <- presets[presets$use_tornado == TRUE & !is.na(presets$bed), , drop = FALSE]
  if (!nrow(d)) return(NULL)
  num <- function(col, default) {
    v <- if (col %in% names(d)) suppressWarnings(as.numeric(d[[col]])) else rep(NA_real_, nrow(d))
    ifelse(is.na(v), default, v)
  }
  data.frame(label = d$label, bed = d$bed, anchor = d$anchor,
             flank = num("flank", settings$tornado_flank),
             body = ifelse(d$anchor == "scale", num("body", settings$tornado_body), 0),
             bin = num("bin", settings$tornado_bin_size),
             stringsAsFactors = FALSE)
}

#' Write a region set as the 6-column BED deepTools 4 insists on, once with
#' bare contig names and once with `chr`, subsampled to `max_regions`.
#'
#' Rows get unique names (`<set>:<n>`), which is how the per-track matrices are
#' joined back together: deepTools drops a region on a contig a bigWig does not
#' have, so row positions alone do not line up across tracks.
#'
#' `min_width` is the bin size for scaled sets: deepTools 4 returns an all-zero
#' row, flanks included, for a region shorter than one bin, so a set of 240 bp
#' peaks scaled at 1 kb would come back almost entirely empty.
tornado_regions <- function(settings, label, bed, keep_chroms, min_width = 1, seed = 1) {
  key <- cache_key(bed, settings$tornado_max_regions, seed, min_width,
                   paste(keep_chroms, collapse = ","))
  dir <- report_cache_dir(settings, "tornado", "regions")
  stem <- file.path(dir, paste0(gsub("[^A-Za-z0-9]+", "_", label), ".", key))
  out <- c(bare = paste0(stem, ".bare.bed"), chr = paste0(stem, ".chr.bed"))
  if (all(file.exists(out))) return(out)

  lines <- grep("^(#|track|browser)", readLines(bed, warn = FALSE), value = TRUE, invert = TRUE)
  f <- data.table::fread(text = paste(lines, collapse = "\n"), header = FALSE,
                         sep = "\t", fill = TRUE, showProgress = FALSE)
  d <- data.table::data.table(chrom = bare_chrom(f[[1]]), start = as.integer(f[[2]]),
                              end = as.integer(f[[3]]))
  d$strand <- if (ncol(f) >= 6) as.character(f[[6]]) else "."
  d$strand[!d$strand %in% c("+", "-")] <- "."
  d <- d[d$chrom %in% bare_chrom(keep_chroms) & d$end - d$start >= min_width, ]
  cap <- as.numeric(settings$tornado_max_regions %||% 0)
  if (cap > 0 && nrow(d) > cap) {
    set.seed(seed)
    d <- d[sort(sample.int(nrow(d), cap)), ]
  }
  d$name <- paste0(label, ":", seq_len(nrow(d)))
  d$score <- 0L
  cols <- c("chrom", "start", "end", "name", "score", "strand")
  data.table::fwrite(d[, cols, with = FALSE], out[["bare"]], sep = "\t", col.names = FALSE)
  d$chrom <- paste0("chr", d$chrom)
  data.table::fwrite(d[, cols, with = FALSE], out[["chr"]], sep = "\t", col.names = FALSE)
  out
}

#' Whether a bigWig names its contigs with a `chr` prefix.
bigwig_uses_chr <- function(path) {
  any(startsWith(names(rtracklayer::seqinfo(rtracklayer::BigWigFile(path))), "chr"))
}

#' The matrix engine, case-insensitively: "epidex" or "deeptools".
tornado_engine <- function(settings) {
  engine <- tolower(settings$tornado_engine %||% "epidex")
  if (!engine %in% c("epidex", "deeptools")) {
    stop("tornado_engine must be epidex or deepTools, not ", settings$tornado_engine)
  }
  engine
}

#' One bigWig over one region set as a matrix, cached.
#'
#' `tornado_engine` "epidex" (the default) computes it in R
#' (`epidex_matrix`); "deepTools" runs computeMatrix from the container. The
#' two agree to float32 rounding (about 1e-8 relative, checked on
#' nine mm10 region sets); epidex takes seconds where computeMatrix, which
#' reads every base of every window, takes minutes. A matrix deepTools already
#' wrote to the cache is used whatever the engine.
#'
#' Returns the paths of the values as an R matrix (`rds`, region names as row
#' names, read back far faster than deepTools' text is parsed) and of the
#' matrix's rows (`rows`: the region numbers it holds, and those with any
#' signal).
tornado_matrix <- function(settings, run, bigwig, regions, set) {
  bed <- regions[[if (bigwig_uses_chr(bigwig)) "chr" else "bare"]]
  key <- cache_key(c(bigwig, bed), set$anchor, set$flank, set$body, set$bin)
  stem <- file.path(report_cache_dir(settings, "tornado", "matrix"), key)
  out <- c(mat = paste0(stem, ".mat.gz"), rds = paste0(stem, ".rds"),
           rows = paste0(stem, ".rows.rds"))
  if (all(file.exists(out[c("rds", "rows")]))) return(out[c("rds", "rows")])
  engine <- tornado_engine(settings)
  if (file.exists(out[["mat"]]) || identical(engine, "deeptools")) {
    if (!file.exists(out[["mat"]])) {
      mode <- if (set$anchor == "scale") {
        c("scale-regions", "-m", format(set$body, scientific = FALSE))
      } else {
        c("reference-point", "--referencePoint", if (set$anchor == "start") "TSS" else "center")
      }
      flank <- format(set$flank, scientific = FALSE)
      container_exec(settings, run, c(
        "computeMatrix", mode, "-S", bigwig, "-R", bed, "-a", flank, "-b", flank,
        "--binSize", format(set$bin, scientific = FALSE), "--missingDataAsZero",
        "-p", "1", "-o", paste0(out[["mat"]], ".tmp.gz")), stdout = FALSE)
      file.rename(paste0(out[["mat"]], ".tmp.gz"), out[["mat"]])
    }
    m <- data.table::fread(cmd = paste("gzip -dc", shQuote(out[["mat"]])), skip = 1,
                           header = FALSE, showProgress = FALSE)
    values <- as.matrix(m[, -(1:6)])
    values[!is.finite(values)] <- 0
    rownames(values) <- m[[4]]
    rm(m)
  } else {
    values <- epidex_matrix(bigwig, bed, set)
  }
  # Region names are `<set>:<n>`; the number alone identifies the row.
  number <- as.integer(sub(".*:", "", rownames(values)))
  rows <- list(present = number, signal = number[rowSums(values) > 0])
  # Written under a temporary name and renamed, so an interrupted render
  # leaves no half-written cache file behind for the next one to trust.
  tmp <- paste0(out[c("rds", "rows")], ".tmp")
  # gzip level 1: most bins are empty, so this is several times smaller than
  # the raw values at little cost in time.
  con <- gzfile(tmp[1], "wb", compression = 1)
  saveRDS(values, con)
  close(con)
  saveRDS(rows, tmp[2])
  file.rename(tmp, out[c("rds", "rows")])
  unlink(out[["mat"]])
  out[c("rds", "rows")]
}

#' The matrix computeMatrix would write, computed in R from the bigWig's
#' intervals instead of from its every base.
#'
#' deepTools (with --missingDataAsZero) reads each window base by base and
#' averages each bin: the integral of the signal over the bin, gaps and the
#' space past a chromosome's ends counting as zero, divided by the bin's
#' length. Here the integral comes from a running sum over the bigWig's
#' intervals, evaluated at every bin edge -- the same numbers to within
#' floating-point rounding, without touching the bases in between. A set of
#' 100k regions in 1 Mb windows takes seconds instead of minutes.
#'
#' Windows and bins follow deepTools 3.5/4 for single-interval regions:
#' - `center`: [c - flank, c + flank), c = start + (end - start) %/% 2;
#' - `start`: [start - flank, start + flank), or around `end` on the minus
#'   strand;
#' - `scale`: flank, then the region itself split into body/bin bins at
#'   floor(i * length / n) (numpy's linspace), then flank. A bin shorter than
#'   one base is widened to one, as deepTools does;
#' - a minus-strand row is reversed;
#' - a region on a contig the bigWig lacks is left out, as deepTools does.
epidex_matrix <- function(bigwig, bed, set) {
  b <- data.table::fread(bed, header = FALSE, sep = "\t", showProgress = FALSE,
                         col.names = c("chrom", "start", "end", "name", "score", "strand"),
                         colClasses = list(character = c(1, 4, 6)))
  bin <- set$bin; flank <- set$flank
  n_flank <- flank %/% bin
  # One zone's bins, as deepTools partitions it: numpy's
  # linspace(v, v + len, n, endpoint = False, dtype = int) over the window's
  # values, v being the zone's offset into them; a bin is at least one base.
  edges_for <- function(z_start, z_len, n, v_start) {
    i <- seq_len(n) - 1
    off <- trunc(outer(z_len / n, i) + v_start) - v_start
    nxt <- cbind(off[, -1, drop = FALSE], z_len)
    list(starts = z_start + off, ends = z_start + pmax(nxt, off + 1))
  }
  info <- rtracklayer::seqinfo(rtracklayer::BigWigFile(bigwig))
  lengths <- stats::setNames(GenomeInfoDb::seqlengths(info), GenomeInfoDb::seqnames(info))
  b <- b[b$chrom %in% names(lengths), ]
  minus <- b$strand == "-"
  if (set$anchor == "scale") {
    len <- b$end - b$start
    zones <- list(edges_for(b$start - flank, rep(flank, nrow(b)), n_flank, 0),
                  edges_for(b$start, len, set$body %/% bin, flank),
                  edges_for(b$end, rep(flank, nrow(b)), n_flank, flank + len))
  } else {
    anchor <- if (set$anchor == "start") ifelse(minus, b$end, b$start) else
      b$start + (b$end - b$start) %/% 2
    zones <- list(edges_for(anchor - flank, rep(flank, nrow(b)), n_flank, 0),
                  edges_for(anchor, rep(flank, nrow(b)), n_flank, flank))
  }
  starts <- do.call(cbind, lapply(zones, `[[`, "starts"))
  ends <- do.call(cbind, lapply(zones, `[[`, "ends"))
  rm(zones)
  out <- matrix(0, nrow(b), ncol(starts))
  for (chrom in unique(b$chrom)) {
    rows <- which(b$chrom == chrom)
    gr <- rtracklayer::import(rtracklayer::BigWigFile(bigwig),
                              which = GenomicRanges::GRanges(chrom, IRanges::IRanges(1, lengths[[chrom]])))
    if (!length(gr)) next
    a <- GenomicRanges::start(gr) - 1           # 0-based, half-open
    e <- GenomicRanges::end(gr)
    s <- gr$score
    s[!is.finite(s)] <- 0
    cum <- c(0, cumsum(s * (e - a)))            # integral up to each interval's end
    integral <- function(x) {
      k <- findInterval(x, a)                   # last interval starting at or before x
      inside <- k > 0
      v <- numeric(length(x))
      kk <- k[inside]
      v[inside] <- cum[kk] + s[kk] * (pmin(x[inside], e[kk]) - a[kk])
      v
    }
    st <- starts[rows, , drop = FALSE]; en <- ends[rows, , drop = FALSE]
    out[rows, ] <- (integral(en) - integral(st)) / (en - st)
  }
  out[minus, ] <- out[minus, ncol(out):1, drop = FALSE]
  rownames(out) <- b$name
  out
}

#' Bytes of memory this report may spend on tornado matrices at once.
#'
#' Setting `tornado_memory_gb` wins. Otherwise half of what the process may
#' use: the memory limit of its cgroup (a Slurm job, a container) where there
#' is one, else the machine's available memory. The other half is the rest of
#' the report's.
tornado_memory_budget <- function(settings) {
  gb <- suppressWarnings(as.numeric(settings$tornado_memory_gb %||% NA))
  if (length(gb) == 1 && is.finite(gb) && gb > 0) return(gb * 1024^3)
  limit <- tryCatch({
    # Walk up from this process's cgroup: Slurm sets the limit on the job,
    # not on the task the process sits in.
    path <- sub("^0::", "", grep("^0::", readLines("/proc/self/cgroup", warn = FALSE), value = TRUE)[1])
    found <- NA_real_
    while (is.na(found) && nzchar(path) && path != "/") {
      f <- file.path("/sys/fs/cgroup", path, "memory.max")
      if (file.exists(f)) {
        v <- readLines(f, warn = FALSE)[1]
        if (!identical(v, "max")) found <- as.numeric(v)
      }
      path <- dirname(path)
    }
    found
  }, error = function(e) NA_real_, warning = function(w) NA_real_)
  if (is.na(limit)) {
    limit <- tryCatch({
      if (identical(Sys.info()[["sysname"]], "Darwin")) {
        as.numeric(system("sysctl -n hw.memsize", intern = TRUE))
      } else {
        info <- readLines("/proc/meminfo")
        as.numeric(sub("\\D*(\\d+).*", "\\1", grep("^MemAvailable", info, value = TRUE))) * 1024
      }
    }, error = function(e) 8 * 1024^3, warning = function(w) 8 * 1024^3)
  }
  limit / 2
}

#' Run `fun` (a function's name) on each element of `args` (a list of
#' argument lists) in separate R worker processes.
#'
#' Fresh processes rather than forks of the report: a forked worker shares the
#' report's whole heap, and every garbage collection in it walks that heap and
#' copies its pages, so forked workers slow down as the report grows.
#'
#' At most `cores` workers, and fewer when the biggest job's `cost` (bytes)
#' times the number of workers would exceed `budget`. Jobs go out biggest
#' first. The workers get every function of the report's code (`R/`), nothing
#' else. Errors come back as NULL with a message, so one failed matrix leaves
#' the rest of the figure standing. Without workers (one core, or a machine
#' that refuses the local sockets) the jobs run here, one after another.
worker_lapply <- function(fun, args, cost, budget, cores) {
  if (!length(args)) return(list())
  n <- min(cores, length(args), max(1, floor(budget / max(cost))))
  order <- order(-cost)
  cl <- if (n > 1) tryCatch(parallel::makePSOCKcluster(n), error = function(e) {
    message("tornado: no worker processes (", conditionMessage(e), "); running in this one")
    NULL
  })
  res <- if (is.null(cl)) {
    lapply(args[order], run_job, job = fun)
  } else {
    on.exit(parallel::stopCluster(cl))
    parallel::clusterCall(cl, install_functions, report_functions())
    parallel::clusterApplyLB(cl, args[order], run_job, job = fun)
  }
  out <- vector("list", length(args))
  out[order] <- lapply(res, function(r) {
    if (!is.null(r$error)) message("tornado: ", r$error)
    r$value
  })
  out
}

#' One job in a worker: the result, or the error's message.
run_job <- function(args, job) {
  tryCatch(list(value = do.call(job, args)),
           error = function(e) list(value = NULL, error = conditionMessage(e)))
}

#' The report code's functions, without the environments they were called
#' from (which would carry the report's data to every worker).
report_functions <- function() {
  env <- globalenv()
  names <- ls(env, all.names = TRUE)
  funs <- mget(names, envir = env)
  funs[vapply(funs, function(f) is.function(f) && identical(environment(f), env), logical(1))]
}

install_functions <- function(funs) {
  list2env(funs, envir = globalenv())
  invisible(NULL)
}

#' A matrix (cached) and its rows: what tornado_data needs of it.
tornado_matrix_rows <- function(settings, run, bigwig, regions, set) {
  out <- tornado_matrix(settings, run, bigwig, regions, set)
  c(out, readRDS(out[["rows"]]))
}

#' The 99th percentile (R's default, type 7) of the values of several
#' matrices together, without putting them all in one vector.
#'
#' The order statistics it needs lie among the top `r` values of the union,
#' and each of those is among the top `r` of its own matrix -- so each matrix
#' contributes only its own top `r`, found by a partial sort.
quantile_union <- function(ms, p = 0.99) {
  n <- sum(vapply(ms, length, numeric(1)))
  if (!n) return(NA_real_)
  index <- 1 + (n - 1) * p
  lo <- floor(index * (1 + 4 * .Machine$double.eps))
  hi <- ceiling(index)
  r <- n - lo + 1                       # rank from the top of the lower statistic
  tops <- unlist(lapply(ms, function(m) {
    v <- as.vector(m); k <- min(length(v), r)
    if (k == length(v)) v else sort.int(v, partial = length(v) - k + 1)[(length(v) - k + 1):length(v)]
  }))
  tops <- sort(tops, decreasing = TRUE)
  x_lo <- tops[r]
  x_hi <- tops[n - hi + 1]
  if (index > lo && x_hi != x_lo) {
    h <- index - lo
    (1 - h) * x_lo + h * x_hi
  } else x_lo
}

#' Everything the figures need from one region set for one epitope's tracks.
#'
#' `profiles`: per track, the column summary the summary panels draw. `heat`:
#' the heatmap panels, already scaled, sorted and block-averaged to display
#' size. Only one region set's matrices for one epitope are in memory at once.
tornado_reduce <- function(paths, rows, is_sample, stat) {
  per_track <- lapply(paths, function(p) {
    m <- readRDS(p)
    m[rows, , drop = FALSE]
  })
  profiles <- lapply(per_track, summarise_columns, stat = stat)
  q99 <- function(ms) max(quantile_union(ms, 0.99), 1e-9)
  sample_cap <- if (any(is_sample)) q99(per_track[is_sample]) else NA
  caps <- ifelse(is_sample, sample_cap, vapply(per_track, function(m) q99(list(m)), numeric(1)))
  sorter <- if (any(is_sample)) which(is_sample) else seq_along(per_track)
  score <- Reduce(`+`, lapply(sorter, function(j) rowMeans(pmin(per_track[[j]] / caps[j], 1))))
  ord <- order(-score)
  scaled <- lapply(seq_along(per_track), function(j)
    block_mean(pmin(per_track[[j]][ord, , drop = FALSE] / caps[j], 1)))
  list(profiles = profiles, heat = list(scaled = scaled, n_col = ncol(per_track[[1]])))
}

#' Every track over every region set, reduced to what the figures draw.
#'
#' Two steps, each over worker processes within a memory budget
#' (`tornado_memory_budget`, `worker_lapply`): a matrix of 100k regions over a
#' 1 Mb window at 1 kb bins is 800 MB, and holding every track's matrices at
#' once is what made a report need 160 GB.
#'
#' 1. One job per track and region set computes the matrix (cached), and
#'    returns only which regions it holds and which carry signal.
#' 2. One job per region set and epitope reads that epitope's matrices,
#'    on the rows every track of the set shares, and returns the summary
#'    profiles and the display-sized heatmaps (`tornado_reduce`).
#'
#' @return a list with `values` (per set, NULL where a set produced nothing,
#'   else `profiles` per track and `heat` per epitope), `tracks`, `sets` and
#'   the summary `stat` the profiles were computed with.
tornado_data <- function(settings, run, tracks, sets, keep_chroms) {
  stat <- settings$tornado_summary %||% "tmean5"
  regions <- lapply(seq_len(nrow(sets)), function(i)
    tornado_regions(settings, sets$label[i], sets$bed[i], keep_chroms,
                    min_width = if (sets$anchor[i] == "scale") sets$bin[i] else 1))
  n_regions <- vapply(regions, function(r) length(readLines(r[["bare"]], warn = FALSE)), numeric(1))
  n_cols <- (2 * sets$flank + sets$body) / sets$bin
  budget <- tornado_memory_budget(settings)
  cores <- max(1L, as.integer(settings$threads %||% 4))

  jobs <- expand.grid(track = seq_len(nrow(tracks)), set = seq_len(nrow(sets)))
  bytes <- n_regions[jobs$set] * n_cols[jobs$set] * 8
  # Only what container_exec reads of the run travels to the workers.
  slim_run <- list(params = run$params)
  matrices <- worker_lapply("tornado_matrix_rows", lapply(seq_len(nrow(jobs)), function(k) {
    list(settings = settings, run = slim_run, bigwig = tracks$path[jobs$track[k]],
         regions = regions[[jobs$set[k]]], set = sets[jobs$set[k], ])
  }), cost = 8 * bytes, budget = budget, cores = cores)

  # Rows per set: in every track (deepTools drops regions on contigs a bigWig
  # lacks), and with signal in at least one (deepTools' --skipZeros).
  epitopes <- sort(unique(tracks$epitope))
  groups <- list()
  rows_of <- vector("list", nrow(sets))
  for (i in seq_len(nrow(sets))) {
    per_track <- matrices[jobs$set == i]
    if (any(vapply(per_track, is.null, logical(1)))) next
    rows <- Reduce(intersect, lapply(per_track, `[[`, "present"))
    rows <- rows[rows %in% unique(unlist(lapply(per_track, `[[`, "signal")))]
    if (!length(rows)) next
    rows_of[[i]] <- paste0(sets$label[i], ":", rows)
    for (e in epitopes) {
      keep <- which(tracks$epitope == e)
      groups[[length(groups) + 1]] <- list(set = i, epitope = e, keep = keep,
                                           paths = vapply(per_track[keep], `[[`, "", "rds"))
    }
  }
  cost <- vapply(groups, function(g) length(rows_of[[g$set]]) * n_cols[g$set] * 8 *
                   (length(g$keep) + 3), numeric(1))
  # The reduced figures data are cached per group (its matrices, rows, which
  # are samples and the summary): a re-render, or one after a region set was
  # added, reads only the groups it has not seen.
  group_args <- lapply(groups, function(g)
    list(paths = g$paths, rows = rows_of[[g$set]], is_sample = tracks$kind[g$keep] == "sample",
         stat = stat))
  group_cache <- vapply(group_args, function(a) file.path(
    report_cache_dir(settings, "sections", "tornado-reduce"),
    paste0(cache_key(a$paths, a$rows, a$is_sample, a$stat), ".rds")), "")
  todo <- which(!file.exists(group_cache))
  reduced <- vector("list", length(groups))
  if (length(todo)) {
    reduced[todo] <- worker_lapply("tornado_reduce", group_args[todo],
                                   cost = cost[todo], budget = budget, cores = cores)
    for (k in todo) if (!is.null(reduced[[k]])) {
      saveRDS(reduced[[k]], paste0(group_cache[k], ".tmp"))
      file.rename(paste0(group_cache[k], ".tmp"), group_cache[k])
    }
  }
  for (k in setdiff(seq_along(groups), todo)) reduced[[k]] <- readRDS(group_cache[k])

  values <- lapply(seq_len(nrow(sets)), function(i) {
    mine <- which(vapply(groups, `[[`, 0, "set") == i)
    if (!length(mine) || any(vapply(reduced[mine], is.null, logical(1)))) return(NULL)
    profiles <- vector("list", nrow(tracks))
    heat <- list()
    for (g in mine) {
      profiles[groups[[g]]$keep] <- reduced[[g]]$profiles
      heat[[groups[[g]]$epitope]] <- reduced[[g]]$heat
    }
    list(profiles = profiles, heat = heat)
  })
  names(values) <- sets$label
  list(values = values, tracks = tracks, sets = sets, stat = stat)
}

#' The tornado data of one view as lazy_data(), made only when a figure has
#' to be drawn.
#'
#' The key is made from what the data are made of -- the split BAMs' and the
#' reference bigWigs' content, the region sets' BEDs and geometry, the contigs
#' kept and the settings that change the numbers -- without building
#' anything. A re-render whose tornado figures are all in report_cache/figures
#' therefore neither reads nor rebuilds the tornado data, also after
#' report_cache/tornado/ was removed (keep_intermediates false); a figure that
#' must be drawn makes them, rebuilding what is missing from the split BAMs.
#' What the section needs before drawing, which region sets produced a matrix
#' (`produced`), is kept per key in report_cache/sections/tornado-view/.
#'
#' @param tracks tornado_tracks(build = FALSE), plus reference rows (`path`
#'   their bigWig, `bam` NA).
tornado_view <- function(settings, run, genome, tracks, sets, keep_chroms) {
  sample <- tracks$kind == "sample"
  inputs <- ifelse(sample, tracks$bam, tracks$path)
  key <- cache_key(c(inputs, sets$bed), "tornado-view",
                   as.list(tracks[, c("label", "sample", "epitope", "kind")]), as.list(sets),
                   settings$tornado_bin_size, settings$tornado_max_regions,
                   settings$tornado_summary %||% "tmean5", paste(keep_chroms, collapse = ","))
  make <- function() {
    t <- tracks
    t$path[sample] <- vapply(t$bam[sample], function(p) tornado_bigwig(settings, run, genome, p), "")
    tornado_data(settings, run, t[, c("label", "sample", "epitope", "path", "kind")], sets,
                 keep_chroms)
  }
  data <- lazy_data(key, make)
  meta_file <- file.path(report_cache_dir(settings, "sections", "tornado-view"),
                         paste0(key, ".rds"))
  meta <- if (file.exists(meta_file)) tryCatch(readRDS(meta_file), error = function(e) NULL)
  if (is.null(meta)) {
    meta <- list(produced = !vapply(force_data(data)$values, is.null, logical(1)))
    tmp <- paste0(meta_file, ".tmp", Sys.getpid())
    saveRDS(meta, tmp)
    file.rename(tmp, meta_file)
  }
  data$produced <- meta$produced
  data
}

# ------------------------------------------------------------------ axes ----

#' Column positions and labels for one region set's matrix of `n_col` columns.
tornado_axis <- function(set, n_col) {
  flank_bins <- set$flank / set$bin
  flank <- sub(" ", "", format_bp(set$flank))
  if (set$anchor == "scale") {
    body_end <- flank_bins + set$body / set$bin
    list(breaks = c(0.5, flank_bins + 0.5, body_end + 0.5, n_col + 0.5),
         labels = c(paste0("-", flank), "[", "]", paste0("+", flank)),
         marks = c(flank_bins + 0.5, body_end + 0.5))
  } else {
    list(breaks = c(0.5, flank_bins + 0.5, n_col + 0.5),
         labels = c(paste0("-", flank), "|", paste0("+", flank)),
         marks = flank_bins + 0.5)
  }
}

#' Column summary: the sum, the mean, the median, a percentile written `pNN`,
#' or a trimmed mean written `tmeanNN` -- the mean of each bin once its top NN%
#' of regions are dropped, so a few outlier regions cannot carry the profile.
summarise_columns <- function(m, stat = "tmean5") {
  if (identical(stat, "sum")) return(colSums(m))
  if (identical(stat, "mean")) return(colMeans(m))
  if (identical(stat, "median")) return(apply(m, 2, stats::median))
  number <- function(prefix) as.numeric(sub(prefix, "", stat)) / 100
  if (grepl("^p[0-9]+(\\.[0-9]+)?$", stat)) {
    return(apply(m, 2, stats::quantile, probs = number("^p"), names = FALSE))
  }
  if (grepl("^tmean[0-9]+(\\.[0-9]+)?$", stat)) {
    keep <- max(1L, nrow(m) - floor(nrow(m) * number("^tmean")))
    return(apply(m, 2, function(x) mean(sort(x)[seq_len(keep)])))
  }
  stop("tornado_summary must be sum, mean, median, pNN (e.g. p90) or tmeanNN (e.g. tmean5), not ", stat)
}

summary_label <- function(stat) {
  if (grepl("^tmean", stat)) return(paste0("mean after dropping the top ", sub("^tmean", "", stat), "% of regions"))
  if (grepl("^p", stat)) paste0(sub("^p", "", stat), "th percentile") else stat
}

#' Break a long panel label onto two lines, so a row title fits beside a
#' square panel without running into its axis labels.
wrap_label <- function(x, width = 16) {
  vapply(x, function(l) paste(strwrap(l, width = width), collapse = "\n"), "")
}

#' A square panel: the shared shape of every tornado panel.
#'
#' Axis labels stay horizontal. The outer two are aligned inwards -- the first
#' to its left edge, the last to its right -- so a flank label does not reach
#' into the neighbouring panel's.
tornado_panel_theme <- function(show_x = TRUE, n_breaks = 3) {
  hjust <- c(0, rep(0.5, max(0, n_breaks - 2)), 1)
  mabid_theme() +
    ggplot2::theme(
      aspect.ratio = 1, panel.grid = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(size = theme_spec()$base_size, hjust = 0.5),
      axis.text.x = if (show_x) suppressWarnings(ggplot2::element_text(angle = 0, hjust = hjust))
                    else ggplot2::element_blank())
}

# ----------------------------------------------------------------- grids ----

#' Arrange square panels into a grid.
#'
#' `panels` is a matrix-like list indexed [set, column]; `rows = "regions"`
#' puts region sets in rows (the default), `"epitopes"` transposes the grid.
#' Axis text goes on every panel whose neighbour below has a different x
#' geometry -- every row when region sets are rows, the bottom row otherwise.
#'
#' `slots` pads the non-region dimension with empty panels up to that many, so
#' every figure of one view has the same grid and its panels the same size,
#' however few tracks an epitope has.
tornado_grid <- function(build, sets, columns, rows = "regions", slots = length(columns),
                         panel = TORNADO_PANEL_IN) {
  by_region <- identical(rows, "regions")
  n_r <- if (by_region) nrow(sets) else length(columns)
  n_c <- if (by_region) length(columns) else nrow(sets)
  grid_r <- if (by_region) n_r else max(n_r, slots)
  grid_c <- if (by_region) max(n_c, slots) else n_c
  panels <- rep(list(patchwork::plot_spacer()), grid_r * grid_c)
  for (r in seq_len(n_r)) for (c in seq_len(n_c)) {
    s <- if (by_region) r else c
    k <- if (by_region) c else r
    panels[[(r - 1) * grid_c + c]] <- build(
      s, k, first_row = r == 1, first_col = c == 1,
      show_x = by_region || r == n_r, row_is_set = by_region)
  }
  # Panels in inches, not shares of the figure: a share is what is left after
  # the axis labels, which differ from one view to the next, and the panels
  # would then shift when switching tabs.
  patchwork::wrap_plots(panels, ncol = grid_c, byrow = TRUE, guides = "collect",
                        widths = grid::unit(rep(panel, grid_c), "in"),
                        heights = grid::unit(rep(panel, grid_r), "in"))
}

#' Title and caption anchored to the figure, left-aligned. With the panels
#' fixed in inches the grid can be narrower than the figure, and a caption
#' aligned to the grid would run off its left edge.
tornado_annotation_theme <- function() {
  ggplot2::theme(plot.title.position = "plot", plot.caption.position = "plot",
                 plot.caption = ggplot2::element_text(hjust = 0))
}

#' Characters per caption line for a grid: about 24 per column of
#' `tornado_size`, so the caption is as wide as the figure and no wider.
tornado_caption_chars <- function(sets, columns, rows, slots) {
  n <- if (identical(rows, "regions")) max(length(columns), slots %||% 0) else nrow(sets)
  max(40, min(110, floor(24 * n)))
}

#' Side of a square tornado panel, in inches.
TORNADO_PANEL_IN <- 1.2

#' Y-axis labels of one width whatever the range: a fixed number of decimals
#' for the range, padded with figure spaces (the width of a digit) to six
#' characters, and a punctuation space where an integer has no decimal point.
#' With the panels fixed in inches, this keeps them in place between tabs.
tornado_y_labels <- function(x) {
  ok <- is.finite(x)
  if (!any(ok)) return(rep("", length(x)))
  digits <- max(0, min(3, 1 - floor(log10(max(abs(x[ok]), 1e-9)))))
  l <- formatC(x, format = "f", digits = digits)
  if (digits == 0) l <- paste0(l, "\u2008")
  out <- paste0(strrep("\u2007", pmax(0, 6 - nchar(l))), l)
  out[!ok] <- ""
  out
}

# --------------------------------------------------------------- summary ----

#' Summary profiles: one square panel per region set and epitope, one line
#' per sample.
#'
#' Sample tracks are CPM. Every panel of one region set shares its y axis, so
#' epitopes are read against each other on the same scale. A reference track
#' is published under its own normalisation, so it is drawn rescaled onto the
#' samples' range in its panel (dashed): its shape is comparable, its height
#' is not.
plot_tornado_summary <- function(data, stat = "tmean5", rows = "regions", title = NULL,
                                 slots = NULL) {
  data <- force_data(data)
  sets <- data$sets[!vapply(data$values, is.null, logical(1)), , drop = FALSE]
  epitopes <- sort(unique(data$tracks$epitope))
  if (!nrow(sets) || !length(epitopes)) return(NULL)
  samples <- sort_samples(data$tracks$label[data$tracks$kind == "sample"])
  has_ref <- any(data$tracks$kind == "reference")
  colours <- sample_palette(samples)
  if (has_ref) colours <- c(colours, `reference (rescaled)` = "grey35")

  if (!identical(stat, data$stat %||% stat)) {
    stop("tornado profiles were summarised as ", data$stat, ", not ", stat)
  }
  profile <- function(s, e) {
    per_track <- data$values[[sets$label[s]]]$profiles
    keep <- which(data$tracks$epitope == epitopes[e])
    d <- do.call(rbind, lapply(keep, function(j) {
      y <- per_track[[j]]
      data.frame(x = seq_along(y), y = y, track = data$tracks$label[j],
                 kind = data$tracks$kind[j])
    }))
    sam <- d$kind == "sample"; ref <- d$kind == "reference"
    if (any(ref) && any(sam)) {
      lo <- min(d$y[sam]); hi <- max(d$y[sam]); rr <- range(d$y[ref])
      d$y[ref] <- if (diff(rr) > 0) lo + (d$y[ref] - rr[1]) / diff(rr) * (hi - lo) else lo
      d$track[ref] <- "reference (rescaled)"
    }
    d
  }
  profiles <- lapply(seq_len(nrow(sets)), function(s) lapply(seq_along(epitopes), function(e) profile(s, e)))
  # Every track in every panel's legend. A panel's legend lists only
  # the tracks it holds, and patchwork merges legends only when they are
  # identical -- with samples that do not share epitopes (a bulk experiment
  # with a different panel per sample) every panel's legend would differ.
  all_tracks <- unique(do.call(rbind, lapply(unlist(profiles, recursive = FALSE),
                                             function(p) p[, c("track", "kind")])))
  ylim <- lapply(profiles, function(p) range(unlist(lapply(p, `[[`, "y"))))

  build <- function(s, e, first_row, first_col, show_x, row_is_set) {
    d <- profiles[[s]][[e]]
    axis <- tornado_axis(sets[s, ], max(d$x))
    row_label <- wrap_label(if (row_is_set) sets$label[s] else epitopes[e])
    col_label <- if (row_is_set) epitopes[e] else sets$label[s]
    epi_colour <- epitope_colours(epitopes[e])[[1]]
    ggplot2::ggplot(d, ggplot2::aes(.data$x, .data$y, colour = .data$track,
                                    linetype = .data$kind)) +
      ggplot2::geom_vline(xintercept = axis$marks, linetype = 3, linewidth = 0.25,
                          colour = "grey40") +
      ggplot2::geom_line(linewidth = 0.4, show.legend = FALSE) +
      # The legend's only source: a zero-length line per track, drawn nowhere.
      ggplot2::geom_line(data = transform(all_tracks[rep(seq_len(nrow(all_tracks)), 2), ],
                                          x = d$x[1], y = d$y[1]),
                         linewidth = 0.4, lineend = "butt") +
      ggplot2::scale_colour_manual(values = colours, limits = names(colours), name = NULL,
                                   labels = sample_label, drop = FALSE) +
      ggplot2::scale_linetype_manual(values = c(sample = 1, reference = 2), guide = "none") +
      ggplot2::scale_x_continuous(breaks = axis$breaks, labels = axis$labels,
                                  limits = range(axis$breaks), expand = c(0, 0)) +
      ggplot2::scale_y_continuous(limits = ylim[[s]], labels = tornado_y_labels) +
      ggplot2::labs(x = NULL, y = if (first_col) row_label else NULL,
                    title = if (first_row) col_label else NULL) +
      tornado_panel_theme(show_x = show_x, n_breaks = length(axis$breaks)) +
      ggplot2::theme(
        plot.title = ggplot2::element_text(
          size = theme_spec()$base_size, hjust = 0.5, face = if (row_is_set) "bold" else "plain",
          colour = if (row_is_set) epi_colour else "black"),
        axis.title.y = ggplot2::element_text(
          face = if (row_is_set) "plain" else "bold",
          colour = if (row_is_set) "black" else epi_colour))
  }
  caption_chars <- tornado_caption_chars(sets, epitopes, rows, slots)
  tornado_grid(build, sets, epitopes, rows, slots %||% length(epitopes)) +
    patchwork::plot_annotation(
      title = title, theme = tornado_annotation_theme(),
      caption = wrap_text(width = caption_chars, paste0(
        "CPM per bin, summarised over each region set as the ", summary_label(stat),
        "; one y axis per region set. Regions on the minus strand are read right to left; scaled sets ",
        "use only regions at least one bin long.",
        if (has_ref)
          " Reference tracks (dashed) are rescaled onto the samples' range: compare shapes, not heights."
        else ""))) &
    ggplot2::theme(legend.position = "bottom")
}

# -------------------------------------------------------------- heatmaps ----

#' Downsample a matrix to at most `max_rows` x `max_cols` by block averaging.
#'
#' Display only: a heatmap is drawn at a few hundred pixels per side, and
#' averaging neighbouring rows of an already sorted matrix keeps its gradient.
block_mean <- function(m, max_rows = 500, max_cols = 150) {
  group <- function(n, max) if (n <= max) seq_len(n) else ceiling(seq_len(n) * max / n)
  r <- group(nrow(m), max_rows)
  cc <- group(ncol(m), max_cols)
  out <- rowsum(m, r, reorder = TRUE) / as.vector(table(r))
  t(rowsum(t(out), cc, reorder = TRUE) / as.vector(table(cc)))
}

#' Heatmaps for one epitope: one square panel per region set and track.
#'
#' Within a region set every track shares one row order, sorted by the mean
#' over the epitope's sample tracks. The sample tracks of one region set share
#' a colour scale (to their common 99th percentile), so samples are compared on
#' one scale as in the summary; a reference track keeps its own, since it is
#' published under another normalisation.
plot_tornado_heatmaps <- function(data, epitope, rows = "regions", title = NULL,
                                  slots = NULL) {
  data <- force_data(data)
  tracks <- data$tracks
  keep <- which(tracks$epitope == epitope)
  sets <- data$sets[!vapply(data$values, is.null, logical(1)), , drop = FALSE]
  if (!length(keep) || !nrow(sets)) return(NULL)
  colour <- epitope_colours(epitope)[[1]]
  is_sample <- tracks$kind[keep] == "sample"
  labels <- ifelse(is_sample, sample_label(tracks$label[keep]), paste0("reference ", epitope))

  # Scaled, sorted and block-averaged in tornado_data (tornado_reduce).
  prepared <- lapply(seq_len(nrow(sets)), function(s) data$values[[sets$label[s]]]$heat[[epitope]])

  build <- function(s, k, first_row, first_col, show_x, row_is_set) {
    m <- prepared[[s]]$scaled[[k]]
    axis <- tornado_axis(sets[s, ], prepared[[s]]$n_col)
    f <- ncol(m) / prepared[[s]]$n_col  # matrix columns -> displayed columns
    d <- data.frame(x = rep(seq_len(ncol(m)), each = nrow(m)),
                    y = rep(rev(seq_len(nrow(m))), times = ncol(m)), v = as.vector(m))
    row_label <- wrap_label(if (row_is_set) sets$label[s] else labels[k])
    # Two lines always: the heatmaps are tabs per epitope, and a tab whose
    # columns include "reference H3K27ac" (two lines) would otherwise sit
    # lower than one whose columns are all short sample names.
    col_label <- pad_caption(wrap_label(if (row_is_set) labels[k] else sets$label[s]), 2)
    ggplot2::ggplot(d, ggplot2::aes(.data$x, .data$y, fill = .data$v)) +
      ggplot2::geom_raster() +
      ggplot2::geom_vline(xintercept = axis$marks * f + 0.5 * (1 - f), linetype = 3,
                          linewidth = 0.25, colour = "grey30") +
      ggplot2::scale_fill_gradient(low = "white", high = colour, limits = c(0, 1),
                                   breaks = c(0, 0.5, 1), name = "signal / 99th percentile") +
      ggplot2::scale_x_continuous(breaks = axis$breaks * f + 0.5 * (1 - f),
                                  labels = axis$labels, expand = c(0, 0)) +
      ggplot2::scale_y_continuous(expand = c(0, 0)) +
      ggplot2::labs(x = NULL, y = if (first_col) row_label else NULL,
                    title = if (first_row) col_label else NULL) +
      tornado_panel_theme(show_x = show_x, n_breaks = length(axis$breaks)) +
      ggplot2::theme(axis.text.y = ggplot2::element_blank(),
                     axis.ticks.y = ggplot2::element_blank())
  }
  caption_chars <- tornado_caption_chars(sets, labels, rows, slots)
  tornado_grid(build, sets, labels, rows, slots %||% length(labels)) +
    patchwork::plot_annotation(
      title = title, theme = tornado_annotation_theme(),
      caption = wrap_text(width = caption_chars, paste0(
        "One row per region (block-averaged for display), sorted by mean signal over the ",
        "sample tracks. Sample tracks share one colour scale per region set, up to their ",
        "common 99th percentile; a reference track is scaled to its own. Regions on the ",
        "minus strand are read right to left; scaled sets use only regions at least one ",
        "bin long."))) &
    ggplot2::theme(legend.position = "bottom")
}

#' Figure size, in inches, for a grid of square panels of about `panel` inches.
#' Each slot holds a `TORNADO_PANEL_IN` panel plus its axis labels and gaps;
#' too little and a wide grid overflows the figure, cutting off the title.
tornado_size <- function(n_rows, n_cols, panel = 1.9) {
  c(width = 1.6 + n_cols * panel, height = 1.9 + n_rows * panel)
}

#' Figure size for the summary profiles, fitted to their own grid.
#'
#' The heatmaps hold a column per track; the summary only one per epitope (or
#' region set). Sized to the heatmaps' grid, the summary filled about two
#' thirds of the figure and sat in the middle of a wide margin, drawn small.
#' Each slot here is a `TORNADO_PANEL_IN` panel with its y-axis labels and
#' gap; the constants hold the row labels, title, legend and caption.
tornado_summary_size <- function(n_rows, n_cols) {
  c(width = 1.2 + n_cols * 1.7, height = 2.2 + n_rows * 1.55)
}
