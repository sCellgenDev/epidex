# Readers for everything the pipeline publishes.
#
# The reports never glob for files themselves: they call mabid_run() once and
# then ask that object for what they need. One place knows the output layout,
# so a pipeline rename is a single edit here rather than a search across three
# notebooks.

TAG_SEP <- "|"   # the pipeline's barcode field separator

# ------------------------------------------------------------- discovery ----

#' Index a pipeline results directory.
#'
#' @param run_dir a directory containing `outs/` and `statistics/`.
#' @return a `mabid_run` object: the experiments, genomes and modalities found,
#'   the resolved run parameters when the pipeline wrote them, and the paths.
mabid_run <- function(run_dir) {
  run_dir <- normalizePath(run_dir, mustWork = TRUE)
  outs <- file.path(run_dir, "outs")
  stats_dir <- file.path(run_dir, "statistics")
  if (!dir.exists(outs)) stop("no outs/ directory under ", run_dir)

  # Every directory in outs/ is a reference.
  genomes <- sort(basename(list.dirs(outs, recursive = FALSE)))

  # Every library writes statistics/<library>__<modality>__<genome>.tagstats.yaml,
  # whether or not its tagged BAM was published (make_tagged_bam is opt-in), so
  # the inventory is read from those names. A library is one FASTQ pair. A
  # single-cell experiment is one library named after the experiment; a bulk
  # experiment has one library per sample, named <experiment>__<sample>, and
  # its report covers all of them. The library may itself hold `__`, so the
  # modality and genome are taken from the right.
  stats <- list.files(stats_dir, pattern = "\\.tagstats\\.yaml$", full.names = TRUE)
  fields <- strsplit(sub("\\.tagstats\\.yaml$", "", basename(stats)), "__", fixed = TRUE)
  fields <- fields[lengths(fields) >= 3]
  library <- vapply(fields, function(f) paste(utils::head(f, -2), collapse = "__"), "")
  bam_info <- data.frame(
    genome     = vapply(fields, function(f) f[length(f)], ""),
    library    = library,
    experiment = sub("__.*$", "", library),
    sample     = ifelse(grepl("__", library, fixed = TRUE),
                        sub("^.*?__", "", library, perl = TRUE), NA_character_),
    modality   = vapply(fields, function(f) f[length(f) - 1], ""),
    stringsAsFactors = FALSE
  )
  # The tagged BAM, when the run published it; NA otherwise.
  bam_info$path <- file.path(outs, bam_info$genome, "bam",
                             paste0(bam_info$library, ".", bam_info$modality, ".tagged.bam"))
  bam_info$path[!file.exists(bam_info$path)] <- NA_character_
  bam_info <- bam_info[bam_info$genome %in% genomes, , drop = FALSE]
  # A reference without statistics is a run that stopped before its libraries
  # were tagged: say so, and report on the others.
  empty <- setdiff(genomes, bam_info$genome)
  if (length(empty)) {
    warning("no tagging statistics for outs/", paste(empty, collapse = ", outs/"),
            " (did the run stop early?); left out of the report", call. = FALSE)
    genomes <- setdiff(genomes, empty)
  }
  libraries <- unique(bam_info[, c("library", "experiment", "sample")])
  libraries$label <- ifelse(is.na(libraries$sample), libraries$library, libraries$sample)
  rownames(libraries) <- NULL

  structure(list(
    run_dir     = run_dir,
    outs        = outs,
    statistics  = stats_dir,
    genomes     = genomes,
    experiments = sort(unique(bam_info$experiment)),
    libraries   = libraries[order(libraries$experiment, libraries$label), ],
    modalities  = sort(unique(bam_info$modality)),
    bams        = bam_info,
    params      = read_params(run_dir),
    cb_experiment = read_combined_from(run_dir)
  ), class = "mabid_run")
}

#' The experiment each sample's barcodes carry, for a combined run.
#'
#' A results directory assembled from several runs (combine_runs.py) renames
#' the files to one experiment, but the `CB` tags inside the BAMs and fragment
#' files still start with each source run's own experiment. It records that as
#' `pipeline_info/combined_from.tsv` (sample, experiment); NULL for a normal run.
#' When the runs shared sample names, combine_runs.py renamed them and adds a
#' `source_sample` column; the value is then `<experiment>|<source sample>`,
#' which cell_key_to_cb() puts in place of the renamed sample.
read_combined_from <- function(run_dir) {
  path <- file.path(run_dir, "pipeline_info", "combined_from.tsv")
  if (!file.exists(path)) return(NULL)
  d <- utils::read.delim(path, colClasses = "character")
  value <- if ("source_sample" %in% names(d)) paste(d$experiment, d$source_sample, sep = TAG_SEP)
           else d$experiment
  stats::setNames(value, d$sample)
}

print.mabid_run <- function(x, ...) {
  cat("<mabid_run>", x$run_dir, "\n")
  cat("  experiments:", paste(x$experiments, collapse = ", "), "\n")
  cat("  genomes    :", paste(x$genomes, collapse = ", "), "\n")
  cat("  modalities :", paste(x$modalities, collapse = ", "), "\n")
  cat("  params     :", if (is.null(x$params)) "not published" else "loaded", "\n")
  invisible(x)
}

#' Resolved run parameters, when the pipeline wrote them.
#'
#' Not published by the current pipeline (see the gap list in the README); the
#' reports fall back to their own settings block when this returns NULL, so a
#' later pipeline version that does write it needs no notebook change.
read_params <- function(run_dir) {
  for (candidate in c("pipeline_info/params.json", "pipeline_info/params.yml",
                      "pipeline_info/params.yaml")) {
    path <- file.path(run_dir, candidate)
    if (file.exists(path)) {
      return(if (grepl("json$", path)) jsonlite::read_json(path, simplifyVector = TRUE)
             else yaml::read_yaml(path))
    }
  }
  NULL
}

#' Is this run single-cell?
#'
#' Decided by the barcode shape rather than by a setting: a bulk library has
#' only a Round 3 tag in the cell slot (`308`), single-cell has all three
#' rounds. Only a round that resolved counts, so a placeholder (`1..`) is
#' not a round.
is_single_cell <- function(run, experiment = run$experiments[1]) {
  rs <- run_files(run, "readstats", experiment = experiment)
  if (!length(rs)) return(FALSE)
  first <- data.table::fread(rs[1], nrows = 200, showProgress = FALSE,
                             colClasses = list(character = "barcode"))
  if (!nrow(first)) return(FALSE)
  # A run of before 0.3.0 stops here, before anything is drawn.
  check_barcode_format(first$barcode, basename(rs[1]))
  tok <- barcode_tokens(first$barcode)
  any(tok$round %in% 1:2 & !tok$missing)
}

#' Does this run have a transcriptome library?
has_cdna <- function(run) "cDNA" %in% run$modalities

# ----------------------------------------------------------- file lookup ----

#' Resolve a family of pipeline files.
#'
#' `kind` names a family rather than a filename, so the reports do not repeat
#' glob patterns. Filters are applied when supplied and ignored when not.
run_files <- function(run, kind, experiment = NULL, genome = NULL, modality = NULL,
                      assay = NULL) {
  s <- run$statistics
  o <- run$outs
  spec <- switch(kind,
    tagstats        = list(dir = s,                          pat = "\\.tagstats\\.yaml$"),
    readstats       = list(dir = s,                          pat = "\\.readstats\\.csv$"),
    split_epitope   = list(dir = file.path(s, "split_by_epitope"), pat = "\\.split_by_epitope\\.csv$"),
    read_fate       = list(dir = file.path(s, "read_fate"),        pat = "\\.read_fate\\.csv$"),
    demux           = list(dir = file.path(s, "demultiplexing"),   pat = "\\.demux\\.stats\\.yaml$"),
    library_depth   = list(dir = file.path(s, "library_depth"),    pat = "\\.library_depth\\.yaml$"),
    fragment_len    = list(dir = file.path(s, "fragment_lengths"), pat = "\\.fragment_lengths\\.yaml$"),
    genome_split    = list(dir = file.path(s, "genome_split"),     pat = "\\.genome_split\\.yaml$"),
    adapters        = list(dir = file.path(s, "adapters"),         pat = "\\.adapters\\.yaml$"),
    cells_stats     = list(dir = file.path(s, "cells"),            pat = "\\.cells\\.yaml$"),
    cells_list      = list(dir = file.path(o, genome %||% run$genomes, "cells"),
                           pat = "\\.cells\\.txt$"),
    digest          = list(dir = file.path(run$run_dir, "reference"),
                           pat = "\\.digest\\.csv$"),
    chemistry       = list(dir = file.path(s, "chemistry"),
                           pat = "\\.(od_histogram|motif_counts|base_composition)\\.csv$"),
    cis_rescue      = list(dir = file.path(s, "cis_rescue"),       pat = "\\.cis_rescue\\.yaml$"),
    tiles           = list(dir = file.path(s, "matrices"),         pat = "\\.tiles\\.csv$"),
    genes           = list(dir = file.path(s, "matrices"),         pat = "\\.genes\\.csv$"),
    fragment_stats  = list(dir = file.path(s, "fragments"),        pat = "\\.fragments\\.csv$"),
    loom_stats      = list(dir = file.path(s, "loom"),             pat = "\\.loomstats\\.yaml$"),
    adapter_config  = list(dir = file.path(run$run_dir, "pipeline_info", "adapter_configs"),
                           pat = "_adapter_config\\.txt$"),
    bigwig          = list(dir = file.path(o, genome %||% run$genomes, "bigwig"),    pat = "\\.bw$"),
    fragments       = list(dir = file.path(o, genome %||% run$genomes, "fragments"), pat = "\\.fragments\\.tsv\\.gz$"),
    h5ad            = list(dir = file.path(o, genome %||% run$genomes, "h5ad"),      pat = "\\.h5ad$"),
    loom            = list(dir = file.path(o, genome %||% run$genomes, "loom"),      pat = "\\.loom$"),
    bam             = list(dir = file.path(o, genome %||% run$genomes, "bam"),       pat = "\\.tagged\\.bam$"),
    split_bam       = list(dir = file.path(o, genome %||% run$genomes, "bam", "split"), pat = "\\.bam$"),
    stop("unknown file kind: ", kind)
  )
  # A per-genome kind names one directory per genome when no genome is given.
  files <- unlist(lapply(spec$dir, function(d)
    list.files(d, pattern = spec$pat, full.names = TRUE, recursive = TRUE)))
  keep <- function(files, value, sep) {
    if (is.null(value)) return(files)
    files[vapply(files, function(f) any(value == unlist(strsplit(
      sub("\\..*$", "", basename(f)), sep, fixed = TRUE))), logical(1))]
  }
  # `experiment` may name an experiment (every library in it) or one library.
  # Statistics are `<library>__<modality>...`, BAMs `<library>.<modality>...`
  # and adapter configs `<library with single underscores>_<modality>...`, so
  # the name must be followed by one of those separators: a bare prefix would
  # let library `X__a` also match `X__ab`.
  if (!is.null(experiment)) {
    prefixes <- unique(c(paste0(experiment, "__"), paste0(experiment, "."),
                         paste0(gsub("__", "_", experiment, fixed = TRUE), "_")))
    files <- files[vapply(basename(files), function(b) any(startsWith(b, prefixes)),
                          logical(1))]
  }
  # The genome appears either as a directory under outs/ or as a `__genome.`
  # field in a statistics filename, so the separator on either side may be a
  # path separator as well as a dot or underscore.
  if (!is.null(genome)) {
    files <- files[grepl(paste0("(^|[._/])", genome, "([._/]|$)"),
                         sub(paste0("^", run$outs), "", files, fixed = TRUE))]
  }
  if (!is.null(modality))   files <- files[grepl(paste0("[._]", modality, "[._]"), basename(files))]
  if (!is.null(assay))      files <- files[grepl(paste0("\\.", assay, "\\."), basename(files))]
  sort(unique(files))
}

# -------------------------------------------------------- name decoding -----

#' Split a derived filename into its four fields.
#'
#' The pipeline names derived files `<experiment>__<sample>__<epitope>__<ligation>`,
#' with single underscores allowed inside any field. Splitting on the double
#' underscore is therefore the only safe parse.
parse_output_name <- function(paths) {
  stem <- sub("\\.(bw|h5ad|loom|bam|tsv\\.gz|yaml|csv)$", "", basename(paths))
  stem <- sub("\\.(fragments|tiles|genes)$", "", stem)
  parts <- strsplit(stem, "__", fixed = TRUE)
  data.frame(
    path       = paths,
    experiment = vapply(parts, function(p) p[1], ""),
    sample     = vapply(parts, function(p) if (length(p) > 1) p[2] else NA_character_, ""),
    epitope    = vapply(parts, function(p) if (length(p) > 2) p[3] else NA_character_, ""),
    ligation   = vapply(parts, function(p) if (length(p) > 3) p[4] else NA_character_, ""),
    stringsAsFactors = FALSE
  )
}

#' The canonical cell key of a published `CB` barcode.
#'
#' `CB` is `<experiment>|<sample>|<cell slots...>`; the canonical key drops the
#' experiment, which is constant within a report. Used to compare the
#' pipeline's published whitelist against `readstats.csv`, whose barcodes carry
#' no experiment field.
cb_to_cell_key <- function(cb) {
  parts <- strsplit(as.character(cb), TAG_SEP, fixed = TRUE)
  vapply(parts, function(p) paste(utils::tail(p, -1), collapse = TAG_SEP), "")
}

#' The round barcodes of cell barcodes, token by token.
#'
#' Every round tag is a number whose first digit is its round, `1NN`, `2NN`,
#' `3NN`. A cell barcode is the three side by side, Round 1 first
#' (`196294339`); a round that did not resolve is its digit and two dots
#' (`1962..339`). Separators between them are allowed. The tag names of
#' before pipeline 0.3.0 (`Odd2Bo19`) are not read: read_readstats() stops on
#' them (check_barcode_format()).
#'
#' @return a data.table of tokens: `id` (index into the unique barcodes, kept
#'   as attribute `barcodes`), `tok`, `round` (NA when unknown) and `missing`.
barcode_tokens <- function(barcode) {
  u <- unique(as.character(barcode))
  parts <- strsplit(u, TAG_SEP, fixed = TRUE)
  id <- rep.int(seq_along(parts), lengths(parts))
  tok <- unlist(parts, use.names = FALSE)
  # A run of three-character codes is one code per round.
  joined <- grepl("^([0-9][0-9.]{2}){2,}$", tok)
  if (any(joined)) {
    pieces <- regmatches(tok[joined], gregexpr("[0-9][0-9.]{2}", tok[joined]))
    id <- c(id[!joined], rep.int(id[joined], lengths(pieces)))
    tok <- c(tok[!joined], unlist(pieces, use.names = FALSE))
  }
  coded <- grepl("^[1-9]([0-9]{2}|\\.\\.)$", tok)
  round <- rep(NA_integer_, length(tok))
  round[coded] <- as.integer(substr(tok[coded], 1, 1))
  out <- data.table::data.table(id = id, tok = tok, round = round,
                                missing = grepl("^[1-9]\\.\\.$", tok))
  data.table::setattr(out, "barcodes", u)
  out
}

#' One column per round (`round1`, `round2`, `round3`), NA where a round did
#' not resolve, one row per element of `barcode`.
barcode_rounds <- function(barcode) {
  t <- barcode_tokens(barcode)
  u <- attr(t, "barcodes")
  n <- max(3L, t$round, na.rm = TRUE)
  m <- matrix(NA_character_, length(u), n)
  ok <- !is.na(t$round) & !t$missing
  m[cbind(t$id[ok], t$round[ok])] <- t$tok[ok]
  out <- data.table::as.data.table(m)
  data.table::setnames(out, paste0("round", seq_len(n)))
  out[match(as.character(barcode), u), ]
}

#' The cell barcode as the `CB` tag writes it, whatever order it came in:
#' the codes side by side, Round 1 first (`196294339`), a missing round as
#' its digit and two dots. Rounds no barcode has (bulk: Rounds 1 and 2) are
#' left out, so a bulk barcode is its Round 3 tag alone.
cell_barcode_text <- function(barcode) {
  t <- barcode_tokens(barcode)
  u <- attr(t, "barcodes")
  present <- sort(unique(stats::na.omit(t$round)))
  if (!length(present)) return(as.character(barcode))
  rounds <- seq(min(present), max(present))
  m <- matrix(NA_character_, length(u), max(rounds))
  ok <- !is.na(t$round) & !t$missing
  m[cbind(t$id[ok], t$round[ok])] <- t$tok[ok]
  cols <- lapply(rounds, function(r) {
    v <- m[, r]
    v[is.na(v)] <- paste0(r, "..")
    v
  })
  text <- do.call(paste, c(cols, sep = ""))
  text[match(as.character(barcode), u)]
}

#' Stop on barcodes written by a pipeline before 0.3.0.
#'
#' Those named their tags (`Odd2Bo19|Even2Bo10|NYBot23_Stg`); from 0.3.0 a
#' tag is a number (`119210323`). The reports read the numbers only, so a
#' run of before has to be processed again rather than be half read.
check_barcode_format <- function(barcode, source = "") {
  old <- grepl("[A-Za-z]", barcode)
  if (any(old)) {
    stop("barcodes from a pipeline before epidex 0.3.0 (e.g. '", barcode[which(old)[1]], "'",
         if (nzchar(source)) paste0(" in ", source), "): the report reads the numeric ",
         "barcodes of 0.3.0 and later only. Process the run again with epidex 0.3.0.",
         call. = FALSE)
  }
  invisible(TRUE)
}

#' Plate well of a round tag, A1 to H12.
#'
#' Each round is a 96-well plate, and kit v1 numbers a round's tags row by
#' row over it: 101 = A1, 112 = A12, 113 = B1, 196 = H12 (Round 2 and 3 the
#' same, 2NN and 3NN). Where the run's adapter configuration or the tag
#' library gives a tag a WELL (the Round 1 tags), that is used instead; set it
#' once with use_tag_wells(). NA for anything that is not a tag code.
tag_well <- function(tag) {
  tag <- as.character(tag)
  n <- suppressWarnings(as.integer(substr(tag, 2, 3)))
  ok <- grepl("^[1-9][0-9]{2}$", tag) & !is.na(n) & n >= 1 & n <= 96
  out <- rep(NA_character_, length(tag))
  out[ok] <- paste0(LETTERS[(n[ok] - 1) %/% 12 + 1], (n[ok] - 1) %% 12 + 1)
  known <- .tag_wells$map
  if (length(known)) {
    hit <- tag %in% names(known)
    out[hit] <- unname(known[tag[hit]])
  }
  out
}

#' A round tag as the reports show it: its well (`A5`), or with its round
#' (`Round 1 A5`). A value that is not a tag code is shown as it is.
tag_label <- function(tag, with_round = FALSE) {
  tag <- as.character(tag)
  well <- tag_well(tag)
  out <- ifelse(is.na(well), tag, well)
  if (with_round) {
    coded <- !is.na(well)
    out[coded] <- paste0("Round ", substr(tag[coded], 1, 1), " ", out[coded])
  }
  out
}

.tag_wells <- new.env(parent = emptyenv())

#' Use the run's own tag-to-well map (the WELL of its Round 1 tags) for
#' tag_well(). Warns where it disagrees with kit v1's row-by-row numbering,
#' which is then overruled by the run's map.
use_tag_wells <- function(wells) {
  .tag_wells$map <- NULL
  wells <- wells[nzchar(wells) & !is.na(wells)]
  if (!length(wells)) return(invisible(NULL))
  numbered <- tag_well(names(wells))
  differ <- !is.na(numbered) & numbered != wells
  if (any(differ)) {
    warning(sum(differ), " Round 1 tag(s) have a WELL other than kit v1's numbering (e.g. ",
            names(wells)[which(differ)[1]], " = ", wells[which(differ)[1]], ", numbered ",
            numbered[which(differ)[1]], "); the run's wells are used", call. = FALSE)
  }
  .tag_wells$map <- wells
  invisible(wells)
}

#' Canonical cell key: `<sample>|<cell barcode as CB writes it>`.
#'
#' `readstats.csv` keeps the barcode in layout order (Round 3 first) and the
#' `CB` tag Round 1 first; this puts both in the CB order, so a key plus the
#' experiment is the CB (cell_key_to_cb()), and cb_to_cell_key() of a CB is
#' its key.
cell_key <- function(sample, barcode, source = c("readstats", "cb")) {
  source <- match.arg(source)
  barcode <- as.character(barcode)
  # <experiment>|<sample>|<cell barcode> -- drop the two leading fields.
  if (source == "cb") barcode <- sub("^[^|]*\\|[^|]*\\|", "", barcode)
  paste(sample, cell_barcode_text(barcode), sep = TAG_SEP)
}

#' Display names of the barcode rounds.
#  TAG1, TAG2 and TAG3 are the tag-library categories of the three rounds.
ROUND_LABELS <- c(TAG1 = "Round 1", TAG2 = "Round 2", TAG3 = "Round 3")
round_label <- function(category) {
  category <- as.character(category)
  ifelse(category %in% names(ROUND_LABELS), ROUND_LABELS[category], category)
}

# ------------------------------------------------------------- BED files ----

#' The data lines of a BED file.
#'
#' Plain, gzip or bgzip (`.gz`, `.bgz`), bzip2, xz, or a `.zip` archive that
#' holds one BED. Read through a connection, so nothing is unpacked to disk:
#' `fread()` on a `.gz` decompresses into tempdir(), which a compute node may
#' cap well below a genome-wide peak set. Blank, `#`, `track` and `browser`
#' lines are left out.
read_bed_lines <- function(path) {
  # file() recognises gzip, bzip2 and xz by their first bytes, whatever the
  # name; readLines() opens and closes the connection.
  con <- if (grepl("\\.zip$", path, ignore.case = TRUE)) unz(path, zip_bed_member(path)) else file(path)
  lines <- readLines(con, warn = FALSE)
  lines[nzchar(lines) & !grepl("^(#|track|browser)", lines)]
}

#' A BED file as a table of its columns, unnamed (V1, V2, ...); a file with
#' no regions gives an empty table.
read_bed <- function(path) {
  lines <- read_bed_lines(path)
  if (!length(lines)) return(data.table::data.table())
  data.table::fread(text = lines, header = FALSE, sep = "\t", fill = TRUE,
                    showProgress = FALSE)
}

#' The BED inside a zip archive: its one `.bed` member, or its only file.
zip_bed_member <- function(path) {
  members <- utils::unzip(path, list = TRUE)$Name
  # Directories, and the resource forks a Mac adds to an archive it makes.
  members <- members[!grepl("/$", members) & !grepl("(^|/)(__MACOSX/|\\._)", members)]
  beds <- members[grepl("\\.bed$", members, ignore.case = TRUE)]
  pick <- if (length(beds) == 1) beds else if (length(members) == 1) members else character()
  if (!length(pick)) {
    stop(path, ": expected one .bed file in the zip archive, found ",
         if (length(members)) paste(members, collapse = ", ") else "nothing", call. = FALSE)
  }
  if (grepl("\\.(gz|bgz|bz2|xz|zip)$", pick, ignore.case = TRUE)) {
    stop(path, ": ", pick, " is compressed inside the zip archive; ",
         "give the .bed or .bed.gz itself", call. = FALSE)
  }
  pick
}

# ----------------------------------------------------------- statistics -----

#' Read a tagstats YAML into a tidy per-epitope-pair table.
#'
#' The keys are a `>`-separated path, and they sum exactly: for every epitope
#' pair, `mapped` equals `pass` + `duplicate` + each `qcfail>*`. That is what
#' lets the funnel and the sankey be drawn proportionally instead of guessed
#' at, so the structure is preserved rather than flattened.
read_tagstats <- function(path) {
  y <- yaml::read_yaml(path)
  block <- y$overall_statistics[[1]]
  key <- names(block)
  value <- as.numeric(unlist(block))

  reads <- grepl("^reads>", key)
  out <- data.frame(
    library = names(y$overall_statistics)[1],
    key     = key,
    value   = value,
    stringsAsFactors = FALSE
  )

  fields <- strsplit(sub("^reads>", "", key[reads]), ">", fixed = TRUE)
  detail <- data.frame(
    pair     = vapply(fields, function(f) f[1], ""),
    stage    = vapply(fields, function(f) if (length(f) > 1) f[2] else NA_character_, ""),
    reason   = vapply(fields, function(f) if (length(f) > 2) f[3] else NA_character_, ""),
    reads    = value[reads],
    stringsAsFactors = FALSE
  )
  # `pair` is `epitope1_epitope2`, in ligation order; `RNA` and
  # `not_demultiplexed` carry no pair.
  split_pair <- strsplit(detail$pair, "_", fixed = TRUE)
  detail$epitope1 <- vapply(split_pair, function(p) p[1], "")
  detail$epitope2 <- vapply(split_pair, function(p) if (length(p) > 1) p[2] else p[1], "")
  detail$library <- out$library[1]

  # `stage` is mapped/unmapped; a mapped read is then pass, duplicate or a
  # qcfail reason. Flatten that to one `outcome` column for plotting.
  detail$outcome <- with(detail, ifelse(
    stage == "unmapped", "unmapped",
    ifelse(is.na(reason) | reason == "", NA_character_,
           ifelse(reason == "qcfail", NA_character_, reason))))
  detail$outcome[!is.na(detail$reason) & detail$reason == "qcfail"] <- NA
  # qcfail rows are `mapped>qcfail>reason`, so the reason sits one level deeper
  deep <- lengths(fields) >= 4
  detail$outcome[deep] <- vapply(fields[deep], function(f) f[4], "")

  list(
    library  = out$library[1],
    totals   = stats::setNames(value[!reads], key[!reads]),
    detail   = detail[!is.na(detail$outcome), , drop = FALSE],
    mapped   = detail[detail$stage == "mapped" & is.na(detail$reason), , drop = FALSE],
    raw      = out
  )
}

#' One value out of a named statistics vector, or a default when it is absent.
#'
#' `[[` on a named atomic vector throws "subscript out of bounds" for a name
#' that is not there, and which counters a run wrote depends on its settings --
#' the rescue counters exist only when `rescue_cis_ties` was on. Every read of
#' a statistics total goes through this.
stat_value <- function(totals, name, default = 0) {
  if (is.null(totals)) return(default)
  i <- match(name, names(totals))
  if (is.na(i)) return(default)
  value <- unname(unlist(totals[i]))
  if (!length(value) || is.na(value)) default else as.numeric(value)
}

#' Per-barcode read statistics from the merged tagged BAMs. Several paths --
#' the libraries of a bulk experiment -- are stacked; each row names its sample.
read_readstats <- function(path, sample_filter = NULL) {
  # Character, always: a 0.3.0 cell barcode (196294339) is all digits, and
  # fread would read it as a number.
  dt <- data.table::rbindlist(lapply(path, data.table::fread, showProgress = FALSE,
                                     colClasses = list(character = "barcode")),
                              fill = TRUE)
  if ("sample" %in% names(dt)) dt$sample <- relabel_samples(dt$sample)
  if (!is.null(sample_filter)) dt <- dt[dt$sample %in% sample_filter, ]
  check_barcode_format(dt$barcode, paste(basename(path), collapse = ", "))
  dt$cell <- cell_key(dt$sample, dt$barcode, source = "readstats")
  dt
}

#' Long-format per sample and epitope read accounting, with the run totals that
#' the pipeline writes as `#` comment lines above the header.
read_split_epitope <- function(path) {
  lines <- readLines(path)
  header <- grep("^#", lines, value = TRUE)
  # Only `# name,count` lines are totals; the rest of the header is prose that
  # also contains commas, so matching on the trailing integer is what separates
  # the two.
  totals <- sub("^#\\s*", "", header)
  totals <- totals[grepl("^[A-Za-z_>*]+,[0-9]+$", totals)]
  parsed <- do.call(rbind, strsplit(totals, ",", fixed = TRUE))
  rows <- data.table::fread(path, skip = length(header), showProgress = FALSE)
  if ("sample" %in% names(rows)) rows$sample <- relabel_samples(rows$sample)
  list(
    totals = if (is.null(parsed)) NULL else
      stats::setNames(as.numeric(parsed[, 2]), parsed[, 1]),
    rows = rows
  )
}

#' Several libraries' split statistics as one: rows stacked (each names its
#' sample), totals added.
read_split_epitopes <- function(paths) {
  parts <- lapply(paths, read_split_epitope)
  if (!length(parts)) return(NULL)
  totals <- Reduce(function(a, b) {
    keys <- union(names(a), names(b))
    stats::setNames((a[keys] %|NA|% 0) + (b[keys] %|NA|% 0), keys)
  }, lapply(parts, `[[`, "totals"))
  list(totals = totals,
       rows = data.table::rbindlist(lapply(parts, `[[`, "rows"), fill = TRUE))
}

`%|NA|%` <- function(x, y) ifelse(is.na(x), y, x)

# ------------------------------------------------------------- libraries ----

#' The libraries of one experiment: one row for a single-cell experiment, one
#' per sample for a bulk one.
experiment_libraries <- function(run, experiment) {
  run$libraries[run$libraries$experiment == experiment, , drop = FALSE]
}

#' Run `fun` once per library, under a tab heading of `level` when there is
#' more than one. The caller emits the parent heading with `{.tabset}`;
#' `suffix` is appended to each library heading (`" {.tabset}"` when the
#' library's content has tabs of its own).
each_library <- function(libraries, level, fun, suffix = "") {
  for (i in seq_len(nrow(libraries))) {
    if (nrow(libraries) > 1) {
      cat("\n\n", strrep("#", level), " ", libraries$label[i], suffix, "\n\n", sep = "")
    }
    fun(libraries$library[i])
  }
}

#' `{.tabset}` for a heading whose content splits into library tabs.
tabset_if <- function(condition) if (condition) " {.tabset}" else ""

#' The DPM-to-target panel of every library, with its sample: in a bulk
#' experiment each sample can map the same DPM to a different antibody.
experiment_antibodies <- function(run, libraries, modality = "gDNA") {
  rows <- lapply(seq_len(nrow(libraries)), function(i) {
    cfg <- run_adapter_config(run, libraries$library[i], modality)
    if (is.null(cfg) || !length(cfg$targets)) return(NULL)
    data.frame(sample = libraries$label[i], DPM = names(cfg$targets),
               target = unname(cfg$targets), stringsAsFactors = FALSE)
  })
  d <- do.call(rbind, rows)
  if (is.null(d)) NULL else d[order(d$sample, d$target, d$DPM), , drop = FALSE]
}

#' Barcode resolution counts, summed over a library's chunks.
#'
#' Keys look like `incomplete=DPM,TAG3|TAG2|TAG1|LIGTAG|DPM`: the part before the
#' comma is what R1 resolved, the part after is R2 slot by slot, with `.` for
#' a slot that did not resolve. Older runs write one file per chunk, newer ones
#' merge them, so several paths are accepted and added together.
read_demux <- function(paths) {
  blocks <- lapply(paths, yaml::read_yaml)
  keys <- unique(unlist(lapply(blocks, names)))
  totals <- vapply(keys, function(k)
    sum(vapply(blocks, function(b) as.numeric(b[[k]] %||% 0), 0)), 0)

  incomplete <- grepl("^incomplete=", keys)
  if (!any(incomplete)) {
    return(list(summary = totals, detail = NULL, slot_rates = NULL))
  }
  spec <- sub("^incomplete=", "", keys[incomplete])

  # The key is the fragment's presence string, which the demultiplexer builds
  # as "<R1 slots>,<R2 slots>" and extends with ",UMI" or ",." when the kit
  # has a UMI (`presence_string` in epidex/config.py). The fields are
  # therefore positional: a cDNA library has an empty R1 field, because its
  # R1 carries no barcode, and a UMI field that a gDNA library does not.
  fields <- strsplit(spec, ",", fixed = TRUE)
  n_fields <- max(lengths(fields))
  fields <- do.call(rbind, lapply(fields, function(f) {
    length(f) <- n_fields
    ifelse(is.na(f), "", f)
  }))

  # A resolved slot carries its own category name and an unresolved one a dot,
  # so a slot's name is read off the data rather than assumed from a layout --
  # which keeps this correct for a kit with a different tag order.
  name_of <- function(col) {
    found <- unique(col[!col %in% c("", ".")])
    if (length(found)) found[1] else "?"
  }
  split_slots <- function(column) {
    if (!any(nzchar(column))) return(NULL)
    parts <- strsplit(column, TAG_SEP, fixed = TRUE)
    n <- max(lengths(parts))
    m <- do.call(rbind, lapply(parts, function(x) {
      length(x) <- n
      ifelse(is.na(x), ".", x)
    }))
    colnames(m) <- make.unique(apply(m, 2, name_of))
    m
  }

  r1_matrix <- split_slots(fields[, 1])
  slot_matrix <- split_slots(fields[, 2])
  umi <- if (n_fields >= 3) fields[, 3] else NULL
  n_slots <- ncol(slot_matrix)

  resolved_in <- function(m) if (is.null(m)) NULL else m != "." & nzchar(m)
  r1_resolved <- resolved_in(r1_matrix)
  umi_resolved <- if (is.null(umi)) NULL else umi != "." & nzchar(umi)

  reads <- unname(totals[incomplete])
  detail <- data.frame(slot_matrix, check.names = FALSE, stringsAsFactors = FALSE)
  detail$R1 <- if (is.null(r1_matrix)) "." else r1_matrix[, 1]
  detail$r1_resolved <- if (is.null(r1_resolved)) rep(TRUE, nrow(detail))
                        else rowSums(!r1_resolved) == 0
  detail$umi_resolved <- if (is.null(umi_resolved)) rep(TRUE, nrow(detail))
                         else unname(umi_resolved)
  detail$reads <- reads
  detail$slots_resolved <- rowSums(slot_matrix != ".")
  detail$n_slots <- n_slots
  detail$complete <- detail$r1_resolved & detail$umi_resolved &
    detail$slots_resolved == n_slots

  # R1's DPM and R2's are the first and the last ligation; naming them DPM1
  # and DPM2 says which is which, and which one it is follows from the mate it
  # sits on rather than from its name.
  # The barcoding rounds are shown as Round 1/2/3, not by the kit's
  # category names (TAG1, TAG2, TAG3).
  r1_display <- if (is.null(r1_matrix)) character() else
    round_label(ifelse(colnames(r1_matrix) == "DPM", "DPM1", colnames(r1_matrix)))
  slot_display <- round_label(ifelse(colnames(slot_matrix) == "DPM", "DPM2",
                                     colnames(slot_matrix)))

  share <- function(mask) vapply(seq_len(ncol(mask)),
                                 function(i) sum(reads[mask[, i]]), 0)
  slot_rates <- data.frame(
    slot     = c(r1_display, slot_display, if (!is.null(umi)) "UMI"),
    resolved = c(if (is.null(r1_resolved)) numeric() else share(r1_resolved),
                 share(resolved_in(slot_matrix)),
                 if (is.null(umi_resolved)) numeric() else sum(reads[umi_resolved])),
    total    = sum(reads),
    stringsAsFactors = FALSE
  )
  slot_rates$fraction <- slot_rates$resolved / slot_rates$total
  slot_rates$slot <- factor(slot_rates$slot,
                            levels = order_slots(slot_rates$slot))

  # `spec` is each detail row's presence string as the pipeline wrote it, so a
  # per-genome count keyed on the same string (`not_written=<genome>;<spec>`)
  # can be matched back to its row.
  list(summary = totals[!incomplete], detail = detail, slot_rates = slot_rates,
       has_r1 = !is.null(r1_matrix), has_umi = !is.null(umi),
       r2_slots = order_slots(slot_display, R2_SLOT_ORDER), spec = spec)
}

#' The order barcode slots are presented in.
#'
#' Ligation order rather than the order the layout string happens to list them:
#' the two DPMs first, because they are the antibody, then the three rounds of
#' cell barcoding. Anything a kit adds that is not named here keeps its own
#' order at the end rather than being dropped.
SLOT_ORDER    <- c("UMI", "DPM1", "DPM2", "LIGTAG", "Round 1", "Round 2", "Round 3")

#' The same for the R2 slots alone, where DPM1 does not appear.
R2_SLOT_ORDER <- c("LIGTAG", "Round 1", "Round 2", "Round 3", "DPM2")

order_slots <- function(slots, order = SLOT_ORDER) {
  slots <- unique(as.character(slots))
  c(intersect(order, slots), setdiff(slots, order))
}

#' Library saturation curve.
read_library_depth <- function(path) {
  y <- yaml::read_yaml(path)
  rows <- do.call(rbind, lapply(y$library_depth, as.data.frame))
  rows$molecule_identity <- y$molecule_identity %||% NA_character_
  rows
}

#' Observed fragment lengths plus the in-silico digest of the same reference.
read_fragment_lengths <- function(path) {
  y <- yaml::read_yaml(path)
  hist <- y$fragment_lengths
  observed <- if (length(hist)) {
    data.frame(length = as.integer(names(hist)), count = as.numeric(unlist(hist)))
  } else {
    data.frame(length = integer(), count = numeric())
  }
  list(
    observed  = observed,
    summary   = y$statistics,
    in_silico = y$in_silico_digest
  )
}

#' One of the chemistry tables the tagger writes.
#'
#' `statistics/chemistry/` holds three, all keyed on experiment, modality and
#' reference:
#'
#'   od_histogram      `mate, motif, sample, epitope, verdict, oD, reads` --
#'                     how far each read starts from the restriction site it was
#'                     assigned, split by mate because R1 and R2 have different
#'                     adapter clips
#'   motif_counts      `sample, epitope, motif, verdict, reads` -- which of the
#'                     two motifs a read's site matched, `none` where no site
#'                     was found
#'   base_composition  `mate, sample, position, base, reads` -- the first bases
#'                     of each mate, from the same sample of reads the adapter
#'                     scan draws
#'
#' Returns NULL when the run has none, so the sections that use them
#' disappear rather than fail.
#' The GTF beside the run's own reference, when the settings name none.
#'
#' The pipeline's references are laid out as <reference_dir>/<genome>/ with
#' an optional GTF next to the FASTA, and the run records reference_dir. A GTF
#' there is the one the run would have used, so the gene tracks follow the
#' reference without being configured. "" when there is none: the tracks are
#' then drawn without a gene panel.
run_reference_gtf <- function(run, genome) {
  p <- run$params$params %||% run$params
  roots <- unique(Filter(function(x) is.character(x) && length(x) == 1 && nzchar(x),
                         list(p$reference_dir, p$index_dir)))
  for (root in roots) {
    dir <- file.path(sub("/+$", "", root), genome)
    hit <- list.files(dir, pattern = "\\.gtf(\\.gz)?$", full.names = TRUE)
    if (length(hit)) return(hit[1])
  }
  ""
}

#' Regions the report can place: contigs and coordinates always, gene names
#' only with an annotation. Returns the usable ones; the rest are named in
#' attr(, "skipped") so the report can say why they are missing.
usable_regions <- function(regions, genes, chrom_sizes, flank = 0) {
  ok <- vapply(as.character(regions), function(r) !inherits(try(
    resolve_region(r, genes = genes, flank = flank, chrom_sizes = chrom_sizes),
    silent = TRUE), "try-error"), logical(1))
  out <- regions[ok]
  attr(out, "skipped") <- as.character(regions[!ok])
  out
}

#' The read mode a modality was processed in, as the run recorded it.
run_read_mode <- function(run, modality = "gDNA") {
  p <- run$params$params %||% run$params
  mode <- p[[paste0(tolower(modality), "_read_mode")]]
  if (is.null(mode) || !nzchar(as.character(mode))) NA_character_ else as.character(mode)
}

#' The bin size of the run's binned outputs (bigWigs, looms, h5ad), from the
#' pipeline's `bin_size` parameter as the run recorded it. The parameter is
#' one number; a per-epitope map (`{default: 10000, H3K27me3: 50000}`, as a
#' list or as its JSON/Groovy text) is read too. Returns the named per-epitope
#' sizes with the one that applies to everything as "default" (the default
#' entry, else the smallest), or NULL for a run that did not record it.
run_bin_size <- function(run) {
  p <- run$params$params %||% run$params
  x <- p$bin_size
  if (is.null(x)) return(NULL)
  if (is.character(x) && length(x) == 1 && grepl("[\\[{]", x)) {
    txt <- gsub("'", "\"", gsub("^\\[(.*)\\]$", "{\\1}", trimws(x)))
    txt <- gsub("([{,]\\s*)([A-Za-z0-9_.+-]+)\\s*:", "\\1\"\\2\":", txt)
    x <- tryCatch(jsonlite::fromJSON(txt), error = function(e) NULL)
    if (is.null(x)) return(NULL)
  }
  x <- unlist(x)
  v <- suppressWarnings(as.numeric(x))
  names(v) <- names(x)
  v <- v[!is.na(v) & v > 0]
  if (!length(v)) return(NULL)
  if (is.null(names(v)) || all(!nzchar(names(v)))) return(c(default = v[[1]]))
  if (!"default" %in% names(v)) v <- c(v, default = min(v))
  v
}

#' "SE" says a single read was used but not which one, and in a single-end run
#' that is the whole question. The run knows, so the label says it.
label_mate <- function(mate, mode = NA_character_) {
  mate <- as.character(mate)
  named <- switch(as.character(mode), r1 = "R1", r2 = "R2", NA_character_)
  if (is.na(named)) return(ifelse(mate == "SE", "single read", mate))
  ifelse(mate == "SE", paste0(named, " (single-end)"), mate)
}

read_chemistry <- function(run, kind = c("od_histogram", "motif_counts",
                                         "base_composition"),
                           experiment = run$experiments[1], genome = NULL,
                           modality = "gDNA") {
  kind <- match.arg(kind)
  files <- run_files(run, "chemistry", experiment = experiment, genome = genome,
                     modality = modality)
  files <- files[grepl(paste0("\\.", kind, "\\.csv$"), basename(files))]
  if (!length(files)) return(NULL)
  # One table per library; each carries its sample, so a bulk experiment's
  # libraries stack into one table.
  d <- data.table::rbindlist(lapply(files, data.table::fread, showProgress = FALSE),
                             fill = TRUE)
  if (!nrow(d)) return(NULL)
  if ("sample" %in% names(d)) d$sample <- relabel_samples(d$sample)
  if ("mate" %in% names(d)) d$mate <- label_mate(d$mate, run_read_mode(run, modality))
  d
}

#' The reference's in-silico digest, as a per-length histogram.
#'
#' Published from the pipeline's own digest of the reference with the run's
#' restriction motifs, as `reference/<genome>.<motifs>.digest.csv`. NULL
#' without one, so the caller can fall back to the size classes in the
#' fragment-length YAML.
read_digest <- function(run, genome) {
  files <- run_files(run, "digest")
  if (!length(files)) return(NULL)
  files <- files[startsWith(basename(files), paste0(genome, "."))]
  if (!length(files)) return(NULL)
  d <- data.table::fread(files[1], showProgress = FALSE)
  names(d)[1:2] <- c("length", "count")
  d[d$count > 0, ]
}

#' Reads routed to each reference, for multi-genome runs.
read_genome_split <- function(path) {
  y <- yaml::read_yaml(path)
  data.frame(genome = names(y$reads_per_genome),
             reads = as.numeric(unlist(y$reads_per_genome)),
             stringsAsFactors = FALSE)
}

#' Adapter-like sequence found in the raw reads. Diagnostic only.
#'
#' Newer runs also carry `known_sequences`: a named catalogue of the adapters
#' the scan looked for -- Illumina and MGI read-through, the TSO, and one entry
#' per DPM in the panel -- with how many reads carried each. That is what lets
#' an anonymous 30-mer in the top list be given a name.
read_adapter_scan <- function(path) {
  y <- yaml::read_yaml(path)$adapter_scan
  to_df <- function(x, what) {
    if (!length(x)) return(NULL)
    d <- do.call(rbind, lapply(x, as.data.frame))
    d$what <- what
    d
  }
  known <- if (length(y$known_sequences)) {
    data.frame(
      name     = names(y$known_sequences),
      sequence = vapply(y$known_sequences, function(k) k$sequence %||% NA_character_, ""),
      reads    = vapply(y$known_sequences, function(k) as.numeric(k$reads %||% NA), 0),
      percent  = vapply(y$known_sequences, function(k) as.numeric(k$percent %||% NA), 0),
      row.names = NULL, stringsAsFactors = FALSE)
  } else NULL

  list(
    reads_scanned   = y$reads_scanned,
    reads_with_polya = y$reads_with_polya,
    known           = known,
    table = rbind(to_df(y$top_5prime_prefixes, "5' prefix"),
                  to_df(y$top_sequences_after_polya, "after polyA"))
  )
}

#' Reverse complement of a DNA string, without loading Biostrings.
revcomp <- function(x) {
  vapply(x, function(s) {
    chars <- rev(strsplit(toupper(s), "", fixed = TRUE)[[1]])
    paste(chartr("ACGT", "TGCA", chars), collapse = "")
  }, "")
}

#' Name the adapters and tags a sequence contains.
#'
#' Both orientations are tried. The catalogue stores read-through adapters as
#' they appear at the 3' end, which is the reverse complement of the tag as it
#' appears at the 5' end -- so an R1 prefix starting with a DPM matches its own
#' `dpm_readthrough_*` entry only after reverse-complementing.
name_sequence <- function(seqs, known = NULL, tags = NULL) {
  catalogue <- data.frame(name = character(), sequence = character(),
                          stringsAsFactors = FALSE)
  if (!is.null(known) && nrow(known)) {
    catalogue <- rbind(catalogue, data.frame(
      name = sub("^dpm_readthrough_", "", known$name),
      sequence = known$sequence, stringsAsFactors = FALSE))
  }
  if (!is.null(tags) && nrow(tags)) {
    catalogue <- rbind(catalogue, data.frame(
      name = tags$name, sequence = tags$sequence, stringsAsFactors = FALSE))
  }
  catalogue <- catalogue[!is.na(catalogue$sequence) & nzchar(catalogue$sequence), ]
  if (!nrow(catalogue)) return(rep("", length(seqs)))
  catalogue$rc <- revcomp(catalogue$sequence)

  vapply(toupper(seqs), function(s) {
    hit <- catalogue$name[vapply(seq_len(nrow(catalogue)), function(i)
      grepl(catalogue$sequence[i], s, fixed = TRUE) ||
      grepl(catalogue$rc[i], s, fixed = TRUE), logical(1))]
    paste(unique(hit), collapse = ", ")
  }, "")
}

#' Cell whitelist counts, and the barcode list itself when the pipeline
#' publishes one. `barcodes` is NULL when it does not, and every caller treats
#' that as "fall back to the report's own threshold".
read_cells <- function(run, experiment = run$experiments[1], assay = "epi",
                       genome = NULL) {
  # Under statistics/cells/<genome>/, one summary per reference.
  stats_path <- run_files(run, "cells_stats", experiment = experiment,
                          assay = assay, genome = genome)
  list_path  <- run_files(run, "cells_list",  experiment = experiment, assay = assay,
                          genome = genome)
  summary <- if (length(stats_path)) yaml::read_yaml(stats_path[1])$cell_whitelist else NULL
  barcodes <- NULL
  if (length(list_path)) {
    # A bare list of `CB` barcodes, one per line, no header.
    barcodes <- data.table::data.table(barcode = readLines(list_path[1], warn = FALSE))
    barcodes <- barcodes[nzchar(barcodes$barcode), ]
  }
  list(summary = summary, barcodes = barcodes, published = !is.null(barcodes))
}

#' Which samples have outputs under one reference.
#'
#' `statistics/matrices/` and `statistics/fragments/` are not partitioned by
#' genome and their filenames carry no genome field, so in a multi-reference
#' run every reference's matrices sit in one directory. The samples that
#' actually belong to a reference are the ones with per-sample outputs under
#' `outs/<genome>/`, which is what this reads.
samples_for_genome <- function(run, genome, config = NULL) {
  # The run's own adapter configuration says which reference each Round 1 tag's
  # sample was routed to, which is the answer rather than an inference.
  if (!is.null(config) && length(config$genomes) && length(config$samples)) {
    tags <- names(config$genomes)[config$genomes == genome]
    named <- unique(stats::na.omit(unname(config$samples[tags])))
    if (length(named)) return(sort_samples(named))
  }
  files <- c(run_files(run, "h5ad", genome = genome),
             run_files(run, "bigwig", genome = genome))
  if (!length(files)) return(NULL)
  sort_samples(stats::na.omit(parse_output_name(files)$sample))
}

#' Statistics the pipeline collects per library: one
#' `<experiment>__<modality>__<genome>.<kind>.csv` per library, one row per
#' output, its reference in a `genome` column.
stat_files <- function(run, kind, genome = NULL) {
  files <- run_files(run, kind, genome = genome)
  if (!length(files)) files <- run_files(run, kind)
  files
}

read_stat_table <- function(files) {
  out <- bind_stat_rows(lapply(files, function(f)
    as.data.frame(data.table::fread(f, showProgress = FALSE))))
  if (is.null(out)) return(NULL)
  # The table calls the mode `ligation_mode`, so that it joins
  # `split_by_epitope.csv`; the figures call it `ligation`. Carry both.
  # `%in% names()` rather than `out$ligation`: `$` on a data frame matches
  # partially, so `out$ligation` silently returns `ligation_mode` and the
  # alias is never made -- and then data.table, which does not match
  # partially, hands every figure a NULL.
  has <- function(nm) nm %in% names(out)
  if (has("ligation_mode") && !has("ligation")) {
    out$ligation <- out$ligation_mode
  } else if (has("ligation") && !has("ligation_mode")) {
    out$ligation_mode <- out$ligation
  }
  out
}

read_matrix_stats <- function(run, kind = c("tiles", "genes"), genome = NULL,
                              config = NULL) {
  kind <- match.arg(kind)
  files <- stat_files(run, kind, genome)
  if (!length(files)) return(NULL)
  filter_to_genome(read_stat_table(files), run, genome, config)
}

#' Bind per-file statistics rows that need not share a schema.
#'
#' Libraries of one experiment can differ in their columns (a counter one
#' library never needed), so bind on the union and read an absent counter as
#' zero.
bind_stat_rows <- function(rows, counters = character()) {
  rows <- Filter(function(r) !is.null(r) && nrow(r), rows)
  if (!length(rows)) return(NULL)
  out <- as.data.frame(data.table::rbindlist(rows, fill = TRUE, use.names = TRUE))
  for (nm in union(counters, names(out))) {
    if (is.null(out[[nm]])) out[[nm]] <- 0
    if (is.numeric(out[[nm]])) out[[nm]][is.na(out[[nm]])] <- 0
  }
  out
}

#' Fragment-file shapes, one row per written fragment file.
read_fragment_stats <- function(run, genome = NULL, config = NULL) {
  files <- stat_files(run, "fragment_stats", genome)
  if (!length(files)) return(NULL)
  out <- read_stat_table(files)
  for (nm in c("reads", "fragments", "no_fragment_length")) {
    if (is.null(out[[nm]])) out[[nm]] <- 0
  }
  filter_to_genome(out, run, genome, config)
}

filter_to_genome <- function(df, run, genome, config = NULL) {
  if (is.null(df) || is.null(genome)) return(df)
  # The mask is built outside [ ]: in a data.table, `genome` inside [ ] is the
  # column, and the filter would keep every row.
  if ("genome" %in% names(df)) { keep <- df$genome == genome; return(df[keep, , drop = FALSE]) }
  keep <- samples_for_genome(run, genome, config)
  if (is.null(keep)) return(df)
  df[df$sample %in% keep, , drop = FALSE]
}

#' cis-rescue counters, summed over the per-chunk files the pipeline writes.
read_cis_rescue <- function(run, genome = NULL) {
  files <- run_files(run, "cis_rescue")
  if (!length(files)) return(NULL)
  if (!is.null(genome)) {
    # A multi-reference run tags each chunk with its genome; a single-reference
    # run has nothing to disambiguate and leaves the field out, so an empty
    # match there means "all of them" rather than "none".
    matched <- files[grepl(paste0("\\.", genome, "\\."), basename(files))]
    if (length(matched)) files <- matched
    else if (length(run$genomes) > 1) return(NULL)
  }
  blocks <- lapply(files, function(f) yaml::read_yaml(f)$cis_rescue)
  keys <- unique(unlist(lapply(blocks, names)))
  data.frame(
    metric = keys,
    count  = vapply(keys, function(k)
      sum(vapply(blocks, function(b) as.numeric(b[[k]] %||% 0), 0)), 0),
    stringsAsFactors = FALSE
  )
}

# ------------------------------------------------------- the tag library ----

#' Read a pipeline tag library (`assets/tags/*.csv`).
#'
#' Returns both the tag table and the parsed `#@layout` block, which is what
#' says how a read is structured and therefore how a barcode should be split.
#' The `WELL` column is the authoritative Round 1 tag-to-plate-position map -- the
#' previous reports reconstructed it by parsing digits out of the tag name,
#' which silently breaks for any kit whose tags are not numbered A1..H12.
read_tag_library <- function(path) {
  lines <- readLines(path)
  layout_lines <- grep("^#@layout ", lines, value = TRUE)
  layout <- stats::setNames(
    trimws(sub("^#@layout\\s+\\S+\\s*=\\s*", "", layout_lines)),
    trimws(sub("^#@layout\\s+(\\S+)\\s*=.*$", "\\1", layout_lines))
  )
  tags <- data.table::fread(text = paste(grep("^#", lines, value = TRUE, invert = TRUE),
                                         collapse = "\n"), showProgress = FALSE)
  list(
    layout = as.list(layout),
    tags   = tags,
    wells  = if ("WELL" %in% names(tags)) {
      # LEGACY_NAME is a diagnostic column; nothing reads it.
      w <- tags[tags$CATEGORY == "TAG1" & nzchar(tags$WELL), ]
      stats::setNames(w$WELL, as.character(w$NAME))
    } else character()
  )
}

#' Read the adapter configuration the pipeline published with the run.
#'
#' `pipeline_info/adapter_configs/*.txt` is the kit as this run actually used
#' it, and it carries more than the shipped tag libraries do:
#'
#'   `#@tagmeta DPM <tag> TARGET <epitope>`   which antibody each DPM reports
#'   `#@tagmeta TAG1 <tag> WELL <well>`        the plate position
#'   `#@tagmeta TAG1 <tag> SAMPLE <sample>`    which sample the well belongs to
#'   `#@tagmeta TAG1 <tag> GENOME <genome>`    and which reference it maps to
#'
#' Preferring this over `assets/tags/*.csv` makes the reports independent of a
#' pipeline checkout, and correct for a run whose workbook differs from the
#' shipped kit -- which is the whole point of the workbook.
read_adapter_config <- function(path) {
  lines <- readLines(path, warn = FALSE)

  kv <- function(prefix) {
    hit <- grep(paste0("^", prefix, "\\s"), lines, value = TRUE)
    if (!length(hit)) return(list())
    body <- sub(paste0("^", prefix, "\\s+"), "", hit)
    stats::setNames(as.list(trimws(sub("^[^=]*=\\s*", "", body))),
                    trimws(sub("\\s*=.*$", "", body)))
  }
  plain <- grep("^[A-Z0-9_]+\\s*=", lines, value = TRUE)
  layout <- c(
    stats::setNames(as.list(trimws(sub("^[^=]*=\\s*", "", plain))),
                    trimws(sub("\\s*=.*$", "", plain))),
    kv("#@MAbID"))
  meta <- kv("#@meta")

  tagmeta_lines <- grep("^#@tagmeta\\s", lines, value = TRUE)
  tagmeta <- if (length(tagmeta_lines)) {
    parts <- strsplit(sub("^#@tagmeta\\s+", "", tagmeta_lines), "\t")
    data.frame(
      category = vapply(parts, function(p) p[1], ""),
      tag      = vapply(parts, function(p) p[2], ""),
      field    = vapply(parts, function(p) p[3], ""),
      value    = vapply(parts, function(p) p[4], ""),
      stringsAsFactors = FALSE)
  } else {
    data.frame(category = character(), tag = character(),
               field = character(), value = character())
  }

  tag_lines <- grep("^[A-Za-z0-9_]+\t", lines, value = TRUE)
  parts <- strsplit(tag_lines, "\t")
  tags <- data.frame(
    category = vapply(parts, function(p) p[1], ""),
    name     = vapply(parts, function(p) p[2], ""),
    sequence = vapply(parts, function(p) if (length(p) > 2) p[3] else NA_character_, ""),
    stringsAsFactors = FALSE)

  lookup <- function(category, field) {
    d <- tagmeta[tagmeta$category == category & tagmeta$field == field, , drop = FALSE]
    if (!nrow(d)) return(character())
    stats::setNames(d$value, d$tag)
  }

  list(
    path    = path,
    meta    = meta,
    layout  = layout,
    tags    = tags,
    tagmeta = tagmeta,
    wells   = lookup("TAG1", "WELL"),
    samples = lookup("TAG1", "SAMPLE"),
    genomes = lookup("TAG1", "GENOME"),
    targets = lookup("DPM", "TARGET")
  )
}

#' The run's adapter configuration for one experiment and modality.
run_adapter_config <- function(run, experiment = run$experiments[1], modality = "gDNA") {
  files <- run_files(run, "adapter_config", experiment = experiment)
  files <- files[grepl(paste0("_", modality, "_"), basename(files))]
  if (!length(files)) return(NULL)
  read_adapter_config(files[1])
}

#' Software versions the pipeline recorded for the run.
#' The FASTQ files the run was given, as the pipeline recorded them.
#'
#' `pipeline_info/params.json` carries an `inputs` table -- sample, modality,
#' mate, path -- and `pipeline_info/input_files.tsv` the same thing in plain
#' text. Either lets the read-structure panel be drawn without the user
#' repeating the paths in the settings file. Returns one row per sample and
#' modality with the two mates side by side, keeping only pairs whose files
#' are still on disk: a run whose FASTQs have been moved away simply has no
#' read-structure panel.
run_input_fastqs <- function(run, experiment = NULL) {
  inputs <- run$params$inputs
  if (is.null(inputs) || !NROW(inputs)) {
    tsv <- file.path(run$run_dir, "pipeline_info", "input_files.tsv")
    if (!file.exists(tsv)) return(NULL)
    inputs <- data.table::fread(tsv, showProgress = FALSE)
  }
  d <- as.data.frame(inputs, stringsAsFactors = FALSE)
  if (!all(c("sample", "modality", "mate", "path") %in% names(d))) return(NULL)
  # `sample` here is the samplesheet's sample, which is not the experiment:
  # one bulk run's inputs are labelled `AXO` and another's `Sample1`, while
  # in other runs they happen to match. Filter on it only when it selects something,
  # so a run whose labels differ keeps its reads rather than losing the panel.
  if (!is.null(experiment) && any(d$sample %in% experiment)) {
    d <- d[d$sample %in% experiment, , drop = FALSE]
  }
  d <- d[file.exists(d$path), , drop = FALSE]
  if (!nrow(d)) return(NULL)
  mate_paths <- function(m) {
    x <- d[d$mate == m, c("sample", "modality", "path"), drop = FALSE]
    names(x)[3] <- m
    x
  }
  out <- merge(mate_paths("R1"), mate_paths("R2"),
               by = c("sample", "modality"), all.x = TRUE)
  if (!nrow(out)) return(NULL)
  out[order(out$modality != "gDNA", out$sample), , drop = FALSE]
}

#' Kit, kit version, tag library and pipeline version of the run.
#'
#' From `pipeline_info/kit.yml`, which the pipeline writes from the workbook;
#' failing that, from the `epidex-kit` @CO line every tagged BAM carries in its
#' header. A named list of strings, or NULL when neither is there.
read_kit_record <- function(run, genome = NULL) {
  path <- file.path(run$run_dir, "pipeline_info", "kit.yml")
  if (file.exists(path)) {
    y <- yaml::read_yaml(path)
    libs <- y$libraries %||% list()
    pick <- function(key) unique(unlist(lapply(libs, `[[`, key)))
    return(list(
      kit = y$kit %||% paste(pick("kit"), collapse = ", "),
      kit_version = y$kit_version %||% paste(pick("kit_version"), collapse = ", "),
      tag_library = paste(pick("tag_library"), collapse = ", "),
      pipeline_version = as.character(y$pipeline_version %||% "")))
  }
  # Without kit.yml: the kit line every BAM header carries, from the tagged BAMs
  # when they were published and the split BAMs otherwise.
  bams <- run$bams$path
  if (!is.null(genome)) bams <- bams[run$bams$genome == genome]
  bams <- c(stats::na.omit(bams), run_files(run, "split_bam", genome = genome))
  for (bam in bams) {
    header <- tryCatch(suppressWarnings(system2("samtools", c("view", "-H", shQuote(bam)),
                                                stdout = TRUE, stderr = FALSE)),
                       error = function(e) character())
    co <- grep("^@CO\tepidex-kit( |$)", header, value = TRUE)
    if (length(co)) {
      words <- strsplit(sub("^@CO\tepidex-kit ?", "", co[1]), " ", fixed = TRUE)[[1]]
      words <- words[grepl("=", words, fixed = TRUE)]
      return(stats::setNames(as.list(sub("^[^=]*=", "", words)), sub("=.*$", "", words)))
    }
  }
  NULL
}

#' The overview's kit rows, always present: kit, kit version, tag library
#' and pipeline version from the run's kit record; a field it lacks is
#' "not recorded".
kit_overview <- function(run, genome, settings) {
  rec <- read_kit_record(run, genome)
  out <- c(kit = rec$kit %||% "", `kit version` = rec$kit_version %||% "")
  out[!nzchar(out)] <- "not recorded"
  if (nzchar(rec$tag_library %||% "")) out["tag library"] <- rec$tag_library
  pipeline <- rec$pipeline_version %||% run$params$pipeline$version %||% ""
  if (nzchar(pipeline)) out["pipeline version"] <- pipeline
  out
}

read_software_versions <- function(run) {
  path <- file.path(run$run_dir, "pipeline_info", "software_versions.yml")
  if (!file.exists(path)) return(NULL)
  y <- yaml::read_yaml(path)
  v <- unlist(y$versions %||% y)
  if (!length(v)) return(NULL)
  # A flat list of "tool version" strings: split on the first space.
  txt <- unname(v)
  named <- if (!is.null(names(v))) names(v) else rep("", length(v))
  tool <- ifelse(nzchar(named), named, sub("^(\\S+)\\s+.*$", "\\1", txt))
  version <- ifelse(nzchar(named), txt,
                    ifelse(grepl("\\s", txt), sub("^\\S+\\s+", "", txt), txt))
  tool[!nzchar(named) & !grepl("\\s", txt)] <- ""
  out <- data.frame(tool = tool, version = version, stringsAsFactors = FALSE)
  out[order(!nzchar(out$tool), out$tool), , drop = FALSE]
}

#' Plate row and column from a well label such as "A2" or "H12".
well_coordinates <- function(wells) {
  row <- sub("^([A-Z]+).*$", "\\1", wells)
  col <- suppressWarnings(as.integer(sub("^[A-Z]+", "", wells)))
  data.frame(well = wells, row = row, col = col, stringsAsFactors = FALSE)
}
