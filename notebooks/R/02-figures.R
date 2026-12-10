# Figure output: how each figure is written into the report.
#
# Three modes, from the settings:
#
#   - vector (default). Every figure is an SVG written by svglite and inlined
#     in the HTML, so its text -- titles, axes, labels, legends -- is real text:
#     selectable, found by the browser's search, and editable as text when the
#     SVG is opened in Illustrator or Inkscape.
#   - vector with raster data. A figure whose id is marked `png` in the figure
#     checklist (presets/figure_formats.csv, or `figure_formats` in the
#     settings) keeps that SVG frame and text, but its dense layers -- point
#     clouds, tiles, heatmap and coverage rectangles (RASTER_GEOMS) -- are
#     embedded as one image at figure_dpi (at least 300). That is what keeps
#     a 50,000-point scatter small. Violins, lines and ribbons stay vectors.
#     Marked `png-all`, every data layer is an image (areas, polygons,
#     violins and lines too: a coverage track's polygons of thousands of
#     vertices), and only text, axes and legends stay vectors.
#
# Every figure id should have a row in the checklist: one without is drawn as
# `svg`, and the render log says so ("figure checklist: no row for ...").
# A figure drawn outside show_fig() is not governed by the checklist at all,
# and the log says that too.
#   - rasterize_plots: TRUE. Every figure is a PNG, text included (the old
#     behaviour, for a reader who needs plain images).
#
# Captions are never drawn into a figure: show_fig() lifts them off the plot
# and writes them under it as HTML text, so they can be selected and searched.

#' Install the figure device and plot hook for the report.
use_figure_output <- function(settings) {
  .figure_env$settings <- settings
  .figure_env$formats <- load_figure_formats(settings)
  .figure_env$dpis <- attr(.figure_env$formats, "dpi")
  .figure_env$counter <- 0L
  .figure_env$names <- list()
  .figure_env$noted <- character()
  .figure_env$shown <- character()
  if (isTRUE(as.logical(settings$rasterize_plots))) {
    knitr::opts_chunk$set(dev = "ragg_png", dpi = settings$figure_dpi)
    return(invisible())
  }
  # svglite measures text with the host's fonts. Liberation Sans is
  # metric-compatible with Helvetica and Arial, so the layout made with it
  # holds when the reader's browser draws the text in Helvetica (inline_svg()
  # puts Helvetica first). fix_text_size = FALSE: no textLength on the text.
  # It forced each string to the width measured here, and wherever the
  # reader's font differed by a hair the glyphs were squeezed or stretched --
  # the squashed numbers and the odd bold of the earlier reports.
  knitr::opts_chunk$set(dev = "svglite", dpi = 96,
                        dev.args = list(system_fonts = list(sans = "Liberation Sans",
                                                            mono = "Liberation Mono"),
                                        fix_text_size = FALSE))
  default <- knitr::knit_hooks$get("plot")
  knitr::knit_hooks$set(plot = function(x, options) {
    if (!options$label %in% .figure_env$shown) {
      note_figure(paste0("figure checklist: figure '", options$label, "' is drawn outside ",
                         "show_fig(), so the checklist does not apply to it"))
    }
    if (length(x) == 1 && grepl("\\.svg$", x) && file.exists(x)) {
      inline_svg(x, name = paste0(options$label, if (isTRUE(options$fig.num > 1)) paste0("-", options$fig.cur)))
    } else default(x, options)
  })
  invisible()
}

.figure_env <- new.env()

#' The checklist of figure formats: id -> "svg" | "png".
#'
#' Read from `figure_formats_file` (default presets/figure_formats.csv beside
#' the report), then overridden by `figure_formats` in the settings file, a
#' map such as `{cell-scatter: svg, tornado-heatmap: png}`.
load_figure_formats <- function(settings) {
  file <- settings$figure_formats_file %||% ""
  if (!nzchar(file)) file <- file.path("presets", "figure_formats.csv")
  out <- character()
  dpi <- numeric()
  if (file.exists(file)) {
    tab <- utils::read.csv(file, stringsAsFactors = FALSE, comment.char = "#")
    out <- stats::setNames(tolower(trimws(tab$format)), trimws(tab$id))
    # Optional: the resolution of a figure's image layers, where it should
    # differ from figure_dpi.
    if ("dpi" %in% names(tab)) {
      d <- suppressWarnings(as.numeric(tab$dpi))
      dpi <- stats::setNames(d[!is.na(d)], trimws(tab$id)[!is.na(d)])
    }
  }
  extra <- settings$figure_formats
  if (length(extra)) out[names(extra)] <- tolower(unlist(extra))
  attr(out, "dpi") <- dpi
  out
}

#' The longest checklist id that `id` starts with, or NULL.
checklist_row <- function(id, ids) {
  hits <- ids[startsWith(id, ids)]
  if (length(hits)) hits[which.max(nchar(hits))] else NULL
}

#' The format of one figure id: the longest checklist id the figure id starts
#' with, so `tornado-heatmap` covers `tornado-heatmap-hg38-all-H3K27ac`.
#' `svg`, `png` (dense layers as an image) or `png-all` (every data layer).
#' An id without a row is `svg`, and noted in the render log.
figure_format <- function(id) {
  formats <- .figure_env$formats
  if (is.null(id) || !length(formats)) return("svg")
  hits <- names(formats)[startsWith(id, names(formats))]
  if (!length(hits)) {
    note_figure(paste0("figure checklist: no row for figure id '", id, "'; drawn as svg ",
                       "(add it to presets/figure_formats.csv)"))
    return("svg")
  }
  formats[[hits[which.max(nchar(hits))]]]
}

#' A message in the render log, once per text.
note_figure <- function(text) {
  if (text %in% .figure_env$noted) return(invisible())
  .figure_env$noted <- c(.figure_env$noted, text)
  message(text)
  invisible()
}

#' Resolution of a figure's image layers: the checklist's `dpi` for it, or
#' figure_dpi (at least 300).
figure_dpi_of <- function(id) {
  row <- if (!is.null(id)) checklist_row(id, names(.figure_env$dpis))
  if (!is.null(row)) return(.figure_env$dpis[[row]])
  max(300, as.numeric(.figure_env$settings$figure_dpi %||% 300))
}

#' The figure as the checklist wants it: dense layers or every data layer
#' rasterised for `png` / `png-all`, as it is for `svg`.
apply_figure_format <- function(p, id) {
  format <- figure_format(id)
  if (!format %in% c("png", "png-all")) return(p)
  rasterise_plot(p, dpi = figure_dpi_of(id), all = identical(format, "png-all"))
}

#' Print a figure the report's way.
#'
#' The caption is taken off the plot and written under it as text; in the
#' vector-with-raster-data mode the data layers are rasterised first. `id`
#' names the figure in the checklist; by default it is the chunk label.
#' Must be called from a chunk with `results='asis'`.
#'
#' `cache = TRUE`, with `p` written as a call `plot_x(...)`: the drawn figure
#' is kept in the report cache and a later render shows it without calling
#' `plot_x` at all (show_fig_cached(), R/08-cache.R).
show_fig <- function(p, id = NULL, cache = FALSE) {
  id <- id %||% knitr::opts_current$get("label")
  .figure_env$shown <- union(.figure_env$shown, knitr::opts_current$get("label"))
  if (isTRUE(cache) && figure_cache_enabled()) {
    call <- substitute(p)
    if (is.call(call)) return(show_fig_cached(call, parent.frame(), id))
  }
  if (is.null(p)) return(invisible())
  caption <- NULL
  if (inherits(p, "ggplot")) {
    p <- order_samples_in_plot(p)
    caption <- plot_caption(p)
    p <- drop_caption(p)
    vector <- !isTRUE(as.logical(.figure_env$settings$rasterize_plots))
    if (vector) p <- apply_figure_format(p, id)
  }
  print(p)
  if (length(caption) && nzchar(caption)) cat(caption_html(caption))
  invisible()
}

#' Every caption on a plot: a patchwork's own annotation and each panel's.
#' A plot built with its caption kept aside (attribute "caption", see
#' plot_library_saturation()) contributes that one.
plot_caption <- function(p) {
  caps <- character()
  kept <- attr(p, "caption")
  if (is.character(kept)) caps <- c(caps, kept)
  if (inherits(p, "patchwork")) {
    ann <- p$patches$annotation$caption
    for (sub in patchwork_panels(p)) caps <- c(caps, plot_caption(sub))
    caps <- c(caps, if (is.character(ann)) ann)
  }
  own <- p$labels$caption
  caps <- c(if (is.character(own)) own, caps)
  caps <- caps[nzchar(trimws(caps))]
  paste(unique(caps), collapse = "\n\n")
}

patchwork_panels <- function(p) {
  if (!inherits(p, "patchwork")) return(list())
  p$patches$plots
}

drop_caption <- function(p) {
  if (inherits(p, "patchwork")) {
    for (i in seq_along(p$patches$plots)) {
      p$patches$plots[[i]] <- drop_caption(p$patches$plots[[i]])
    }
    p <- p + patchwork::plot_annotation(caption = NULL)
  }
  if (!is.null(p$labels$caption)) p <- p + ggplot2::labs(caption = NULL)
  p
}

#' The layers that are rasterised in a figure marked `png`: the ones drawn
#' once per data row, which is what makes a vector file large. Points (also
#' jitter and beeswarm, which are points), tiles, rasters and rectangles
#' (coverage bins, heatmap cells). Violins, boxplots, lines, ribbons, areas
#' and text stay vectors: there are few of them, and as pixels they look soft.
RASTER_GEOMS <- c("GeomPoint", "GeomTile", "GeomRaster", "GeomRect")

#' Layers that stay vectors also in a `png-all` figure: text, and the
#' reference lines drawn across a panel.
VECTOR_GEOMS <- c("GeomText", "GeomLabel", "GeomHline", "GeomVline", "GeomAbline")

#' Rasterise the dense layers of a ggplot (and of every panel of a patchwork);
#' `all`: every data layer but text and reference lines. A plot ggrastr cannot
#' handle is left as vectors rather than failing the report.
rasterise_plot <- function(p, dpi = 300, all = FALSE) {
  if (inherits(p, "patchwork")) {
    for (i in seq_along(p$patches$plots)) {
      p$patches$plots[[i]] <- rasterise_plot(p$patches$plots[[i]], dpi, all)
    }
  }
  if (!length(p$layers)) return(p)
  dense <- function(l) if (all) !inherits(l$geom, VECTOR_GEOMS) else inherits(l$geom, RASTER_GEOMS)
  tryCatch({
    p$layers <- lapply(p$layers, function(l) if (dense(l)) ggrastr::rasterise(l, dpi = dpi) else l)
    p
  }, error = function(e) p)
}

#' A data frame as a compact HTML table, for an asis chunk. Cells never wrap
#' -- long sample names and headers made pandoc's pipe tables break every
#' cell over two or three lines -- and a table wider than the page scrolls
#' sideways inside its own box. The caption is part of the table, so pandoc
#' cannot attach it to a neighbouring one.
report_table <- function(df, align = NULL, caption = NULL) {
  if (is.null(df) || !nrow(df)) return(invisible())
  if ("sample" %in% names(df)) df$sample <- sample_label(df$sample)
  html <- knitr::kable(df, format = "html", row.names = FALSE, align = align,
                       caption = caption, table.attr = "class=\"table table-condensed report-table\"")
  cat("\n\n```{=html}\n<div class=\"report-table-wrap\">\n", html, "\n</div>\n```\n\n", sep = "")
  invisible()
}

#' A caption as HTML under its figure. Hard line breaks from wrap_text() and
#' pad_caption() are undone, since the browser wraps the text itself. A block
#' of lines laid out in columns (two or more spaces between them) becomes an
#' HTML table: its first line is the header, every cell right-aligned.
caption_html <- function(caption) {
  lines <- strsplit(caption, "\n", fixed = TRUE)[[1]]
  blocks <- split(lines, cumsum(!nzchar(trimws(lines))))
  body <- vapply(blocks, function(b) {
    b <- b[nzchar(trimws(b))]
    if (!length(b)) return("")
    if (sum(grepl("\\S {2,}\\S", b)) >= 2) return(caption_table(b))
    paste0("<p class=\"figure-caption\">", html_escape(trimws(paste(trimws(b), collapse = " "))),
           "</p>")
  }, "")
  paste0("\n\n```{=html}\n<div class=\"figure-caption\">", paste(body[nzchar(body)], collapse = ""),
         "</div>\n```\n\n")
}

html_escape <- function(x) {
  gsub(">", "&gt;", gsub("<", "&lt;", gsub("&", "&amp;", x, fixed = TRUE), fixed = TRUE),
       fixed = TRUE)
}

#' Column-aligned caption lines as a table. Columns are split at runs of two
#' or more spaces; a line that starts with spaces has an empty first cell
#' (the corner of a header row).
caption_table <- function(lines) {
  lines <- sub("\\s+$", "", lines)
  cells <- lapply(lines, function(l) strsplit(l, " {2,}")[[1]])
  width <- max(lengths(cells))
  cells <- lapply(cells, function(x) c(x, rep("", width - length(x))))
  row <- function(x, tag) paste0("<tr>", paste0("<", tag, ">", html_escape(trimws(x)), "</", tag, ">",
                                               collapse = ""), "</tr>")
  paste0("<table class=\"caption-table\"><thead>", row(cells[[1]], "th"), "</thead><tbody>",
         paste(vapply(cells[-1], row, "", tag = "td"), collapse = ""), "</tbody></table>")
}

#' Inline an svglite file in the page.
#'
#' Inline rather than an <img>: only then is its text part of the page. Ids
#' (clip paths, embedded images) are made unique per figure, because a figure
#' in a hidden tab would otherwise own the definition a visible one points at,
#' and some browsers do not draw references into a hidden SVG.
#'
#' An inline SVG is not an image to the browser: it has no "Open image in new
#' tab" or "Save image as", and a right-click on a rasterised layer offered
#' just that layer. Each figure therefore carries its own buttons (Open, SVG,
#' PNG; see figure_css()) that export the whole figure, text included.
inline_svg <- function(path, name = NULL) {
  svg <- readLines(path, warn = FALSE, encoding = "UTF-8")
  svg <- svg[!grepl("^<\\?xml", svg) & nzchar(trimws(svg))]
  svg <- paste(svg, collapse = "\n")
  .figure_env$counter <- .figure_env$counter + 1L
  prefix <- sprintf("f%d-", .figure_env$counter)
  svg <- gsub("id='", paste0("id='", prefix), svg, fixed = TRUE)
  svg <- gsub("url(#", paste0("url(#", prefix), svg, fixed = TRUE)
  svg <- gsub("href='#", paste0("href='#", prefix), svg, fixed = TRUE)
  # Helvetica first, then its metric twins. Unquoted: svglite's style
  # attributes are single-quoted, and pandoc may re-quote them, so no quote of
  # either kind can appear inside (a multi-word family name is valid CSS
  # unquoted).
  svg <- gsub("font-family: \"Liberation Sans\"",
              "font-family: Helvetica, Arial, Liberation Sans, sans-serif", svg, fixed = TRUE)
  svg <- gsub("font-family: \"Liberation Mono\"",
              "font-family: Menlo, Consolas, Liberation Mono, monospace", svg, fixed = TRUE)
  # Embedded raster layers are smoothed by the browser like any image, and a
  # click on one reaches the figure rather than offering the bare layer.
  svg <- gsub("<image ", "<image style='pointer-events:none' ", svg, fixed = TRUE)
  # svglite marks a non-interpolated raster `pixelated`, which the browser
  # honours by nearest-neighbour scaling: at 300 dpi drawn at screen size that
  # drops pixels and gives the jagged look. Smooth scaling averages them.
  svg <- gsub(" image-rendering=['\"]pixelated['\"]", "", svg)
  name <- gsub("[^A-Za-z0-9._-]+", "_", name %||% sprintf("figure-%d", .figure_env$counter))
  paste0("\n\n```{=html}\n<div class=\"svg-figure\" data-name=\"", name, "\">",
         "<div class=\"fig-tools\"><button type=\"button\" data-act=\"open\" title=\"Open the figure in a new tab\">Open</button>",
         "<button type=\"button\" data-act=\"svg\" title=\"Download as SVG (vector, text editable)\">SVG</button>",
         "<button type=\"button\" data-act=\"png\" title=\"Download as PNG (2x)\">PNG</button></div>\n",
         svg, "\n</div>\n```\n\n")
}

#' CSS and script for inlined figures and their captions, emitted once at the
#' top of the report.
figure_css <- function() {
  cat("\n\n```{=html}\n<style>\n", FIGURE_CSS, "</style>\n<script>\n", FIGURE_JS,
      "</script>\n```\n\n", sep = "")
}

FIGURE_CSS <- '
.svg-figure { position: relative; text-align: center; margin: 0.6em 0 0 0; line-height: 0; }
.svg-figure svg { max-width: 100%; height: auto; display: inline-block; vertical-align: top; }
.svg-figure svg text { font-family: Helvetica, Arial, "Liberation Sans", sans-serif; }
.fig-tools { position: absolute; top: 2px; right: 2px; opacity: 0; transition: opacity 0.15s; z-index: 2; line-height: 1.2; }
.svg-figure:hover .fig-tools, .fig-tools:focus-within { opacity: 1; }
.fig-tools button { font: 11px Helvetica, Arial, sans-serif; color: #333; background: rgba(255,255,255,0.92);
  border: 1px solid #bbb; border-radius: 3px; padding: 1px 6px; margin-left: 3px; cursor: pointer; }
.fig-tools button:hover { background: #eef6fb; border-color: #0EAFEC; }
div.figure-caption { color: #555; font-family: Helvetica, Arial, "Liberation Sans", sans-serif;
  font-size: 0.9em; max-width: 60em; margin: 0.15em auto 1.4em auto; }
div.figure-caption p { margin: 0 0 0.4em 0; }
table.caption-table { border-collapse: collapse; margin: 0.2em auto 0.4em auto; font-size: 0.95em; }
table.caption-table th, table.caption-table td { text-align: right; padding: 1px 0 1px 1.4em; border: none; }
table.caption-table th:first-child, table.caption-table td:first-child { padding-left: 0; }
table.caption-table thead th { font-weight: bold; border-bottom: 1px solid #ccc; }
div.report-table-wrap { overflow-x: auto; margin: 0.6em 0 0.3em 0; }
table.report-table { width: auto; margin: 0; }
table.report-table th, table.report-table td { white-space: nowrap; padding: 2px 12px 2px 0; }
table.report-table caption { caption-side: top; text-align: left; color: #555; padding: 0 0 0.3em 0; }
p.table-legend { color: #555; font-size: 0.9em; max-width: 60em; margin: 0.1em 0 1.2em 0; }
'

# Export of one figure: the inline <svg> serialised as a standalone file. Open
# shows it in a new tab at its own size; PNG draws it on a canvas at twice the
# screen size. Fonts in the exported file name Helvetica first, as on the page.
FIGURE_JS <- '
(function () {
  function standalone(svg) {
    var c = svg.cloneNode(true);
    c.setAttribute("xmlns", "http://www.w3.org/2000/svg");
    c.setAttribute("xmlns:xlink", "http://www.w3.org/1999/xlink");
    c.removeAttribute("style");
    return "<?xml version=\\"1.0\\" encoding=\\"UTF-8\\"?>\\n" + new XMLSerializer().serializeToString(c);
  }
  function fileName(fig, ext) {
    var t = (document.title || "report").replace(/[^A-Za-z0-9._-]+/g, "_").replace(/^_+|_+$/g, "");
    return t + "-" + (fig.getAttribute("data-name") || "figure") + "." + ext;
  }
  function save(url, name) {
    var a = document.createElement("a");
    a.href = url; a.download = name; document.body.appendChild(a); a.click(); a.remove();
  }
  // Trim the empty margins of a figure. A plot with a fixed aspect ratio
  // (plate maps, matrices) or a legend narrower than its row leaves white
  // space that the layout reserved, which pushed captions away from their
  // figures. Measured once the figure is on screen (a hidden tab has no
  // geometry), from every drawn element except the white background rects.
  function isBackground(el) {
    if (el.tagName.toLowerCase() !== "rect") return false;
    var st = (el.getAttribute("style") || "").replace(/\\s+/g, "").toLowerCase();
    var white = /fill:#ffffff/.test(st) || /fill:white/.test(st);
    var noStroke = /stroke:none/.test(st) || /stroke:#ffffff/.test(st) || !/stroke:/.test(st);
    return white && noStroke || el.getAttribute("width") === "100%";
  }
  function trim(svg) {
    if (svg.getAttribute("data-trimmed")) return;
    var box = svg.getBoundingClientRect();
    if (!box.width || !box.height) return;
    var vb = svg.viewBox.baseVal;
    if (!vb || !vb.width) return;
    var k = vb.width / box.width;
    var x0 = Infinity, y0 = Infinity, x1 = -Infinity, y1 = -Infinity;
    // An element is only drawn inside its clip path (an abline runs far past
    // its panel), so its extent is cut to the clip rectangle.
    var clips = {};
    svg.querySelectorAll("clipPath").forEach(function (c) {
      var r = c.querySelector("rect");
      if (!r) return;
      var x = parseFloat(r.getAttribute("x")), y = parseFloat(r.getAttribute("y"));
      clips[c.id] = {left: box.left + (x - vb.x) / k, top: box.top + (y - vb.y) / k,
                     right: box.left + (x + parseFloat(r.getAttribute("width")) - vb.x) / k,
                     bottom: box.top + (y + parseFloat(r.getAttribute("height")) - vb.y) / k};
    });
    svg.querySelectorAll("text, path, polyline, polygon, line, circle, image, rect").forEach(function (el) {
      if (el.closest("defs, clipPath") || isBackground(el)) return;
      var r = el.getBoundingClientRect();
      if (!r.width && !r.height) return;
      var l = r.left, t = r.top, rt = r.right, b = r.bottom;
      var g = el.closest("[clip-path]");
      var m = g && /url\\(#([^)]+)\\)/.exec(g.getAttribute("clip-path"));
      var c = m && clips[m[1]];
      if (c) { l = Math.max(l, c.left); t = Math.max(t, c.top); rt = Math.min(rt, c.right); b = Math.min(b, c.bottom); }
      if (rt < l || b < t) return;
      x0 = Math.min(x0, l); y0 = Math.min(y0, t);
      x1 = Math.max(x1, rt); y1 = Math.max(y1, b);
    });
    svg.setAttribute("data-trimmed", "1");
    if (!isFinite(x0)) return;
    var pad = 6;
    var nx = Math.max(vb.x, vb.x + (x0 - box.left) * k - pad), ny = Math.max(vb.y, vb.y + (y0 - box.top) * k - pad);
    var nx1 = Math.min(vb.x + vb.width, vb.x + (x1 - box.left) * k + pad);
    var ny1 = Math.min(vb.y + vb.height, vb.y + (y1 - box.top) * k + pad);
    var nw = nx1 - nx, nh = ny1 - ny;
    if (nw * nh > 0.97 * vb.width * vb.height) return;
    svg.setAttribute("viewBox", [nx, ny, nw, nh].map(function (v) { return v.toFixed(2); }).join(" "));
    svg.setAttribute("width", nw.toFixed(2) + "pt");
    svg.setAttribute("height", nh.toFixed(2) + "pt");
  }
  function watch() {
    var svgs = document.querySelectorAll(".svg-figure > svg");
    if (!("IntersectionObserver" in window)) { svgs.forEach(trim); return; }
    var io = new IntersectionObserver(function (entries) {
      entries.forEach(function (en) { if (en.isIntersecting) { trim(en.target); io.unobserve(en.target); } });
    });
    svgs.forEach(function (s) { io.observe(s); });
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", watch); else watch();

  document.addEventListener("click", function (e) {
    var b = e.target.closest ? e.target.closest(".fig-tools button") : null;
    if (!b) return;
    e.preventDefault();
    var fig = b.closest(".svg-figure"), svg = fig.querySelector("svg");
    var url = URL.createObjectURL(new Blob([standalone(svg)], {type: "image/svg+xml"}));
    setTimeout(function () { URL.revokeObjectURL(url); }, 120000);
    var act = b.getAttribute("data-act");
    if (act === "open") { window.open(url, "_blank"); return; }
    if (act === "svg") { save(url, fileName(fig, "svg")); return; }
    var vb = svg.viewBox && svg.viewBox.baseVal;
    var w = (vb && vb.width) ? vb.width * 4 / 3 : svg.getBoundingClientRect().width;
    var h = (vb && vb.height) ? vb.height * 4 / 3 : svg.getBoundingClientRect().height;
    var img = new Image();
    img.onload = function () {
      var canvas = document.createElement("canvas");
      canvas.width = Math.round(w * 2); canvas.height = Math.round(h * 2);
      var ctx = canvas.getContext("2d");
      ctx.fillStyle = "#ffffff"; ctx.fillRect(0, 0, canvas.width, canvas.height);
      ctx.drawImage(img, 0, 0, canvas.width, canvas.height);
      canvas.toBlob(function (blob) {
        var png = URL.createObjectURL(blob);
        save(png, fileName(fig, "png"));
        setTimeout(function () { URL.revokeObjectURL(png); }, 120000);
      }, "image/png");
    };
    img.src = url;
  });
})();
'
