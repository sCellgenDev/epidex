# The QC report

Downstream reports for the `epidex` output, made by the scripts in the
pipeline's `notebooks/` directory. One parameterised template
renders one self-contained HTML per reference in a run, and adapts to what the
run contains: bulk or single-cell, one reference or several, with or without a
transcriptome library.

```
notebooks/
render.R                        render one report per reference
prep.R                          the pipeline's REPORT_PREP tasks (report data, during the run)
epidex_report.Rmd                the template
settings.example.yml            every setting, documented
reference_presets_template.csv  optional reference data, documented
presets/figure_formats.csv      the figure checklist (format and dpi per figure)
presets/*.csv                   other presets files are site data, not part of the repository
tools/                          optional helpers, not run by the pipeline:
  combine_runs.py   several single-cell runs as one results directory
  relabel_run.py    a results directory under another experiment name
  duplet_review.R   the duplet section's views for one run, outside the report
R/                              the code the template calls
  00-theme.R        theming presets, palettes, axis helpers
  02-figures.R      how each figure is written into the report (SVG, PNG layers)
  05-settings.R     defaults, settings file, parameter overrides
  08-cache.R        the report cache under <run_dir>/report_cache/
  10-io.R           readers for everything the pipeline publishes
  20-sankey.R       sankeys: cDNA read fate, cis rescue, and the fallback for
                    runs without a read-fate table
  22-fate.R         read fate as stage blocks, in ligations
  30-reads.R        read structure and base composition, from FASTQ
  35-chemistry.R    cut-site distance and restriction motif
  40-stats.R        demultiplexing, saturation, fragment lengths, epitopes
  50-cells.R        cell calling, per-cell statistics, plate layout
  55-duplets.R      duplets: co-travelling barcodes, expected and flagged duplets
  60-tracks.R       genome browser tracks
  70-matrices.R     single-cell signal over a region
  80-reference.R    reference presets, FRiP, correlation, the container helper
  85-tornado.R      tornado plots (deepTools matrices, ggplot drawing)
  90-nav.R          the floating table of contents
```

## Running one

```bash
cp notebooks/settings.example.yml my-run.yml   # edit run_dir, gtf, pipeline_dir
Rscript notebooks/render.R --settings my-run.yml
```

Without a settings file, the run directory alone is enough:

```bash
Rscript notebooks/render.R --run-dir <results>
```

Reports land in `<run_dir>/report/` as `<experiment>-<genome>.html`, or
wherever `--out-dir` says. The cell call of each report (every barcode, its
counts and whether it is a cell) goes to `<run_dir>/statistics/` as
`<experiment>-<genome>.cells.tsv.gz`, or wherever `--stats-dir` says -- never
beside the HTML. `--genome hg38` renders one reference instead of all of them.

R and every package the reports load are in the pipeline image:
`apptainer exec epidex-<version>.sif Rscript notebooks/render.R ...`. The
pipeline renders the reports itself at the end of a run when `make_report` is
on (off by default; set it in the workbook's Report sheet).

To render again from a workbook, with its Report sheet's settings:

```bash
epidex report EXP001_config.xlsx --outdir <results>
epidex report EXP001_config.xlsx --gtf /refs/mm10/genes.gtf.gz   # a setting for this render only
```

A Report sheet setting given as `--<setting> VALUE` overrides the sheet for
that render; the workbook is not changed (see [Running](running.md#epidex-report)).

With the Site sheet's profile `slurm` this submits one Slurm job (sized by
`report_cpus`, `report_memory`, `report_time`); `--local` renders on the
current machine instead.

Every figure has Open / SVG / PNG buttons (top right, on hover): the figures
are inline SVG so their text is selectable, which also means the browser's own
"Open image" does not apply to them.

The report's duplet section has the co-travelling link test (per round, and
the flagged links themselves), a per-sample table of expected and flagged
duplets, and a barcode-flow sankey per sample (Round 1 -> Round 2 -> Round 3,
its called cells only, co-travelling links in red; the background barcodes the
test also counted are given in the caption). `tools/duplet_review.R` writes those views
and a few more (Round 1 x Round 2 heatmaps, the link test scatter, the
per-cell flags) for one run outside the report, for review.

## What adapts to what

| The run has | The report |
|---|---|
| several references | one HTML per reference, from the same template |
| a bulk library | terminal-tag panels instead of the per-cell ones; FRiP per sample from its split BAM instead of per cell |
| several libraries in one experiment (bulk: one FASTQ pair per sample, `<experiment>__<sample>`) | one report for the experiment; library-level sections (adapters, demultiplexing, saturation, fragment lengths, read fate, epitope pairing, mate topology) get a tab per sample, the rest is drawn across all samples |
| samples whose DPM-to-antibody map differs (e.g. several DPMs on one antibody in one sample, single DPMs in another) | the antibody panel as one column per sample; every target its own epitope everywhere |
| a transcriptome library | a transcriptome chapter |
| `rescue_cis_ties` on | a cis-rescue panel |
| no GTF configured | no browser tracks |
| no FASTQ configured | no read-structure or base-composition panels |
| more than one ligation view | one tab per view in the tracks, correlation, FRiP and tornado sections |
| no reference presets | correlation between its own tracks only; no FRiP, reference tracks or tornado plots |

Nothing is a hard requirement except the run directory itself: a section whose
input is absent says so and the render continues.

## Reference comparisons

The last chapter compares the run with itself and with published data, one tab
per ligation view the run produced:

- **Correlation**, always: Pearson correlation between the run's bigWigs,
  plus any reference tracks and a panel of each sample's correlation to them.
- **FRiP**, where a preset row asks for it: per-cell fraction of fragments in
  each peak set, with the median's log2 enrichment over the genome fraction
  the peaks cover and the published reference's own read-based FRiP. Reads
  the fragment files, or the split BAMs where those are empty (single-end
  read modes). A bulk run has one read-based FRiP per sample and epitope,
  counted from its split BAM exactly as the reference's is.

A preset row's `sample` is matched against each sample's name or its cell
type. `cell_types` in the settings gives the types: one name for every sample
(`cell_types: mESCs`) or a map (`{H3K27me3-2nd: mESCs}`), so the mESC
references apply to samples named after their antibody rather than "mESCs".
- **Tornado plots**, where a preset row supplies a region set: every track
  against every region set, with two tabs per ligation view. **summary** is
  a grid of square panels, region sets as rows and epitopes as columns
  (`tornado_rows` transposes it), one line per sample, one y axis per region
  set, using `tornado_summary` (`tmean5`, the mean once the top 5% of regions
  per bin are dropped, by default; or sum, mean, median, a percentile such as
  `p90`). **heatmaps** has one figure per epitope, region sets by tracks, one
  row per region; all figures of a view share one panel grid, so heatmap
  panels display at the summary's size. Each region set has its own window (`anchor`, `flank`,
  `body`, `bin` in the presets); `tornado_max_regions` caps the rows per set
  (0 = all, settable per genome). Strand is honoured. Sample tracks are
  rebuilt from the split BAMs at `tornado_bin_size` with deepTools, since the
  pipeline's 10 kb bigWigs are too coarse around a peak. `tornado_engine`
  picks how the matrices are computed: `epidex` (the default; from the
  bigWigs' intervals, seconds per matrix) or `deepTools` (computeMatrix,
  minutes per matrix on wide windows); both give the same numbers.

All reference data comes from one presets CSV (`reference_presets` in the
settings; columns in `notebooks/reference_presets_template.csv`). Rows are
keyed on genome and optionally on sample, so one file serves a run where a
mouse ESC reference belongs to the mESCs sample only and a set of human genome
features to every hg38 sample. A presets file is site data -- it names files
on your storage -- so it lives outside the repository or untracked in
`notebooks/presets/`. Its BED files may be plain, gzipped (`.bed.gz`, bgzip
included) or a `.zip` holding one `.bed`, as downloaded. An example of what
one covers:

| Genome, sample | FRiP | Reference tracks | Tornado region sets |
|---|---|---|---|
| mm10, mESCs | ENCODE peaks per epitope, chromHMM domains, expressed genes | ENCODE, 10 kb | ENCODE peaks per epitope, expressed genes |
| hg38, every sample | none | none | housekeeping TSSs and transcripts, Roadmap heterochromatin |
| mm10, other samples | none (no mm10 references yet) | none | none |

deepTools and samtools run from the pipeline's own container (the image named
in the run's `params.json`, or `container_image`), so the R environment does
not need them.

## Sample order and names

Samples appear in one order throughout the report: axes, facets, legends,
tabs, tables, tracks and the colours (the first sample gets the first colour).
By default that is the workbook's order: a plate's samples by their first well
(A1, A2, ..., A12, B1, ...), a side-by-side workbook's sample columns left to
right. `epidex run` and `epidex report` pass it on; a report rendered with
`render.R` directly takes the plate order from the run's adapter config, and
sorts by name when there is none.

`sample_order` on the Report sheet changes it, and can give a sample a display
name for the report. The outputs keep their names, so nothing is rerun:

```bash
epidex report EXP001_config.xlsx --sample_order "Old-Cells-Old-Ab=old cells old Ab, New-Cells-New-Ab"
```

- Entries are comma separated, first to last; `name=label` shows the label
  instead of the name. A label cannot contain a comma or a semicolon.
- Samples not named follow in the workbook's order; the unassigned population
  stays last.
- A name the run does not have is a warning in `report/render.log` and is
  ignored; so is a label that would name two samples (or another sample's
  name), and those samples keep their own names.
- To keep it for later renders, put it on the sheet:
  `epidex workbook EXP001_config.xlsx --set sample_order="..."`.

Figures are drawn again after a change; tornado and matrix data are not
recomputed.

`theme_preset` selects one of `report` (default), `presentation` (larger text)
or `print` (small, publication density). The preset drives every panel,
including the ComplexHeatmap ones. Add a preset by adding a list to
`MABID_THEME_PRESETS` in `R/00-theme.R`.

Epitope colours are fixed in `EPITOPE_PALETTE` and are the same across every
report, so a mark is one colour everywhere. QC categories and ligation views
have their own fixed palettes for the same reason.

Figures render at 300 dpi by default (`figure_dpi`).

## Plotting packages

Everything is ggplot2 plus ComplexHeatmap. Gviz, plotgardener, ggsankey,
ggalluvial, ggseqlogo and profileplyr are all gone:

- **tracks** are a ggplot function (`R/60-tracks.R`) over the pipeline's
  bigWigs, with a gene model read from the GTF. Regions may be given as
  coordinates or as gene symbols with a flank.
- **read fate** is drawn as stage blocks (`R/22-fate.R`) from the pipeline's
  read-fate table: one column per stage (demultiplex, alignment, motif,
  topology in paired-end mode, deduplication), block heights in ligations,
  what each stage passes on at the bottom so the survivors line up. Lost
  ligations are black, ones kept only by a setting (one DPM with
  `allow_one_dpm`, rescued cis pairs) grey; a second tab splits the kept
  blocks by epitope. A run without the table (`make_readstats false`) gets
  the sankey instead.
- **the sankey** is laid out explicitly (`R/20-sankey.R`) so node heights are
  proportional to flow and a stream that ends -- unmapped reads have no QC
  outcome -- is not carried to the last stage. The same layout draws the
  cis-rescue funnel, which is a flow rather than a set of independent bars.
- **sequence logos** are replaced by per-position base composition, which is
  what `method = "probability"` drew anyway and stays legible at report width.
- **tornado plots** are deepTools matrices drawn with ggplot, which replaces
  both profileplyr and the old `.npz` matrices. Panels are fixed in inches and
  the y labels padded to one width, so figures keep their place between tabs.
- **heatmaps and the single-cell matrices** are ComplexHeatmap, which is what
  it is for.

## What the pipeline does not publish yet

What the reports still work around ([Open items](dev/open.md) has the full
list): unresolved reference paths
in `params.json`, a saturation key that ignores the read mode, and fragment
lengths and cis/trans pairs per sample.

## Caches

Parsed gene models are cached as RDS under `~/.cache/mabid-reports` keyed on
the GTF's path, size and mtime -- parsing a mammalian GTF is about a minute and
a multi-reference run renders several reports. Set `MABID_CACHE_DIR` to move it.

Derived data go to `<run_dir>/report_cache` (R/08-cache.R): tornado tracks
and matrices, FRiP counts, correlation bins, the tracks' and cell matrices'
region reads and the tornado figures' data. Keys are made from the input
files' content (name, size, first and last MB) plus the settings each piece
reads, so a re-run pipeline invalidates them, and a settings change only what
it touches. The pipeline fills most of it during the run (`prep.R`, its
REPORT_PREP tasks); after a successful render it removes `report_cache/tornado/`
(the large tornado tracks and matrices) unless `keep_intermediates`, and keeps
`sections/` and `figures/` for re-renders. A render without them computes what
it needs itself.

The drawn figures are cached there too (`report_cache/figures/`): the
tornado summaries and heatmaps, the FRiP panels and the barcode-flow sankeys,
the figures that take most of a re-render's time. A figure is keyed by its
plotting function, the values of its arguments, its size, the theme and a hash
of the R/ code, so any change to its data, settings or the code draws it
again. `cache_figures: false` turns it off. The tornado data enter a figure's
key by their own key (their input files' content and the tornado settings,
`tornado_view()`), not their values: an unchanged re-render takes every
tornado figure from the cache without reading or rebuilding the tornado data,
also after `report_cache/tornado/` was removed. A tornado figure that has to
be drawn again rebuilds its data from the split BAMs.

## Figure formats

`presets/figure_formats.csv` is the checklist of every figure: `svg` (all
vector), `png` (points, tiles and rectangles as one image inside the SVG) or
`png-all` (every data layer as the image, only text, axes and legends vector),
and an optional `dpi` for the image layers (default `figure_dpi`, at least
300). Each figure is in the HTML once, as an SVG; the PNG button under a figure
rasterises it in the browser. A figure id without a row is drawn as `svg` and
named in the render log, as is a figure drawn outside `show_fig()`.

## Barcodes

Round tags are numbers (`119` is Round 1 tag 19); the reports name them by
their plate well, A1 to H12 row by row (`119` is Round 1 B7), using the
run's Round 1 WELL map where it has one (R/10-io.R `tag_well()`). A results
directory made by a pipeline before epidex 0.3.0, whose tags had names, is not
read: the report stops and asks for the run to be processed again.

## Container binds

Outside the image, deepTools and samtools run from the pipeline image. The
report binds the top-level directory of every path such a command uses
(before and after resolving symlinks) and the working directory;
`container_binds` adds more.
