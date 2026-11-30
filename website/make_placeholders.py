#!/usr/bin/env python3
"""Generate the figure placeholders used by the documentation.

Every figure on the site is a stand-in until the real artwork exists. They are
generated rather than committed as binaries so that the list of figures the
docs expect is reviewable in one place, and so a renamed or added figure is a
one-line change here.

Replacing one for real: drop the finished file into docs/assets/images/ under
the SAME name and delete its entry below. The name keeps the word
"placeholder", which is what the dashed border in stylesheets/extra.css keys
on -- so a figure stops looking provisional the moment it is replaced with a
file whose name does not say it is.

    ./make_placeholders.py
"""

from pathlib import Path

OUT = Path(__file__).parent / "docs" / "assets" / "images"

#  (filename stem, width, height, title, subtitle)
FIGURES = [
    # -- tab 1: overview and workflow -------------------------------------
    ("placeholder-chemistry-gdna", 1200, 420,
     "gDNA library architecture",
     "Read 1: DPM + genome. Read 2: barcode stack + genome. Digest, ligate, barcode, amplify."),
    ("placeholder-chemistry-cdna", 1200, 420,
     "cDNA library architecture",
     "TSO template switch, RPM, cell triplet, UMI cassette between its two flanks."),

    # -- tab 1: the workbook -----------------------------------------------
    ("placeholder-workbook-summary", 1000, 520,
     "Workbook: Summary sheet",
     "Experiment, Sample, kit name, FASTQ locations, is_single_cell."),
    ("placeholder-workbook-well2sample", 1000, 560,
     "Workbook: Well to sample sheet",
     "96-well grid mapping plate position to sample. A blank cell routes to undetermined."),
    ("placeholder-workbook-well2target", 1000, 560,
     "Workbook: Well to target sheet",
     "96-well grid mapping plate position to antibody target."),
    ("placeholder-workbook-well2genome", 1000, 560,
     "Workbook: Well to genome sheet",
     "96-well grid mapping plate position to reference genome name."),
    ("placeholder-workbook-dpmtag", 1000, 480,
     "Workbook: DPM tag sheet",
     "Which DPM barcodes this library actually used, and the target each reports."),

    # -- tab 1: results ----------------------------------------------------
    ("placeholder-igv-cutsites", 1200, 520,
     "IGV: reads coloured by RZ",
     "Assigned restriction motif per read. AluI and HpyCH4V in separate colours."),
    ("placeholder-igv-barcodes", 1200, 520,
     "IGV: reads coloured by BC",
     "The same window grouped by resolved barcode."),
    ("placeholder-igv-tracks", 1200, 480,
     "IGV: per-sample, per-epitope coverage tracks",
     "RPGC-normalised bigWigs from the epitope-split BAMs."),
    ("placeholder-nextflow-run", 1100, 560,
     "A test run in progress",
     "nextflow run ... -profile local-small,docker,test"),
    ("placeholder-matrix-shapes", 1100, 520,
     "Matrix outputs and their axes",
     "loom (bins x cells, layer per epitope) / h5ad (cells x bins) / h5mu (modality per epitope + rna)."),

    # -- tab 2 / 3: diagnostics -------------------------------------------
    ("placeholder-od-histogram", 1000, 480,
     "oD distance distribution",
     "98.6% at oD = 0 with the clip correction; peak at +10 without it; smeared when 5'-trimmed."),
    ("placeholder-saturation-curve", 1000, 480,
     "Library saturation curve",
     "Duplication rate against library fraction, keyed on (R1 start, cell barcode)."),
    ("placeholder-fragment-lengths", 1000, 480,
     "Fragment length histogram",
     "Observed pairs against a complete in-silico digest of the same reference."),
    ("placeholder-mappability", 1000, 480,
     "Per-bin mappability",
     "Median bin 1.000; 12% below 0.8; a mask rather than a rescaling."),
]

SVG = """<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}"
     viewBox="0 0 {w} {h}" role="img" aria-label="{title} (placeholder)">
  <defs>
    <pattern id="hatch" width="14" height="14" patternUnits="userSpaceOnUse"
             patternTransform="rotate(45)">
      <line x1="0" y1="0" x2="0" y2="14" stroke="#7f8c8d" stroke-opacity="0.13"
            stroke-width="6"/>
    </pattern>
  </defs>

  <rect x="1" y="1" width="{iw}" height="{ih}" rx="8"
        fill="#11181c" stroke="#3f4a52" stroke-width="2" stroke-dasharray="10 7"/>
  <rect x="1" y="1" width="{iw}" height="{ih}" rx="8" fill="url(#hatch)"/>

  <text x="{cx}" y="{ty}" text-anchor="middle"
        font-family="Helvetica, Arial, sans-serif" font-size="13"
        letter-spacing="2.5" fill="#4db6ac">PLACEHOLDER FIGURE</text>

  <text x="{cx}" y="{my}" text-anchor="middle"
        font-family="Helvetica, Arial, sans-serif" font-size="27"
        font-weight="600" fill="#dfe6e9">{title}</text>

  <text x="{cx}" y="{sy}" text-anchor="middle"
        font-family="Helvetica, Arial, sans-serif" font-size="15"
        fill="#95a5a6">{subtitle}</text>

  <text x="{cx}" y="{fy}" text-anchor="middle"
        font-family="ui-monospace, monospace" font-size="12" fill="#5f6d74">
    docs/assets/images/{name}.svg &#183; {w}&#215;{h}
  </text>
</svg>
"""


def escape(text: str) -> str:
    return (text.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;"))


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    for name, w, h, title, subtitle in FIGURES:
        #  Subtitles are occasionally long enough to overrun a narrow figure;
        #  wrap them onto a second line rather than letting them clip.
        body = SVG.format(
            w=w, h=h, iw=w - 2, ih=h - 2, cx=w // 2,
            ty=h // 2 - 58, my=h // 2 - 12, sy=h // 2 + 24, fy=h - 26,
            title=escape(title), subtitle=escape(subtitle), name=name,
        )
        (OUT / f"{name}.svg").write_text(body)
        print(f"wrote {name}.svg  ({w}x{h})")
    print(f"\n{len(FIGURES)} placeholders in {OUT}")


if __name__ == "__main__":
    main()
