#!/usr/bin/env python3
"""Draw the workflow "metro map" into includes/workflow-diagram.svg.

The pages include the SVG inline (pymdownx.snippets), so its colours come
from the theme's CSS variables and follow the light/dark switch; the classes
are styled in docs/stylesheets/extra.css (section "Workflow diagram").

Each line is one modality. A station on a line means that line's reads go
through the step; a line passing a column without a station skips it. Between
"Split into chunks" and "Rank duplicates" each line runs as three thin
tracks: those steps run once per chunk, in parallel. Ranking, the epitope split
and the statistics then run once per range of the library, also in parallel,
and nothing merges the library into one BAM; the tagged BAM is opt-in.

    python3 make_workflow_diagram.py                 # writes the include
    python3 make_workflow_diagram.py --preview DIR   # also light/dark PNGs (needs cairosvg)
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "includes" / "workflow-diagram.svg"

W, H = 1040, 470
G, C = 150, 280            # y of the gDNA and cDNA lines
M = (G + C) // 2           # where they meet
D = 12                     # offset of the chunk tracks
BOX_X, BOX_W = 12, 104     # input boxes

# column x -> (name, on gDNA, on cDNA, optional, published output under the line)
SPLIT_X, MERGE_X = 168, 578
COLUMNS = [
    (218, "Demultiplex",       True,  True,  False, None),
    (278, "Split by genome",   True,  True,  True,  None),
    (338, "Trim",              True,  True,  False, None),
    (398, "Align",             True,  True,  False, None),
    (458, "Cis rescue",        True,  False, True,  None),
    (518, "Tag",               True,  True,  False, None),
]
AFTER = [
    (648, "Split by epitope",  True,  True,  False, ("split", "BAMs")),
    (708, "Coverage",          True,  True,  False, ("bigWig",)),
    (768, "Fragments",         True,  False, False, ("fragments",)),
    (828, "Matrices",          True,  True,  False, ("h5ad", "loom")),
]
MUDATA_X, REPORT_X = 908, 976

SHAPES = []


def add(s: str) -> None:
    SHAPES.append(s)


def line(x1, y1, x2, y2, cls):
    add(f'<line class="{cls}" x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}"/>')


def station(x, y, r=5, optional=False):
    add(f'<circle class="stn{" opt" if optional else ""}" cx="{x}" cy="{y}" r="{r}"/>')


def capsule(x, y_top, y_bot, cls="stn", w=16):
    add(f'<rect class="{cls}" x="{x - w / 2}" y="{y_top}" width="{w}" '
        f'height="{y_bot - y_top}" rx="{w / 2}"/>')


def label(x, y, text):
    """A station name, rotated like a metro map's so neighbours never collide."""
    add(f'<text class="lbl" transform="translate({x} {y}) rotate(-35)">{text}</text>')


def output(x, y, lines):
    """A published file under a station: a short arrow, then its name."""
    add(f'<line class="arw" x1="{x}" y1="{y}" x2="{x}" y2="{y + 9}"/>')
    add(f'<path class="arh" d="M{x - 3.5} {y + 8} L{x} {y + 14} L{x + 3.5} {y + 8} Z"/>')
    for i, t in enumerate(lines):
        add(f'<text class="out" x="{x}" y="{y + 27 + 12 * i}" text-anchor="middle">{t}</text>')


def input_box(y, title, sub, cls):
    add(f'<rect class="box {cls}" x="{BOX_X}" y="{y - 24}" width="{BOX_W}" height="48" rx="13"/>')
    add(f'<text class="lbl b" x="{BOX_X + BOX_W / 2}" y="{y - 3}" text-anchor="middle">{title}</text>')
    add(f'<text class="sub" x="{BOX_X + BOX_W / 2}" y="{y + 13}" text-anchor="middle">{sub}</text>')


def modality(y, cls, on_index):
    """One modality's line, from its input box to the shared end."""
    line(BOX_X + BOX_W, y, SPLIT_X, y, cls)
    for dy in (-D, 0, D):                                     # the chunk tracks
        line(SPLIT_X, y + dy, MERGE_X, y + dy, f"{cls} thin")
    line(MERGE_X, y, AFTER[-1][0], y, cls)
    line(AFTER[-1][0], y, MUDATA_X, M + (-3.5 if cls == "g" else 3.5), cls)
    line(MUDATA_X, M + (-3.5 if cls == "g" else 3.5), REPORT_X, M + (-3.5 if cls == "g" else 3.5), cls)
    for x, _name, on_g, on_c, optional, _out in COLUMNS:
        if (on_g, on_c)[on_index]:
            for dy in (-D, 0, D):
                station(x, y + dy, r=4.2, optional=optional)
    capsule(SPLIT_X, y - D - 7, y + D + 7)
    capsule(MERGE_X, y - D - 7, y + D + 7)
    output(MERGE_X, y + D + 9, ("tagged BAM", "opt-in"))
    for x, _name, on_g, on_c, optional, out in AFTER:
        if (on_g, on_c)[on_index]:
            station(x, y, optional=optional)
            if out:
                output(x, y + 9, out)


def steering(y, x_targets, title, sub):
    """A grey input that steers steps rather than flowing through them."""
    add(f'<rect class="box ref" x="{BOX_X}" y="{y - 20}" width="{BOX_W}" height="40" rx="11"/>')
    add(f'<text class="lbl" x="{BOX_X + BOX_W / 2}" y="{y - 2}" text-anchor="middle">{title}</text>')
    add(f'<text class="sub" x="{BOX_X + BOX_W / 2}" y="{y + 12}" text-anchor="middle">{sub}</text>')
    line(BOX_X + BOX_W, y, x_targets[-1], y, "ref")
    for x in x_targets:
        line(x, y, x, G + D + 5, "ref")


def draw() -> str:
    SHAPES.clear()
    # Grey inputs first, so the coloured lines and stations sit on top of them.
    steering(360, [218], "Workbook", "wells, DPMs")
    steering(412, [398, 518], "Reference", "FASTA (+ GTF)")
    modality(C, "c", 1)
    modality(G, "g", 0)
    capsule(MUDATA_X, M - 15, M + 15)
    capsule(REPORT_X, M - 15, M + 15, cls="stn opt")
    output(MUDATA_X, M + 17, ("h5mu",))
    output(REPORT_X, M + 17, ("HTML",))
    input_box(G, "gDNA", "FASTQ pairs", "g")
    input_box(C, "cDNA", "FASTQ pairs", "c")

    top = G - D - 14
    label(SPLIT_X - 4, top - 6, "Split into chunks")
    for x, name, *_ in COLUMNS:
        label(x - 2, top, name)
    label(MERGE_X - 4, top - 6, "Rank duplicates")
    for x, name, *_ in AFTER:
        label(x - 2, G - 12, name)
    label(MUDATA_X - 2, M - 22, "MuData")
    label(REPORT_X - 2, M - 22, "QC report")

    # Legend
    lx, ly = 640, 368
    legend = [
        ("g", "gDNA: chromatin, every kit"),
        ("c", "cDNA: transcriptome, ChromaPlex-Tx only"),
        ("thin", "runs per chunk, in parallel"),
        ("opt", "only when it applies, or opt-in"),
        ("ref", "steers a step; does not flow through it"),
    ]
    for i, (kind, text) in enumerate(legend):
        y = ly + 20 * i
        if kind in ("g", "c"):
            line(lx, y, lx + 34, y, kind)
        elif kind == "thin":
            for dy in (-5, 0, 5):
                line(lx, y + dy, lx + 34, y + dy, "g thin")
        elif kind == "opt":
            line(lx, y, lx + 34, y, "g")
            station(lx + 17, y, optional=True)
        else:
            line(lx, y, lx + 34, y, "ref")
        add(f'<text class="sub" x="{lx + 46}" y="{y + 4}">{text}</text>')

    body = "\n".join(SHAPES)
    return (f'<svg class="metro-map" viewBox="0 0 {W} {H}" xmlns="http://www.w3.org/2000/svg" '
            f'role="img" aria-labelledby="metro-title">\n'
            f'<title id="metro-title">epidex workflow: gDNA and cDNA reads are split into chunks, '
            f'demultiplexed, optionally split by genome, trimmed, aligned and tagged, '
            f'deduplicated and split by epitope one range at a time, and turned into coverage tracks, fragment files, '
            f'matrices, a MuData file and an optional QC report.</title>\n{body}\n</svg>\n')


# Concrete colours for --preview only; the site uses the CSS in extra.css.
PREVIEW = {
    "light": dict(bg="#ffffff", fg="#1f1f1f", fg2="#6b6b6b", ref="#a7a7a7", g="#a50040", c="#006eaf"),
    "dark":  dict(bg="#1e2129", fg="#e2e4e9", fg2="#9ba1ad", ref="#5d6370", g="#f0568c", c="#4aa8ff"),
}


def preview_css(p: dict) -> str:
    return f"""<style>
text {{ font-family: Roboto, Helvetica, Arial, sans-serif; }}
.lbl {{ fill: {p['fg']}; font-size: 13px; }} .b {{ font-weight: 600; }}
.sub, .out {{ fill: {p['fg2']}; font-size: 11px; }}
line {{ stroke-linecap: round; }}
.g {{ stroke: {p['g']}; stroke-width: 6; }} .c {{ stroke: {p['c']}; stroke-width: 6; }}
.thin {{ stroke-width: 3; }}
.ref {{ stroke: {p['ref']}; stroke-width: 2; stroke-dasharray: 5 4; fill: none; }}
.stn {{ fill: {p['bg']}; stroke: {p['fg2']}; stroke-width: 2; }}
.opt {{ stroke-dasharray: 3 2; }}
.box {{ fill: {p['bg']}; stroke-width: 2.5; }} .box.g {{ stroke: {p['g']}; }} .box.c {{ stroke: {p['c']}; }}
.box.ref {{ stroke: {p['ref']}; stroke-dasharray: none; }}
.arw {{ stroke: {p['fg2']}; stroke-width: 1.5; }} .arh {{ fill: {p['fg2']}; }}
</style><rect width="100%" height="100%" fill="{p['bg']}"/>"""


def main(argv) -> int:
    svg = draw()
    OUT.write_text(svg, encoding="utf-8")
    if len(argv) == 3 and argv[1] == "--preview":
        import cairosvg
        out = Path(argv[2])
        out.mkdir(parents=True, exist_ok=True)
        for name, colours in PREVIEW.items():
            standalone = svg.replace(">\n<title", ">\n" + preview_css(colours) + "\n<title", 1)
            cairosvg.svg2png(bytestring=standalone.encode(), write_to=str(out / f"metro-{name}.png"),
                             output_width=W * 2)
            print(out / f"metro-{name}.png")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
