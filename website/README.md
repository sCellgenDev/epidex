# epidex documentation site

The documentation of the epidex pipeline, built with **MkDocs + Material for
MkDocs**. This directory, `website/` in the epidex repository, is the source
of the public documentation at <https://scellgendev.github.io/epidex/>.
Developer and personal notes that are not published live in the repository's
git-ignored `dev/` directory.

Everything in this directory is source. The rendered site is `site/`, which is
self-contained: open `site/index.html` directly, no web server needed.

```bash
./build.sh                       # -> site/index.html
./serve.sh                       # http://127.0.0.1:8000/epidex/, live reload
EPIDEX_DOCS_PUBLIC=1 ./serve.sh  # exactly what GitHub Pages publishes
```

**Previewing before you push.** `serve.sh` serves the site from your working
copy and reloads the browser on every save; nothing is committed or
published. On a remote machine through VS Code Remote-SSH, VS Code forwards
port 8000: open the *Ports* panel and click the forwarded address, then add
`/epidex/` to it. The first time, `pip install -r requirements.txt` (or set
`EPIDEX_DOCS_ENV` to an environment that has mkdocs-material).

**The Developers tab is local only.** `docs/dev/` is git-ignored. When it is
present, `hooks.py` adds it as a third tab, with the navigation in
`docs/dev/.nav.yml`. The published site is built from a clean checkout, so it
has no Developers tab, and `hooks.py` turns every link into `dev/` on the other
pages into plain text (or drops a "see ..." clause that only points there), so
the strict build does not fail. `EPIDEX_DOCS_PUBLIC=1` previews that version
locally.

The parameter reference (`docs/modules/parameters.md`) is generated at build
time from the pipeline's `assets/parameters.md` by `make_parameters.py`, so
the site and the workbook's setting descriptions cannot drift apart. Edit the
pipeline's file, not the generated page. The pipeline directory is
`$EPIDEX_DIR` (default `..`, the repository this site is in).

---

## Publishing

`.github/workflows/docs.yml` builds the site with `build.sh` on every pull
request that touches `website/` or `assets/parameters.md` (a broken link fails
the check), and on a push to `main` also publishes it with GitHub Pages. The
built `site/` is git-ignored: it is never committed.

One-time setup in the GitHub repository: *Settings → Pages → Build and
deployment → Source: GitHub Actions*.

The site used to live at `https://scellgendev.github.io/sCellgen/documentation/`.
`redirects/` holds the pages that forward those old addresses here; see its
README.

---

## Why MkDocs Material and not Quarto

The old documentation was two `.qmd` notebooks. Every requirement for the new
site is something Material does natively and Quarto would need hand-written
HTML or CSS for:

| Requirement | How it is met |
|---|---|
| Tabs | `navigation.tabs` + the top-level `nav` entries (plus the local Developers tab from `hooks.py`) |
| Hover text on abbreviations | The `abbr` extension + `content.tooltips`. One definition file, appended to every page |
| Light/dark switch, **dark default** | `theme.palette` with `slate` listed first |
| macOS/Linux/SLURM in one block, different tabs | `pymdownx.tabbed` |
| Two-column code-styled I/O tables | `<div class="io-table">` + `docs/stylesheets/extra.css` |
| Search | Bundled, client-side, offline |

Neither notebook executed any code, so Quarto's whole reason for existing was
unused. The sources here are plain Markdown, editable by anyone — no notebook
machinery, no kernel, no execution step.

---

## Layout

```text
website/
├── mkdocs.yml               site config; the nav defines the tabs
├── hooks.py                 local-only Developers tab; unlinks it when absent
├── requirements.txt         pinned site tools (pip install -r requirements.txt)
├── build.sh                 build into ./site
├── serve.sh                 live preview (and the only way search works)
├── make_workflow_diagram.py draws includes/workflow-diagram.svg
├── make_placeholders.py     generates the figure placeholders
├── make_glossary.py         generates docs/glossary.md from the abbreviations
├── make_parameters.py       generates docs/modules/parameters.md from the pipeline
├── includes/
│   ├── abbreviations.md     SINGLE SOURCE for hover text + the glossary
│   └── workflow-diagram.svg generated -- the metro map on Overview and Workflow
├── docs/
│   ├── *.md                 Tab 1: Documentation (index, workflow, installation,
│   │                        container, quickstart, workbook, running, examples,
│   │                        configuration, outputs, report, troubleshooting,
│   │                        changes, licence)
│   ├── glossary.md          generated -- do not edit
│   ├── modules/             Tab 2: Modules (one page per pipeline stage;
│   │                        parameters.md is generated -- do not edit)
│   ├── dev/                 Developers tab: local only, git-ignored (.nav.yml)
│   ├── assets/images/       figure placeholders
│   └── stylesheets/extra.css
├── redirects/               pages that forward the old sCellgen addresses
└── site/                    built output -- open site/index.html (git-ignored)
```

`includes/` sits **outside** `docs/` deliberately: a file inside `docs_dir`
would be built as a page of its own, and a page of raw `*[TERM]:` lines is not
one.

---

## Editing

| To change | Edit |
|---|---|
| Any page's prose | The `.md` file under `docs/` |
| An abbreviation, or its hover text | `includes/abbreviations.md`. The glossary page regenerates from it |
| Which section the glossary puts a term in | The `GROUPS` map in `make_glossary.py`. Ungrouped terms land in "Other" and the build says so |
| The nav, the tabs, theme options | `mkdocs.yml`; the Developers tab's nav in `docs/dev/.nav.yml` |
| Table alignment, diagram sizing, tooltip styling | `docs/stylesheets/extra.css` |

### Two-column I/O tables

The Modules tab uses a fixed-width, code-styled first column so that Input,
Output and Settings tables line up down a page and across modules:

```markdown
<div class="io-table" markdown>

| Input | |
|---|---|
| `bam` | One aligned chunk |

</div>
```

The `markdown` attribute on the `div` is required — it is what tells
Python-Markdown to keep parsing inside the HTML block. Add `dense` for wide
reference tables: `<div class="io-table dense" markdown>`.

### ASCII diagrams

```markdown
```{.text .ascii-diagram}
   ...
```
```

That class stops them wrapping and scrolls them horizontally instead. A wrapped
ASCII diagram is unreadable.

---

## Figures

**The workflow diagram** (a metro map, on Overview and Workflow) is drawn by
`make_workflow_diagram.py` into `includes/workflow-diagram.svg` and included
inline, so it follows the light/dark theme; its colours are in `extra.css`.
Edit the station lists at the top of the script, then run `build.sh`.
`python3 make_workflow_diagram.py --preview DIR` also writes light and dark
PNGs (needs `cairosvg`).

**Every other figure on the site is a placeholder.** They are generated rather than
committed as binaries, so the list of figures the docs expect is reviewable in
one place: the `FIGURES` list in `make_placeholders.py`.

To replace one for real:

1. Drop the finished file into `docs/assets/images/` **under the same name**.
2. Delete its entry from `FIGURES` in `make_placeholders.py`, so `build.sh`
   stops regenerating over it.

The name keeps the word `placeholder`, which is what the dashed border in
`extra.css` keys on — so a figure stops looking provisional the moment it is
replaced with a file whose name does not say it is. If you prefer a real name,
rename it and update the `![...](...)` reference in the page.

The 16 placeholders and where they are used:

| Figure | Page |
|---|---|
| `chemistry-gdna`, `chemistry-cdna` | Documentation → Workflow diagrams |
| `workbook-summary`, `-well2sample`, `-well2target`, `-well2genome`, `-dpmtag` | Documentation → The configuration workbook |
| `nextflow-run` | Documentation → Installation |
| `igv-cutsites`, `igv-barcodes`, `igv-tracks`, `matrix-shapes`, `saturation-curve`, `mappability` | Documentation → Outputs |
| `od-histogram`, `fragment-lengths` | Developers → Chemistry and the cut site (local only) |

---

## The toolchain

```bash
pip install mkdocs-material          # or into a conda/micromamba environment
```

`build.sh` and `serve.sh` use `mkdocs` and `python3` from `PATH`, or from the
environment prefix in `EPIDEX_DOCS_ENV`.

`build.sh` runs `mkdocs build --strict`, and `mkdocs.yml` promotes broken
anchors to warnings, so a heading renamed without updating its inbound links
**breaks the build** rather than logging a line nobody reads.

---

## Two known limitations

**Search needs a server.** It fetches `search_index.json`, which a browser
refuses to do from a `file://` page. Everything else — every link, every image,
the theme toggle, the tabbed blocks, the tooltips — works from disk. Use
`./serve.sh` when you want to search.

**Material for MkDocs prints a warning about MkDocs 2.0** on every build,
saying that the coming MkDocs 2.0 removes the plugin system with no migration
path. It does not affect this site: the pinned versions here work, and `site/`
is static HTML that will keep working regardless. It is worth knowing about
before upgrading the environment.

---

## Where the content comes from

| Source | Feeds |
|---|---|
| the pipeline's former `docs/*.md` (developer notes) | Quick start, Running, Configuration options, Outputs, The container image, The QC report, and the cis rescue and performance pages; ported once and maintained here since |
| `assets/parameters.md` | The Parameter reference, generated at every build |
| `modules/*/main.nf` | The Modules tab: inputs, outputs, and the reasons behind each decision |
| `nextflow.config`, `conf/*`, `lib/*` | The resource tables and the developer pages |
| comments moved out of the code | Changes and legacy formats, Design notes and measurements, The QC report internals |
