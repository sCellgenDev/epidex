#!/usr/bin/env python3
"""Write the redirect pages that replace the old documentation in the
sCellgen repository (https://scellgendev.github.io/sCellgen/...).

GitHub Pages cannot send HTTP redirects, so each old page becomes a small HTML
page that forwards to the new site: a script maps the old section anchor
(#prepare-references) to the page that now covers it, and a meta refresh
forwards visitors without JavaScript to the page's default target.

    python3 make_redirects.py          # writes sCellgen/ next to this script

Copy the contents of sCellgen/ over the root of the sCellgen repository's
Pages branch (index.html and documentation/*.html), and commit there.
"""
import json
from pathlib import Path

NEW = "https://scellgendev.github.io/epidex/"
HERE = Path(__file__).resolve().parent / "sCellgen"

# old anchor on documentation/workflow.html -> new page
WORKFLOW = {
    "mabid-workflow-overview": "workflow.html",
    "installation": "installation.html",
    "prerequisites": "installation.html#2-host-software",
    "nextflow-installation": "installation.html#2-host-software",
    "containers": "container.html",
    "docker-container-installation": "container.html#docker",
    "scellgenpy-sample-sheet-only-installation": "installation.html",
    "download-the-workflow": "installation.html#1-the-pipeline",
    "prepare-references": "installation.html#4-references",
    "workflow-test-run": "quickstart.html",
    "using-scellgen_generate_mabid_workflow_config-without-docker": "quickstart.html",
    "using-docker": "container.html#docker",
    "full-workflow-run": "quickstart.html",
    "workflow-configuration": "configuration.html",
    "configuration-files": "configuration.html",
    "reference-genome": "installation.html#4-references",
    "sample-configuration": "workbook.html",
    "input-directory-structure": "quickstart.html#3-put-the-fastqs-in-place",
    "gdna-library": "workbook.html",
    "gdna-library-with-negative-control-bulk-only": "workbook.html",
    "excel-sheet-configuration": "workbook.html",
    "summary": "workbook.html",
    "adapter-configuration-sheet": "workbook.html",
    "tags": "workbook.html",
    "dpm-to-target": "workbook.html",
    "excel-single-cell-configuration": "workbook.html",
    "well": "workbook.html",
    "well-to-target": "workbook.html",
    "well-to-sample": "workbook.html",
    "write-sample-sheet-and-adapter-configuration-files": "running.html",
    "execution": "running.html",
    "profiles": "running.html#profiles",
    "technical": "configuration.html#the-cut-site-test-in-each-read-mode",
    "cut-site-assignment": "configuration.html#the-cut-site-test-in-each-read-mode",
    "results": "workflow.html#the-output-tree",
    "example-output-tree": "workflow.html#the-output-tree",
    "output-data": "outputs.html",
    "tagged-bam-files": "outputs.html",
    "count-tables": "outputs.html",
    "normalized-counts": "outputs.html",
    "statistics": "outputs.html#statistics",
    "bigwig-tracks": "outputs.html",
    "multiqc": "outputs.html#statistics",
    "pipeline-information": "outputs.html",
    "glossary": "glossary.html",
}

# old modules, in page order (their inputs-N/parameters-N/outputs-N anchors
# are numbered in this order) -> the page that covers that stage now
OLD_MODULES = [
    ("dpm_fasta_generator", "modules/input.html"),
    ("seqkit_split2", "modules/reads.html"),
    ("sprite_barcode", "modules/reads.html"),
    ("read_recoder", "modules/reads.html"),
    ("cutadapt_with_fasta", "modules/reads.html"),
    ("prepare_genome", "modules/reference.html"),
    ("minimap2_align", "modules/alignment.html"),
    ("bam_set_tags_from_query", "modules/tagging.html"),
    ("samtools_merge_gdna", "modules/tagging.html"),
    ("tag_gdna", "modules/tagging.html"),
    ("gdna_to_loom", "modules/matrices.html"),
    ("loom_stats", "modules/statistics.html"),
    ("gdna_normalize", "modules/matrices.html"),
    ("merge_yaml", "modules/statistics.html"),
    ("deeptools_bamcoverage_gdna", "modules/tracks.html"),
    ("deeptools_bamcoverage_gdna_nofilter", "modules/tracks.html"),
    ("multiqc", "modules/statistics.html"),
]
MODULES = {"module-documentation": "modules/index.html"}
for i, (name, page) in enumerate(OLD_MODULES):
    MODULES[name] = page
    for part in ("inputs", "parameters", "outputs"):
        MODULES[part if i == 0 else f"{part}-{i}"] = page

PAGE = """<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>The documentation has moved</title>
<meta name="robots" content="noindex">
<link rel="canonical" href="{target}">
<script>
  // The old page's sections now live on different pages of the new site.
  var pages = {pages};
  var page = pages[location.hash.slice(1)] || "{default}";
  location.replace("{new}" + page);
</script>
<meta http-equiv="refresh" content="0; url={target}">
</head>
<body>
<p>The documentation has moved to <a href="{target}">{target}</a>.</p>
</body>
</html>
"""


def write(path: str, default: str, pages: dict) -> None:
    out = HERE / path
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(PAGE.format(target=NEW + default, default=default, new=NEW,
                               pages=json.dumps(pages, indent=None, sort_keys=True)),
                   encoding="utf-8")
    print(out)


write("index.html", "index.html", {})
write("documentation/workflow.html", "workflow.html", WORKFLOW)
write("documentation/modules.html", "modules/index.html", MODULES)
