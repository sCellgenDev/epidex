#!/usr/bin/env bash
#
# Build the documentation site into ./site.
#
# The result is self-contained and needs no web server: open site/index.html
# directly (mkdocs.yml sets use_directory_urls: false for exactly that). The
# only feature that needs a server is the search box -- use ./serve.sh.
#
# Needs mkdocs-material: on PATH, or in the environment named by
# EPIDEX_DOCS_ENV (a conda/micromamba prefix). The parameter reference is
# generated from the pipeline's assets/parameters.md; EPIDEX_DIR names the
# pipeline directory (default: the repository this site is in, ..).
#
set -euo pipefail

if [ -n "${EPIDEX_DOCS_ENV:-}" ]; then
    MKDOCS="$EPIDEX_DOCS_ENV/bin/mkdocs"
    PYTHON="$EPIDEX_DOCS_ENV/bin/python"
else
    MKDOCS="$(command -v mkdocs || true)"
    PYTHON="$(command -v python3 || true)"
fi

if [ ! -x "${MKDOCS:-}" ]; then
    echo "mkdocs not found. Install it with:" >&2
    echo "  pip install mkdocs-material" >&2
    echo "or point EPIDEX_DOCS_ENV at an environment that has it." >&2
    exit 1
fi

cd "$(dirname "$0")"

# Regenerate the figure placeholders, so adding one to make_placeholders.py is
# all it takes. A real figure dropped in under the same name is not touched,
# because it is no longer listed there.
"$PYTHON" make_placeholders.py > /dev/null

# The workflow diagram (includes/workflow-diagram.svg), drawn from its spec.
"$PYTHON" make_workflow_diagram.py

# The glossary page is rendered from includes/abbreviations.md, which is
# also what produces the hover text -- so the two cannot drift apart.
"$PYTHON" make_glossary.py

# The parameter reference is the pipeline's own assets/parameters.md.
"$PYTHON" make_parameters.py

# --strict turns a broken internal link or a missing reference into a build
# failure. Worth it: a docs site whose links quietly rot is worse than one that
# refuses to build.
"$MKDOCS" build --strict "$@"

echo
echo "Built -> $(pwd)/site/index.html"
