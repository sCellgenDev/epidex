#!/usr/bin/env bash
#
# Live-reloading preview at http://127.0.0.1:8000.
#
# Also the way to use the search box: search fetches search_index.json, which a
# browser refuses to do from a file:// page. Uses mkdocs on PATH, or the one in
# EPIDEX_DOCS_ENV (see build.sh).
#
set -euo pipefail
cd "$(dirname "$0")"
MKDOCS="${EPIDEX_DOCS_ENV:+$EPIDEX_DOCS_ENV/bin/}mkdocs"
PYTHON="${EPIDEX_DOCS_ENV:+$EPIDEX_DOCS_ENV/bin/}python3"
"$PYTHON" make_parameters.py
exec "$MKDOCS" serve --dev-addr 127.0.0.1:8000 "$@"
