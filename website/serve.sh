#!/usr/bin/env bash
#
# Live-reloading preview at http://127.0.0.1:8000/epidex/: edit a page, save, and the
# browser reloads. Nothing is pushed or published.
#
#   ./serve.sh                          the site as you have it, with the local
#                                       Developers tab when docs/dev/ is present
#   EPIDEX_DOCS_PUBLIC=1 ./serve.sh     exactly what GitHub Pages publishes
#   ./serve.sh --dev-addr 127.0.0.1:8001   another port
#
# On a remote machine (VS Code Remote-SSH), VS Code forwards the port: open
# the "Ports" panel and click the forwarded address. Also the way to use the
# search box, which a file:// page cannot.
#
# Uses mkdocs on PATH, or the one in EPIDEX_DOCS_ENV (see build.sh).
#
set -euo pipefail
cd "$(dirname "$0")"
if [ -n "${EPIDEX_DOCS_ENV:-}" ]; then
    MKDOCS="$EPIDEX_DOCS_ENV/bin/mkdocs"
    PYTHON="$EPIDEX_DOCS_ENV/bin/python"
else
    MKDOCS="$(command -v mkdocs || true)"
    PYTHON="$(command -v python3 || true)"
fi
[ -x "${MKDOCS:-}" ] || { echo "mkdocs not found: pip install -r requirements.txt, or set EPIDEX_DOCS_ENV" >&2; exit 1; }

# The same generated pieces as build.sh.
"$PYTHON" make_placeholders.py > /dev/null
"$PYTHON" make_workflow_diagram.py
"$PYTHON" make_glossary.py
"$PYTHON" make_parameters.py

addr=(--dev-addr 127.0.0.1:8000)
[[ " $* " == *" --dev-addr "* ]] && addr=()
exec "$MKDOCS" serve "${addr[@]}" "$@"
