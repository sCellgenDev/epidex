#!/usr/bin/env bash
#
# Download the pipeline image of this epidex version from its GitHub release
# and check it against the published SHA-256.
#
# `epidex run` does this by itself the first time it needs the image, so this
# script is only needed to fetch it ahead of time: for example on a login node
# with internet access when the node that starts the run has none, or into
# another directory (--dest).
#
# Usage, from anywhere:
#   containers/download_image.sh                   # epidex-<version>.sif next to main.nf
#   containers/download_image.sh --version 0.3.2
#   containers/download_image.sh --dest /shared/images/epidex-0.3.2.sif
#   containers/download_image.sh --force           # replace an existing image
#
# The published image is built for x86_64 Linux. On another architecture,
# build it with containers/build_image.sh.
#
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
command -v python3 > /dev/null || {
    echo "Needs python3 (any version from 3.8; nothing else)." >&2; exit 1; }
exec env PYTHONPATH="${here}/bin${PYTHONPATH:+:${PYTHONPATH}}" \
    python3 -m epidex.image --pipeline-dir "${here}" "$@"
