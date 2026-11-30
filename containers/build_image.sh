#!/usr/bin/env bash
#
# Build the pipeline image, epidex-<version>.sif, from containers/epidex.def.
#
# The pipeline runs entirely from this one image; nothing else is pulled at
# run time, so building it is the only step that needs the network.
#
# Usage, from anywhere:
#   containers/build_image.sh                    # epidex-<manifest version>.sif
#   containers/build_image.sh --version 0.3.0-dev
#
# Build on the machine that will run the pipeline: Apptainer builds natively
# for its own architecture, and an aarch64 image (a Mac's) cannot run on an
# x86_64 cluster node. Needs `apptainer build --fakeroot`, i.e. unprivileged
# user namespaces; see the container documentation for sites without them.
#
set -euo pipefail

here="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
name="epidex"
version="$(awk -F"'" '/^ *version *=/ {print $2; exit}' "${here}/nextflow.config" 2>/dev/null)"

while [ $# -gt 0 ]; do
    case "$1" in
        --from-def) ;;  # the only route; accepted for older instructions
        --version)  version="$2"; shift ;;
        *) echo "unknown option: $1" >&2; exit 2 ;;
    esac
    shift
done
[ -n "${version}" ] || { echo "No version: pass --version." >&2; exit 2; }

runtime="$(command -v apptainer || command -v singularity)" || {
    echo "No apptainer/singularity on PATH." >&2; exit 1; }
out="${here}/${name}-${version}.sif"

# The build unpacks every layer into a temporary directory. The default is
# /tmp, routinely a 10 GB tmpfs on a compute node, which is too small.
export APPTAINER_TMPDIR="${APPTAINER_TMPDIR:-${here}/.container_cache/tmp}"
export SINGULARITY_TMPDIR="${APPTAINER_TMPDIR}"
mkdir -p "${APPTAINER_TMPDIR}"

echo "Building ${out} from containers/epidex.def for $(uname -m)"
echo "  tmpdir: ${APPTAINER_TMPDIR}"
cd "${here}"
# --force: rebuilding after a code change is the normal case, and apptainer
# otherwise refuses to overwrite.
"${runtime}" build --force --fakeroot "${out}" containers/epidex.def
ls -lh "${out}"
echo
echo "Point the pipeline at it with:"
echo "  --container_image '${out}'"
