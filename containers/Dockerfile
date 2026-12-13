# Docker recipe for the pipeline image, for machines where Docker (or Podman)
# is the only container runtime: macOS, and Linux or HPC hosts without
# Apptainer. The build steps are the same scripts the Apptainer recipe
# (containers/epidex.def) runs, so both images hold the same tools and
# packages; edit those scripts, not the steps here.
#
# Published for linux/amd64 and linux/arm64 (Apple silicon) with every
# release, as ghcr.io/scellgendev/epidex:<version>; the docker profile uses
# that image by itself. To build it yourself, from the repository root:
#
#   docker build -f containers/Dockerfile -t epidex:0.3.3-dev .
#
# and pass --container_image epidex:0.3.3-dev (or set it on the Site sheet).

FROM python:3.13-slim-trixie AS build
COPY containers/requirements.txt containers/install_tools.sh /build/
RUN sh /build/install_tools.sh

FROM python:3.13-slim-trixie
ARG VERSION=0.3.3-dev
COPY --from=build /opt/tools /opt/tools
COPY --from=build /wheels /wheels
COPY bin/epidex /opt/epidex/bin/epidex
COPY pyproject.toml README.md LICENSE /opt/epidex/
COPY LICENSE containers/THIRD_PARTY_LICENSES.md /usr/share/licenses/epidex/
COPY containers/install_runtime.sh /build/install_runtime.sh
COPY containers/test_image.sh /opt/epidex/test_image.sh
RUN sh /build/install_runtime.sh && rm -rf /build

# The same environment as epidex.def's %environment. HOME: Nextflow runs the
# tasks as the calling user (-u uid:gid), who has no home directory in the
# image; tools that write a cache or config there get a writable one.
ENV PATH=/opt/tools/bin:$PATH \
    PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    PYTHONNOUSERSITE=1 \
    R_LIBS_USER=/opt/epidex/no-user-library \
    HOME=/tmp
RUN sh /opt/epidex/test_image.sh

LABEL org.opencontainers.image.title="epidex" \
      org.opencontainers.image.description="Single image for the epidex pipeline and its reports" \
      org.opencontainers.image.version="${VERSION}" \
      org.opencontainers.image.source="https://github.com/scellgendev/epidex" \
      org.opencontainers.image.documentation="https://scellgendev.github.io/epidex" \
      org.opencontainers.image.licenses="MIT"
