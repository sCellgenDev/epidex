#!/bin/sh
# Final stage of the pipeline image: runtime libraries, R and the report's
# packages, the Python wheels from the build stage, and the epidex package
# from /opt/epidex. Run by both recipes, containers/epidex.def (Apptainer) and
# containers/Dockerfile. Expects /opt/tools and /wheels from the build stage.
set -eu
export DEBIAN_FRONTEND=noninteractive
export PATH=/opt/tools/bin:$PATH

# Runtime shared libraries only -- no toolchain.
apt-get update && apt-get install -y --no-install-recommends \
    libdeflate0 libcurl4 zlib1g libbz2-1.0 liblzma5 libncursesw6 libgomp1 \
    procps gawk

# The report: R and the packages the notebooks load, from Debian's own
# CRAN/Bioconductor builds. Prebuilt and linked against the system's
# libraries, they are far smaller than a conda R environment (2.2 GB) and
# need no compiler here. --no-install-recommends keeps out r-recommended,
# the docs and the X11 stack. Liberation fonts: svglite measures text with
# them, and they are metric-compatible with the Arial a reader has.
apt-get install -y --no-install-recommends \
    r-base-core pandoc fonts-liberation fontconfig \
    r-cran-ggplot2 r-cran-data.table r-cran-scales r-cran-knitr r-cran-rmarkdown \
    r-cran-patchwork r-cran-yaml r-cran-ggrepel r-cran-circlize r-cran-mclust \
    r-cran-jsonlite r-cran-ragg r-cran-svglite \
    r-bioc-genomicranges r-bioc-rtracklayer r-bioc-complexheatmap \
    r-bioc-rsamtools r-bioc-biostrings
# The ggplot2 stack comes from CRAN: the reports are written against
# ggplot2 4 (S7), Debian ships 3.5, and Debian's r-cran-ggrastr drags in
# tidyverse, shiny, rgl and the Boost headers. Installed into
# /usr/local/lib/R/site-library, which R searches before Debian's own.
# `make` only for these source builds; removed below with the compiler.
apt-get install -y --no-install-recommends build-essential libicu-dev \
    r-cran-cairo r-cran-png r-cran-ggbeeswarm r-cran-stringi
Rscript -e 'install.packages(c("rlang", "cli", "lifecycle", "vctrs", "S7", "gtable", "isoband", "scales", "ggplot2", "patchwork", "ggrepel", "ggrastr", "ggh4x"), repos = "https://cloud.r-project.org", Ncpus = 8)'
Rscript -e 'for (p in c("ggplot2", "patchwork", "ggrepel", "ggrastr", "ggh4x", "svglite", "ragg")) { library(p, character.only = TRUE); cat(p, format(packageVersion(p)), "\n") }'
# Debian's R depends on a compiler toolchain for installing packages from
# source, which a render never does. Removed by force, since r-base-core
# declares it; nothing at run time loads it.
dpkg --purge --force-depends $(dpkg-query -W -f '${Package}\n' | \
    grep -E '^(gcc|g\+\+|cpp|gfortran)(-[0-9]+)?(-x86-64-linux-gnu|-aarch64-linux-gnu)?$|^lib(gcc|stdc\+\+|gfortran)-[0-9]+-dev$|^libc6-dev$|^linux-libc-dev$|^libboost.*-dev$|^libicu-dev$|^r-base-dev$|^make$|^build-essential$|^dpkg-dev$|^libjs-mathjax$|^fonts-mathjax$|^binutils(-common|-x86-64-linux-gnu|-aarch64-linux-gnu)?$|^libbinutils$|^libctf(-nobfd)?0$|^libgprofng0$|^libsframe1$|^libc-dev-bin$|^libcrypt-dev$') || true
# Headers inside R packages (BH alone is ~150 MB of Boost), documentation,
# help pages and tests: none is read by a render.
rm -rf /usr/lib/R/site-library/BH /usr/lib/R/site-library/*/include \
    /usr/local/lib/R/site-library/*/include
# Documentation goes, except each package's copyright file: those are the
# licence notices that must accompany the image when it is distributed.
find /usr/share/doc -type f ! -name copyright -delete
find /usr/share/doc -mindepth 1 -type d -empty -delete
rm -rf /usr/share/man/* /usr/share/info/* \
    /usr/lib/R/library/*/doc /usr/lib/R/library/*/help /usr/lib/R/library/*/html \
    /usr/lib/R/site-library/*/doc /usr/lib/R/site-library/*/help /usr/lib/R/site-library/*/html \
    /usr/lib/R/site-library/*/tests /usr/local/lib/R/site-library/*/doc \
    /usr/local/lib/R/site-library/*/help /usr/local/lib/R/site-library/*/html
rm -rf /var/lib/apt/lists/*

echo /opt/tools/lib > /etc/ld.so.conf.d/epidex-tools.conf && ldconfig

pip install --no-cache-dir --no-compile --no-index --find-links=/wheels /wheels/*.whl
# deeptools declares numpydoc, which drags in the whole Sphinx toolchain.
# Nothing imports it at runtime.
pip uninstall -y numpydoc sphinx babel alabaster imagesize snowballstemmer \
    sphinxcontrib-applehelp sphinxcontrib-devhelp sphinxcontrib-htmlhelp \
    sphinxcontrib-jsmath sphinxcontrib-qthelp sphinxcontrib-serializinghtml \
    2>/dev/null || true
find /usr/local/lib/python*/site-packages -name "__pycache__" -type d -prune -exec rm -rf {} + 2>/dev/null || true
find /usr/local/lib/python*/site-packages \
    \( -name "*.pyc" -o -name "*.pyx" -o -name "*.a" \) -delete 2>/dev/null || true
rm -rf /wheels

# The pipeline's own package, installed so its console scripts land on PATH.
pip install --no-cache-dir --no-compile --no-deps /opt/epidex
