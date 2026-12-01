#!/bin/sh
# Checks that the image holds every tool, package and licence notice the
# pipeline needs. Run at the end of both builds (Apptainer %test, Docker RUN).
set -eu
samtools --version | head -1
minimap2 --version
STAR --version
seqkit version
cutadapt --version
bamCoverage --version
python -c "import pysam, numpy, scipy, anndata, mudata, h5py, yaml, openpyxl, pyBigWig, pyarrow; print('python stack OK')"
epidex-demux --help > /dev/null
epidex-tag --help > /dev/null
epidex-collectstats --help > /dev/null
epidex-fragment-store --help > /dev/null
epidex-split-species --help > /dev/null
epidex-barnyard --help > /dev/null
python -c "import epidex.demux, epidex.tagger, epidex.launcher; print('epidex OK')"
pandoc --version | head -1
# The licence notices that must travel with the image.
test -s /usr/share/licenses/epidex/LICENSE
test -s /usr/share/licenses/epidex/THIRD_PARTY_LICENSES.md
test -s /usr/share/doc/bash/copyright
for t in htslib samtools minimap2 STAR seqkit; do test -s /opt/tools/share/licenses/$t/LICENSE; done
Rscript -e 'for (p in c("ggplot2", "patchwork", "data.table", "ComplexHeatmap", "circlize", "rtracklayer", "GenomicRanges", "Rsamtools", "Biostrings", "yaml", "scales", "ggrepel", "ggrastr", "ggh4x", "mclust", "jsonlite", "ragg", "svglite", "rmarkdown", "knitr")) suppressPackageStartupMessages(library(p, character.only = TRUE)); cat("R stack OK\n")'
