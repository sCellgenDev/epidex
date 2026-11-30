# Third-party licences

The epidex repository contains only the pipeline's own code and does not bundle third-party code. The container image built from `containers/epidex.def` does: it installs the software listed here. This file inventories the image `epidex-0.3.0.sif`, generated from the image itself (`dpkg-query`, Python package metadata, R `installed.packages()`).

Inside the image, each Debian package's full copyright and licence text is in `/usr/share/doc/<package>/copyright`, each Python package's in its `*.dist-info/` directory under `/usr/local/lib/python3.13/site-packages/`, and each R package's in its installed directory (`DESCRIPTION`, `LICENSE`). The texts of the common licences are in `/usr/share/common-licenses/` and `/usr/share/R/share/licenses/`. This file is also copied to `/usr/share/licenses/epidex/`.

**Corresponding source.** Debian packages come from Debian 13 (trixie) `main`. Their source is at <https://sources.debian.org/> under the source package name and version listed below, or via `apt-get source <package>=<version>`. The tools built from source are fetched from the upstream release URLs pinned in `containers/epidex.def`. Python packages are from PyPI at the versions listed (mudata from the pinned git commit in `containers/requirements.txt`). R packages not from Debian are from CRAN at the versions listed.

Everything listed is free/open-source software. None of it carries a non-commercial or academic-only restriction: Debian `main` admits no field-of-use restrictions, and the tools built from source (htslib, samtools, minimap2, STAR, seqkit) are MIT-licensed. The image contains no UCSC kent binaries (`bedGraphToBigWig` and similar), no Java and no SPRITE code. Copyleft components (GPL/LGPL/MPL) are marked in the tables. Bioconductor's rtracklayer contains parts of the UCSC kent library, and Debian ships it in `main` under free terms. Its copyright file's note on the GIF/LZW patent is historical: the patent expired in 2003-2004.

Licences marked `*` were assigned by hand, because the Debian copyright file is not machine-readable. Check `/usr/share/doc/<package>/copyright` for the authoritative text.

## Tools built from source (`/opt/tools`)

| Tool | Version | Licence | Source |
|---|---|---|---|
| htslib (bgzip, tabix, htsfile, libhts) | 1.21 | MIT/Expat; parts Modified-BSD | https://github.com/samtools/htslib |
| samtools | 1.21 | MIT/Expat | https://github.com/samtools/samtools |
| minimap2 | 2.28 | MIT | https://github.com/lh3/minimap2 |
| STAR | 2.7.11b | MIT | https://github.com/alexdobin/STAR |
| seqkit (prebuilt static binary) | 2.9.0 | MIT | https://github.com/shenwei356/seqkit |

Base image: `python:3.13-slim-trixie` (CPython 3.13, PSF-2.0, on Debian 13).

## Python packages

| Package | Version | Licence |
|---|---|---|
| anndata | 0.13.3.post0 | BSD-3-Clause |
| annotated-types | 0.8.0 | MIT |
| array-api-compat | 1.16.0 | MIT |
| backports.zstd | 1.8.1 | PSF-2.0 |
| contourpy | 1.4.0 | BSD-3-Clause |
| cutadapt | 5.0 | MIT |
| cycler | 0.12.1 | BSD-3-Clause |
| deeptools | 4.0.0 | MIT |
| deeptoolsintervals | 0.1.9 | MIT |
| dnaio | 1.2.5 | MIT |
| donfig | 0.8.1.post1 | MIT |
| et_xmlfile | 2.0.0 | MIT |
| fonttools | 4.69.1 | MIT |
| google-crc32c | 1.9.0 | Apache-2.0 |
| h5py | 3.13.0 | BSD-3-Clause |
| isal | 1.9.1 | PSF-2.0 |
| kiwisolver | 1.5.1 | BSD-3-Clause |
| legacy-api-wrap | 1.5 | MPL-2.0 |
| matplotlib | 3.11.2 | PSF-based (matplotlib licence) |
| maturin | 1.16.0 | MIT OR Apache-2.0 |
| msgspec | 0.23.0 | BSD-3-Clause |
| mudata | 0.4.2.dev7+g6277f0e18 | BSD-3-Clause |
| natsort | 8.4.0 | MIT |
| numcodecs | 0.17.1 | MIT |
| numpy | 2.2.6 | BSD-3-Clause |
| openpyxl | 3.1.5 | MIT |
| packaging | 26.4 | Apache-2.0 OR BSD-2-Clause |
| pandas | 2.3.3 | BSD-3-Clause |
| pillow | 13.0.0 | MIT-CMU |
| pip | 26.2.2 | MIT |
| py2bit | 1.0.2 | MIT |
| pyarrow | 18.1.0 | Apache-2.0 |
| pyBigWig | 0.3.24 | MIT |
| pydantic | 2.14.4 | MIT |
| pydantic-settings | 2.16.3 | MIT |
| pydantic_core | 2.50.5 | MIT |
| pyparsing | 3.3.3 | MIT |
| pysam | 0.24.1 | MIT |
| python-dateutil | 4.0.0 | BSD-3-Clause |
| python-dotenv | 1.2.4 | BSD-3-Clause |
| pytz | 2026.6 | MIT |
| PyYAML | 6.0.2 | MIT |
| scipy | 1.15.3 | BSD-3-Clause |
| scverse-misc | 0.1.9 | BSD-3-Clause |
| session-info2 | 0.4.2 | MPL-2.0 |
| typing-inspection | 0.4.5 | MIT |
| typing_extensions | 4.16.0 | PSF-2.0 |
| tzdata | 2026.6 | Apache-2.0 |
| xopen | 2.1.0 | MIT |
| zarr | 3.4.2 | MIT |
| zlib-ng | 1.1.0 | PSF-2.0 |

## R packages

`/usr/local/lib/R/site-library` (installed from CRAN at build time) is searched before Debian's `/usr/lib/R/site-library`. Where a package appears in both, the CRAN version is the one loaded.

| Package | Version | Licence | Library |
|---|---|---|---|
| abind | 1.4-8 | MIT + file LICENSE | Debian |
| askpass | 1.2.1 | MIT + file LICENSE | Debian |
| base | 4.5.0 | Part of R 4.5.0 | R base/recommended (Debian) |
| base64enc | 0.1-3 | GPL-2 or GPL-3 | Debian |
| beeswarm | 0.4.0 | Artistic-2.0 | Debian |
| Biobase | 2.66.0 | Artistic-2.0 | Debian |
| BiocGenerics | 0.52.0 | Artistic-2.0 | Debian |
| BiocIO | 1.16.0 | Artistic-2.0 | Debian |
| BiocParallel | 1.40.0 | GPL-2 or GPL-3 | Debian |
| Biostrings | 2.74.1 | Artistic-2.0 | Debian |
| bitops | 1.0-9 | GPL (>= 2) | Debian |
| bslib | 0.9.0 | MIT + file LICENSE | Debian |
| cachem | 1.1.0 | MIT + file LICENSE | Debian |
| Cairo | 1.6-2 | GPL-2 or GPL-3 | Debian |
| circlize | 0.4.16 | MIT + file LICENSE | Debian |
| cli | 3.6.6 | MIT + file LICENSE | CRAN |
| cli | 3.6.4 | MIT + file LICENSE | Debian |
| clue | 0.3-66 | GPL-2 | Debian |
| cluster | 2.1.8.1 | GPL (>= 2) | R base/recommended (Debian) |
| codetools | 0.2-20 | GPL | R base/recommended (Debian) |
| colorspace | 2.1-1 | BSD_3_clause + file LICENSE | Debian |
| commonmark | 1.9.5 | BSD_2_clause + file LICENSE | Debian |
| compiler | 4.5.0 | Part of R 4.5.0 | R base/recommended (Debian) |
| ComplexHeatmap | 2.22.0 | MIT + file LICENSE | Debian |
| cpp11 | 0.5.2 | MIT + file LICENSE | Debian |
| crayon | 1.5.3 | MIT + file LICENSE | Debian |
| curl | 6.2.1 | MIT + file LICENSE | Debian |
| data.table | 1.17.0 | MPL-2.0 or file LICENSE | Debian |
| datasets | 4.5.0 | Part of R 4.5.0 | R base/recommended (Debian) |
| DelayedArray | 0.32.0 | Artistic-2.0 | Debian |
| digest | 0.6.37 | GPL (>= 2) | Debian |
| doParallel | 1.0.17 | GPL-2 | Debian |
| evaluate | 1.0.3 | MIT + file LICENSE | Debian |
| fansi | 1.0.6 | GPL-2 or GPL-3 | Debian |
| farver | 2.1.2 | MIT + file LICENSE | Debian |
| fastmap | 1.2.0 | MIT + file LICENSE | Debian |
| fontawesome | 0.5.3 | MIT + file LICENSE | Debian |
| foreach | 1.5.2 | Apache License (== 2.0) | Debian |
| formatR | 1.14 | GPL | Debian |
| fs | 1.6.5 | MIT + file LICENSE | Debian |
| futile.logger | 1.4.3 | LGPL-3 | Debian |
| futile.options | 1.0.1 | LGPL-3 | Debian |
| GenomeInfoDb | 1.42.3 | Artistic-2.0 | Debian |
| GenomeInfoDbData | 1.2.13 | Artistic-2.0 | Debian |
| GenomicAlignments | 1.42.0 | Artistic-2.0 | Debian |
| GenomicRanges | 1.58.0 | Artistic-2.0 | Debian |
| GetoptLong | 1.0.5 | MIT + file LICENSE | Debian |
| ggbeeswarm | 0.7.2 | GPL (>= 3) | Debian |
| ggh4x | 0.3.1 | MIT + file LICENSE | CRAN |
| ggplot2 | 4.0.4 | MIT + file LICENSE | CRAN |
| ggplot2 | 3.5.1 | MIT + file LICENSE | Debian |
| ggrastr | 1.0.3 | MIT + file LICENSE | CRAN |
| ggrepel | 0.9.8 | GPL-3 or file LICENSE | CRAN |
| ggrepel | 0.9.6 | GPL-3 or file LICENSE | Debian |
| GlobalOptions | 0.1.2 | MIT + file LICENSE | Debian |
| glue | 1.8.0 | MIT + file LICENSE | Debian |
| graphics | 4.5.0 | Part of R 4.5.0 | R base/recommended (Debian) |
| grDevices | 4.5.0 | Part of R 4.5.0 | R base/recommended (Debian) |
| grid | 4.5.0 | Part of R 4.5.0 | R base/recommended (Debian) |
| gtable | 0.3.6 | MIT + file LICENSE | CRAN |
| gtable | 0.3.6 | MIT + file LICENSE | Debian |
| highr | 0.11 | GPL | Debian |
| htmltools | 0.5.8.1 | GPL (>= 2) | Debian |
| httpuv | 1.6.15 | GPL (>= 2) or file LICENSE | Debian |
| httr | 1.4.7 | MIT + file LICENSE | Debian |
| IRanges | 2.40.1 | Artistic-2.0 | Debian |
| isoband | 0.3.0 | MIT + file LICENSE | CRAN |
| isoband | 0.2.7 | MIT + file LICENSE | Debian |
| iterators | 1.0.14 | Apache License (== 2.0) | Debian |
| jquerylib | 0.1.4 | MIT + file LICENSE | Debian |
| jsonlite | 1.9.1 | MIT + file LICENSE | Debian |
| knitr | 1.50 | GPL | Debian |
| labeling | 0.4.3 | MIT + file LICENSE or Unlimited | Debian |
| lambda.r | 1.2.4 | LGPL-3 | Debian |
| later | 1.4.1 | MIT + file LICENSE | Debian |
| lattice | 0.22-7 | GPL (>= 2) | R base/recommended (Debian) |
| lifecycle | 1.0.5 | MIT + file LICENSE | CRAN |
| lifecycle | 1.0.4 | MIT + file LICENSE | Debian |
| littler | 0.3.21 | GPL (>= 2) | Debian |
| magrittr | 2.0.3 | MIT + file LICENSE | Debian |
| MASS | 7.3-65 | GPL-2 or GPL-3 | R base/recommended (Debian) |
| Matrix | 1.7-3 | GPL (>= 2) or file LICENCE | R base/recommended (Debian) |
| MatrixGenerics | 1.18.1 | Artistic-2.0 | Debian |
| matrixStats | 1.5.0 | Artistic-2.0 | Debian |
| mclust | 6.1.1 | GPL (>= 2) | Debian |
| memoise | 2.0.1 | MIT + file LICENSE | Debian |
| methods | 4.5.0 | Part of R 4.5.0 | R base/recommended (Debian) |
| mgcv | 1.9-3 | GPL (>= 2) | R base/recommended (Debian) |
| mime | 0.12 | GPL | Debian |
| munsell | 0.5.1 | MIT + file LICENSE | Debian |
| nlme | 3.1-168 | GPL (>= 2) | R base/recommended (Debian) |
| openssl | 2.3.2 | MIT + file LICENSE | Debian |
| parallel | 4.5.0 | Part of R 4.5.0 | R base/recommended (Debian) |
| patchwork | 1.3.2 | MIT + file LICENSE | CRAN |
| patchwork | 1.3.0 | MIT + file LICENSE | Debian |
| pillar | 1.10.1 | MIT + file LICENSE | Debian |
| pkgconfig | 2.0.3 | MIT + file LICENSE | Debian |
| pkgKitten | 0.2.4 | GPL (>= 2) | Debian |
| png | 0.1-8 | GPL-2 or GPL-3 | Debian |
| promises | 1.3.2 | MIT + file LICENSE | Debian |
| R6 | 2.6.1 | MIT + file LICENSE | Debian |
| ragg | 1.3.3 | MIT + file LICENSE | Debian |
| rappdirs | 0.3.3 | MIT + file LICENSE | Debian |
| RColorBrewer | 1.1-3 | Apache License 2.0 | Debian |
| Rcpp | 1.0.14 | GPL (>= 2) | Debian |
| RCurl | 1.98-1.16 | BSD_3_clause + file LICENSE | Debian |
| restfulr | 0.0.15 | Artistic-2.0 | Debian |
| Rhtslib | 3.2.0 | LGPL (>= 2) | Debian |
| rjson | 0.2.23 | GPL-2 | Debian |
| rlang | 1.3.0 | MIT + file LICENSE | CRAN |
| rlang | 1.1.5 | MIT + file LICENSE | Debian |
| rmarkdown | 2.29 | GPL-3 | Debian |
| Rsamtools | 2.22.0 | Artistic-2.0 or file LICENSE | Debian |
| rtracklayer | 1.66.0 | Artistic-2.0 + file LICENSE | Debian |
| S4Arrays | 1.6.0 | Artistic-2.0 | Debian |
| S4Vectors | 0.44.0 | Artistic-2.0 | Debian |
| S7 | 1.0.0 | MIT + file LICENSE | CRAN |
| sass | 0.4.9 | MIT + file LICENSE | Debian |
| scales | 1.4.0 | MIT + file LICENSE | CRAN |
| scales | 1.3.0 | MIT + file LICENSE | Debian |
| shape | 1.4.6.1 | GPL (>= 3) | Debian |
| shiny | 1.10.0 | GPL-3 or file LICENSE | Debian |
| snow | 0.4-4 | GPL | Debian |
| sourcetools | 0.1.7-1 | MIT + file LICENSE | Debian |
| SparseArray | 1.6.2 | Artistic-2.0 | Debian |
| splines | 4.5.0 | Part of R 4.5.0 | R base/recommended (Debian) |
| stats | 4.5.0 | Part of R 4.5.0 | R base/recommended (Debian) |
| stats4 | 4.5.0 | Part of R 4.5.0 | R base/recommended (Debian) |
| stringi | 1.8.4 | file LICENSE | Debian |
| SummarizedExperiment | 1.36.0 | Artistic-2.0 | Debian |
| svglite | 2.1.3 | GPL (>= 2) | Debian |
| sys | 3.4.3 | MIT + file LICENSE | Debian |
| systemfonts | 1.2.1 | MIT + file LICENSE | Debian |
| tcltk | 4.5.0 | Part of R 4.5.0 | R base/recommended (Debian) |
| textshaping | 0.3.7 | MIT + file LICENSE | Debian |
| tibble | 3.2.1 | MIT + file LICENSE | Debian |
| tinytex | 0.56 | MIT + file LICENSE | Debian |
| tools | 4.5.0 | Part of R 4.5.0 | R base/recommended (Debian) |
| UCSC.utils | 1.2.0 | Artistic-2.0 | Debian |
| utf8 | 1.2.4 | Apache License (== 2.0) or file LICENSE | Debian |
| utils | 4.5.0 | Part of R 4.5.0 | R base/recommended (Debian) |
| vctrs | 0.7.3 | MIT + file LICENSE | CRAN |
| vctrs | 0.6.5 | MIT + file LICENSE | Debian |
| vipor | 0.4.7 | GPL (>= 2) | Debian |
| viridisLite | 0.4.2 | MIT + file LICENSE | Debian |
| withr | 3.0.2 | MIT + file LICENSE | Debian |
| xfun | 0.51 | MIT + file LICENSE | Debian |
| XML | 3.99-0.18 | BSD_3_clause + file LICENSE | Debian |
| xtable | 1.8-4 | GPL (>= 2) | Debian |
| XVector | 0.46.0 | Artistic-2.0 | Debian |
| yaml | 2.3.10 | BSD_3_clause + file LICENSE | Debian |
| zlibbioc | 1.52.0 | Artistic-2.0 + file LICENSE | Debian |

## Debian packages, by source package

| Source package | Binary packages (version) | Licences (from the DEP-5 copyright file) |
|---|---|---|
| abind | r-cran-abind (1.4-8-1) | LGPL-2+ * |
| acl | libacl1 (2.3.2-2+b1) | GPL-2+, LGPL-2+ |
| adduser | adduser (3.152) | GPL-2+ |
| apt | apt (3.0.4), libapt-pkg7.0 (3.0.4) | BSD-3-clause, Expat, GPL-2+, GPL-2+ and curl |
| attr | libattr1 (1:2.5.2-3) | GPL-2+, LGPL-2+ |
| audit | libaudit-common (1:4.0.2-2+deb13u1), libaudit1 (1:4.0.2-2+deb13u1) | GPL-2, LGPL-2.1 |
| base-files | base-files (13.8+deb13u8) | GPL-2+, verbatim |
| base-passwd | base-passwd (3.6.7) | GPL-2, public-domain |
| bash | bash (5.2.37-2+b10) | BSD-4-clause-UC and MIT-like, GFDL-NIV-1.3, GPL-2+, GPL-3+, GPL-3+ with Bison exception, Latex2e, permissive |
| binutils | binutils (2.44-3), binutils-common (2.44-3), binutils-x86-64-linux-gnu (2.44-3), libbinutils (2.44-3), libctf-nobfd0 (2.44-3), libctf0 (2.44-3), libgprofng0 (2.44-3), libsframe1 (2.44-3) | GPL-3+ (libraries GPL-3+/LGPL) * |
| brotli | libbrotli1 (1.1.0-2+deb13u1) | MIT |
| bzip2 | bzip2 (1.0.8-6), libbz2-1.0 (1.0.8-6) | BSD-variant, GPL-2 |
| ca-certificates | ca-certificates (20250419+deb13u1) | GPL-2+, MPL-2.0 |
| cairo | libcairo2 (1.18.4-1+b1) | LGPL-2.1 or MPL-1.1 * |
| cdebconf | libdebconfclient0 (0.280) | BSD-2-Clause, GPL-2+ |
| cluster | r-cran-cluster (2.1.8.1-1) | GPL-2+ * |
| codetools | r-cran-codetools (0.2-20-1) | GPL * |
| coreutils | coreutils (9.7-3) | FSFULLR, GFDL-NIV-1.3, GPL-3+, GPL-3+ and BSD-4-clause-UC, GPL-3+ and ISC |
| curl | libcurl4t64 (8.14.1-2+deb13u7) | BSD-3-clause, BSD-4-Clause-UC, FSFULLR, GPL-2+ with Autoconf-data exception, GPL-2+ with Libtool exception, ... |
| cyrus-sasl2 | libsasl2-2 (2.1.28+dfsg1-9), libsasl2-modules-db (2.1.28+dfsg1-9) | BSD-2-clause, BSD-2-clause and MIT-CMU, BSD-2.2-clause, BSD-3-Clause-Attribution, BSD-3-Clause-Attribution and IBM-as-is, ... |
| d3 | libjs-d3 (3.5.17-4) | Apache-2.0, BSD-3-Clause, GPL-2+, MIT |
| dash | dash (0.5.12-12) | BSD-3-Clause, BSD-3-clause, GPL-2+, public-domain |
| datatables.js | libjs-jquery-datatables (1.11.5+dfsg-2) | BSD-3-clause, Expat, GPL-2+ |
| db5.3 | libdb5.3t64 (5.3.28+dfsg2-9) | Artistic or BSD-3-clause, BSD-3-clause, BSD-3-clause-fjord, GPL, GPL or Artistic, GPL-3, MIT-old, Ms-PL, Sleepycat and BSD-3-clause, ... |
| debconf | debconf (1.5.91) | BSD-2-clause |
| debian-archive-keyring | debian-archive-keyring (2025.1) | GPL-2+ (keyring data) * |
| debianutils | debianutils (5.23.2) | GPL-2+, SMAIL-GPL, public-domain |
| diffutils | diffutils (1:3.10-4) | FSFAP, FSFULLR, GFDL-NIV-1.3, GPL-2+, GPL-3+, GPL-3+ and FSFULLR, GPL-3+ with autoconf exception, GPL-3+ with texinfo exception, ... |
| dpkg | dpkg (1.22.22), libdpkg-perl (1.22.22) | GPL-2+, public-domain-s-s-d |
| e2fsprogs | libcom-err2 (1.47.2-3+b12) | 0BSD, Apache-2, BSD-3-Clause, BSD-3-Clause-Variant, BSD-4-Clause-CMU, Expat, GPL or MIT-US-export, GPL-2, GPL-2+, ... |
| expat | libexpat1 (2.9.0-1~deb13u1) | MIT |
| findutils | findutils (4.10.0-3) | BSD-3-clause or GPL-3+, BSD-3-clause or LGPL-2.1+, BSD-3-clause or LGPL-3+, FSFAP, FSFULLR, FSFULLR or GPL or LGPL, GFDL-NIV-1.3+, ... |
| fontconfig | fontconfig (2.15.0-2.3), fontconfig-config (2.15.0-2.3), libfontconfig1 (2.15.0-2.3) | MIT-like (fontconfig) * |
| fonts-font-awesome | fonts-font-awesome (5.0.10+really4.7.0~dfsg-4.1) | Expat, GPL-3+, OFL-1.1 |
| fonts-liberation | fonts-liberation (1:2.1.5-3) | GPL-2+, SIL-OFL-1.1 |
| freetype | libfreetype6 (2.13.3+dfsg-1+deb13u2) | BSD-3-Clause, BSL-1.0, Expat, FSFAP, FTL, FTL and Expat, GPL-2+, GPL-3+, MIT-Modern-Variant, MIT-SMC, OpenGroup-MIT, Public-Domain, Zlib |
| fribidi | libfribidi0 (1.0.16-1) | LGPL-2.1+ |
| gawk | gawk (1:5.2.1-2+b1) | GPL-3+ |
| gcc-14 | gcc-14-base (14.2.0-19), libasan8 (14.2.0-19), libatomic1 (14.2.0-19), libcc1-0 (14.2.0-19), libgcc-s1 (14.2.0-19), libgfortran5 (14.2.0-19), libgomp1 (14.2.0-19), libhwasan0 (14.2.0-19), libitm1 (14.2.0-19), liblsan0 (14.2.0-19), libquadmath0 (14.2.0-19), libstdc++6 (14.2.0-19), libtsan2 (14.2.0-19), libubsan1 (14.2.0-19) | GPL-3+ with GCC Runtime Library Exception * |
| gdbm | libgdbm-compat4t64 (1.24-2), libgdbm6t64 (1.24-2) | GFDL-NIV-1.3+, GPL-2+, GPL-3+ |
| glib2.0 | libglib2.0-0t64 (2.84.4-3~deb13u5) | AFL-2.0 or LGPL-2.1+, Apache-2.0 with LLVM exception, CC-BY-SA-3.0, CC0-1.0, CC0-1.0 or Mingw-PD, Expat, FSFULLR, GPL-2+, Iconv-PD, ... |
| glibc | libc-bin (2.41-12+deb13u5), libc-dev-bin (2.41-12+deb13u5), libc6 (2.41-12+deb13u5) | BSD-2-clause or GPL-2, BSD-3-clause-Berkeley, BSD-3-clause-Berkeley and BSD-3-clause-WIDE, BSD-3-clause-Berkeley and DEC, ... |
| gmp | libgmp10 (2:6.3.0+dfsg-3) | GPL-2+ or LGPL-3+, GPL-3+, GPL-3+ with Bison exception |
| gnutls28 | libgnutls30t64 (3.8.9-3+deb13u4) | LGPL-2.1+ (library) * |
| graphite2 | libgraphite2-3 (1.3.14-2+deb13u1) | Artistic or GPL-1+, LGPL-2.1+, LGPL-2.1+ or GPL-2+ or MPL-1.1, LGPL-2.1+ or MPL-1.1 or GPL-2+, custom-sil-open-font-license, public-domain |
| grep | grep (3.11-4) | GPL-3+ |
| gzip | gzip (1.13-1+deb13u1) | FSF-manpages, GFDL-1.3+-no-invariant, GPL-3+ |
| harfbuzz | libharfbuzz0b (10.2.0-1+deb13u1) | Apache-2.0, CC0-1.0, Expat, FSFAP, FSFUL, FSFULLR, GPL-2+ with AutoConf exception, GPL-2+ with Font exception, ... |
| haskell-pandoc | pandoc-data (3.1.11.1-3) | BSD-3-Clause~Glasgow and GPL-2+, BSD-3-clause~JohnMacFarlane or GPL-2+, GPL-2+, WTFPL-2, public-domain |
| highlight.js | libjs-highlight.js (9.18.5+dfsg1-2) | BSD-3-clause, CC-BY-SA-4.0, Expat, GPL-2, LGPL-2.1 |
| hostname | hostname (3.25) | GPL-2 |
| icu | icu-devtools (76.1-4), libicu76 (76.1-4) | GPL-3, MIT |
| init-system-helpers | init-system-helpers (1.69~deb13u1) | BSD-3-clause, GPL-2+ |
| isl | libisl23 (0.27-1) | BSD-2-clause, LGPL-2.1+, MIT, Permission is hereby granted, free of charge, to any person obtaining a copy |
| jansson | libjansson4 (2.14-2+b3) | Expat |
| javascript-common | javascript-common (12+nmu1) | GPL-2+ |
| jbigkit | libjbig0 (2.1-6.1+b2) | GPL-2+ |
| jqueryui | libjs-jquery-ui (1.13.2+dfsg-1) | CC-BY-SA-3.0, CC0, Expat, GPL-2 or Expat |
| json-js | libjs-json (0~20221030+~1.0.8-1) | Apache-2.0, GPL-3+, public-domain |
| keyutils | libkeyutils1 (1.6.3-6) | GPL-2+, LGPL-2+ |
| krb5 | libgssapi-krb5-2 (1.21.3-5+deb13u2), libk5crypto3 (1.21.3-5+deb13u2), libkrb5-3 (1.21.3-5+deb13u2), libkrb5support0 (1.21.3-5+deb13u2) | MIT * |
| lapack | libblas3 (3.12.1-6), liblapack3 (3.12.1-6) | BSD-3-clause, BSD-3-clause-intel |
| lattice | r-cran-lattice (0.22-7-1) | GPL-2+ * |
| lerc | liblerc4 (4.0.0+ds-5) | Apache-2.0 |
| libbsd | libbsd0 (0.12.2-2) | BSD-2-clause, BSD-2-clause-NetBSD, BSD-2-clause-author, BSD-2-clause-verbatim, BSD-3-clause, BSD-3-clause-John-Birrell, ... |
| libcap-ng | libcap-ng0 (0.8.5-4+b1) | GPL-2+, GPL-3, LGPL-2.1+ |
| libcap2 | libcap2 (1:2.75-10+deb13u1+b3) | BSD-3-clause or GPL-2, BSD-3-clause or GPL-2+ |
| libdatrie | libdatrie1 (0.2.13-3+b1) | GPL-2+, LGPL-2.1+ |
| libdeflate | libdeflate0 (1.23-2) | Expat |
| libffi | libffi8 (3.4.8-2) | Expat, GPL, GPL-2+, GPL-3+, MPL-1.1 or GPL-2+ or LGPL-2.1+, X11, public-domain |
| libice | libice6 (2:1.1.1-1) | MIT/X11 * |
| libidn2 | libidn2-0 (2.3.8-2) | Expat, GPL-3+, LGPL-3+ or GPL-2+, Unicode |
| libjpeg-turbo | libjpeg62-turbo (1:2.1.5-4) | BSD-3-clause, BSD-BY-LC-NE, Expat, NTP, Zlib, zlib |
| libjs-jquery-selectize.js | libjs-jquery-selectize.js (0.12.6+dfsg-1.1) | Apache-2.0, Expat |
| libjs-microplugin.js | libjs-microplugin.js (0.0.3+dfsg-1.1) | Apache-2.0 |
| libjs-sifter.js | libjs-sifter.js (0.6.0+dfsg-3) | Apache-2.0 |
| libjs-twitter-bootstrap-datepicker | libjs-twitter-bootstrap-datepicker (1.3.1+dfsg1-4.1) | Apache-2.0 |
| libmd | libmd0 (1.1.0-2+b1) | BSD-2-clause, BSD-2-clause-NetBSD, BSD-3-clause, BSD-3-clause-Aaron-D-Gifford, Beerware, ISC, public-domain-md4, public-domain-md5, ... |
| libpaper | libpaper-utils (2.2.5-0.3+b2), libpaper2 (2.2.5-0.3+b2) | Expat, Expat or GPL-2+, GPL-2, GPL-3+, X11, public-domain |
| libpng1.6 | libpng16-16t64 (1.6.48-1+deb13u6) | Apache-2.0, GPL-2+, GPL-2+ or BSD-like-with-advertising-clause, expat, libpng, libpng OR Apache-2.0 OR BSD-3-clause |
| libpsl | libpsl5t64 (0.21.2-1.1+b1) | Chromium, MIT, gnulib |
| libseccomp | libseccomp2 (2.6.0-2) | LGPL-2.1 |
| libselinux | libselinux1 (3.8.1-1) | GPL-2, public-domain |
| libsemanage | libsemanage-common (3.8.1-1), libsemanage2 (3.8.1-1) | GPL-2, LGPL-2.1+ |
| libsepol | libsepol2 (3.8.1-1) | GPL-2, GPL-2+, LGPL-2.1+, Zlib |
| libsigsegv | libsigsegv2 (2.14-1+b2) | Expat, FSFULL, GPL-2+, GPL-2+ with Autoconf exception, GPL-3+ with Autoconf exception, permissive |
| libsm | libsm6 (2:1.2.6-1) | MIT/X11 * |
| libssh2 | libssh2-1t64 (1.11.1-1+deb13u2) | BSD3, ISC |
| libtasn1-6 | libtasn1-6 (4.20.0-2+deb13u1) | LGPL-2.1+ * |
| libtext-charwidth-perl | libtext-charwidth-perl (0.04-11+b4) | Artistic or GPL-1+ |
| libtext-wrapi18n-perl | libtext-wrapi18n-perl (0.06-10) | Artistic or GPL-1+ |
| libthai | libthai-data (0.1.29-2), libthai0 (0.1.29-2+b1) | GPL-2+, LGPL-2.1+ |
| libtirpc | libtirpc-common (1.3.6+ds-1), libtirpc3t64 (1.3.6+ds-1) | BSD-2-Clause, BSD-3-Clause, BSD-4-Clause, GPL-2, LGPL-2.1+, PERMISSIVE, __AUTO_PERMISSIVE__ |
| libunistring | libunistring5 (1.3-2) | BSD-3-clause or LGPL-2.1+, BSD-3-clause or LGPL-3+, FreeSoftware, GFDL-1.2+ or GPL-3+ or LGPL-3, GFDL-1.3+, GPL-2+, ... |
| libuv1 | libuv1t64 (1.50.0-2) | Apache-2.0, BSD-2-clause, CC-BY-4.0, Expat, GPL3+ with autoconf exception, ISC |
| libwebp | libsharpyuv0 (1.5.0-0.1), libwebp7 (1.5.0-0.1) | Apache-2.0, BSD-3-Clause |
| libx11 | libx11-6 (2:1.8.12-1), libx11-data (2:1.8.12-1) | MIT/X11 * |
| libxau | libxau6 (1:1.0.11-1) | MIT/X11 * |
| libxcb | libxcb-render0 (1.17.0-2+b1), libxcb-shm0 (1.17.0-2+b1), libxcb1 (1.17.0-2+b1) | MIT/X11 * |
| libxcrypt | libcrypt-dev (1:4.4.38-1), libcrypt1 (1:4.4.38-1) | LGPL-2.1+ * |
| libxdmcp | libxdmcp6 (1:1.1.5-1) | MIT/X11 * |
| libxext | libxext6 (2:1.3.4-1+b3) | MIT/X11 * |
| libxml2 | libxml2 (2.12.7+dfsg+really2.9.14-2.1+deb13u3) | ISC, MIT-1 |
| libxrender | libxrender1 (1:0.9.12-1) | MIT/X11 * |
| libxss | libxss1 (1:1.2.3-1+b3) | MIT/X11 * |
| libxt | libxt6t64 (1:1.2.1-1.2+b2) | MIT/X11 * |
| libyaml | libyaml-0-2 (0.2.5-2) | Expat, permissive |
| libzstd | libzstd1 (1.5.7+dfsg-1) | BSD-3-clause or GPL-2, Expat, zlib |
| littler | littler (0.3.21-1), r-cran-littler (0.3.21-1) | GPL-2+ * |
| lua5.4 | liblua5.4-0 (5.4.7-1+b2) | Expat |
| lz4 | liblz4-1 (1.10.0-4) | BSD-2-clause, BSD-2-clause or GPL-2+, GPL-2+ |
| mawk | mawk (1.3.4.20250131-1) | CC-BY-3.0, GPL-2.0-only, X11 |
| mgcv | r-cran-mgcv (1.9-3-1) | GPL-2+ * |
| modernizr | libjs-modernizr (3.13.0-0.1) | MIT |
| mpclib3 | libmpc3 (1.3.1-1+b3) | LGPL-3+ * |
| mpfr4 | libmpfr6 (4.2.2-1) | LGPL-3+ * |
| ncurses | libncursesw6 (6.5+20250216-2), libtinfo6 (6.5+20250216-2), ncurses-base (6.5+20250216-2), ncurses-bin (6.5+20250216-2) | BSD-3-clause, MIT/X11, X11 |
| netbase | netbase (6.5) | GPL-2 |
| nettle | libhogweed6t64 (3.10.1-1), libnettle8t64 (3.10.1-1) | Expat, GAP, GPL-2, GPL-2+, GPL-3+ with Autoconf exception, LGPL-2+, LGPL-3+ or GPL-2+, public-domain |
| nghttp2 | libnghttp2-14 (1.64.0-1.1+deb13u2) | BSD-2-clause, Expat, GPL-3+ with autoconf exception, MIT, all-permissive |
| nghttp3 | libnghttp3-9 (1.8.0-1) | FSFAP, FSFUL, FSFULLR, FSFULLR and MIT, GPL-2+ with Autoconf generic exception, GPL-2+ with Libtool Exception, GPL-3+, ... |
| nlme | r-cran-nlme (3.1.168-1) | GPL-2+ * |
| node-bootstrap-sass | node-bootstrap-sass (3.4.3-2) | Apache-2.0, Expat |
| node-es5-shim | libjs-es5-shim (4.6.7-2) | Expat |
| node-html5shiv | node-html5shiv (3.7.3+dfsg-5) | Expat, expat or GPL-2+ |
| node-jquery | libjs-jquery (3.6.1+dfsg+~3.5.14-1) | Expat |
| node-normalize.css | node-normalize.css (8.0.1-5) | Expat |
| numactl | libnuma1 (2.0.19-1) | LGPL-2.1 (library), GPL-2 (tools) * |
| openldap | libldap2 (2.6.10+dfsg-1) | BSD-3-clause, BSD-3-clause-California, FSF-unlimited, FSF-unlimited and GPL-2+ with Autoconf exception, ... |
| openssl | libssl3t64 (3.5.9-1~deb13u1), openssl (3.5.9-1~deb13u1), openssl-provider-legacy (3.5.9-1~deb13u1) | Apache-2.0, Artistic or GPL-1+ |
| p11-kit | libp11-kit0 (0.25.5-3) | Apache-2.0, BSD-3-clause, FSFAP, FSFULLR, GPL-2+ with Autoconf-data exception, GPL-3+ with Autoconf-data exception, ISC, LGPL-2.1+, X11, ... |
| pam | libpam-modules (1.7.0-5), libpam-modules-bin (1.7.0-5), libpam-runtime (1.7.0-5), libpam0g (1.7.0-5) | BSD-3-clause or GPL, BSD-tcp_wrappers, Beerware, GPL-2, GPL-2+, GPL-3, GPL-3+ with Bison exception, LGPL-2+, public-domain |
| pandoc | pandoc (3.1.11.1+ds-2) | GPL-2+, GPL-3+ |
| pango1.0 | libpango-1.0-0 (1.56.3-1), libpangocairo-1.0-0 (1.56.3-1), libpangoft2-1.0-0 (1.56.3-1) | Apache-2 and Bitstream-Vera and OFL-1.1, Chromium-BSD-style, Example, LGPL-2+, LGPL-2+ and ICU, LGPL-2+ and LGPL-2.1+, LGPL-2+ and TCL, ... |
| patch | patch (2.8-2+deb13u1) | GPL-3+ |
| pcre2 | libpcre2-8-0 (10.46-1~deb13u3) | BSD-2-clause, BSD-3-clause, BSD-3-clause-Cambridge with BINARY LIBRARY-LIKE PACKAGES exception, X11, public-domain |
| perl | libperl5.40 (5.40.1-6+deb13u1), perl (5.40.1-6+deb13u1), perl-base (5.40.1-6+deb13u1), perl-modules-5.40 (5.40.1-6+deb13u1) | Artistic, Artistic or GPL-1+, Artistic or GPL-1+ or Artistic-dist, Artistic-dist, BSD-3-clause, BSD-3-clause-with-weird-numbering, BZIP, ... |
| pixman | libpixman-1-0 (0.44.0-3) | MIT * |
| popper.js | libjs-popper.js (1.16.1+ds-6) | Expat |
| prettify.js | libjs-prettify (2015.12.04+dfsg-1.1) | Apache-2.0, Expat |
| procps | libproc2-0 (2:4.0.4-9), procps (2:4.0.4-9) | GPL-2.0+, LGPL-2.0+, LGPL-2.1+ |
| r-base | r-base-core (4.5.0-3) | GPL-2+ * |
| r-bioc-biobase | r-bioc-biobase (2.66.0-2) | Artistic-2.0, BOLA-1.1 |
| r-bioc-biocgenerics | r-bioc-biocgenerics (0.52.0-2) | Artistic-2.0, GPL-2+ |
| r-bioc-biocio | r-bioc-biocio (1.16.0+dfsg-2) | Artistic-2.0 |
| r-bioc-biocparallel | r-bioc-biocparallel (1.40.0-2) | GPL-2 |
| r-bioc-biostrings | r-bioc-biostrings (2.74.1+dfsg-2) | Artistic-2.0 |
| r-bioc-complexheatmap | r-bioc-complexheatmap (2.22.0+dfsg-2) | Expat |
| r-bioc-delayedarray | r-bioc-delayedarray (0.32.0+dfsg-2) | Artistic-2.0 |
| r-bioc-genomeinfodb | r-bioc-genomeinfodb (1.42.3+dfsg-1) | Artistic-2.0 |
| r-bioc-genomeinfodbdata | r-bioc-genomeinfodbdata (1.2.13-2) | Artistic-2.0 |
| r-bioc-genomicalignments | r-bioc-genomicalignments (1.42.0-2) | Artistic-2.0 |
| r-bioc-genomicranges | r-bioc-genomicranges (1.58.0+dfsg-2) | Artistic-2.0 |
| r-bioc-iranges | r-bioc-iranges (2.40.1-3) | Artistic-2.0 |
| r-bioc-matrixgenerics | r-bioc-matrixgenerics (1.18.1-1) | Artistic-2.0 |
| r-bioc-rhtslib | r-bioc-rhtslib (3.2.0+dfsg-2) | LGPL-2+, MIT, Various_BSD-3-Clause |
| r-bioc-rsamtools | r-bioc-rsamtools (2.22.0+dfsg-2) | Artistic-2.0 |
| r-bioc-rtracklayer | r-bioc-rtracklayer (1.66.0-3) | Artistic-2.0, all_use, all_use_kentlib |
| r-bioc-s4arrays | r-bioc-s4arrays (1.6.0+dfsg-2) | Artistic-2.0 |
| r-bioc-s4vectors | r-bioc-s4vectors (0.44.0+dfsg-2) | Artistic-2.0 |
| r-bioc-sparsearray | r-bioc-sparsearray (1.6.2+dfsg-2) | Artistic-2.0 |
| r-bioc-summarizedexperiment | r-bioc-summarizedexperiment (1.36.0+dfsg-2) | Artistic-2.0 |
| r-bioc-ucsc.utils | r-bioc-ucsc.utils (1.2.0+ds-2) | Artistic-2.0 |
| r-bioc-xvector | r-bioc-xvector (0.46.0-2) | Artistic-2.0 |
| r-bioc-zlibbioc | r-bioc-zlibbioc (1.52.0+dfsg-2) | Artistic-2.0 |
| r-cran-askpass | r-cran-askpass (1.2.1-1) | MIT |
| r-cran-base64enc | r-cran-base64enc (0.1-3-3) | GPL-2 or GPL-3, GPL-3 |
| r-cran-beeswarm | r-cran-beeswarm (0.4.0-1+b1) | Artistic-2.0 |
| r-cran-bh | r-cran-bh (1.84.0-1) | BSL-1.0 * |
| r-cran-bitops | r-cran-bitops (1.0-9-1) | GPL-2+ |
| r-cran-bslib | r-cran-bslib (0.9.0+dfsg-3) | BSD-3-clause, MIT, SIL-OFL-1.1 |
| r-cran-cachem | r-cran-cachem (1.1.0-1) | MIT |
| r-cran-cairo | r-cran-cairo (1.6-2-1) | GPL-2 |
| r-cran-circlize | r-cran-circlize (0.4.16+dfsg-1) | MIT |
| r-cran-cli | r-cran-cli (3.6.4-1) | BSD-2-Clause, Expat |
| r-cran-clue | r-cran-clue (0.3-66-1) | GPL-2 |
| r-cran-colorspace | r-cran-colorspace (2.1-1+dfsg-1) | BSD-3-clause |
| r-cran-commonmark | r-cran-commonmark (1.9.5-1) | BSD-2-clause |
| r-cran-cpp11 | r-cran-cpp11 (0.5.2-1) | Expat |
| r-cran-crayon | r-cran-crayon (1.5.3-1) | Expat |
| r-cran-curl | r-cran-curl (6.2.1+dfsg-1) | MIT |
| r-cran-data.table | r-cran-data.table (1.17.0+dfsg-1) | GPL-2+ |
| r-cran-digest | r-cran-digest (0.6.37-1) | GPL-2+ * |
| r-cran-doparallel | r-cran-doparallel (1.0.17-1) | GPL-2 |
| r-cran-evaluate | r-cran-evaluate (1.0.3-1) | GPL-2+ |
| r-cran-fansi | r-cran-fansi (1.0.6-2) | GPL-2+ |
| r-cran-farver | r-cran-farver (2.1.2-1) | MIT |
| r-cran-fastmap | r-cran-fastmap (1.2.0-1) | MIT |
| r-cran-fontawesome | r-cran-fontawesome (0.5.3-1) | MIT, OFL-1.1 |
| r-cran-foreach | r-cran-foreach (1.5.2-1) | Apache-2.0 * |
| r-cran-formatr | r-cran-formatr (1.14-2) | GPL-3, MIT |
| r-cran-fs | r-cran-fs (1.6.5+dfsg-1) | BSD-3-clause, Expat |
| r-cran-futile.logger | r-cran-futile.logger (1.4.3-4) | LGPL-3 |
| r-cran-futile.options | r-cran-futile.options (1.0.1-3) | LGPL-3 |
| r-cran-getoptlong | r-cran-getoptlong (1.0.5+dfsg-1) | Artistic, GPL-1+ or Artistic, MIT |
| r-cran-ggbeeswarm | r-cran-ggbeeswarm (0.7.2-1) | GPL-2+ |
| r-cran-ggplot2 | r-cran-ggplot2 (3.5.1+dfsg-1) | GPL-2.0+ |
| r-cran-ggrepel | r-cran-ggrepel (0.9.6-1) | GPL-3 |
| r-cran-globaloptions | r-cran-globaloptions (0.1.2-1) | MIT |
| r-cran-glue | r-cran-glue (1.8.0-1) | Expat |
| r-cran-gtable | r-cran-gtable (0.3.6+dfsg-1) | GPL-2.0+ |
| r-cran-highr | r-cran-highr (0.11+dfsg-1) | GPL-3 |
| r-cran-htmltools | r-cran-htmltools (0.5.8.1-1) | GPL-2+ |
| r-cran-httpuv | r-cran-httpuv (1.6.15+dfsg-1) | GPL-3, Node |
| r-cran-httr | r-cran-httr (1.4.7+dfsg-1) | MIT |
| r-cran-isoband | r-cran-isoband (0.2.7-1) | MIT |
| r-cran-iterators | r-cran-iterators (1.0.14-1) | Apache-2.0 * |
| r-cran-jquerylib | r-cran-jquerylib (0.1.4+dfsg-4) | MIT |
| r-cran-jsonlite | r-cran-jsonlite (1.9.1+dfsg-1) | Expat |
| r-cran-knitr | r-cran-knitr (1.50+dfsg-1) | GPL-3+ |
| r-cran-labeling | r-cran-labeling (0.4.3-1) | MIT |
| r-cran-lambda.r | r-cran-lambda.r (1.2.4-2) | LGPL-3 |
| r-cran-later | r-cran-later (1.4.1+dfsg-1) | GPL-2+ |
| r-cran-lifecycle | r-cran-lifecycle (1.0.4+dfsg-1) | GPL-3 |
| r-cran-magrittr | r-cran-magrittr (2.0.3-1) | MIT |
| r-cran-mass | r-cran-mass (7.3-65-1) | GPL-2 | GPL-3 * |
| r-cran-matrixstats | r-cran-matrixstats (1.5.0-1) | Artistic-2.0 |
| r-cran-mclust | r-cran-mclust (6.1.1-1) | GPL-2+ |
| r-cran-memoise | r-cran-memoise (2.0.1-1) | Expat, GPL-2+ |
| r-cran-mime | r-cran-mime (0.12-2) | GPL-2, GPL-3 |
| r-cran-munsell | r-cran-munsell (0.5.1-1) | Expat |
| r-cran-openssl | r-cran-openssl (2.3.2+dfsg-1) | MIT |
| r-cran-patchwork | r-cran-patchwork (1.3.0-1) | MIT |
| r-cran-pillar | r-cran-pillar (1.10.1+dfsg-1) | GPL-3 |
| r-cran-pkgconfig | r-cran-pkgconfig (2.0.3-2) | MIT |
| r-cran-pkgkitten | r-cran-pkgkitten (0.2.4-1) | GPL-2+ * |
| r-cran-png | r-cran-png (0.1-8-1+b1) | GPL-2+ |
| r-cran-promises | r-cran-promises (1.3.2+dfsg-1) | MIT |
| r-cran-r6 | r-cran-r6 (2.6.1-1) | MIT |
| r-cran-ragg | r-cran-ragg (1.3.3-1) | AGG, Expat |
| r-cran-rappdirs | r-cran-rappdirs (0.3.3-1) | MIT |
| r-cran-rcurl | r-cran-rcurl (1.98-1.16+dfsg-1) | BSD-3-Clause, Curl, GPL-2+, MPL1.1 or GPL-2+ |
| r-cran-restfulr | r-cran-restfulr (0.0.15-1) | Artistic-2.0 |
| r-cran-rjson | r-cran-rjson (0.2.23-1) | GPL-2, GPL-2+ |
| r-cran-rlang | r-cran-rlang (1.1.5-3) | BSD-2-clause, MIT |
| r-cran-rmarkdown | r-cran-rmarkdown (2.29+dfsg-1) | BSD-3-clause, CC-BY-4.0, GPL-3, MIT, public_domain |
| r-cran-sass | r-cran-sass (0.4.9+dfsg-1) | Boost-1.0, MIT |
| r-cran-scales | r-cran-scales (1.3.0-1) | Expat |
| r-cran-shape | r-cran-shape (1.4.6.1-1) | GPL-3+ |
| r-cran-shiny | r-cran-shiny (1.10.0+dfsg-2) | Apache-2.0, BDS-3-clause, Expat, GPL-2+, GPL-3, MIT |
| r-cran-sourcetools | r-cran-sourcetools (0.1.7-1-1) | MIT |
| r-cran-stringi | r-cran-stringi (1.8.4-1+b1) | BSD-3-clause |
| r-cran-svglite | r-cran-svglite (2.1.3-2) | GPL-2+ |
| r-cran-sys | r-cran-sys (3.4.3-1) | MIT |
| r-cran-systemfonts | r-cran-systemfonts (1.2.1-1) | MIT |
| r-cran-textshaping | r-cran-textshaping (0.3.7-2) | MIT |
| r-cran-tibble | r-cran-tibble (3.2.1+dfsg-3) | Expat |
| r-cran-tinytex | r-cran-tinytex (0.56-1) | Expat |
| r-cran-utf8 | r-cran-utf8 (1.2.4-1) | Apache-2.0, UNICODE |
| r-cran-vctrs | r-cran-vctrs (0.6.5-1) | GPL-3 |
| r-cran-vipor | r-cran-vipor (0.4.7-1) | GPL-2+ |
| r-cran-viridislite | r-cran-viridislite (0.4.2-2) | MIT * |
| r-cran-withr | r-cran-withr (3.0.2+dfsg-1) | GPL-2+ |
| r-cran-xfun | r-cran-xfun (0.51+dfsg-1) | Expat |
| r-cran-xml | r-cran-xml (3.99-0.18-1) | BSD-3-Clause * |
| r-cran-xtable | r-cran-xtable (1:1.8-4-2) | GPL-2 |
| r-cran-yaml | r-cran-yaml (2.3.10-1) | GPL-3, Syck, Vanderbilt, libyaml |
| rcolorbrewer | r-cran-rcolorbrewer (1.1-3-1) | Apache-2.0 * |
| rcpp | r-cran-rcpp (1.0.14-1) | GPL-2+ * |
| readline | libreadline8t64 (8.2-6), readline-common (8.2-6) | GFDL-NIV-1.3+, GPL-2+, GPL-3, GPL-3+, ISC-no-attribution |
| rmatrix | r-cran-matrix (1.7-3-1) | GPL-2+ (parts LGPL-2.1+) * |
| rpcsvc-proto | rpcsvc-proto (1.4.3-1) | BSD-3-clause, GPL-2+-autoconf-exception, GPL-3+-autoconf-exception, MIT, permissive-autoconf-m4, permissive-autoconf-m4-no-warranty, ... |
| rtmpdump | librtmp1 (2.4+20151223.gitfa8646d.1-2+b5) | LGPL-2.1 (librtmp), GPL-2 (tools) * |
| rust-sequoia-sqv | sqv (1.3.0-3+b2) | LGPL-2.0-or-later |
| sed | sed (4.9-2+deb13u1) | BSD-4-clause-UC, BSL-1, GFDL-NIV-1.3+, GPL-3+, GPL-3+ and ISC, X11, pcre |
| sensible-utils | sensible-utils (0.0.25) | All-permissive, GPL-2+, configure, installsh |
| shadow | login.defs (1:4.17.4-2), passwd (1:4.17.4-2) | BSD-3-clause, GPL-1, GPL-2+ |
| snow | r-cran-snow (1:0.4.4-2) | GPL-2 * |
| sqlite3 | libsqlite3-0 (3.46.1-7+deb13u2) | GPL-2+, public-domain |
| systemd | libsystemd0 (257.13-1~deb13u1), libudev1 (257.13-1~deb13u1) | CC0-1.0, Expat, GPL-2 with Linux-syscall-note exception, GPL-2+, LGPL-2.1+, public-domain |
| sysvinit | sysvinit-utils (3.14-4) | GPL-2.0, GPL-2.0+, GPL-3.0, LGPL-2.1+ |
| tar | tar (1.35+dfsg-3.1) | GPL-2+, GPL-3+, GPL-3+ with Bison exception, LGPL-2.1+, LGPL-3+ |
| tcl8.6 | libtcl8.6 (8.6.16+dfsg-1) | TCL (BSD-style) * |
| tiff | libtiff6 (4.7.0-3+deb13u3) | Hylafax |
| tk8.6 | libtk8.6 (8.6.16-1) | TCL (BSD-style) * |
| twitter-bootstrap3 | fonts-glyphicons-halflings (1.009~3.4.1+dfsg-6), libjs-bootstrap (3.4.1+dfsg-6) | CC-BY-3.0, Expat, Expat and BSD-3-clause |
| twitter-bootstrap4 | libjs-bootstrap4 (4.6.2+dfsg-1) | Expat, GPL-3+ |
| tzdata | tzdata (2026f-0+deb13u1) | public-domain |
| ucf | ucf (3.0052) | GPL-2 |
| unzip | unzip (6.0-29+deb13u1) | Info-ZIP * |
| util-linux | bsdutils (1:2.41.5-0+deb13u1), libblkid1 (2.41.5-0+deb13u1), liblastlog2-2 (2.41.5-0+deb13u1), libmount1 (2.41.5-0+deb13u1), libsmartcols1 (2.41.5-0+deb13u1), libuuid1 (2.41.5-0+deb13u1), login (1:4.16.0-2+really2.41.5-0+deb13u1), mount (2.41.5-0+deb13u1), util-linux (2.41.5-0+deb13u1) | BSD-2-clause, BSD-3-clause, BSD-4-clause, BSLA, Expat, GPL-2, GPL-2+, GPL-3+, ISC, LGPL, LGPL-2+, LGPL-2.1+, LGPL-3+, public-domain |
| xdg-utils | xdg-utils (1.2.1-2) | Expat |
| xft | libxft2 (2.3.6-1+b4) | MIT/X11 * |
| xorg | x11-common (1:7.7+24+deb13u1) | MIT/X11 * |
| xxhash | libxxhash0 (0.8.3-2) | BSD-2-clause, BSD-2-clause or GPL-2+, GPL-2+ |
| xz-utils | liblzma5 (5.8.1-1+deb13u2), xz-utils (5.8.1-1+deb13u2) | 0BSD, FSFUL, FSFULLR, GPL-2+, GPL-3.0-or-later-WITH-Autoconf-exception-macro, LGPL-2.1+, PD, PD-debian, noderivs, none, ... |
| zip | zip (3.0-15+deb13u1) | Info-ZIP * |
| zlib | zlib1g (1:1.3.dfsg+really1.3.1-1+deb13u1), zlib1g-dev (1:1.3.dfsg+really1.3.1-1+deb13u1) | Zlib |
