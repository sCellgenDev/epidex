# Licence

epidex is released under the **MIT licence**
([`LICENSE`](https://github.com/scellgendev/epidex/blob/main/LICENSE)): use, copy,
modify and redistribute it freely, keeping the copyright and licence notice.
The same applies to this documentation, whose source is part of the
repository (`website/`).

## Third-party software in the image

The container image bundles third-party software under its own licences. The
full list, with versions, is
[`THIRD_PARTY_LICENSES.md`](https://github.com/scellgendev/epidex/blob/main/containers/THIRD_PARTY_LICENSES.md),
generated from the image itself.

| Ecosystem | Packages | Licences |
|---|---|---|
| Tools built from source | htslib, samtools, minimap2, STAR, seqkit | all MIT |
| Python | 51, plus epidex | 49 permissive (MIT, BSD, Apache, PSF); 2 MPL-2.0 |
| R | 152 packages | mostly permissive; R itself and about 40 packages GPL or LGPL; `data.table` MPL-2.0 |
| Debian (trixie `main`) | 288 source packages | permissive, LGPL and GPL; `main` admits no field-of-use restrictions |

No component restricts commercial use or redistribution, and no code from
other projects is copied into epidex itself.

## What this means for you

**Building the image yourself** from `containers/epidex.def`: the repository
distributes only the recipe and epidex's own code. Building it obtains each
package from its source (Debian, PyPI, GitHub) under that package's own
licence.

**Distributing a built image** (a container registry, Zenodo, a `.sif` shared
with another lab): that redistributes every package in it, so:

- keep the licence notices the image carries:
  `/usr/share/doc/<package>/copyright` for every Debian package,
  `/opt/tools/share/licenses/` for the tools built from source, and
  `/usr/share/licenses/epidex/` (epidex's `LICENSE` and
  `THIRD_PARTY_LICENSES.md`);
- for the GPL and LGPL components, make the corresponding source available.
  The package names and versions in `THIRD_PARTY_LICENSES.md`, with
  <https://sources.debian.org> and the upstream project URLs, serve for that.

**Using the image** to run the pipeline places no obligations on your data or
results.

**epidex's own licence** is not constrained by its dependencies: it calls the
GPL tools as separate programs, and the Python libraries it imports are
permissively licensed. (The QC report's R code loads GPL R packages; the usual
reading is that R scripts are not derivative works of the packages they load.)
