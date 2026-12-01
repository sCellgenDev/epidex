#!/bin/sh
# Build stage of the pipeline image: compiles htslib, samtools, minimap2 and
# STAR, fetches seqkit, and builds the Python wheels into /wheels, everything
# under /opt/tools. Run by both recipes, containers/epidex.def (Apptainer) and
# containers/Dockerfile, so the two images are built the same way. Expects
# /build/requirements.txt; works on x86_64 and aarch64.
set -eu
export DEBIAN_FRONTEND=noninteractive
HTSLIB_VERSION=1.21
SAMTOOLS_VERSION=1.21
MINIMAP2_VERSION=2.28
SEQKIT_VERSION=2.9.0
STAR_VERSION=2.7.11b

apt-get update && apt-get install -y --no-install-recommends \
    build-essential ca-certificates curl git xz-utils xxd \
    zlib1g-dev libbz2-dev liblzma-dev libcurl4-openssl-dev libssl-dev \
    libdeflate-dev libncurses-dev
rm -rf /var/lib/apt/lists/*

# Docker supplies TARGETARCH; here it has to be derived.
case "$(uname -m)" in
    x86_64)  ARCH=amd64 ;;
    aarch64) ARCH=arm64 ;;
    *) echo "unsupported architecture $(uname -m)" >&2; exit 1 ;;
esac

mkdir -p /build && cd /build

curl -fsSL "https://github.com/samtools/htslib/releases/download/${HTSLIB_VERSION}/htslib-${HTSLIB_VERSION}.tar.bz2" | tar xj --no-same-owner
cd htslib-${HTSLIB_VERSION}
./configure --prefix=/opt/tools --enable-libcurl --with-libdeflate
make -j"$(nproc)" && make install
cd /build

curl -fsSL "https://github.com/samtools/samtools/releases/download/${SAMTOOLS_VERSION}/samtools-${SAMTOOLS_VERSION}.tar.bz2" | tar xj --no-same-owner
cd samtools-${SAMTOOLS_VERSION}
./configure --prefix=/opt/tools --with-htslib=/opt/tools
make -j"$(nproc)" && make install
cd /build

# minimap2 needs an explicit arch switch on aarch64 (SIMD via NEON)
curl -fsSL "https://github.com/lh3/minimap2/archive/refs/tags/v${MINIMAP2_VERSION}.tar.gz" | tar xz --no-same-owner
cd minimap2-${MINIMAP2_VERSION}
if [ "$ARCH" = "arm64" ]; then
    make arm_neon=1 aarch64=1 -j"$(nproc)"
else
    make -j"$(nproc)"
fi
install -m755 minimap2 /opt/tools/bin/minimap2
cd /build

# STAR ships x86_64 binaries only, so build from source on every arch.
curl -fsSL "https://github.com/alexdobin/STAR/archive/refs/tags/${STAR_VERSION}.tar.gz" | tar xz --no-same-owner
cd STAR-${STAR_VERSION}/source
make STAR CXXFLAGS_SIMD="-std=c++11" -j"$(nproc)"
install -m755 STAR /opt/tools/bin/STAR
cd /build

# seqkit: prebuilt static Go binary for both arches
curl -fsSL "https://github.com/shenwei356/seqkit/releases/download/v${SEQKIT_VERSION}/seqkit_linux_${ARCH}.tar.gz" | tar xz --no-same-owner
install -m755 seqkit /opt/tools/bin/seqkit

# The licence texts of the tools above. Their MIT licences require the
# notice to travel with every copy, binaries included. The seqkit release
# tarball holds only the binary, so its licence is fetched from the tag.
install -Dm644 htslib-${HTSLIB_VERSION}/LICENSE /opt/tools/share/licenses/htslib/LICENSE
install -Dm644 samtools-${SAMTOOLS_VERSION}/LICENSE /opt/tools/share/licenses/samtools/LICENSE
install -Dm644 minimap2-${MINIMAP2_VERSION}/LICENSE.txt /opt/tools/share/licenses/minimap2/LICENSE
install -Dm644 STAR-${STAR_VERSION}/LICENSE /opt/tools/share/licenses/STAR/LICENSE
mkdir -p /opt/tools/share/licenses/seqkit
curl -fsSL "https://raw.githubusercontent.com/shenwei356/seqkit/v${SEQKIT_VERSION}/LICENSE" \
    -o /opt/tools/share/licenses/seqkit/LICENSE

pip wheel --wheel-dir /wheels -r /build/requirements.txt
strip --strip-unneeded /opt/tools/bin/* 2>/dev/null || true
