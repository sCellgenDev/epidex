#!/usr/bin/env bash
#
# Build a small test reference from a full Ensembl assembly: the chromosomes
# in CHROMS (space separated, default "1"), from FASTA_IN and GTF_IN into OUT_DIR.
#
# The shipped Ensembl files are plain gzip, which samtools faidx cannot index.
# This extracts the two chromosomes in a single streaming pass and rewrites them
# as bgzip, then builds .fai/.gzi, chrom.sizes and a minimap2 .mmi.
#
# Ensembl contigs carry no "chr" prefix: they are named 1..19, X, Y, MT.
#
set -euo pipefail

CHROMS="${CHROMS:-1}"
SRC_DIR="${SRC_DIR:-$(cd "$(dirname "$0")/../.." && pwd)/references}"
FASTA_IN="${FASTA_IN:-$SRC_DIR/Mus_musculus.GRCm39.dna_sm.primary_assembly.fa.gz}"
GTF_IN="${GTF_IN:-$SRC_DIR/Mus_musculus.GRCm39.116.gtf.gz}"
OUT_DIR="${OUT_DIR:-$SRC_DIR/mus_musculus/GRCm39_chr1}"
THREADS="${THREADS:-4}"

for tool in bgzip samtools awk; do
    command -v "$tool" >/dev/null || { echo "ERROR: $tool not found on PATH" >&2; exit 1; }
done
[[ -f $FASTA_IN ]] || { echo "ERROR: missing $FASTA_IN" >&2; exit 1; }
[[ -f $GTF_IN   ]] || { echo "ERROR: missing $GTF_IN"   >&2; exit 1; }

mkdir -p "$OUT_DIR"
FASTA_OUT="$OUT_DIR/genome.fa.gz"
GTF_OUT="$OUT_DIR/genes.gtf.gz"
SIZES_OUT="$OUT_DIR/chrom.sizes"
MMI_OUT="$OUT_DIR/genome.mmi"

# Decompressor: the inputs are plain gzip, so bgzip -d would refuse them.
gz() { gzip -cd "$1"; }

echo ">> extracting chromosomes [$CHROMS] from $(basename "$FASTA_IN")"
gz "$FASTA_IN" \
  | awk -v want="$CHROMS" '
      BEGIN { n = split(want, a, / +/); for (i = 1; i <= n; i++) keep[a[i]] = 1 }
      /^>/  { split(substr($0, 2), h, /[ \t]/); emit = (h[1] in keep) }
      emit
    ' \
  | bgzip -@ "$THREADS" > "$FASTA_OUT"

echo ">> indexing fasta"
samtools faidx "$FASTA_OUT"
cut -f1,2 "$FASTA_OUT.fai" > "$SIZES_OUT"

echo ">> extracting matching GTF records"
gz "$GTF_IN" \
  | awk -v want="$CHROMS" '
      BEGIN { n = split(want, a, / +/); for (i = 1; i <= n; i++) keep[a[i]] = 1 }
      /^#/     { print; next }
      $1 in keep
    ' \
  | bgzip -@ "$THREADS" > "$GTF_OUT"
tabix -p gff "$GTF_OUT" 2>/dev/null || echo "   (tabix skipped: GTF not coordinate-sorted)"

if command -v minimap2 >/dev/null; then
    echo ">> building minimap2 index"
    minimap2 -x sr -d "$MMI_OUT" "$FASTA_OUT"
else
    echo ">> minimap2 not on PATH, skipping .mmi (the pipeline builds it in PREPARE_GENOME)"
fi

echo
echo "Done. $OUT_DIR"
awk '{ printf "  %-6s %12d bp\n", $1, $2; t += $2 } END { printf "  %-6s %12d bp total\n", "", t }' "$SIZES_OUT"
ls -la "$OUT_DIR"
