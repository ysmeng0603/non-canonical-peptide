#!/usr/bin/env bash
# Build the bwa / bowtie2 indices required for circRNA detection
#
# Why two index sets are needed:
#   - find_circ / circRNA_finder use bowtie2 + STAR
#   - CIRCexplorer2 / CIRI2    use bwa mem
# The STAR index reuses work/result/stage1/star_index, already built by stage1.
#
# Input:  refs/genome/GRCh38.primary_assembly.genome.fa.gz
# Output (refs/circ_index/):
#   genome.fa           decompressed copy (bwa/bowtie2 need a plain FASTA)
#   bwa/hg38.*          bwa index
#   bowtie2/hg38.*      bowtie2-build
set -euo pipefail

DOCKER_DIR="$(cd "$(dirname "$0")/.." && pwd)"
REF_DIR="${REF_ROOT:-$DOCKER_DIR/refs}"
IMAGE="${IMAGE:-ncpeak/base:0.6}"
THREADS="${THREADS:-8}"
OUT="$REF_DIR/data/circ_index"

mkdir -p "$OUT/bwa" "$OUT/bowtie2"
chmod -R a+rwX "$OUT" 2>/dev/null || true

echo "=== [1/3] Decompressing the genome (bwa/bowtie2 do not accept gz) ==="
if [ ! -s "$OUT/genome.fa" ]; then
  docker run --rm -v "$REF_DIR:/refs:ro" -v "$OUT:/out" "$IMAGE" bash -c \
    "set -e; zcat /refs/data/genome/GRCh38.primary_assembly.genome.fa.gz > /out/genome.fa; ls -l /out/genome.fa"
else
  echo "  already present, skipping"
fi

echo "=== [2/3] bwa index ==="
if [ ! -s "$OUT/bwa/hg38.bwt" ]; then
  docker run --rm -v "$OUT:/out" "$IMAGE" bash -lc \
    "set -e; export PATH=/opt/conda/envs/py3/bin:\$PATH
     cd /out
     bwa index -p bwa/hg38 -a bwtsw genome.fa 2>&1 | tail -3
     ls -lh bwa/"
else
  echo "  already present, skipping"
fi

echo "=== [3/3] bowtie2-build ==="
if [ ! -s "$OUT/bowtie2/hg38.1.bt2" ]; then
  docker run --rm -v "$OUT:/out" "$IMAGE" bash -lc \
    "set -e; export PATH=/opt/conda/envs/py3/bin:\$PATH
     cd /out
     bowtie2-build --threads $THREADS genome.fa bowtie2/hg38 2>&1 | tail -3
     ls -lh bowtie2/"
else
  echo "  already present, skipping"
fi

echo "=== Verify ==="
for f in bwa/hg38.bwt bwa/hg38.sa bowtie2/hg38.1.bt2 bowtie2/hg38.rev.1.bt2; do
  [ -s "$OUT/$f" ] && echo "  OK $f" || { echo "  [ERR] missing $f"; exit 1; }
done
du -sh "$OUT"/* 2>/dev/null
echo "=== Index ready: $OUT ==="