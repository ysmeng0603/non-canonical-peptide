#!/usr/bin/env bash
# The upstream scripts rely heavily on hard-coded relative paths (./software ./reference ./circpeptide4 ...),
# so here we symlink them under /work to the unified mount points, avoiding any changes to upstream code.
set -euo pipefail

: "${REF_ROOT:=/refs}"
: "${DATA_ROOT:=/data}"
: "${WORK_ROOT:=/work}"
: "${SOFTWARE_ROOT:=/opt/software}"

link() {  # link <target> <linkname>
  local t="$1" l="$2"
  [ -e "$t" ] || return 0
  if [ -e "$l" ] && [ ! -L "$l" ]; then
    echo "[warn] $l already exists and is not a symlink, skipping"
    return 0
  fi
  ln -sfn "$t" "$l"
}

mkdir -p "$WORK_ROOT"
cd "$WORK_ROOT"

# Reference sequences / annotation
link "$REF_ROOT/data/genome"     "$WORK_ROOT/reference/genome"
link "$REF_ROOT/data/annotation" "$WORK_ROOT/reference/annotation"
mkdir -p "$WORK_ROOT/reference"
# Specific file names referenced by upstream (the .gz-stripped versions are unpacked by each stage)
ln -sfn "$REF_ROOT/data/genome/GRCh38.primary_assembly.genome.fa.gz"     "$WORK_ROOT/reference/GRCh38.primary_assembly.genome.fa.gz"
ln -sfn "$REF_ROOT/data/annotation/gencode.v44.primary_assembly.annotation.gtf.gz" "$WORK_ROOT/reference/gencode.v44.primary_assembly.annotation.gtf.gz"
ln -sfn "$REF_ROOT/data/annotation/gencode.v49.primary_assembly.annotation.gtf.gz" "$WORK_ROOT/reference/gencode.v49.primary_assembly.annotation.gtf.gz"
ln -sfn "$REF_ROOT/data/annotation/gencode.v49.long_noncoding_RNAs.gtf.gz" "$WORK_ROOT/reference/gencode.v49.long_noncoding_RNAs.gtf.gz"
ln -sfn "$REF_ROOT/data/annotation/Homo_sapiens.GRCh38.113.gtf.gz" "$WORK_ROOT/reference/Homo_sapiens.GRCh38.113.gtf.gz"

# Third-party software (upstream uses both ./software and ./softs; both point here)
link "$SOFTWARE_ROOT" "$WORK_ROOT/software"
link "$SOFTWARE_ROOT" "$WORK_ROOT/softs"

# Raw data
link "$DATA_ROOT" "$WORK_ROOT/data"

# Upstream scripts
link /opt/upstream "$WORK_ROOT/upstream"

echo "[setup_links] symlinks ready: $(pwd)"
ls -l "$WORK_ROOT" | sed 's/^/  /'