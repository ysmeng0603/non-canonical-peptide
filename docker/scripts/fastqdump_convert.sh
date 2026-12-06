#!/usr/bin/env bash
# Convert SRA to FASTQ with fastq-dump (verified reliable for SRR4785812/5813;
# fasterq-dump hangs on these files).
# Usage: ./fastqdump_convert.sh SRR4785813 [max_reads]
set -uo pipefail
DOCKER_DIR="$(cd "$(dirname "$0")/.." && pwd)"
REPO_DIR="$(dirname "$DOCKER_DIR")"
RUNS="$REPO_DIR/runs"
OUT_BASE="$DOCKER_DIR/data/rnaseq"
LOGS="$DOCKER_DIR/work/build-logs"
IMAGE="${IMAGE:-ncpeak/r:0.3}"

SRR="${1:?SRR accession required}"
MAX="${2:-30000000}"

OUT="$OUT_BASE/$SRR"
LOG="$LOGS/fastqdump_${SRR}.log"
mkdir -p "$OUT" "$LOGS"
echo "[$(date '+%F %T')] $SRR -> $OUT  limit ${MAX} reads" | tee -a "$LOG"

docker run --rm \
  -v "$RUNS/${SRR}.sra:/sra/${SRR}.sra:ro" \
  -v "$OUT:/out" \
  "$IMAGE" \
  bash -c "cd /out && fastq-dump /sra/${SRR}.sra --split-files --skip-technical -X ${MAX} 2>&1" \
  >> "$LOG" 2>&1

if [ -s "$OUT/${SRR}_1.fastq" ] && [ -s "$OUT/${SRR}_2.fastq" ]; then
  N=$(( $(wc -l < "$OUT/${SRR}_1.fastq") / 4 ))
  SZ=$(( ($(stat -c%s "$OUT/${SRR}_1.fastq")+$(stat -c%s "$OUT/${SRR}_2.fastq"))/1024/1024/1024 ))
  echo "[$(date '+%F %T')] done reads=$N size=${SZ}GB" | tee -a "$LOG"
  rm -f "$RUNS/${SRR}.sra" && echo "[clean] removed sra" | tee -a "$LOG"
else
  echo "[$(date '+%F %T')] failed, see $LOG" | tee -a "$LOG"
  exit 1
fi
df -h "$OUT_BASE" | tail -1 | awk '{print "[disk] "$4" available"}' | tee -a "$LOG"