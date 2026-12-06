#!/usr/bin/env bash
# Convert supplemental .sra files to gzipped paired-end FASTQ.
# One container per sample, so samples can run in parallel.
#
# Parameter choices (all determined after hitting the problems below):
#   - base:0.7 is required -- sra-tools 3.4.1 only exists in this image
#     (/opt/conda/envs/py3/bin)
#   - do NOT use -S (in 3.4.1 it is an alias for --split-files and raises
#     "too many occurrences")
#   - do NOT use --gzip without care for space (default is ~20G and hits
#     disk-limit exceeded)
#   - do NOT use fasterq-dump: its lookup phase takes ~124 s per 1% in this
#     environment, which is unusable
#   - use fastq-dump --split-files --gzip (single threaded). Throughput of
#     ~400-430 KB/s is the decode bottleneck and is largely independent of
#     parallelism (3-way parallel only gave ~1.16x)
#
# Usage:
#   ./sra_convert.sh                    # convert SRR4785834 SRR4785830
#   ./sra_convert.sh SRR4785834         # convert a single sample
set -uo pipefail

DOCKER_DIR="$(cd "$(dirname "$0")/.." && pwd)"
SRA_DIR="${SRA_DIR:-$DOCKER_DIR/data/extra_data/rnaseq}"
OUT_DIR="${OUT_DIR:-$DOCKER_DIR/data/extra_data/fastq_tmp}"
LOG_DIR="$DOCKER_DIR/work/build-logs"
IMAGE="${IMAGE:-ncpeak/base:0.7}"

SAMPLES="${*:-SRR4785834 SRR4785830}"
mkdir -p "$OUT_DIR" "$LOG_DIR"

log() { echo "[$(date '+%m-%d %H:%M:%S')] $*"; }

for SRR in $SAMPLES; do
  F1="$OUT_DIR/${SRR}_1.fastq.gz"
  F2="$OUT_DIR/${SRR}_2.fastq.gz"

  if [ -s "$F1" ] && [ -s "$F2" ]; then
    log "[$SRR] fastq already present ($(du -h "$F1" "$F2" 2>/dev/null | awk '{s+=$1}END{print s}')), skipping"
    continue
  fi
  [ -s "$SRA_DIR/${SRR}.sra" ] || { log "[$SRR] missing .sra, skipping"; continue; }

  log "[$SRR] starting conversion ($(du -h "$SRA_DIR/${SRR}.sra" | cut -f1))"
  LOG="$LOG_DIR/fastq_${SRR}.log"

  # /sra is a read-only mount of the directory holding the .sra; /out is writable
  docker run --rm -v "$SRA_DIR:/sra:ro" -v "$OUT_DIR:/out" "$IMAGE" \
    bash -c "cd /out && /opt/conda/envs/py3/bin/fastq-dump \
      /sra/${SRR}.sra --split-files --gzip" \
    >> "$LOG" 2>&1

  if [ -s "$F1" ] && [ -s "$F2" ]; then
    log "[$SRR] OK   conversion finished $(du -h "$F1" "$F2" | awk '{print $1}' | paste -sd' ')"
  else
    log "[$SRR] FAIL see $LOG"
  fi
done

log "conversion batch finished"
df -h "$OUT_DIR" | tail -1 | awk '{log_line="[disk] "$4" available"} END{print log_line}'