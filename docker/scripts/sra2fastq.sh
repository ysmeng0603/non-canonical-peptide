#!/usr/bin/env bash
# Batch-convert .sra to .fastq (paired-end), with optional truncation to a given number of reads.
# Usage:
#   ./sra2fastq.sh SRR4785812 SRR4785813 ...         # full conversion
#   ./sra2fastq.sh --max-reads 30000000 SRR4785812   # truncate to 30 million reads/end
#   ./sra2fastq.sh --all                             # convert every .sra under runs/
#   ./sra2fastq.sh --threads 8 SRR4785812            # custom thread count
#
# Environment variables:
#   MAX_READS  truncate to N reads (0 = no truncation, default 0)
#   KEEP_SRA   1 = keep the .sra (by default it is deleted after a successful conversion)
#
# Tool choice:
#   fasterq-dump (multi-threaded) does not support -X/--maxSpotId, but it is about
#   20 times faster than fastq-dump. The strategy is therefore: convert everything with
#   fasterq-dump (fast), then truncate to N reads with head once writing is done.
#   Truncation happens after conversion finishes, so peak space = full size.
set -euo pipefail

DOCKER_DIR="$(cd "$(dirname "$0")/.." && pwd)"
REPO_DIR="$(dirname "$DOCKER_DIR")"
RUNS_DIR="${RUNS_DIR:-$REPO_DIR/runs}"
OUT_BASE="${OUT_BASE:-$DOCKER_DIR/data/rnaseq}"
LOG_DIR="$DOCKER_DIR/work/build-logs"
IMAGE="${IMAGE:-ncpeak/r:0.3}"
THREADS="${THREADS:-8}"
MAX_READS="${MAX_READS:-0}"

mkdir -p "$OUT_BASE" "$LOG_DIR"

ARG_LIST=()
while [ $# -gt 0 ]; do
  case "$1" in
    --threads)   THREADS="$2"; shift 2 ;;
    --max-reads) MAX_READS="$2"; shift 2 ;;
    --all)       shift; for f in "$RUNS_DIR"/*.sra; do ARG_LIST+=("$(basename "$f" .sra)"); done ;;
    *)           ARG_LIST+=("$1"); shift ;;
  esac
done

[ ${#ARG_LIST[@]} -gt 0 ] || { echo "Usage: $0 [--threads N] [--max-reads N] [--all] SRR..."; exit 1; }

free_gb() { df -BG --output=avail "$OUT_BASE" | tail -1 | tr -dc '0-9'; }

for SRR in "${ARG_LIST[@]}"; do
  SRA="$RUNS_DIR/$SRR.sra"
  OUT="$OUT_BASE/$SRR"
  F1="$OUT/${SRR}_1.fastq"
  F2="$OUT/${SRR}_2.fastq"

  if [ -s "$F1" ] && [ -s "$F2" ]; then
    echo "[skip] $SRR already converted ($(($(stat -c%s "$F1")/1024/1024))MB + $(($(stat -c%s "$F2")/1024/1024))MB)"
    continue
  fi
  if [ ! -s "$SRA" ]; then echo "[warn] missing $SRA, skipping"; continue; fi

  # Peak space check: full FASTQ ≈ sra size × 10 (rule of thumb), leaving 15GB of headroom
  NEED_GB=$(( $(stat -c%s "$SRA") / 1024 / 1024 / 1024 * 10 ))
  AVAIL=$(free_gb)
  echo "[plan] $SRR  sra=$(($(stat -c%s "$SRA")/1024/1024/1024))GB  estimated peak=${NEED_GB}GB  available=${AVAIL}GB"
  if [ "$NEED_GB" -gt "$AVAIL" ]; then
    echo "[STOP] not enough space (need ${NEED_GB}GB, have ${AVAIL}GB), skipping $SRR to avoid filling the disk"
    continue
  fi

  echo "[run ] $SRR → $OUT (fasterq-dump -e $THREADS)"
  mkdir -p "$OUT"
  # Use container root: consistent with the configuration that succeeded last night. Output files are owned by root, but later cleanup also goes through the container.
  docker run --rm \
    -v "$SRA:/sra/${SRR}.sra:ro" \
    -v "$OUT:/out" \
    "$IMAGE" \
    bash -c "mkdir -p /out/.tmp && fasterq-dump /sra/${SRR}.sra -O /out -t /out/.tmp \
             --split-3 -e ${THREADS} 2>&1" \
    > "$LOG_DIR/sra2fq_${SRR}.log" 2>&1 || {
      echo "[FAIL] $SRR conversion failed, see $LOG_DIR/sra2fq_${SRR}.log"
      rm -rf "$OUT"
      continue
    }

  if [ ! -s "$F1" ] || [ ! -s "$F2" ]; then
    echo "[warn] $SRR output incomplete: $(ls -A "$OUT" 2>/dev/null | tr '\n' ' ')"
    continue
  fi

  # Truncate to MAX_READS (4 lines per read)
  if [ "$MAX_READS" -gt 0 ]; then
    LINES=$(( MAX_READS * 4 ))
    for f in "$F1" "$F2"; do
      CUR=$(( $(wc -l < "$f") / 4 ))
      if [ "$CUR" -gt "$MAX_READS" ]; then
        head -n "$LINES" "$f" > "$f.tmp" && mv -f "$f.tmp" "$f"
      fi
    done
    echo "[trim] truncated to $MAX_READS reads/end"
  fi

  N=$(( $(wc -l < "$F1") / 4 ))
  SZ=$(( ($(stat -c%s "$F1")+$(stat -c%s "$F2"))/1024/1024/1024 ))
  echo "[done] $SRR  reads=$N  size=${SZ}GB"

  if [ "${KEEP_SRA:-0}" != "1" ]; then
    rm -f "$SRA" && echo "[clean] deleted $(basename "$SRA")"
  fi
  echo "[disk] available $(free_gb)GB"
done
