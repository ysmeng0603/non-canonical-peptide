#!/usr/bin/env bash
# Chained conversion: once the preceding sample has finished converting, process the remaining ones in turn (each truncated to 30 million reads)
set -uo pipefail
DOCKER_DIR="$(cd "$(dirname "$0")/.." && pwd)"
RUNS_DIR="$(dirname "$DOCKER_DIR")/runs"
OUT_BASE="$DOCKER_DIR/data/rnaseq"
LOG="$DOCKER_DIR/work/build-logs/chain_convert.log"
MAX_READS=30000000
THREADS=8
IMAGE="${IMAGE:-ncpeak/r:0.3}"

exec >> "$LOG" 2>&1
echo "===== chain_convert started $(date '+%F %T') ====="

wait_finish() { while pgrep -af "fasterq-dump.*$1" >/dev/null 2>&1; do sleep 60; done; }
free_gb() { df -BG --output=avail "$OUT_BASE" | tail -1 | tr -dc '0-9'; }

trim() {
  local srr="$1" out="$OUT_BASE/$1"
  local f1="$out/${srr}_1.fastq" f2="$out/${srr}_2.fastq"
  [ -s "$f1" ] && [ -s "$f2" ] || { echo "[$srr] output missing"; return 1; }
  local n=$(( $(wc -l < "$f1") / 4 ))
  if [ "$n" -gt "$MAX_READS" ]; then
    echo "[$srr] truncating $n -> $MAX_READS"
    local lines=$(( MAX_READS * 4 ))
    for f in "$f1" "$f2"; do head -n "$lines" "$f" > "$f.tmp" && mv -f "$f.tmp" "$f"; done
  fi
  echo "[$srr] done reads=$(( $(wc -l < "$f1") / 4 )) size=$(( ($(stat -c%s "$f1")+$(stat -c%s "$f2"))/1024/1024/1024 ))GB"
  rm -f "$RUNS_DIR/$srr.sra" && echo "[$srr] sra deleted"
  rm -rf "$out/.tmp"
  echo "[disk] $(free_gb)GB available"
}

run_one() {
  local srr="$1" sra="$RUNS_DIR/$1.sra" out="$OUT_BASE/$1"
  if [ -s "$out/${srr}_1.fastq" ] && [ -s "$out/${srr}_2.fastq" ]; then
    echo "[$srr] already present, skipping"; return 0; fi
  [ -s "$sra" ] || { echo "[$srr] sra missing"; return 0; }
  local need=$(( $(stat -c%s "$sra")/1024/1024/1024 * 10 ))
  local avail=$(free_gb)
  echo "[$srr] peak need ${need}GB, available ${avail}GB"
  if [ "$need" -gt "$avail" ]; then echo "[$srr] not enough space, skipping"; return 0; fi
  echo "[$srr] conversion started $(date '+%F %T')"
  mkdir -p "$out"
  docker run --rm --user "$(id -u):$(id -g)" \
    -v "$sra:/sra/${srr}.sra:ro" -v "$out:/out" "$IMAGE" \
    bash -c "mkdir -p /out/.tmp && fasterq-dump /sra/${srr}.sra -O /out -t /out/.tmp --split-3 -e $THREADS 2>&1" \
    > "$DOCKER_DIR/work/build-logs/sra2fq_${srr}.log" 2>&1 || {
      echo "[$srr] conversion failed, see sra2fq_${srr}.log"; return 1; }
  trim "$srr"
}

# First wait for the currently running SRR4785812
if pgrep -af 'fasterq-dump.*SRR4785812' >/dev/null 2>&1; then
  echo "----- waiting for SRR4785812 to finish -----"
  wait_finish SRR4785812
  trim SRR4785812 || true
else
  echo "SRR4785812 is not running, checking its status"
  run_one SRR4785812
fi

# Then convert HC-2
run_one SRR4785813
echo "===== chain_convert finished $(date '+%F %T') ====="