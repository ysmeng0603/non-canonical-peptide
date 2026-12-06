#!/usr/bin/env bash
# Overnight supervisor: wait for the current sample to finish converting, trim
# it, then process the remaining samples one after another.
set -uo pipefail
DOCKER_DIR="$(cd "$(dirname "$0")/.." && pwd)"
RUNS_DIR="$(dirname "$DOCKER_DIR")/runs"
OUT_BASE="$DOCKER_DIR/data/rnaseq"
LOG="$DOCKER_DIR/work/build-logs/night_run.log"
MAX_READS=30000000
THREADS=8
IMAGE="${IMAGE:-ncpeak/r:0.3}"

exec >> "$LOG" 2>&1
echo "===== night_run start $(date '+%F %T') ====="

wait_finish() {  # wait for a sample's fasterq-dump to exit
  local srr="$1"
  while pgrep -af "fasterq-dump.*${srr}" >/dev/null 2>&1; do sleep 60; done
}

trim() {  # truncate to MAX_READS
  local srr="$1" out="$OUT_BASE/$1"
  local f1="$out/${srr}_1.fastq" f2="$out/${srr}_2.fastq"
  [ -s "$f1" ] && [ -s "$f2" ] || { echo "[$srr] output missing, skipping trim"; return 1; }
  local n=$(( $(wc -l < "$f1") / 4 ))
  if [ "$n" -gt "$MAX_READS" ]; then
    echo "[$srr] trimming $n -> $MAX_READS reads"
    local lines=$(( MAX_READS * 4 ))
    for f in "$f1" "$f2"; do head -n "$lines" "$f" > "$f.tmp" && mv -f "$f.tmp" "$f"; done
  fi
  echo "[$srr] done reads=$(( $(wc -l < "$f1") / 4 )) size=$(( ($(stat -c%s "$f1")+$(stat -c%s "$f2"))/1024/1024/1024 ))GB"
  rm -f "$RUNS_DIR/$srr.sra" && echo "[$srr] removed sra"
  df -h "$OUT_BASE" | tail -1 | awk '{print "[disk] "$4" available"}'
}

run_one() {
  local srr="$1"
  local sra="$RUNS_DIR/$srr.sra" out="$OUT_BASE/$srr"
  if [ -s "$out/${srr}_1.fastq" ] && [ -s "$out/${srr}_2.fastq" ]; then
    echo "[$srr] already present, skipping"; return 0
  fi
  [ -s "$sra" ] || { echo "[$srr] missing sra, skipping"; return 0; }
  echo "[$srr] starting conversion $(date '+%F %T')"
  mkdir -p "$out"
  docker run --rm --user "$(id -u):$(id -g)" \
    -v "$sra:/sra/${srr}.sra:ro" -v "$out:/out" "$IMAGE" \
    bash -c "mkdir -p /out/.tmp && fasterq-dump /sra/${srr}.sra -O /out -t /out/.tmp --split-3 -e $THREADS 2>&1"
  trim "$srr" || true
}

# 1) wait for the in-flight sample, then trim it
echo "----- waiting for SRR4785879 -----"
wait_finish SRR4785879
echo "[SRR4785879] fasterq-dump finished $(date '+%F %T')"
trim SRR4785879 || true

# 2) process the rest in order
for s in SRR4785812 SRR4785991; do
  run_one "$s"
done

echo "===== night_run end $(date '+%F %T') ====="