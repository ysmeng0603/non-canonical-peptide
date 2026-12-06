#!/usr/bin/env bash
# watchdog_ena.sh -- watchdog for ENA downloads
#
# SUPERSEDED, like fetch_ena_par.sh, which it restarts: use the wget-based
# fetch_ena_wget.sh instead. Kept to document the approach.
#
# Why it exists: the route from our site to EBI dropped roughly every 30-90
# minutes. The curl calls in fetch_ena_par.sh use conservative parameters that
# do not retry automatically (see the notes in that script), so the process just
# exits on a disconnect and stays dead forever unless restarted (observed
# spinning for 35 minutes).
#
# This script checks every CHECK_INTERVAL seconds:
#   - all target files present and gzip-verified -> exit
#   - no live curl process -> restart fetch_ena_par.sh once
#   - a live curl process -> do nothing
#
# Request-rate control (to avoid being throttled by ENA):
#   - at most one restart per CHECK_INTERVAL (default 600 s = 10 min)
#   - each restart issues about NCHUNK(6) requests
#   - no requests at all when nothing is disconnected
#
# Usage:
#   setsid bash scripts/watchdog_ena.sh SRR4785814:004 SRR4785908:008 ... &
#   tail -f work/build-logs/watchdog.log
set -uo pipefail

SPECS=("$@")
[ ${#SPECS[@]} -gt 0 ] || { echo "usage: $0 <SRR>:<bucket> ..."; exit 1; }

DOCKER_DIR="$(cd "$(dirname "$0")/.." && pwd)"
OUT_DIR="${OUT_DIR:-$DOCKER_DIR/data/extra_data/rnaseq}"
LOG="$DOCKER_DIR/work/build-logs/watchdog.log"
CHECK_INTERVAL="${CHECK_INTERVAL:-600}"
# Number of consecutive rounds without growth before declaring a stall
# (default 3 rounds x 10 min = 30 min)
STALL_LIMIT="${STALL_LIMIT:-3}"
mkdir -p "$(dirname "$LOG")"

log() { echo "[$(date '+%m-%d %H:%M:%S')] $*" | tee -a "$LOG"; }

all_done() {
  # Both mates of every accession must exist and pass the gzip check
  for spec in "${SPECS[@]}"; do
    srr="${spec%%:*}"
    for m in 1 2; do
      f="$OUT_DIR/$srr/${srr}_${m}.fastq.gz"
      [ -s "$f" ] || return 1
      gzip -t "$f" 2>/dev/null || return 1
    done
  done
  return 0
}

log "watchdog started, ${#SPECS[@]} target samples, interval ${CHECK_INTERVAL}s"

round=0
stall=0
last_bytes=0
while true; do
  round=$((round + 1))

  if all_done; then
    log "OK   all samples downloaded and gzip-verified"
    for spec in "${SPECS[@]}"; do
      srr="${spec%%:*}"
      log "   $srr: $(du -h "$OUT_DIR/$srr" | cut -f1)"
    done
    exit 0
  fi

  # Key metric: whether the number of downloaded bytes grows.
  # Checking only "is there a curl process" is not enough -- curl was observed
  # stuck at the same byte count for hours (shards 3/4/5 all parked at
  # 512902457 bytes): the process existed but did no work.
  cur=$(du -sb "$OUT_DIR" 2>/dev/null | cut -f1)
  cur=${cur:-0}
  delta=$(( cur - last_bytes ))
  ncurl=$(pgrep -c -f 'sra\.ebi\.ac\.uk' 2>/dev/null || echo 0)

  if [ "$delta" -gt 0 ]; then
    # Growth means real downloading: reset the stall counter
    stall=0
    log "in progress +$(( delta / 1048576 )) MB / round | curl=$ncurl | $(echo $cur | awk '{printf "%.2f GB",$1/1e9}')"
  else
    stall=$(( stall + 1 ))
    log "WARN no growth (${stall}/${STALL_LIMIT} consecutive) | curl=$ncurl"
  fi

  # Stop condition: STALL_LIMIT consecutive rounds without growth -> kill the
  # stuck curl processes and restart
  if [ "$stall" -ge "$STALL_LIMIT" ]; then
    if [ "$ncurl" -gt 0 ]; then
      log "killing stuck curl ($ncurl processes)"
      pkill -f 'sra\.ebi\.ac\.uk' 2>/dev/null
      sleep 3
    fi
    log "restarting download (round $round, after ${stall} stalls)"
    ( cd "$DOCKER_DIR" && NCHUNK="${NCHUNK:-6}" setsid bash scripts/fetch_ena_par.sh "${SPECS[@]}" \
        >> work/build-logs/fetch_par.log 2>&1 < /dev/null & )
    sleep 5
    stall=0
    log "curl after restart=$(pgrep -c -f 'sra\.ebi\.ac\.uk' 2>/dev/null || echo 0)"
  elif [ "$ncurl" -eq 0 ]; then
    # No process and no growth: restart immediately, no need to wait out STALL_LIMIT
    log "no active curl -> restarting now (round $round)"
    ( cd "$DOCKER_DIR" && NCHUNK="${NCHUNK:-6}" setsid bash scripts/fetch_ena_par.sh "${SPECS[@]}" \
        >> work/build-logs/fetch_par.log 2>&1 < /dev/null & )
    sleep 5
    log "curl after restart=$(pgrep -c -f 'sra\.ebi\.ac\.uk' 2>/dev/null || echo 0)"
  fi

  last_bytes=$cur
  sleep "$CHECK_INTERVAL"
done