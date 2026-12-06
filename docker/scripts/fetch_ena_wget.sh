#!/usr/bin/env bash
# fetch_ena_wget.sh -- ENA download (parallel wget -c version, reliability first)
#
# Why the sharded approach (fetch_ena_par.sh) was dropped:
#   The sharded script used `curl -r s-e --append`. On reconnect, if the server
#   answers 200 (full body) instead of 206 (range), --append appends the whole
#   file after the existing shard -> file grows beyond the expected size -> the
#   next run judges it incomplete and downloads again -> infinite loop.
#   In practice this repeatedly rolled the data back (19.9 GB -> 9.6 GB), so it
#   is unusable.
#
# This approach: one wget -c process per file.
#   - wget -c only appends, never overwrites; files only grow (the one reliable
#     invariant)
#   - "parallel" only means several files at once; each file is still a single
#     sequential connection
#   - therefore there is no shard-boundary arithmetic to get wrong
#
# Measured speed: ~230 KB/s over a single connection (ENA throttles).
#   With 6 concurrent files the aggregate is ~1.3 MB/s; 23 GB takes ~5 hours.
#
# Usage:
#   bash scripts/fetch_ena_wget.sh SRR4785814:004 SRR4785908:008 SRR4785957:007
#   OUT_DIR=... bash scripts/fetch_ena_wget.sh <SRR>:<bucket> ...
set -uo pipefail

OUT_DIR="${OUT_DIR:-$PWD/data/extra_data/rnaseq}"
mkdir -p "$OUT_DIR"

[ $# -gt 0 ] || { echo "usage: $0 <SRR>:<bucket> ..."; exit 1; }

log() { echo "[$(date '+%m-%d %H:%M:%S')] $*"; }

# Build (url, outfile) tasks
jobs=()
for spec in "$@"; do
  srr="${spec%%:*}"; bucket="${spec##*:}"
  prefix="${srr:0:6}"
  mkdir -p "$OUT_DIR/$srr"
  for mate in 1 2; do
    url="https://ftp.sra.ebi.ac.uk/vol1/fastq/${prefix}/${bucket}/${srr}/${srr}_${mate}.fastq.gz"
    out="$OUT_DIR/$srr/${srr}_${mate}.fastq.gz"
    if [ -s "$out" ] && gzip -t "$out" 2>/dev/null; then
      log "$srr mate$mate already complete and verified, skipping"
      continue
    fi
    jobs+=("$url|$out|$srr|$mate")
  done
done

log "starting ${#jobs[@]} parallel downloads"

pids=()
for job in "${jobs[@]}"; do
  IFS='|' read -r url out srr mate <<< "$job"
  (
    log "starting $srr mate$mate (have $(du -h "$out" 2>/dev/null | cut -f1 || echo 0))"
    wget -c --tries=0 --waitretry=60 --read-timeout=120 --timeout=60 \
         --progress=dot:giga -O "$out" "$url" 2>&1 | \
      grep --line-buffered -E '[0-9]+%|saved|Giving up' | sed "s/^/[$srr-$mate] /"
    if gzip -t "$out" 2>/dev/null; then
      log "OK   $srr mate$mate done ($(du -h "$out" | cut -f1))"
    else
      log "WARN $srr mate$mate incomplete, file kept for resume"
    fi
  ) &
  pids+=($!)
done

for p in "${pids[@]:-}"; do [ -n "$p" ] && wait "$p" 2>/dev/null; done
log "all finished"