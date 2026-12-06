#!/usr/bin/env bash
# fetch_ena_par.sh -- sharded, concurrent download of paired FASTQ from ENA
#
# STATUS: SUPERSEDED. Do not use this script; use fetch_ena_wget.sh instead.
# The `curl -r s-e --append` scheme below can silently corrupt or endlessly
# re-download files when the server answers 200 instead of 206 on reconnect.
# See the header of fetch_ena_wget.sh for the full account. This file is kept
# only to document the approach that was tried and why it failed.
#
# Why concurrency at all: a single connection was measured at 0.3-1.5 MB/s with
# heavy jitter, while four concurrent ranges reached 1.3 MB/s or more, so the
# bottleneck is per-connection throttling rather than local bandwidth. Running N
# ranges concurrently speeds things up substantially.
#
# Usage:
#   ./fetch_ena_par.sh SRR4785814:004 SRR4785908:008 SRR4785957:007
#   OUT_DIR=... NCHUNK=8 ./fetch_ena_par.sh <SRR>:<bucket> ...
#
# Resumption: every shard is a separate file, existing shards are skipped, and
# the merge only happens once all shards are present. Re-running this script is
# safe.
set -uo pipefail

OUT_DIR="${OUT_DIR:-$PWD/data/extra_data/rnaseq}"
NCHUNK="${NCHUNK:-6}"
mkdir -p "$OUT_DIR"

[ $# -gt 0 ] || { echo "usage: $0 <SRR>:<bucket> ..."; exit 1; }

for spec in "$@"; do
  srr="${spec%%:*}"; bucket="${spec##*:}"
  prefix="${srr:0:6}"
  dir="$OUT_DIR/$srr"
  mkdir -p "$dir/parts"

  for mate in 1 2; do
    url="https://ftp.sra.ebi.ac.uk/vol1/fastq/${prefix}/${bucket}/${srr}/${srr}_${mate}.fastq.gz"
    final="$dir/${srr}_${mate}.fastq.gz"

    if [ -s "$final" ]; then
      echo "[$(date +%H:%M:%S)] $srr mate$mate already complete ($(du -h "$final"|cut -f1)), skipping"
      continue
    fi

    # Query the file size
    size=$(curl -sI --max-time 60 "$url" | grep -i '^content-length:' | tr -d '\r' | awk '{print $2}')
    if [ -z "${size:-}" ]; then
      echo "[$(date +%H:%M:%S)] [ERR] $srr mate$mate could not determine size (URL may be invalid)"; continue
    fi
    echo "[$(date +%H:%M:%S)] $srr mate$mate is $((size/1024/1024)) MB, splitting into $NCHUNK shards"

    # A whole file left over from an older download -> use it as is
    if [ -s "$final" ]; then continue; fi

    # Compute shard boundaries and download concurrently
    chunk=$(( (size + NCHUNK - 1) / NCHUNK ))
    pids=()
    for ((i=0; i<NCHUNK; i++)); do
      s=$(( i * chunk )); e=$(( s + chunk - 1 ))
      [ $e -ge $size ] && e=$(( size - 1 ))
      part="$dir/parts/m${mate}_$(printf '%03d' $i)"
      exp=$(( e - s + 1 ))
      if [ -s "$part" ] && [ "$(stat -c%s "$part")" -eq "$exp" ]; then
        continue   # this shard is already done
      fi
      # WARNING: do NOT add `-C -`. It means "resume from the end of the local
      # file", which conflicts with an explicit `-r s-e`; curl then degrades to
      # re-downloading the whole file (in practice this reset the shards over
      # and over and zeroed the progress).
      # Shard-level resumption is instead done by requesting from
      # "start + bytes already present".
      have=$(stat -c%s "$part" 2>/dev/null || echo 0)
      if [ "$have" -gt "$exp" ]; then have=0; fi        # implausible size -> redownload
      if [ "$have" -eq "$exp" ]; then continue; fi      # shard already complete
      s2=$(( s + have ))
      # Retry policy: conservative. The previous --retry 15 could emit up to
      # 15x8=120 requests on a disconnect, and that request density risks being
      # throttled by ENA. Changed to 3 retries with a fixed 30 s backoff, roughly
      # 20x lower worst-case density. Cost: after a disconnect a human must
      # re-run the script (it is idempotent, so that is safe).
      curl -s --retry 3 --retry-delay 30 --retry-max-time 300 --max-time 3600 \
           -r ${s2}-${e} --append -o "$part" "$url" </dev/null &
      pids+=($!)
    done
    for p in "${pids[@]:-}"; do [ -n "$p" ] && wait "$p" 2>/dev/null; done

    # Validate: every shard must be present
    ok=1
    for ((i=0; i<NCHUNK; i++)); do
      s=$(( i * chunk )); e=$(( s + chunk - 1 ))
      [ $e -ge $size ] && e=$(( size - 1 ))
      exp=$(( e - s + 1 ))
      part="$dir/parts/m${mate}_$(printf '%03d' $i)"
      got=$(stat -c%s "$part" 2>/dev/null || echo 0)
      if [ "$got" -ne "$exp" ]; then
        echo "[$(date +%H:%M:%S)] [retry] $srr mate$mate shard$i incomplete ($got/$exp)"
        ok=0
      fi
    done
    if [ "$ok" -ne 1 ]; then
      echo "[$(date +%H:%M:%S)] [ERR] $srr mate$mate has missing shards; re-run this script to resume"
      continue
    fi

    # Merge
    echo "[$(date +%H:%M:%S)] merging $srr mate$mate ..."
    cat "$dir"/parts/m${mate}_* > "$final.tmp" && mv "$final.tmp" "$final"
    # Verify gzip integrity
    if gzip -t "$final" 2>/dev/null; then
      echo "[$(date +%H:%M:%S)] OK   $srr mate$mate complete ($(du -h "$final"|cut -f1)), gzip check passed"
      rm -f "$dir"/parts/m${mate}_*
    else
      echo "[$(date +%H:%M:%S)] FAIL $srr mate$mate gzip check failed, deleting and re-downloading"
      rm -f "$final"
    fi
  done
done
echo "[$(date +%H:%M:%S)] all finished"