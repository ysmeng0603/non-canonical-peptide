#!/usr/bin/env bash
# fetch_ena.sh — download paired fastq.gz from ENA
#
# ⚠️ ENA bucket rules cannot be computed. This dataset (GSE89408 / SRR4785*, SRR4786*)
#    uses the old-style layout, where there is no derivable arithmetic relation between
#    the bucket and the run number; it can only be determined empirically.
#    Measured: SRR4785814→004, SRR4785908→008, SRR4785957→007
#    This script therefore takes an explicit bucket instead of guessing.
#
# Usage:
#   ./fetch_ena.sh SRR4785814:004 SRR4785908:008 SRR4785957:007
#   OUT_DIR=/path ./fetch_ena.sh <SRR>:<bucket> ...
#
# Serial download: in practice 3 concurrent downloads do not sum up in throughput
# (all stuck at ~1 MB/s); the bottleneck is the local link.
# Resumable: wget -c, so an interrupted run can simply be rerun to continue.
set -uo pipefail

OUT_DIR="${OUT_DIR:-$HOME/data/rnaseq}"
mkdir -p "$OUT_DIR"

[ $# -gt 0 ] || { echo "Usage: $0 <SRR>:<bucket> ..."; exit 1; }

for spec in "$@"; do
  srr="${spec%%:*}"; bucket="${spec##*:}"
  prefix="${srr:0:6}"
  dir="$OUT_DIR/$srr"
  mkdir -p "$dir"
  for mate in 1 2; do
    url="https://ftp.sra.ebi.ac.uk/vol1/fastq/${prefix}/${bucket}/${srr}/${srr}_${mate}.fastq.gz"
    dst="$dir/${srr}_${mate}.fastq.gz"
    if [ -s "$dst" ]; then
      echo "[$(date +%H:%M:%S)] $srr mate$mate already exists ($(du -h "$dst" | cut -f1)), skipping"
      continue
    fi
    echo "[$(date +%H:%M:%S)] starting $srr mate$mate -> $dst"
    wget -c --tries=20 --waitretry=10 --timeout=60 --progress=dot:giga \
         -O "$dst" "$url" 2>&1 | \
      stdbuf -oL grep --line-buffered -oE '[0-9.]+[KM] +[0-9:]+' | \
      while IFS= read -r line; do echo "[$(date +%H:%M:%S)]   $line"; done
    if [ -s "$dst" ]; then
      echo "[$(date +%H:%M:%S)] finished $srr mate$mate ($(du -h "$dst" | cut -f1))"
    else
      echo "[$(date +%H:%M:%S)] [ERR] $srr mate$mate failed"
    fi
  done
done
echo "[$(date +%H:%M:%S)] all finished"