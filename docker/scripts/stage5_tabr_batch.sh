#!/usr/bin/env bash
# stage5_tabr_batch.sh —— run TABR-BERT in batches, with resumable checkpoints and parallelism
#
# Why it is needed: TABR-BERT does pairwise inference, and each pair is scored 1001 times against a background of 1,000 healthy TCRs.
#
# Measured throughput (16 cores, 2026-11-19, 858 thousand pairs took 13 hours 42 minutes):
#   - lower bound about 65 ms/pair, about 19 minutes per block of 40 thousand pairs
#   - tuning batchsize has no effect; tuning OMP_NUM_THREADS has no effect (the bottleneck is not matrix multiplication)
#   - **parallelism is actually slower**: 2 processes × 2,000 pairs = 5m49s, parallel efficiency 0.65.
#     So please keep -j at 1 and do not use multiple processes.
#   - extrapolating from this: 129 combinations / 858 thousand pairs ≈ 13.7 h; the full 1.93 million pairs ≈ 35 h.
# A failure midway loses everything, so this script splits the input into blocks of N lines, runs and persists block by block, and automatically skips completed blocks.
#
# Usage:
#   ./stage5_tabr_batch.sh -i tabr_input.csv -o work/result/stage5/tabr_batch
#   ./stage5_tabr_batch.sh -i tabr_input.csv -o OUT -c 40000
#
# Options:
#   -i  three-column table (cdr3,allele,peptide)
#   -o  output directory, containing chunk_XXXXX_in.csv / chunk_XXXXX_out.csv / merged.csv
#   -c  lines per block (default 20000)
#   -j  number of parallel processes (default 1, **please keep it at 1**: measured parallel runs are slower than serial, see the file header)
#   -r  only merge existing results, do not run new ones
#
# Resuming: just rerun the same command; blocks that already have chunk_XXXXX_out.csv are skipped.
set -euo pipefail

DOCKER_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
RESTRICTED_DIR="${RESTRICTED_DIR:-${REF_ROOT:-$DOCKER_DIR/refs}/tools-restricted}"
IMAGE="${IMAGE:-ncpeak/base:0.7}"
TABR_DIR="$RESTRICTED_DIR/TABR-BERT"

INPUT=""; OUTDIR=""; CHUNK=20000; JOBS=1; MERGE_ONLY=0
while getopts "i:o:c:j:rh" opt; do
  case $opt in
    i) INPUT="$OPTARG" ;;
    o) OUTDIR="$OPTARG" ;;
    c) CHUNK="$OPTARG" ;;
    j) JOBS="$OPTARG" ;;
    r) MERGE_ONLY=1 ;;
    h) sed -n '2,22p' "$0"; exit 0 ;;
    *) exit 2 ;;
  esac
done
[ -n "$INPUT" ] && [ -n "$OUTDIR" ] || { echo "[ERR] Usage: $0 -i input.csv -o output_dir"; exit 2; }
[ -s "$INPUT" ] || { echo "[ERR] input missing or empty: $INPUT"; exit 1; }
[ -d "$TABR_DIR/model" ] || { echo "[ERR] missing TABR-BERT: $TABR_DIR"; exit 1; }

ABS_IN="$(cd "$(dirname "$INPUT")" && pwd)/$(basename "$INPUT")"
mkdir -p "$OUTDIR"
ABS_OUT="$(cd "$OUTDIR" && pwd)"

# ---- 1. Split into blocks (idempotent: skip if the block file already exists) ----
if [ "$MERGE_ONLY" -eq 0 ]; then
  echo "=== [1/3] splitting (blocks of $CHUNK lines) ==="
  rm -f "$ABS_OUT"/chunk_*_in.csv
  awk -v out="$ABS_OUT" -v n="$CHUNK" '
    NR==1 { hdr=$0; next }
    {
      i = int((NR-2)/n)
      f = sprintf("%s/chunk_%05d_in.csv", out, i)
      if (i != cur) { cur = i; done[i] = 0 }
      if (!done[i]) { print hdr > f; done[i] = 1 }
      print $0 >> f
    }
  ' "$ABS_IN"
  NCHUNK=$(ls "$ABS_OUT"/chunk_*_in.csv 2>/dev/null | wc -l)
  echo "$NCHUNK blocks in total"
else
  NCHUNK=$(ls "$ABS_OUT"/chunk_*_in.csv 2>/dev/null | wc -l)
  echo "=== [1/3] skipping split, $NCHUNK blocks already exist ==="
fi

# ---- 2. per-block inference ----
run_chunk() {
  local f="$1"
  local base="${f%_in.csv}"
  local out="${base}_out.csv"
  [ -s "$out" ] && { echo "[skip] $(basename "$base")"; return 0; }
  docker run --rm \
    -v "$TABR_DIR:/refs/tools-restricted/TABR-BERT" \
    -v "$ABS_OUT:/out" \
    "$IMAGE" bash -lc '
      export PATH=/opt/conda/envs/py3/bin:$PATH
      cd /refs/tools-restricted/TABR-BERT
      b="'"$(basename "$base")"'"
      cp "/out/${b}_in.csv" "./_${b}.csv"
      python3 predict_tcr_pmhc_binding.py \
        --input "./_${b}.csv" --output "/out/${b}_out.csv" --GPUs 0 >/dev/null 2>&1
      rc=$?
      rm -f "./_${b}.csv"
      exit $rc
    ' || { echo "[ERR] block failed: $(basename "$base")"; return 1; }
  echo "[ok] $(basename "$base")"
}

if [ "$MERGE_ONLY" -eq 0 ]; then
  echo "=== [2/3] inference (parallel $JOBS) ==="
  export -f run_chunk
  export TABR_DIR ABS_OUT IMAGE
  ls "$ABS_OUT"/chunk_*_in.csv | xargs -r -P "$JOBS" -I{} bash -c 'run_chunk "$@"' _ {}
  echo "inference stage finished"
else
  echo "=== [2/3] skipping inference ==="
fi

# ---- 3. Merge ----
echo "=== [3/3] merging ==="
FIRST=$(ls "$ABS_OUT"/chunk_*_out.csv 2>/dev/null | head -1)
if [ -z "$FIRST" ]; then
  echo "[ERR] no output blocks, cannot merge"
  exit 1
fi
head -1 "$FIRST" > "$ABS_OUT/merged.csv"
for f in $(ls "$ABS_OUT"/chunk_*_out.csv | sort); do
  tail -n +2 "$f" >> "$ABS_OUT/merged.csv"
done
echo "merge done: $(( $(wc -l < "$ABS_OUT/merged.csv") - 1 )) lines -> $ABS_OUT/merged.csv"
echo "blocks: $(ls "$ABS_OUT"/chunk_*_out.csv | wc -l) / $NCHUNK"