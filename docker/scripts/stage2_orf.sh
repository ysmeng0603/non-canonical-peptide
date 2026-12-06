#!/usr/bin/env bash
# stage2_orf: non-canonical ORF prediction
#
# Goal: verify that every pipeline step runs through and that all outputs are
# present (numbers are NOT compared against the paper anchors).
#
# Current implementation: **AS branch (JCAST)** -- mirrors upstream `scripts/02_ORF_prediction/AS/run_jcast.sh`:
#   jcast <rMATS dir> <GTF> <genome> -o <out> -r 1 -q 0 0.05 -m -c
#
# Other branches (each has its own script; this file only handles AS/JCAST):
#   - circRNA branch: scripts/stage2c_circrna.sh
#       ORFfinder (sequence repeated 4 times) + keep only ORFs spanning the BSJ, >=30 aa + CPAT/CPC2
#   - lncRNA / pseudogene branch: scripts/stage2b_orf_noncoding.sh
#       ORFfinder + CPAT/CPC2 intersection filter
#
# Input (stage1 output): work/result/stage1/rmats/<CMP>/*.MATS.JC.txt
# Output (work/result/stage2/): as_jcast/<CMP>/... + summary.json
set -euo pipefail

DOCKER_DIR="$(cd "$(dirname "$0")/.." && pwd)"
DATA_DIR="${DATA_ROOT:-$DOCKER_DIR/data}"
WORK_DIR="${WORK_ROOT:-$DOCKER_DIR/work}"
REF_DIR="${REF_ROOT:-$DOCKER_DIR/refs}"
IMAGE="${IMAGE:-ncpeak/base:0.6}"

# JCAST parameters (same as upstream)
JCAST_READ="${JCAST_READ:-1}"
JCAST_Q="${JCAST_Q:-0 0.05}"
# -m switch: enabled by default upstream (Gaussian mixture model adaptively sets the read-count threshold).
# Measured: with only 2-3 samples per group, the distribution of reads spanning a skipped
# junction is nearly unimodal, so jcast/model.py, which unconditionally takes
# intersection_idx[1] (the second curve intersection point), crashes with IndexError.
# Hence -m is disabled by default and the fixed threshold -r 1 is used instead (enabling -m
# overrides -r); once enough samples are available, set JCAST_MODEL=1.
JCAST_MODEL="${JCAST_MODEL:-0}"
JCAST_M_FLAG=""
if [ "$JCAST_MODEL" = "1" ]; then JCAST_M_FLAG="-m"; fi

# JCAST subsampling (for verifying the flow): 0 = full data; N = take at most N lines per event type.
# Measured: the full run takes 11.5 hours (SE alone has 19,152 lines), so the verification stage subsamples.
# Subsampling works on a **copy directory** and never modifies the original stage1 results.
JCAST_MAX_PER_TYPE="${JCAST_MAX_PER_TYPE:-0}"

LOG_DIR="$WORK_DIR/build-logs"
OUT_DIR="$WORK_DIR/result/stage2"
mkdir -p "$LOG_DIR" "$OUT_DIR"

STAGE1_RMATS="$WORK_DIR/result/stage1/rmats"
REF_TMP="$WORK_DIR/ref_tmp"

run() {  # run <logname> <cmd>
  local log="$LOG_DIR/stage2_$1.log"; shift
  echo "[$(date '+%H:%M:%S')] $*" | tee -a "$log"
  docker run --rm \
    -v "$REF_DIR:/refs:ro" \
    -v "$DATA_DIR:/data:ro" \
    -v "$WORK_DIR:/work" \
    "$IMAGE" bash -lc "$*" >> "$log" 2>&1
}

# --- Environment checks -----------------------------------------------------
CMP_DIRS=$(find "$STAGE1_RMATS" -maxdepth 1 -mindepth 1 -type d 2>/dev/null || true)
if [ -z "$CMP_DIRS" ]; then
  echo "[ERR] No stage1 rMATS results found: $STAGE1_RMATS"
  echo "      Please run ./scripts/stage1_transcriptome.sh first"
  exit 1
fi
MATS_FILES=$(find "$STAGE1_RMATS" -name "*.MATS.JC.txt" -size +0 2>/dev/null | wc -l)
[ "$MATS_FILES" -gt 0 ] || { echo "[ERR] rMATS results are empty; confirm stage1 finished successfully first"; exit 1; }

# --- 1. Prepare the uncompressed references JCAST requires -------------------
# JCAST reads the GTF with gtfparse and the FASTA with pyfaidx, both of which require
# uncompressed input; it also cannot handle masked bases.
echo "=== [1/3] Preparing references (uncompressed FASTA/GTF) ==="
if [ ! -s "$REF_TMP/genome.fa" ] || [ ! -s "$REF_TMP/annotation.gtf" ]; then
  run prepare "set -euo pipefail
mkdir -p /work/ref_tmp
[ -s /work/ref_tmp/genome.fa ]     || zcat /refs/data/genome/GRCh38.primary_assembly.genome.fa.gz > /work/ref_tmp/genome.fa
[ -s /work/ref_tmp/annotation.gtf ] || zcat /refs/data/annotation/gencode.v44.primary_assembly.annotation.gtf.gz > /work/ref_tmp/annotation.gtf
ls -l /work/ref_tmp/"
fi
[ -s "$REF_TMP/genome.fa" ] && [ -s "$REF_TMP/annotation.gtf" ] || { echo "[ERR] Reference preparation failed, see $LOG_DIR/stage2_prepare.log"; exit 1; }

# --- 2. JCAST (AS branch) ---------------------------------------------------
echo "=== [2/3] JCAST: alternative splicing events -> protein sequences ==="
JCAST_OK=0
for cmp_dir in $CMP_DIRS; do
  CMP=$(basename "$cmp_dir")
  OUT="$OUT_DIR/as_jcast/$CMP"
  mkdir -p "$OUT"

  # Input directory: use the stage1 results directly for a full run; for subsampling,
  # copy to work/jcast_input/<CMP> and truncate there
  IN_DIR="/work/result/stage1/rmats/$CMP"
  if [ "$JCAST_MAX_PER_TYPE" -gt 0 ] 2>/dev/null; then
    IN_DIR="/work/jcast_input/$CMP"
    HOST_IN="$WORK_DIR/jcast_input/$CMP"
    rm -rf "$HOST_IN"; mkdir -p "$HOST_IN"
    for t in SE MXE A3SS A5SS RI; do
      src="$cmp_dir/$t.MATS.JC.txt"
      [ -s "$src" ] || continue
      { head -1 "$src"; sed -n "2,$(( JCAST_MAX_PER_TYPE + 1 ))p" "$src"; } > "$HOST_IN/$t.MATS.JC.txt"
    done
    echo "  [$CMP] subsampled input: at most $JCAST_MAX_PER_TYPE lines per type ($HOST_IN)"
    for f in "$HOST_IN"/*.MATS.JC.txt; do
      echo "    $(basename "$f"): $(( $(wc -l < "$f") - 1 )) records"
    done
  fi

  echo "  [$CMP] JCAST running (genome is 3 GB, so this is slow)..."
  run "jcast_$CMP" "set -euo pipefail
export PATH=/opt/conda/envs/py3/bin:\$PATH
command -v jcast >/dev/null || { echo '[ERR] jcast missing from image (base:0.4+ required)'; exit 1; }
jcast $IN_DIR \
      /work/ref_tmp/annotation.gtf \
      /work/ref_tmp/genome.fa \
      -o /work/result/stage2/as_jcast/$CMP \
      -r $JCAST_READ -q $JCAST_Q $JCAST_M_FLAG -c
echo '--- JCAST outputs ---'
ls -l /work/result/stage2/as_jcast/$CMP | head -30"
  N=$(find "$OUT" -type f 2>/dev/null | wc -l)
  echo "  [$CMP] produced $N file(s)"
  if [ "$N" -gt 0 ]; then JCAST_OK=$((JCAST_OK + 1)); fi
done

# --- 3. Summary -------------------------------------------------------------
echo "=== [3/3] Summary ==="
python3 - "$OUT_DIR" <<'PY'
import json, os, sys, glob
root = sys.argv[1]
out = {}
for cmp_dir in sorted(glob.glob(os.path.join(root, "as_jcast", "*"))):
    cmp = os.path.basename(cmp_dir)
    files = {}
    for f in glob.glob(os.path.join(cmp_dir, "**", "*"), recursive=True):
        if os.path.isfile(f):
            files[os.path.relpath(f, cmp_dir)] = os.path.getsize(f)
    out[cmp] = {"file_count": len(files), "files": files}
p = os.path.join(root, "summary.json")
json.dump(out, open(p, "w"), indent=2, ensure_ascii=False)
print("wrote", p)
for cmp, v in out.items():
    print(f"  {cmp}: {v['file_count']} file(s)")
    for k, s in list(v["files"].items())[:12]:
        print(f"    - {k} ({s} B)")
PY

if [ "$JCAST_OK" -eq 0 ]; then
  echo "[ERR] JCAST produced no files at all, see $LOG_DIR/stage2_jcast_*.log"; exit 1
fi
echo "=== stage2 done (AS branch) ==="
echo "  Run the other branches separately:"
echo "    ./scripts/stage2c_circrna.sh        # circRNA"
echo "    ./scripts/stage2b_orf_noncoding.sh  # lncRNA / pseudogene"