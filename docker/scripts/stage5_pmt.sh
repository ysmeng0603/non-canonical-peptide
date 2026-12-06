#!/usr/bin/env bash
# stage5_pmt: antigen processing and presentation prediction (NetChop -> DeepTAP -> TABR-BERT)
#
# Paper basis (Manuscript Chinese translation lines 187-193 / Figure 5B):
#   185 circRNA candidate peptides (already HLA-I compatible + MS-supported)
#     -> NetChop proteasomal cleavage prediction -> 160 retained
#     -> DeepTAP TAP transport prediction         -> 75 retained
#     -> TABR-BERT exploratory TCR-pMHC prediction (x 3,947 reconstructed CDR3s)
#
# Inputs (all three can be overridden via env):
#   CAND_TSV  candidate peptide table, must contain at least a peptide column; if it has an allele column, go through the NetMHCpan criteria row by row
#   CDR3_TSV  used by TABR-BERT, contains cdr3,allele,peptide columns (optional; if missing, step 3 is skipped)
#
# Outputs (work/result/stage5/):
#   netchop/<peptide>.txt        raw NetChop output per peptide
#   netchop/netchop.tsv          summary: peptide, n_cleavage, n_aa, pass
#   deeptap/deeptap_pred.csv     peptide,pred_score,pred_label
#   tabr/tabr_pred.csv           cdr3,allele,peptide,rank
#   summary.json                 funnel counts
#
# Usage:
#   ./stage5_pmt.sh                       # use the default candidate table (circRNA branch)
#   ./stage5_pmt.sh -c cand.tsv -r cdr3.tsv
#   STAGE5_OUT=work/result/stage5_as ./stage5_pmt.sh -c <AS candidate table>
#                                         # always change STAGE5_OUT when switching branches, otherwise the previous branch's results are overwritten
set -euo pipefail

DOCKER_DIR="$(cd "$(dirname "$0")/.." && pwd)"
WORK_DIR="${WORK_ROOT:-$DOCKER_DIR/work}"
REF_DIR="${REF_ROOT:-$DOCKER_DIR/refs}"
RESTRICTED_DIR="${RESTRICTED_DIR:-$REF_DIR/tools-restricted}"
IMAGE="${IMAGE:-ncpeak/base:0.7}"
THREADS="${THREADS:-8}"

OUT="${STAGE5_OUT:-$WORK_DIR/result/stage5}"
LOG_DIR="$WORK_DIR/build-logs"

# NetChop has to be run separately (legacy binary, see PROGRESS "path length trap")
NETCHOP_DIR="$REF_DIR/models/netchop-3.1"
DEEPTAP_DIR="$RESTRICTED_DIR/DeepTAP_tmp/DeepTAP-1.0.1"
TABR_DIR="$REF_DIR/models/TABR-BERT"
WHEEL_DIR="$REF_DIR/models/pytorch"

# Decision thresholds
DEEPTAP_CUT="${DEEPTAP_CUT:-0.5}"   # DeepTAP's pred_label already cuts at 0.5; this is only for display

CAND_TSV=""
CDR3_TSV=""
while getopts "c:r:h" opt; do
  case "$opt" in
    c) CAND_TSV="$OPTARG" ;;
    r) CDR3_TSV="$OPTARG" ;;
    h) sed -n '2,30p' "$0"; exit 0 ;;
    *) echo "Usage: $0 [-c candidate_peptides.tsv] [-r cdr3.tsv]"; exit 1 ;;
  esac
done

OUT_C="/work${OUT#$WORK_DIR}"     # the same directory's path inside the container ($WORK_DIR is mounted at /work)
mkdir -p "$OUT"/{netchop,deeptap,tabr} "$LOG_DIR"

run() {  # run <logname> <cmd>
  local log="$LOG_DIR/stage5_$1.log"; shift
  echo "[$(date '+%H:%M:%S')] $*" | tee -a "$log"
  docker run --rm --network host \
    -v "$REF_DIR:/refs:ro" \
    -v "$WORK_DIR:/work" \
    -v "$WHEEL_DIR:/wheels:ro" \
    "$IMAGE" bash -lc "$*" >> "$log" 2>&1
}

# --- Prerequisites -----------------------------------------------------------
[ -x "$NETCHOP_DIR/Linux_x86_64/bin/netChop" ] || { echo "[ERR] missing NetChop: $NETCHOP_DIR"; exit 1; }
[ -d "$DEEPTAP_DIR/models" ]                   || { echo "[ERR] missing DeepTAP: $DEEPTAP_DIR"; exit 1; }
[ -d "$TABR_DIR/model" ]                       || { echo "[ERR] missing TABR-BERT: $TABR_DIR"; exit 1; }
[ -s "$WHEEL_DIR/torch-2.1.2+cpu-cp310-cp310-linux_x86_64.whl" ] || {
  echo "[ERR] missing torch wheel: $WHEEL_DIR/ (see PROGRESS \"stage5 torch install\")"; exit 1; }

# Default candidate table: prefer the stage2 circRNA product
if [ -z "$CAND_TSV" ]; then
  for c in "$WORK_DIR/result/stage1/circRNA/candidates.tsv" \
           "$WORK_DIR/result/stage2/circRNA/candidates.tsv"; do
    [ -s "$c" ] && { CAND_TSV="$c"; break; }
  done
fi
[ -n "$CAND_TSV" ] && [ -s "$CAND_TSV" ] || {
  echo "[ERR] cannot find a candidate peptide table, specify one with -c (must contain a peptide column)"; exit 1; }

echo "candidate peptide table: $CAND_TSV"

# Copy the candidate table into work so it is visible inside the container
cp -f "$CAND_TSV" "$OUT/candidates.tsv"
N_CAND=$(awk 'NR>1 && $0 !~ /^#/' "$OUT/candidates.tsv" | wc -l)
echo "number of candidate peptides: $N_CAND"

# --- 1. NetChop: proteasomal cleavage prediction ------------------------------
# Key point: TMPDIR must be short (<=37 characters), otherwise the legacy binary silently returns 0 amino acids.
# Details in PROGRESS "stage5 NetChop: path length trap".
echo "=== [1/3] NetChop ==="
run "netchop" "set -euo pipefail
export PATH=/opt/conda/envs/py3/bin:\$PATH
OUT_C="$OUT_C"; cd "\$OUT_C"

# Extract the peptide column from the candidate table to build FASTA files (one file per sequence, NetChop does not accept multi-sequence files)
python3 - <<'PY'
import csv, os, re
rows = []
with open('candidates.tsv') as f:
    r = csv.DictReader(f, delimiter='\t')
    for row in r:
        p = (row.get('peptide') or '').strip().upper()
        if p and re.fullmatch(r'[ACDEFGHIKLMNPQRSTVWY]+', p):
            rows.append(p)
seen, uniq = set(), []
for p in rows:                       # deduplicate, preserving order
    if p not in seen:
        seen.add(p); uniq.append(p)
os.makedirs('netchop/fa', exist_ok=True)
for i, p in enumerate(uniq):
    with open(f'netchop/fa/{p}.fsa', 'w') as f:
        f.write(f'>{p}\n{p}\n')
print(f'{len(uniq)} peptides after deduplication')
open('netchop/peptides.txt','w').write('\n'.join(uniq) + '\n')
PY

# NetChop runs one peptide at a time. Both environment variables are required:
#   TMPDIR  must be <=37 characters, otherwise it silently returns 0 amino acids (fixed buffer overflow in the legacy binary)
#   NETCHOP must point to the subprogram directory, otherwise it looks for clepred in /bin/ and fails,
#           with the same symptom of 0 cleavage sites / 0 amino acids, which is very easy to confuse with the one above
mkdir -p /tmp/nc
# Use an absolute path, not \$PWD -- this line sits inside nested double quotes, where expansion timing is a common pitfall
export NETCHOP="\${NETCHOP:-/refs/tools-restricted/netchop-3.1/Linux_x86_64}"
cd /refs/tools-restricted/netchop-3.1
: > $OUT_C/netchop/netchop.tsv
printf 'peptide\tn_cleavage\tn_aa\tpass\n' >> $OUT_C/netchop/netchop.tsv
npass=0; ntot=0
while read -r pep; do
  [ -z \"\$pep\" ] && continue
  ntot=\$((ntot+1))
  # Take only the line containing the statistics; NetChop prints another separator line after it,
  # so tail -1 cannot be used (it would return '---...---')
  out=\$(TMPDIR=/tmp/nc ./Linux_x86_64/bin/netChop \
        $OUT_C/netchop/fa/\$pep.fsa 2>/dev/null \
        | grep -m1 'Number of cleavage sites' || true)
  # of the form \"Number of cleavage sites 38. Number of amino acids 123.\"
  nc=\$(echo \"\$out\" | sed -n 's/.*cleavage sites \([0-9]*\).*/\1/p')
  na=\$(echo \"\$out\" | sed -n 's/.*amino acids \([0-9]*\).*/\1/p')
  nc=\${nc:-0}; na=\${na:-0}
  pass=0; [ \"\$nc\" -gt 0 ] && [ \"\$na\" -gt 0 ] && { pass=1; npass=\$((npass+1)); }
  printf '%s\t%s\t%s\t%s\n' \"\$pep\" \"\$nc\" \"\$na\" \"\$pass\" >> $OUT_C/netchop/netchop.tsv
done < $OUT_C/netchop/peptides.txt
echo \"NetChop: \$npass / \$ntot through\""

N_NC=$(awk -F'\t' 'NR>1 && $4==1' "$OUT/netchop/netchop.tsv" 2>/dev/null | wc -l)
echo "NetChop passed: $N_NC"

# --- 2. DeepTAP: TAP transport prediction ------------------------------------
echo "=== [2/3] DeepTAP ==="
run "deeptap" "set -euo pipefail
export PATH=/opt/conda/envs/py3/bin:\$PATH
# Image ncpeak/base:0.6 (rebuilt) already bundles torch; older images get it installed on the spot
python3 -c 'import torch' 2>/dev/null || pip install -q --no-cache-dir \
        /wheels/torch-2.1.2+cpu-cp310-cp310-linux_x86_64.whl 'pytorch-lightning==2.1.4' 2>&1 | tail -1
OUT_C="$OUT_C"; cd "\$OUT_C"
# Send only the peptides that passed NetChop
awk -F'\t' 'NR>1 && \$4==1 {print \$1}' netchop/netchop.tsv > deeptap/input_pep.txt
# Note: inside this quoted heredoc the echo text is part of the skeleton, so the wording keeps its original form
[ -s deeptap/input_pep.txt ] || { echo 'no peptides reached DeepTAP'; exit 0; }
{ echo peptide; cat deeptap/input_pep.txt; } > deeptap/for_TAP.csv
mkdir -p deeptap/out
cd /refs/tools-restricted/DeepTAP_tmp/DeepTAP-1.0.1
# Note: the script lives under scripts/, and CurDir points there, so the scripts/model symlink must exist
python3 scripts/deeptap.py -t cla -f $OUT_C/deeptap/for_TAP.csv \
        -o $OUT_C/deeptap/out 2>&1 | tail -3
cp $OUT_C/deeptap/out/*_DeepTAP_cla_predresult.csv \
   $OUT_C/deeptap/deeptap_pred.csv 2>/dev/null || true
wc -l $OUT_C/deeptap/deeptap_pred.csv 2>/dev/null || echo 'DeepTAP produced no output'"

N_TAP=$(awk -F, 'NR>1 && $3==1' "$OUT/deeptap/deeptap_pred.csv" 2>/dev/null | wc -l)
echo "DeepTAP positives: $N_TAP"

# --- 3. TABR-BERT: TCR-pMHC binding prediction (exploratory, optional)---------
if [ -z "$CDR3_TSV" ] || [ ! -s "$CDR3_TSV" ]; then
  echo "=== [3/3] TABR-BERT skipped (no CDR3 table provided, specify one with -r) ==="
else
  echo "=== [3/3] TABR-BERT ==="
  cp -f "$CDR3_TSV" "$OUT/tabr/input.csv"
  run "tabr" "set -euo pipefail
export PATH=/opt/conda/envs/py3/bin:\$PATH
python3 -c 'import torch, mhcnames, sklearn' 2>/dev/null || pip install -q \
        --no-cache-dir /wheels/torch-2.1.2+cpu-cp310-cp310-linux_x86_64.whl mhcnames scikit-learn 2>&1 | tail -1
cd /refs/tools-restricted/TABR-BERT
cp $OUT_C/tabr/input.csv ./_stage5_input.csv
mkdir -p output
# --GPUs 0 = use the CPU (this is how the authors originally called it)
python3 predict_tcr_pmhc_binding.py --input _stage5_input.csv \
        --output output/stage5_pred.csv --GPUs 0 2>&1 | tail -3
cp output/stage5_pred.csv $OUT_C/tabr/tabr_pred.csv 2>/dev/null || true
rm -f _stage5_input.csv
wc -l $OUT_C/tabr/tabr_pred.csv 2>/dev/null || echo 'TABR-BERT produced no output'"
fi

# --- Summary -----------------------------------------------------------------
# Note: with `wc -l < file`, the error for a missing file happens during the redirection, where
# 2>/dev/null cannot catch it, so check existence first and only then count lines
if [ -s "$OUT/tabr/tabr_pred.csv" ]; then
  N_TABR=$(($(wc -l < "$OUT/tabr/tabr_pred.csv") - 1))
else
  N_TABR=0
fi
[ "$N_TABR" -lt 0 ] && N_TABR=0

python3 - "$OUT" "$N_CAND" "$N_NC" "$N_TAP" "$N_TABR" <<'PY'
import json, sys, os
out, n_cand, n_nc, n_tap, n_tabr = sys.argv[1], *map(int, sys.argv[2:6])
d = {
    "candidates": n_cand,
    "netchop_pass": n_nc,
    "deeptap_positive": n_tap,
    "tabr_pairs": n_tabr,
    "funnel": f"{n_cand} -> NetChop {n_nc} -> DeepTAP {n_tap}",
    "note": "paper basis 185 -> 160 -> 75 (circRNA candidates, all 180 samples)",
}
with open(os.path.join(out, "summary.json"), "w") as f:
    json.dump(d, f, indent=2, ensure_ascii=False)
print(json.dumps(d, indent=2, ensure_ascii=False))
PY

echo "=== stage5 done, outputs in $OUT ==="