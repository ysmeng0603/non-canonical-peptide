#!/usr/bin/env bash
# Export TABR-BERT's **raw prediction scores** (rather than the relative rank computed against 1000 healthy TCRs).
#
# Background: get_rank() in predict_tcr_pmhc_binding.py ranks each (TCR, pMHC) pair together with 1000
# healthy TCRs and takes the percentile; the result is determined mostly by the CDR3 itself (see PROGRESS 9.8.2).
# Here we bypass get_rank and take the model's actual predicted value for (tcr, pmhc) directly.
#
# Approach: do not modify the original script; generate a temporary copy inside the container with raw-score
# export appended.
#
# Usage: ./scripts/tabr_raw_score.sh <input csv> <output csv>
#   input must contain cdr3, allele, peptide (label column optional)
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(dirname "$HERE")"
RESTRICTED_DIR="${RESTRICTED_DIR:-${REF_ROOT:-$ROOT/refs}/tools-restricted}"
MODEL="$RESTRICTED_DIR/TABR-BERT"
IMG="ncpeak/base:0.7"

IN="${1:?Usage: $0 <in.csv> <out.csv>}"
OUT="${2:?Usage: $0 <in.csv> <out.csv>}"
IN="$(realpath "$IN")"
mkdir -p "$(dirname "$OUT")"
OUT="$(realpath -m "$OUT")"

[ -f "$IN" ] || { echo "[ERR] input does not exist: $IN"; exit 1; }
[ -d "$MODEL" ] || { echo "[ERR] model directory not found: $MODEL"; exit 1; }

docker run --rm \
    -v "$MODEL:/refs/tools-restricted/TABR-BERT" \
    -v "$(dirname "$IN"):/in:ro" \
    -v "$(dirname "$OUT"):/out" \
    -e "IN_NAME=$(basename "$IN")" \
    -e "OUT_NAME=$(basename "$OUT")" \
    "$IMG" bash -lc '
set -e
cd /refs/tools-restricted/TABR-BERT

python3 - <<"PY"
code = open("predict_tcr_pmhc_binding.py").read()
code = code.replace("    preds = []\n    ranks = []",
                    "    preds = []\n    raw_preds = []\n    ranks = []")
code = code.replace("        preds.append(prediction.tolist()[0])",
                    "        preds.append(prediction.tolist()[0])\n"
                    "        raw_preds.append(prediction.tolist()[0])")
code = code.replace("    preds = torch.tensor(preds, dtype=torch.float32)",
                    "    preds = torch.tensor(preds, dtype=torch.float32)\n"
                    "    raw = list(raw_preds)")
code = code.replace("        return ranks, PR, AUC", "        return ranks, raw, PR, AUC")
code = code.replace("        return ranks\n", "        return ranks, raw\n")
code = code.replace(
    "ranks = get_rank(tcr_output, pmhc_output, TCR_neg_df_1k)\ninput_df[\"rank\"] = ranks",
    "ranks, raw = get_rank(tcr_output, pmhc_output, TCR_neg_df_1k)\n"
    "input_df[\"rank\"] = ranks\n"
    "input_df[\"raw_score\"] = raw")
assert "raw_preds" in code and "raw_score" in code, "patch did not take effect"
open("_predict_raw.py", "w").write(code)
print("[patch] generated _predict_raw.py")
PY

python3 _predict_raw.py --input "/in/$IN_NAME" --output "/out/$OUT_NAME" --GPUs 0
rm -f _predict_raw.py
'

echo "[done] $OUT"
head -2 "$OUT"