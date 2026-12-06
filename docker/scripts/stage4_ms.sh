#!/usr/bin/env bash
# stage4_ms: mass-spec integration and sequence attribution
#
# Policy (consistent with run_stage.sh): "the first stage only integrates, it does not run MaxQuant".
# Consume the psm.tsv already produced by FragPipe/MSFragger, do exact matching against the candidate
# peptides and annotate provenance; do not re-search the database -- re-running would not change
# existing results.
#
# Inputs (three sources, all overridable via env):
#   MS_DIR      PXD079646 result root, default data/ms_PXD079646
#   CAND_INFO   candidate table with peptide / ORF_ID / TAP columns, default $MS_DIR/candidates/HLA_TAP.txt
#   MS_GROUPS   analysis groups to include, comma-separated, default all three
#               Exploris_TS1912_2023_2,Exploris_TS1809_2023_1,Velos_TS1912_2022_2
#
# Outputs ($WORK_DIR/result/stage4_ms/):
#   candidates_ms.tsv   mass-spec evidence per candidate peptide (67 unique peptides, already deduplicated)
#   hits.tsv            details of the matched PSMs (annotated with canonical/ncORF provenance)
#   summary.json        funnel counts, per-group statistics, policy and caveats
#   provenance.json     checksums of the input files, for review
#
# Decision policy:
#   - PSM-level FDR <= 1% (Qvalue column; FragPipe already applies group FDR by PE)
#   - only accept 8-11 aa (consistent with the candidate table and the search parameters digest_min/max_length)
#   - exclude Is Decoy = True
#   - exact sequence matching, no I/L merging, no tolerance for missed cleavages
#   - low-complexity peptides (same residue repeated >=4 times or a single residue >=40%) are flagged
#     in the lowcomplex column and kept by default; only --drop-lowcomplex removes them
#   - substring matching lets one PSM be claimed by several candidates, hence n_psm_shared /
#     unique_evidence; for independent-hit counts see funnel.hit_unique_evidence
#
# Usage:
#   ./stage4_ms.sh                          # run all three groups by default
#   ./stage4_ms.sh -g Exploris_TS1912_2023_2   # run a single group only
#   CAND_INFO=xxx.tsv ./stage4_ms.sh -c xxx.tsv
#   ./stage4_ms.sh -c cand.tsv --out /tmp/o --drop-lowcomplex
#   ./stage4_ms.sh -h                       # show this help
set -euo pipefail

DOCKER_DIR="$(cd "$(dirname "$0")/.." && pwd)"
WORK_DIR="${WORK_ROOT:-$DOCKER_DIR/work}"
MS_DIR="${MS_DIR:-$DOCKER_DIR/data/ms_PXD079646}"
CAND_INFO="${CAND_INFO:-}"
GROUPS_ARG=""

# First pick out the --long options and pass them straight through to python; the rest go to getopts.
# Note: long options that take a value (--cand FILE / --ms-dir DIR / --out DIR / --groups A,B)
# must be carried over together with their value, otherwise the value lands in SHORT_ARGS, getopts
# treats it as a positional argument and reports "expected one argument". Value-less switches are
# listed in NOARG.
NOARG="--keep-all-hits --no-substr --allow-modified --drop-lowcomplex --help"
PY_ARGS=()
SHORT_ARGS=()
while (( $# )); do
  case "$1" in
    --*=*)  PY_ARGS+=("$1"); shift ;;                 # --out=DIR form, carries its own value
    --*)
      if [[ " $NOARG " == *" $1 "* ]]; then
        PY_ARGS+=("$1"); shift
      elif (( $# >= 2 )); then
        PY_ARGS+=("$1" "$2"); shift 2                   # --out DIR form, carry the pair over
      else
        echo "[ERROR] long option $1 is missing its value" >&2; exit 1
      fi
      ;;
    *)  SHORT_ARGS+=("$1"); shift ;;
  esac
done
set -- ${SHORT_ARGS[@]+"${SHORT_ARGS[@]}"}

while getopts "m:c:g:h" opt; do
  case "$opt" in
    m) MS_DIR="$OPTARG" ;;
    c) CAND_INFO="$OPTARG" ;;
    g) GROUPS_ARG="$OPTARG" ;;
    h) sed -n '2,/^set -euo/p' "$0" | sed '$d'; exit 0 ;;
    *) echo "Usage: $0 [-m MS_DIR] [-c candidate_table] [-g group1,group2] [--no-substr] [--allow-modified] [--drop-lowcomplex] [--out DIR]" >&2; exit 1 ;;
  esac
done

if [[ ! -d "$MS_DIR" ]]; then
  echo "[ERROR] MS_DIR does not exist: $MS_DIR" >&2
  echo "        stage4 needs the psm.tsv and the target FASTA for PXD079646." >&2
  exit 2
fi

ARGS=(--ms-dir "$MS_DIR")
[[ -n "$CAND_INFO"  ]] && ARGS+=(--cand "$CAND_INFO")
[[ -n "$GROUPS_ARG" ]] && ARGS+=(--groups "$GROUPS_ARG")
ARGS+=("${PY_ARGS[@]+"${PY_ARGS[@]}"}")

export DOCKER_DIR WORK_ROOT="$WORK_DIR"
exec python3 "$DOCKER_DIR/scripts/stage4_ms.py" "${ARGS[@]}"