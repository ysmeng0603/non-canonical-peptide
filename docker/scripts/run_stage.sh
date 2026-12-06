#!/usr/bin/env bash
# Single entry point: dispatch to the implementation for the given stage name,
# and make sure the symlinks and environment are ready first.
set -euo pipefail

STAGE="${1:-help}"; shift || true
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

bash "$SCRIPT_DIR/setup_links.sh" >&2

case "$STAGE" in
  stage1) exec bash "$SCRIPT_DIR/stage1_transcriptome.sh" "$@" ;;
  stage2) exec bash "$SCRIPT_DIR/stage2_orf.sh"          "$@" ;;
  stage3) exec bash "$SCRIPT_DIR/stage3_hla.sh"          "$@" ;;
  stage4) exec bash "$SCRIPT_DIR/stage4_ms.sh"           "$@" ;;
  stage5) exec bash "$SCRIPT_DIR/stage5_pmt.sh"          "$@" ;;
  verify) exec python3 "$SCRIPT_DIR/../verify/check_inputs.py" "$@" ;;
  help|*)
    cat <<'USAGE'
Usage: run_stage.sh <stage> [args]

  stage1  Transcriptome identification (rMATS / circRNA / stringtie / featureCounts)
  stage2  ORF prediction (JCAST / CPAT / CPC2 / ORFfinder / IRESfinder)
  stage3  HLA-I binding prediction (arcasHLA + netMHCpan)
  stage4  Mass-spec integration and sequence attribution (phase 1 integrates only, does not run MaxQuant)
  stage5  Antigen processing + TCR (NetChop / DeepTAP / TABR-BERT)
  verify  Check inputs and anchors

Environment variables: REF_ROOT / DATA_ROOT / WORK_ROOT / SOFTWARE_ROOT
USAGE
    ;;
esac