#!/usr/bin/env bash
# chr6 prescreen + HLA typing (chains automatically once alignment finishes)
#
# NOTE: the original script hard-coded the docker directory of the development
# machine. It now resolves it from the script location, which is what the other
# pipeline scripts do; behaviour is otherwise unchanged.
set -uo pipefail
cd "$(cd "$(dirname "$0")/.." && pwd)"
LOG=work/build-logs/prescreen_type.log
log(){ echo "[$(date '+%m-%d %H:%M:%S')] $*" | tee -a "$LOG"; }

SAMPLES="${*:-SRR4785834 SRR4785830}"

log "=== chr6 prescreen ==="
docker run --rm \
  -v "$PWD/data/extra_data/stage1_bam:/bams:ro" \
  -v "$PWD/work:/w" -v "$PWD/scripts:/s:ro" \
  ncpeak/base:0.7 \
  python3 /s/prescreen_chr6.py --bam-dir /bams --out /w/extra_prescreen2.tsv \
    --samtools /opt/conda/envs/py3/bin/samtools >> "$LOG" 2>&1
rc=$?
[ "$rc" -eq 0 ] && log "prescreen OK" || log "prescreen failed rc=$rc"
cat work/extra_prescreen2.tsv 2>/dev/null | tee -a "$LOG"

log "=== HLA typing ==="
bash scripts/hla_extra_samples.sh $SAMPLES >> work/build-logs/hla_auto.log 2>&1
log "typing stage finished; results in work/result/stage3/hla/"
for s in $SAMPLES; do
  f=work/result/stage3/hla/$s.genotype.json
  [ -s "$f" ] && log "  $s: $(cat $f)"
done
log "=== pipeline finished ==="