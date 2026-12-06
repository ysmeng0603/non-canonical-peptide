#!/usr/bin/env bash
# Run arcasHLA typing for the three additional samples only
# (reuses the container and references of stage3_hla.sh).
set -euo pipefail
DOCKER_DIR="$(cd "$(dirname "$0")/.." && pwd)"
REF_DIR="$DOCKER_DIR/refs"
OUT_DIR="$DOCKER_DIR/work/result/stage3"
LOG_DIR="$DOCKER_DIR/work/build-logs"
IMAGE="ncpeak/r:0.3"
THREADS="${THREADS:-8}"
BAM_SRC="$DOCKER_DIR/data/extra_data/stage1_bam"
mkdir -p "$OUT_DIR/hla" "$LOG_DIR"

AR0="$REF_DIR/models/arcasHLA/dat_IMGTHLA:/opt/conda/envs/py3/share/arcas-hla-0.6.0-2/dat/IMGTHLA:ro"
AR1="$REF_DIR/models/arcasHLA/dat_ref:/opt/conda/envs/py3/share/arcas-hla-0.6.0-2/dat/ref"

SAMPLES="${*:-SRR4785814 SRR4785908 SRR4785957}"
for SRR in $SAMPLES; do
  if [ -s "$OUT_DIR/hla/$SRR.genotype.json" ] && \
     python3 -c "import json,sys;d=json.load(open(sys.argv[1]));sys.exit(0 if d else 1)" \
             "$OUT_DIR/hla/$SRR.genotype.json" 2>/dev/null; then
    echo "[$SRR] already typed, skipping: $(cat "$OUT_DIR/hla/$SRR.genotype.json")"; continue
  fi
  rm -f "$OUT_DIR/hla/$SRR.genotype.json"
  echo "[$(date '+%H:%M:%S')] [$SRR] typing..."
  docker run --rm -v "$AR0" -v "$AR1" \
    -v "$BAM_SRC:/bsrc:ro" -v "$OUT_DIR:/out" \
    "$IMAGE" bash -c "
set -euo pipefail
export PATH=/opt/conda/envs/py3/bin:\$PATH
cd /tmp
arcasHLA extract /bsrc/$SRR.bam -t $THREADS -o /tmp
arcasHLA genotype /tmp/$SRR.extracted.1.fq.gz /tmp/$SRR.extracted.2.fq.gz \
          -g A,B,C -t $THREADS -o /tmp
cp /tmp/$SRR.genotype.json /out/hla/
cat /out/hla/$SRR.genotype.json
" >> "$LOG_DIR/stage3_arcas_$SRR.log" 2>&1

  if [ -s "$OUT_DIR/hla/$SRR.genotype.json" ] && \
     python3 -c "import json,sys;d=json.load(open(sys.argv[1]));sys.exit(0 if d else 1)" \
             "$OUT_DIR/hla/$SRR.genotype.json" 2>/dev/null; then
    echo "  OK   [$SRR] $(cat "$OUT_DIR/hla/$SRR.genotype.json")"
  else
    echo "  FAIL [$SRR] typing failed, see $LOG_DIR/stage3_arcas_$SRR.log"
    rm -f "$OUT_DIR/hla/$SRR.genotype.json"
  fi
done