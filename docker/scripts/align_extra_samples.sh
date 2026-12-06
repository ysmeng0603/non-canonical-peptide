#!/usr/bin/env bash
# align_extra_samples: align supplementary samples (fastq from converted .sra) to GRCh38
#
# Relation to stage1_transcriptome.sh:
#   - reuses the same star_index, the same STAR parameters and the same samtools chunked sorting
#   - difference: the input fastq is not in /data/rnaseq but in extra_data, and the output BAM is
#     written to the extra_data disk (the project disk has only 32 GB left, not enough for the
#     18 GB of new BAMs plus intermediate files)
#
# Usage:
#   ./align_extra_samples.sh                 # all 3 samples, one after another
#   ./align_extra_samples.sh SRR4785814      # only the given sample
#
# Requirements:
#   work/result/stage1/star_index/  already built
#   data/extra_data/rnaseq/<SRR>/<SRR>_{1,2}.fastq.gz   symlinked to fastq_tmp
#   work/result/stage1/bam/<SRR>.bam  symlinked to extra_data/stage1_bam
set -euo pipefail

DOCKER_DIR="$(cd "$(dirname "$0")/.." && pwd)"
DATA_DIR="${DATA_ROOT:-$DOCKER_DIR/data}"
WORK_DIR="${WORK_ROOT:-$DOCKER_DIR/work}"
REF_DIR="${REF_ROOT:-$DOCKER_DIR/refs}"
IMAGE="${IMAGE:-ncpeak/r:0.3}"
THREADS="${THREADS:-8}"
# Per-thread memory block for samtools sort. 8 threads × 1G = 8 GB; this machine has 23 GB, leaving plenty of headroom for STAR leftovers.
SORT_MEM="${SORT_MEM:-1G}"
LOG_DIR="$WORK_DIR/build-logs"
mkdir -p "$LOG_DIR"

# Only these samples go through this script
SAMPLES="${*:-SRR4785814 SRR4785908 SRR4785957}"

STAR_IDX=/work/result/stage1/star_index
[ -s "$WORK_DIR/result/stage1/star_index/SA" ] || { echo "[ERR] star_index does not exist"; exit 1; }

log() { echo "[$(date '+%m-%d %H:%M:%S')] $*"; }

for SRR in $SAMPLES; do
  BAM_HOST="$DATA_DIR/extra_data/stage1_bam/$SRR.bam"

  # BAM symlink exists but target is empty -> treat as unfinished and continue; if non-empty, skip
  if [ -s "$BAM_HOST" ]; then
    log "[$SRR] BAM already exists ($(du -h "$BAM_HOST" | cut -f1)), skipping"
    continue
  fi

  # The symlink points to a container path /fastq_raw/... invisible on the host -> check the real files
  R1_REAL="$DATA_DIR/extra_data/fastq_tmp/${SRR}_1.fastq.gz"
  R2_REAL="$DATA_DIR/extra_data/fastq_tmp/${SRR}_2.fastq.gz"
  [ -s "$R1_REAL" ] && [ -s "$R2_REAL" ] || { log "[$SRR] FASTQ missing, skipping"; continue; }

  log "[$SRR] starting alignment ($(du -h "$R1_REAL" | cut -f1))"

  # extra_data/rnaseq is mounted at /data/rnaseq inside the container (read-only)
  # stage1_bam is mounted at an independent path outside /work/result/stage1/bam and then symlinked
  docker run --rm --network host \
    -v "$DATA_DIR/extra_data/fastq_tmp:/fastq_raw:ro" \
    -v "$DATA_DIR/extra_data/rnaseq:/data/rnaseq:ro" \
    -v "$DATA_DIR/extra_data/stage1_bam:/bigbam" \
    -v "$WORK_DIR:/work" \
    -v "$REF_DIR:/refs:ro" \
    -e THREADS="$THREADS" -e SORT_MEM="$SORT_MEM" -e SRR="$SRR" \
    -e STAR_IDX="$STAR_IDX" \
    "$IMAGE" bash -c '
set -euo pipefail
R1=/data/rnaseq/$SRR/${SRR}_1.fastq.gz
R2=/data/rnaseq/$SRR/${SRR}_2.fastq.gz
mkdir -p /work/result/stage1/star_tmp/$SRR /bigbam

STAR --runThreadN $THREADS \
     --genomeDir $STAR_IDX \
     --readFilesIn $R1 $R2 \
     --readFilesCommand zcat \
     --outFileNamePrefix /work/result/stage1/star_tmp/$SRR/ \
     --outSAMtype BAM Unsorted \
     --outSAMattrRGline ID:$SRR SM:$SRR \
     --quantMode GeneCounts

UNS=/work/result/stage1/star_tmp/$SRR/Aligned.out.bam
test -s $UNS || { echo "[ERR] STAR produced no BAM"; exit 1; }
echo "  unsorted BAM: $(du -h $UNS | cut -f1)"

# Sorted output goes straight to /bigbam (the extra_data disk)
samtools sort -@ $THREADS -m $SORT_MEM -T /bigbam/sort_tmp_$SRR -o /bigbam/$SRR.bam $UNS
samtools index /bigbam/$SRR.bam
samtools quickcheck -v /bigbam/$SRR.bam && echo "  BAM check OK: $(du -h /bigbam/$SRR.bam | cut -f1)"

rm -rf /work/result/stage1/star_tmp/$SRR/_STARtmp $UNS
' 2>&1 | tee -a "$LOG_DIR/align_extra_$SRR.log"

  if [ -s "$BAM_HOST" ]; then
    log "[$SRR] ✅ done $(du -h "$BAM_HOST" | cut -f1)"
  else
    log "[$SRR] ❌ failed, see $LOG_DIR/align_extra_$SRR.log"
  fi
done

log "all finished"