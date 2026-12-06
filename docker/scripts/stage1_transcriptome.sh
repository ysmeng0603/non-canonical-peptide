#!/usr/bin/env bash
# stage1_transcriptome: transcriptome identification
#
# Pipeline (aligned with upstream 01_transcriptome_identification):
#   1. STAR index build (if not present)
#   2. STAR alignment → BAM
#   3. rMATS differential splicing (between-group comparison)
#   4. rMATS result post-processing → rmats_all.tsv (optional, requires R)
#
# Inputs:
#   /data/rnaseq/<SRR>/<SRR>_1.fastq[.gz]   +  _2.fastq[.gz]
#   /work/sample_groups.tsv                  (SRR<TAB>GROUP)
# Outputs (/work/result/stage1/):
#   star_index/                 STAR index
#   bam/<SRR>.bam              alignment results
#   rMATS/<cmp>/                raw rMATS output
#   summary.json               event counts (validated by assert_anchors.py)
#
# Usage:
#   ./stage1_transcriptome.sh              # full pipeline
#   ./stage1_transcriptome.sh --index-only # index only
#   ./stage1_transcriptome.sh --no-rmats   # align only, skip rMATS
set -euo pipefail

DOCKER_DIR="$(cd "$(dirname "$0")/.." && pwd)"
DATA_DIR="${DATA_ROOT:-$DOCKER_DIR/data}"
WORK_DIR="${WORK_ROOT:-$DOCKER_DIR/work}"
REF_DIR="${REF_ROOT:-$DOCKER_DIR/refs}"
IMAGE="${IMAGE:-ncpeak/r:0.3}"
THREADS="${THREADS:-8}"
# Biological replicates per group; the paper uses 4, lowered to the actual minimum when samples are short (a note is logged)
TSTAT="${TSTAT:-}"
# Read length: the upstream script hardcodes 101; measured 101bp on this dataset (PROGRESS once misrecorded 150)
READLEN="${READLEN:-101}"
# Memory chunk for samtools sort (per thread). 8 threads × 1G = 8 GB peak, safe.
# Increase it on larger machines to reduce disk spill.
SORT_MEM="${SORT_MEM:-1G}"   # samtools sort per-thread memory chunk
LOG_DIR="$WORK_DIR/build-logs"
mkdir -p "$LOG_DIR" "$WORK_DIR/result/stage1"

MODE="all"
case "${1:-}" in
  --index-only) MODE="index" ;;
  --no-rmats)   MODE="nomat" ;;
esac

GROUP_FILE="${GROUP_FILE:-$WORK_DIR/sample_groups.tsv}"
GTF="$REF_DIR/data/annotation/gencode.v44.primary_assembly.annotation.gtf.gz"
GENOME="$REF_DIR/data/genome/GRCh38.primary_assembly.genome.fa.gz"

# --- Environment checks ------------------------------------------------------
[ -s "$GTF" ]    || { echo "[ERR] missing GTF: $GTF"; exit 1; }
[ -s "$GENOME" ] || { echo "[ERR] missing genome FASTA: $GENOME"; exit 1; }
if [ ! -s "$GROUP_FILE" ]; then
  echo "[ERR] missing sample group file: $GROUP_FILE"
  echo "      format: each line is 'SRR_id<TAB>group_name', for example:"
  echo "      SRR4785813<TAB>HC"
  echo "      SRR4785879<TAB>RA"
  exit 1
fi

# Symlink into /work (the upstream scripts use relative paths)
bash "$DOCKER_DIR/scripts/setup_links.sh" >/dev/null 2>&1 || true

run() {  # run <logname> <cmd...>
  local log="$LOG_DIR/stage1_$1.log"; shift
  echo "[$(date '+%H:%M:%S')] $*" | tee -a "$log"
  docker run --rm \
    -v "$REF_DIR:/refs:ro" \
    -v "$DATA_DIR:/data:ro" \
    -v "$WORK_DIR:/work" \
    -v "$GROUP_FILE:/work/sample_groups.tsv:ro" \
    -e THREADS="$THREADS" \
    "$IMAGE" bash -lc "$*" >> "$log" 2>&1
}

# --- 1. STAR index ----------------------------------------------------------
# Memory budget (measured pitfall): this machine has 24 GB. If --limitGenomeGenerateRAM
#   is set close to physical memory, STAR keeps all 25 suffix-array chunks in RAM and
#   thrashes against swap, producing nothing for 37 minutes (the process sits in D state
#   the whole time and no chunk file appears in the index directory). At 16 GB STAR
#   sorts and spills to disk as it goes, which runs at normal speed. STAR threads are
#   also halved to avoid contention with the system/build.
STAR_IDX=/work/result/stage1/star_index
IDX_THREADS="${IDX_THREADS:-$(( THREADS / 2 ))}"
IDX_RAM="${IDX_RAM:-16000000000}"
if [ ! -s "$WORK_DIR/result/stage1/star_index/SA" ]; then
  echo "=== [1/4] building STAR index (SAsparseD=2, threads=$IDX_THREADS, RAM limit $((IDX_RAM/1000000000))GB) ==="
  run index "set -euo pipefail
mkdir -p /work/ref_tmp
if [ ! -s /work/ref_tmp/genome.fa ]; then
  zcat /refs/data/genome/GRCh38.primary_assembly.genome.fa.gz > /work/ref_tmp/genome.fa
  zcat /refs/data/annotation/gencode.v44.primary_assembly.annotation.gtf.gz > /work/ref_tmp/annotation.gtf
fi
mkdir -p $STAR_IDX
STAR --runMode genomeGenerate \
     --runThreadN $IDX_THREADS \
     --genomeDir $STAR_IDX \
     --genomeFastaFiles /work/ref_tmp/genome.fa \
     --sjdbGTFfile /work/ref_tmp/annotation.gtf \
     --sjdbOverhang $((READLEN - 1)) \
     --genomeSAsparseD 2 \
     --limitGenomeGenerateRAM $IDX_RAM
test -s $STAR_IDX/SA || { echo '[ERR] index did not produce an SA file'; exit 1; }"
else
  echo "=== [1/4] STAR index already exists, skipping ==="
  # rMATS uses /work/ref_tmp/annotation.gtf; if the index was built elsewhere, the GTF must be created here
  if [ ! -s "$WORK_DIR/ref_tmp/annotation.gtf" ]; then
    echo "  creating ref_tmp (rMATS needs the GTF)…"
    run index "set -euo pipefail
mkdir -p /work/ref_tmp
[ -s /work/ref_tmp/genome.fa ] || zcat /refs/data/genome/GRCh38.primary_assembly.genome.fa.gz > /work/ref_tmp/genome.fa
[ -s /work/ref_tmp/annotation.gtf ] || zcat /refs/data/annotation/gencode.v44.primary_assembly.annotation.gtf.gz > /work/ref_tmp/annotation.gtf
ls -l /work/ref_tmp/"
  fi
fi
[ "$MODE" = "index" ] && exit 0

# --- 2. Alignment -----------------------------------------------------------
echo "=== [2/4] STAR alignment ==="
SAMPLES=$(awk -F'\t' 'NF>=1 && $1!~/^#/ {print $1}' "$GROUP_FILE")
for SRR in $SAMPLES; do
  if [ -s "$WORK_DIR/result/stage1/bam/$SRR.bam" ]; then
    echo "  [$SRR] BAM already exists, skipping"; continue
  fi
  # Locate input files (supports .fastq / .fastq.gz / .fq[.gz])
  R1=""; R2=""
  for ext in fastq fq fastq.gz fq.gz; do
    [ -s "$DATA_DIR/rnaseq/$SRR/${SRR}_1.$ext" ] && { R1="/data/rnaseq/$SRR/${SRR}_1.$ext"; R2="/data/rnaseq/$SRR/${SRR}_2.$ext"; break; }
  done
  [ -n "$R1" ] || { echo "  [$SRR] no FASTQ found, skipping"; continue; }
  # Uncompressed input cannot go through zcat
  case "$R1" in *.gz) ZCAT=zcat ;; *) ZCAT=cat ;; esac

  echo "  [$SRR] aligning…"
  # BAM sort memory (measured pitfall): with 30M paired reads STAR hard-requires ~19 GB for
  #   SortedByCoordinate and lowering --limitBAMsortRAM does not help -- it checks first and
  #   then sorts, so insufficient memory is fatal instead of chunked automatically. On this
  #   24 GB machine that necessarily fails.
  # Solution: have STAR emit an unsorted BAM only (Unsorted), then use samtools sort -m to
  #   sort by chunked spilling, which is the standard way to handle large BAMs on small machines.
  run "align_$SRR" "set -euo pipefail
mkdir -p /work/result/stage1/bam /work/result/stage1/star_tmp/$SRR
STAR --runThreadN $THREADS \
     --genomeDir $STAR_IDX \
     --readFilesIn $R1 $R2 \
     --readFilesCommand $ZCAT \
     --outFileNamePrefix /work/result/stage1/star_tmp/$SRR/ \
     --outSAMtype BAM Unsorted \
     --outSAMattrRGline ID:$SRR SM:$SRR \
     --quantMode GeneCounts
UNS=/work/result/stage1/star_tmp/$SRR/Aligned.out.bam
test -s \$UNS || { echo '[ERR] STAR produced no BAM'; exit 1; }
echo '  sorting (samtools, chunked spill)…'
samtools sort -@ $THREADS -m $SORT_MEM -o /work/result/stage1/bam/$SRR.bam \$UNS
samtools index /work/result/stage1/bam/$SRR.bam
samtools quickcheck -v /work/result/stage1/bam/$SRR.bam && echo 'BAM validation OK'
rm -rf /work/result/stage1/star_tmp/$SRR/_STARtmp \$UNS"
done

[ "$MODE" = "nomat" ] && exit 0

# --- 3. rMATS ---------------------------------------------------------------
echo "=== [3/4] rMATS differential splicing ==="
RR=/work/result/stage1/rmats
mkdir -p "$WORK_DIR/result/stage1/rmats"
# Build the BAM list for each group (clear first to avoid duplicate appends)
#
# Format pitfall (measured): rMATS reads the whole file with `fp.read().strip(' ,\n')` and
#   expects **a single line, comma-separated** string of BAM paths (e.g. `a.bam,b.bam`).
#   If written as one path per line, the newlines survive in the string and rMATS fails to
#   parse with `invalid literal for int(): 'pathA\npathB'`; the statistics stage then crashes
#   and all *MATS.JC.txt are empty (fromGTF.* is fine, which makes it easy to mistake the
#   run for a success).
rm -f "$WORK_DIR"/result/stage1/rmats/bamlist_*.txt
GROUP_NAMES=$(awk -F'\t' 'NF>=2 {print $2}' "$GROUP_FILE" | sort -u)
for grp in $GROUP_NAMES; do
  awk -F'\t' -v g="$grp" 'NF>=2 && $2==g {printf "/work/result/stage1/bam/%s.bam,", $1}' "$GROUP_FILE" \
    | sed 's/,$//' > "$WORK_DIR/result/stage1/rmats/bamlist_$grp.txt"
done
G1=$(echo "$GROUP_NAMES" | head -1); G2=$(echo "$GROUP_NAMES" | tail -1)
CMP="${G1}_vs_${G2}"
echo "  groups: $(echo $GROUP_NAMES | tr '\n' ' ')  →  comparison: $CMP"
echo "  bamlist_$G1: $(cat "$WORK_DIR/result/stage1/rmats/bamlist_$G1.txt")"

# tstat must not exceed the number of samples per group (the paper uses 4)
# Note: bamlist is a single comma-separated line (required by rMATS), so wc -l cannot count samples
count_bams() {  # count_bams <bamlist file>  -> number of comma-separated BAMs
  # bamlist is a single line with no trailing newline, so wc -l returns 0; count by splitting on commas
  local f="$1"
  [ -s "$f" ] || { echo 0; return; }
  awk -F',' '{n=0; for(i=1;i<=NF;i++) if($i!="") n++; print n}' "$f"
}
N1=$(count_bams "$WORK_DIR/result/stage1/rmats/bamlist_$G1.txt")
N2=$(count_bams "$WORK_DIR/result/stage1/rmats/bamlist_$G2.txt")
if [ "$N1" -eq 0 ] || [ "$N2" -eq 0 ]; then
  echo "[ERR] BAM list is empty ($G1=$N1, $G2=$N2); check $GROUP_FILE and the bam/ directory"
  exit 1
fi
NMIN=$(( N1 < N2 ? N1 : N2 ))
if [ -z "$TSTAT" ]; then
  if [ "$NMIN" -lt 4 ]; then TSTAT=$NMIN; else TSTAT=4; fi
  # Note: `[ cond ] && echo` must not be used here. When the condition is false the line returns 1, and with set -e the script exits silently
  if [ "$NMIN" -lt 4 ]; then
    echo "  [warn] only $NMIN sample(s) per group at minimum (paper uses 4); tstat lowered to $TSTAT and the numbers are not comparable to the paper anchors"
  fi
fi
echo "  $G1=$N1 / $G2=$N2, tstat=$TSTAT"

run "rmats_$CMP" "set -euo pipefail
RMATS_PY=/opt/conda/envs/py27/bin/rmats.py
PY27=/opt/conda/envs/py27/bin/python2.7
test -x \$RMATS_PY || { echo '[ERR] rMATS missing from image: '\$RMATS_PY; exit 1; }
echo \"rMATS entry point: \$RMATS_PY (\$(\$PY27 \$RMATS_PY --version 2>&1 | head -1))\"
mkdir -p $RR/$CMP
\$PY27 \$RMATS_PY \\
  --b1 /work/result/stage1/rmats/bamlist_$G1.txt \\
  --b2 /work/result/stage1/rmats/bamlist_$G2.txt \\
  --gtf /work/ref_tmp/annotation.gtf \\
  -t paired --readLength $READLEN --nthread $THREADS --tstat $TSTAT \\
  --libType fr-unstranded --od $RR/$CMP
# Output validation: non-empty fromGTF.* only means the events were parsed, not that statistics succeeded.
# *MATS.JC.txt must contain data rows, otherwise the run is treated as failed (this is how it "falsely succeeded" before).
TOT=0
for f in $RR/$CMP/*.MATS.JC.txt; do
  [ -s \"\$f\" ] || continue
  n=\$(( \$(wc -l < \"\$f\") - 1 )); TOT=\$(( TOT + n ))
  echo \"  \$(basename \$f): \$n rows\"
done
echo \"MATS event total: \$TOT\"
[ \"\$TOT\" -gt 0 ] || { echo '[ERR] rMATS statistics produced 0 rows: check the bamlist format/tstat/BAM validity'; exit 1; }"

# --- 4. Summary -------------------------------------------------------------
echo "=== [4/4] summary ==="
python3 - "$WORK_DIR/result/stage1" <<'PY'
import json, os, sys, glob
root = sys.argv[1]
out = {"AS": {}, "circRNA": {}, "lncRNA": {}, "pseudogene": {}}
rm = os.path.join(root, "rmats")
for cmp_dir in glob.glob(os.path.join(rm, "*")):
    name = os.path.basename(cmp_dir)
    for t in ["SE","MXE","A3SS","A5SS","RI"]:
        f = os.path.join(cmp_dir, f"{t}.MATS.JC.txt")
        if not os.path.exists(f): continue
        with open(f) as fh:
            rows = sum(1 for _ in fh) - 1
        out["AS"][f"{t}_{name}"] = rows
bam = glob.glob(os.path.join(root, "bam", "*.bam"))
out["bam_count"] = len(bam)
p = os.path.join(root, "summary.json")
json.dump(out, open(p, "w"), indent=2, ensure_ascii=False)
print("wrote", p)
print(json.dumps(out, indent=2, ensure_ascii=False))
PY
echo "=== stage1 done ==="