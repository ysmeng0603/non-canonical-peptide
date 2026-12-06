#!/usr/bin/env bash
# stage1c_novel_lncrna: **novel lncRNA discovery** (aligned with upstream 01_transcriptome_identification/lncRNA)
#
# Upstream chain (under lncRNA/StringTie/):
#   step_1_stringtie.sh         per-sample stringtie -G <Homo_sapiens.GRCh38.113.gtf> -o <SRR>.gtf
#   step_2_merge_gtf.sh         stringtie --merge -G <ref> -o merged.gtf <all SRR>.gtf
#   step_3_gffcompare.sh        gffcompare -r <ref> -o compare merged.gtf
#   step_4_filter_lnc.sh        keep only class_code ∈ {u,i,x,o,j} (not overlapping known transcripts)
#   step_5_filter_len_exon.sh   transcript exon count ≥ 2 and length ≥ 200 bp
#   step_6_extract_lncRNA_fasta.sh  gffread -w → novel lncRNA transcript FASTA
#
# This script implements the same chain; outputs go to work/result/stage1/novel_lncRNA/,
# and can later feed ORFfinder + CPAT/CPC2 coding potential in stage2b.
#
# Note: upstream uses the Ensembl Homo_sapiens.GRCh38.113.gtf here (different from the GENCODE v49
# used by this project's "known lncRNA / pseudogene" branches) -- kept deliberately, see the PROGRESS notes.
set -euo pipefail

DOCKER_DIR="$(cd "$(dirname "$0")/.." && pwd)"
DATA_DIR="${DATA_ROOT:-$DOCKER_DIR/data}"
WORK_DIR="${WORK_ROOT:-$DOCKER_DIR/work}"
REF_DIR="${REF_ROOT:-$DOCKER_DIR/refs}"
IMAGE="${IMAGE:-ncpeak/base:0.7}"
THREADS="${THREADS:-8}"
NOVEL_MIN_LEN="${NOVEL_MIN_LEN:-200}"
NOVEL_MIN_EXON="${NOVEL_MIN_EXON:-2}"
NOVEL_CLASS="${NOVEL_CLASS:-u i x o j}"

OUT="$WORK_DIR/result/stage1/novel_lncRNA"
LOG_DIR="$WORK_DIR/build-logs"
BAM_DIR="$WORK_DIR/result/stage1/bam"
GTF_GZ="$REF_DIR/data/annotation/Homo_sapiens.GRCh38.113.gtf.gz"
GENOME_GZ="$REF_DIR/data/genome/GRCh38.primary_assembly.genome.fa.gz"
mkdir -p "$OUT" "$LOG_DIR"

run() {  # run <logname> <cmd>
  local log="$LOG_DIR/stage1c_$1.log"; shift
  echo "[$(date '+%H:%M:%S')] stage1c/$1" | tee -a "$log"
  docker run --rm \
    -v "$REF_DIR:/refs:ro" \
    -v "$DATA_DIR:/data:ro" \
    -v "$WORK_DIR:/work" \
    -v "$DATA_DIR/extra_data:$DATA_DIR/extra_data:ro" \
    -v "$DOCKER_DIR/scripts:/work/scripts:ro" \
    "$IMAGE" bash -lc "$*" >> "$log" 2>&1
}

# --- 0. Checks --------------------------------------------------------------
shopt -s nullglob
BAMS=("$BAM_DIR"/*.bam)
[ ${#BAMS[@]} -gt 0 ] || { echo "[ERR] no BAM found; run stage1_transcriptome.sh first"; exit 1; }
[ -s "$GTF_GZ" ] || { echo "[ERR] missing Ensembl reference annotation: $GTF_GZ"; exit 1; }
echo "sample BAMs: ${#BAMS[@]}"

# --- 1. Per-sample StringTie assembly ---------------------------------------
echo "=== [1/6] per-sample StringTie assembly (-G Ensembl 113) ==="
run stringtie "set -euo pipefail
export PATH=/opt/conda/envs/py3/bin:\$PATH
mkdir -p /work/result/stage1/novel_lncRNA/step1_assembly
[ -s /work/ref_tmp/ens113.gtf ] || zcat /refs/data/annotation/Homo_sapiens.GRCh38.113.gtf.gz > /work/ref_tmp/ens113.gtf
cd /work/result/stage1/novel_lncRNA/step1_assembly
for bam in /work/result/stage1/bam/*.bam; do
  s=\$(basename \$bam .bam)
  [ -s \$s.gtf ] && { echo \"[skip] \$s\"; continue; }
  echo \"[stringtie] \$s\"
  stringtie \$bam -G /work/ref_tmp/ens113.gtf -o \$s.gtf -p $THREADS
done
ls -l *.gtf | wc -l | xargs echo 'assembly files:'"
N_ASSEMB=$(ls "$OUT"/step1_assembly/*.gtf 2>/dev/null | wc -l)
[ "$N_ASSEMB" -gt 0 ] || { echo "[ERR] StringTie produced no GTF, see $LOG_DIR/stage1c_stringtie.log"; exit 1; }

# --- 2. Merge ---------------------------------------------------------------
echo "=== [2/6] StringTie --merge ==="
run merge "set -euo pipefail
export PATH=/opt/conda/envs/py3/bin:\$PATH
cd /work/result/stage1/novel_lncRNA
mkdir -p step2_merge
ls step1_assembly/*.gtf > step2_merge/mergelist.txt
wc -l < step2_merge/mergelist.txt | xargs echo 'merge inputs:'
stringtie --merge -G /work/ref_tmp/ens113.gtf -o step2_merge/merged.gtf step2_merge/mergelist.txt
echo -n 'transcripts after merge: '; awk '\$3==\"transcript\"' step2_merge/merged.gtf | wc -l"
[ -s "$OUT/step2_merge/merged.gtf" ] || { echo "[ERR] merge failed, see $LOG_DIR/stage1c_merge.log"; exit 1; }

# --- 3. gffcompare to assign class_code -------------------------------------
echo "=== [3/6] gffcompare (-r Ensembl 113) ==="
run gffcompare "set -euo pipefail
export PATH=/opt/conda/envs/py3/bin:\$PATH
cd /work/result/stage1/novel_lncRNA
mkdir -p step3_gffcompare
gffcompare -r /work/ref_tmp/ens113.gtf \
           -o step3_gffcompare/compare \
           step2_merge/merged.gtf
echo '--- class_code distribution ---'
cut -f3 step3_gffcompare/compare.tracking | sort | uniq -c | sort -rn
ls -l step3_gffcompare/"
[ -s "$OUT/step3_gffcompare/compare.annotated.gtf" ] || { echo "[ERR] gffcompare failed, see $LOG_DIR/stage1c_gffcompare.log"; exit 1; }

# --- 4/5. class_code + length/exon filtering --------------------------------
echo "=== [4/6] filter class_code ∈ {$NOVEL_CLASS} ==="
echo "=== [5/6] filter exon ≥ $NOVEL_MIN_EXON and length ≥ $NOVEL_MIN_LEN bp ==="
run filter "set -euo pipefail
cd /work/result/stage1/novel_lncRNA
export PATH=/opt/conda/envs/py3/bin:\$PATH
mkdir -p step4_filter
# class_code lives in gffcompare's "transfrag" annotation: the class_code attribute of compare.<ref>.gtf
SRC=step3_gffcompare/compare.annotated.gtf
[ -s \$SRC ] || SRC=step3_gffcompare/compare.gtf
echo \"source GTF: \$SRC\"
python3 - <<'PY'
import re, os
src = 'step3_gffcompare/compare.annotated.gtf'
if not os.path.exists(src):
    src = 'step3_gffcompare/compare.gtf'
keep_codes = set('$NOVEL_CLASS'.split())
min_exon = $NOVEL_MIN_EXON
min_len = $NOVEL_MIN_LEN

tx = {}      # tid -> {'line':..., 'exons':[(s,e)], 'code':...}
order = []
cur = None
for line in open(src):
    if line.startswith('#'):
        continue
    p = line.rstrip('\n').split('\t')
    if len(p) < 9:
        continue
    attr = p[8]
    m = re.search(r'transcript_id \"([^\"]+)\"', attr)
    if not m:
        continue
    tid = m.group(1)
    code = re.search(r'class_code \"([^\"]*)\"', attr)
    code = code.group(1) if code else ''
    if p[2] == 'transcript':
        if tid not in tx:
            tx[tid] = {'line': line, 'exons': [], 'code': code, 'chrom': p[0], 'strand': p[6]}
            order.append(tid)
        elif code:
            tx[tid]['code'] = code
    elif p[2] == 'exon' and tid in tx:
        tx[tid]['exons'].append((int(p[3]), int(p[4])))

def ok(t):
    v = tx[t]
    if v['code'] not in keep_codes:
        return False
    if len(v['exons']) < min_exon:
        return False
    length = sum(e - s + 1 for s, e in v['exons'])
    if length < min_len:
        return False
    return True

kept = [t for t in order if t in tx and ok(t)]
os.makedirs('step4_filter', exist_ok=True)
outf = 'step4_filter/novel_lncRNA.gtf'
with open(outf, 'w') as fh:
    fh.write('# novel lncRNA: class_code in %s, exon>=%d, len>=%d\\n' % (sorted(keep_codes), min_exon, min_len))
    for t in kept:
        fh.write(tx[t]['line'])
        for s, e in sorted(tx[t]['exons']):
            chrom, strand = tx[t]['chrom'], tx[t]['strand']
            fh.write('\\t'.join([chrom, 'stringtie', 'exon', str(s), str(e), '.', strand, '.',
                                'transcript_id ' + chr(34) + t + chr(34) + ';']) + '\\n')
open('step4_filter/novel_lncRNA.ids.txt', 'w').write('\\n'.join(kept) + ('\\n' if kept else ''))
print('class_code candidate transcripts:', len(order))
print('novel lncRNA transcripts after filtering:', len(kept))
from collections import Counter
print('class_code distribution (before filtering):', dict(Counter(v['code'] for v in tx.values())))
PY
echo '--- filter result ---'; wc -l < step4_filter/novel_lncRNA.ids.txt | xargs echo 'transcripts:'"
[ -s "$OUT/step4_filter/novel_lncRNA.ids.txt" ] || { echo "[ERR] nothing left after filtering, see $LOG_DIR/stage1c_filter.log"; exit 1; }

# --- 6. Extract sequences ---------------------------------------------------
echo "=== [6/6] extracting novel lncRNA transcript sequences ==="
run fasta "set -euo pipefail
export PATH=/opt/conda/envs/py3/bin:\$PATH
cd /work/result/stage1/novel_lncRNA
python /work/scripts/extract_transcripts.py \\
  /refs/data/genome/GRCh38.primary_assembly.genome.fa.gz \\
  step4_filter/novel_lncRNA.gtf \\
  --all \\
  step4_filter/novel_lncRNA.fa
echo '--- FASTA ---'
grep -c '^>' step4_filter/novel_lncRNA.fa | xargs echo 'sequences:'
awk '/^>/{n++; next} {bp[n]+=length(\$0)} END{for(i=1;i<=n;i++) s+=bp[i]; printf \"total: %d bp, mean %.0f bp\\\\n\", s, s/n}' step4_filter/novel_lncRNA.fa"
[ -s "$OUT/step4_filter/novel_lncRNA.fa" ] || echo "  [warn] sequence extraction failed, see $LOG_DIR/stage1c_fasta.log"

echo
echo "=== stage1c (novel lncRNA discovery) done ==="
echo "  output directory: $OUT"
echo "    step2_merge/merged.gtf            StringTie merge"
echo "    step3_gffcompare/compare.*        gffcompare comparison"
echo "    step4_filter/novel_lncRNA.gtf     filtered novel lncRNA GTF"
echo "    step4_filter/novel_lncRNA.fa      transcript sequences (→ stage2b --gtf input)"