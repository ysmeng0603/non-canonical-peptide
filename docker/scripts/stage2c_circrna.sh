#!/usr/bin/env bash
# stage2c_circrna: ORF prediction + coding-potential classification for the circRNA branch
#
# Mirrors upstream 02_ORF_prediction/circRNA:
#   get_BSJ_seq.sh    extract the circular sequence (upstream takes the last 10 nt + first
#                     10 nt to check the junction)
#   ORF_finder.sh    ORFfinder -in repeat4.fa -s 0 -ml 30 -outfmt 1/0
#   CPAT.sh          CPAT -g single.fa -d Human_logitModel.RData -x Human_Hexamer.tsv
#   IRES_finder.sh   IRESfinder -f single.fa -o <out>
#
# How it differs from the lncRNA/pseudogene branch (all within this one step):
#   1. **The sequence must be repeated 4 times** before being fed to ORFfinder. A circRNA
#      can be translated around the circle, and an ORF spanning the BSJ would be truncated
#      in a single-copy linear sequence; repeating it 4 times lets that ORF appear intact
#      inside the sequence (the upstream directory is literally named seq_repeat_4).
#   2. **Keep only ORFs spanning the BSJ.** Criterion: in the repeat4 coordinate system the
#      ORF's CDS interval crosses at least one multiple-of-L boundary (L = single-copy
#      length), i.e. it really goes around the junction. ORFs that do not span the BSJ come
#      from the linear segment and are not peptides specific to circular RNA.
#   3. Coding criterion identical to upstream: CPAT Coding_prob >= 0.364 **and** CPC2 says coding.
#
# Input: work/result/stage1/circRNA/merged/<SRR>.circRNA.tsv
#        columns chrom start end strand length bsj_reads n_tools tools
# Output: work/result/stage2/circRNA/
#   seq/single.fa  seq/repeat.fa     circular sequences
#   orf/          ORFfinder output (ORFs spanning the BSJ are listed separately in bsj_orf.txt)
#   cpat/ cpc2/   coding potential
#   coding/       entries that pass the intersection
#   candidates.tsv  peptide/allele candidate table (input for stage5)
#   summary.json
#
# Usage:
#   ./stage2c_circrna.sh                       # merged table of all samples
#   ./stage2c_circrna.sh --srr SRR4785991      # a single sample
#   ./stage2c_circrna.sh --max 500             # trial run on 500 first
set -euo pipefail

DOCKER_DIR="$(cd "$(dirname "$0")/.." && pwd)"
WORK_DIR="${WORK_ROOT:-$DOCKER_DIR/work}"
REF_DIR="${REF_ROOT:-$DOCKER_DIR/refs}"
IMAGE="${IMAGE:-ncpeak/base:0.7}"
THREADS="${THREADS:-8}"

# Restrict to a single sample (empty = all samples)
ONLY_SRR=""
# Maximum number of circRNAs to take (0 = all)
MAX_CIRC="${MAX_CIRC:-0}"
# CPAT threshold (upstream: 0.364)
CPAT_CUTOFF="${CPAT_CUTOFF:-0.364}"
# Minimum circular sequence length
MIN_LEN="${MIN_LEN:-200}"
# Minimum ORF length in amino acids (upstream: -ml 30)
MIN_ORF_AA="${MIN_ORF_AA:-30}"
# Number of times the circular sequence is repeated (upstream: 4)
REPEAT="${REPEAT:-4}"

while [ $# -gt 0 ]; do
  case "$1" in
    --srr)     ONLY_SRR="$2"; shift 2 ;;
    --max)     MAX_CIRC="$2"; shift 2 ;;
    -h|--help) sed -n '2,36p' "$0"; exit 0 ;;
    *) echo "unknown argument: $1"; exit 1 ;;
  esac
done

LOG_DIR="$WORK_DIR/build-logs"
OUT="$WORK_DIR/result/stage2/circRNA"
CIRC_DIR="$WORK_DIR/result/stage1/circRNA/merged"
GENOME="$REF_DIR/data/circ_index/genome.fa"

mkdir -p "$LOG_DIR" "$OUT"/{seq,orf,cpat,cpc2,coding,ires}
[ -s "$GENOME" ] || { echo "[ERR] missing genome: $GENOME"; exit 1; }

run() {  # run <logname> <cmd>
  local log="$LOG_DIR/stage2c_$1.log"; shift
  echo "[$(date '+%H:%M:%S')] $*" | tee -a "$log"
  docker run --rm \
    -v "$REF_DIR:/refs:ro" \
    -v "$WORK_DIR:/work" \
    -v "$DOCKER_DIR/scripts:/work/scripts:ro" \
    "$IMAGE" bash -lc "$*" >> "$log" 2>&1
}

# --- 0. Merge the per-sample circRNA tables ---------------------------------
echo "==================== circRNA branch ===================="
echo "=== [1/8] Collecting the circRNAs of each sample ==="
if [ -n "$ONLY_SRR" ]; then
  SRRS="$ONLY_SRR"
else
  SRRS=$(ls "$CIRC_DIR"/*.circRNA.tsv 2>/dev/null | sed 's|.*/||; s|\.circRNA\.tsv$||' | sort | tr '\n' ' ')
fi
[ -n "$SRRS" ] || { echo "[ERR] no *.circRNA.tsv under $CIRC_DIR"; exit 1; }
echo "  samples: $SRRS"

# The same circRNA may appear in several samples -> merge into one row, recording the
# number of samples and the maximum bsj_reads.
# Per-sample table columns: chrom start end strand length bsj_reads n_tools tools
# Key on chrom+start+end+strand; bsj_reads takes the maximum (NOT summed across samples,
# because read counts from different samples are not directly additive), and n_samples
# records how many times it occurs.
{
  echo -e "chrom\tstart\tend\tstrand\tbsj_reads\ttools"
  for s in $SRRS; do
    f="$CIRC_DIR/$s.circRNA.tsv"
    [ -s "$f" ] || continue
    awk -F'\t' 'NR>1 { print $1"\t"$2"\t"$3"\t"$4"\t"$6"\t"$8 }' "$f"
  done
} | awk -F'\t' '
  NR==1 { next }
  {
    k=$1 FS $2 FS $3 FS $4
    n[k]++; if ($5+0 > b[k]) b[k]=$5+0; t[k]=$6
  }
  END { for (k in n) print k"\t"n[k]"\t"b[k]"\t"t[k] }' \
  | sort -t$'\t' -k1,1 -k2,2n \
  | { echo -e "chrom\tstart\tend\tstrand\tn_samples\tmax_bsj_reads\ttools"; cat; } \
  > "$OUT/merged_all.tsv"

N_MERGED=$(($(wc -l < "$OUT/merged_all.tsv") - 1))
echo "  circRNAs after merging: $N_MERGED"

# --- 1. Extract the circular sequences --------------------------------------
echo "=== [2/8] Extracting circular sequences (repeated $REPEAT times) ==="
run seq "set -euo pipefail
export PATH=/opt/conda/envs/py3/bin:\$PATH
cd /work/result/stage2/circRNA
python3 /work/scripts/extract_circ_seq.py \
  /refs/data/circ_index/genome.fa merged_all.tsv seq \
  --repeat $REPEAT --min-len $MIN_LEN 2>&1 | tail -8"
N_SEQ=$(grep -c '^>' "$OUT/seq/single.fa" 2>/dev/null || echo 0)
echo "  sequence count: $N_SEQ"
[ "$N_SEQ" -gt 0 ] || { echo "[ERR] no sequences were extracted, see $LOG_DIR/stage2c_seq.log"; exit 1; }

# Cap the number of records (for trial runs)
if [ "$MAX_CIRC" -gt 0 ] && [ "$N_SEQ" -gt "$MAX_CIRC" ]; then
  echo "  limited to the first $MAX_CIRC records (MAX_CIRC=$MAX_CIRC)"
  for f in single repeat; do
    awk -v n="$MAX_CIRC" '/^>/ { c++ } c <= n' "$OUT/seq/$f.fa" > "$OUT/seq/$f.fa.tmp"
    mv "$OUT/seq/$f.fa.tmp" "$OUT/seq/$f.fa"
  done
  N_SEQ=$MAX_CIRC
fi

# --- 2. ORFfinder (run on repeat4, then keep the BSJ-spanning ORFs) ----------
echo "=== [3/8] ORFfinder (repeat$REPEAT, -s 0 -ml $MIN_ORF_AA) + BSJ-spanning filter ==="
run orf "set -euo pipefail
export PATH=/opt/bio:\$PATH
cd /work/result/stage2/circRNA
# Run -outfmt 1 (nucleotide) only. Protein sequences are translated directly from the
# nucleotide output by filter_bsj_orf.py; a second pass with -outfmt 0 is skipped because on
# the 383 Mb 4x sequence that pass costs another hour or more while the information is
# completely redundant. The -outfmt 1 output is already in mRNA orientation (the minus
# strand is reverse-complemented as well; verified directly: when translated 5632/5632
# start with M and none has an internal stop).
ORFfinder -in seq/repeat.fa -s 0 -ml $MIN_ORF_AA -out orf/orf_nt.fasta -outfmt 1 2>&1 | tail -3 || true
echo -n 'ORF(nt) sequence count: '; grep -c '^>' orf/orf_nt.fasta 2>/dev/null || echo 0"

echo "  --- selecting ORFs that span the BSJ ---"
run bsj "set -euo pipefail
export PATH=/opt/conda/envs/py3/bin:\$PATH
cd /work/result/stage2/circRNA
# stderr carries the summary statistics while stdout carries the TSV -- the two must stay
# separate, otherwise the statistics lines would end up mixed into the table
python3 /work/scripts/filter_bsj_orf.py seq/single.fa orf/orf_nt.fasta $REPEAT \
  > coding/bsj_orf.txt 2> coding/bsj_orf.err
cat coding/bsj_orf.err"
# bsj_orf.txt holds both BSJ-spanning ORFs and within-copy ones (flagged by cross_bsj);
# only the spanning ones are counted here
N_BSJ=$(awk -F'\t' 'NR>1 && $7=="True"' "$OUT/coding/bsj_orf.txt" 2>/dev/null | wc -l)
N_ORF=$(awk 'NR>1' "$OUT/coding/bsj_orf.txt" 2>/dev/null | wc -l)
echo "  $N_ORF ORFs after deduplication, of which $N_BSJ span the BSJ"

# --- 3. CPAT ----------------------------------------------------------------
echo "=== [4/8] CPAT coding potential (threshold $CPAT_CUTOFF) ==="
run cpat "set -euo pipefail
cd /work/result/stage2/circRNA
cpat_run -g seq/single.fa \
  -d /opt/software/CPAT/Human_logitModel.RData \
  -x /opt/software/CPAT/Human_Hexamer.tsv \
  -o cpat/cpat_out 2>&1 | tail -3
echo -n 'CPAT result rows: '; grep -vc '^#' cpat/cpat_out.ORF_prob.best.tsv 2>/dev/null || echo 0"
[ -s "$OUT/cpat/cpat_out.ORF_prob.best.tsv" ] || echo "  [warn] CPAT produced no results"

# --- 4. CPC2 ----------------------------------------------------------------
echo "=== [5/8] CPC2 coding potential ==="
run cpc2 "set -euo pipefail
export PATH=/opt/conda/envs/py3/bin:\$PATH
cd /work/result/stage2/circRNA
python /opt/software/CPC2-bin/CPC2.py -i seq/single.fa -o cpc2/cpc2_out 2>&1 | tail -3
echo -n 'CPC2 result rows: '; grep -vc '^#' cpc2/cpc2_out 2>/dev/null || echo 0"
[ -s "$OUT/cpc2/cpc2_out" ] || echo "  [warn] CPC2 produced no results"

# --- 5. IRESfinder (circular RNA translation initiation sites, same as upstream IRES_finder.sh) ---
# Recorded and overlap-counted only; it does not feed the coding decision -- upstream does not
# use it to filter ORFs either. It provides the supporting information of "does this circRNA
# have an IRES".
echo "=== [6/8] IRESfinder ==="
run ires "set -euo pipefail
cd /work/result/stage2/circRNA
# iresfinder_run is a wrapper script inside the image: it cds into a temporary directory
# before running, so -f/-o must both be **absolute** paths; relative ones cannot be resolved
# from that temporary directory.
iresfinder_run -f /work/result/stage2/circRNA/seq/single.fa -o /work/result/stage2/circRNA/ires/ires_out.txt 2>&1 | tail -3
echo -n 'IRES result rows: '; grep -vc '^#' ires/ires_out.txt 2>/dev/null || echo 0" || \
  echo "  [warn] IRESfinder produced no results (does not affect the following steps)"

# --- 6. Coding filter + candidate peptide generation ------------------------
echo "=== [7/8] Coding filter (CPAT >= $CPAT_CUTOFF and CPC2 = coding) ==="
run coding "set -euo pipefail
export PATH=/opt/conda/envs/py3/bin:\$PATH
cd /work/result/stage2/circRNA
python3 /work/scripts/coding_filter.py /work/result/stage2/circRNA $CPAT_CUTOFF 2>&1 | tail -5
echo -n 'coding sequences: '; wc -l < coding/coding_ids.txt 2>/dev/null || echo 0"

# --- 6. Generate the candidate peptide table (peptide x allele) -------------
# stage5_pmt.sh looks for stage1/circRNA/candidates.tsv and then
# stage2/circRNA/candidates.tsv, so the output must carry this exact name and contain both
# the peptide and the allele column.
#
# Peptide source: on the ORF protein sequence of circRNAs that span the BSJ **and** pass the
# coding filter, the 8-11 mers that **cover the junction** (the common NetMHCpan lengths plus
# upstream's -l 8,9,10,11).
# Only windows covering the junction are taken: the parts of an ORF far from the junction
# exist unchanged on linear transcripts, so they are not non-canonical peptides.
# (An earlier version cut all k-mers of the whole ORF, and a single 28 kb circRNA alone
# contributed 93 thousand peptides.)
echo "=== [8/8] Generating candidate peptides (peptide x allele) ==="
run cand "set -euo pipefail
export PATH=/opt/conda/envs/py3/bin:\$PATH
cd /work/result/stage2/circRNA
python3 /work/scripts/make_circ_candidates.py \
  --bsj coding/bsj_orf.txt \
  --coding coding/coding_ids.txt \
  --groups /work/sample_groups.tsv \
  --hla /work/result/stage3/hla \
  --out candidates.tsv \
  --min 8 --max 11 2>&1 | tail -20 || echo '  [warn] candidate peptide generation failed (see the log for details)'"

if [ -s "$OUT/candidates.tsv" ]; then
  N_PEP=$(awk -F'\t' 'NR>1 {print $1}' "$OUT/candidates.tsv" | sort -u | wc -l)
  N_PAIR=$(awk 'NR>1 && $0 !~ /^#/' "$OUT/candidates.tsv" | wc -l)
  echo "  candidate peptides: $N_PEP, peptide x allele: $N_PAIR pairs"
else
  N_PEP=0; N_PAIR=0
  echo "  [warn] candidates.tsv was not generated"
fi

# Summary
echo "==================== summary ===================="
python3 - "$OUT" "$N_MERGED" "$N_SEQ" "$N_BSJ" "$CPAT_CUTOFF" "${N_PEP:-0}" "${N_PAIR:-0}" <<'PY'
import json, os, sys
out, n_merged, n_seq, n_bsj = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
cutoff, n_pep, n_pair = float(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7])
def n(p):
    if not os.path.exists(p): return 0
    with open(p) as f: return sum(1 for l in f if l.startswith(">"))
def rows(p):
    if not os.path.exists(p): return 0
    with open(p) as f: return sum(1 for l in f if l.strip() and not l.startswith("#")) - 1
cfg = os.path.join(out, "coding", "coding_ids.txt")
n_coding = 0
if os.path.exists(cfg):
    n_coding = sum(1 for l in open(cfg) if l.strip())
s = {
    "circRNA_merged": n_merged,
    "circRNA_with_seq": n_seq,
    "orf_total": n(os.path.join(out, "orf", "orf_nt.fasta")),
    "orf_cross_bsj": n_bsj,
    "coding_circrna": n_coding,
    "candidates_peptide": n_pep,
    "candidates_pairs": n_pair,
    "cpat_cutoff": cutoff,
    "note": "5 samples; numbers are not compared against the paper anchors (9,840 circRNA / 185 peptides)",
}
json.dump(s, open(os.path.join(out, "summary.json"), "w"), ensure_ascii=False, indent=2)
print(json.dumps(s, ensure_ascii=False, indent=2))
PY

echo "  outputs: $OUT"
ls "$OUT"
echo
echo "next steps (optional, needed for the paper's definition):"
echo "  ./scripts/stage2c_netmhcpan.sh        # HLA binding prediction, keep only EL_Rank < 2"
echo "  ./scripts/stage5_pmt.sh -c work/result/stage2/circRNA/binding/bound_candidates.tsv"