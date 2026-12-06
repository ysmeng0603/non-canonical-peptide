#!/usr/bin/env bash
# stage2b_orf_noncoding: ORF prediction + coding-potential classification for the
# lncRNA / pseudogene branch
#
# Mirrors upstream 02_ORF_prediction/{lncRNA,pseudogenes}:
#   ORFfinder -in fa -s 0 -ml 30 -outfmt 1/0   (search both strands, minimum 30 aa)
#   CPAT  -g fa -d Human_logitModel.RData -x Human_Hexamer.tsv   (Coding_prob >=0.364 means coding)
#   CPC2  -i fa -o out                                            (coding/non-coding)
#
# Transcripts can be selected in three ways (all mirroring upstream's "significantly
# differentially expressed transcripts" definition):
#   --deg    <branch>   take significant genes from the stage1 DESeq2 results -> map to
#                       transcripts -> extract sequences
#                       branch name: lncRNA | pseudogene
#   --gtf    <branch>   take every transcript from the given GTF (e.g. the novel lncRNAs
#                       from stage1c, or the filtered subset GTF from stage1)
#   default             the transcripts of that gene_type in GENCODE v49 (the old
#                       "full annotation" fallback definition)
#
# A coding-potential filter also runs (upstream criterion: CPAT says coding AND CPC2 says
# coding, i.e. the intersection of the two).
#
# Output (work/result/stage2/<branch>/):
#   input.fasta       transcript sequences
#   orf/              ORFfinder output (nt and protein)
#   cpat/  cpc2/      coding-potential results
#   coding/           the coding ORF list after intersecting the two tools
#   summary.json
#
# Usage:
#   ./stage2b_orf_noncoding.sh                       # full-annotation fallback (both branches)
#   ./stage2b_orf_noncoding.sh --deg lncRNA          # significantly differential transcripts
#   ./stage2b_orf_noncoding.sh --gtf novel_lncRNA    # given branch/GTF
set -euo pipefail

DOCKER_DIR="$(cd "$(dirname "$0")/.." && pwd)"
WORK_DIR="${WORK_ROOT:-$DOCKER_DIR/work}"
REF_DIR="${REF_ROOT:-$DOCKER_DIR/refs}"
IMAGE="${IMAGE:-ncpeak/base:0.7}"
THREADS="${THREADS:-8}"
# Maximum number of transcripts taken per branch (for verification; 0 = all)
MAX_TX="${MAX_TX:-2000}"
# CPAT threshold from the paper
CPAT_CUTOFF="${CPAT_CUTOFF:-0.364}"

ARG1="${1:-all}"
ARG2="${2:-}"
case "$ARG1" in
  --deg|--gtf)
    BRANCHES="$ARG2"
    [ -n "$BRANCHES" ] || { echo "usage: $0 $ARG1 <branch>"; exit 1; }
    MODE="$ARG1" ;;
  all)
    BRANCHES="lncRNA pseudogene"; MODE="all" ;;
  lncRNA|pseudogene)
    # Backwards compatibility for the old call style: ./stage2b_orf_noncoding.sh lncRNA
    BRANCHES="$ARG1"; MODE="all" ;;
  *) echo "usage: $0 [--deg|--gtf] [lncRNA|pseudogene|all]"; exit 1 ;;
esac
# Each selection mode writes to its own directory so they never overwrite each other:
# stage2/<branch> or stage2/<branch>_deg / _gtf
export MODE

LOG_DIR="$WORK_DIR/build-logs"
OUT_BASE="$WORK_DIR/result/stage2"
mkdir -p "$LOG_DIR" "$OUT_BASE"

GTF_GZ="$REF_DIR/data/annotation/gencode.v49.primary_assembly.annotation.gtf.gz"
GENOME_GZ="$REF_DIR/data/genome/GRCh38.primary_assembly.genome.fa.gz"

run() {  # run <logname> <cmd>
  local log="$LOG_DIR/stage2b_$1.log"; shift
  echo "[$(date '+%H:%M:%S')] $*" | tee -a "$log"
  docker run --rm \
    -v "$REF_DIR:/refs:ro" \
    -v "$WORK_DIR:/work" \
    -v "$DOCKER_DIR/scripts:/work/scripts:ro" \
    "$IMAGE" bash -lc "$*" >> "$log" 2>&1
}

[ -s "$GTF_GZ" ]   || { echo "[ERR] missing GTF: $GTF_GZ"; exit 1; }
[ -s "$GENOME_GZ" ] || { echo "[ERR] missing genome: $GENOME_GZ"; exit 1; }

for B in $BRANCHES; do
  echo "==================== $B ($MODE) ===================="
  DIRNAME="$B"
  case "$MODE" in --deg) DIRNAME="${B}_deg" ;; --gtf) DIRNAME="${B}_gtf" ;; esac
  OUT="$OUT_BASE/$DIRNAME"
  mkdir -p "$OUT/orf" "$OUT/cpat" "$OUT/cpc2" "$OUT/coding"

  # gene_type regex: lncRNA for lncRNAs, *pseudogene* for pseudogenes
  case "$B" in
    lncRNA)     TYPE_RE="lncRNA";     GTF_SRC="$REF_DIR/data/annotation/gencode.v49.primary_assembly.annotation.gtf.gz" ;;
    pseudogene) TYPE_RE="[^\"]*pseudogene"; GTF_SRC="$REF_DIR/data/annotation/gencode.v49.primary_assembly.annotation.gtf.gz" ;;
    *)          TYPE_RE="lncRNA";     GTF_SRC="$REF_DIR/data/annotation/gencode.v49.primary_assembly.annotation.gtf.gz" ;;
  esac

  # --- 1. Extract sequences ------------------------------------------------
  # Deliberately not using gffread -w: the FASTA records it writes have inconsistent
  # line widths (newlines follow exon boundaries), which makes ORFfinder/CPAT complain
  # that "sequence lines in a FASTA record must have the same length".
  # Instead the bundled extract_transcripts.py splices the exons itself and wraps
  # everything at a uniform 60 columns.
  case "$MODE" in
    --deg)
      # Upstream definition: only significantly differential transcripts are taken.
      #   significant genes (DESeq2 padj<0.05 & |log2FC|>1) -> all their transcripts in
      #   the GTF -> sequences
      DE_DIR="$WORK_DIR/result/stage1/$B/deseq2"
      IDS="$DE_DIR/${B}_sig_genes.txt"
      if [ ! -s "$IDS" ]; then
        echo "  [warn] missing significant-gene list $IDS"
        echo "         run ./scripts/stage1b_lncrna.sh or ./scripts/stage1b_pseudogene.sh first"
        # Fallback: genes with padj<0.05 (|log2FC|>1 not required), so the pipeline can continue
        DE_TSV="$DE_DIR/${B}_DE.tsv"
        [ -s "$DE_TSV" ] || { echo "[ERR] $DE_TSV is missing too, cannot continue"; exit 1; }
        python3 - "$DE_TSV" "$OUT/deg_genes.txt" <<'PY2'
import sys, csv
src, dst = sys.argv[1], sys.argv[2]
rows = list(csv.DictReader(open(src), delimiter='\t'))
col = 'gene_id' if 'gene_id' in rows[0] else 'gene'
ids = [r[col] for r in rows if r.get('padj') not in ('', 'NA', None)
       and float(r['padj']) < 0.05]
open(dst, 'w').write('\n'.join(ids) + ('\n' if ids else ''))
print(f'fallback list: {len(ids)} genes with padj<0.05 -> {dst}')
PY2
        IDS="$OUT/deg_genes.txt"
        [ -s "$IDS" ] || { echo "[ERR] significant gene count is 0, --deg cannot extract sequences."; exit 1; }
        echo "  [warn] using the padj<0.05 fallback list (|log2FC|>1 not required)"
      fi
      echo "=== [1/4] Extracting significantly differential transcript sequences (list: $IDS) ==="
      # First map "significant gene -> transcript IDs" (via the gene_id attribute of
      # transcript lines in the GTF)
      run "${B}_seq" "set -euo pipefail
export PATH=/opt/conda/envs/py3/bin:\$PATH
cd /work/result/stage2/$DIRNAME
python3 - /work/scripts /refs/data/annotation/gencode.v49.primary_assembly.annotation.gtf.gz \
        /work/result/stage1/$B/deseq2/${B}_sig_genes.txt tx_ids.txt <<'PY3'
import sys, gzip, re
gtf, ids_file, out = sys.argv[2], sys.argv[3], sys.argv[4]
import os
if not os.path.exists(ids_file):
    ids_file = 'deg_genes.txt'
genes = {l.strip() for l in open(ids_file) if l.strip()}
# Stripping version numbers is more robust (in GENCODE both sides usually carry one)
genes_nover = {g.split('.')[0] for g in genes}
hits = []
op = gzip.open if gtf.endswith('.gz') else open
with op(gtf, 'rt') as fh:
    for line in fh:
        if '\ttranscript\t' not in line:
            continue
        m = re.search(r'gene_id \"([^\"]+)\"', line)
        t = re.search(r'transcript_id \"([^\"]+)\"', line)
        if not m or not t:
            continue
        gid = m.group(1)
        if gid in genes or gid.split('.')[0] in genes_nover:
            hits.append(t.group(1))
open(out, 'w').write('\n'.join(hits) + ('\n' if hits else ''))
print(f'significant genes: {len(genes)} -> transcripts: {len(hits)}')
PY3
python /work/scripts/extract_transcripts.py \
    /refs/data/genome/GRCh38.primary_assembly.genome.fa.gz \
    /refs/data/annotation/gencode.v49.primary_assembly.annotation.gtf.gz \
    --ids tx_ids.txt input.fasta $MAX_TX
echo -n 'transcripts: '; grep -c '^>' input.fasta"
      ;;
    --gtf)
      # Every transcript of the given GTF (novel lncRNAs / an already filtered subset GTF)
      SRC_GTF="$WORK_DIR/result/stage1/$B/step4_filter/novel_lncRNA.gtf"
      [ -s "$SRC_GTF" ] || SRC_GTF="$WORK_DIR/result/stage1/$B/$B.gtf"
      [ -s "$SRC_GTF" ] || { echo "[ERR] input GTF for the --gtf branch not found: $SRC_GTF"; exit 1; }
      echo "=== [1/4] Extracting transcript sequences from the GTF ($SRC_GTF, at most ${MAX_TX}) ==="
      run "${B}_seq" "set -euo pipefail
export PATH=/opt/conda/envs/py3/bin:\$PATH
cd /work/result/stage2/$DIRNAME
python /work/scripts/extract_transcripts.py \
    /refs/data/genome/GRCh38.primary_assembly.genome.fa.gz \
    /work/${SRC_GTF#$WORK_DIR/} \
    --all input.fasta $MAX_TX
echo -n 'transcripts: '; grep -c '^>' input.fasta"
      ;;
    *)
      echo "=== [1/4] Extracting $B transcript sequences (full GENCODE annotation, at most ${MAX_TX} each) ==="
      run "${B}_seq" "set -euo pipefail
export PATH=/opt/conda/envs/py3/bin:\$PATH
cd /work/result/stage2/$DIRNAME
python /work/scripts/extract_transcripts.py \
    /refs/data/genome/GRCh38.primary_assembly.genome.fa.gz \
    /refs/data/annotation/gencode.v49.primary_assembly.annotation.gtf.gz \
    '$TYPE_RE' input.fasta $MAX_TX
echo -n 'transcripts: '; grep -c '^>' input.fasta"
      ;;
  esac
  N_TX=$(grep -c '^>' "$OUT/input.fasta" 2>/dev/null || echo 0)
  echo "  sequence count: $N_TX"
  [ "$N_TX" -gt 0 ] || { echo "[ERR] no sequences were extracted, see $LOG_DIR/stage2b_${B}_seq.log"; exit 1; }

  # --- 2. ORFfinder --------------------------------------------------------
  echo "=== [2/4] ORFfinder (-s 0 -ml 30) ==="
  run "${B}_orf" "set -euo pipefail
export PATH=/opt/conda/envs/py3/bin:/opt/bio:\$PATH
cd /work/result/stage2/$DIRNAME
export PATH=/opt/bio:\$PATH
ORFfinder -in input.fasta -s 0 -ml 30 -out orf/orf_nt.fasta -outfmt 1 2>&1 | tail -3 || true
ORFfinder -in input.fasta -s 0 -ml 30 -out orf/orf_protein.fasta -outfmt 0 2>&1 | tail -3 || true
echo -n 'ORF(nt) sequences: '; grep -c '^>' orf/orf_nt.fasta 2>/dev/null || echo 0
echo -n 'ORF(protein) sequences: '; grep -c '^>' orf/orf_protein.fasta 2>/dev/null || echo 0"
  N_ORF=$(grep -c '^>' "$OUT/orf/orf_protein.fasta" 2>/dev/null || echo 0)
  echo "  ORF count: $N_ORF"

  # --- 3. CPAT -------------------------------------------------------------
  echo "=== [3/4] CPAT coding potential (threshold $CPAT_CUTOFF) ==="
  run "${B}_cpat" "set -euo pipefail
cd /work/result/stage2/$DIRNAME
cpat_run -g input.fasta \
  -d /opt/software/CPAT/Human_logitModel.RData \
  -x /opt/software/CPAT/Human_Hexamer.tsv \
  -o cpat/cpat_out 2>&1 | tail -3
echo -n 'CPAT result rows: '; grep -vc '^#' cpat/cpat_out.ORF_prob.best.tsv 2>/dev/null || echo 0"
  [ -s "$OUT/cpat/cpat_out.ORF_prob.best.tsv" ] || echo "  [warn] CPAT produced no results"

  # --- 4. CPC2 -------------------------------------------------------------
  echo "=== [4/4] CPC2 coding potential ==="
  run "${B}_cpc2" "set -euo pipefail
export PATH=/opt/conda/envs/py3/bin:\$PATH
cd /work/result/stage2/$DIRNAME
python /opt/software/CPC2-bin/CPC2.py -i input.fasta -o cpc2/cpc2_out 2>&1 | tail -3
echo -n 'CPC2 result rows: '; grep -vc '^#' cpc2/cpc2_out 2>/dev/null || echo 0"
[ -s "$OUT/cpc2/cpc2_out" ] || echo "  [warn] CPC2 produced no results"

  # --- 5. Coding filter (CPAT ∩ CPC2, upstream criterion) -------------------
  # Upstream: CPAT Coding_prob >= 0.364 counts as coding; a CPC2 label of "coding" counts
  #           as coding; only transcripts called coding by **both** go on to the ORF
  #           downstream stage.
  echo "=== [5/5] Coding filter (CPAT >= $CPAT_CUTOFF and CPC2 = coding) ==="
  run "${B}_coding" "set -euo pipefail
python3 /work/scripts/coding_filter.py /work/result/stage2/$DIRNAME $CPAT_CUTOFF
echo -n 'coding transcripts: '; wc -l < coding/coding_ids.txt 2>/dev/null || echo 0"
  [ -s "$OUT/coding/coding_ids.txt" ] || { echo "  [ERR] the coding filter produced nothing, see $LOG_DIR/stage2b_${B}_coding.log"; exit 1; }
done

# --- Summary ----------------------------------------------------------------
echo "==================== summary ===================="
python3 - "$OUT_BASE" "$BRANCHES" "$CPAT_CUTOFF" "$MODE" <<'PY'
import json, os, sys, glob
base, branches, cutoff, mode = sys.argv[1], sys.argv[2].split(), float(sys.argv[3]), sys.argv[4]
def nfasta(p):
    if not os.path.exists(p): return 0
    with open(p) as f: return sum(1 for l in f if l.startswith(">"))
def nrows(p):
    if not os.path.exists(p): return 0
    with open(p) as f:
        return sum(1 for l in f if l.strip() and not l.startswith("#")) - 1

out = {}
for b in branches:
    dn = {"--deg": b + "_deg", "--gtf": b + "_gtf"}.get(mode, b)
    d = os.path.join(base, dn)
    rec = {
        "mode": mode,
        "transcripts": nfasta(os.path.join(d, "input.fasta")),
        "orfs": nfasta(os.path.join(d, "orf", "orf_protein.fasta")),
        "cpat_rows": nrows(os.path.join(d, "cpat", "cpat_out.ORF_prob.best.tsv")),
        "cpc2_rows": nrows(os.path.join(d, "cpc2", "cpc2_out")),
    }
    # CPAT coding predictions: Coding_prob >= cutoff
    best = os.path.join(d, "cpat", "cpat_out.ORF_prob.best.tsv")
    if os.path.exists(best):
        n_coding = 0; tot = 0
        with open(best) as f:
            hdr = f.readline().rstrip("\n").split("\t")
            try:
                ci = hdr.index("Coding_prob")
            except ValueError:
                ci = -1
            for line in f:
                p = line.rstrip("\n").split("\t")
                if len(p) <= ci: continue
                tot += 1
                try:
                    if float(p[ci]) >= cutoff: n_coding += 1
                except ValueError:
                    pass
        rec["cpat_coding"] = n_coding
        rec["cpat_tested"] = tot
    # CPC2 coding count (the output file has no extension; coding/noncoding is in the
    # **last column** -- the header starts with #ID and has one column fewer than the
    # data rows, so names cannot be aligned directly and the last column is taken by
    # position)
    cpc = os.path.join(d, "cpc2", "cpc2_out")
    if os.path.exists(cpc):
        n = 0
        tot = 0
        with open(cpc) as f:
            for i, line in enumerate(f):
                if i == 0 or line.startswith("#") or not line.strip():
                    continue
                parts = line.rstrip("\n").split("\t")
                tot += 1
                if parts[-1].strip().lower() == "coding":
                    n += 1
        rec["cpc2_coding"] = n
        rec["cpc2_tested"] = tot
    cid = os.path.join(d, "coding", "coding_ids.txt")
    if os.path.exists(cid):
        rec["coding_intersect"] = sum(1 for l in open(cid) if l.strip())
        rec["coding_orfs"] = nfasta(os.path.join(d, "coding", "coding_orf_protein.fasta"))
    out[dn] = rec

# Each selection mode writes its own summary file so they do not overwrite each other
suffix = {"--deg": "_deg", "--gtf": "_gtf"}.get(mode, "")
p = os.path.join(base, "summary_nonCoding%s.json" % suffix)
json.dump(out, open(p, "w"), indent=2, ensure_ascii=False)
print("wrote", p)
print(json.dumps(out, indent=2, ensure_ascii=False))
PY

echo "=== stage2b done ==="
case "$MODE" in
  --deg) echo "  input: transcripts of the stage1 DESeq2 significant differential genes" ;;
  --gtf) echo "  input: every transcript of the GTF given to stage1" ;;
  *)     echo "  input: all annotated GENCODE v49 transcripts (fallback definition, not the paper's differential transcripts)" ;;
esac