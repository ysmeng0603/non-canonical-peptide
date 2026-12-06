#!/usr/bin/env bash
# stage1b_lncrna: lncRNA branch (aligned with upstream 01_transcriptome_identification/lncRNA)
#
# Upstream steps:
#   step1: select genes with gene_type == lncRNA from the GENCODE v49 GTF
#   step2: featureCounts counts each BAM (-p --countReadPairs -s 0 -t exon -g gene_id)
#   step3: DESeq2 differential analysis (upstream design matrix is ~ Group)
#
# Differences from upstream (must be noted in the report):
#   - upstream uses `cd ./lncRNA` + relative paths; everything is parameterised here
#   - DESeq2 design is ~ Group (matching the upstream code; the paper text claims an age covariate, but the code has none)
#   - upstream also has StringTie assembly + gffcompare to discover **novel** lncRNAs;
#     this script only quantifies and runs differential analysis on "known lncRNAs" (see the TODO at the end)
#
# Inputs: work/result/stage1/bam/<SRR>.bam (from stage1_transcriptome.sh)
#       work/sample_groups.tsv
#       refs/annotation/gencode.v49.primary_assembly.annotation.gtf.gz
# Outputs (work/result/stage1/lncRNA/):
#   gencode.v49.lncRNA.gtf
#   lncRNA_featureCounts.txt
#   deseq2/lncRNA_DE.tsv
#   summary.json
set -euo pipefail

DOCKER_DIR="$(cd "$(dirname "$0")/.." && pwd)"
DATA_DIR="${DATA_ROOT:-$DOCKER_DIR/data}"
WORK_DIR="${WORK_ROOT:-$DOCKER_DIR/work}"
REF_DIR="${REF_ROOT:-$DOCKER_DIR/refs}"
IMAGE="${IMAGE:-ncpeak/r:0.3}"
THREADS="${THREADS:-8}"

GTF_GZ="$REF_DIR/data/annotation/gencode.v49.primary_assembly.annotation.gtf.gz"
OUT="$WORK_DIR/result/stage1/lncRNA"
LOG_DIR="$WORK_DIR/build-logs"
GROUP_FILE="${GROUP_FILE:-$WORK_DIR/sample_groups.tsv}"
BAM_DIR="$WORK_DIR/result/stage1/bam"
mkdir -p "$OUT/deseq2" "$LOG_DIR"

run() {  # run <logname> <cmd>
  local log="$LOG_DIR/stage1b_lncrna_$1.log"; shift
  echo "[$(date '+%H:%M:%S')] $*" | tee -a "$log"
  docker run --rm \
    -v "$REF_DIR:/refs:ro" \
    -v "$BAM_DIR:/bam:ro" \
    -v "$DATA_DIR/extra_data:$DATA_DIR/extra_data:ro" \
    -v "$WORK_DIR:/work" \
    -v "$DOCKER_DIR/scripts:/work/scripts:ro" \
    -v "$GROUP_FILE:/work/sample_groups.tsv:ro" \
    "$IMAGE" bash -lc "$*" >> "$log" 2>&1
}

# --- Prerequisites ----------------------------------------------------------
[ -s "$GTF_GZ" ] || { echo "[ERR] missing GENCODE v49 GTF: $GTF_GZ"; exit 1; }
[ -s "$GROUP_FILE" ] || { echo "[ERR] missing group file: $GROUP_FILE"; exit 1; }
N_BAM=$(ls "$BAM_DIR"/*.bam 2>/dev/null | wc -l)
[ "$N_BAM" -gt 0 ] || { echo "[ERR] no BAM under $BAM_DIR; run stage1_transcriptome.sh first"; exit 1; }

# Take only samples listed in the group file, and confirm the BAM exists
BAMS=""
while IFS=$'\t' read -r srr grp; do
  [ -n "${srr:-}" ] || continue
  case "$srr" in \#*) continue ;; esac
  if [ -s "$BAM_DIR/$srr.bam" ]; then BAMS="$BAMS /bam/$srr.bam"; else
    echo "  [warn] missing $srr.bam, skipping"
  fi
done < "$GROUP_FILE"
[ -n "$BAMS" ] || { echo "[ERR] none of the samples in the group file have a matching BAM"; exit 1; }

# --- 1. Select the lncRNA GTF -----------------------------------------------
echo "=== [1/3] selecting lncRNAs from GENCODE v49 ==="
# The criterion is gene_type, **not the gene name**: in v49 there are 35,034 entries with
# gene_type="lncRNA", of which 2,355 have "pseudogene" in the name, but GENCODE's
# authoritative classification is gene_type, so cutting on gene_type alone is enough.
# Do not add an extra grep -v pseudogene (it would wrongly drop those 2,355 entries).
run gtf "set -euo pipefail
zcat /refs/data/annotation/gencode.v49.primary_assembly.annotation.gtf.gz \\
  | awk -F'\t' '\$0 !~ /^#/ && \$9 ~ /gene_type \"lncRNA\"/' \\
  > /work/result/stage1/lncRNA/gencode.v49.lncRNA.gtf
echo -n 'gene lines: '; awk -F'\t' '\$3==\"gene\"' /work/result/stage1/lncRNA/gencode.v49.lncRNA.gtf | wc -l
echo -n 'total lines: '; wc -l < /work/result/stage1/lncRNA/gencode.v49.lncRNA.gtf"
N_GENE=$(awk -F'\t' '$3=="gene"' "$OUT/gencode.v49.lncRNA.gtf" 2>/dev/null | wc -l)
echo "  lncRNA genes: $N_GENE"
[ "$N_GENE" -gt 0 ] || { echo "[ERR] lncRNA GTF is empty"; exit 1; }

# --- 2. featureCounts -------------------------------------------------------
# SKIP_COUNTS=1: reuse the existing lncRNA_featureCounts.txt and only rerun DESeq2.
#   Typical use: counts were already computed per sample by runs_tools/count_lncrna_10.py and merged
#   (large samples need samtools sort -n first, otherwise featureCounts mate lookups become random access and time out).
if [ "${SKIP_COUNTS:-0}" = "1" ]; then
  echo "=== [2/3] featureCounts skipped (SKIP_COUNTS=1), reusing $OUT/lncRNA_featureCounts.txt ==="
else
echo "=== [2/3] featureCounts (-p --countReadPairs -s 0 -t exon -g gene_id) ==="
run counts "set -euo pipefail
export PATH=/opt/conda/envs/py3/bin:\$PATH
cd /work/result/stage1/lncRNA
featureCounts -T $THREADS -p --countReadPairs -s 0 \\
  -a gencode.v49.lncRNA.gtf \\
  -o lncRNA_featureCounts.txt \\
  -t exon -g gene_id \\
  $BAMS
echo '--- summary ---'
head -2 lncRNA_featureCounts.txt.summary"
fi
[ -s "$OUT/lncRNA_featureCounts.txt" ] || { echo "[ERR] featureCounts produced no output, see $LOG_DIR/stage1b_lncrna_counts.log"; exit 1; }

# --- 3. DESeq2 --------------------------------------------------------------
echo "=== [3/3] DESeq2 differential analysis (~ Group, multiple contrasts + significant gene list) ==="
# Criterion from upstream lncRNA_data_processing.R: padj<0.05 and |log2FC|>1,
# all pairwise contrasts among the three groups (naming follows upstream: H_eRA / H_RA / RA_eRA),
# then the significant genes are mapped back to transcripts for stage2 sequence extraction.
# Here the labels/lists for all three contrasts are produced together.
run deseq2 "set -euo pipefail
export PATH=/opt/conda/envs/r41/bin:\$PATH
cd /work/result/stage1/lncRNA
Rscript /work/scripts/lncrna_deseq2.R > deseq2/deseq2.log 2>&1
echo '--- multiple contrast results (significant counts per contrast) ---'
python3 - <<'PYX'
import csv, glob, os
for f in sorted(glob.glob('deseq2/lncRNA_DE_*.tsv')):
    b = os.path.basename(f)
    if b in ('lncRNA_DE.tsv', 'lncRNA_DE_all_contrasts.tsv'):
        continue
    rows = list(csv.DictReader(open(f), delimiter='\t'))
    up = sum(1 for r in rows if r.get('significance') == 'Up')
    dn = sum(1 for r in rows if r.get('significance') == 'Down')
    print(f'  {b}: Up={up} Down={dn}')
PYX"
[ -s "$OUT/deseq2/lncRNA_DE.tsv" ] || { echo "[ERR] DESeq2 produced no output, see $LOG_DIR/stage1b_lncrna_deseq2.log"; exit 1; }


# --- 4. Transcript-level counts (optional, aligned with upstream step_7 featureCounts -t transcript)----
# Upstream counts by **transcript** (-t transcript -g transcript_id -p -B -C) to determine which
# specific transcripts under a significant gene are actually expressed in the samples
# ("transcript-level expressibility" in lncRNA_data_processing.R). Rerun it here to get a table on the same footing.
# Note: GENCODE transcript rows span the whole transcript (including introns); -B/-C require a read
# to match a transcript exactly and not belong to another transcript, so counts are lower than
# exon-level, which is expected.
if [ "${SKIP_TX_COUNTS:-0}" != "1" ]; then
  echo "=== [4/4] transcript-level featureCounts (-t transcript -g transcript_id -p -B -C) ==="
  run txcounts "set -euo pipefail
export PATH=/opt/conda/envs/py3/bin:\$PATH
cd /work/result/stage1/lncRNA
featureCounts -T $THREADS -p -B -C \\
  -a gencode.v49.lncRNA.gtf \\
  -o lncRNA_tx_featureCounts.txt \\
  -t transcript -g transcript_id \\
  $BAMS
echo '--- summary ---'
head -2 lncRNA_tx_featureCounts.txt.summary"
  [ -s "$OUT/lncRNA_tx_featureCounts.txt" ] || echo "  [warn] transcript-level counts failed, see $LOG_DIR/stage1b_lncrna_txcounts.log"

  # Transcript-level expressibility: for each significant gene, take its transcripts and mark those expressed in the "significant-direction" samples
  echo "  --- transcript-level expressibility ---"
  run txexpr "set -euo pipefail
export PATH=/opt/conda/envs/r41/bin:\$PATH
cd /work/result/stage1/lncRNA
Rscript - > deseq2/tx_expr.log 2>&1 <<'RS'
fc <- read.delim('lncRNA_tx_featureCounts.txt', comment.char='#', check.names=FALSE)
cnt <- fc[, 7:ncol(fc), drop=FALSE]
# Take the SRR id from the column name. Do not use sub's '\1' backreference -- that run of backslashes
# is eaten one level by the double quotes of run "...", leaving a literal in R, which makes the match fail.
colnames(cnt) <- vapply(strsplit(colnames(cnt), '/', fixed=TRUE),
                        function(z) z[length(z)], '',
                        USE.NAMES=FALSE)
colnames(cnt) <- vapply(strsplit(colnames(cnt), '.', fixed=TRUE),
                        function(z) z[1], '',
                        USE.NAMES=FALSE)
rownames(cnt) <- fc\$Geneid
cnt <- as.matrix(cnt); mode(cnt) <- 'numeric'

grp <- read.delim('/work/sample_groups.tsv', header=FALSE, col.names=c('Sample','Group'))
grp <- grp[grp\$Sample %in% colnames(cnt), ]
cnt <- cnt[, grp\$Sample, drop=FALSE]

sig_genes <- readLines('deseq2/lncRNA_sig_genes.txt')

# The transcript -> gene mapping can only come from the GTF: there is no derivable prefix
# relationship between ENST and ENSG, and an early version stripped the version and matched by
# prefix, which produced 0 matches (already fixed).
gtf <- read.delim('gencode.v49.lncRNA.gtf', header=FALSE, comment.char='#', quote='')
tx <- gtf[gtf\$V3 == 'transcript', ]
# Build the double-quote literal with intToUtf8(34) so it is not parsed early inside shell double quotes
Q <- intToUtf8(34)
# Extract the value from key "value". Split on quotes and take the segment right after the key;
# do not use sub's '\1' backreference -- backslashes are eaten one level by the double quotes of run "...".
gattr <- function(x, key) {
  pref <- paste0(key, ' ', Q)
  vapply(seq_along(x), function(i) {
    s <- x[i]
    p <- regexpr(pref, s, fixed=TRUE)
    if (p < 0) return(NA_character_)
    rest <- substr(s, p + nchar(pref), nchar(s))
    end <- regexpr(Q, rest, fixed=TRUE)
    if (end < 0) return(NA_character_)
    substr(rest, 1L, end - 1L)
  }, '', USE.NAMES=FALSE)
}
map <- data.frame(transcript_id=gattr(tx\$V9, 'transcript_id'),
                  gene_id=gattr(tx\$V9, 'gene_id'),
                  stringsAsFactors=FALSE)

sel <- map[map\$gene_id %in% sig_genes, ]
ex <- data.frame(transcript_id=sel\$transcript_id,
                 gene_id=sel\$gene_id,
                 expressed_in=as.integer(rowSums(cnt[sel\$transcript_id, , drop=FALSE] > 0)),
                 total_counts=as.integer(rowSums(cnt[sel\$transcript_id, , drop=FALSE])),
                 stringsAsFactors=FALSE)
write.table(ex, 'deseq2/lncRNA_sig_tx_expression.tsv', sep='\t', quote=FALSE, row.names=FALSE)
cat('transcripts in GTF:', nrow(map), '\n')
cat('significant genes:', length(sig_genes), '\n')
cat('transcripts of significant genes:', nrow(ex), '\n')
cat('transcripts with reads in at least 1 sample:', sum(ex\$expressed_in > 0), '\n')
cat('samples:', ncol(cnt), '\n')
RS
tail -3 deseq2/tx_expr.log"
  echo "  result: $OUT/deseq2/lncRNA_sig_tx_expression.tsv"
fi

echo "=== stage1b (lncRNA) done ==="
echo "  result: $OUT/deseq2/lncRNA_DE.tsv"
echo
echo "TODO (present upstream, not done by this script):"
echo "  - StringTie assembly + gffcompare to discover novel lncRNAs (novel lncRNA)"
echo "  - separation from the pseudogene branch: lncRNAs keep only gene_type=lncRNA, excluding pseudogenes"