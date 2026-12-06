#!/usr/bin/env bash
# stage1b_pseudogene: pseudogene branch (aligned with upstream 01_transcriptome_identification/pseudogenes)
#
# Upstream steps:
#   step1: select rows whose gene_type contains pseudogene from the GENCODE v49 GTF
#   step2: featureCounts counts each BAM (-p --countReadPairs -s 0 -t exon -g gene_id)
#   step3: DESeq2 differential analysis (upstream design matrix is ~ Group)
#
# Differences from upstream (must be noted in the report):
#   - upstream uses bash `cd ./pseudogenes` + relative paths; everything is parameterised here
#   - the GTF is gencode.v49 (same as upstream)
#   - DESeq2 design is ~ Group (matching the upstream code; the paper text claims an age covariate, but the code has none)
#
# Inputs: work/result/stage1/bam/<SRR>.bam (from stage1_transcriptome.sh)
#        work/sample_groups.tsv
# Outputs (work/result/stage1/pseudogene/):
#   gencode.v49.pseudogene.gtf
#   pseudogene_featureCounts.txt
#   deseq2/pseudogene_DE.tsv
#   summary.json
set -euo pipefail

DOCKER_DIR="$(cd "$(dirname "$0")/.." && pwd)"
DATA_DIR="${DATA_ROOT:-$DOCKER_DIR/data}"
WORK_DIR="${WORK_ROOT:-$DOCKER_DIR/work}"
REF_DIR="${REF_ROOT:-$DOCKER_DIR/refs}"
IMAGE="${IMAGE:-ncpeak/r:0.3}"
THREADS="${THREADS:-8}"

GTF_GZ="$REF_DIR/data/annotation/gencode.v49.primary_assembly.annotation.gtf.gz"
OUT="$WORK_DIR/result/stage1/pseudogene"
LOG_DIR="$WORK_DIR/build-logs"
GROUP_FILE="${GROUP_FILE:-$WORK_DIR/sample_groups.tsv}"
BAM_DIR="$WORK_DIR/result/stage1/bam"
mkdir -p "$OUT/deseq2" "$LOG_DIR"

run() {  # run <logname> <cmd>
  local log="$LOG_DIR/stage1b_$1.log"; shift
  echo "[$(date '+%H:%M:%S')] $*" | tee -a "$log"
  docker run --rm \
    -v "$REF_DIR:/refs:ro" \
    -v "$BAM_DIR:/bam:ro" \
    -v "$DATA_DIR/extra_data:$DATA_DIR/extra_data:ro" \
    -v "$WORK_DIR:/work" \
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

# --- 1. Select the pseudogene GTF -------------------------------------------
echo "=== [1/3] selecting pseudogenes from GENCODE v49 ==="
# Regex note: upstream writes `gene_type "[^"]*pseudogene"`, which was measured to match correctly
#   on v49 (`[^"]*` consumes prefixes such as processed_ / unprocessed_), giving 15,204 gene lines.
#   The MANIFEST record of "measured 0 matching lines" is **wrong**; corrected here.
run gtf "set -euo pipefail
zcat /refs/data/annotation/gencode.v49.primary_assembly.annotation.gtf.gz \\
  | awk -F'\t' '\$0 !~ /^#/ && \$9 ~ /gene_type \"[^\"]*pseudogene\"/' \\
  > /work/result/stage1/pseudogene/gencode.v49.pseudogene.gtf
echo -n 'gene lines: '; awk -F'\t' '\$3==\"gene\"' /work/result/stage1/pseudogene/gencode.v49.pseudogene.gtf | wc -l
echo -n 'total lines: '; wc -l < /work/result/stage1/pseudogene/gencode.v49.pseudogene.gtf"
N_GENE=$(awk -F'\t' '$3=="gene"' "$OUT/gencode.v49.pseudogene.gtf" 2>/dev/null | wc -l)
echo "  pseudogene genes: $N_GENE"
[ "$N_GENE" -gt 0 ] || { echo "[ERR] pseudogene GTF is empty"; exit 1; }

# --- 2. featureCounts -------------------------------------------------------
echo "=== [2/3] featureCounts (-p --countReadPairs -s 0 -t exon -g gene_id) ==="
run counts "set -euo pipefail
export PATH=/opt/conda/envs/py3/bin:\$PATH
cd /work/result/stage1/pseudogene
featureCounts -T $THREADS -p --countReadPairs -s 0 \\
  -a gencode.v49.pseudogene.gtf \\
  -o pseudogene_featureCounts.txt \\
  -t exon -g gene_id \\
  $BAMS
echo '--- summary ---'
head -2 pseudogene_featureCounts.txt.summary"
[ -s "$OUT/pseudogene_featureCounts.txt" ] || { echo "[ERR] featureCounts produced no output, see $LOG_DIR/stage1b_counts.log"; exit 1; }

# --- 3. DESeq2 --------------------------------------------------------------
echo "=== [3/3] DESeq2 differential analysis (~ Group) ==="
# Upstream uses ~ Group, but the eRA/estRA three-way split is impossible when there are only 2 sample groups.
# Here we compare pairwise among the **group names actually present** in the group file (usually only HC/RA).
run deseq2 "set -euo pipefail
export PATH=/opt/conda/envs/r41/bin:\$PATH
cd /work/result/stage1/pseudogene
Rscript - > deseq2/deseq2.log 2>&1 <<'RS'
suppressPackageStartupMessages({ library(DESeq2) })

fc <- read.delim('pseudogene_featureCounts.txt', comment.char='#', check.names=FALSE)
cnt <- fc[, 7:ncol(fc), drop=FALSE]
colnames(cnt) <- sub('.*(SRR[0-9]+).*', '\\\\1', colnames(cnt))
rownames(cnt) <- fc\$Geneid

grp <- read.delim('/work/sample_groups.tsv', header=FALSE, col.names=c('Sample','Group'))
grp <- grp[grp\$Sample %in% colnames(cnt), ]
# Keep the column order consistent with the group table
cnt <- cnt[, grp\$Sample, drop=FALSE]
grp\$Group <- factor(grp\$Group)
rownames(grp) <- grp\$Sample

cat('samples:', colnames(cnt), '\\\\n')
cat('groups:', as.character(grp\$Group), '\\\\n')

# Filter low expression
keep <- rowSums(cnt >= 10) >= 2
cnt <- cnt[keep, , drop=FALSE]
cat('genes after filtering:', nrow(cnt), '\\\\n')

dds <- DESeqDataSetFromMatrix(countData=cnt, colData=grp, design=~ Group)
dds <- DESeq(dds, quiet=TRUE)
g <- levels(grp\$Group)
cat('groups:', g, '\\\\n')
if (length(g) >= 2) {
  res <- results(dds, contrast=c('Group', g[length(g)], g[1]))
  out <- as.data.frame(res)
  out\$gene_id <- rownames(out)
  out <- out[order(out\$padj), ]
  write.table(out, 'deseq2/pseudogene_DE.tsv', sep='\t', quote=FALSE, row.names=FALSE)
  cat('differential result rows:', nrow(out), '\\\\n')
  # Paper criterion: Padj<0.05 and |log2FC|>1
  sig <- subset(out, padj < 0.05 & abs(log2FoldChange) > 1)
  cat('significant (Padj<0.05 & |log2FC|>1):', nrow(sig), '\\\\n')
  write.table(sig, 'deseq2/pseudogene_DE_sig.tsv', sep='\t', quote=FALSE, row.names=FALSE)
  # stage2b --deg reads these two lists (same naming convention as the lncRNA branch)
  writeLines(sig\$gene_id, 'deseq2/pseudogene_sig_genes.txt')
  src <- subset(out, padj < 0.05)
  writeLines(src\$gene_id, 'deseq2/pseudogene_de_genes.txt')
} else {
  cat('only one group, skipping differential analysis\\\\n')
}
RS
tail -8 deseq2/deseq2.log"
[ -s "$OUT/deseq2/pseudogene_DE.tsv" ] || { echo "[ERR] DESeq2 produced no output, see $OUT/deseq2/deseq2.log"; exit 1; }

# --- Summary ----------------------------------------------------------------
echo "=== summary ==="
python3 - "$OUT" <<'PY'
import json, os, sys
root = sys.argv[1]
def nrows(p):
    if not os.path.exists(p): return 0
    with open(p) as f: return max(sum(1 for _ in f) - 1, 0)

# The GTF has exon/transcript/gene rows, so the pseudogene "gene count" can only count feature=gene rows
def count_gene_lines(p):
    if not os.path.exists(p): return 0
    n = 0
    with open(p) as f:
        for line in f:
            parts = line.split("\t")
            if len(parts) > 2 and parts[2] == "gene":
                n += 1
    return n

out = {
    "pseudogene_genes": count_gene_lines(os.path.join(root, "gencode.v49.pseudogene.gtf")),
    "gtf_total_lines": nrows(os.path.join(root, "gencode.v49.pseudogene.gtf")),
    "counted_genes": nrows(os.path.join(root, "pseudogene_featureCounts.txt")),
    "de_tested": nrows(os.path.join(root, "deseq2", "pseudogene_DE.tsv")),
    "de_sig": nrows(os.path.join(root, "deseq2", "pseudogene_DE_sig.tsv")),
}
p = os.path.join(root, "summary.json")
json.dump(out, open(p, "w"), indent=2, ensure_ascii=False)
print(json.dumps(out, indent=2, ensure_ascii=False))
PY
echo "=== stage1b (pseudogene) done ==="
echo "  paper anchors: differential pseudogenes 1,815 / 1,997 / 48 (HC-eRA / HC-estRA / estRA-eRA)"
echo "  the sample grouping in this project differs, so the numbers are not directly comparable"