# lncRNA differential analysis (~ Group)
# Called by stage1b_lncrna.sh; kept in a separate file so that the $ in R code is not expanded by the shell.
# Input: lncRNA_featureCounts.txt and /work/sample_groups.tsv in the working directory
# Output: the various result tables under deseq2/

suppressPackageStartupMessages({ library(DESeq2) })

fc <- read.delim('lncRNA_featureCounts.txt', comment.char='#', check.names=FALSE)
cnt <- fc[, 7:ncol(fc), drop=FALSE]
colnames(cnt) <- sub('.*(SRR[0-9]+).*', '\\1', colnames(cnt))
rownames(cnt) <- fc$Geneid
cnt <- as.matrix(cnt)
mode(cnt) <- 'numeric'

grp <- read.delim('/work/sample_groups.tsv', header=FALSE, col.names=c('Sample','Group'))
grp <- grp[grp$Sample %in% colnames(cnt), ]
grp$Group <- factor(grp$Group)
cnt <- cnt[, grp$Sample, drop=FALSE]
rownames(grp) <- grp$Sample

keep <- rowSums(cnt >= 5) >= 2
cat('Genes before filtering:', nrow(cnt), ' after filtering:', sum(keep), '\n')
cat('Group distribution:\n'); print(table(grp$Group))

dds <- DESeqDataSetFromMatrix(cnt[keep, ], grp, ~ Group)
dds <- DESeq(dds, quiet=TRUE)
res <- results(dds)
res$gene <- rownames(res)

ord <- order(res$padj)
res <- res[ord, ]
write.table(res, 'deseq2/lncRNA_DE.tsv', sep='\t', quote=FALSE, row.names=FALSE)

sig <- sum(res$padj < 0.05, na.rm=TRUE)
cat('Number of genes with padj<0.05:', sig, '\n')
cat('Smallest padj:', min(res$padj, na.rm=TRUE), '\n')
write.table(data.frame(n_tested=sum(keep), n_sig=sig,
                       min_padj=min(res$padj, na.rm=TRUE)),
            'summary_stats.tsv', sep='\t', quote=FALSE, row.names=FALSE)

# --- Multiple contrasts (aligned with the upstream lncRNA_data_processing.R: H_eRA / H_RA / RA_eRA) ----
# Upstream names the three groups healthy / RA / eRA; the label H_eRA means "eRA relative to healthy".
# This project's group table may only have HC / RA, so contrasts are formed pairwise from the actual
# levels, reusing the upstream naming for the aliases:
#   level 1 -> H, level 2 -> RA, level 3 -> eRA
lv <- levels(grp$Group)
alias <- function(x) {
  i <- match(x, lv)
  ifelse(i == 1, 'H', ifelse(i == 2, 'RA', 'eRA'))
}
cat('Group levels:', paste(lv, collapse=','), ' -> ',
    paste(sapply(lv, alias), collapse=','), '\n')

cmp_all <- list()
if (length(lv) >= 2) {
  for (cm in combn(lv, 2, simplify=FALSE)) {
    a <- cm[1]; b <- cm[2]                    # b is the numerator
    gname <- paste0(alias(b), '_', alias(a))  # upstream-style label, e.g. RA_H / eRA_H
    r <- results(dds, contrast=c('Group', b, a))
    df <- data.frame(gene=rownames(r), group=gname,
                     log2FoldChange=r$log2FoldChange,
                     lfcSE=r$lfcSE, padj=r$padj, stringsAsFactors=FALSE)
    # Upstream criterion: padj<0.05 and |log2FC|>1
    df$significance <- ifelse(is.na(df$padj) | is.na(df$log2FoldChange), 'Stable',
        ifelse(df$padj < 0.05 & abs(df$log2FoldChange) > 1,
               ifelse(df$log2FoldChange > 0, 'Up', 'Down'), 'Stable'))
    df <- df[order(df$padj), ]
    write.table(df, sprintf('deseq2/lncRNA_DE_%s.tsv', gname),
                sep='\t', quote=FALSE, row.names=FALSE)
    cat(sprintf('Contrast %s: Up=%d Down=%d (padj<0.05 & |lfc|>1)\n', gname,
                sum(df$significance=='Up'), sum(df$significance=='Down')))
    cmp_all[[gname]] <- df
  }
}

if (length(cmp_all)) {
  all <- do.call(rbind, lapply(names(cmp_all), function(n) {
    d <- cmp_all[[n]]; d$group <- n; d[, c('group','gene','log2FoldChange','padj','significance')]
  }))
  write.table(all, 'deseq2/lncRNA_DE_all_contrasts.tsv', sep='\t',
              quote=FALSE, row.names=FALSE)
  sig_genes <- sort(unique(all$gene[all$significance != 'Stable']))
  writeLines(sig_genes, 'deseq2/lncRNA_sig_genes.txt')
  cat('Number of non-redundant genes significant in any contrast:', length(sig_genes), '\n')
} else {
  cat('Only one group, skipping contrasts\n')
}
# Genes passing the expression filter (stage2 fallback pool when there are no significant genes)
writeLines(rownames(cnt)[rowSums(cnt >= 5) >= 2], 'deseq2/lncRNA_tested_genes.txt')
cat('Number of genes passing the expression filter:', sum(rowSums(cnt >= 5) >= 2), '\n')