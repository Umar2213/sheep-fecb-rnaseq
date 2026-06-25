library(DESeq2)
library(ggplot2)
library(pheatmap)
library(RColorBrewer)

outdir <- "/home/umar/sheep_prolificacy_project/06_DESeq2"
dir.create(outdir, showWarnings=FALSE)

counts <- read.table("/home/umar/sheep_prolificacy_project/05_counts/counts_all_final.txt",
                     header=TRUE, sep="\t", row.names=1, check.names=FALSE)
meta   <- read.csv("/home/umar/sheep_prolificacy_project/metadata.csv",
                   stringsAsFactors=FALSE)
rownames(meta) <- meta$Run

ds2 <- meta[meta$Dataset=="DS2" & meta$Genotype %in% c("BB","WW"), ]
ds2$Genotype <- factor(ds2$Genotype, levels=c("WW","BB"))
ds2$Phase    <- factor(ds2$Phase,    levels=c("Follicular","Luteal"))
mat <- counts[, ds2$Run]

dds  <- DESeqDataSetFromMatrix(countData=mat, colData=ds2, design=~Phase+Genotype)
keep <- rowSums(counts(dds) >= 10) >= 3
dds  <- dds[keep, ]
dds  <- DESeq(dds)

res <- results(dds, contrast=c("Genotype","BB","WW"), alpha=0.05, pAdjustMethod="BH")
res <- lfcShrink(dds, contrast=c("Genotype","BB","WW"), res=res, type="ashr")

res_df <- as.data.frame(res)
res_df$gene_id <- rownames(res_df)
res_df <- res_df[order(res_df$padj, na.last=TRUE), ]
write.csv(res_df, file.path(outdir,"DS2_BB_vs_WW_all_genes.csv"), row.names=FALSE)

# Use LFC > 0.5 threshold (appropriate for subtle hypothalamic regulation)
sig <- res_df[!is.na(res_df$padj) & res_df$padj < 0.05 & abs(res_df$log2FoldChange) > 0.5, ]
write.csv(sig, file.path(outdir,"DS2_BB_vs_WW_DEGs.csv"), row.names=FALSE)
cat("DEGs (padj<0.05, |LFC|>0.5):", nrow(sig), "\n")
cat("  Up in BB:",   sum(sig$log2FoldChange > 0), "\n")
cat("  Down in BB:", sum(sig$log2FoldChange < 0), "\n")

# ── PCA ───────────────────────────────────────────────────────────────────────
vsd <- vst(dds, blind=FALSE)
pca_data <- plotPCA(vsd, intgroup=c("Genotype","Phase"), returnData=TRUE)
pct_var  <- round(100 * attr(pca_data, "percentVar"))

p_pca <- ggplot(pca_data, aes(PC1, PC2, color=Genotype, shape=Phase, label=name)) +
  geom_point(size=4) +
  geom_text(vjust=-0.8, size=3) +
  scale_color_manual(values=c("BB"="#E41A1C","WW"="#377EB8")) +
  xlab(paste0("PC1: ", pct_var[1], "% variance")) +
  ylab(paste0("PC2: ", pct_var[2], "% variance")) +
  ggtitle("PCA - DS2 Hypothalamus (BB vs WW)") +
  theme_bw(base_size=13)
ggsave(file.path(outdir,"PCA_DS2_hypothalamus.pdf"), p_pca, width=7, height=6)
ggsave(file.path(outdir,"PCA_DS2_hypothalamus.png"), p_pca, width=7, height=6, dpi=300)

# ── Volcano ───────────────────────────────────────────────────────────────────
vdf <- res_df[!is.na(res_df$padj), ]
vdf$sig <- "NS"
vdf$sig[vdf$padj < 0.05 & vdf$log2FoldChange >  0.5] <- "Up in BB"
vdf$sig[vdf$padj < 0.05 & vdf$log2FoldChange < -0.5] <- "Down in BB"
vdf$neg_log10_padj <- -log10(vdf$padj + 1e-300)
top20 <- head(vdf[vdf$sig != "NS", ], 20)

p_vol <- ggplot(vdf, aes(log2FoldChange, neg_log10_padj, color=sig)) +
  geom_point(alpha=0.5, size=1.2) +
  geom_text(data=top20, aes(label=gene_id), size=2.5, vjust=-0.5, check_overlap=TRUE) +
  scale_color_manual(values=c("NS"="grey70","Up in BB"="#E41A1C","Down in BB"="#377EB8")) +
  geom_vline(xintercept=c(-0.5,0.5), linetype="dashed", color="grey40") +
  geom_hline(yintercept=-log10(0.05), linetype="dashed", color="grey40") +
  xlab("log2 Fold Change (BB / WW)") +
  ylab("-log10 adjusted p-value") +
  ggtitle("BB vs WW Hypothalamus DEGs") +
  theme_bw(base_size=13)
ggsave(file.path(outdir,"Volcano_DS2_BB_vs_WW.pdf"), p_vol, width=8, height=7)
ggsave(file.path(outdir,"Volcano_DS2_BB_vs_WW.png"), p_vol, width=8, height=7, dpi=300)

# ── Heatmap — only if enough DEGs ────────────────────────────────────────────
n_heat <- min(50, nrow(sig))
if (n_heat >= 3) {
  top_genes <- sig$gene_id[1:n_heat]
  mat_heat  <- assay(vsd)[top_genes, ]
  mat_heat  <- t(scale(t(mat_heat)))
  mat_heat[is.nan(mat_heat)] <- 0   # guard against zero-variance genes
  ann_col <- data.frame(Genotype=ds2$Genotype, Phase=ds2$Phase, row.names=ds2$Run)
  pheatmap(mat_heat,
    annotation_col=ann_col,
    annotation_colors=list(
      Genotype=c(BB="#E41A1C",WW="#377EB8"),
      Phase=c(Follicular="#FDB462",Luteal="#80B1D3")),
    show_rownames=TRUE, show_colnames=TRUE,
    fontsize_row=7, cluster_cols=TRUE,
    color=colorRampPalette(rev(brewer.pal(9,"RdBu")))(100),
    filename=file.path(outdir,"Heatmap_top_DEGs.pdf"),
    width=10, height=max(8, n_heat*0.25))
  cat("Heatmap saved with", n_heat, "genes\n")
} else {
  cat("Too few DEGs for heatmap (", n_heat, ") - skipping\n")
}

cat("\nDone.", outdir, "\n")
