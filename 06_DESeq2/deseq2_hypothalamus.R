# DESeq2: BB vs WW hypothalamus (DS2, primary contrast)
# Umar sheep prolificacy project

library(DESeq2)
library(ggplot2)
library(pheatmap)
library(RColorBrewer)

# ── 1. Load data ──────────────────────────────────────────────────────────────
counts_file <- "/home/umar/sheep_prolificacy_project/05_counts/counts_all_final.txt"
meta_file   <- "/home/umar/sheep_prolificacy_project/metadata.csv"
outdir      <- "/home/umar/sheep_prolificacy_project/06_DESeq2"
dir.create(outdir, showWarnings = FALSE)

counts <- read.table(counts_file, header=TRUE, sep="\t", row.names=1, check.names=FALSE)
meta   <- read.csv(meta_file, stringsAsFactors=FALSE)
rownames(meta) <- meta$Run

# ── 2. Subset to DS2 hypothalamus (BB + WW only) ──────────────────────────────
ds2 <- meta[meta$Dataset == "DS2" & meta$Genotype %in% c("BB","WW"), ]
ds2$Genotype <- factor(ds2$Genotype, levels=c("WW","BB"))  # WW = reference
ds2$Phase    <- factor(ds2$Phase,    levels=c("Follicular","Luteal"))

mat <- counts[, ds2$Run]
cat("DS2 matrix:", nrow(mat), "genes x", ncol(mat), "samples\n")
cat("Genotype table:\n"); print(table(ds2$Genotype, ds2$Phase))

# ── 3. DESeq2 — design accounts for phase as covariate ───────────────────────
dds <- DESeqDataSetFromMatrix(
  countData = mat,
  colData   = ds2,
  design    = ~ Phase + Genotype
)

# Pre-filter: keep genes with ≥10 counts in at least 3 samples
keep <- rowSums(counts(dds) >= 10) >= 3
dds  <- dds[keep, ]
cat("After filtering:", nrow(dds), "genes retained\n")

dds <- DESeq(dds)

# ── 4. Results: BB vs WW ──────────────────────────────────────────────────────
res <- results(dds,
  contrast  = c("Genotype","BB","WW"),
  alpha     = 0.05,
  pAdjustMethod = "BH"
)
res <- lfcShrink(dds,
  contrast  = c("Genotype","BB","WW"),
  res       = res,
  type      = "ashr"
)

summary(res)

# Save full results
res_df <- as.data.frame(res)
res_df$gene_id <- rownames(res_df)
res_df <- res_df[order(res_df$padj, na.last=TRUE), ]
write.csv(res_df,
  file.path(outdir, "DS2_BB_vs_WW_all_genes.csv"),
  row.names=FALSE)

# DEG table (padj < 0.05, |LFC| > 1)
sig <- res_df[!is.na(res_df$padj) & res_df$padj < 0.05 & abs(res_df$log2FoldChange) > 1, ]
write.csv(sig,
  file.path(outdir, "DS2_BB_vs_WW_DEGs.csv"),
  row.names=FALSE)
cat("\nDEGs (padj<0.05, |LFC|>1):", nrow(sig), "\n")
cat("  Upregulated in BB:", sum(sig$log2FoldChange > 0), "\n")
cat("  Downregulated in BB:", sum(sig$log2FoldChange < 0), "\n")

# ── 5. PCA ────────────────────────────────────────────────────────────────────
vsd <- vst(dds, blind=FALSE)
pca_data <- plotPCA(vsd, intgroup=c("Genotype","Phase"), returnData=TRUE)
pct_var  <- round(100 * attr(pca_data, "percentVar"))

p_pca <- ggplot(pca_data, aes(PC1, PC2, color=Genotype, shape=Phase, label=name)) +
  geom_point(size=4) +
  geom_text(vjust=-0.8, size=3) +
  scale_color_manual(values=c("BB"="#E41A1C","WW"="#377EB8")) +
  xlab(paste0("PC1: ", pct_var[1], "% variance")) +
  ylab(paste0("PC2: ", pct_var[2], "% variance")) +
  ggtitle("PCA — DS2 Hypothalamus (BB vs WW)") +
  theme_bw(base_size=13)
ggsave(file.path(outdir, "PCA_DS2_hypothalamus.pdf"), p_pca, width=7, height=6)
ggsave(file.path(outdir, "PCA_DS2_hypothalamus.png"), p_pca, width=7, height=6, dpi=300)

# ── 6. Volcano plot ───────────────────────────────────────────────────────────
volcano_df <- res_df[!is.na(res_df$padj), ]
volcano_df$sig <- "NS"
volcano_df$sig[volcano_df$padj < 0.05 & volcano_df$log2FoldChange >  1] <- "Up in BB"
volcano_df$sig[volcano_df$padj < 0.05 & volcano_df$log2FoldChange < -1] <- "Down in BB"
volcano_df$neg_log10_padj <- -log10(volcano_df$padj + 1e-300)

# Label top 20 DEGs by padj
top20 <- head(volcano_df[volcano_df$sig != "NS", ], 20)

p_vol <- ggplot(volcano_df, aes(log2FoldChange, neg_log10_padj, color=sig)) +
  geom_point(alpha=0.5, size=1.2) +
  geom_text(data=top20, aes(label=gene_id), size=2.5, vjust=-0.5, check_overlap=TRUE) +
  scale_color_manual(values=c("NS"="grey70","Up in BB"="#E41A1C","Down in BB"="#377EB8")) +
  geom_vline(xintercept=c(-1,1), linetype="dashed", color="grey40") +
  geom_hline(yintercept=-log10(0.05), linetype="dashed", color="grey40") +
  xlab("log2 Fold Change (BB / WW)") +
  ylab("-log10 adjusted p-value") +
  ggtitle("BB vs WW Hypothalamus DEGs") +
  theme_bw(base_size=13)
ggsave(file.path(outdir, "Volcano_DS2_BB_vs_WW.pdf"), p_vol, width=8, height=7)
ggsave(file.path(outdir, "Volcano_DS2_BB_vs_WW.png"), p_vol, width=8, height=7, dpi=300)

# ── 7. Heatmap of top 50 DEGs ─────────────────────────────────────────────────
top50 <- head(sig$gene_id, 50)
if (length(top50) > 0) {
  mat_heat <- assay(vsd)[top50, ]
  mat_heat <- t(scale(t(mat_heat)))  # z-score per gene
  ann_col  <- data.frame(
    Genotype = ds2$Genotype,
    Phase    = ds2$Phase,
    row.names = ds2$Run
  )
  pheatmap(mat_heat,
    annotation_col  = ann_col,
    annotation_colors = list(
      Genotype = c(BB="#E41A1C", WW="#377EB8"),
      Phase    = c(Follicular="#FDB462", Luteal="#80B1D3")
    ),
    show_rownames   = TRUE,
    show_colnames   = TRUE,
    fontsize_row    = 7,
    cluster_cols    = TRUE,
    color           = colorRampPalette(rev(brewer.pal(9,"RdBu")))(100),
    filename        = file.path(outdir, "Heatmap_top50_DEGs.pdf"),
    width=10, height=12
  )
}

cat("\nDone. Output files in", outdir, "\n")
