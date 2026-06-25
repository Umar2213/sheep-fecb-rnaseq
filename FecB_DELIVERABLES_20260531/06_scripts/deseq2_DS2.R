suppressPackageStartupMessages({
  need <- c("DESeq2","ggplot2","pheatmap","RColorBrewer")
  miss <- need[!sapply(need, requireNamespace, quietly=TRUE)]
  if(length(miss)) stop("Missing R packages: ", paste(miss, collapse=", "),
    "\nInstall in your env with:\n  micromamba install -n sheep_omics -c bioconda -c conda-forge ",
    "bioconductor-deseq2 r-ggplot2 r-pheatmap r-rcolorbrewer bioconductor-apeglm")
  library(DESeq2); library(ggplot2); library(pheatmap); library(RColorBrewer)
})

PROJECT <- path.expand("~/sheep_prolificacy_project")
OUT <- file.path(PROJECT,"06_DESeq2"); dir.create(OUT, showWarnings=FALSE, recursive=TRUE)
FIG <- file.path(OUT,"figures"); dir.create(FIG, showWarnings=FALSE)

## 1. Load + merge both featureCounts matrices
read_fc <- function(f){
  m <- read.delim(f, comment.char="#", check.names=FALSE)
  rn <- m$Geneid
  cnt <- as.matrix(m[, 7:ncol(m)]); rownames(cnt) <- rn
  colnames(cnt) <- sub(".*/04_alignment/([^/]+)/.*","\\1", colnames(cnt))
  cnt
}
rev <- read_fc(file.path(PROJECT,"05_counts/counts_reverse.txt"))
uns <- read_fc(file.path(PROJECT,"05_counts/counts_unstranded.txt"))
stopifnot(identical(rownames(rev), rownames(uns)))
counts_all <- cbind(rev, uns)
cat("Full matrix:", nrow(counts_all), "genes x", ncol(counts_all), "samples\n")

## 2. Metadata, map SRR -> SampleID
meta <- read.csv(file.path(PROJECT,"metadata.csv"), stringsAsFactors=FALSE)
meta <- meta[meta$Run %in% colnames(counts_all), ]
counts_all <- counts_all[, meta$Run]
colnames(counts_all) <- meta$SampleID
write.csv(counts_all, file.path(OUT,"counts_matrix_all45_symbols.csv"))

## 3. Subset DS2 hypothalamus
cd <- meta[meta$Dataset=="DS2", ]
cts <- counts_all[, cd$SampleID]
cd$Genotype <- factor(cd$Genotype, levels=c("WW","BB"))   # WW = reference
cd$Phase    <- factor(cd$Phase)
rownames(cd) <- cd$SampleID
stopifnot(all(colnames(cts)==rownames(cd)))
cat("\nDS2 design table:\n"); print(table(cd$Genotype, cd$Phase))

## 4. DESeq2
dds <- DESeqDataSetFromMatrix(round(cts), cd, design = ~ Phase + Genotype)
keep <- rowSums(counts(dds) >= 10) >= 3
dds <- dds[keep, ]
cat("\nGenes after filter (>=10 in >=3 samples):", nrow(dds), "\n")
dds <- DESeq(dds)

## 5. QC
vsd <- vst(dds, blind=TRUE)
pcaData <- plotPCA(vsd, intgroup=c("Genotype","Phase"), returnData=TRUE)
pv <- round(100*attr(pcaData,"percentVar"))
ggsave(file.path(FIG,"DS2_PCA.pdf"),
  ggplot(pcaData, aes(PC1,PC2,color=Genotype,shape=Phase))+geom_point(size=4)+
    theme_bw(base_size=13)+xlab(paste0("PC1: ",pv[1],"%"))+ylab(paste0("PC2: ",pv[2],"%"))+
    ggtitle("DS2 Hypothalamus — PCA (VST)"), width=6, height=5)
mat <- as.matrix(dist(t(assay(vsd))))
ann <- data.frame(Genotype=cd$Genotype, Phase=cd$Phase, row.names=cd$SampleID)
pdf(file.path(FIG,"DS2_sampleDist.pdf"), width=7, height=6)
pheatmap(mat, annotation_row=ann,
  col=colorRampPalette(rev(brewer.pal(9,"Blues")))(255),
  main="DS2 Hypothalamus — Sample distances"); dev.off()
pdf(file.path(FIG,"DS2_dispersion.pdf")); plotDispEsts(dds); dev.off()

## 6. Results: BB vs WW
res <- results(dds, contrast=c("Genotype","BB","WW"), alpha=0.05)
resLFC <- tryCatch(lfcShrink(dds, coef="Genotype_BB_vs_WW", type="apeglm"),
  error=function(e){ message("apeglm unavailable -> normal shrinkage");
    lfcShrink(dds, contrast=c("Genotype","BB","WW"), type="normal") })
resOrd <- resLFC[order(resLFC$padj), ]
write.csv(as.data.frame(resOrd), file.path(OUT,"DS2_BBvsWW_all.csv"))
sig <- subset(as.data.frame(resOrd), padj<0.05 & abs(log2FoldChange)>1)
write.csv(sig, file.path(OUT,"DS2_BBvsWW_sig_padj05_lfc1.csv"))
write.csv(counts(dds, normalized=TRUE), file.path(OUT,"DS2_normalized_counts.csv"))
write.csv(assay(vsd), file.path(OUT,"DS2_vst.csv"))
cat("\n==== RESULT ====\n")
cat("DEGs padj<0.05 & |LFC|>1:", nrow(sig),
    " | up in BB:", sum(sig$log2FoldChange>0),
    " down in BB:", sum(sig$log2FoldChange<0), "\n")

## 7. Volcano + MA
df <- as.data.frame(resLFC); df$sig <- "NS"
df$sig[which(df$padj<0.05 & df$log2FoldChange> 1)] <- "Up in BB"
df$sig[which(df$padj<0.05 & df$log2FoldChange< -1)] <- "Down in BB"
ggsave(file.path(FIG,"DS2_volcano.pdf"),
  ggplot(df, aes(log2FoldChange, -log10(padj), color=sig))+geom_point(alpha=.6,size=1.3)+
    scale_color_manual(values=c("Up in BB"="#d73027","Down in BB"="#4575b4","NS"="grey80"))+
    geom_vline(xintercept=c(-1,1),linetype="dashed",color="grey50")+
    geom_hline(yintercept=-log10(0.05),linetype="dashed",color="grey50")+
    theme_bw(base_size=13)+labs(color="",title="DS2 Hypothalamus — BB vs WW"),
  width=7, height=5.5)
pdf(file.path(FIG,"DS2_MA.pdf")); plotMA(resLFC, ylim=c(-5,5)); dev.off()

## 8. FecB-pathway gene spot-check
cat("\n--- BMP/TGF-beta & HPG-axis genes ---\n")
for(g in c("BMPR1B","BMP15","GDF9","INHBA","INHBB","FSHR","LHCGR","SMAD1","SMAD5","FST")){
  hit <- rownames(resLFC)[rownames(resLFC)==g]
  if(length(hit)) print(round(as.data.frame(resLFC[hit,c("baseMean","log2FoldChange","padj")]),3))
}
cat("\nDONE. Tables + figures in", OUT, "\n")
