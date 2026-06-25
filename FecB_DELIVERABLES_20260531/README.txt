FecB (BMPR1B Booroola) ovine reproductive-axis RNA-seq - results package
Generated: 20260531   Genome: Ovis aries ARS-UI_Ramb_v3.0 (GCF_016772045.2)

DATASETS (public SRA, 45 samples)
  DS2 Hypothalamus  BB(6) vs WW(6), x estrous phase   - reverse-stranded (-s 2)
  DS3 Oviduct       BB(6) vs WW(6), x estrous phase   - reverse-stranded (-s 2)
  DS5 Ovary         BB(4)/WB(4)/WW(4)                  - reverse-stranded (-s 2)
  DS1 Granulosa     developmental series, genotype UNKNOWN - unstranded (-s 0)

PIPELINE: fastp (trim) -> STAR (align, ARS-UI_Ramb_v3.0) -> featureCounts
  (per-dataset strandedness) -> DESeq2 -> fgsea (MSigDB H, C2:CP, C5:GO:BP).

KEY FINDINGS (honest summary)
  * PRIMARY, defensible: Ovary BB-vs-WB (within Pishan Red, the clean genotype
    contrast) shows coordinated UP-regulation of steroidogenesis/steroid
    metabolism and DOWN-regulation of BMP/SMAD signaling and the
    inhibin/activin/follistatin axis - genome-wide FDR significant.
  * Hypothalamus & oviduct: only modest/diffuse genotype effects (47 and 6 DEGs);
    no cross-tissue gene overlap (FecB effect is tissue-specific).
  * BMPR1B transcript itself is NOT differentially expressed (expected: FecB is a
    coding point mutation altering receptor function, not expression).

IMPORTANT CAVEATS (for interpretation / reviewers)
  * DS5 "BB vs WW" is CONFOUNDED by breed (BB/WB=Pishan Red, WW=Hu); ~1400 "DEGs"
    there are breed presence/absence differences, NOT FecB. Only BB-vs-WB is a
    clean genotype contrast and is what we report.
  * Dominant genome-wide GSEA signals are generic (translation/OXPHOS in ovary;
    ECM/MYC/cell-cycle in hypothalamus, 1359 sig pathways) and may be partly
    technical (RNA quality / cell composition / batch); small n (4-6).
    Treated as limitation, not headline. RIN/quality check recommended.
  * DS1 granulosa genotype unknown - developmental context only, not a FecB contrast.

FOLDERS
  01_metadata        sample-to-dataset/tissue/genotype table
  02_count_matrices  featureCounts outputs + merged 45-sample matrix (gene symbols)
  03_DEG_tables      DESeq2 results per tissue/contrast (all genes + significant)
  04_GSEA            fgsea results (full genome-wide + curated reproductive sets)
  05_figures         PCA, volcano, reproductive-axis heatmap, GSEA NES (PDF)
  06_scripts         analysis + pipeline scripts
  07_QC_logs         featureCounts, strandedness, DESeq2 logs
  software_versions.txt   tool + package versions
