# Sheep Prolificacy (FecB) RNA-seq Analysis

Scripts and result tables for the FecB sheep prolificacy study.

## Raw data (public — re-download from NCBI SRA)
Raw FASTQ is NOT stored here (large, and already public).
Download from SRA using these BioProject accessions:

- DS1: PRJNA753660
- DS2: PRJNA672275
- DS3: PRJNA658731
- DS5: PRJNA1226111

Sample-to-run mapping is in `metadata_runinfo/`.

## Pipeline
1. Trim raw FASTQ (see scripts/)
2. Align with STAR; index via scripts/build_star_index.sh
3. Per-sample gene counts: 05_counts/per_sample_ReadsPerGene/
4. Differential expression: 06_DESeq2/ (deseq2_*.R)

## Folders
- scripts/        analysis scripts
- 02_qc/          QC reports
- 05_counts/      count matrices + per-sample ReadsPerGene tables
- 06_DESeq2/      DESeq2 DEG tables, GSEA, enrichment
- figures_for_review/   figures
- metadata_runinfo/     sample metadata
- FecB_DELIVERABLES_20260531/   packaged deliverables
