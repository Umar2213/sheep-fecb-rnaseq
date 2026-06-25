#!/bin/bash
export PATH=/home/lidanni/anaconda3/bin:$PATH

REFDIR=~/sheep_prolificacy_project/reference
FASTA=$REFDIR/GCF_016772045.2_ARS-UI_Ramb_v3.0_genomic.fna
GTF=$REFDIR/GCF_016772045.2_ARS-UI_Ramb_v3.0_genomic.gtf
OUTDIR=$REFDIR/STAR_index

mkdir -p $OUTDIR

echo "$(date) Starting STAR genome index build..."

STAR \
  --runMode genomeGenerate \
  --genomeDir $OUTDIR \
  --genomeFastaFiles $FASTA \
  --sjdbGTFfile $GTF \
  --runThreadN 32 \
  --genomeSAindexNbases 14 \
  2>&1 | tee ~/sheep_prolificacy_project/logs/star_index.log

echo "$(date) STAR index build complete"
ls -lh $OUTDIR
