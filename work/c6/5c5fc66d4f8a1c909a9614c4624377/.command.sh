#!/bin/bash -ue
# ==============================================================================
# Project     : rna-seq-realtime-pipeline
# File        : work/c6/5c5fc66d4f8a1c909a9614c4624377/.command.sh
# Author      : Md Tariqul Islam | Northeastern University
# Affiliation : SCIRED | Ada Forsyth Institute | University of Western Florida |
#               University of Arkansas for Medical Sciences
# ==============================================================================

# Create HISAT2 index if not exists
if [ ! -f "genome.fa.1.ht2" ]; then
    echo "Building HISAT2 index..."
    hisat2-build "genome.fa" "genome.fa"
fi

echo "Aligning sample2..."
hisat2 -x "genome.fa" -U "sample2.fastq.gz" --threads 2         | samtools view -@ 2 -Sb -         | samtools sort -@ 2 -o "sample2_aligned.bam" -

samtools index "sample2_aligned.bam"
echo "Alignment complete for sample2"
