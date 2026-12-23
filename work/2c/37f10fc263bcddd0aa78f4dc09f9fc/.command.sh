#!/bin/bash -ue
# ==============================================================================
# Project     : rna-seq-realtime-pipeline
# File        : work/2c/37f10fc263bcddd0aa78f4dc09f9fc/.command.sh
# Author      : Md Tariqul Islam | Northeastern University
# Affiliation : SCIRED | Ada Forsyth Institute | University of Western Florida |
#               University of Arkansas for Medical Sciences
# ==============================================================================

# Create HISAT2 index if not exists
if [ ! -f "genome.fa.1.ht2" ]; then
    echo "Building HISAT2 index..."
    hisat2-build "genome.fa" "genome.fa"
fi

echo "Aligning test..."
hisat2 -x "genome.fa" -U "test.fastq.gz" --threads 2         | samtools view -@ 2 -Sb -         | samtools sort -@ 2 -o "test_aligned.bam" -

samtools index "test_aligned.bam"
echo "Alignment complete for test"
