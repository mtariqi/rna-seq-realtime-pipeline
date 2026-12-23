#!/bin/bash -ue
# ==============================================================================
# Project     : rna-seq-realtime-pipeline
# File        : work/05/a74c9fdb23d51c8abe2a15ef4234c3/.command.sh
# Author      : Md Tariqul Islam | Northeastern University
# Affiliation : SCIRED | Ada Forsyth Institute | University of Western Florida |
#               University of Arkansas for Medical Sciences
# ==============================================================================

# Create HISAT2 index if not exists
if [ ! -f "genome.fa.1.ht2" ]; then
    echo "Building HISAT2 index..."
    hisat2-build "genome.fa" "genome.fa"
fi

echo "Aligning sample1..."
hisat2 -x "genome.fa" -U "sample1.fastq.gz" --threads 2         | samtools view -@ 2 -Sb -         | samtools sort -@ 2 -o "sample1_aligned.bam" -

samtools index "sample1_aligned.bam"
echo "Alignment complete for sample1"
