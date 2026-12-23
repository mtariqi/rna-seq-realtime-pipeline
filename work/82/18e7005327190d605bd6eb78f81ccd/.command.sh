#!/bin/bash -ue
# ==============================================================================
# Project     : rna-seq-realtime-pipeline
# File        : work/82/18e7005327190d605bd6eb78f81ccd/.command.sh
# Author      : Md Tariqul Islam | Northeastern University
# Affiliation : SCIRED | Ada Forsyth Institute | University of Western Florida |
#               University of Arkansas for Medical Sciences
# ==============================================================================

echo "Quantifying sample1..."
featureCounts -a "annotation.gtf" -o "sample1_gene_counts.txt" -T 2 "sample1_aligned.bam"
echo "Quantification complete for sample1"
