#!/bin/bash -ue
# ==============================================================================
# Project     : rna-seq-realtime-pipeline
# File        : work/70/ea327a9b6f00668d7d08ceec81b9bc/.command.sh
# Author      : Md Tariqul Islam | Northeastern University
# Affiliation : SCIRED | Ada Forsyth Institute | University of Western Florida |
#               University of Arkansas for Medical Sciences
# ==============================================================================

echo "Quantifying test..."
featureCounts -a "annotation.gtf" -o "test_gene_counts.txt" -T 2 "test_aligned.bam"
echo "Quantification complete for test"
