#!/bin/bash -ue
# ==============================================================================
# Project     : rna-seq-realtime-pipeline
# File        : work/ae/b9fa33927a2bd07107ef8acd8c9afb/.command.sh
# Author      : Md Tariqul Islam | Northeastern University
# Affiliation : SCIRED | Ada Forsyth Institute | University of Western Florida |
#               University of Arkansas for Medical Sciences
# ==============================================================================

echo "Quantifying test..."
featureCounts -a "annotation.gtf" -o "test_gene_counts.txt" -T 2 "test_aligned.bam"
echo "Quantification complete for test"
