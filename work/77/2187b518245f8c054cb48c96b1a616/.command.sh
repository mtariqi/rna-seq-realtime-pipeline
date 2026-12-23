#!/bin/bash -ue
# ==============================================================================
# Project     : rna-seq-realtime-pipeline
# File        : work/77/2187b518245f8c054cb48c96b1a616/.command.sh
# Author      : Md Tariqul Islam | Northeastern University
# Affiliation : SCIRED | Ada Forsyth Institute | University of Western Florida |
#               University of Arkansas for Medical Sciences
# ==============================================================================

echo "Quantifying sample2..."
featureCounts -a "annotation.gtf" -o "sample2_gene_counts.txt" -T 2 "sample2_aligned.bam"
echo "Quantification complete for sample2"
