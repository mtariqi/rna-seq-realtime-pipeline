#!/bin/bash -ue
# ==============================================================================
# Project     : rna-seq-realtime-pipeline
# File        : work/8d/61af4ff4880782e2581b1dec87da12/.command.sh
# Author      : Md Tariqul Islam | Northeastern University
# Affiliation : SCIRED | Ada Forsyth Institute | University of Western Florida |
#               University of Arkansas for Medical Sciences
# ==============================================================================

echo "🔍 Running FastQC on test.fastq.gz"
fastqc --quiet --threads 2 --outdir . test.fastq.gz
