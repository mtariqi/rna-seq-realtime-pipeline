#!/bin/bash -ue
# ==============================================================================
# Project     : rna-seq-realtime-pipeline
# File        : work/11/278124969021af5fe7b2e4260747e4/.command.sh
# Author      : Md Tariqul Islam | Northeastern University
# Affiliation : SCIRED | Ada Forsyth Institute | University of Western Florida |
#               University of Arkansas for Medical Sciences
# ==============================================================================

echo "🔍 Running FastQC on test.fastq.gz"
fastqc --threads 2 --outdir . test.fastq.gz
