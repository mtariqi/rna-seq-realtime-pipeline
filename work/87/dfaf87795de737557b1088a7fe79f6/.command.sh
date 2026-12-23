#!/bin/bash -ue
# ==============================================================================
# Project     : rna-seq-realtime-pipeline
# File        : work/87/dfaf87795de737557b1088a7fe79f6/.command.sh
# Author      : Md Tariqul Islam | Northeastern University
# Affiliation : SCIRED | Ada Forsyth Institute | University of Western Florida |
#               University of Arkansas for Medical Sciences
# ==============================================================================

fastqc --quiet --threads 2 --outdir . "sample1.fastq.gz"
