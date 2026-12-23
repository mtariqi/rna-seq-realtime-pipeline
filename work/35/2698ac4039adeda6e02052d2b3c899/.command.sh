#!/bin/bash -ue
# ==============================================================================
# Project     : rna-seq-realtime-pipeline
# File        : work/35/2698ac4039adeda6e02052d2b3c899/.command.sh
# Author      : Md Tariqul Islam | Northeastern University
# Affiliation : SCIRED | Ada Forsyth Institute | University of Western Florida |
#               University of Arkansas for Medical Sciences
# ==============================================================================

fastqc --quiet --threads 2 --outdir . "test.fastq.gz"
