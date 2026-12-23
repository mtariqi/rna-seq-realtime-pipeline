#!/bin/bash -ue
# ==============================================================================
# Project     : rna-seq-realtime-pipeline
# File        : work/36/cb9812abd5f9dfff447f920654d6a7/.command.sh
# Author      : Md Tariqul Islam | Northeastern University
# Affiliation : SCIRED | Ada Forsyth Institute | University of Western Florida |
#               University of Arkansas for Medical Sciences
# ==============================================================================

fastqc --quiet --outdir . "sample1.fastq.gz"
