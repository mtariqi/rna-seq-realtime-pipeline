#!/bin/bash -ue
# ==============================================================================
# Project     : rna-seq-realtime-pipeline
# File        : work/d0/e7273e0aa54288ee4efecc6113637f/.command.sh
# Author      : Md Tariqul Islam | Northeastern University
# Affiliation : SCIRED | Ada Forsyth Institute | University of Western Florida |
#               University of Arkansas for Medical Sciences
# ==============================================================================

fastqc --quiet --threads 2 --outdir . "sample2.fastq.gz"
