#!/bin/bash
#BSUB -J metacell-preprocess-bdr
#BSUB -P project_name
#BSUB -W 144:00
#BSUB -q queue
#BSUB -n 4
#BSUB -R span[hosts=1]
#BSUB -R rusage[mem=24000]
#BSUB -o %J.stdout
#BSUB -eo %J.stderr
#BSUB -L /bin/bash

# RDS -> MTX (needs the R/Seurat used in RStudio)
ml R
Rscript 00_export_rds.R || exit 1

ml anaconda3/2024.06
conda activate metacell

python3 01_preprocess.py
