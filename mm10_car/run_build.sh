#!/bin/bash

#SBATCH -J sc
#SBATCH -p amd-ep2,amd-ep2-short,intel-sc3
#SBATCH -q normal
#SBATCH -c 40
#SBATCH --mem=400G

module load cellranger/6.1.1
cellranger mkref --genome=mm10_HER2_CAR_only  --fasta=mm10_HER2_CAR_only.fa --genes=mm10_HER2_CAR_only.gtf
