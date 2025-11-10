#!/bin/bash

#SBATCH -J sc
#SBATCH -p amd-ep2,amd-ep2-short,intel-sc3
#SBATCH -q huge
#SBATCH -c 40
#SBATCH --mem=400G

module load cellranger/6.1.1

### align to mm10_HER2_CAR_only
mkdir mm10_HER2_CAR_only
rawdata_path='CAR_LNP_Ery_scripts/1.rawdata/Data/CleanData/'
sample="Tumor_E_LNP_mEry Tumor_CAR_LNP Tumor_CAR_LNP_mEry Spleen_E_LNP_mEry Spleen_CAR_LNP Spleen_CAR_LNP_mEry"
for s in $sample
do
cellranger count --id=$s --fastqs=$rawdata_path/$s --sample=$s --transcriptome=CAR_LNP_Ery_scripts/mm10_car/mm10_HER2_CAR_only/ --localcores=40
done