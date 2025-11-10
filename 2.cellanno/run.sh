#!/bin/bash
#SBATCH -J R-seurat
#SBATCH -p amd-ep2,amd-ep2-short,intel-sc3
#SBATCH -q normal
#SBATCH --mem=100G
#SBATCH -c 10

module load R/4.2.1
module load gcc/11.2.0
module load fftw/3.3.10

R_script="CAR_LNP_Ery_scripts/Rscript"
rawdata_path="CAR_LNP_Ery_scripts/"

mkdir mm10_HER2_CAR_only
### Tumor
sample="Tumor_E_LNP_mEry Tumor_CAR_LNP Tumor_CAR_LNP_mEry"
for s in $sample
do
subpath="${s}/outs/filtered_feature_bc_matrix/"
mkdir ./mm10_HER2_CAR_only/$s
Rscript ${R_script}/1.Seurat3_QualityControl.r -i ${rawdata_path}/1.rawdata/mm10_HER2_CAR_only/${subpath} -w ${rawdata_path}/2.cellanno/mm10_HER2_CAR_only/$s/ -o ${s} -s Mus > ${rawdata_path}/2.cellanno/mm10_HER2_CAR_only/${s}/1.QualityControl.log
done

### Spleen
sample="Spleen_E_LNP_mEry Spleen_CAR_LNP Spleen_CAR_LNP_mEry"
for s in $sample
do
subpath="${s}/outs/filtered_feature_bc_matrix/"
mkdir ./mm10_HER2_CAR_only/$s
Rscript ${R_script}/1.Seurat3_QualityControl.r -i ${rawdata_path}/1.rawdata/mm10_HER2_CAR_only/${subpath} -w ${rawdata_path}/2.cellanno/mm10_HER2_CAR_only/$s/ -o ${s} -s Mus > ${rawdata_path}/2.cellanno/mm10_HER2_CAR_only/${s}/1.QualityControl.log
done

