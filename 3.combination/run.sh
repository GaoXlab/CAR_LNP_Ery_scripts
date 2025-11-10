#!/bin/bash
#SBATCH -J cmb
#SBATCH -p intel-fat
#SBATCH -q hmem
#SBATCH --mem=450G
#SBATCH -c 20

module load R/4.2.1
module load gcc/11.2.0

module load fftw/3.3.10

R_script="CAR_LNP_Ery_scripts//Rscript"
rawdata_path="CAR_LNP_Ery_scripts/"


combined="OriginalComb.mm10_HER2_CAR_only.tumor"
mkdir $combined
cd $combined
ln -s ../../2.cellanno/mm10_HER2_CAR_only/Tumor_E_LNP_mEry/*_raw.rds Tumor_E_LNP_mEry_raw.rds
ln -s ../../2.cellanno/mm10_HER2_CAR_only/Tumor_CAR_LNP/*_raw.rds Tumor_CAR_LNP_raw.rds
ln -s ../../2.cellanno/mm10_HER2_CAR_only/Tumor_CAR_LNP_mEry/*_raw.rds Tumor_CAR_LNP_mEry_raw.rds
cd ..

sample_names="Tumor_E_LNP_mEry,Tumor_CAR_LNP,Tumor_CAR_LNP_mEry"
rds_files="Tumor_E_LNP_mEry_raw.rds,Tumor_CAR_LNP_raw.rds,Tumor_CAR_LNP_mEry_raw.rds"
filter_fea="6000,6000,6000"
filter_mt="10,10,10"
Rscript ${R_script}/2.IntegratedSamples.Seurat3_PCAselection.r -w ${rawdata_path}/3.combination/$combined \ 
        -l $sample_names -f $rds_files -u $filter_fea -m $filter_mt -o ${combined} > ${rawdata_path}//3.combination/${combined}/2.PCAselection.log 2>&1
Rscript ${R_script}/CCA_3.Seurat3_tSNEorUMAP.r -w ${rawdata_path}/3.combination/$combined -p 30 -f ${combined}_Origin_Integrated.rds -o ${combined} > ${rawdata_path}/3.combination/${combined}/3.CCA_p30.log 2>&1


combined="OriginalComb.mm10_HER2_CAR_only.spleen"
mkdir $combined
cd $combined
ln -s ../../2.cellanno/mm10_HER2_CAR_only/Spleen_E_LNP_mEry/*_raw.rds Spleen_E_LNP_mEry_raw.rds
ln -s ../../2.cellanno/mm10_HER2_CAR_only/Spleen_CAR_LNP/*_raw.rds Spleen_CAR_LNP_raw.rds
ln -s ../../2.cellanno/mm10_HER2_CAR_only/Spleen_CAR_LNP_mEry/*_raw.rds Spleen_CAR_LNP_mEry_raw.rds
cd ..

sample_names="Spleen_E_LNP_mEry,Spleen_CAR_LNP,Spleen_CAR_LNP_mEry"
rds_files="Spleen_E_LNP_mEry_raw.rds,Spleen_CAR_LNP_raw.rds,Spleen_CAR_LNP_mEry_raw.rds"
filter_fea="5000,5000,5000"
filter_mt="10,10,5"
Rscript ${R_script}/2.IntegratedSamples.Seurat3_PCAselection.r -w ${rawdata_path}/3.combination/$combined -l $sample_names -f $rds_files -u $filter_fea -m $filter_mt -o ${combined} > ${rawdata_path}//3.combination/${combined}/2.PCAselection.log 2>&1
Rscript ${R_script}/CCA_3.Seurat3_tSNEorUMAP.r -w ${rawdata_path}/3.combination/$combined -p 30 -f ${combined}_Origin_Integrated.rds -o ${combined} > ${rawdata_path}/3.combination/${combined}/3.CCA_p30.log 2>&1





