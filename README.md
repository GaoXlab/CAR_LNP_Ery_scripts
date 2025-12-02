# Paper Related Code and Data

## scRNAseq scipts  

### 0. Reference Preparation
Add the HER2-CAR sequence to the 10x Genomics mouse reference genome (mm10):
```bash
cd mm10_car
sbatch run_build.sh
cd ..
```

### 1. Preprocessing, Quality Control, and Data Integration
```bash
cd 1.rawdata
sbatch run.sh

cd ../2.cellanno/
sbatch run.sh

cd ../3.combination/
sbatch run.sh
```

### 2. Cell Annotation and Differential Analysis (R version 4.3.1)
``` 
/usr/local/bin/R CMD BATCH 4.annotation.tumor/major_cluster.annotation.r
/usr/local/bin/R CMD BATCH 4.annotation.spleen/major_cluster.annotation.r
```
