wc -l HER2_CAR_only.gtf HER2_CAR_only.fa
# 10x mm10 ref
cp ../../refdata-gex-mm10-2020-A/genes/genes.gtf ./original_genome/genes.gtf
cp ../../refdata-gex-mm10-2020-A/fasta/genome.fa ./original_genome/genome.fa
cat HER2_CAR_only.fa >> original_genome//genome.fa
cat HER2_CAR_only.gtf >> original_genome/genes.gtf
# check
grep '>' original_genome//genome.fa
grep HER2_CAR original_genome/genes.gtf -w
# cp
cp original_genome/genes.gtf mm10_HER2_CAR_only.gtf
cp original_genome//genome.fa mm10_HER2_CAR_only.fa

