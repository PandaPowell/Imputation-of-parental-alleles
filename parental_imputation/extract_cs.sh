#!/bin/bash

zcat snipar/GENR_chr_1.sumstats.gz | awk 'FNR==NR {filter[$1]; next} $2 in filter {print}' ./TB_snps_GWS.txt - > filtered_data_chr1.txt

for i in {2..22};do

zcat snipar/GENR_chr_${i}.sumstats.gz | awk 'FNR==NR {filter[$1]; next} $2 in filter {print}' ./TB_snps_GWS.txt - > filtered_data_chr${i}.txt

done

head -n 1 filtered_data_chr1.txt > causal_effects.txt
tail -n +2 -q filtered_data_chr*.txt >> causal_effects.txt
rm filtered_data_chr*.txt