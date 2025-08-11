#!/bin/bash
#SBATCH --mem=200G
#SBATCH -c100
#SBATCH -n1

#king -b ./merged/parents_kids_combined_qc.bed --related --degree 1

#king -b ./merged/parents_kids_combined_qc.bed --build --degree 1

king -b ./merged/parents_kids_combined_qc.bed --cluster