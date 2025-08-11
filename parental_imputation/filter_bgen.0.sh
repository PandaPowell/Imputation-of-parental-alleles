#!/bin/bash
#SBATCH --mem-per-cpu=8G
#SBATCH -c1
#SBATCH -n1
#SBATCH --array=1-22

i=${SLURM_ARRAY_TASK_ID}

~/bin/qctool_v2.2.0 -g /home/r055442/GenR_trio_duos/Phased_bgen/Ody3_GENR_parent_kids_Chr${i}_Phased.bgen -incl-samples ../EU_kids_parents_master.txt -og EU_phased_bgen/EU_GENR_parent_kids_Chr${i}_Phased.bgen

#~/bin/qctool_v2.2.0 -g /home/r055442/GenR_trio_duos/Phased_bgen/Ody3_GENR_parent_kids_Chr${i}_Phased.bgen -incl-samples ./indep_families/EU_indpendent_fams.ids.txt -og EU_phased_bgen_indp/EU_GENR_parent_kids_Chr${i}_Phased.bgen