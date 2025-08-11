#!/bin/bash
#SBATCH --mem=50G
#SBATCH -c20
#SBATCH -n1

Rscript merge_phase.4.beta.R
