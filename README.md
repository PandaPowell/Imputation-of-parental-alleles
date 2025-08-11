# Parental Allele Imputation and PGS Pipeline

This repository contains scripts to perform **parental allele imputation** using [snipar](https://github.com/AlexTISYoung/snipar) and subsequent downstream analyses, including polygenic score (PGS) computation, quality control, and related statistical analyses.  

## Overview

The workflow:
1. **Pre-processing** – Filter and format genotype data.
2. **Parental Imputation** – Use snipar to impute missing parental genotypes.
3. **Quality Control** – Perform filtering, IBD analysis, PCA, and related steps.
4. **PGS Calculation** – Compute polygenic scores for imputed and non-imputed datasets.
5. **Comparative Analysis** – Compare scores, assess imputation accuracy, and correlate results.

---

## Requirements

**Software**
- [snipar](https://github.com/AlexTISYoung/snipar)
- [PLINK 2](https://www.cog-genomics.org/plink/2.0/)
- [PRSice](https://www.prsice.info/)
- R (≥ 4.0) with `tidyverse`, `data.table`, and other analysis packages
- `bash`, `coreutils`, `awk`, `sed`

**Data**
- Access to genotype data in BGEN or PLINK format
- GWAS summary statistics for PGS

---

## Script Descriptions

### Pre-processing & QC
- `filter_bgen.0.sh` – Filter genotype data to SNPs and samples of interest.
- `filter_to_genotypes.sh` – Restrict to individuals with genotype data.
- `make_indep_fams.R` – Identify independent families for IBD and imputation.
- `make_agesex_file.R` – Create covariate file for downstream analysis.
- `quality_control.R` – Perform QC filtering on genotype data.

### Parental Imputation & IBD
- `impute.3.sh` / `impute.maf.3.sh` – Run snipar imputation with allele frequency thresholds.
- `ibd.2.sh` – Estimate pairwise relatedness (IBD) from genotypes.
- `eu_snipar_sscript.sh` – Example wrapper for running snipar on European ancestry subset.
- `cor_imputed_parents.R` – Correlate imputed parental genotypes with known/observed data.

### GWAS & PCA
- `gwas.4.sh` – Example GWAS run using imputed parental genotypes.
- `pca_script.sh` – Perform principal component analysis on genotype data.

### Polygenic Score (PGS) Computation
- `pgs.3.sh`, `pgs.4.sh`, `pgs.5.sh`, `pgs.AM.sh` – Compute PGS using different models or datasets.
- `pgs.bpg.sh` – Batch PGS computation script.
- `pgs.nonimp.sh`, `pgs.nonimp.2.sh` – Compute PGS without imputed parental genotypes.
- `prsice_to_snipar.R` – Convert PRSice output to snipar-compatible format.

### Comparative Analyses
- `combine_PGS.R` – Merge PGS results across datasets or runs.
- `compare_scores.R` – Compare PGS between imputed and non-imputed datasets.
- `count_snps.R` – Count SNP overlap across datasets.
- `extract_cs.sh` – Extract credible sets or SNP subsets of interest.
- `submit_cor_imp_parents.R` – Submit correlation analysis jobs.

### Job Management
- `job_submission.sh` – Generic job submission script for HPC environments.
