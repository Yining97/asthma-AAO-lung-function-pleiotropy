# Earlier-onset asthma is a stronger mediator of shared genetic risk factors for reduced lung function: a nested case-control study

Analysis code accompanying Li et al. (under review).

This repository contains analysis code only. Individual-level UK Biobank
data cannot be redistributed; see the *Data* section below for access
procedures.

## Pipeline overview

The analysis proceeds in six numbered stages. Run scripts in the numeric
order of their filenames within each folder.

| Stage | Folder | Purpose |
|-------|--------|---------|
| 1 | `1_GWAS/` | GWAS of lung function (FEV1/FVC) in UK Biobank White British, using regenie |
| 2 | `2_asthmaAAO_grouping_ldsc/` | Asthma age-at-onset (AAO) subtyping and LDSC genetic correlations across subtypes, COPD, and lung function |
| 3 | `3_heritability_GCTA/` | SNP heritability of each phenotype via GCTA GREML |
| 4 | `4_finemapping/` | Fine-mapping of the chr5q31 region with SuSiE (per trait) and mvSuSiE (joint) |
| 5 | `5_mediation/` | Mediation analysis of rs7713065 → asthma subtype → lung function |
| 6 | `6_colocalization/` | Multi-trait colocalization of GWAS and GTEx eQTL signals with ColocBoost |

## Software

- **R ≥ 4.2** with packages: `data.table`, `dplyr`, `tidyr`, `ggplot2`,
  `gridExtra`, `qqman`, `susieR`, `mvsusieR`, `colocboost`, `mediation`, `genio`
- **PLINK 2.00** and **PLINK 1.9**
- **regenie 3.2.6**
- **GCTA 1.94.1**
- **LDSC** (`ldsc.py`, `munge_sumstats.py`)
- **EIGENSOFT 7.2.1** (`smartpca`) for PCA

See `sessionInfo.txt` for the exact R package versions used.

## Environment variables

Each script reads a small config block at the top that resolves paths from
environment variables. Set them before running, or edit the defaults at
the top of each script:

```bash
export UKB_DIR=/path/to/ukb
export DATA_DIR=/path/to/data
export RESULTS_DIR=/path/to/results
export PROGRAMS=/path/to/programs
```

- `UKB_DIR` — raw UK Biobank files
  - `$UKB_DIR/phenotype/ukb_main.tab` — UKB main phenotype dump
  - `$UKB_DIR/phenotype/asthma_case_control` — curated asthma case/control list
  - `$UKB_DIR/genotype/UKB_WB_genotypes.{bed,bim,fam}` — PLINK genotypes of the QC'd White British sample
  - `$UKB_DIR/genotype/UKB_WB_unrelated.fam` — unrelated-WB sample (for mediation)
  - `$UKB_DIR/genotype/imputed/ukb_imp_chr{1..22}_v3.bgen` — imputed bgen files
  - `$UKB_DIR/genotype/imputed/UKB_imputedindiv.sample` — matching sample file
- `DATA_DIR` — intermediate inputs produced by earlier stages
- `RESULTS_DIR` — outputs of the current stage
- `PROGRAMS` — folder holding `plink2`, `gcta-1.94.1/gcta64`, `regenie-3.2.6/regenie`, `ldsc/`

SLURM headers use the placeholders `<YOUR_EMAIL>` and `<YOUR_PARTITION>`;
edit them for your cluster.

## Data

Individual-level UK Biobank data cannot be redistributed. Access is through
the UK Biobank Access Management System (https://www.ukbiobank.ac.uk).
GTEx cis-eQTL summary statistics used in stage 6 are publicly available at
https://www.gtexportal.org.

## Contact

Yining Li — <liyining1997@gmail.com>
