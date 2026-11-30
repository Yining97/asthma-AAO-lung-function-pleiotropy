library(dplyr)

# Edit these paths or set them as environment variables before running
DATA_DIR    <- Sys.getenv("DATA_DIR",    "/path/to/data")
RESULTS_DIR <- Sys.getenv("RESULTS_DIR", "/path/to/results")

# Load the files
gwas_asthma_LT20 <- read.table(file.path(DATA_DIR, "asthma_LT20_WB_genotyping/asthma_LT20_WB_genotyping_step2.regenie_ASTHMA.regenie"), header = TRUE, stringsAsFactors = FALSE)
gwas_asthma_20to40 <- read.table(file.path(DATA_DIR, "asthma_20to40_WB_genotyping/asthma_20to40_WB_genotyping_step2.regenie_ASTHMA.regenie"), header = TRUE, stringsAsFactors = FALSE)
gwas_COPD <- read.table(file.path(DATA_DIR, "COPD_WB_genotyping/COPD_WB_genotyping_step2.regenie_COPD.regenie"), header = TRUE, stringsAsFactors = FALSE)
gwas_lung <- read.table(file.path(DATA_DIR, "LungFunc_WB_genotyping/LungFunc_WB_genotyping_step2.regenie_FEV1_FVC_RATIO.regenie"), header = TRUE, stringsAsFactors = FALSE)

# Transform p-values
gwas_asthma_LT20$P <- 10^(-gwas_asthma_LT20$LOG10P)
gwas_asthma_20to40$P <- 10^(-gwas_asthma_20to40$LOG10P)
gwas_COPD$P <- 10^(-gwas_COPD$LOG10P)
gwas_lung$P <- 10^(-gwas_lung$LOG10P)

# Subset the columns
gwas_asthma_LT20 <- gwas_asthma_LT20[,c("ID", "ALLELE1", "ALLELE0", "BETA", "P", "N")]
gwas_asthma_20to40 <- gwas_asthma_20to40[,c("ID", "ALLELE1", "ALLELE0", "BETA", "P", "N")]
gwas_COPD <- gwas_COPD[,c("ID", "ALLELE1", "ALLELE0", "BETA", "P", "N")]
gwas_lung <- gwas_lung[,c("ID", "ALLELE1", "ALLELE0", "BETA", "P", "N")]

# Rename the columns
colnames(gwas_asthma_LT20) <- c("snpid", "a1", "a2", "beta", "pval", "n")
colnames(gwas_asthma_20to40) <- c("snpid", "a1", "a2", "beta", "pval", "n")
colnames(gwas_COPD) <- c("snpid", "a1", "a2", "beta", "pval", "n")
colnames(gwas_lung) <- c("snpid", "a1", "a2", "beta", "pval", "n")

# Write the files
write.table(gwas_asthma_LT20, file = file.path(RESULTS_DIR, "asthma_LT20_WB_genotyping_regenie_forldsc.txt"),
            quote = FALSE, row.names = FALSE, col.names = TRUE)
write.table(gwas_asthma_20to40, file = file.path(RESULTS_DIR, "asthma_20to40_WB_genotyping_regenie_forldsc.txt"),
            quote = FALSE, row.names = FALSE, col.names = TRUE)
write.table(gwas_COPD, file = file.path(RESULTS_DIR, "COPD_WB_genotyping_regenie_forldsc.txt"),
            quote = FALSE, row.names = FALSE, col.names = TRUE)
write.table(gwas_lung, file = file.path(RESULTS_DIR, "LungFunc_WB_genotyping_regenie_forldsc.txt"),
            quote = FALSE, row.names = FALSE, col.names = TRUE)




