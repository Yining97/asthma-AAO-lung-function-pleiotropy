library(dplyr)

# Edit these paths or set them as environment variables before running
DATA_DIR    <- Sys.getenv("DATA_DIR",    "/path/to/data")
RESULTS_DIR <- Sys.getenv("RESULTS_DIR", "/path/to/results")

# Load the files
gwas_asthma <- read.table(file.path(DATA_DIR, "asthma_WB_genotyping/asthma_WB_genotyping_step2.regenie_ASTHMA.regenie"), header = TRUE, stringsAsFactors = FALSE)
gwas_asthma_LT10 <- read.table(file.path(DATA_DIR, "asthma_LT10_WB_genotyping/asthma_LT10_WB_genotyping_step2.regenie_ASTHMA.regenie"), header = TRUE, stringsAsFactors = FALSE)
gwas_asthma_10to20 <- read.table(file.path(DATA_DIR, "asthma_10to20_WB_genotyping/asthma_10to20_WB_genotyping_step2.regenie_ASTHMA.regenie"), header = TRUE, stringsAsFactors = FALSE)
gwas_asthma_20to30 <- read.table(file.path(DATA_DIR, "asthma_20to30_WB_genotyping/asthma_20to30_WB_genotyping_step2.regenie_ASTHMA.regenie"), header = TRUE, stringsAsFactors = FALSE)
gwas_asthma_30to40 <- read.table(file.path(DATA_DIR, "asthma_30to40_WB_genotyping/asthma_30to40_WB_genotyping_step2.regenie_ASTHMA.regenie"), header = TRUE, stringsAsFactors = FALSE)
gwas_asthma_GT40 <- read.table(file.path(DATA_DIR, "asthma_GT40_WB_genotyping/asthma_GT40_WB_genotyping_step2.regenie_ASTHMA.regenie"), header = TRUE, stringsAsFactors = FALSE)

# Transform p-values
gwas_asthma$P <- 10^(-gwas_asthma$LOG10P)
gwas_asthma_LT10$P <- 10^(-gwas_asthma_LT10$LOG10P)
gwas_asthma_10to20$P <- 10^(-gwas_asthma_10to20$LOG10P)
gwas_asthma_20to30$P <- 10^(-gwas_asthma_20to30$LOG10P)
gwas_asthma_30to40$P <- 10^(-gwas_asthma_30to40$LOG10P)
gwas_asthma_GT40$P <- 10^(-gwas_asthma_GT40$LOG10P)

# Subset the columns
gwas_asthma <- gwas_asthma[,c("ID", "ALLELE1", "ALLELE0", "BETA", "P", "N")]
gwas_asthma_LT10 <- gwas_asthma_LT10[,c("ID", "ALLELE1", "ALLELE0", "BETA", "P", "N")]
gwas_asthma_10to20 <- gwas_asthma_10to20[,c("ID", "ALLELE1", "ALLELE0", "BETA", "P", "N")]
gwas_asthma_20to30 <- gwas_asthma_20to30[,c("ID", "ALLELE1", "ALLELE0", "BETA", "P", "N")]
gwas_asthma_30to40 <- gwas_asthma_30to40[,c("ID", "ALLELE1", "ALLELE0", "BETA", "P", "N")]
gwas_asthma_GT40 <- gwas_asthma_GT40[,c("ID", "ALLELE1", "ALLELE0", "BETA", "P", "N")]

# Rename the columns
colnames(gwas_asthma) <- c("snpid", "a1", "a2", "beta", "pval", "n")
colnames(gwas_asthma_LT10) <- c("snpid", "a1", "a2", "beta", "pval", "n")
colnames(gwas_asthma_10to20) <- c("snpid", "a1", "a2", "beta", "pval", "n")
colnames(gwas_asthma_20to30) <- c("snpid", "a1", "a2", "beta", "pval", "n")
colnames(gwas_asthma_30to40) <- c("snpid", "a1", "a2", "beta", "pval", "n")
colnames(gwas_asthma_GT40) <- c("snpid", "a1", "a2", "beta", "pval", "n")

# Write the files
write.table(gwas_asthma, file = file.path(RESULTS_DIR, "asthma_WB_genotyping_regenie_forldsc.txt"),
            quote = FALSE, row.names = FALSE, col.names = TRUE)
write.table(gwas_asthma_LT10, file = file.path(RESULTS_DIR, "asthma_LT10_WB_genotyping_regenie_forldsc.txt"),
            quote = FALSE, row.names = FALSE, col.names = TRUE)
write.table(gwas_asthma_10to20, file = file.path(RESULTS_DIR, "asthma_10to20_WB_genotyping_regenie_forldsc.txt"),
            quote = FALSE, row.names = FALSE, col.names = TRUE)
write.table(gwas_asthma_20to30, file = file.path(RESULTS_DIR, "asthma_20to30_WB_genotyping_regenie_forldsc.txt"),
            quote = FALSE, row.names = FALSE, col.names = TRUE)
write.table(gwas_asthma_30to40, file = file.path(RESULTS_DIR, "asthma_30to40_WB_genotyping_regenie_forldsc.txt"),
            quote = FALSE, row.names = FALSE, col.names = TRUE)
write.table(gwas_asthma_GT40, file = file.path(RESULTS_DIR, "asthma_GT40_WB_genotyping_regenie_forldsc.txt"),
            quote = FALSE, row.names = FALSE, col.names = TRUE)





