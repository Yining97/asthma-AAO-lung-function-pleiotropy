# Edit this path or set it as an environment variable before running
DATA_DIR <- Sys.getenv("DATA_DIR", "/path/to/data")

# Read the data
asthma <- read.table(file.path(DATA_DIR, "pheno_asthma_ind_PC"),
                     header = TRUE, stringsAsFactors = FALSE)
asthma_LT20 <- read.table(file.path(DATA_DIR, "UKB_whitebritish_asthma_LT20_agesex_pcs_clean"),
                          header = TRUE, stringsAsFactors = FALSE)
asthma_20to40 <- read.table(file.path(DATA_DIR, "UKB_whitebritish_asthma_20to40_agesex_pcs_clean"),
                            header = TRUE, stringsAsFactors = FALSE)
asthma_GT40 <- read.table(file.path(DATA_DIR, "UKB_whitebritish_asthma_GT40_agesex_pcs_clean"),
                          header = TRUE, stringsAsFactors = FALSE)

# Estimate prevalence
sum(asthma$ASTHMA)/nrow(asthma) # 0.1432849
sum(asthma_LT20$ASTHMA)/nrow(asthma) # 0.03717456
sum(asthma_20to40$ASTHMA)/nrow(asthma) # 0.03431906
sum(asthma_GT40$ASTHMA)/nrow(asthma) # 0.03902223

# Extract covar
covar <- asthma[,c(1,2,4)]
qcovar <- asthma[,c(1,2,3)]

covar_LT20 <- asthma_LT20[,c(1,2,4)]
qcovar_LT20 <- asthma_LT20[,c(1,2,3)]

covar_20to40 <- asthma_20to40[,c(1,2,4)]
qcovar_20to40 <- asthma_20to40[,c(1,2,3)]

covar_GT40 <- asthma_GT40[,c(1,2,4)]
qcovar_GT40 <- asthma_GT40[,c(1,2,3)]

# Extract pheno
pheno <- asthma[,c(1,2,5)]
pheno_LT20 <- asthma_LT20[,c(1,2,5)]
pheno_20to40 <- asthma_20to40[,c(1,2,5)]
pheno_GT40 <- asthma_GT40[,c(1,2,5)]

# Save the file
write.table(covar, file = "asthma_WB_sex.covar",
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(qcovar, file = "asthma_WB_age.qcovar",
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(pheno, file = "asthma_WB.phen",
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

write.table(covar_LT20, file = "asthma_LT20_WB_sex.covar",
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(qcovar_LT20, file = "asthma_LT20_WB_age.qcovar",
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(pheno_LT20, file = "asthma_LT20_WB.phen",
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

write.table(covar_20to40, file = "asthma_20to40_WB_sex.covar",
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(qcovar_20to40, file = "asthma_20to40_WB_age.qcovar",
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(pheno_20to40, file = "asthma_20to40_WB.phen",
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

write.table(covar_GT40, file = "asthma_GT40_WB_sex.covar",
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(qcovar_GT40, file = "asthma_GT40_WB_age.qcovar",
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(pheno_GT40, file = "asthma_GT40_WB.phen",
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)