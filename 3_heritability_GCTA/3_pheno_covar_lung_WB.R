# Edit these paths or set them as environment variables before running
DATA_DIR    <- Sys.getenv("DATA_DIR",    "/path/to/data")
RESULTS_DIR <- Sys.getenv("RESULTS_DIR", "/path/to/results")

# Read the data
lung <- read.table(file.path(DATA_DIR, "UKB_whitebritish_LungFunc_agesex_smoking_pcs_clean"),
                   header = TRUE, stringsAsFactors = FALSE)
# Extract covar
covar <- lung[,c(1,2,4,10,11)]
qcovar <- lung[,c(1,2,3)]

# Extract pheno
pheno <- lung[,c(1,2,9)]

# Save the file
write.table(covar, file = file.path(RESULTS_DIR, "lung_WB_sex_smok.covar"),
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(qcovar, file = file.path(RESULTS_DIR, "lung_WB_age.qcovar"),
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(pheno, file = file.path(RESULTS_DIR, "lung_WB.phen"),
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)