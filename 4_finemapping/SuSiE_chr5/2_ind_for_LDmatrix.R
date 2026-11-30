# Edit these paths or set them as environment variables before running
DATA_DIR    <- Sys.getenv("DATA_DIR",    "/path/to/data")
RESULTS_DIR <- Sys.getenv("RESULTS_DIR", "/path/to/results")

# Load the data
asthma_LT20 <- read.table(file.path(DATA_DIR, "UKB_whitebritish_asthma_LT20_agesex_pcs_clean"),
                          header = TRUE, stringsAsFactors = FALSE)
asthma_20to40 <- read.table(file.path(DATA_DIR, "UKB_whitebritish_asthma_20to40_agesex_pcs_clean"),
                            header = TRUE, stringsAsFactors = FALSE)
asthma_GT40 <- read.table(file.path(DATA_DIR, "UKB_whitebritish_asthma_GT40_agesex_pcs_clean"),
                            header = TRUE, stringsAsFactors = FALSE)
lung <- read.table(file.path(DATA_DIR, "UKB_whitebritish_LungFunc_agesex_smoking_pcs_clean"),
                   header = TRUE, stringsAsFactors = FALSE)

# Extract the overlap
asthma_LT20_fid <- asthma_LT20$FID
asthma_20to40_fid <- asthma_20to40$FID
asthma_GT40_fid <- asthma_GT40$FID
lung_fid <- lung$FID

share1 <- intersect(asthma_LT20_fid, asthma_20to40_fid) # Only include asthma controls
share2 <- intersect(share1, asthma_GT40_fid)
share3 <- intersect(share2, lung_fid)
out <- cbind(share3, share3)

# Save the data
write.table(out, file.path(RESULTS_DIR, "shared_ind_for_LDmatrix.txt"),
            col.names = c('FID', 'IID'), row.names = FALSE, sep = ' ', quote = FALSE)
