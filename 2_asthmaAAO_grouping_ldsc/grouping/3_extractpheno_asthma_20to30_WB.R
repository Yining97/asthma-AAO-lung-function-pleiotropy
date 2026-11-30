# Edit these paths or set them as environment variables before running
DATA_DIR    <- Sys.getenv("DATA_DIR",    "/path/to/data")
RESULTS_DIR <- Sys.getenv("RESULTS_DIR", "/path/to/results")

# Load the data
asthma_adult <- read.table(file.path(DATA_DIR, "UKB_whitebritish_adultasthma_agesex_clean"),
                           header = TRUE, stringsAsFactors = FALSE)

# AAO 20to30yrs
asthma_adult_cases <- asthma_adult %>% filter(ASTHMA == 1)
asthma_controls <- asthma_adult %>% filter(ASTHMA == 0)
asthma_20to30_cases <- asthma_adult_cases %>% filter(ASTHMA_AAO > 20 & ASTHMA_AAO <= 30)
asthma_20to30 <- rbind(asthma_20to30_cases, asthma_controls)

asthma_20to30_ind <- asthma_20to30[,c("FID", "IID")]
write.table(asthma_20to30_ind, file = file.path(RESULTS_DIR, "asthma_20to30_ind"), quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(asthma_20to30, file = file.path(RESULTS_DIR, "UKB_whitebritish_asthma_20to30_agesex_clean"), quote = FALSE, row.names = FALSE, col.names = TRUE)
