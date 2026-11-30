library(dplyr)

# Edit these paths or set them as environment variables before running
DATA_DIR    <- Sys.getenv("DATA_DIR",    "/path/to/data")
RESULTS_DIR <- Sys.getenv("RESULTS_DIR", "/path/to/results")

# Load the data
asthma_adult <- read.table(file.path(DATA_DIR, "UKB_whitebritish_adultasthma_agesex_clean"),
                           header = TRUE, stringsAsFactors = FALSE)
asthma_adult_cases <- asthma_adult %>% filter(ASTHMA == 1)
asthma_controls <- asthma_adult %>% filter(ASTHMA == 0)

# AAO 30to40yrs
asthma_30to40_cases <- asthma_adult_cases %>% filter(ASTHMA_AAO > 30 & ASTHMA_AAO <= 40)
asthma_30to40 <- rbind(asthma_30to40_cases, asthma_controls)

asthma_30to40_ind <- asthma_30to40[,c("FID", "IID")]
write.table(asthma_30to40_ind, file = file.path(RESULTS_DIR, "asthma_30to40_ind"), quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(asthma_30to40, file = file.path(RESULTS_DIR, "UKB_whitebritish_asthma_30to40_agesex_clean"), quote = FALSE, row.names = FALSE, col.names = TRUE)

# AAO GT40yrs
asthma_GT40_cases <- asthma_adult_cases %>% filter(ASTHMA_AAO > 40)
asthma_GT40 <- rbind(asthma_GT40_cases, asthma_controls)

asthma_GT40_ind <- asthma_GT40[,c("FID", "IID")]
write.table(asthma_GT40_ind, file = file.path(RESULTS_DIR, "asthma_GT40_ind"), quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(asthma_GT40, file = file.path(RESULTS_DIR, "UKB_whitebritish_asthma_GT40_agesex_clean"), quote = FALSE, row.names = FALSE, col.names = TRUE)
