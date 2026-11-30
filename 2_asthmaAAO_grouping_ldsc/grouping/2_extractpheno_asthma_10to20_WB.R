# Edit these paths or set them as environment variables before running
DATA_DIR    <- Sys.getenv("DATA_DIR",    "/path/to/data")
RESULTS_DIR <- Sys.getenv("RESULTS_DIR", "/path/to/results")

# Load the data
asthma_adult <- read.table(file.path(DATA_DIR, "UKB_whitebritish_adultasthma_agesex_clean"),
                           header = TRUE, stringsAsFactors = FALSE)
asthma_childhood <- read.table(file.path(DATA_DIR, "UKB_whitebritish_childhoodasthma_agesex_clean"),
                               header = TRUE, stringsAsFactors = FALSE)

# Explore the distribution
asthma_all <- rbind(asthma_adult, asthma_childhood)
asthma_cases <- asthma_all %>% filter(ASTHMA == 1)
png("asthma_AAO_distribution_WB.png", width = 8, height = 4, unit = 'in', res = 300)
hist(asthma_cases$ASTHMA_AAO, breaks = seq(0, 70, by=5), right = FALSE, main = "", 
     xlab = "Asthma AAO among WB", ylab = "Frequency", las = 1)
dev.off()

# AAO cutoff = 20yrs
asthma_adult_cases <- asthma_adult %>% filter(ASTHMA == 1)
asthma_controls <- asthma_adult %>% filter(ASTHMA == 0)
asthma_10to20_cases <- asthma_adult_cases %>% filter(ASTHMA_AAO <= 20)
asthma_GT20_cases <- asthma_adult_cases %>% filter(ASTHMA_AAO > 20)
asthma_10to20 <- rbind(asthma_10to20_cases, asthma_controls)
asthma_GT20 <- rbind(asthma_GT20_cases, asthma_controls)

asthma_10to20_ind <- asthma_10to20[,c("FID", "IID")]
write.table(asthma_10to20_ind, file = file.path(RESULTS_DIR, "asthma_10to20_ind"), quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(asthma_10to20, file = file.path(RESULTS_DIR, "UKB_whitebritish_asthma_10to20_agesex_clean"), quote = FALSE, row.names = FALSE, col.names = TRUE)

asthma_GT20_ind <- asthma_GT20[,c("FID", "IID")]
write.table(asthma_GT20_ind, file = file.path(RESULTS_DIR, "asthma_GT20_ind"), quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(asthma_GT20, file = file.path(RESULTS_DIR, "UKB_whitebritish_asthma_GT20_agesex_clean"), quote = FALSE, row.names = FALSE, col.names = TRUE)

# AAO cutoff = 30yrs
asthma_10to30_cases <- asthma_adult_cases %>% filter(ASTHMA_AAO <= 30)
asthma_GT30_cases <- asthma_adult_cases %>% filter(ASTHMA_AAO > 30)
asthma_10to30 <- rbind(asthma_10to30_cases, asthma_controls)
asthma_GT30 <- rbind(asthma_GT30_cases, asthma_controls)

asthma_10to30_ind <- asthma_10to30[,c("FID", "IID")]
write.table(asthma_10to30_ind, file = file.path(RESULTS_DIR, "asthma_10to30_ind"), quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(asthma_10to30, file = file.path(RESULTS_DIR, "UKB_whitebritish_asthma_10to30_agesex_clean"), quote = FALSE, row.names = FALSE, col.names = TRUE)

asthma_GT30_ind <- asthma_GT30[,c("FID", "IID")]
write.table(asthma_GT30_ind, file = file.path(RESULTS_DIR, "asthma_GT30_ind"), quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(asthma_GT30, file = file.path(RESULTS_DIR, "UKB_whitebritish_asthma_GT30_agesex_clean"), quote = FALSE, row.names = FALSE, col.names = TRUE)
