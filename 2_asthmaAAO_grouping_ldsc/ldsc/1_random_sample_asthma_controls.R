library(dplyr)

# Edit these paths or set them as environment variables before running
DATA_DIR    <- Sys.getenv("DATA_DIR",    "/path/to/data")
RESULTS_DIR <- Sys.getenv("RESULTS_DIR", "/path/to/results")

# Read the asthma phenotype for all
asthma <- read.table(file.path(DATA_DIR, "pheno_asthma_ind_PC"),
                     header = TRUE, stringsAsFactors = FALSE)

# Randomly sample 48623 controls
asthma_cases <- asthma %>% filter(ASTHMA == 1)
asthma_controls <- asthma %>% filter(ASTHMA == 0)

set.seed(2023) # for reproducibility 
n_cases <- nrow(asthma_cases)
asthma_controls_sub <- asthma_controls %>% slice_sample(n = n_cases, replace = FALSE)

# Save the IDs
asthma_sub <- rbind(asthma_cases, asthma_controls_sub)
asthma_sub_ID <- asthma_sub[,c("FID", "IID")]
write.table(asthma_sub_ID, file = file.path(RESULTS_DIR, "asthma_sample_ID"), quote = FALSE, row.names = FALSE, col.names = FALSE)
