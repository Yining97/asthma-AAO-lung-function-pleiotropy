library(dplyr)

# Edit these paths or set them as environment variables before running
UKB_DIR     <- Sys.getenv("UKB_DIR",     "/path/to/ukb")
RESULTS_DIR <- Sys.getenv("RESULTS_DIR", "/path/to/results")

# Expected UKB files:
#   $UKB_DIR/phenotype/ukb_main.tab           — UKB main phenotype dump
#   $UKB_DIR/phenotype/asthma_case_control    — curated asthma case/control list
#   $UKB_DIR/genotype/UKB_WB_genotypes.fam    — PLINK .fam of QC'd WB sample

# Select the variables
# FID: f.eid
# IID: f.eid
# Age asthma diagnosed: f.3786.0.0

# Read in the data
asthma <- read.table(file.path(UKB_DIR, "phenotype/asthma_case_control"),
                     header = TRUE, stringsAsFactors = FALSE)
pheno <- fread(file.path(UKB_DIR, "phenotype/ukb_main.tab"),
               select = c("f.eid", "f.3786.0.0"))
colnames(pheno) <- c("FID", "ASTHMA_AAO")

# Subset to WB
fam_WB<- read.table(file.path(UKB_DIR, "genotype/UKB_WB_genotypes.fam"),
                    header = FALSE, stringsAsFactors = FALSE)
range(fam_WB$V1) - range(fam_WB$V2)
ID_WB <- fam_WB$V1
pheno_WB <- pheno %>% filter(FID %in% ID_WB)

# Merge the data
pheno_all <- merge(asthma, pheno_WB, by = "FID", all = TRUE)
pheno_all <- pheno_all[!is.na(pheno_all$ASTHMA),]

# Childhood & adult asthma
asthma_control <- pheno_all[pheno_all$ASTHMA == 0,]
asthma_cases <- pheno_all[pheno_all$ASTHMA == 1,]
asthma_cases$ASTHMA_AAO[asthma_cases$ASTHMA_AAO == -1] <- NA
asthma_cases$ASTHMA_AAO[asthma_cases$ASTHMA_AAO == -3] <- NA
asthma_cases <- asthma_cases[!is.na(asthma_cases$ASTHMA_AAO),]
asthma_childhood <- asthma_cases[asthma_cases$ASTHMA_AAO <= 10,]
asthma_adult <- asthma_cases[asthma_cases$ASTHMA_AAO > 10,]

# Phenotype for analysis
pheno_childhood <- rbind(asthma_childhood, asthma_control)
pheno_adult <- rbind(asthma_adult, asthma_control)

pheno_childhood_ind <- pheno_childhood[,c("FID", "IID")]
write.table(pheno_childhood_ind, file = file.path(RESULTS_DIR, "pheno_childhood_ind"), quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(pheno_childhood, file = file.path(RESULTS_DIR, "UKB_whitebritish_childhoodasthma_agesex_clean"), quote = FALSE, row.names = FALSE, col.names = TRUE)

pheno_adult_ind <- pheno_adult[,c("FID", "IID")]
write.table(pheno_adult_ind, file = file.path(RESULTS_DIR, "pheno_adult_ind"), quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(pheno_adult, file = file.path(RESULTS_DIR, "UKB_whitebritish_adultasthma_agesex_clean"), quote = FALSE, row.names = FALSE, col.names = TRUE)





