library("dplyr")
library("data.table")

# Edit these paths or set them as environment variables before running
UKB_DIR     <- Sys.getenv("UKB_DIR",     "/path/to/ukb")
RESULTS_DIR <- Sys.getenv("RESULTS_DIR", "/path/to/results")

# Expected UKB files:
#   $UKB_DIR/phenotype/ukb_main.tab           — UKB main phenotype dump
#   $UKB_DIR/genotype/UKB_WB_genotypes.fam    — PLINK .fam of QC'd WB sample

# Select the variables
# FID: f.eid
# IID: f.eid
# Age at recruitment: f.21022.0.0
# Genetic sex: f.22001.0.0
# Doctor diagnosed COPD: f.22130.0.0
# Forced expiratory volume in 1-second (FEV1), Best measure f.20150.0.0
# Forced vital capacity (FVC), Best measure: f.20151.0.0
# FEV1 predicted percentage: f.20154.0.0
# Baseline smoking status: f.20116.0.0

# Read in the data
dat <- fread(file.path(UKB_DIR, "phenotype/ukb_main.tab"),
             select = c("f.eid", "f.21022.0.0", "f.22001.0.0", "f.22130.0.0", "f.20150.0.0", "f.20151.0.0", "f.20154.0.0", "f.20116.0.0"))
colnames(dat) <- c("FID", "AGE", "SEX", "COPD_DX", "FEV1BM", "FVCBM", "FEV1_pred_percent", "SMOK_STAT")
dat$IID <- dat$FID
dat <- dat[,c("FID", "IID", "AGE", "SEX", "COPD_DX", "FEV1BM", "FVCBM", "FEV1_pred_percent", "SMOK_STAT")]
dat$FEV1_FVC_RATIO <- dat$FEV1BM / dat$FVCBM
# dat$COPD <- ifelse(dat$FEV1_FVC_RATIO < 0.7, 1, 0)
# COPD_GOLD: cases-FEV1_pred_percent<80% & FEV1/FVC<0.7, controls-FEV1_pred_percent>80% & FEV1/FVC>0.7
# dat$COPD_GOLD[dat$FEV1_pred_percent < 80 & dat$FEV1_FVC_RATIO < 0.7] <- 1
# dat$COPD_GOLD[dat$FEV1_pred_percent > 80 & dat$FEV1_FVC_RATIO > 0.7] <- 0

dat$SMOK_DUM1[dat$SMOK_STAT == 0] <- 0
dat$SMOK_DUM1[dat$SMOK_STAT == 1] <- 1
dat$SMOK_DUM1[dat$SMOK_STAT == 2] <- 0
dat$SMOK_DUM1[dat$SMOK_STAT == -3] <- NA
dat$SMOK_DUM2[dat$SMOK_STAT == 0] <- 0
dat$SMOK_DUM2[dat$SMOK_STAT == 1] <- 0
dat$SMOK_DUM2[dat$SMOK_STAT == 2] <- 1
dat$SMOK_DUM2[dat$SOOK_STAT  == -3] <- NA

# Subset to WB
fam_WB<- read.table(file.path(UKB_DIR, "genotype/UKB_WB_genotypes.fam"),
                    header = FALSE, stringsAsFactors = FALSE)
range(fam_WB$V1) - range(fam_WB$V2)
ID_WB <- fam_WB$V1
LungFunc_WB <- dat %>% filter(FID %in% ID_WB)

# Clean data for regenie
LungFunc_WB_clean <- LungFunc_WB %>% filter(!is.na(LungFunc_WB$FEV1_FVC_RATIO) & !is.na(LungFunc_WB$SMOK_DUM1) & !is.na(LungFunc_WB$SMOK_DUM2))
nrow(LungFunc_WB); nrow(LungFunc_WB_clean)
# 366690, 277130
LungFunc_WB_clean_ind <- LungFunc_WB_clean[,c("FID", "IID")]
write.table(LungFunc_WB_clean_ind, file = file.path(RESULTS_DIR, "LungFunc_WB_clean_ind"), quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(LungFunc_WB_clean, file = file.path(RESULTS_DIR, "UKB_whitebritish_LungFunc_agesex_smoking_clean"), quote = FALSE, row.names = FALSE, col.names = TRUE)







