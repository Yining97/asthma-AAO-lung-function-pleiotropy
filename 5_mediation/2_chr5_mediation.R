# Edit these paths or set them as environment variables before running
UKB_DIR  <- Sys.getenv("UKB_DIR",  "/path/to/ukb")
DATA_DIR <- Sys.getenv("DATA_DIR", "/path/to/data")

# Expected files:
#   $DATA_DIR/rs7713065.ped                       — extracted .ped from stage 5 script 1
#   $DATA_DIR/UKB_whitebritish_asthma_*_pcs_clean — subtype phenotype files from stage 2
#   $DATA_DIR/UKB_whitebritish_LungFunc_agesex_smoking_pcs_clean — lung phenotype from stage 1
#   $UKB_DIR/genotype/UKB_WB_unrelated.fam         — PLINK .fam of unrelated WB sample
library(dplyr)

# Read in genotyping data
chr5 <- read.table(file.path(DATA_DIR, "rs7713065.ped"),
                    header = FALSE, stringsAsFactors = FALSE, sep = "\t")
colnames(chr5) <- c("FID", "IID", "PID", "MID", "Sex", "Phenotype", "rs7713065_1", "rs7713065_2")
genotype <- chr5[,c(1, 7, 8)]

# Alternative allele and the reference allele
genotype$rs7713065_d[genotype$rs7713065_1 == 'A' & genotype$rs7713065_2 == 'A'] <- 2
genotype$rs7713065_d[genotype$rs7713065_1 == 'A' & genotype$rs7713065_2 == 'C'] <- 1
genotype$rs7713065_d[genotype$rs7713065_1 == 'C' & genotype$rs7713065_2 == 'A'] <- 1
genotype$rs7713065_d[genotype$rs7713065_1 == 'C' & genotype$rs7713065_2 == 'C'] <- 0

genotype_sub <- genotype[,c(1, 4)]

# Read in phenotype files
asthma_LT20 <- read.table(file.path(DATA_DIR, "UKB_whitebritish_asthma_LT20_agesex_pcs_clean"),
                          header = TRUE, stringsAsFactors = FALSE)
asthma_20to40 <- read.table(file.path(DATA_DIR, "UKB_whitebritish_asthma_20to40_agesex_pcs_clean"),
                            header = TRUE, stringsAsFactors = FALSE)
asthma_GT40 <- read.table(file.path(DATA_DIR, "UKB_whitebritish_asthma_GT40_agesex_pcs_clean"),
                          header = TRUE, stringsAsFactors = FALSE)
lung <- read.table(file.path(DATA_DIR, "UKB_whitebritish_LungFunc_agesex_smoking_pcs_clean"),
                   header = TRUE, stringsAsFactors = FALSE)

# Merge the data & subset to unrelated individuals
fam <- read.table(file.path(UKB_DIR, "genotype/UKB_WB_unrelated.fam"),
                  header = FALSE, stringsAsFactors = FALSE)
range(fam$V1) - range(fam$V2)
ID <- fam$V1

asthma_LT20_lung <- merge(asthma_LT20, lung, by = "FID")
asthma_LT20_lung <- asthma_LT20_lung[,c("FID", "IID.x", "AGE.x", "SEX.x", "ASTHMA", "FEV1_FVC_RATIO", "SMOK_DUM1", "SMOK_DUM2")]
asthma_LT20_lung <- merge(asthma_LT20_lung, genotype_sub, by = "FID")
colnames(asthma_LT20_lung) <- c("FID", "IID", "AGE", "SEX", "ASTHMA", "FEV1_FVC_RATIO", "SMOK_DUM1", "SMOK_DUM2", "rs7713065_d")
asthma_LT20_lung_unrelated <- asthma_LT20_lung %>% filter(FID %in% ID)

asthma_20to40_lung <- merge(asthma_20to40, lung, by = "FID")
asthma_20to40_lung <- asthma_20to40_lung[,c("FID", "IID.x", "AGE.x", "SEX.x", "ASTHMA", "FEV1_FVC_RATIO", "SMOK_DUM1", "SMOK_DUM2")]
asthma_20to40_lung <- merge(asthma_20to40_lung, genotype_sub, by = "FID")
colnames(asthma_20to40_lung) <- c("FID", "IID", "AGE", "SEX", "ASTHMA", "FEV1_FVC_RATIO", "SMOK_DUM1", "SMOK_DUM2", "rs7713065_d")
asthma_20to40_lung_unrelated <- asthma_20to40_lung %>% filter(FID %in% ID)

asthma_GT40_lung <- merge(asthma_GT40, lung, by = "FID")
asthma_GT40_lung <- asthma_GT40_lung[,c("FID", "IID.x", "AGE.x", "SEX.x", "ASTHMA", "FEV1_FVC_RATIO", "SMOK_DUM1", "SMOK_DUM2")]
asthma_GT40_lung <- merge(asthma_GT40_lung, genotype_sub, by = "FID")
colnames(asthma_GT40_lung) <- c("FID", "IID", "AGE", "SEX", "ASTHMA", "FEV1_FVC_RATIO", "SMOK_DUM1", "SMOK_DUM2", "rs7713065_d")
asthma_GT40_lung_unrelated <- asthma_GT40_lung %>% filter(FID %in% ID)

# Mediation analyses
## Not include PCs as covariates
library(mediation)

# 2) rs7713065 --> asthma_LT20 --> lung
mod2.1 <- glm(ASTHMA ~ rs7713065_d+SEX+AGE, data = asthma_LT20_lung_unrelated, family = binomial(link = "logit"))
mod2.2 <- lm(FEV1_FVC_RATIO ~ rs7713065_d+SEX+AGE+SMOK_DUM1+SMOK_DUM2+ASTHMA, data = asthma_LT20_lung_unrelated)
mod_mediat_2 <- mediate(mod2.1, mod2.2, sims = 1000, boot = FALSE, boot.ci.type = "perc",
                        treat = "rs7713065_d", mediator = "ASTHMA", conf.level = 0.95)

# Mediated effect
print(mod_mediat_2$d.avg, digits = 6) # -0.000210751
print(mod_mediat_2$d.avg.ci, digits = 6) # -0.000318568 -0.000105597 
print(mod_mediat_2$d.avg.p)

# Direct effect
print(mod_mediat_2$z.avg, digits = 6) # -0.00151656
print(mod_mediat_2$z.avg.ci, digits = 6) # -0.00194772 -0.00110261 
print(mod_mediat_2$z.avg.p)

# Total effect
print(mod_mediat_2$tau.coef, digits = 6) # -0.00172731
print(mod_mediat_2$tau.ci, digits = 6) # -0.00214919 -0.00129018
print(mod_mediat_2$tau.p)

# Proportion mediated
print(mod_mediat_2$n.avg, digits = 6) # 0.122020
print(mod_mediat_2$n.avg.ci, digits = 6) # 0.0644154 0.1885828
print(mod_mediat_2$n.avg.p)

png("rs7713065_asthma_LT20_lung_unrelated_mediation.png", width = 8, height = 4, unit = 'in', res = 300)
plot(mod_mediat_2, effect.type = c("indirect", "direct", "total"), xlab = "Effect(s)", ylab = "Type", 
     main = "rs7713065_asthma_LT20_lung_unrelated", lwd = 1.5, cex = 0.85, col = "black")
dev.off()

# 4) rs7713065 --> asthma_20to40 --> lung
mod4.1 <- glm(ASTHMA ~ rs7713065_d+SEX+AGE, data = asthma_20to40_lung_unrelated, family = binomial(link = "logit"))
mod4.2 <- lm(FEV1_FVC_RATIO ~ rs7713065_d+SEX+AGE+SMOK_DUM1+SMOK_DUM2+ASTHMA, data = asthma_20to40_lung_unrelated)
mod_mediat_4 <- mediate(mod4.1, mod4.2, sims = 1000, boot = FALSE, boot.ci.type = "perc",
                        treat = "rs7713065_d", mediator = "ASTHMA", conf.level = 0.95)

# Mediated effect
print(mod_mediat_4$d.avg, digits = 6) # -0.000134003
print(mod_mediat_4$d.avg.ci, digits = 6) # -1.99108e-04 -6.70673e-05
print(mod_mediat_4$d.avg.p)

# Direct effect
print(mod_mediat_4$z.avg, digits = 6) # -0.00135936
print(mod_mediat_4$z.avg.ci, digits = 6) # -0.001780989 -0.000952743
print(mod_mediat_4$z.avg.p)

# Total effect
print(mod_mediat_4$tau.coef, digits = 6) # -0.00149337
print(mod_mediat_4$tau.ci, digits = 6) # -0.0019173 -0.0010875
print(mod_mediat_4$tau.p)

# Proportion mediated
print(mod_mediat_4$n.avg, digits = 6) # 0.0893066
print(mod_mediat_4$n.avg.ci, digits = 6) # 0.0451459 0.1489910
print(mod_mediat_4$n.avg.p)

png("rs7713065_asthma_20to40_lung_unrelated_mediation.png", width = 8, height = 4, unit = 'in', res = 300)
plot(mod_mediat_4, effect.type = c("indirect", "direct", "total"), xlab = "Effect(s)", ylab = "Type", 
     main = "rs7713065_asthma_20to40_lung_unrelated", lwd = 1.5, cex = 0.85, col = "black")
dev.off()

# 6) rs7713065 --> asthma_GT40 --> lung
mod6.1 <- glm(ASTHMA ~ rs7713065_d+SEX+AGE, data = asthma_GT40_lung_unrelated, family = binomial(link = "logit"))
mod6.2 <- lm(FEV1_FVC_RATIO ~ rs7713065_d+SEX+AGE+SMOK_DUM1+SMOK_DUM2+ASTHMA, data = asthma_GT40_lung_unrelated)
mod_mediat_6 <- mediate(mod6.1, mod6.2, sims = 1000, boot = FALSE, boot.ci.type = "perc",
                        treat = "rs7713065_d", mediator = "ASTHMA", conf.level = 0.95)

# Mediated effect
print(mod_mediat_6$d.avg, digits = 6) # -9.25904e-05
print(mod_mediat_6$d.avg.ci, digits = 6) # -1.47182e-04 -3.55053e-05
print(mod_mediat_6$d.avg.p) # 0.002

# Direct effect
print(mod_mediat_6$z.avg, digits = 6) # -0.00135612
print(mod_mediat_6$z.avg.ci, digits = 6) # -0.001790225 -0.000976044
print(mod_mediat_6$z.avg.p)

# Total effect
print(mod_mediat_6$tau.coef, digits = 6) # -0.00144871
print(mod_mediat_6$tau.ci, digits = 6) # -0.00188755 -0.00106716 
print(mod_mediat_6$tau.p)

# Proportion mediated
print(mod_mediat_6$n.avg, digits = 6) # 0.0640578
print(mod_mediat_6$n.avg.ci, digits = 6) # 0.024139 0.109268 
print(mod_mediat_6$n.avg.p) # 0.002

png("rs7713065_asthma_GT40_lung_unrelated_mediation.png", width = 8, height = 4, unit = 'in', res = 300)
plot(mod_mediat_6, effect.type = c("indirect", "direct", "total"), xlab = "Effect(s)", ylab = "Type", 
     main = "rs7713065_asthma_GT40_lung_unrelated", lwd = 1.5, cex = 0.85, col = "black")
dev.off()


