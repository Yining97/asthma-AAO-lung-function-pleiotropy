# Run this script from the folder containing the sumstats and LD matrix files.
# Edit this path or set it as an environment variable before running.
DATA_DIR <- Sys.getenv("DATA_DIR", "/path/to/data")

library(data.table)
library(susieR)

# Load the LD matrix
LD_local_CHR5_r_newID <- fread('CHR5_local_LDmatrix_r_newID.ld')
all_SNP <- unique(union(LD_local_CHR5_r_newID$SNP_A, LD_local_CHR5_r_newID$SNP_B))
print(length(all_SNP)) # 7699

# asthma_LT20
# LD matrix organization
asthma_LT20 <- fread('asthma_LT20_WB_CHR5_overlap.txt')
asthma_LT20_SNP <- asthma_LT20$SNP_unique
nrow(asthma_LT20[!asthma_LT20_SNP %in% all_SNP,]) # 0
LD_w_1 <- matrix(nrow = length(asthma_LT20_SNP), ncol = length(asthma_LT20_SNP))
rownames(LD_w_1) <- asthma_LT20_SNP

for(i in 1:length(asthma_LT20_SNP)){
  snp <- asthma_LT20_SNP[i]
  temp <- LD_local_CHR5_r_newID[LD_local_CHR5_r_newID$SNP_A == snp, c(3,6,7)]
  add <- LD_local_CHR5_r_newID[LD_local_CHR5_r_newID$SNP_B == snp, c(6,3,7)]
  colnames(add) <- c('SNP_A','SNP_B','R')
  temp <- rbind(temp, add)
  LD_w_1[,i] <- temp$R[match(asthma_LT20_SNP, temp$SNP_B)] # returns a vector of the positions of (first) matches of its first argument in its second
  LD_w_1[i,i] <- 1
}
colnames(LD_w_1) <- asthma_LT20_SNP
LD_na_1 <- apply(LD_w_1, 2, function(x){sum(is.na(x))})
print(table(LD_na_1))
# LD_na_1
# 0 
# 1966

# SuSiE for asthma_LT20
asthma_LT20_pheno <- read.table(file.path(DATA_DIR, "UKB_whitebritish_asthma_LT20_agesex_pcs_clean"),
                                header = TRUE, stringsAsFactors = FALSE)

set.seed(319)
fit_1 <- susie_rss(bhat = asthma_LT20$BETA, shat = asthma_LT20$SE, var_y = var(asthma_LT20_pheno$ASTHMA), n = unique(asthma_LT20$N), 
                   R = LD_w_1, max_iter = 2000, L = 10, estimate_residual_variance = TRUE)
summ_1 <- summary(fit_1)

var_1 <- summ_1$vars
var_1$SNP <- asthma_LT20$SNP_unique[var_1$variable]

write.csv(var_1, 'SuSiE_out_CHR5_asthma_LT20.csv', row.names = FALSE)

png('SuSiE_out_CHR5_asthma_LT20.png', width = 8, height = 4, unit = 'in', res = 300)
susie_plot(fit_1, y = "PIP", add_legend = TRUE, xlab = "SNV")
dev.off()

# Diagnostics
z_scores_1 <- asthma_LT20$BETA/asthma_LT20$SE
(lambda_1 <- estimate_s_rss(z_scores_1, LD_w_1, n = unique(asthma_LT20$N))) # 0.004123628
condz_1 <- kriging_rss(z_scores_1, LD_w_1, n = unique(asthma_LT20$N))

png('SuSiE_CHR5_asthma_LT20_diagnostics.png', width = 8, height = 6, unit = 'in', res = 300)
condz_1$plot
dev.off()

# Extract LD matrix for CS SNPs
CS_SNP_1 <- var_1[var_1$cs != -1, 4]
LD_w_1_CS <- matrix(nrow = length(CS_SNP_1), ncol = length(CS_SNP_1))
rownames(LD_w_1_CS) <- CS_SNP_1

for(i in 1:length(CS_SNP_1)){
  snp <- CS_SNP_1[i]
  temp <- LD_local_CHR5_r_newID[LD_local_CHR5_r_newID$SNP_A == snp, c(3,6,7)]
  add <- LD_local_CHR5_r_newID[LD_local_CHR5_r_newID$SNP_B == snp, c(6,3,7)]
  colnames(add) <- c('SNP_A','SNP_B','R')
  temp <- rbind(temp, add)
  LD_w_1_CS[,i] <- temp$R[match(CS_SNP_1, temp$SNP_B)] # returns a vector of the positions of (first) matches of its first argument in its second
  LD_w_1_CS[i,i] <- 1
}
colnames(LD_w_1_CS) <- CS_SNP_1

write.table(LD_w_1_CS, file = "LDmatrix_for_asthma_LT20_CS.ld", quote = FALSE, sep = '\t',
            col.names = TRUE, row.names = TRUE)

# LungFunc
# LD matrix organization
lung <- fread('LungFunc_WB_CHR5_overlap.txt')
lung_SNP <- lung$SNP_unique
nrow(lung[!lung_SNP %in% all_SNP,]) # 0
LD_w_2 <- matrix(nrow = length(lung_SNP), ncol = length(lung_SNP))
rownames(LD_w_2) <- lung_SNP

for(i in 1:length(lung_SNP)){
  snp <- lung_SNP[i]
  temp <- LD_local_CHR5_r_newID[LD_local_CHR5_r_newID$SNP_A == snp, c(3,6,7)]
  add <- LD_local_CHR5_r_newID[LD_local_CHR5_r_newID$SNP_B == snp, c(6,3,7)]
  colnames(add) <- c('SNP_A','SNP_B','R')
  temp <- rbind(temp, add)
  LD_w_2[,i] <- temp$R[match(lung_SNP, temp$SNP_B)] # returns a vector of the positions of (first) matches of its first argument in its second
  LD_w_2[i,i] <- 1
}
colnames(LD_w_2) <- lung_SNP
LD_na_2 <- apply(LD_w_2, 2, function(x){sum(is.na(x))})
print(table(LD_na_2))
# LD_na_2
# 0
# 1965

# SuSiE for LungFunc
lung_pheno <- read.table(file.path(DATA_DIR, "UKB_whitebritish_LungFunc_agesex_smoking_pcs_clean"),
                         header = TRUE, stringsAsFactors = FALSE)

fit_2 <- susie_rss(bhat = lung$BETA, shat = lung$SE, var_y = var(lung_pheno$FEV1_FVC_RATIO), n = unique(lung$N), 
                   R = LD_w_2, max_iter = 2000, L = 10, estimate_residual_variance = TRUE)
summ_2 <- summary(fit_2)

var_2 <- summ_2$vars
var_2$SNP <- lung$SNP_unique[var_2$variable]

write.csv(var_2, 'SuSiE_out_CHR5_lung.csv', row.names = FALSE)

png('SuSiE_out_CHR5_lung.png', width = 8, height = 4, unit = 'in', res = 300)
susie_plot(fit_2, y = "PIP", add_legend = TRUE, xlab = "SNV")
dev.off()

# Diagnostics
z_scores_2 <- lung$BETA/lung$SE
(lambda_2 <- estimate_s_rss(z_scores_2, LD_w_2, n = unique(lung$N))) # 0.004887072
condz_2 <- kriging_rss(z_scores_2, LD_w_2, n = unique(lung$N))

png('SuSiE_CHR5_LungFunc_diagnostics.png', width = 8, height = 6, unit = 'in', res = 300)
condz_2$plot
dev.off()

# Extract LD matrix for CS SNPs
CS_SNP_2 <- var_2[var_2$cs != -1, 4]
LD_w_2_CS <- matrix(nrow = length(CS_SNP_2), ncol = length(CS_SNP_2))
rownames(LD_w_2_CS) <- CS_SNP_2

for(i in 1:length(CS_SNP_2)){
  snp <- CS_SNP_2[i]
  temp <- LD_local_CHR5_r_newID[LD_local_CHR5_r_newID$SNP_A == snp, c(3,6,7)]
  add <- LD_local_CHR5_r_newID[LD_local_CHR5_r_newID$SNP_B == snp, c(6,3,7)]
  colnames(add) <- c('SNP_A','SNP_B','R')
  temp <- rbind(temp, add)
  LD_w_2_CS[,i] <- temp$R[match(CS_SNP_2, temp$SNP_B)] # returns a vector of the positions of (first) matches of its first argument in its second
  LD_w_2_CS[i,i] <- 1
}
colnames(LD_w_2_CS) <- CS_SNP_2

write.table(LD_w_2_CS, file = "LDmatrix_for_lung_CS.ld", quote = FALSE, sep = '\t',
            col.names = TRUE, row.names = TRUE)

# asthma_20to40
# LD matrix organization
asthma_20to40 <- fread('asthma_20to40_WB_CHR5_overlap.txt')
asthma_20to40_SNP <- asthma_20to40$SNP_unique
nrow(asthma_20to40[!asthma_20to40_SNP %in% all_SNP,]) # 0
LD_w_3 <- matrix(nrow = length(asthma_20to40_SNP), ncol = length(asthma_20to40_SNP))
rownames(LD_w_3) <- asthma_20to40_SNP

for(i in 1:length(asthma_20to40_SNP)){
  snp <- asthma_20to40_SNP[i]
  temp <- LD_local_CHR5_r_newID[LD_local_CHR5_r_newID$SNP_A == snp, c(3,6,7)]
  add <- LD_local_CHR5_r_newID[LD_local_CHR5_r_newID$SNP_B == snp, c(6,3,7)]
  colnames(add) <- c('SNP_A','SNP_B','R')
  temp <- rbind(temp, add)
  LD_w_3[,i] <- temp$R[match(asthma_20to40_SNP, temp$SNP_B)] # returns a vector of the positions of (first) matches of its first argument in its second
  LD_w_3[i,i] <- 1
}
colnames(LD_w_3) <- asthma_20to40_SNP
LD_na_3 <- apply(LD_w_3, 2, function(x){sum(is.na(x))})
print(table(LD_na_3))
# LD_na_3
# 0
# 1964

# SuSiE for asthma_20to40
asthma_20to40_pheno <- read.table(file.path(DATA_DIR, "UKB_whitebritish_asthma_20to40_agesex_pcs_clean"),
                                  header = TRUE, stringsAsFactors = FALSE)

fit_3 <- susie_rss(bhat = asthma_20to40$BETA, shat = asthma_20to40$SE, var_y = var(asthma_20to40_pheno$ASTHMA), n = unique(asthma_20to40$N), 
                   R = LD_w_3, max_iter = 2000, L = 10, estimate_residual_variance = TRUE)
summ_3 <- summary(fit_3)

var_3 <- summ_3$vars
var_3$SNP <- asthma_20to40$SNP_unique[var_3$variable]

write.csv(var_3, 'SuSiE_out_CHR5_asthma_20to40.csv', row.names = FALSE)

png('SuSiE_out_CHR5_asthma_20to40.png', width = 8, height = 4, unit = 'in', res = 300)
susie_plot(fit_3, y = "PIP", add_legend = TRUE, xlab = "SNV")
dev.off()

# Diagnostics
z_scores_3 <- asthma_20to40$BETA/asthma_20to40$SE
(lambda_3 <- estimate_s_rss(z_scores_3, LD_w_3, n = unique(asthma_20to40$N))) # 0.003963608
condz_3 <- kriging_rss(z_scores_3, LD_w_3, n = unique(asthma_20to40$N))

png('SuSiE_CHR5_asthma_20to40_diagnostics.png', width = 8, height = 6, unit = 'in', res = 300)
condz_3$plot
dev.off()

# Extract LD matrix for CS SNPs
CS_SNP_3 <- var_3[var_3$cs != -1, 4]
LD_w_3_CS <- matrix(nrow = length(CS_SNP_3), ncol = length(CS_SNP_3))
rownames(LD_w_3_CS) <- CS_SNP_3

for(i in 1:length(CS_SNP_3)){
  snp <- CS_SNP_3[i]
  temp <- LD_local_CHR5_r_newID[LD_local_CHR5_r_newID$SNP_A == snp, c(3,6,7)]
  add <- LD_local_CHR5_r_newID[LD_local_CHR5_r_newID$SNP_B == snp, c(6,3,7)]
  colnames(add) <- c('SNP_A','SNP_B','R')
  temp <- rbind(temp, add)
  LD_w_3_CS[,i] <- temp$R[match(CS_SNP_3, temp$SNP_B)] # returns a vector of the positions of (first) matches of its first argument in its second
  LD_w_3_CS[i,i] <- 1
}
colnames(LD_w_3_CS) <- CS_SNP_3

write.table(LD_w_3_CS, file = "LDmatrix_for_asthma_20to40_CS.ld", quote = FALSE, sep = '\t',
            col.names = TRUE, row.names = TRUE)

# asthma_GT40
# LD matrix organization
asthma_GT40 <- fread('asthma_GT40_WB_CHR5_overlap.txt')
asthma_GT40_SNP <- asthma_GT40$SNP_unique
nrow(asthma_GT40[!asthma_GT40_SNP %in% all_SNP,]) # 0
LD_w_5 <- matrix(nrow = length(asthma_GT40_SNP), ncol = length(asthma_GT40_SNP))
rownames(LD_w_5) <- asthma_GT40_SNP

for(i in 1:length(asthma_GT40_SNP)){
  snp <- asthma_GT40_SNP[i]
  temp <- LD_local_CHR5_r_newID[LD_local_CHR5_r_newID$SNP_A == snp, c(3,6,7)]
  add <- LD_local_CHR5_r_newID[LD_local_CHR5_r_newID$SNP_B == snp, c(6,3,7)]
  colnames(add) <- c('SNP_A','SNP_B','R')
  temp <- rbind(temp, add)
  LD_w_5[,i] <- temp$R[match(asthma_GT40_SNP, temp$SNP_B)] # returns a vector of the positions of (first) matches of its first argument in its second
  LD_w_5[i,i] <- 1
}
colnames(LD_w_5) <- asthma_GT40_SNP
LD_na_5 <- apply(LD_w_5, 2, function(x){sum(is.na(x))})
print(table(LD_na_5))
# LD_na_5
# 0
# 1967

# SuSiE for asthma_GT40
asthma_GT40_pheno <- read.table(file.path(DATA_DIR, "UKB_whitebritish_asthma_GT40_agesex_pcs_clean"),
                                header = TRUE, stringsAsFactors = FALSE)

fit_5 <- susie_rss(bhat = asthma_GT40$BETA, shat = asthma_GT40$SE, var_y = var(asthma_GT40_pheno$ASTHMA), n = unique(asthma_GT40$N), 
                   R = LD_w_5, max_iter = 2000, L = 10, estimate_residual_variance = TRUE)
summ_5 <- summary(fit_5)

var_5 <- summ_5$vars
var_5$SNP <- asthma_GT40$SNP_unique[var_5$variable]

write.csv(var_5, 'SuSiE_out_CHR5_asthma_GT40.csv', row.names = FALSE)

png('SuSiE_out_CHR5_asthma_GT40.png', width = 8, height = 4, unit = 'in', res = 300)
susie_plot(fit_5, y = "PIP", add_legend = TRUE, xlab = "SNV")
dev.off()

# Diagnostics
z_scores_5 <- asthma_GT40$BETA/asthma_GT40$SE
(lambda_5 <- estimate_s_rss(z_scores_5, LD_w_5, n = unique(asthma_GT40$N))) # 0.004698451
condz_5 <- kriging_rss(z_scores_5, LD_w_5, n = unique(asthma_GT40$N))

png('SuSiE_CHR5_asthma_GT40_diagnostics.png', width = 8, height = 6, unit = 'in', res = 300)
condz_5$plot
dev.off()

# Extract LD matrix for CS SNPs
CS_SNP_5 <- var_5[var_5$cs != -1, 4]
LD_w_5_CS <- matrix(nrow = length(CS_SNP_5), ncol = length(CS_SNP_5))
rownames(LD_w_5_CS) <- CS_SNP_5

for(i in 1:length(CS_SNP_5)){
  snp <- CS_SNP_5[i]
  temp <- LD_local_CHR5_r_newID[LD_local_CHR5_r_newID$SNP_A == snp, c(3,6,7)]
  add <- LD_local_CHR5_r_newID[LD_local_CHR5_r_newID$SNP_B == snp, c(6,3,7)]
  colnames(add) <- c('SNP_A','SNP_B','R')
  temp <- rbind(temp, add)
  LD_w_5_CS[,i] <- temp$R[match(CS_SNP_5, temp$SNP_B)] # returns a vector of the positions of (first) matches of its first argument in its second
  LD_w_5_CS[i,i] <- 1
}
colnames(LD_w_5_CS) <- CS_SNP_5

write.table(LD_w_5_CS, file = "LDmatrix_for_asthma_GT40_CS.ld", quote = FALSE, sep = '\t',
            col.names = TRUE, row.names = TRUE)