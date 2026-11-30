# Run this script from the folder containing CHR5_local_LDmatrix_r_newID.ld.
# Edit this path or set it as an environment variable before running.
DATA_DIR <- Sys.getenv("DATA_DIR", "/path/to/data")

library(data.table)
library(dplyr)
library(tidyr)
library(mvsusieR)

# Load the LD matrix
LD_local_CHR5_r_newID <- fread('CHR5_local_LDmatrix_r_newID.ld')
# Q1: union or overlap of individuals for LD?
# Either way sample size is large

# Load the sumstats
asthma_LT20 <- fread(file.path(DATA_DIR, "asthma_LT20_WB_CHR5_overlap.txt"))
asthma_20to40 <- fread(file.path(DATA_DIR, "asthma_20to40_WB_CHR5_overlap.txt"))
asthma_GT40 <- fread(file.path(DATA_DIR, "asthma_GT40_WB_CHR5_overlap.txt"))
lung <- fread(file.path(DATA_DIR, "LungFunc_WB_CHR5_overlap.txt"))
asthma_LT20$Z <- asthma_LT20$BETA/asthma_LT20$SE
asthma_20to40$Z <- asthma_20to40$BETA/asthma_20to40$SE
asthma_GT40$Z <- asthma_GT40$BETA/asthma_GT40$SE
lung$Z <- lung$BETA/lung$SE

# Extract LD matrix
SNP_list_1 <- intersect(asthma_LT20$SNP_unique, asthma_20to40$SNP_unique)
SNP_list_2 <- intersect(SNP_list_1, asthma_GT40$SNP_unique)
SNP_list <- intersect(SNP_list_2, lung$SNP_unique)
print(length(SNP_list)) # 1961

LD_w <- matrix(nrow = length(SNP_list), ncol = length(SNP_list))
rownames(LD_w) <- SNP_list

for(i in 1:length(SNP_list)){
  snp <- SNP_list[i]
  temp <- LD_local_CHR5_r_newID[LD_local_CHR5_r_newID$SNP_A == snp, c(3,6,7)]
  add <- LD_local_CHR5_r_newID[LD_local_CHR5_r_newID$SNP_B == snp, c(6,3,7)]
  colnames(add) <- c('SNP_A','SNP_B','R')
  temp <- rbind(temp, add)
  LD_w[,i] <- temp$R[match(SNP_list, temp$SNP_B)] # returns a vector of the positions of (first) matches of its first argument in its second
  LD_w[i,i] <- 1
}
colnames(LD_w) <- SNP_list
LD_na <- apply(LD_w, 2, function(x){sum(is.na(x))})
print(table(LD_na))
# LD_na
# 0 
# 1961

# Combine sumstats
bi <- inner_join(asthma_LT20, asthma_20to40, by = "SNP_unique") %>% 
  select(SNP_unique, CHROM.x, GENPOS.x, SNP.x, Z.x, Z.y) %>% 
  rename(CHROM = CHROM.x, GENPOS = GENPOS.x, SNP = SNP.x, asthma_LT20 = Z.x, asthma_20to40 = Z.y) %>% drop_na()

tri <- inner_join(bi, asthma_GT40, by = "SNP_unique") %>% 
  select(SNP_unique, CHROM.x, GENPOS.x, SNP.x, asthma_LT20, asthma_20to40, Z) %>% 
  rename(CHROM = CHROM.x, GENPOS = GENPOS.x, SNP = SNP.x, asthma_GT40 = Z) %>% drop_na()

quad <- inner_join(tri, lung, by = "SNP_unique") %>% 
  select(SNP_unique, CHROM.x, GENPOS.x, SNP.x, asthma_LT20, asthma_20to40, asthma_GT40, Z) %>% 
  rename(CHROM = CHROM.x, GENPOS = GENPOS.x, SNP = SNP.x, lung = Z) %>% drop_na()

# Set the prior
m1 <- matrix(0,4,4);m1[1,1] <- 1
m2 <- matrix(0,4,4);m2[2,2] <- 1
m3 <- matrix(0,4,4);m3[3,3] <- 1
m4 <- matrix(0,4,4);m4[4,4] <- 1
m5 <- matrix(0,4,4);m5[1,1] <- 1;m5[2,2] <- 1
m6 <- matrix(0,4,4);m6[1,1] <- 1;m6[3,3] <- 1
m7 <- matrix(0,4,4);m7[1,1] <- 1;m7[4,4] <- 1
m8 <- matrix(0,4,4);m8[2,2] <- 1;m8[3,3] <- 1
m9 <- matrix(0,4,4);m9[2,2] <- 1;m9[4,4] <- 1
m10 <- matrix(0,4,4);m10[3,3] <- 1;m10[4,4] <- 1
m11 <- diag(4);m11[1,1] <- 0
m12 <- diag(4);m12[2,2] <- 0
m13 <- diag(4);m13[3,3] <- 0
m14 <- diag(4);m14[4,4] <- 0

mixture_prior_quad <- list(weight = rep(1/15, 15), matrices = list(diag(4),m1,m2,m3,m4,m5,m6,m7,m8,m9,m10,m11,m12,m13,m14))
prior_quad <- create_mixture_prior(mixture_prior = mixture_prior_quad, max_mixture_len = -1)

# mvSuSiE
set.seed(319)
Z_matrix <- quad %>% select(asthma_LT20, asthma_20to40, asthma_GT40, lung) %>% as.matrix()

asthma_LT20_pheno <- read.table(file.path(DATA_DIR, "UKB_whitebritish_asthma_LT20_agesex_pcs_clean"),
                                header = TRUE, stringsAsFactors = FALSE)
asthma_20to40_pheno <- read.table(file.path(DATA_DIR, "UKB_whitebritish_asthma_20to40_agesex_pcs_clean"),
                                  header = TRUE, stringsAsFactors = FALSE)
asthma_GT40_pheno <- read.table(file.path(DATA_DIR, "UKB_whitebritish_asthma_GT40_agesex_pcs_clean"),
                                header = TRUE, stringsAsFactors = FALSE)
lung_pheno <- read.table(file.path(DATA_DIR, "UKB_whitebritish_LungFunc_agesex_smoking_pcs_clean"),
                         header = TRUE, stringsAsFactors = FALSE)

asthma_LT20_pheno_sub <- asthma_LT20_pheno[,c(1,5)]
asthma_20to40_pheno_sub <- asthma_20to40_pheno[,c(1,5)]
asthma_GT40_pheno_sub <- asthma_GT40_pheno[,c(1,5)]
lung_pheno_sub <- lung_pheno[,c(1,9)]

# Extract insignificant SNPs with Z<2 as correlation
asthma_LT20_sub <- asthma_LT20 %>% filter(Z<2 & Z>-2 & P>0.05)
asthma_20to40_sub <- asthma_20to40 %>% filter(Z<2 & Z>-2 & P>0.05)
asthma_LT20_20to40_overlap <- merge(asthma_LT20_sub, asthma_20to40_sub, by = "SNP_unique")
asthma_LT20_20to40_cor <- cor(asthma_LT20_20to40_overlap$Z.x, asthma_LT20_20to40_overlap$Z.y, method = "pearson")

# Extract insignificant SNPs with Z<2 as correlation
asthma_LT20_sub <- asthma_LT20 %>% filter(Z<2 & Z>-2 & P>0.05)
asthma_GT40_sub <- asthma_GT40 %>% filter(Z<2 & Z>-2 & P>0.05)
asthma_LT20_GT40_overlap <- merge(asthma_LT20_sub, asthma_GT40_sub, by = "SNP_unique")
asthma_LT20_GT40_cor <- cor(asthma_LT20_GT40_overlap$Z.x, asthma_LT20_GT40_overlap$Z.y, method = "pearson")

asthma_LT20_lung_overlap <- merge(asthma_LT20_pheno_sub, lung_pheno_sub, by = "FID")
asthma_LT20_lung_cor <- cor(asthma_LT20_lung_overlap$ASTHMA, asthma_LT20_lung_overlap$FEV1_FVC_RATIO, method = "pearson")

# Extract insignificant SNPs with Z<2 as correlation
asthma_20to40_sub <- asthma_20to40 %>% filter(Z<2 & Z>-2 & P>0.05)
asthma_GT40_sub <- asthma_GT40 %>% filter(Z<2 & Z>-2 & P>0.05)
asthma_20to40_GT40_overlap <- merge(asthma_20to40_sub, asthma_GT40_sub, by = "SNP_unique")
asthma_20to40_GT40_cor <- cor(asthma_20to40_GT40_overlap$Z.x, asthma_20to40_GT40_overlap$Z.y, method = "pearson")

asthma_20to40_lung_overlap <- merge(asthma_20to40_pheno_sub, lung_pheno_sub, by = "FID")
asthma_20to40_lung_cor <- cor(asthma_20to40_lung_overlap$ASTHMA, asthma_20to40_lung_overlap$FEV1_FVC_RATIO, method = "pearson")

asthma_GT40_lung_overlap <- merge(asthma_GT40_pheno_sub, lung_pheno_sub, by = "FID")
asthma_GT40_lung_cor <- cor(asthma_GT40_lung_overlap$ASTHMA, asthma_GT40_lung_overlap$FEV1_FVC_RATIO, method = "pearson")

phecor_mat <- matrix(1,4,4)
phecor_mat[1,2] <- asthma_LT20_20to40_cor
phecor_mat[2,1] <- asthma_LT20_20to40_cor
phecor_mat[1,3] <- asthma_LT20_GT40_cor
phecor_mat[3,1] <- asthma_LT20_GT40_cor
phecor_mat[1,4] <- asthma_LT20_lung_cor
phecor_mat[4,1] <- asthma_LT20_lung_cor
phecor_mat[2,3] <- asthma_20to40_GT40_cor
phecor_mat[3,2] <- asthma_20to40_GT40_cor
phecor_mat[2,4] <- asthma_20to40_lung_cor
phecor_mat[4,2] <- asthma_20to40_lung_cor
phecor_mat[3,4] <- asthma_GT40_lung_cor
phecor_mat[4,3] <- asthma_GT40_lung_cor
# Q2: The diagonal of simdata$par$V is not 1 (input not z-score and independent)

fit0 <- mvsusie_rss(Z = Z_matrix, N = 296700, R = LD_w, L = 10, prior_variance = prior_quad, verbosity = 2)

fit1 <- mvsusie_rss(Z = Z_matrix, N = 296700, R = LD_w, L = 10, prior_variance = prior_quad, 
                   residual_variance = phecor_mat, verbosity = 2)

# Set residual variance = phenotype correlation when using z-scores and LD as input, otherwise covariance
# WARNING: providing the sample size (N), or even a rough estimate of N, is highly recommended
# Without N, the implicit assumption is N is large (Inf) and the effect sizes are small (close to zero)
# Give a rough estimate of N is fine (average) to make sure the asymptotic property holds

# Post-processing
fit0$sets
susieR::get_cs_correlation(fit0, LD_w)
fit1$sets
susieR::get_cs_correlation(fit1, LD_w)

# library(devtools)
# install_github("Yining97/mvsusieR")
mvsusie_plot(fit0, chr = 5, add_cs = TRUE, sentinel_only = FALSE, conditional_effect = TRUE)
mvsusie_plot(fit1, chr = 5, add_cs = TRUE, sentinel_only = FALSE, conditional_effect = TRUE, xlab = "SNV", x_breaks = seq(0, length(fit1$variable_names), 500))

# Variables matching
# 1 Check if variables contained in the uni-variate CS are captured by the multi-variate CS
# 2 Check if there are new variables which have not been identified before are now captured by the multi-variate CS
# 3 Match the variables in the multi-variate CS with the uni-variate fine-mapping result to check what PIP these variables are associated with in each phenotype