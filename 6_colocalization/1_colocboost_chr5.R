# devtools::install_github("xueweic/colocboost")
library(data.table)
library(dplyr)
library(colocboost)

# Edit these paths or set them as environment variables before running
DATA_DIR    <- Sys.getenv("DATA_DIR",    "/path/to/data")
RESULTS_DIR <- Sys.getenv("RESULTS_DIR", "/path/to/results")

# Load the LD matrix
LD_local_CHR5_r_newID <- fread(file.path(DATA_DIR, "CHR5_local_LDmatrix_r_newID.ld"))
all_SNP <- unique(union(LD_local_CHR5_r_newID$SNP_A, LD_local_CHR5_r_newID$SNP_B))
print(length(all_SNP)) # 7699

# LD matrix organization
LD_w <- matrix(nrow = length(all_SNP), ncol = length(all_SNP))

for(i in 1:length(all_SNP)){
  snp <- all_SNP[i]
  temp <- LD_local_CHR5_r_newID[LD_local_CHR5_r_newID$SNP_A == snp, c(3,6,7)]
  add <- LD_local_CHR5_r_newID[LD_local_CHR5_r_newID$SNP_B == snp, c(6,3,7)]
  colnames(add) <- c('SNP_A','SNP_B','R')
  temp <- rbind(temp, add)
  LD_w[,i] <- temp$R[match(all_SNP, temp$SNP_B)] # returns a vector of the positions of (first) matches of its first argument in its second
  LD_w[i,i] <- 1
}
rownames(LD_w) <- tolower(all_SNP)
colnames(LD_w) <- tolower(all_SNP)
LD_na <- apply(LD_w, 2, function(x){sum(is.na(x))})
print(table(LD_na))
# Some NAs between different pairs 
LD_w[which(is.na(LD_w))] <- 0

# Load summary statisticså
# asthma_LT20, asthma_20to40, asthma_GT40, LungFunc, SLC22A5_lung, SLC22A5_blood, SLC22A5_fibro, SLC22A5_skinne, SLC22A5_skin, SLC22A5_spleen, PDLIM4_skin, AC116366.6_blood
asthma_LT20 <- fread(file.path(DATA_DIR, "asthma_LT20_WB_CHR5_overlap.txt"))
asthma_20to40 <- fread(file.path(DATA_DIR, "asthma_20to40_WB_CHR5_overlap.txt"))
asthma_GT40 <- fread(file.path(DATA_DIR, "asthma_GT40_WB_CHR5_overlap.txt"))
lung <- fread(file.path(DATA_DIR, "LungFunc_WB_CHR5_overlap.txt"))
asthma_LT20$SNP_unique <- tolower(asthma_LT20$SNP_unique)
asthma_20to40$SNP_unique <- tolower(asthma_20to40$SNP_unique)
asthma_GT40$SNP_unique <- tolower(asthma_GT40$SNP_unique)
lung$SNP_unique <- tolower(lung$SNP_unique)

SLC22A5_lung <- read.table(file.path(DATA_DIR, "SLC22A5_lung_allpairs_forMR.txt"),
                              header = TRUE, stringsAsFactors = FALSE)
SLC22A5_blood <- read.table(file.path(DATA_DIR, "SLC22A5_blood_allpairs_forMR.txt"),
                               header = TRUE, stringsAsFactors = FALSE)
SLC22A5_fibro <- read.table(file.path(DATA_DIR, "SLC22A5_fibro_allpairs_forMR.txt"),
                          header = TRUE, stringsAsFactors = FALSE)
SLC22A5_skinne <- read.table(file.path(DATA_DIR, "SLC22A5_skinne_allpairs_forMR.txt"),
                           header = TRUE, stringsAsFactors = FALSE)
SLC22A5_skin <- read.table(file.path(DATA_DIR, "SLC22A5_skin_allpairs_forMR.txt"),
                           header = TRUE, stringsAsFactors = FALSE)
SLC22A5_spleen <- read.table(file.path(DATA_DIR, "SLC22A5_spleen_allpairs_forMR.txt"),
                            header = TRUE, stringsAsFactors = FALSE)
PDLIM4_skin <- read.table(file.path(DATA_DIR, "PDLIM4_skin_allpairs_forMR.txt"),
                          header = TRUE, stringsAsFactors = FALSE)
AC116366.6_blood <- read.table(file.path(DATA_DIR, "AC116366.6_blood_allpairs_forMR.txt"),
                               header = TRUE, stringsAsFactors = FALSE)

# Subset the sumstats (5_131402450_g_a:5_131833599_t_c)
SLC22A5_lung_sub <- SLC22A5_lung %>% slice(which(id_hg19 == "5_131402450_g_a"):which(id_hg19 == "5_131833599_t_c"))
SLC22A5_blood_sub <- SLC22A5_blood %>% slice(which(id_hg19 == "5_131402450_g_a"):which(id_hg19 == "5_131833599_t_c"))
SLC22A5_fibro_sub <- SLC22A5_fibro %>% slice(which(id_hg19 == "5_131402450_g_a"):which(id_hg19 == "5_131833599_t_c"))
SLC22A5_skinne_sub <- SLC22A5_skinne %>% slice(which(id_hg19 == "5_131402450_g_a"):which(id_hg19 == "5_131833599_t_c"))
SLC22A5_skin_sub <- SLC22A5_skin %>% slice(which(id_hg19 == "5_131402450_g_a"):which(id_hg19 == "5_131833599_t_c"))
SLC22A5_spleen_sub <- SLC22A5_spleen %>% slice(which(id_hg19 == "5_131402450_g_a"):which(id_hg19 == "5_131833599_t_c"))
PDLIM4_skin_sub <- PDLIM4_skin %>% slice(which(id_hg19 == "5_131402450_g_a"):which(id_hg19 == "5_131833599_t_c"))
AC116366.6_blood_sub <- AC116366.6_blood %>% slice(which(id_hg19 == "5_131402450_g_a"):which(id_hg19 == "5_131833599_t_c"))

# Check SNPs in sumstats
setdiff(SLC22A5_lung_sub$id_hg19, tolower(all_SNP))
setdiff(SLC22A5_blood_sub$id_hg19, tolower(all_SNP))
setdiff(SLC22A5_fibro_sub$id_hg19, tolower(all_SNP))
setdiff(SLC22A5_skinne_sub$id_hg19, tolower(all_SNP))
setdiff(SLC22A5_skin_sub$id_hg19, tolower(all_SNP))
setdiff(SLC22A5_spleen_sub$id_hg19, tolower(all_SNP))
setdiff(PDLIM4_skin_sub$id_hg19, tolower(all_SNP))
setdiff(AC116366.6_blood_sub$id_hg19, tolower(all_SNP))

ex_ls <- setdiff(SLC22A5_lung_sub$id_hg19, tolower(all_SNP))
SLC22A5_lung_sub_ex <- SLC22A5_lung_sub[!SLC22A5_lung_sub$id_hg19 %in% ex_ls, ]
SLC22A5_blood_sub_ex <- SLC22A5_blood_sub[!SLC22A5_blood_sub$id_hg19 %in% ex_ls, ]
SLC22A5_fibro_sub_ex <- SLC22A5_fibro_sub[!SLC22A5_fibro_sub$id_hg19 %in% ex_ls, ]
SLC22A5_skinne_sub_ex <- SLC22A5_skinne_sub[!SLC22A5_skinne_sub$id_hg19 %in% ex_ls, ]
SLC22A5_skin_sub_ex <- SLC22A5_skin_sub[!SLC22A5_skin_sub$id_hg19 %in% ex_ls, ]
SLC22A5_spleen_sub_ex <- SLC22A5_spleen_sub[!SLC22A5_spleen_sub$id_hg19 %in% ex_ls, ]
PDLIM4_skin_sub_ex <- PDLIM4_skin_sub[!PDLIM4_skin_sub$id_hg19 %in% ex_ls, ]
AC116366.6_blood_sub_ex <- AC116366.6_blood_sub[!AC116366.6_blood_sub$id_hg19 %in% ex_ls, ]

# Input for colocboost
sumstat_SLC22A5_lung <- SLC22A5_lung_sub_ex %>% select(id_hg19, slope, slope_se, sample_size) %>% rename(variant = id_hg19,
                                                                                                         beta = slope,
                                                                                                         sebeta = slope_se, 
                                                                                                         n = sample_size)
sumstat_SLC22A5_blood <- SLC22A5_blood_sub_ex %>% select(id_hg19, slope, slope_se, sample_size) %>% rename(variant = id_hg19,
                                                                                                           beta = slope,
                                                                                                           sebeta = slope_se, 
                                                                                                           n = sample_size)
sumstat_SLC22A5_fibro <- SLC22A5_fibro_sub_ex %>% select(id_hg19, slope, slope_se, sample_size) %>% rename(variant = id_hg19,
                                                                                                           beta = slope,
                                                                                                           sebeta = slope_se, 
                                                                                                           n = sample_size)
sumstat_SLC22A5_skinne <- SLC22A5_skinne_sub_ex %>% select(id_hg19, slope, slope_se, sample_size) %>% rename(variant = id_hg19,
                                                                                                             beta = slope,
                                                                                                             sebeta = slope_se, 
                                                                                                             n = sample_size)
sumstat_SLC22A5_skin <- SLC22A5_skin_sub_ex %>% select(id_hg19, slope, slope_se, sample_size) %>% rename(variant = id_hg19,
                                                                                                         beta = slope,
                                                                                                         sebeta = slope_se, 
                                                                                                         n = sample_size)
sumstat_SLC22A5_spleen <- SLC22A5_spleen_sub_ex %>% select(id_hg19, slope, slope_se, sample_size) %>% rename(variant = id_hg19,
                                                                                                             beta = slope,
                                                                                                             sebeta = slope_se, 
                                                                                                             n = sample_size)
sumstat_PDLIM4_skin <- PDLIM4_skin_sub_ex %>% select(id_hg19, slope, slope_se, sample_size) %>% rename(variant = id_hg19,
                                                                                                       beta = slope,
                                                                                                       sebeta = slope_se, 
                                                                                                       n = sample_size)
sumstat_AC116366.6_blood <- AC116366.6_blood_sub_ex %>% select(id_hg19, slope, slope_se, sample_size) %>% rename(variant = id_hg19,
                                                                                                                 beta = slope,
                                                                                                                 sebeta = slope_se, 
                                                                                                                 n = sample_size)
sumstat_asthma_LT20 <- asthma_LT20 %>% select(SNP_unique, BETA, SE, N) %>% rename(variant = SNP_unique,
                                                                                  beta = BETA,
                                                                                  sebeta = SE, 
                                                                                  n = N)
sumstat_asthma_20to40 <- asthma_20to40 %>% select(SNP_unique, BETA, SE, N) %>% rename(variant = SNP_unique,
                                                                                      beta = BETA,
                                                                                      sebeta = SE, 
                                                                                      n = N)
sumstat_asthma_GT40 <- asthma_GT40 %>% select(SNP_unique, BETA, SE, N) %>% rename(variant = SNP_unique,
                                                                                  beta = BETA,
                                                                                  sebeta = SE, 
                                                                                  n = N)
sumstat_LungFunc <- lung %>% select(SNP_unique, BETA, SE, N) %>% rename(variant = SNP_unique,
                                                                        beta = BETA,
                                                                        sebeta = SE, 
                                                                        n = N)

sumstat_1 <- list(sumstat_SLC22A5_lung, sumstat_SLC22A5_blood, sumstat_SLC22A5_fibro, sumstat_SLC22A5_skinne, sumstat_SLC22A5_skin, sumstat_SLC22A5_spleen, 
                  sumstat_PDLIM4_skin, sumstat_AC116366.6_blood, sumstat_asthma_LT20, sumstat_asthma_20to40, sumstat_asthma_GT40, sumstat_LungFunc)
sumstat_2 <- list(sumstat_SLC22A5_lung, sumstat_SLC22A5_blood, sumstat_SLC22A5_fibro, sumstat_SLC22A5_skinne, sumstat_SLC22A5_skin, sumstat_SLC22A5_spleen, 
                  sumstat_PDLIM4_skin, sumstat_AC116366.6_blood, sumstat_asthma_LT20)
sumstat_3 <- list(sumstat_SLC22A5_lung, sumstat_SLC22A5_blood, sumstat_SLC22A5_fibro, sumstat_SLC22A5_skinne, sumstat_SLC22A5_skin, sumstat_SLC22A5_spleen, 
                  sumstat_PDLIM4_skin, sumstat_AC116366.6_blood, sumstat_asthma_20to40)
sumstat_4 <- list(sumstat_SLC22A5_lung, sumstat_SLC22A5_blood, sumstat_SLC22A5_fibro, sumstat_SLC22A5_skinne, sumstat_SLC22A5_skin, sumstat_SLC22A5_spleen, 
                  sumstat_PDLIM4_skin, sumstat_AC116366.6_blood, sumstat_asthma_GT40)
sumstat_5 <- list(sumstat_SLC22A5_lung, sumstat_SLC22A5_blood, sumstat_SLC22A5_fibro, sumstat_SLC22A5_skinne, sumstat_SLC22A5_skin, sumstat_SLC22A5_spleen, 
                  sumstat_PDLIM4_skin, sumstat_AC116366.6_blood, sumstat_LungFunc)

# ColocBoost
res_1 <- colocboost(sumstat = sumstat_1, LD = LD_w, focal_outcome_variables = FALSE)
colocboost_plot(res_1, plot_focal_only = FALSE)
res_1$cos_details$cos$cos_index

# asthma_LT20
res_2 <- colocboost(sumstat = sumstat_2, LD = LD_w, focal_outcome_idx = 9)
res_2$data_info$outcome_info$outcome_names <- c('SLC22A5 (lung)', 'SLC22A5 (blood)', 'SLC22A5 (fibro)', 'SLC22A5 (skin_ne)', 'SLC22A5 (skin)', 'SLC22A5 (spleen)', 
                                                'PDLIM4 (skin)', 'AC116366.6 (blood)', 'asthma LT20')
which(res_2$data_info$variables == "5_131788334_c_a") # 1698

colocboost_plot(res_2, plot_focal_only = FALSE, plot_all_outcome = TRUE, show_cos_to_uncoloc = TRUE, show_cos_to_uncoloc_idx = 2, 
                outcome_legend_size = 1.2, lab_style = c(1.5, 1), axis_style = c(1.5, 1), title_style = c(2, 2),)
# add_highlight = TRUE, add_highlight_idx = 1698, add_highlight_style = "star"
res_2$cos_details$cos$cos_index
# No colocalization with focal outcomes

# asthma_20to40
res_3 <- colocboost(sumstat = sumstat_3, LD = LD_w, focal_outcome_idx = 9)
res_3$data_info$outcome_info$outcome_names <- c('SLC22A5 (lung)', 'SLC22A5 (blood)', 'SLC22A5 (fibro)', 'SLC22A5 (skin_ne)', 'SLC22A5 (skin)', 'SLC22A5 (spleen)', 
                                                'PDLIM4 (skin)', 'AC116366.6 (blood)', 'asthma 20-40')
which(res_3$data_info$variables == "5_131788334_c_a") # 1697

colocboost_plot(res_3, plot_focal_only = FALSE, plot_all_outcome = TRUE, show_cos_to_uncoloc = TRUE, show_cos_to_uncoloc_idx = 2, 
                outcome_legend_size = 1.2, lab_style = c(1.5, 1), axis_style = c(1.5, 1), title_style = c(2, 2),)
res_3$cos_details$cos$cos_index
# No colocalization with focal outcomes

# asthma_GT40
res_4 <- colocboost(sumstat = sumstat_4, LD = LD_w, focal_outcome_idx = 9)
res_4$data_info$outcome_info$outcome_names <- c('SLC22A5 (lung)', 'SLC22A5 (blood)', 'SLC22A5 (fibro)', 'SLC22A5 (skin_ne)', 'SLC22A5 (skin)', 'SLC22A5 (spleen)', 
                                                'PDLIM4 (skin)', 'AC116366.6 (blood)', 'asthma GT40')
which(res_4$data_info$variables == "5_131788334_c_a") # 1700

colocboost_plot(res_4, plot_focal_only = FALSE, plot_all_outcome = TRUE, show_cos_to_uncoloc = TRUE, show_cos_to_uncoloc_idx = 2, 
                outcome_legend_size = 1.2, lab_style = c(1.5, 1), axis_style = c(1.5, 1), title_style = c(2, 2),)
res_4$cos_details$cos$cos_index # cos2:y1_y2_y3_y4_y5_y6_y7_y8_y9

# LungFunc
res_5 <- colocboost(sumstat = sumstat_5, LD = LD_w, focal_outcome_idx = 9)
res_5$data_info$outcome_info$outcome_names <- c('SLC22A5 (lung)', 'SLC22A5 (blood)', 'SLC22A5 (fibro)', 'SLC22A5 (skin_ne)', 'SLC22A5 (skin)', 'SLC22A5 (spleen)', 
                                                'PDLIM4 (skin)', 'AC116366.6 (blood)', 'Lung Function')
which(res_5$data_info$variables == "5_131788334_c_a") # 1698

colocboost_plot(res_5, plot_focal_only = FALSE, plot_all_outcome = TRUE, show_cos_to_uncoloc = TRUE, show_cos_to_uncoloc_idx = 2, 
                outcome_legend_size = 1.2, lab_style = c(1.5, 1), axis_style = c(1.5, 1), title_style = c(2, 2),)
res_5$cos_details$cos$cos_index # cos2:y1_y2_y3_y4_y5_y6_y7_y8_y9

save.image(file.path(RESULTS_DIR, "chr5_cb.RData"))



