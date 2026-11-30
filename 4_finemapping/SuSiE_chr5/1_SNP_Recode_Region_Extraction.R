library(dplyr)

# Edit these paths or set them as environment variables before running
DATA_DIR    <- Sys.getenv("DATA_DIR",    "/path/to/data")
RESULTS_DIR <- Sys.getenv("RESULTS_DIR", "/path/to/results")

# Read the summary statistics
asthma_LT20 <- read.table(file.path(DATA_DIR, "asthma_LT20_WB_step2_imp.regenie_ASTHMA.regenie"),
                          header = TRUE, stringsAsFactors = FALSE)
asthma_20to40 <- read.table(file.path(DATA_DIR, "asthma_20to40_WB_step2_imp.regenie_ASTHMA.regenie"),
                            header = TRUE, stringsAsFactors = FALSE)
asthma_GT40 <- read.table(file.path(DATA_DIR, "asthma_GT40_WB_step2_imp.regenie_ASTHMA.regenie"),
                          header = TRUE, stringsAsFactors = FALSE)
lung <- read.table(file.path(DATA_DIR, "LungFunc_WB_step2_imp.regenie_FEV1_FVC_RATIO.regenie"),
                   header = TRUE, stringsAsFactors = FALSE)

# Add the p-value
asthma_LT20$P <- 10^(-asthma_LT20$LOG10P)
asthma_20to40$P <- 10^(-asthma_20to40$LOG10P)
asthma_GT40$P <- 10^(-asthma_GT40$LOG10P)
lung$P <- 10^(-lung$LOG10P)

# Rename the columns
colnames(asthma_LT20) <- c("CHROM", "GENPOS", "SNP", "ALLELE0", "ALLELE1", "A1FREQ", "INFO", "N", "TEST", "BETA", "SE", "CHISQ", "LOG10P", "EXTRA", "P")
colnames(asthma_20to40) <- c("CHROM", "GENPOS", "SNP", "ALLELE0", "ALLELE1", "A1FREQ", "INFO", "N", "TEST", "BETA", "SE", "CHISQ", "LOG10P", "EXTRA", "P")
colnames(asthma_GT40) <- c("CHROM", "GENPOS", "SNP", "ALLELE0", "ALLELE1", "A1FREQ", "INFO", "N", "TEST", "BETA", "SE", "CHISQ", "LOG10P", "EXTRA", "P")
colnames(lung) <- c("CHROM", "GENPOS", "SNP", "ALLELE0", "ALLELE1", "A1FREQ", "INFO", "N", "TEST", "BETA", "SE", "CHISQ", "LOG10P", "EXTRA", "P")

# Extract the region
asthma_LT20_sub <- asthma_LT20 %>% filter(CHROM == 5 & GENPOS >= 131402400 & GENPOS <= 131834000)
asthma_20to40_sub <- asthma_20to40 %>% filter(CHROM == 5 & GENPOS >= 131402400 & GENPOS <= 131834000)
asthma_GT40_sub <- asthma_GT40 %>% filter(CHROM == 5 & GENPOS >= 131402400 & GENPOS <= 131834000)
lung_sub <- lung %>% filter(CHROM == 5 & GENPOS >= 131402400 & GENPOS <= 131834000)

# Recode the SNPs
asthma_LT20_sub$SNP_unique <- paste(asthma_LT20_sub$CHROM, asthma_LT20_sub$GENPOS, asthma_LT20_sub$ALLELE0, asthma_LT20_sub$ALLELE1, sep = '_')
asthma_20to40_sub$SNP_unique <- paste(asthma_20to40_sub$CHROM, asthma_20to40_sub$GENPOS, asthma_20to40_sub$ALLELE0, asthma_20to40_sub$ALLELE1, sep = '_')
asthma_GT40_sub$SNP_unique <- paste(asthma_GT40_sub$CHROM, asthma_GT40_sub$GENPOS, asthma_GT40_sub$ALLELE0, asthma_GT40_sub$ALLELE1, sep = '_')
lung_sub$SNP_unique <- paste(lung_sub$CHROM, lung_sub$GENPOS, lung_sub$ALLELE0, lung_sub$ALLELE1, sep = '_')
# Use ALLELE0 as the alternative allele to change the default setting of 'ref-last' in REGENIE
asthma_LT20_sub <- asthma_LT20_sub[,c(16, 1:15)]
asthma_20to40_sub <- asthma_20to40_sub[,c(16, 1:15)]
asthma_GT40_sub <- asthma_GT40_sub[,c(16, 1:15)]
lung_sub <- lung_sub[,c(16, 1:15)]

# Save the data
write.table(asthma_LT20_sub, file = file.path(RESULTS_DIR, "asthma_LT20_WB_CHR5_overlap.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
write.table(asthma_20to40_sub, file = file.path(RESULTS_DIR, "asthma_20to40_WB_CHR5_overlap.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
write.table(asthma_GT40_sub, file = file.path(RESULTS_DIR, "asthma_GT40_WB_CHR5_overlap.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
write.table(lung_sub, file = file.path(RESULTS_DIR, "LungFunc_WB_CHR5_overlap.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
