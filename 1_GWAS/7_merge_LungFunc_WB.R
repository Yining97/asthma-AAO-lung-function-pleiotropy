# Run this script from the folder containing the per-chromosome regenie step 2 output.

# Read in the data
dat <- NULL
for (i in 1:22) {
  filename <- paste("LungFunc_WB_step2_ukb_imp_chr", i, "_v3.bgen.regenie_FEV1_FVC_RATIO.regenie", sep = "")
  res  <- read.table(filename, header = TRUE, stringsAsFactors = FALSE)
  dat <- rbind(dat, res)
}

# Save the file
write.table(dat, file = "LungFunc_WB_step2_imp.regenie_FEV1_FVC_RATIO.regenie", quote = FALSE, row.names = FALSE, col.names = TRUE)