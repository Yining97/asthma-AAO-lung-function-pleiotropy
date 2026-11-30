library(genio)

# Run this script from the folder containing shared_CHR5_local.bim.
bim <- read_bim("shared_CHR5_local.bim")
bim$id <- paste(bim$chr, bim$pos, bim$alt, bim$ref, sep = "_")

write_bim("shared_CHR5_local_newID.bim", bim)