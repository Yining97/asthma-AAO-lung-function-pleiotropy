# install.packages("data.table")
library(data.table)

# Edit these paths or set them as environment variables before running
DATA_DIR    <- Sys.getenv("DATA_DIR",    "/path/to/data")
RESULTS_DIR <- Sys.getenv("RESULTS_DIR", "/path/to/results")

# 1 Load the data
pheno <- read.table(file.path(DATA_DIR, "UKB_whitebritish_LungFunc_agesex_smoking_clean"),
                    header = TRUE, stringsAsFactors = FALSE)
Lung_ind_PC <- read.table(file.path(DATA_DIR, "pca_LungFunc_WB.evecout"), skip = 1,
                          col.names = c("Lung_ID", "Lung_PC1", "Lung_PC2", "Lung_PC3", "Lung_PC4", "Lung_PC5", "Lung_PC6", "Lung_PC7", "Lung_PC8", "Lung_PC9", "Lung_PC10", 
                                        "Lung_PC11", "Lung_PC12", "Lung_PC13", "Lung_PC14", "Lung_PC15", "Lung_PC16", "Lung_PC17", "Lung_PC18", "Lung_PC19", "Lung_PC20","Lung_status"))

# 2 Generate ID
Lung_ind_PC$Lung_ID <- as.character(Lung_ind_PC$Lung_ID)
Lung_ID <- as.data.frame(strsplit(Lung_ind_PC$Lung_ID, ":"))
Lung_ID <- transpose(Lung_ID)
colnames(Lung_ID) <- c("FID", "Lung_IID")
Lung_ind_PC <- cbind(Lung_ID, Lung_ind_PC)
Lung_ind_PC$FID <- as.integer(Lung_ind_PC$FID)
Lung_ind_PC$Lung_IID <- as.integer(Lung_ind_PC$Lung_IID)

# Check FID & IID
mean(Lung_ind_PC$FID-Lung_ind_PC$Lung_IID)

# 3 Merge the data
# Check # of observations in each data
nrow(pheno); head(pheno)
nrow(Lung_ind_PC); head(Lung_ind_PC)

pheno_Lung_ind_PC <- merge(pheno, Lung_ind_PC, by = "FID")
nrow(pheno_Lung_ind_PC); head(pheno_Lung_ind_PC)

write.table(pheno_Lung_ind_PC, file = file.path(RESULTS_DIR, "UKB_whitebritish_LungFunc_agesex_smoking_pcs_clean"),
            quote = FALSE, row.names = FALSE, col.names = TRUE)

