# Load the library
# install.packages("ggplot2")
# install.packages("data.table")
# install.packages("gridExtra")
library(ggplot2)
library(data.table)
library(gridExtra)

# Run this script from the folder containing the smartpca output files.

# Read in data
filename <- "pca_LungFunc_WB.evecout"
eigenval <- read.table(filename, comment.char = "", nrow = 1)
eigenval <- eigenval[,2:21]
eigenval <- transpose(eigenval)
colnames(eigenval) <- "eigenval"
eigenval$PC <- seq(1,20,1)
eigenval$proportion <- eigenval$eigenval/sum(eigenval$eigenval)
eigenval$cumulative <- cumsum(eigenval$eigenval)/sum(eigenval$eigenval)
eigenval

# Generate the scree plot
propplot <- qplot(PC, proportion, data = eigenval) + 
  geom_line() + 
  xlab("Principal Component") + 
  ylab("Proportion") +
  ggtitle("Scree Plot for LungFunc among WB") +
  ylim(0, 1) +
  scale_x_discrete(limits = factor(1:length(eigenval$proportion)))

cumplot <- qplot(PC, cumulative, data = eigenval) + 
  geom_line() + 
  xlab("Principal Component") + 
  ylab("Cumulative") +
  ggtitle("Cumulative Proportion for LungFunc among WB") +
  ylim(0, 1) +
  scale_x_discrete(limits = factor(1:length(eigenval$proportion)))

png('LungFunc_screeplot_WB.png', width = 8, height = 4, unit = 'in', res = 300)
grid.arrange(propplot, cumplot, nrow = 1)
dev.off()