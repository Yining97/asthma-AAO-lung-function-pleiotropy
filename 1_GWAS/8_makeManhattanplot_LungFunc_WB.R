#!/usr/bin/env Rscript


# Step 1. Load qqman R Package

	library("qqman")

# Step 2. Set a working directory. 

# Simply type in the path to your work directory here.
	# This will help R know where to look for files you wish to read in and where to store files it creates for you.

	# Run this script from the folder containing the merged regenie output.


# Step 3. Read in the PLINK GWAS results file

# First we assign the name of the PLINK results file to an R object called filename. 
	# To do so, type in the name of the results file along with its extension (e.g.: .assoc, .assoc.logistic) 

	filename <- "LungFunc_WB_step2_imp.regenie_FEV1_FVC_RATIO.regenie"

# Next we read in the file by using the read.table() function built into base R. 
	# We will ask read.table() to store the PLINK results file into an object named results.table.
	# Note that the read.table() function has options that you can set to accommodate features of your textfile.
		# For example, I used header = TRUE because our PLINK file has a header. 
		# No need for you to play with this today, but if you ever needed to work with text files with different features:
			# you may refer to the R documentation (online) for more information on the read.table() function. 

	results.table  <- read.table(filename, header = TRUE, stringsAsFactors = FALSE)


# Next let's check that the results file was read in correctly. 
        # To do this, we need to ask R to display a preview of our file.
        # For this purpose, we will use the head() function built into base R. 
        # The head() function will print the first 6 lines of the file to the screen.

        head(results.table)


# Step 4.  Subset the PLINK results file

# WARNING: This is only necessssary when your results file is a Regression Results file (i.e., .assoc.linear or .assoc.logistic).
	# Recall that the regression file has a column called "TEST" that serves as an indicator of the regrssion model term.
	# If you have multiple terms in the model (i.e., if you have added any covariates like age, sex), your results file will contain lines for those terms too. 
	# Therefore, we need to select the lines in the file that correspond to the SNP term in the model. 
	# To do this we will use the subset() function that is also built into base R.
	# TEST == "ADD" selects the lines corresponding to the SNPs. :)

	# results.table  <- subset(results.table , TEST =="ADD") 


# Step 5. Create Manhattan Plot and Output resulting PNG image file. 

# First, we give R a heads up that we will be creating an image file.
# To do so, we use the png() function and assign a name to the file where we want it to store that image.  
# Simply type in the name you wish to assign to the PDF image file within the quotes.  

	png("LungFunc_WB_regenie_imputed.png", width = 8, height = 4, unit = 'in', res = 300)  #use .pdf as the extension in the filename

# Finally(!), we use the manhattan() function built into the "qqman" R package to create the plot.
	# There are a lot of options/parameters we can set to customize our plot. Of interest to us are:
		# main =
			# This allows you to customize the chart title. All you need to do is type the name of the title within the quotes.
		# ylim =
			# Allows you to set an appropriate range for the y axis.
			# Right now, it's set = c(0,10) so the min=0 and the max=10. Change as needed.

		# suggestiveline = 
			# Allows you to set an appropriate suggestive line to be displayed on plot. This is typically two orders of magnitude below the signficiance level. 	
			# Right now it is set at log10(1e-05). Change as needed.

		# genomewideline =
                        # Allows you to set an appropriate genome-wide significance line to be displayed on plot. This is typically 0.05/#SNPs.
			# Right now it is set at log10(1e-07). Change as needed. 	     


manhattan(results.table, chr = "CHROM", bp = "GENPOS", p = "LOG10P", snp = "ID", main="LungFunc_WB_regenie_imputed", col = c("red4","red","orange","gold","darkgreen","forestgreen","yellowgreen","darkcyan","darkblue","royalblue1", "blue","dodgerblue","deepskyblue","skyblue1","purple4","darkmagenta","violetred","hotpink","palevioletred","lightpink","chocolate4","lightgray","gray28"), ylim=c(0,150), chrlabs = NULL, suggestiveline = -log10(5e-06), genomewideline = -log10(5e-08), highlight = NULL, logp = FALSE, annotatePval = NULL, annotateTop = TRUE)

dev.off()

