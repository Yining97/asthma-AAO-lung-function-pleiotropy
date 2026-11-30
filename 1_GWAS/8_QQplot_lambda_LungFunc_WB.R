#!/usr/bin/env Rscript

# Step 1. Set a working directory. 

# Simply type in the path to your work directory here.
        # This will help R know where to look for files you wish to read in and where to store files it creates for you.

        # Run this script from the folder containing the merged regenie output.

# Step 2. Read in the PLINK GWAS results file.

# First we assign the name of the PLINK results file to an R object called filename. 
        # To do so, type in the name of the results file along with its extension (e.g.: .assoc, .assoc.logistic) 

        filename <- "LungFunc_WB_step2_imp.regenie_FEV1_FVC_RATIO.regenie"

# Next we read in the file by using the read.table() function built into base R. 
        # We will ask read.table() to store the PLINK results file into an object named results.table.
        # Note that the read.table() function has options that you can set to accommodate features of your textfile.
                # For example, I used header = TRUE because our PLINK file has a header. 
                # No need for you to play with this today, but if you ever needed to work with text files with different features:
                        # you may refer to the R documentation (online) for more information on the read.table() function. 

        results.table <- read.table(filename, header = TRUE, stringsAsFactors = FALSE)


# Next let's check that the results file was read in correctly. 
        # To do this, we need to ask  R to display a preview of our file.
        # For this purpose, we will use the head() function built into base R. 
        # The head() function will print the first 6 lines of the file to the screen.

        head(results.table)


# Step 3.  Subset the PLINK results file

# WARNING: This is only necessssary when your results file is a Regression Results file (i.e., .assoc.linear or .assoc.logistic).
        # Recall that the regression file has a column called "TEST" that serves as an indicator of the regrssion model term.
        # If you have multiple terms in the model (i.e., if you have added any covariates like age, sex), your results file will contain lines for those terms too. 
        # Therefore, we need to select the lines in the file that correspond to the SNP term in the model. 
        # To do this we will use the subset() function that is also built into base R.
        # TEST == "ADD" selects the lines corresponding to the SNPs. :)

        # results.table  <- subset(results.table , TEST =="ADD")


# Step 4. Calculate Lambda GC (genomic control parameter).
	# We first will back-calculate Chi-Square values from the p-values.
		# I am having you do this because not all tests in PLINK use a Chi-Square statistic.
		# For example: if you were using logistic regression, your output would not contain a Chi-Square statistic.
	# Then, we have R compute the median chi-square statistic ==> lambdagc.
	# Last, we ask R to print lambdagc to screen.

	# results.table <-subset(results.table, ! OR  == "NA") # Note that I had to add this here because of a little glitch specific to this dataset. May not be necessary in your analysis
 	# chisq <- qchisq(1-results.table$P,1)
	lambdagc <-median(results.table$CHISQ)/qchisq(0.5,1)

	print(lambdagc)

# Step 5. Sort observed p-values and log-transform them.

  lobs <- sort(results.table$LOG10P, decreasing = TRUE)


# Step 6. Create a vector with the expected p-values and log-transform them.
# Uniform distribution of p-value from 0 to 1.
	
	expected <- c(1:length(lobs)) 
	lexp <- -(log10(expected/(length(expected)+1)))


# Step 7. Create the QQ-Plot (observed_vs.expected p-values)  and output it in a PDF file. 

	# First, we give R a heads up that we will be creating a PDF.
	# To do so, we use the pdf() function and assign a name to the file where we want it to store that image.
	# Simply type in the name you wish to assign to the PDF image file within the quotes.  

        png("LungFunc_WB_qqplot_imputed.png", width = 8, height = 8, unit = 'in', res = 300)	#use .pdf as the extension in the filename

# Finally, we use the plot() function in base R to create the plot.
	# here are a lot of options/parameters we can set to customize our plot. Of interest to us are:
      # xlim=
			# This allows you to customize the x axis. Right now, it's set = c(0,20) so the min=0 and the max=20. Change as needed.  
		  # ylim=
			# This allows you to customize the y axis. Right now, it's set = c(0,20) so the min=0 and the max=20. Change as needed.

	plot(c(0,150), c(0,150), col="red", lwd=3, type="l", xlab="Expected (-logP)", ylab="Observed (-logP)", xlim=c(0,150), ylim=c(0,150), las=1, xaxs="i", yaxs="i", bty="l")
  points(lexp, lobs, pch=23, cex=.4, bg="black") 

	dev.off()



