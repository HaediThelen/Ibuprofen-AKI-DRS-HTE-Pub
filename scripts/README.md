# Analysis Scripts
Run the scripts in the order listed below to reproduce the analyses presented in the manuscript.


## Step 0: Download the data
Download data from Zenodo **[Zenodo link]**
Place the downloaded data in the Repo's data folder. 

# Step 1:
**01_data_prep.R**
Cleans and prepares data for analysis. Creates and stores the analytic data that will be used in the subsequent scripts.

# Step 2: Main analysis (Single split-sample method)
**02_SSS.R**
Performs the primary analysis and reproduces primary analysis results and figures. 

# Step 3: Supplemental analysis (Repeated-Split-Sample method) 
**03_RSS.R**
Performs the supplemental analysis using the repeated-split-sample method. 

# Step 4: Supplemental analysis (Cross-Fitting method) 
**04_CF.R**
Performs the supplemental analysis using the cross-fitting method. 