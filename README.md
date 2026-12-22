# Project Title


## Description

This is ...

How to use this template: Upload to the main folder the main Rmd file, the renv.lock file and the .Rprofile file created by using the R/renv library.
All child Rmd files go in the folder children
The R script with user defined functions goes in the scripts folder.
The html file and rds files go in the folder output
The .gitignore file, the settings.json file and activate.R file created in the renv folder when using R/renv go in the renv folder here as well.

## Input Data

Input data are extracted from our internal greenhouse database **PIPPA**. From these files, parameters of interest are selected and incorrect measurements are removed. These files are saved as `.rds` files and used as input for statistical analyses. The data files are not included in this repository due to privacy and access restrictions. 

## Output

The main output is:
- An **HTML report** generated from the `.Rmd` file: this file contains a detailed method section
- R/rds files ...
  (This will be added as `.rds` files)

## Reproducibility

To reproduce the report:
1. Open the R project associated with this repository.
2. Run the following in the R console to install the exact package versions:
   ``` r
   renv::restore()
   ```
3. Open and knit the ....Rmd  file to generate the HTML report. User defined functions can be found in the R file in the folder scripts

## Author
Veronique Storme  
Senior Biostatistician
