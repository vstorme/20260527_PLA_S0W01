# 20260527_PLA_S0W01


## Description

This repository contains all the code to generate descriptve statistics and statistical results of the 20260527_PLA_S0W01 project. The statistical methodology in this project was designed by the author: model specification, choice of methods, assumptions and interpretation of results. Claude, opus5.5 from Anthropic (used through Claude Code), wrote parts of the code that implements this methodology, following the author's specifications. Its main purpose was to automate the analysis: it applies the author's models to many parameters in a consistent way, so they don't have to be analysed one by one. The code was validated as the author had previously analysed the data independently, and it reproduced the same results.

The code is provided "as is", without warranty of any kind, express or implied. It is meant to be used as delivered. The author is not liable for results obtained with modified versions or outside the validated scope.

## Input Data

Input data are extracted from our internal greenhouse database **PIPPA**. From these files, parameters of interest are selected and incorrect measurements are removed. These files are saved as `.rds` files and used as input for statistical analyses. The data files are not included in this repository due to privacy and access restrictions. 

## Output

The main output is:
- An **HTML report** generated from the `.Rmd` file: this file contains a detailed method section. Due to the size, this file is not included.
- R/rds files ...
  (This will be added as `.rds` files)

## Reproducibility

To reproduce the report:
1. Open the R project associated with this repository.
2. Run the following in the R console to install the exact package versions:
   ``` r
   renv::restore()
   ```
3. run the code run_1_fit_candidates.R and run_2_choose_and_infer.R
4. Open and knit the ....Rmd  file to generate the HTML report. User defined functions can be found in the R file in the folder scripts

## Author
Veronique Storme  
Senior Biostatistician
