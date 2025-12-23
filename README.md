# Enable 1.0: Lassa fever incidence

This repository contains the code used for the analyses described in the article *Incidence of Symptomatic Lassa Fever Infection in West African Countries: A Prospective, Multi-Site Cohort Study (Enable Lassa Research Programme)*.  

**Please note:** The data itself is **not included** in this repository. Its sole purpose is to provide the scripts and functions used in the study.

## Repository Structure

*   **Utility Functions:**  
    All helper functions are located in `R/utils.R`.

*   **Main Analysis Script:**  
    The analysis workflow is implemented in `R/run_analyses.R`.  
    Running this script will:
    *   Perform the analyses.
    *   Generate figures and tables in the directory local/outputs.  
        *(This directory is created automatically if it does not exist.)*

*   **Supplementary Material:**  
    The supplementary material is provided as an R Markdown document:  
    `Rmd/supp_material.Rmd`.


