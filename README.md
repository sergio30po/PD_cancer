# PD_cancer
Complete statistics necessary to understand the results presented in the article entitled: "HTT, ATXN1 and ATXN2 CAG triplet repeat sizes: exploring their role in the disease risk and cancer comorbidity in Parkinson’s disease."

## Datasets Folder

This folder contains a series of R scripts used for data processing, analysis, and statistical modelling in the current study. Each file has a specific purpose related to the preparation and analysis of demographic and genetic data. Below is an outline of the contents:

**[01_Datasets.R](./01_Datasets.R)**: This script loads and structures the primary datasets used in the study.  
  NOTE: This will be run every time you run another script, to select the datasets.  
**[02_Demographic data.R](./02_Demographic%20data.R)**: Contains code to analyse and summarise demographic data, such as age and gender distributions.  
**[03_Genotype frequencies.R](./03_Genotype%20frequencies.R)**: Calculates genotype frequencies for the specified genetic variants within the dataset.  
**[04_CAG repeat sizes.R](./04_CAG%20repeat%20sizes.R)**: Analyses CAG repeat sizes, including size effects.  
**[05_Regression models.R](./05_Regression%20models.R)**: Implements various regression models to assess associations between genetic and clinical variables.  

These scripts are intended to provide a reproducible workflow for analysing demographic and genetic data relevant to the research.

## Thesis analysis (branch `tesis`)

This branch adds the analysis of the doctoral thesis. The `main` branch keeps the version of the published article ([doi:10.1093/braincomms/fcaf060](https://doi.org/10.1093/braincomms/fcaf060)). Results of both versions are not directly comparable.

**[06_Analisis_tesis.R](./06_Analisis_tesis.R)**: runs the whole thesis analysis and writes tables and figures to `resultados_tesis/`. Run it with *Source* from the root of the repository. It needs `readxl`, `ggplot2` and `rstatix`. Comments and output are in Spanish.

| | Article (`main`, scripts 01-05) | Thesis (script 06) |
| --- | --- | --- |
| Controls | 1,070 | 1,061 (nine without sample code excluded) |
| Modelled event | Being a control / not having cancer | Having PD / having cancer |
| Models | Stepwise selection (AIC) | Same model for the three genes, adjusted for age and sex |
| Holm correction | Within each gene | Across the three genes |

`Datasets/iPD_DB.xlsx` differs from `main` in three corrections:

- The *HTT* category of Excel row 835 was coded as normal and is now intermediate, as its length indicates.
- The *HTT* genotype and sex of the patients from one collaborating centre were assigned to other samples of the same centre by a change of row order. They now follow the database of the group's 2022 study of synucleinopathies, which agrees with the six available electropherograms; the later version agreed with two. The restored sex also agrees with a version of the database saved by the centre in May 2021. Values change in 70 patients. *ATXN1* and *ATXN2* are unchanged: only one version exists and no sign of the same shift was found, but they have not been checked against electropherograms.
- One patient (Excel row 817) was coded as having cancer, but the clinical record only listed non-malignant conditions. The patient now counts as not having cancer: 179 patients with cancer and 811 without it.

`Datasets/Control_DB.xlsx` differs from `main` in one typo: the *HTT* text of Excel row 400 is 16.18, not 16.16. The allele columns were already right, so no result changes.

After these corrections the conclusions of the thesis models are the same: no gene is associated with cancer after Holm correction. Before it, the p value of the overall *ATXN2* test for cancer changes from 0.046 to 0.051, and that of *ATXN1* from 0.15 to 0.083.

**Not published here**: the centre of each participant (`centros.csv`), to protect their identity. Without it the script skips the analyses by centre, so table T6 and figure F5 are included but cannot be regenerated from this repository. The tables with row-level or small-group data (S1, S7 and S8) are not included either.

Results were generated with R 4.3.3 (see `resultados_tesis/sessionInfo.txt`).
