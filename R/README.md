# Childbirth history and midlife cognitive function: CARDIA analysis code

R code for Manuscript 1 of the dissertation by Eunsun Gill (Tulane University).

## Files
- CARDIA_04_MSM_short.R: incident-birth marginal structural model (MSM)
- CARDIA_06_gformula_ICE_short.R: iterative conditional expectation (ICE) g-formula
- CARDIA_15_LTMLE_short.R: longitudinal targeted maximum likelihood estimation (LTMLE)
- CARDIA_1stbirth_seqtrial_short.R: first- and second-birth sequential nested trials

## Data
CARDIA data are not included in this repository. They can be requested from the CARDIA study. Each script reads multiply imputed datasets (.rds); set the path in setwd() before running.

## Software
R version 4.5.3.; packages: data.table, sandwich, logistf, ltmle, SuperLearner.

## Notes
Code for the MSM was adapted from the hands-on materials of the Advanced Confounding Adjustment course (CAUSALab, 2025). The author developed the analysis code with the assistance of Claude (Anthropic); the author specified the analyses, reviewed all code, verified the results, and takes full responsibility for the code and results.
