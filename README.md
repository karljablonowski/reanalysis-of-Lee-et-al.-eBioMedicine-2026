# Reanalysis of Lee et al. (2026), eBioMedicine 133:106533

Code and results for a reanalysis of the published supplementary data from:

> Lee G, Rosa BA, et al. Infant gut microbiome neuroactive pathways link to social disadvantage, toddler
> neurodevelopment, cognitive and behavioural outcomes: a longitudinal cohort study. *eBioMedicine* 2026;133:106533.

The reanalysis follows the authors' supplementary R code (mmc3) step by step, reproduces the published results,
and then (1) adds prenatal social disadvantage (SD) and race to the Figure 3 GBM-outcome models, (2) applies
Benjamini-Hochberg FDR across GBM terms only, as the paper's Methods describe, (3) tests the Figure 4C mediation
results for bootstrap stability, multiplicity, race adjustment and unmeasured confounding, and (4) compares the
random-forest predictions with a social-disadvantage-only baseline.

## Input data (not redistributed)

The input is the article's Supplementary Data file `mmc2.xlsx` (Supplementary Table S1: per-sample metadata,
outcomes and 50 gut-brain module abundances; Tables S9-S10: published model results). Download it from the
article page and place it at `input/mmc2.xlsx`. It is not included here; all derived data are rebuilt by the scripts.

Table S1 has no participant identifier. `01_build_data.py` links each child's samples by maternal age at birth
(recorded to ~12 decimals), birth weight and sex. This recovers 187 children and 905 samples, matching the paper's
Table 1 (prenatal SD mean -0.26, SD 1.02). Antibiotic exposure coded "-" is treated as no recent antibiotics.

## Running

Requires Python 3 (pandas, numpy, openpyxl) and R with glmmTMB, lavaan, randomForest, caret and dplyr.

    ./run_all.sh

Steps 01-09 except 04 and 07 run in about 2 minutes. The bootstrap SEMs (04) and the repeated cross-validated
random forests (07) take roughly 30-60 minutes each on 4 cores. Tested with R 4.3.3 (glmmTMB 1.1.8, lavaan 0.6.17,
randomForest 4.7.1.1, caret 6.0.94, dplyr 1.1.4) and Python 3.13 (pandas 3.0.5, numpy 2.5.3, openpyxl 3.1.5).

## Scripts

| Script | What it does |
| --- | --- |
| `01_build_data.py` | Tidies Table S1 into one row per sample and rebuilds child IDs |
| `02_parse_published.py` | Converts published Tables S9 and S10 to long format for comparison |
| `common.R` | Shared data preparation, mirroring `preprocess_microbiome_data()` in mmc3 |
| `03_fig3_glm.R` | Figure 3 Gaussian GLMs: published covariates, + SD, + race, + SD + race, + SD + race on log1p(CPM). Fitted with `lm()` using the ML residual variance and Wald z tests, which matches `glmmTMB(family = gaussian())` to 6 decimals (checked in the script) |
| `05_compare_fig3.py` | Reproduced vs published Table S9 estimates and P-values |
| `06_summarise_fig3.py` | Number of associations under each model and FDR scope |
| `09_adjusted_hits.py` | Associations surviving SD + race adjustment on raw and log scales |
| `04_mediation.R replicate` | Figure 4C lavaan SEM (FIML, 200 bootstrap draws) for every module at 4 months vs 36-month language; FDR; race-adjusted models; Imai-Keele-Yamamoto sensitivity (rho at which the indirect effect is zero); six-GBM aggregate index |
| `04_mediation.R sam` | SAM synthesis indirect-effect P across 30 seeds (1-30, 200 draws each) and a 2,000-draw bootstrap (seed 2026) with percentile and BCa intervals |
| `08_mediation_grid_fast.R` | Mediation screen over every module x GBM timepoint (4, 8, 12 months) x later outcome: 2,142 tests, complete-case product of coefficients with Sobel test, with and without race |
| `07_rf_baselines.R` | Random forests on GBM relative abundance (as published) vs linear SD-only and SD + race models, and GBMs + SD + race; 10-fold CV repeated 5 times |

## Results (`results/`)

| File | Contents |
| --- | --- |
| `fig3_reproduction_vs_S9.csv` | Reproduced vs published Table S9 rows |
| `fig3_glm_all_terms.csv` | Every coefficient from every Figure 3 model, with pooled and GBM-only FDR |
| `fig3_hit_counts.csv` | Associations at p < 0.05 and FDR < 0.10 by model and FDR scope |
| `fig3_hits_detail.csv` | Each published-model association with its SD-adjusted estimate |
| `fig3_adjusted_hits.csv` | Associations at FDR < 0.10 after SD + race adjustment, raw and log scale |
| `mediation_4MOL_lang36_replication.csv` | Figure 4C replication for all modules, with FDR, race adjustment and sensitivity rho |
| `mediation_SAM_stability.csv` | SAM indirect-effect P across seeds; 2,000-draw estimate and intervals |
| `mediation_aggregate_index.csv` | Six-GBM aggregate index at 4 and 8 months, with and without race |
| `mediation_grid_sobel.csv` | 2,142-test mediation screen with within-cell and overall FDR |
| `rf_vs_baselines.csv`, `rf_vs_baselines_by_rep.csv` | Out-of-fold R2 (%) for each model, averaged and per repeat |

Bootstrap results (04) depend on the random seed and on parallel RNG streams, so re-runs give values close to,
but not identical with, the stored ones. All other outputs reproduce exactly.

## Main findings

- Reproduction: Table S9 estimates correlate 0.98 with the published values; 39 of 42 published FDR < 0.10
  associations are recovered; the SAM indirect effect is -0.041 (published -0.042).
- FDR: the authors' code pools covariate P-values into the correction. Correcting across GBMs only, as the Methods
  state, leaves 8 of 42 associations using the published P-values (12 in the reproduction; 6 after adding SD).
- SD adjustment weakens cognition and language associations by up to a third; three behavioural associations
  survive SD + race adjustment on both raw and log scales.
- SAM mediation: P = 0.040-0.118 across seeds; 0.066 with 2,000 draws (percentile 95% CI -0.091 to -0.004);
  FDR across 42 modules 0.998; with race added, beta = -0.030, P = 0.19. None of 2,142 mediation tests reaches FDR < 0.10.
- Prediction: SD alone explains a median 19% (language) and 12% (cognition) of out-of-fold variance; all 50 GBMs explain none.

## Licence and citation

Code: MIT licence (`LICENSE`). Results tables: CC BY 4.0. See `CITATION.cff` for how to cite this repository.
