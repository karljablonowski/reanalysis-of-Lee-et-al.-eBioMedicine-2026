#!/usr/bin/env bash
# Reproduce every result. Place the journal's Supplementary Data file (mmc2.xlsx) in input/ first.
# Fast steps take ~2 min; the bootstrap mediation (04) and random forests (07) take ~30-60 min each on 4 cores.
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p data results
python3 scripts/01_build_data.py input/mmc2.xlsx data/samples.csv   # tidy Table S1, rebuild child IDs
python3 scripts/02_parse_published.py input/mmc2.xlsx data            # published Tables S9/S10 -> long format
Rscript scripts/03_fig3_glm.R                                          # Fig 3 GLMs: published, +SD, +race, +SD+race, log1p
python3 scripts/05_compare_fig3.py                                     # reproduction vs published S9
python3 scripts/06_summarise_fig3.py                                   # hit counts by model and FDR scope
python3 scripts/09_adjusted_hits.py                                    # associations surviving SD + race adjustment
Rscript scripts/08_mediation_grid_fast.R                               # mediation screen, 2,142 tests (Sobel)
Rscript scripts/04_mediation.R replicate                               # Fig 4C SEM, bootstrap, FDR, race, sensitivity
Rscript scripts/04_mediation.R sam                                     # SAM p across 30 seeds + 2,000-draw bootstrap
Rscript scripts/07_rf_baselines.R                                      # random forest vs SD-only baselines
