# Cross-Continental and Within-Institution Molecular-Clinical Divergence Between Early-Onset (<40 Years) and ≥50-Year Breast Cancer Across East Asian, European, and US Black/African-Ancestry Populations: A Multi-Cohort Confounding Decomposition Study

Reproducible Python and R analysis scripts, figure-generation code, and frozen aggregate summary tables decomposing molecular-clinical divergence between early-onset (<40 years) and >=50-year breast cancer across East Asian, European, and US Black/African-ancestry public cohorts (cBioPortal, GEO, SCAN-B, METABRIC, TCGA, MSK-CHORD, and WHO/UN demographic anchors).

## Contents

### `code/`
- `code/00_probe_cohorts.py`
- `code/01_download_full_data.py`
- `code/02_analyze_crosscontinental.py`
- `code/02b_r_survival_analysis.R`
- `code/04_make_figures.py`

### `results/`
- `results/master_results.json`
- `results/r_survival_results.json`
- `results/table1_cohort_age_standardization.csv`
- `results/table7_multiverse_sensitivity.csv`

### `environment/`
- `environment/python_environment.txt`
- `environment/r_session_info.txt`
- `environment/manifest_sha256.json`

## Reproduction

1. Install the Python (3.10) and R (4.5.3) package dependencies recorded in `environment/python_environment.txt` and `environment/r_session_info.txt`.
2. Run the data acquisition script(s) (`code/01*.py`) to retrieve the open-access public datasets from their authoritative upstream portals.
3. Execute the primary analytical script(s) (`code/02*.py`) and independent R cross-verification script(s) (`code/02*.R`) to regenerate the aggregate summary outputs in `results/`.
4. Execute the publication figure script(s) (`code/04*.py`) to reproduce the vector figures.
5. Verify file integrity of all scripts and frozen summary outputs against `environment/manifest_sha256.json`.
