# Code Inventory

This repository includes manuscript-supporting code snapshots only. The saved outputs in `../results/` remain the authoritative scientific artifacts for this release.

## Core Provenance Scripts

The `core_scripts/` folder contains the manuscript-era script snapshots for the main fixed-bin and quantile analyses, including:

- `t3b_pooled_regression.py`
- `t3b_null_bootstrap.py`
- `t3b_figures.py`
- `t3b_lens_overlap.py`
- `cc_quantile_rerun_kids_legacy.py`
- `cc15_kids_quantile_scan_rerun.py`
- `cc16_quantile_bootstrap.py`
- `cc16b_kids_quantile_bootstrap_approx.py`
- `cc16c_kids_quantile_bootstrap_exact.py`
- `cc_cross_validation_reversal.py`
- `cc_effective_neff.py`
- `cc_kids_dr5_crossmatch_analysis.py`
- `cc_export_lens_catalogue.py`
- `cc_des_y3_activation_test.py`

These files are bundled for provenance and inspection. Several of the older `t3b_*` scripts still reference paths from an earlier sibling workspace and should not be treated as ready-to-run entrypoints for this public release.

## Downstream Saved-Output Scripts

The `downstream_analysis_scripts/` folder contains the clearest replay entrypoints for the saved-output follow-up analyses bundled here:

- `run_threshold_compare.py`
- `run_frozen_validation.py`
- `run_redshift_confounding.py`
- `run_mass_crossmatch_analysis.py`
- `generate_plateau_profile_figure.py`

These scripts operate on already-saved outputs and supporting artifacts. They are included to document the downstream analyses without invoking a raw weak-lensing rerun.

## Dependency Note

- `core_scripts/requirements.txt` is the only workspace-level dependency file present in the supplied materials.
- Additional environment details are summarized in `ENVIRONMENT_NOTES.md`.
