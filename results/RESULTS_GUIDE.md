# Results Guide

## Main Manuscript-Aligned Material

- `main_quantile_results/`
  Primary sextile/quantile outputs aligned with the current manuscript's main inferential result.
- `main_manuscript_results/`
  Fixed-bin regression, bootstrap, and audit-trail files retained for context and appendix-level support.

## Downstream Supporting Checks

- `threshold_compare/`
  Saved-output threshold-versus-smooth family comparison.
- `frozen_validation/`
  Frozen-point cross-application summaries inside the activation family.
- `redshift_confounding/`
  Descriptive redshift diagnostics and restrained nuisance-model checks.
- `mass_crossmatch/`
  KiDS-DR5 match summaries, machine-readable tables, and the unique-match parquet retained for the saved-output extension.
- `plateau_profile/`
  Notes and source-saved artifacts behind the representative plateau-profile figure.

## Reading Priority

If attention is limited, read in this order:

1. `main_quantile_results/`
2. `main_manuscript_results/`
3. `mass_crossmatch/`
4. `threshold_compare/`
5. `frozen_validation/`

`redshift_confounding/` and `plateau_profile/` are supporting transparency sections rather than primary manuscript drivers.
