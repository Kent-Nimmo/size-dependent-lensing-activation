# Locked redshift confounding plan

Exact inputs used:
- `results/quantile_plateau__kids_legacy_kids.csv`
- `results/quantile_stack_x__kids_legacy_kids.csv`
- `results/quantile_plateau__kids_legacy_dr5.csv`
- `results/quantile_stack_x__kids_legacy.csv`
- `data/lens_catalogue_kids.fits`
- `data/lens_catalogue_dr5.fits`
- `results/cc14_stdout.log`
- `codex_runs/threshold_compare/results/tables/activation_best_grid_points.csv`
- `codex_runs/frozen_validation/results/tables/frozen_validation_main.csv`

Reconstruction choice:
- No frozen stack-level redshift table was found, so stack redshift summaries are reconstructed from existing lens-side exports only.
- KiDS-selected uses `LOG_MSTAR`, `R_G_KPC`, and `Z_LENS` directly from `lens_catalogue_kids.fits`.
- DR5-selected uses `LOG_MSTAR_BEST`, `A_WORLD`, and `Z_LENS` with `R_G_kpc = radians(A_WORLD) * D_A(Z_LENS)` because that exact mapping matches the successful saved CC14 run log and the frozen plateau counts.

Frozen rules:
- Apply the same mass bins and sextile `R_G` quantiles as `cc_quantile_rerun_kids_legacy.py`.
- Apply the same `R_G` quality cut `[0.5, 15.0]` kpc before building sextiles.
- Require reconstructed `n_lenses` and `R_G_mid` to match the existing plateau rows exactly before proceeding.
- Use `sigma_A_theta = (A_theta_CI_high - A_theta_CI_low)/2` and `w = 1 / sigma_A_theta^2`.

Required diagnostics:
- Save the 36-row stack summary with `R_G_mid`, `A_theta`, `sigma_A_theta`, `weight`, `n_lenses`, `z_mean`, `z_median`, `z_std`, and `z_iqr`.
- Save overall size-redshift associations for `z_mean` and `z_median` plus within-mass-bin `z_mean` slopes.
- Save one redshift-vs-size figure per sample with the 5.5-6.5 kpc band shaded.

Restrained nuisance formulas:
- Baseline linear model: `A_theta ~ mass-bin intercepts + mass-bin size slopes`.
- Linear plus redshift nuisance: `A_theta ~ mass-bin intercepts + mass-bin size slopes + c_z * z_mean`.
- Frozen activation plus redshift nuisance: `A_theta ~ mass-bin intercepts + mass-bin size slopes + mass-bin activation coefficients + c_z * z_mean`, fixed at `(R_seam, eta) = (6.5, 0.10)`.
