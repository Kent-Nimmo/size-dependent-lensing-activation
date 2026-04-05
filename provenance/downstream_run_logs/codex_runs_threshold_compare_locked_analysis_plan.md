# Locked analysis plan

Datasets:
- KiDS-selected sextile stack-level table from `results/quantile_plateau__kids_legacy_kids.csv` and frozen activation grid from `results/quantile_stack_x__kids_legacy_kids.csv`.
- DR5-selected sextile stack-level table from `results/quantile_plateau__kids_legacy_dr5.csv` and frozen activation grid from `results/quantile_stack_x__kids_legacy.csv`.

Columns used:
- `Mstar_bin`, `R_G_bin`, `R_G_mid`, `A_theta`, `A_theta_CI_low`, `A_theta_CI_high`, `claimable` from the plateau tables.
- `Mstar_bin`, `R_G_bin`, `frac_x_gt`, `R_MW_kpc`, `eta` from the stack_x tables.

Weight definition:
- `sigma_A_theta = (A_theta_CI_high - A_theta_CI_low)/2`.
- `w = 1 / sigma_A_theta^2`.

Candidate model families:
- Family A activation: mass-bin-specific intercept, linear `R_G`, and `f_MW`; full frozen 231-point `(R_seam, eta)` search.
- Family B quadratic size-only: mass-bin-specific intercept, linear `R_G`, quadratic `R_G^2`; no discrete search.
- Family C one-break piecewise-linear size-only: mass-bin-specific intercept, linear `R_G`, and hinge `max(0, R_G - R_break)` with one shared sample-level break.

Break candidate grid:
- KiDS-selected: 3.878347, 4.225189, 4.345915, 4.677360, 4.988957, 5.133272, 5.149287, 5.622989, 5.738436, 6.108342
- DR5-selected: 2.509458, 2.972886, 3.082281, 3.712686, 3.722385, 3.748702, 4.470328, 4.567185, 4.691469, 5.401035, 5.580548

Comparison outputs:
- Weighted RSS, AIC, AICc, fixed-fit parameter count, search flag, best-fit parameter dictionary.
- Search-aware bootstrap with full activation and piecewise family search rerun inside each replicate.
- Two per-sample comparison figures and concise written summaries.