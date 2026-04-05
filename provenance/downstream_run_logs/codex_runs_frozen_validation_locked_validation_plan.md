# Locked validation plan

Scope:
- Run only the frozen sextile activation cross-application check from existing derived outputs.
- Do not rerun lensing or re-optimize the activation point on the target sample.

Exact inputs:
- `results/quantile_plateau__kids_legacy_kids.csv`
- `results/quantile_stack_x__kids_legacy_kids.csv`
- `results/quantile_plateau__kids_legacy_dr5.csv`
- `results/quantile_stack_x__kids_legacy.csv`
- `codex_runs/threshold_compare/STATUS.md`
- `codex_runs/threshold_compare/inventory/input_inventory.md`
- `codex_runs/threshold_compare/locked_analysis_plan.md`
- `codex_runs/threshold_compare/results/tables/activation_best_grid_points.csv`
- `codex_runs/threshold_compare/results/tables/activation_grid_scores.csv`

Verified input sufficiency:
- KiDS-selected: 18 claimable plateau rows, 4158 stack-grid rows, 231 unique grid points, 4158 merged rows across the full frozen grid.
- DR5-selected: 18 claimable plateau rows, 4158 stack-grid rows, 231 unique grid points, 4158 merged rows across the full frozen grid.

Weight definition:
- Use `sigma_A_theta = (A_theta_CI_high - A_theta_CI_low)/2`.
- Use `w = 1 / sigma_A_theta^2`.

Scoring metrics to report:
- Weighted RSS, AIC, AICc, parameter count, and best-fit coefficients at the frozen point.
- Difference between target best activation fit and target frozen-at-source fit.
- Difference between target linear null fit and target frozen-at-source fit.

Frozen point source:
- Main check uses the `sample=kids` row in `activation_best_grid_points.csv`: R_seam=6.5, eta=0.10.
- Reverse appendix check uses the `sample=dr5` row in `activation_best_grid_points.csv`: R_seam=6.5, eta=0.10.

Model form:
- Mass-bin-specific intercepts, mass-bin-specific linear `R_G_mid` slopes, and mass-bin-specific `f_MW` coefficients under the fixed activation point.
- Linear null comparator keeps the same mass-bin intercept and `R_G_mid` terms but omits `f_MW`.

Reverse check:
- Run the symmetric DR5->KiDS frozen application because it is cheap and uses the same already-derived inputs.
