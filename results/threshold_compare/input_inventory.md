# Input inventory

This inventory uses only existing derived outputs and lens-side exports already present in the workspace.

| Path | Contents | Sufficiency | Notes |
| --- | --- | --- | --- |
| `results/quantile_plateau__kids_legacy_kids.csv` | 18 sextile stack rows with A_theta, CI bounds, n_lenses, R_G_mid, mass bin | yes |  |
| `results/quantile_stack_x__kids_legacy_kids.csv` | Per-stack frozen-grid f_MW / frac_x_gt rows over the activation grid | yes |  |
| `results/quantile_scan__kids_legacy_KIDS.csv` | Legacy activation scan summary from prior quantile run | yes |  |
| `results/quantile_plateau__kids_legacy_dr5.csv` | 18 sextile stack rows with A_theta, CI bounds, n_lenses, R_G_mid, mass bin | yes |  |
| `results/quantile_stack_x__kids_legacy.csv` | Per-stack frozen-grid f_MW / frac_x_gt rows over the activation grid | yes | Unsuffixed stack_x/scan files match DR5 sextile bins and lens counts. |
| `results/quantile_scan__kids_legacy.csv` | Legacy activation scan summary from prior quantile run | yes | Unsuffixed stack_x/scan files match DR5 sextile bins and lens counts. |

Frozen 231-point f_MW grid exists: yes.
Weight reconstruction rule available from saved tables and scripts: yes; use sigma = (CI_high - CI_low)/2 and w = 1/sigma^2.
Primary sufficiency verdict: sufficient for the threshold-vs-smooth regression comparison without rerunning lensing.