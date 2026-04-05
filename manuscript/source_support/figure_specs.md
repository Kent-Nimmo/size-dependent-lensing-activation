# Figure Specifications for CC Execution

**Purpose:** Complete specs for all publication figures. CC should generate these
in a single `t3b_figures.py` script, outputting both PDF (for LaTeX) and PNG
(for preview) for each figure.

**Style:** MNRAS single-column width = 84 mm (~3.3 in), double-column = 177 mm
(~7 in). Use matplotlib with `plt.style.use('default')`, fontsize 10pt, and
`plt.rcParams['font.family'] = 'serif'`. All axis labels in LaTeX math mode.
Save at 300 DPI.

**Data sources:** All in `prediction_T3_lensing/results/`.

---

## Figure 1: Activation Scan Grid (2 panels)

**File:** `fig1_scan_grid.pdf`
**Size:** Double-column (7 x 3.5 in), 2 side-by-side panels.
**Purpose:** Show the ΔAIC landscape across (R_seam, eta) grid. Key visual:
the flat KiDS landscape demonstrating saturation.

### Panel (a): KiDS-selected lenses
- **Data:** `t3b_scan__kids.csv` (21 rows at eta=0; full grid from the scan on Kent's machine)
- **Plot type:** 1D line plot of ΔAICc vs R_seam at eta=0 (since only eta=0 data is in the CSV)
- **X-axis:** R_seam (kpc), range [2, 12]
- **Y-axis:** ΔAICc (per-bin summed), range [148, 156]
- Mark best-fit R_MW = 5.0 kpc with vertical dashed line
- Annotate: "range = 5.4" to show flatness
- Title: "KiDS-selected (training)"
- **Alt approach if full (R_seam, eta) grid is available:** 2D heatmap with
  contours, R_seam on x-axis, eta on y-axis, ΔAICc as colour.

### Panel (b): DR5-selected lenses
- **Data:** `t3b_scan__dr5.csv` [MISSING — must recover first via CC task]
- Same layout as panel (a)
- Mark best-fit R_MW = 6.0 kpc
- Title: "DR5-selected (validation)"

**Fallback if DR5 scan CSV not available:** Single-panel KiDS-only figure with
annotation noting DR5 scan not shown.

---

## Figure 2: Parametric Bootstrap Null Distributions (2 panels)

**File:** `fig2_bootstrap.pdf`
**Size:** Double-column (7 x 3.5 in), 2 side-by-side panels.
**Purpose:** Show that observed ΔAIC falls well within the null distribution.
This is the key "not significant" visual.

### Panel (a): DR5
- **Data:** `null_bootstrap_results.json` → dr5.bootstrap_delta_aic_values (array of 10K values)
- **Plot type:** Histogram (50 bins, range [-10, 150], normalised to density)
- **Colour:** Light blue fill with dark blue edges
- Vertical solid red line at observed ΔAIC = 22.3, labelled "$\Delta\mathrm{AIC}_\mathrm{obs} = 22.3$"
- Vertical dashed grey line at pre-registered threshold = 10
- Annotate: "$p = 0.304$" in upper right
- Shade the region ΔAIC ≥ 22.3 in red/orange to visualise the p-value area
- X-axis: "$\Delta\mathrm{AIC}$"
- Y-axis: "Density"
- Title: "DR5 ($p = 0.304$)"

### Panel (b): KiDS
- Same layout, using kids data
- Observed ΔAIC = 10.4 (red line)
- Annotate: "$p = 0.535$"
- Title: "KiDS ($p = 0.535$)"

**NOTE:** Pre-existing histogram PNGs exist (`null_bootstrap_results_hist_dr5.png`,
`..._kids.png`) but may not be publication-quality. Regenerate with consistent
styling.

---

## Figure 3: Per-Bin Activation Coefficients d_m (2 panels)

**File:** `fig3_activation_coefficients.pdf`
**Size:** Single-column (3.3 x 4.5 in) or double-column (7 x 3.5 in).
**Purpose:** Compare d_m across mass bins for both samples. Show the directional
discrepancy visually.

### Layout: Side-by-side or grouped bar chart

- **Data:** `pooled_regression_results.json`
  - DR5: per_bin_coefficients_activation → d_m and d_se for each mass bin
  - KiDS: same

- **Plot type:** Errorbar plot. For each mass bin (x-axis: 3 groups), plot two
  points (DR5 in blue, KiDS in orange) with 1σ error bars.
- X-axis: Mass bin labels ("$10.2$-$10.5$", "$10.5$-$10.8$", "$10.8$-$11.1$")
- Y-axis: "$d_m$ (activation coefficient)"
- Horizontal dashed line at d_m = 0 (null expectation)
- Legend: "DR5-selected", "KiDS-selected"
- Annotate t-statistics next to each point

### Data to plot:

| Mass bin | DR5 d_m | DR5 SE | KiDS d_m | KiDS SE |
|----------|---------|--------|----------|---------|
| 10.2-10.5 | +0.194 | 0.067 | -0.156 | 0.189 |
| 10.5-10.8 | +0.199 | 0.155 | +0.050 | 0.028 |
| 10.8-11.1 | -1.440 | 0.591 | +0.152 | 0.241 |

**Note:** DR5 high-mass outlier (d_m = -1.44) will dominate the y-axis range.
Consider either: (a) breaking the y-axis, (b) inset panel for the high-mass bin,
or (c) noting the outlier-driven value in the caption.

---

## Figure 4: Size-Regression Slopes Comparison (1 panel)

**File:** `fig4_size_slopes.pdf`
**Size:** Single-column (3.3 x 3.5 in).
**Purpose:** Show that KiDS slopes are negative (CDM-expected direction) while
DR5 slopes are positive (anomalous) in mid/high mass.

- **Data:**
  - KiDS: `size_regression_robust_kids.json` → slope_Atheta_vs_RG, CI_16, CI_84
  - DR5: `pooled_regression_results.json` → dr5.per_bin_coefficients_null → b_m, b_se
    (asymmetric CIs not available for DR5; use ±1σ SE from pooled null model)

- **Plot type:** Errorbar plot, 3 mass bins on x-axis, KiDS (orange) and DR5 (blue)
- X-axis: Mass bin
- Y-axis: "Size slope $b_m$ ($A_\\theta$ per kpc)"
- Horizontal dashed line at 0
- Shaded grey band for CDM-expected direction (negative region) with label
  "$\Lambda$CDM expected"
- Upper region labelled "Anomalous (positive)"

### Data:

| Mass bin | KiDS slope | KiDS CI_16 | KiDS CI_84 | DR5 b_m (null) | DR5 SE |
|----------|-----------|------------|------------|----------------|--------|
| 10.2-10.5 | -0.039 | -0.044 | -0.018 | -0.013 | 0.008 |
| 10.5-10.8 | -0.012 | -0.013 | -0.008 | +0.007 | 0.006 |
| 10.8-11.1 | +0.013 | -0.006 | +0.019 | +0.010 | 0.010 |

---

## Figure 5: Activation Fraction vs Plateau Amplitude (3 panels)

**File:** `fig5_fmw_vs_atheta.pdf`
**Size:** Double-column (7 x 3 in), 3 panels (one per mass bin).
**Purpose:** The most intuitive visual: show how plateau amplitude varies with
the activation fraction f_MW for each mass bin.

- **Data:** Must be reconstructed from raw CSVs. For each (mass, size) stack:
  - f_MW from stack_x file
  - A_theta from plateau file
  - Need to load the merged data as in the bootstrap script.

### Per panel:
- **X-axis:** $f_{\mathrm{MW}}$ (activation fraction)
- **Y-axis:** $A_\theta$ (plateau amplitude)
- Plot DR5 stacks as blue circles, KiDS stacks as orange triangles
- Fit lines for both: null (dashed) and activation (solid) models
- Error bars from bootstrap CIs on A_theta
- Panel titles: mass bin labels

**Data source:** The raw plateau + stack_x CSVs on Kent's machine at:
```
C:\Users\kent\BeastFlow\Absolute Relativity files\AR_V2_v2.5_sims\
V2 Simulation Repositories\T3-T3b\V2_t3_repo_v3\outputs\
  lensing_plateau__dr5.csv
  lensing_plateau__kids.csv
  t3b_stack_x__dr5.csv
  t3b_stack_x__kids.csv
```

**This figure requires the raw CSVs — must be generated by CC, not Cowork.**

---

## Figure 6 (Optional): P_out Bootstrap Diagnostic

**File:** `fig6_pout.pdf`
**Size:** Single-column.
**Purpose:** Visualise P_out for DR5 mid-mass (0.901) vs KiDS mid-mass (0.039).

- Two bootstrap distributions showing the null-split statistic
- DR5 shows clear separation (P_out = 0.901)
- KiDS shows reversed separation (P_out = 0.039)

**Data:** Would need to extract from the per-bin bootstrap within the activation
test. May not be readily available in current result files. **Lower priority.**

---

## Summary: CC Generation Script

The CC figure script `t3b_figures.py` should:

1. Read all JSON/CSV result files
2. For Figures 1 and 5: also read the raw CSV data from V2_t3_repo_v3/outputs/
3. Generate Figures 1-5 (Figure 6 optional)
4. Save each as both PDF and PNG in `figures/` subdirectory
5. Use consistent MNRAS styling throughout
6. Print a manifest of all generated files when done

**Estimated runtime:** < 1 minute (no heavy computation, just plotting).

---

## Figure Numbering for Manuscript

| Figure | Manuscript reference | Description |
|--------|---------------------|-------------|
| Fig. 1 | §4.1 / §4.2 | Activation scan grid |
| Fig. 2 | §4.5 | Bootstrap null distributions |
| Fig. 3 | §4.1 / §4.2 / §6.1 | Per-bin d_m comparison |
| Fig. 4 | §4.3 | Size-regression slopes |
| Fig. 5 | §4.2 / §6.1 | f_MW vs A_theta (the money plot) |
| Fig. 6 | §4.2 (optional) | P_out diagnostic |
