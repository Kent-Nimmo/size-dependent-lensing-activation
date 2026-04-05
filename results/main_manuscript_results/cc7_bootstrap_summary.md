# CC-7 Parametric Bootstrap Summary

**Task:** CC-7 — Null parametric bootstrap under the pooled WLS regression model
**Date completed:** 2026-03-27
**Depends on:** CC-5 (pooled regression results)
**Result file:** `results/null_bootstrap_results.json`
**Histograms:** `results/null_bootstrap_results_hist_dr5.png`, `results/null_bootstrap_results_hist_kids.png`
**Script:** `scripts/t3b_null_bootstrap.py`

---

## Methodology

### Objective

Assess whether the observed pooled ΔAIC values (22.3 for DR5, 10.4 for KiDS) from CC-5 are statistically significant, given that AICc is undefined for the activation model (n − k − 1 = 0).

### Procedure

1. Fit the null (size-only) model to the observed n = 10 lensing stacks for each dataset using the same pooled WLS procedure as CC-5 (k_null = 6 parameters: intercept + slope per mass bin).

2. Compute per-stack residual standard deviations σ_j from the null-model fit.

3. For each of B = 10,000 iterations:
   - Generate synthetic plateau amplitudes A*_θ,j ~ N(Â_θ,j^null, σ_j²) for each stack j.
   - Fit both the null model (k = 6) and activation model (k = 9) to the synthetic data.
   - Record ΔAIC* = AIC_null* − AIC_act*.

4. Compute p-value = fraction of bootstrap replicates with ΔAIC* ≥ ΔAIC_obs.

### Configuration

- Bootstrap iterations: 10,000
- Random seed: 42
- Regression structure: pooled WLS with 3 mass bins × (intercept + slope) for null, plus 3 activation coefficients d_m for activation model
- n_stacks = 10, k_null = 6, k_act = 9, dof_null = 4, dof_act = 1

---

## Results

### DR5

| Metric | Value |
|--------|-------|
| Observed ΔAIC (from CC-5) | 22.298 |
| Observed ΔAIC (recomputed) | 22.298 |
| **Bootstrap p-value** | **0.304** |
| Null distribution median | 12.24 |
| Null distribution mean | 17.69 |
| Null distribution std | 20.46 |
| Null distribution min | −5.96 |
| Null distribution max | 197.47 |
| 90th percentile | 44.04 |
| 95th percentile | 57.17 |
| 99th percentile | 89.49 |
| 99.5th percentile | 107.32 |
| 99.9th percentile | 140.33 |

### KiDS

| Metric | Value |
|--------|-------|
| Observed ΔAIC (from CC-5) | 10.446 |
| Observed ΔAIC (recomputed) | 10.446 |
| **Bootstrap p-value** | **0.535** |
| Null distribution median | 11.99 |
| Null distribution mean | 17.65 |
| Null distribution std | 20.47 |
| Null distribution min | −5.99 |
| Null distribution max | 169.33 |
| 90th percentile | 44.34 |
| 95th percentile | 57.68 |
| 99th percentile | 91.01 |
| 99.5th percentile | 103.79 |
| 99.9th percentile | 136.54 |

### Cross-check

The observed ΔAIC values recomputed from the bootstrap's null/activation fits match the CC-5 values to machine precision, confirming the bootstrap uses the same regression structure.

---

## Interpretation

### What the p-values mean

- **DR5 (p = 0.304):** The null model generates ΔAIC ≥ 22.3 in about 30% of simulations. This is far from any conventional significance threshold (p < 0.05).
- **KiDS (p = 0.535):** The null model generates ΔAIC ≥ 10.4 in about 53% of simulations — barely better than a coin flip.

### Why the p-values are so high

The regression has n = 10 data points and k_act = 9 parameters, leaving only dof_act = 1 residual degree of freedom. With this degree of near-saturation, the three additional activation parameters (d_m per mass bin) can absorb essentially any noise pattern. The null distribution is broad (std ≈ 20.5) and right-skewed, with a heavy tail extending past ΔAIC = 100.

The pre-registered ΔAIC ≥ 10 threshold is exceeded by the null in approximately 55–65% of bootstrap simulations, meaning it has essentially no discriminating power at n = 10.

### What this does NOT mean

This is not a rejection of the activation hypothesis. The bootstrap demonstrates insufficient statistical power — the data cannot distinguish the activation signal from noise at this sample size. The activation model may or may not describe real physics; these data simply cannot tell us.

### What IS established

Independent of the p-values, the structural features of the activation model are consistent across both lens samples:
- Mass-independent threshold: η = 0.0 in both
- Best-fit threshold: R_MW ≈ 5–6 kpc in both
- These features emerge from independent grid searches and are not guaranteed to agree

### Path forward

To achieve meaningful statistical power:
1. **More stacks:** DES Y3 (~5000 deg²) or Euclid DR1 will provide substantially more lens galaxies, enabling finer mass/size binning and increasing n while holding k fixed.
2. **Regularised models:** Shrinkage priors or hierarchical models could reduce effective k.
3. **Finer binning:** Within existing KiDS data, more mass or size bins increase n but reduce S/N per stack.
4. **Independent source catalogues:** DES Y3 uses different source galaxies, eliminating the shared-shear-field issue between KiDS and DR5.

---

## Reproducibility

To reproduce these results exactly:

```bash
cd prediction_T3_lensing
python scripts/t3b_null_bootstrap.py
```

The script reads `results/pooled_regression_results.json` (from CC-5), runs 10,000 bootstrap iterations with seed=42, and writes results to `results/null_bootstrap_results.json` plus histogram PNGs.

---

## File Manifest

| File | Description | Size |
|------|-------------|------|
| `results/null_bootstrap_results.json` | Full bootstrap results including all 10K ΔAIC values | ~524 KB |
| `results/null_bootstrap_results_hist_dr5.png` | DR5 null distribution histogram | ~67 KB |
| `results/null_bootstrap_results_hist_kids.png` | KiDS null distribution histogram | ~68 KB |
| `scripts/t3b_null_bootstrap.py` | Bootstrap script | — |
| `results/pooled_regression_results.json` | CC-5 input (pooled regression) | ~5 KB |

---

*Last updated: 2026-03-27*
