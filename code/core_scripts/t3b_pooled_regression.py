#!/usr/bin/env python3
# -*- coding: utf-8 -*-
import sys, io
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
"""
CC-5: Pooled / hierarchical WLS regression across ALL mass bins simultaneously.

Model (activation):
    A_θ = Σ_m [ a_m·I_m  +  b_m·I_m·R_G  +  d_m·I_m·f_MW ] + ε

Model (null / size-only):
    A_θ = Σ_m [ a_m·I_m  +  b_m·I_m·R_G ] + ε

Weights: w = 1/σ² where σ is the half-width of the 16–84% CI on A_θ.

AIC formula (consistent with t3b_run_activation_tests.py):
    AIC = n·ln(RSS/n) + 2k
    where RSS = Σ_i w_i (y_i - ŷ_i)²

AICc (finite-sample correction):
    AICc = AIC + 2k(k+1)/(n-k-1)
    Only finite when n > k+1.

Outputs pooled_regression_results.json to the paper results directory.
"""

import numpy as np
import pandas as pd
import json
import os

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
REPO = "C:/Users/kent/BeastFlow/Absolute Relativity files/AR_V2_v2.5_sims/V2 Simulation Repositories/T3-T3b/V2_t3_repo_v3"
OUTPUTS = os.path.join(REPO, "outputs")
PAPER_RESULTS = "C:/Users/kent/BeastFlow/dark_matter_papers/prediction_T3_lensing/results"

RG_MIDS = {"1.5\u20133.0": 2.25, "3.0\u20135.0": 4.0, "5.0\u20138.0": 6.5, "8.0\u201312.0": 10.0}

DATASETS = {
    "dr5": {
        "plateau": os.path.join(OUTPUTS, "lensing_plateau__dr5.csv"),
        "stack_x": os.path.join(OUTPUTS, "t3b_stack_x__dr5.csv"),
        "R_MW_kpc": 6.0,
        "eta": 0.0,
    },
    "kids": {
        "plateau": os.path.join(OUTPUTS, "lensing_plateau__kids.csv"),
        "stack_x": os.path.join(OUTPUTS, "t3b_stack_x__kids.csv"),
        "R_MW_kpc": 5.0,
        "eta": 0.0,
    },
}


# ---------------------------------------------------------------------------
# Data loading
# ---------------------------------------------------------------------------

def load_plateau(path):
    P = pd.read_csv(path)
    if "claimable" in P.columns:
        P = P[P["claimable"] == True].copy()
    P["RG_mid"] = P["R_G_bin"].map(RG_MIDS)

    # 1-sigma from 16-84% CI half-width
    sig = (P["A_theta_CI_high"] - P["A_theta_CI_low"]) / 2.0
    sig = sig.replace([np.inf, -np.inf], np.nan)
    pos = sig[sig > 0]
    if len(pos) > 0:
        sig = sig.fillna(pos.median())
        sig[sig <= 0] = pos.min()
    else:
        sig[:] = 1e-3
    P["sigma"] = sig
    return P


def load_stack_x(path, R_MW_kpc, eta):
    Xall = pd.read_csv(path)
    X = Xall[(Xall["R_MW_kpc"] == R_MW_kpc) & (Xall["eta"] == eta)].copy()
    if len(X) == 0:
        raise ValueError(f"No stack_x rows for R_MW_kpc={R_MW_kpc}, eta={eta} in {path}")
    return X


def merge_data(plateau, stack_x):
    M = pd.merge(plateau, stack_x[["Mstar_bin", "R_G_bin", "frac_x_gt"]],
                 on=["Mstar_bin", "R_G_bin"], how="inner")
    M = M.dropna(subset=["A_theta", "RG_mid", "frac_x_gt", "sigma"])
    M = M.reset_index(drop=True)
    return M


# ---------------------------------------------------------------------------
# WLS utilities
# ---------------------------------------------------------------------------

def wls_fit(X, y, w):
    """
    Weighted least squares.

    Returns
    -------
    beta : ndarray  shape (k,)
    yhat : ndarray  shape (n,)
    rss  : float    weighted residual sum of squares Σ w_i e_i²
    aic  : float    n·ln(RSS/n) + 2k
    cov  : ndarray  shape (k,k)  estimated covariance of beta
    se   : ndarray  shape (k,)   standard errors of beta
    """
    n, k = X.shape
    W = np.diag(w)
    XtW = X.T @ W
    XtWX = XtW @ X
    XtWy = XtW @ y

    try:
        XtWX_inv = np.linalg.inv(XtWX)
        beta = XtWX_inv @ XtWy
    except np.linalg.LinAlgError:
        beta = np.linalg.lstsq(XtWX, XtWy, rcond=None)[0]
        XtWX_inv = np.linalg.pinv(XtWX)

    yhat = X @ beta
    resid = y - yhat
    rss = float(np.sum(w * resid**2))

    aic = n * np.log(max(rss / n, 1e-300)) + 2 * k

    # residual variance: σ² = RSS/(n-k)
    dof = max(n - k, 1)
    sigma2 = rss / dof
    cov = sigma2 * XtWX_inv
    se = np.sqrt(np.maximum(np.diag(cov), 0))

    return beta, yhat, rss, aic, cov, se


def aicc(aic, n, k):
    """Finite-sample AIC correction. Returns NaN when n <= k+1."""
    denom = n - k - 1
    if denom <= 0:
        return float("nan")
    return aic + 2.0 * k * (k + 1) / denom


# ---------------------------------------------------------------------------
# Design matrices
# ---------------------------------------------------------------------------

def build_design_matrices(df, mass_bins):
    """
    Build null and activation design matrices with per-bin indicator variables.

    Null (size-only):
        columns: [I_m1, I_m1·RG, I_m2, I_m2·RG, ...]  → 2·M columns

    Activation:
        columns: [I_m1, I_m1·RG, I_m1·f_MW, I_m2, ...]  → 3·M columns

    Returns X_null, X_act, col_names_null, col_names_act
    """
    n = len(df)
    M = len(mass_bins)

    X_null = np.zeros((n, 2 * M))
    X_act  = np.zeros((n, 3 * M))

    col_null = []
    col_act  = []

    for mi, mb in enumerate(mass_bins):
        indicator = (df["Mstar_bin"] == mb).to_numpy().astype(float)
        rg_col    = indicator * df["RG_mid"].to_numpy()
        fmw_col   = indicator * df["frac_x_gt"].to_numpy()

        # null
        X_null[:, 2*mi]   = indicator
        X_null[:, 2*mi+1] = rg_col
        col_null += [f"a_{mb}", f"b_{mb}"]

        # activation
        X_act[:, 3*mi]   = indicator
        X_act[:, 3*mi+1] = rg_col
        X_act[:, 3*mi+2] = fmw_col
        col_act += [f"a_{mb}", f"b_{mb}", f"d_{mb}"]

    return X_null, X_act, col_null, col_act


# ---------------------------------------------------------------------------
# Main regression per dataset
# ---------------------------------------------------------------------------

def run_pooled_regression(dataset_name, cfg):
    print(f"\n{'='*60}")
    print(f"  Dataset: {dataset_name.upper()}")
    print(f"  Best (R_MW_kpc={cfg['R_MW_kpc']}, eta={cfg['eta']})")
    print(f"{'='*60}")

    plateau  = load_plateau(cfg["plateau"])
    stack_x  = load_stack_x(cfg["stack_x"], cfg["R_MW_kpc"], cfg["eta"])
    df       = merge_data(plateau, stack_x)

    mass_bins = sorted(df["Mstar_bin"].unique())
    print(f"  Claimable stacks (n): {len(df)}")
    print(f"  Mass bins (M):        {len(mass_bins)}")
    for mb in mass_bins:
        sub = df[df["Mstar_bin"] == mb]
        print(f"    {mb}: {len(sub)} stacks, R_G_bins = {list(sub['R_G_bin'])}")

    n  = len(df)
    M  = len(mass_bins)
    k_null = 2 * M
    k_act  = 3 * M
    print(f"\n  k_null={k_null}, k_act={k_act}, n={n}")
    if n <= k_act + 1:
        print(f"  WARNING: n ({n}) <= k_act+1 ({k_act+1}) — AICc correction is undefined for activation model.")
    if n <= k_null + 1:
        print(f"  WARNING: n ({n}) <= k_null+1 ({k_null+1}) — AICc correction is undefined for null model.")

    y = df["A_theta"].to_numpy()
    w = 1.0 / np.maximum(df["sigma"].to_numpy(), 1e-6) ** 2

    X_null, X_act, col_null, col_act = build_design_matrices(df, mass_bins)

    # Fit models
    beta_null, yhat_null, rss_null, aic_null, cov_null, se_null = wls_fit(X_null, y, w)
    beta_act,  yhat_act,  rss_act,  aic_act,  cov_act,  se_act  = wls_fit(X_act,  y, w)

    aicc_null = aicc(aic_null, n, k_null)
    aicc_act  = aicc(aic_act,  n, k_act)

    delta_aic  = aic_null  - aic_act   # positive = activation preferred
    delta_aicc = aicc_null - aicc_act  # NaN if activation model is saturated

    print(f"\n  AIC_null  = {aic_null:.4f}  (RSS={rss_null:.6g})")
    print(f"  AIC_act   = {aic_act:.4f}   (RSS={rss_act:.6g})")
    print(f"  ΔAIC      = {delta_aic:.4f}  (positive → activation model preferred)")

    if np.isfinite(aicc_null) and np.isfinite(aicc_act):
        print(f"  AICc_null = {aicc_null:.4f}")
        print(f"  AICc_act  = {aicc_act:.4f}")
        print(f"  ΔAICc     = {delta_aicc:.4f}")
    elif np.isfinite(aicc_null):
        print(f"  AICc_null = {aicc_null:.4f}")
        print(f"  AICc_act  = undefined (n <= k_act+1)")
        print(f"  ΔAICc     = undefined; reporting ΔAIC instead")
    else:
        print(f"  AICc: undefined for both models")

    # Per-bin d_m coefficients
    print(f"\n  Per-bin activation coefficients d_m (frac_x_gt slope):")
    d_coeffs = {}
    for mi, mb in enumerate(mass_bins):
        idx = 3 * mi + 2  # position of d_m in activation coefficient vector
        d_val = float(beta_act[idx])
        d_se  = float(se_act[idx])
        t_stat = d_val / d_se if d_se > 0 else float("nan")
        print(f"    {mb}: d_m = {d_val:.6f}  SE = {d_se:.6f}  t = {t_stat:.3f}")
        d_coeffs[mb] = {"d_m": d_val, "se": d_se, "t_stat": t_stat}

    # Per-bin a_m and b_m for completeness
    all_coeffs = {}
    for mi, mb in enumerate(mass_bins):
        a_val = float(beta_act[3*mi])
        b_val = float(beta_act[3*mi+1])
        d_val = float(beta_act[3*mi+2])
        a_se  = float(se_act[3*mi])
        b_se  = float(se_act[3*mi+1])
        d_se  = float(se_act[3*mi+2])
        all_coeffs[mb] = {
            "a_m": a_val, "a_se": a_se,
            "b_m": b_val, "b_se": b_se,
            "d_m": d_val, "d_se": d_se,
            "t_stat_dm": d_val / d_se if d_se > 0 else float("nan"),
        }

    # Null model coefficients
    null_coeffs = {}
    for mi, mb in enumerate(mass_bins):
        null_coeffs[mb] = {
            "a_m": float(beta_null[2*mi]),    "a_se": float(se_null[2*mi]),
            "b_m": float(beta_null[2*mi+1]),  "b_se": float(se_null[2*mi+1]),
        }

    # dof for residuals
    dof_act  = max(n - k_act,  1)
    dof_null = max(n - k_null, 1)

    result = {
        "dataset": dataset_name,
        "R_MW_kpc": cfg["R_MW_kpc"],
        "eta": cfg["eta"],
        "n_stacks": n,
        "mass_bins": mass_bins,
        "M_bins": M,
        "k_null": k_null,
        "k_act": k_act,
        "dof_null": dof_null,
        "dof_act": dof_act,
        "rss_null": float(rss_null),
        "rss_act": float(rss_act),
        "aic_null": float(aic_null),
        "aic_act": float(aic_act),
        "delta_aic": float(delta_aic),
        "aicc_null": float(aicc_null) if np.isfinite(aicc_null) else None,
        "aicc_act":  float(aicc_act)  if np.isfinite(aicc_act)  else None,
        "delta_aicc": float(delta_aicc) if np.isfinite(delta_aicc) else None,
        "aicc_note": ("AICc_act undefined: n <= k_act+1" if not np.isfinite(aicc_act) else ""),
        "per_bin_coefficients_activation": all_coeffs,
        "per_bin_coefficients_null": null_coeffs,
        "d_m_summary": d_coeffs,
    }
    return result


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

def main():
    all_results = {}

    for name, cfg in DATASETS.items():
        try:
            res = run_pooled_regression(name, cfg)
            all_results[name] = res
        except Exception as e:
            print(f"ERROR processing {name}: {e}")
            import traceback; traceback.print_exc()

    # Summary comparison
    print("\n" + "="*60)
    print("  SUMMARY: Pooled ΔAICc comparison")
    print("="*60)
    for name, res in all_results.items():
        delta = res.get("delta_aicc")
        delta_aic = res.get("delta_aic")
        note = res.get("aicc_note", "")
        if delta is not None:
            print(f"  {name.upper()}: ΔAICc = {delta:.3f}  (ΔAIC = {delta_aic:.3f})")
        else:
            print(f"  {name.upper()}: ΔAIC = {delta_aic:.3f}  [AICc undefined — {note}]")
        for mb, dc in res["d_m_summary"].items():
            print(f"    {mb}: d_m = {dc['d_m']:+.4f}  SE = {dc['se']:.4f}  t = {dc['t_stat']:.2f}")

    # Save results
    out_path = os.path.join(PAPER_RESULTS, "pooled_regression_results.json")
    with open(out_path, "w") as f:
        json.dump(all_results, f, indent=2)
    print(f"\n[saved] {out_path}")


if __name__ == "__main__":
    main()
