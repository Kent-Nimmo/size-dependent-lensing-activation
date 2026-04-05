#!/usr/bin/env python3
"""
CC-15: Re-run KiDS quantile grid scan from preserved plateau data.
====================================================================

The CC-14 script overwrote quantile_scan__kids_legacy.csv with DR5 data.
This script recovers the KiDS scan by re-running the 231-point grid
regression on the 18 preserved KiDS plateau stacks.

No shear measurement needed — just pooled WLS at each (R_seam, eta).

INPUT:  results/quantile_plateau__kids_legacy_kids.csv  (18 KiDS stacks)
OUTPUT: results/quantile_scan__kids_legacy_KIDS.csv     (231-row grid scan)
        results/quantile_rerun_kids_legacy_kids.json    (structured results)

RUNTIME: ~30 seconds (CPU only)
"""

import numpy as np
import pandas as pd
import json
import os
import sys
from datetime import datetime

# ==============================================================================
# CONFIGURATION
# ==============================================================================

MASS_BINS = ["10.2\u201310.5", "10.5\u201310.8", "10.8\u201311.1"]

R_SEAM_VALUES = np.arange(2.0, 12.5, 0.5)   # 21 values: 2.0, 2.5, ..., 12.0
ETA_VALUES = np.arange(-0.25, 0.30, 0.05)    # 11 values: -0.25, -0.20, ..., +0.25

M_REF = 6e10  # Milky Way stellar mass in M_sun

# Mass bin midpoints in linear M_sun (for eta scaling)
MASS_BIN_MIDS = {
    "10.2\u201310.5": 10**10.35,
    "10.5\u201310.8": 10**10.65,
    "10.8\u201311.1": 10**10.95,
}

# ==============================================================================
# PATHS (try sandbox first, then Windows)
# ==============================================================================

def find_results_dir():
    candidates = [
        # Sandbox (Cowork)
        "/sessions/blissful-jolly-knuth/mnt/BeastFlow/dark_matter_papers/prediction_T3_lensing/results",
        # Windows (CC)
        r"C:\Users\kent\BeastFlow\dark_matter_papers\prediction_T3_lensing\results",
        # Relative
        os.path.join(os.path.dirname(__file__), "..", "results"),
    ]
    for c in candidates:
        if os.path.isdir(c):
            return c
    raise FileNotFoundError("Cannot find results directory")


# ==============================================================================
# WLS REGRESSION (matches CC-5/CC-7 exactly)
# ==============================================================================

def fit_wls(X, y, W_sqrt):
    """Weighted least squares via transformed OLS."""
    X_w = X * W_sqrt[:, None]
    y_w = y * W_sqrt
    result = np.linalg.lstsq(X_w, y_w, rcond=None)
    beta = result[0]
    resid_w = y_w - X_w @ beta
    rss = float(np.sum(resid_w ** 2))
    return beta, rss


def compute_aic(n, k, rss):
    if rss <= 0:
        return -np.inf
    return n * np.log(rss / n) + 2 * k


def compute_aicc(aic, n, k):
    denom = n - k - 1
    if denom <= 0:
        return None
    return aic + 2.0 * k * (k + 1) / denom


def build_design_matrices(df, mass_bins, f_mw_col):
    """Build null (k=2M) and activation (k=3M) design matrices."""
    n = len(df)
    M = len(mass_bins)
    X_null = np.zeros((n, 2 * M))
    X_act = np.zeros((n, 3 * M))

    for j, mb in enumerate(mass_bins):
        mask = (df["Mstar_bin"] == mb).values
        rg = df.loc[mask, "R_G_mid"].values

        X_null[mask, 2*j] = 1.0
        X_null[mask, 2*j + 1] = rg

        X_act[mask, 3*j] = 1.0
        X_act[mask, 3*j + 1] = rg
        X_act[mask, 3*j + 2] = df.loc[mask, f_mw_col].values

    return X_null, X_act


def run_pooled_regression_at_grid_point(plateau_df, R_seam, eta):
    """
    For a given (R_seam, eta), compute f_MW for each stack, then run pooled WLS.
    Returns dict with delta_aic, delta_aicc, n_stacks, d_m_summary, or None if fails.
    """
    # Compute R_MW threshold for each mass bin
    df = plateau_df.copy()

    # Compute f_MW: fraction of galaxies above threshold
    # For quantile stacks, R_G_mid is the median R_G of the bin.
    # f_MW = 1 if R_G_mid >= R_MW, else 0 (sharp threshold on bin median)
    # Actually, we need to compute activation fraction from the bin edges.
    # With sextile bins, the approach is: for each stack, compute
    # f_MW = fraction of bin range above R_MW threshold.
    #
    # Simpler and matching the CC-14 approach: use the stack_x table.
    # But we don't HAVE the stack_x table for KiDS (it was overwritten).
    #
    # Alternative: compute f_MW directly from R_G_mid and bin edges.
    # For a uniform distribution within each sextile bin:
    #   f_MW = max(0, min(1, (R_G_high - R_MW) / (R_G_high - R_G_low)))
    #
    # But we don't have the bin edges in the plateau CSV — only R_G_mid.
    # The stack_id column has the bin edges encoded: "1.5-3.2_10.2-10.5"
    #
    # Let's extract bin edges from stack_id.

    f_mw_values = []
    for _, row in df.iterrows():
        mb = row["Mstar_bin"]
        M_star = MASS_BIN_MIDS[mb]
        R_MW = R_seam * (M_star / M_REF) ** eta

        # Extract R_G bin edges from stack_id (format: "R_low-R_high_Mstar")
        # or from R_G_bin (format: "R_low-R_high")
        rg_bin = row["R_G_bin"]
        parts = rg_bin.replace("\u2013", "-").split("-")
        try:
            rg_low = float(parts[0])
            rg_high = float(parts[1])
        except (ValueError, IndexError):
            f_mw_values.append(0.5)
            continue

        # Fraction of bin above threshold (uniform approximation)
        if R_MW <= rg_low:
            f_mw = 1.0
        elif R_MW >= rg_high:
            f_mw = 0.0
        else:
            f_mw = (rg_high - R_MW) / (rg_high - rg_low)

        f_mw_values.append(f_mw)

    df["f_MW"] = f_mw_values

    # Filter to claimable stacks with valid data
    valid = df.dropna(subset=["A_theta", "R_G_mid", "f_MW", "sigma"])
    valid = valid[valid["Mstar_bin"].isin(MASS_BINS)].reset_index(drop=True)

    n = len(valid)
    M = len(MASS_BINS)
    k_null = 2 * M
    k_act = 3 * M

    if n <= k_act:
        return None

    y = valid["A_theta"].values
    W_sqrt = np.sqrt(valid["weight"].values)

    X_null, X_act = build_design_matrices(valid, MASS_BINS, "f_MW")

    beta_null, rss_null = fit_wls(X_null, y, W_sqrt)
    beta_act, rss_act = fit_wls(X_act, y, W_sqrt)

    aic_null = compute_aic(n, k_null, rss_null)
    aic_act = compute_aic(n, k_act, rss_act)
    delta_aic = aic_null - aic_act

    aicc_null = compute_aicc(aic_null, n, k_null)
    aicc_act = compute_aicc(aic_act, n, k_act)
    delta_aicc = None
    if aicc_null is not None and aicc_act is not None:
        delta_aicc = aicc_null - aicc_act

    # Extract d_m coefficients
    d_m_summary = {}
    for j, mb in enumerate(MASS_BINS):
        d_val = float(beta_act[3*j + 2])
        # SE computation
        resid = y - X_act @ beta_act
        w_resid = resid * W_sqrt
        rss_w = float(np.sum(w_resid**2))
        dof = max(n - k_act, 1)
        sigma2 = rss_w / dof
        try:
            XtWX = (X_act * W_sqrt[:, None]).T @ (X_act * W_sqrt[:, None])
            cov = sigma2 * np.linalg.inv(XtWX)
            se = float(np.sqrt(max(cov[3*j+2, 3*j+2], 0)))
        except np.linalg.LinAlgError:
            se = float("nan")
        t_stat = d_val / se if se > 0 else float("nan")
        d_m_summary[mb] = {"d_m": d_val, "se": se, "t_stat": t_stat}

    return {
        "n_stacks": n,
        "M_bins": M,
        "k_null": k_null,
        "k_act": k_act,
        "rss_null": rss_null,
        "rss_act": rss_act,
        "aic_null": aic_null,
        "aic_act": aic_act,
        "delta_aic": delta_aic,
        "aicc_null": aicc_null,
        "aicc_act": aicc_act,
        "delta_aicc": delta_aicc,
        "d_m_summary": d_m_summary,
    }


# ==============================================================================
# MAIN
# ==============================================================================

def main():
    results_dir = find_results_dir()
    plateau_path = os.path.join(results_dir, "quantile_plateau__kids_legacy_kids.csv")

    if not os.path.exists(plateau_path):
        print(f"ERROR: Cannot find KiDS plateau file at {plateau_path}")
        sys.exit(1)

    print("=" * 70)
    print("CC-15: KiDS Quantile Grid Scan Re-run")
    print("=" * 70)
    print(f"  Plateau: {plateau_path}")
    print(f"  Grid: {len(R_SEAM_VALUES)} R_seam x {len(ETA_VALUES)} eta = {len(R_SEAM_VALUES)*len(ETA_VALUES)} points")

    # Load plateau data
    plateau = pd.read_csv(plateau_path)
    if "claimable" in plateau.columns:
        plateau = plateau[plateau["claimable"] == True].copy()

    # Compute sigma and weight
    sig = (plateau["A_theta_CI_high"] - plateau["A_theta_CI_low"]) / 2.0
    sig = sig.replace([np.inf, -np.inf], np.nan)
    pos = sig[sig > 0]
    if len(pos) > 0:
        sig = sig.fillna(pos.median())
        sig[sig <= 0] = pos.min()
    else:
        sig[:] = 1e-3
    plateau["sigma"] = sig
    plateau["weight"] = 1.0 / np.maximum(sig.values, 1e-6) ** 2

    print(f"  Loaded {len(plateau)} claimable stacks")
    for mb in MASS_BINS:
        n_mb = (plateau["Mstar_bin"] == mb).sum()
        print(f"    {mb}: {n_mb} stacks")

    # Run grid scan
    scan_results = []
    best_daic = -np.inf
    best_params = None

    for R_seam in R_SEAM_VALUES:
        for eta_val in ETA_VALUES:
            result = run_pooled_regression_at_grid_point(plateau, float(R_seam), float(eta_val))
            if result is None:
                continue

            scan_results.append({
                "R_seam": float(R_seam),
                "eta": float(eta_val),
                "delta_aic": result["delta_aic"],
                "delta_aicc": result["delta_aicc"],
                "n_stacks": result["n_stacks"],
            })

            if result["delta_aic"] > best_daic:
                best_daic = result["delta_aic"]
                best_params = {
                    "R_seam": float(R_seam),
                    "eta": float(eta_val),
                    "result": result,
                }

    # Save scan CSV
    scan_df = pd.DataFrame(scan_results)
    scan_path = os.path.join(results_dir, "quantile_scan__kids_legacy_KIDS.csv")
    scan_df.to_csv(scan_path, index=False)
    print(f"\n  Saved: {scan_path}")
    print(f"  Grid points computed: {len(scan_results)}")

    if best_params:
        bp = best_params
        r = bp["result"]
        print(f"\n  BEST FIT:")
        print(f"    R_seam = {bp['R_seam']:.1f} kpc")
        print(f"    eta    = {bp['eta']:.2f}")
        print(f"    DAIC   = {r['delta_aic']:.2f}")
        if r["delta_aicc"] is not None:
            print(f"    DAICc  = {r['delta_aicc']:.2f}")
        print(f"    n      = {r['n_stacks']}")
        print(f"\n  Per-bin d_m:")
        for mb, dm in r["d_m_summary"].items():
            print(f"    {mb}: d_m = {dm['d_m']:.6f}  SE = {dm['se']:.6f}  t = {dm['t_stat']:.2f}")

        # Save structured JSON
        json_output = {
            "task": "CC-15: KiDS quantile grid scan re-run",
            "date": datetime.now().isoformat(),
            "sample": "kids",
            "n_stacks": r["n_stacks"],
            "best_fit": {
                "R_seam": bp["R_seam"],
                "eta": bp["eta"],
                "result": r,
            },
            "n_grid_points": len(scan_results),
        }
        json_path = os.path.join(results_dir, "quantile_rerun_kids_legacy_kids.json")
        with open(json_path, "w") as f:
            json.dump(json_output, f, indent=2, default=str)
        print(f"\n  Saved: {json_path}")

    print(f"\nCC-15 COMPLETE")


if __name__ == "__main__":
    main()
