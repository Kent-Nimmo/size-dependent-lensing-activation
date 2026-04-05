#!/usr/bin/env python3
"""
CC-16c: KiDS Quantile Bootstrap (Exact f_MW from regenerated stack_x)
=====================================================================
Uses actual per-galaxy f_MW from quantile_stack_x__kids_legacy_kids.csv.
"""

import numpy as np
import pandas as pd
import json
import os
import time
from datetime import datetime

N_BOOTSTRAP = 10_000
RANDOM_SEED = 42
MASS_BINS = ["10.2\u201310.5", "10.5\u201310.8", "10.8\u201311.1"]

R_SEAM = 7.0
ETA = 0.0
OBSERVED_DAIC = 30.2
OBSERVED_DAICC = 15.4

RESULTS_DIR = "/sessions/blissful-jolly-knuth/mnt/BeastFlow/dark_matter_papers/prediction_T3_lensing/results"


def fit_wls(X, y, W_sqrt):
    X_w = X * W_sqrt[:, None]
    y_w = y * W_sqrt
    beta = np.linalg.lstsq(X_w, y_w, rcond=None)[0]
    resid_w = y_w - X_w @ beta
    rss = float(np.sum(resid_w ** 2))
    return beta, rss


def compute_aic(n, k, rss):
    if rss <= 0:
        return -np.inf
    return n * np.log(rss / n) + 2 * k


def compute_aicc(aic_val, n, k):
    denom = n - k - 1
    if denom <= 0:
        return None
    return aic_val + 2.0 * k * (k + 1) / denom


def main():
    # Load plateau
    plateau = pd.read_csv(os.path.join(RESULTS_DIR, "quantile_plateau__kids_legacy_kids.csv"))
    if "claimable" in plateau.columns:
        plateau = plateau[plateau["claimable"] == True].copy()

    sig = (plateau["A_theta_CI_high"] - plateau["A_theta_CI_low"]) / 2.0
    sig = sig.replace([np.inf, -np.inf], np.nan)
    pos = sig[sig > 0]
    sig = sig.fillna(pos.median())
    sig[sig <= 0] = pos.min()
    plateau["sigma"] = sig
    plateau["weight"] = 1.0 / np.maximum(sig.values, 1e-6) ** 2

    # Load stack_x with EXACT f_MW
    stack_x = pd.read_csv(os.path.join(RESULTS_DIR, "quantile_stack_x__kids_legacy_kids.csv"))
    sx = stack_x[
        (np.abs(stack_x["R_MW_kpc"] - R_SEAM) < 0.01) &
        (np.abs(stack_x["eta"] - ETA) < 0.01)
    ].copy()

    print(f"Stack_x rows at R_seam={R_SEAM}, eta={ETA}: {len(sx)}")

    # Merge
    merged = pd.merge(plateau, sx[["Mstar_bin", "R_G_bin", "frac_x_gt"]],
                       on=["Mstar_bin", "R_G_bin"], how="inner")
    merged = merged.dropna(subset=["A_theta", "R_G_mid", "frac_x_gt", "sigma"])
    merged = merged[merged["Mstar_bin"].isin(MASS_BINS)].reset_index(drop=True)
    merged["f_MW"] = merged["frac_x_gt"]

    n = len(merged)
    M = len(MASS_BINS)
    k_null = 2 * M
    k_act = 3 * M

    print(f"KiDS Exact Quantile Bootstrap")
    print(f"  n = {n}, k_null = {k_null}, k_act = {k_act}, n-k-1 = {n - k_act - 1}")

    y = merged["A_theta"].values
    sigma = merged["sigma"].values
    R_G = merged["R_G_mid"].values
    f_MW = merged["f_MW"].values
    mass_arr = merged["Mstar_bin"].values
    W_sqrt = np.sqrt(merged["weight"].values)

    # Print f_MW values for comparison with approximate
    print(f"\n  Per-stack f_MW values:")
    for _, row in merged.iterrows():
        print(f"    {row['Mstar_bin']} {row['R_G_bin']}: f_MW = {row['f_MW']:.4f}")

    # Design matrices
    X_null = np.zeros((n, k_null))
    X_act = np.zeros((n, k_act))
    for j, mb in enumerate(MASS_BINS):
        mask = (mass_arr == mb)
        X_null[mask, 2*j] = 1.0
        X_null[mask, 2*j + 1] = R_G[mask]
        X_act[mask, 3*j] = 1.0
        X_act[mask, 3*j + 1] = R_G[mask]
        X_act[mask, 3*j + 2] = f_MW[mask]

    # Fit real data
    beta_null, rss_null = fit_wls(X_null, y, W_sqrt)
    beta_act, rss_act = fit_wls(X_act, y, W_sqrt)
    y_null_pred = X_null @ beta_null

    aic_null = compute_aic(n, k_null, rss_null)
    aic_act = compute_aic(n, k_act, rss_act)
    delta_aic_real = aic_null - aic_act

    aicc_null = compute_aicc(aic_null, n, k_null)
    aicc_act = compute_aicc(aic_act, n, k_act)
    delta_aicc_real = (aicc_null - aicc_act) if (aicc_null is not None and aicc_act is not None) else None

    print(f"\n  Recomputed DAIC  = {delta_aic_real:.4f}")
    if delta_aicc_real is not None:
        print(f"  Recomputed DAICc = {delta_aicc_real:.4f}")
    print(f"  Observed DAIC    = {OBSERVED_DAIC}")
    print(f"  Observed DAICc   = {OBSERVED_DAICC}")

    # d_m coefficients
    for j, mb in enumerate(MASS_BINS):
        print(f"  d_m[{mb}] = {float(beta_act[3*j + 2]):.6f}")

    # Bootstrap
    print(f"\n  Running {N_BOOTSTRAP} bootstrap iterations...")
    rng = np.random.default_rng(RANDOM_SEED)
    t0 = time.time()

    daic_boot = np.zeros(N_BOOTSTRAP)
    daicc_boot = np.zeros(N_BOOTSTRAP)

    for i in range(N_BOOTSTRAP):
        noise = rng.normal(0, sigma)
        y_synth = y_null_pred + noise

        _, rss_null_b = fit_wls(X_null, y_synth, W_sqrt)
        _, rss_act_b = fit_wls(X_act, y_synth, W_sqrt)

        aic_null_b = compute_aic(n, k_null, rss_null_b)
        aic_act_b = compute_aic(n, k_act, rss_act_b)
        daic_boot[i] = aic_null_b - aic_act_b

        aicc_null_b = compute_aicc(aic_null_b, n, k_null)
        aicc_act_b = compute_aicc(aic_act_b, n, k_act)
        if aicc_null_b is not None and aicc_act_b is not None:
            daicc_boot[i] = aicc_null_b - aicc_act_b

        if (i + 1) % 2000 == 0:
            print(f"    {i+1}/{N_BOOTSTRAP} ({time.time() - t0:.1f}s)")

    elapsed = time.time() - t0

    # p-values
    p_aic_obs = float(np.mean(daic_boot >= OBSERVED_DAIC))
    p_aicc_obs = float(np.mean(daicc_boot >= OBSERVED_DAICC))
    p_aic_recomp = float(np.mean(daic_boot >= delta_aic_real))
    p_aicc_recomp = float(np.mean(daicc_boot >= delta_aicc_real)) if delta_aicc_real else None

    pctiles_aic = {f"p{p}": float(np.percentile(daic_boot, p)) for p in [50, 90, 95, 99, 99.5, 99.9]}
    pctiles_aicc = {f"p{p}": float(np.percentile(daicc_boot, p)) for p in [50, 90, 95, 99, 99.5, 99.9]}

    print(f"\n  RESULTS ({elapsed:.1f}s):")
    print(f"    p(DAIC >= {OBSERVED_DAIC} observed): {p_aic_obs}")
    print(f"    p(DAICc >= {OBSERVED_DAICC} observed): {p_aicc_obs}")
    print(f"    p(DAIC >= {delta_aic_real:.2f} recomp): {p_aic_recomp}")
    if p_aicc_recomp is not None:
        print(f"    p(DAICc >= {delta_aicc_real:.2f} recomp): {p_aicc_recomp}")
    print(f"    Null DAIC mean: {np.mean(daic_boot):.2f} +/- {np.std(daic_boot):.2f}")
    print(f"    Null DAIC 95th: {pctiles_aic['p95']:.2f}")
    print(f"    Null DAIC 99th: {pctiles_aic['p99']:.2f}")
    print(f"    Null DAIC 99.9th: {pctiles_aic['p99.9']:.2f}")
    print(f"    Null DAICc 95th: {pctiles_aicc['p95']:.2f}")
    print(f"    Null DAICc 99.9th: {pctiles_aicc['p99.9']:.2f}")

    if p_aic_obs == 0:
        print(f"    *** p < {1/N_BOOTSTRAP} ***")

    # Save
    result = {
        "dataset": "kids",
        "analysis": "quantile_sextile",
        "f_mw_method": "exact_per_galaxy",
        "note": "Exact f_MW from regenerated quantile_stack_x__kids_legacy_kids.csv",
        "n_stacks": n,
        "k_null": k_null,
        "k_act": k_act,
        "n_minus_k_minus_1": n - k_act - 1,
        "R_seam": R_SEAM,
        "eta": ETA,
        "n_bootstrap": N_BOOTSTRAP,
        "random_seed": RANDOM_SEED,
        "observed_delta_aic": OBSERVED_DAIC,
        "observed_delta_aicc": OBSERVED_DAICC,
        "recomputed_delta_aic": delta_aic_real,
        "recomputed_delta_aicc": delta_aicc_real,
        "p_value_aic_vs_observed": p_aic_obs,
        "p_value_aicc_vs_observed": p_aicc_obs,
        "p_value_aic_vs_recomputed": p_aic_recomp,
        "p_value_aicc_vs_recomputed": p_aicc_recomp,
        "percentiles_aic": pctiles_aic,
        "percentiles_aicc": pctiles_aicc,
        "bootstrap_mean_aic": float(np.mean(daic_boot)),
        "bootstrap_std_aic": float(np.std(daic_boot)),
        "bootstrap_mean_aicc": float(np.mean(daicc_boot)),
        "bootstrap_std_aicc": float(np.std(daicc_boot)),
        "bootstrap_min_aic": float(np.min(daic_boot)),
        "bootstrap_max_aic": float(np.max(daic_boot)),
        "elapsed_seconds": elapsed,
        "date": datetime.now().isoformat(),
        "comparison_with_approximate": {
            "approximate_p_aic": 0.0003,
            "approximate_method": "bin_edge_uniform_approximation",
        },
    }

    out_path = os.path.join(RESULTS_DIR, "quantile_bootstrap_kids_exact.json")
    with open(out_path, "w") as f:
        json.dump(result, f, indent=2)
    print(f"\n  Saved: {out_path}")


if __name__ == "__main__":
    main()
