#!/usr/bin/env python3
"""
CC-16b: KiDS Quantile Bootstrap (Approximate f_MW from bin edges)
=================================================================
Runs 10,000 bootstrap iterations on the 18 KiDS quantile plateau stacks.
Uses bin-edge f_MW approximation since the KiDS stack_x was overwritten.

The exact bootstrap using per-galaxy f_MW requires CC to regenerate the
KiDS stack_x file first. This approximate version provides a valid
p-value estimate; the exact version is a robustness check.
"""

import numpy as np
import pandas as pd
import json
import os
import time
from datetime import datetime

# Config
N_BOOTSTRAP = 10_000
RANDOM_SEED = 42
MASS_BINS = ["10.2\u201310.5", "10.5\u201310.8", "10.8\u201311.1"]
M_REF = 6e10
MASS_BIN_MIDS = {
    "10.2\u201310.5": 10**10.35,
    "10.5\u201310.8": 10**10.65,
    "10.8\u201311.1": 10**10.95,
}

# KiDS quantile best-fit from CC-14
R_SEAM = 7.0
ETA = 0.0

# Observed values from CC-14
OBSERVED_DAIC = 30.2
OBSERVED_DAICC = 15.4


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
    results_dir = "/sessions/blissful-jolly-knuth/mnt/BeastFlow/dark_matter_papers/prediction_T3_lensing/results"
    plateau_path = os.path.join(results_dir, "quantile_plateau__kids_legacy_kids.csv")

    plateau = pd.read_csv(plateau_path)
    if "claimable" in plateau.columns:
        plateau = plateau[plateau["claimable"] == True].copy()

    # sigma and weight
    sig = (plateau["A_theta_CI_high"] - plateau["A_theta_CI_low"]) / 2.0
    sig = sig.replace([np.inf, -np.inf], np.nan)
    pos = sig[sig > 0]
    sig = sig.fillna(pos.median())
    sig[sig <= 0] = pos.min()
    plateau["sigma"] = sig
    plateau["weight"] = 1.0 / np.maximum(sig.values, 1e-6) ** 2

    # Compute f_MW from bin edges
    f_mw_values = []
    for _, row in plateau.iterrows():
        mb = row["Mstar_bin"]
        M_star = MASS_BIN_MIDS[mb]
        R_MW = R_SEAM * (M_star / M_REF) ** ETA  # eta=0 so R_MW = R_SEAM = 7.0

        rg_bin = row["R_G_bin"]
        parts = rg_bin.replace("\u2013", "-").split("-")
        rg_low = float(parts[0])
        rg_high = float(parts[1])

        if R_MW <= rg_low:
            f_mw = 1.0
        elif R_MW >= rg_high:
            f_mw = 0.0
        else:
            f_mw = (rg_high - R_MW) / (rg_high - rg_low)
        f_mw_values.append(f_mw)

    plateau["f_MW"] = f_mw_values

    valid = plateau[plateau["Mstar_bin"].isin(MASS_BINS)].reset_index(drop=True)
    n = len(valid)
    M = len(MASS_BINS)
    k_null = 2 * M
    k_act = 3 * M

    print(f"KiDS Quantile Bootstrap (approximate f_MW)")
    print(f"  n = {n}, k_null = {k_null}, k_act = {k_act}, n-k-1 = {n - k_act - 1}")
    print(f"  R_seam = {R_SEAM}, eta = {ETA}")

    y = valid["A_theta"].values
    sigma = valid["sigma"].values
    R_G = valid["R_G_mid"].values
    f_MW = valid["f_MW"].values
    mass_arr = valid["Mstar_bin"].values
    W_sqrt = np.sqrt(valid["weight"].values)

    # Build design matrices
    X_null = np.zeros((n, k_null))
    X_act = np.zeros((n, k_act))
    for j, mb in enumerate(MASS_BINS):
        mask = (mass_arr == mb)
        X_null[mask, 2*j] = 1.0
        X_null[mask, 2*j + 1] = R_G[mask]
        X_act[mask, 3*j] = 1.0
        X_act[mask, 3*j + 1] = R_G[mask]
        X_act[mask, 3*j + 2] = f_MW[mask]

    # Fit null to real data
    beta_null, rss_null = fit_wls(X_null, y, W_sqrt)
    beta_act, rss_act = fit_wls(X_act, y, W_sqrt)
    y_null_pred = X_null @ beta_null

    aic_null = compute_aic(n, k_null, rss_null)
    aic_act = compute_aic(n, k_act, rss_act)
    delta_aic_real = aic_null - aic_act

    aicc_null = compute_aicc(aic_null, n, k_null)
    aicc_act = compute_aicc(aic_act, n, k_act)
    delta_aicc_real = aicc_null - aicc_act if (aicc_null and aicc_act) else None

    print(f"  Recomputed DAIC  = {delta_aic_real:.4f}")
    print(f"  Recomputed DAICc = {delta_aicc_real:.4f}" if delta_aicc_real else "  DAICc undefined")
    print(f"  Observed DAIC    = {OBSERVED_DAIC}")
    print(f"  Observed DAICc   = {OBSERVED_DAICC}")

    # d_m coefficients
    for j, mb in enumerate(MASS_BINS):
        d_val = float(beta_act[3*j + 2])
        print(f"  d_m[{mb}] = {d_val:.6f}")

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
        else:
            daicc_boot[i] = np.nan

        if (i + 1) % 2000 == 0:
            elapsed = time.time() - t0
            print(f"    {i+1}/{N_BOOTSTRAP} ({elapsed:.1f}s)")

    elapsed = time.time() - t0
    print(f"  Done in {elapsed:.1f}s")

    # p-values
    p_aic = float(np.mean(daic_boot >= OBSERVED_DAIC))
    p_aicc = float(np.nanmean(daicc_boot >= OBSERVED_DAICC))
    p_aic_recomp = float(np.mean(daic_boot >= delta_aic_real))
    p_aicc_recomp = float(np.nanmean(daicc_boot >= delta_aicc_real)) if delta_aicc_real else None

    pctiles_aic = {f"p{p}": float(np.percentile(daic_boot, p)) for p in [50, 90, 95, 99, 99.5, 99.9]}
    pctiles_aicc = {f"p{p}": float(np.nanpercentile(daicc_boot, p)) for p in [50, 90, 95, 99, 99.5, 99.9]}

    print(f"\n  RESULTS:")
    print(f"    p(DAIC >= {OBSERVED_DAIC}):  {p_aic}")
    print(f"    p(DAICc >= {OBSERVED_DAICC}): {p_aicc}")
    print(f"    p(DAIC >= {delta_aic_real:.2f} recomp): {p_aic_recomp}")
    print(f"    Null DAIC mean: {np.mean(daic_boot):.2f} +/- {np.std(daic_boot):.2f}")
    print(f"    Null DAIC 95th: {pctiles_aic['p95']:.2f}")
    print(f"    Null DAIC 99th: {pctiles_aic['p99']:.2f}")
    print(f"    Null DAIC 99.9th: {pctiles_aic['p99.9']:.2f}")
    print(f"    Null DAICc 95th: {pctiles_aicc['p95']:.2f}")
    print(f"    Null DAICc 99.9th: {pctiles_aicc['p99.9']:.2f}")

    if p_aic == 0:
        print(f"    *** p < {1/N_BOOTSTRAP} ***")

    # Save
    result = {
        "dataset": "kids",
        "analysis": "quantile_sextile",
        "f_mw_method": "bin_edge_approximation",
        "note": "Approximate f_MW computed from bin edges. Exact bootstrap requires regenerated KiDS stack_x from patched cc_quantile_rerun script.",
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
        "p_value_aic": p_aic,
        "p_value_aicc": p_aicc,
        "p_value_aic_recomputed": p_aic_recomp,
        "p_value_aicc_recomputed": p_aicc_recomp,
        "percentiles_aic": pctiles_aic,
        "percentiles_aicc": pctiles_aicc,
        "bootstrap_mean_aic": float(np.mean(daic_boot)),
        "bootstrap_std_aic": float(np.std(daic_boot)),
        "bootstrap_mean_aicc": float(np.nanmean(daicc_boot)),
        "bootstrap_std_aicc": float(np.nanstd(daicc_boot)),
        "bootstrap_min_aic": float(np.min(daic_boot)),
        "bootstrap_max_aic": float(np.max(daic_boot)),
        "date": datetime.now().isoformat(),
    }

    out_path = os.path.join(results_dir, "quantile_bootstrap_kids_approx.json")
    with open(out_path, "w") as f:
        json.dump(result, f, indent=2)
    print(f"\n  Saved: {out_path}")


if __name__ == "__main__":
    main()
