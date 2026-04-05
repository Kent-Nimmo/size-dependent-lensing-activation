#!/usr/bin/env python3
"""
CC-11: Cross-Validation Reversal
=================================

Reverses the train/validate roles: train on DR5, validate on KiDS.
If the reversed analysis shows the same structural features (η=0, R_MW≈5-6 kpc,
low-mass silence) but reversed direction, this confirms the discrepancy is
lens-sample-driven, not training-order-driven.

Uses the same pooled WLS regression as CC-5.

Usage:
    python cc_cross_validation_reversal.py [--base-dir /path/to/prediction_T3_lensing]

Output:
    results/cross_validation_reversed.json
"""

import os
import sys
import json
import argparse
import numpy as np
from datetime import datetime

# ==============================================================================
# CONFIGURATION
# ==============================================================================

# Mass bins (same as main analysis)
MASS_BINS = ["10.2-10.5", "10.5-10.8", "10.8-11.1"]

# Parameter grid (same as pre-registered)
R_SEAM_VALUES = np.arange(2.0, 12.5, 0.5)  # 2.0 to 12.0 in steps of 0.5
ETA_VALUES = np.arange(-0.25, 0.30, 0.05)    # -0.25 to +0.25 in steps of 0.05

# Reference mass for activation threshold
M_REF = 6e10  # Milky Way stellar mass

# Default base directory
DEFAULT_BASE = os.path.expanduser(
    r"C:\Users\kent\BeastFlow\dark_matter_papers\prediction_T3_lensing"
)


# ==============================================================================
# FUNCTIONS
# ==============================================================================

def load_stack_data(base_dir, sample="dr5"):
    """
    Load plateau amplitudes and stack properties for a given sample.
    Returns DataFrame with columns: mass_bin, size_bin, A_theta, A_theta_err, R_G, f_MW
    """
    import pandas as pd

    # Try to find the relevant CSV files
    # The pipeline structure may vary — adapt paths as needed
    t3_dir = os.path.join(base_dir, "..", "T3-T3b", "V2_t3_repo_v3")
    results_dir = os.path.join(base_dir, "results")

    # Look for plateau and stack_x files
    plateau_file = None
    stack_x_file = None

    for search_dir in [results_dir, t3_dir, os.path.join(t3_dir, "outputs")]:
        if not os.path.isdir(search_dir):
            continue
        for f in os.listdir(search_dir):
            fl = f.lower()
            if f"plateau__{sample}" in fl or f"plateau_{sample}" in fl:
                plateau_file = os.path.join(search_dir, f)
            if f"stack_x__{sample}" in fl or f"stack_x_{sample}" in fl:
                stack_x_file = os.path.join(search_dir, f)

    if not plateau_file or not stack_x_file:
        print(f"  Warning: Could not find data files for {sample}")
        print(f"  Searched: {[results_dir, t3_dir]}")
        print(f"  Found plateau: {plateau_file}")
        print(f"  Found stack_x: {stack_x_file}")
        return None

    print(f"  Loading {sample}: plateau={os.path.basename(plateau_file)}, stack_x={os.path.basename(stack_x_file)}")

    plateau = pd.read_csv(plateau_file)
    stack_x = pd.read_csv(stack_x_file)

    # Normalize bin labels (handle both bracket and en-dash formats)
    for df in [plateau, stack_x]:
        for col in ["Mstar_bin", "R_G_bin"]:
            if col in df.columns:
                df[col] = df[col].str.replace(r"[\[\)]+", "", regex=True)
                df[col] = df[col].str.replace(", ", "\u2013", regex=False)

    # Merge — stack_x has one row per (mass_bin, R_G_bin, R_MW_kpc) so deduplicate
    # to one row per unique (Mstar_bin, R_G_bin) stack after merging
    merged = pd.merge(plateau, stack_x, on=["Mstar_bin", "R_G_bin"], how="inner")
    merged = merged.drop_duplicates(subset=["Mstar_bin", "R_G_bin"]).reset_index(drop=True)
    print(f"  Merged: {len(merged)} stacks")

    return merged


def compute_activation_fraction(data, R_seam, eta, mass_bin):
    """Compute f_MW for a given R_seam and eta."""
    # Get median stellar mass for this bin
    mass_edges = mass_bin.replace("\u2013", "-").split("-")
    log_m_mid = (float(mass_edges[0]) + float(mass_edges[1])) / 2
    M_star = 10**log_m_mid

    # Threshold
    R_MW = R_seam * (M_star / M_REF)**eta

    # Get R_G values for this mass bin's stacks
    # This depends on the exact column names in the data
    # Adapt as needed based on actual pipeline output
    if "median_R_G" in data.columns:
        R_G = data["median_R_G"]
    elif "R_G_mid" in data.columns:
        R_G = data["R_G_mid"]
    else:
        # Compute from bin edges
        rg_edges = data["R_G_bin"].str.replace("\u2013", "-").str.split("-")
        R_G = rg_edges.apply(lambda x: (float(x[0]) + float(x[1])) / 2)

    f_MW = (R_G > R_MW).astype(float)
    return f_MW, R_MW


def pooled_wls_regression(stacks_by_bin, with_activation=True):
    """
    Fit pooled WLS regression across all mass bins.
    Returns: RSS, k_params, coefficients
    """
    # Build design matrix
    X_rows = []
    y_vals = []
    w_vals = []

    for i, (mass_bin, stacks) in enumerate(stacks_by_bin.items()):
        for _, row in stacks.iterrows():
            # Null model: a_m + b_m * R_G
            x_row = [0.0] * (2 * len(stacks_by_bin))
            x_row[2*i] = 1.0       # a_m (intercept for this mass bin)
            x_row[2*i + 1] = row.get("R_G_mid", row.get("median_R_G", 5.0))  # b_m * R_G

            if with_activation:
                # Add d_m * f_MW columns
                d_cols = [0.0] * len(stacks_by_bin)
                d_cols[i] = row.get("f_MW", 0.0)
                x_row.extend(d_cols)

            import pandas as _pd
            y_val = row.get("A_theta", row.get("plateau_amplitude", None))
            if y_val is None or _pd.isna(y_val):
                continue  # Skip stacks with missing plateau amplitude
            X_rows.append(x_row)
            y_vals.append(y_val)
            w_vals.append(1.0 / max(row.get("A_theta_err", row.get("plateau_err", 0.1))**2, 1e-10))

    X = np.array(X_rows)
    y = np.array(y_vals)
    W = np.diag(w_vals)

    n = len(y)
    k = X.shape[1]

    # WLS: beta = (X'WX)^{-1} X'Wy
    try:
        XWX = X.T @ W @ X
        XWy = X.T @ W @ y
        beta = np.linalg.solve(XWX, XWy)

        residuals = y - X @ beta
        RSS = float(residuals.T @ W @ residuals)

        # Standard errors
        try:
            cov = np.linalg.inv(XWX)
            se = np.sqrt(np.diag(cov))
        except np.linalg.LinAlgError:
            se = np.full(k, np.nan)

        return {
            "RSS": RSS,
            "k": k,
            "n": n,
            "beta": beta.tolist(),
            "se": se.tolist(),
        }
    except np.linalg.LinAlgError:
        return {"RSS": np.inf, "k": k, "n": n, "error": "singular matrix"}


def run_grid_search(data, mass_bins, sample_name):
    """Run activation grid search for a single sample."""
    print(f"\n  Running grid search on {sample_name}...")

    best_daic = -np.inf
    best_params = None
    scan_results = []

    for R_seam in R_SEAM_VALUES:
        for eta in ETA_VALUES:
            # Compute f_MW for each stack
            stacks_by_bin = {}
            for mb in mass_bins:
                mb_str = mb.replace("-", "\u2013")
                mb_data = data[data["Mstar_bin"] == mb_str].copy()
                if len(mb_data) == 0:
                    mb_data = data[data["Mstar_bin"].str.startswith(mb.split("-")[0])].copy()
                if len(mb_data) == 0:
                    continue
                f_MW, R_MW = compute_activation_fraction(mb_data, R_seam, eta, mb)
                mb_data = mb_data.copy()
                mb_data["f_MW"] = f_MW.values
                # Compute R_G_mid from bin edges so regression slopes are identifiable
                rg_edges = mb_data["R_G_bin"].str.replace("\u2013", "-").str.split("-")
                mb_data["R_G_mid"] = rg_edges.apply(
                    lambda x: (float(x[0]) + float(x[1])) / 2
                ).values
                stacks_by_bin[mb] = mb_data

            if len(stacks_by_bin) == 0:
                continue

            # Fit null and activation models
            null_result = pooled_wls_regression(stacks_by_bin, with_activation=False)
            act_result = pooled_wls_regression(stacks_by_bin, with_activation=True)

            if null_result.get("error") or act_result.get("error"):
                continue

            # Compute ΔAIC
            n = null_result["n"]
            AIC_null = n * np.log(null_result["RSS"] / n) + 2 * null_result["k"]
            AIC_act = n * np.log(act_result["RSS"] / n) + 2 * act_result["k"]
            dAIC = AIC_null - AIC_act  # Positive favours activation

            scan_results.append({
                "R_seam": float(R_seam),
                "eta": float(eta),
                "dAIC": float(dAIC),
            })

            if dAIC > best_daic:
                best_daic = dAIC
                best_params = {
                    "R_seam": float(R_seam),
                    "eta": float(eta),
                    "dAIC": float(dAIC),
                    "null_result": null_result,
                    "act_result": act_result,
                }

    return best_params, scan_results


# ==============================================================================
# MAIN
# ==============================================================================

def main():
    parser = argparse.ArgumentParser(description="CC-11: Cross-validation reversal")
    parser.add_argument("--base-dir", default=DEFAULT_BASE,
                        help=f"Base prediction_T3_lensing directory")
    parser.add_argument("--dry-run", action="store_true",
                        help="Check data availability without running")
    args = parser.parse_args()

    print("=" * 70)
    print("CC-11: Cross-Validation Reversal")
    print("  Train on DR5 → Validate on KiDS (reversed from protocol)")
    print("=" * 70)

    results_dir = os.path.join(args.base_dir, "results")
    os.makedirs(results_dir, exist_ok=True)

    # Load data
    print("\nLoading data...")
    dr5_data = load_stack_data(args.base_dir, "dr5")
    kids_data = load_stack_data(args.base_dir, "kids")

    if dr5_data is None or kids_data is None:
        print("\nERROR: Could not load data. Check file paths.")
        print("Expected files in results/ or ../T3-T3b/V2_t3_repo_v3/outputs/:")
        print("  lensing_plateau__dr5.csv + t3b_stack_x__dr5.csv")
        print("  lensing_plateau__kids.csv + t3b_stack_x__kids.csv")
        sys.exit(1)

    if args.dry_run:
        print(f"\nDR5 stacks: {len(dr5_data)}")
        print(f"KiDS stacks: {len(kids_data)}")
        print("Data loaded successfully. Ready to run.")
        return

    # Phase 1: Train on DR5 (find best-fit parameters)
    print("\n" + "=" * 50)
    print("PHASE 1: TRAINING on DR5")
    print("=" * 50)
    dr5_best, dr5_scan = run_grid_search(dr5_data, MASS_BINS, "DR5 (training)")

    if dr5_best:
        print(f"\n  DR5 best-fit: R_seam={dr5_best['R_seam']:.1f} kpc, eta={dr5_best['eta']:.2f}")
        print(f"  DR5 training ΔAIC: {dr5_best['dAIC']:.1f}")
    else:
        print("  ERROR: Grid search failed on DR5")
        sys.exit(1)

    # Phase 2: Validate on KiDS with frozen DR5 parameters
    print("\n" + "=" * 50)
    print("PHASE 2: VALIDATION on KiDS (frozen DR5 parameters)")
    print(f"  Using R_seam={dr5_best['R_seam']:.1f}, eta={dr5_best['eta']:.2f}")
    print("=" * 50)

    # Compute f_MW for KiDS using DR5 best-fit parameters
    stacks_by_bin = {}
    for mb in MASS_BINS:
        mb_str = mb.replace("-", "\u2013")
        mb_data = kids_data[kids_data["Mstar_bin"] == mb_str].copy()
        if len(mb_data) == 0:
            mb_data = kids_data[kids_data["Mstar_bin"].str.startswith(mb.split("-")[0])].copy()
        if len(mb_data) == 0:
            continue
        f_MW, R_MW = compute_activation_fraction(mb_data, dr5_best["R_seam"], dr5_best["eta"], mb)
        mb_data["f_MW"] = f_MW.values
        rg_edges = mb_data["R_G_bin"].str.replace("\u2013", "-").str.split("-")
        mb_data["R_G_mid"] = rg_edges.apply(
            lambda x: (float(x[0]) + float(x[1])) / 2
        ).values
        stacks_by_bin[mb] = mb_data

    null_result = pooled_wls_regression(stacks_by_bin, with_activation=False)
    act_result = pooled_wls_regression(stacks_by_bin, with_activation=True)

    n = null_result["n"]
    AIC_null = n * np.log(null_result["RSS"] / n) + 2 * null_result["k"]
    AIC_act = n * np.log(act_result["RSS"] / n) + 2 * act_result["k"]
    kids_dAIC = AIC_null - AIC_act

    print(f"\n  KiDS validation ΔAIC: {kids_dAIC:.1f}")
    print(f"  KiDS n={n}, k_null={null_result['k']}, k_act={act_result['k']}")

    # Extract per-bin d_m coefficients
    n_bins = len(stacks_by_bin)
    per_bin_dm = {}
    if not act_result.get("error"):
        for i, mb in enumerate(stacks_by_bin.keys()):
            dm_idx = 2 * n_bins + i  # d_m is after a_m and b_m for each bin
            if dm_idx < len(act_result["beta"]):
                per_bin_dm[mb] = {
                    "d_m": act_result["beta"][dm_idx],
                    "se": act_result["se"][dm_idx] if dm_idx < len(act_result["se"]) else None,
                }

    # Compare with forward direction
    print("\n" + "=" * 50)
    print("COMPARISON: Forward vs Reversed")
    print("=" * 50)
    print(f"  Forward  (train KiDS → validate DR5): R_MW=6.0, eta=0.0, ΔAIC=22.3")
    print(f"  Reversed (train DR5 → validate KiDS): R_MW={dr5_best['R_seam']:.1f}, eta={dr5_best['eta']:.2f}, ΔAIC={kids_dAIC:.1f}")

    # Save results
    output = {
        "task": "CC-11: Cross-validation reversal",
        "date": datetime.now().isoformat(),
        "description": "Train on DR5, validate on KiDS (reversed from pre-registered protocol)",
        "training_sample": "DR5",
        "validation_sample": "KiDS",
        "training_best_fit": {
            "R_seam": dr5_best["R_seam"],
            "eta": dr5_best["eta"],
            "dAIC_training": dr5_best["dAIC"],
        },
        "validation_result": {
            "dAIC": float(kids_dAIC),
            "n_stacks": n,
            "k_null": null_result["k"],
            "k_act": act_result["k"],
            "RSS_null": null_result["RSS"],
            "RSS_act": act_result["RSS"],
            "per_bin_d_m": per_bin_dm,
        },
        "comparison_with_forward": {
            "forward_R_MW": 6.0,
            "forward_eta": 0.0,
            "forward_dAIC_validation": 22.3,
            "reversed_R_MW": dr5_best["R_seam"],
            "reversed_eta": dr5_best["eta"],
            "reversed_dAIC_validation": float(kids_dAIC),
            "structural_features_match": abs(dr5_best["eta"]) < 0.1 and 4.0 < dr5_best["R_seam"] < 8.0,
        },
        "scan_results_training": dr5_scan,
    }

    out_path = os.path.join(results_dir, "cross_validation_reversed.json")
    with open(out_path, "w") as f:
        json.dump(output, f, indent=2)
    print(f"\nResults saved: {out_path}")


if __name__ == "__main__":
    main()
