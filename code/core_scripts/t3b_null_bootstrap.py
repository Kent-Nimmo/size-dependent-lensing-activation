#!/usr/bin/env python3
import sys, io
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
"""
CC-7: Parametric Bootstrap Under the Null Hypothesis (10K Simulations)
======================================================================

PURPOSE:
    Establish a proper p-value for the observed pooled ΔAIC by generating the
    null distribution of ΔAIC under the size-only (no activation) model.

    For each of 10,000 iterations:
      1. Generate synthetic A_θ values from the fitted null model + Gaussian noise
      2. Fit both null and activation models via pooled WLS
      3. Record ΔAIC = AIC_null - AIC_activation

    The p-value is the fraction of bootstrap ΔAIC values ≥ observed ΔAIC.

METHOD:
    - Pooled WLS regression identical to CC-5 structure
    - Null model:       A_θ = Σ_m [a_m · I_m + b_m · I_m · R_G] + ε
    - Activation model: A_θ = Σ_m [a_m · I_m + b_m · I_m · R_G + d_m · I_m · f_MW] + ε
    - Weights = 1/σ² where σ = half-width of 16–84% CI on A_θ
    - AIC = n · ln(RSS/n) + 2k   (AICc is undefined since n − k − 1 = 0)

DATA:
    Reads the same plateau + stack_x CSV files that CC-5 used.
    Reads pooled_regression_results.json for the observed ΔAIC values.

OUTPUT:
    results/null_bootstrap_results.json containing:
      - All 10K ΔAIC values for each dataset
      - Percentiles (50th, 90th, 95th, 99th, 99.5th)
      - p-values for observed ΔAIC (22.3 for DR5, 10.4 for KiDS)
      - Null model coefficients used for simulation
      - Diagnostic summary statistics

USAGE:
    python t3b_null_bootstrap.py

    Or with custom paths:
    python t3b_null_bootstrap.py --repo-dir /path/to/T3-T3b/V2_t3_repo_v3

DEPENDS ON: CC-5 (pooled regression results must exist)
RUNTIME:    ~10-30 minutes for 10K iterations (CPU only, no GPU needed)
"""

import argparse
import json
import os
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

# ==============================================================================
# CONFIGURATION
# ==============================================================================

N_BOOTSTRAP = 10_000           # Number of parametric bootstrap simulations
RANDOM_SEED = 42               # For reproducibility
PROGRESS_EVERY = 1000          # Print progress every N iterations

# Mass bins (en-dash format matching the pipeline)
MASS_BINS = ["10.2\u201310.5", "10.5\u201310.8", "10.8\u201311.1"]

# Dataset configurations: best-fit R_MW and eta from CC-5
DATASET_CONFIGS = {
    "dr5": {"R_MW_kpc": 6.0, "eta": 0.0, "suffix": "dr5"},
    "kids": {"R_MW_kpc": 5.0, "eta": 0.0, "suffix": "kids"},
}

# Default paths (Windows, Kent's machine)
DEFAULT_REPO_DIR = (
    r"C:\Users\kent\BeastFlow\Absolute Relativity files"
    r"\AR_V2_v2.5_sims\V2 Simulation Repositories\T3-T3b\V2_t3_repo_v3"
)
DEFAULT_RESULTS_DIR = (
    r"C:\Users\kent\BeastFlow\dark_matter_papers\prediction_T3_lensing\results"
)


# ==============================================================================
# CORE FUNCTIONS
# ==============================================================================

def load_and_merge_data(repo_dir, dataset_suffix, R_MW_kpc, eta):
    """
    Load and merge the plateau + stack_x CSV files for one dataset.
    Returns a DataFrame with columns: mass_bin, R_G, A_theta, sigma, f_MW, weight.

    Matches CC-5 (t3b_pooled_regression.py) data loading exactly:
      - plateau: filters claimable==True, uses A_theta_CI_low/A_theta_CI_high
      - stack_x: filters by R_MW_kpc and eta rows, uses frac_x_gt column
      - R_G: computed from R_G_bin midpoints (RG_MIDS dict)

    Parameters
    ----------
    repo_dir : str
        Path to V2_t3_repo_v3
    dataset_suffix : str
        'dr5' or 'kids'
    R_MW_kpc : float
        Activation threshold in kpc (6.0 for DR5, 5.0 for KiDS)
    eta : float
        Mass-scaling exponent (0.0 for both)

    Returns
    -------
    pd.DataFrame with one row per claimable stack
    """
    # R_G_bin midpoints — must match CC-5 exactly
    RG_MIDS = {
        "1.5\u20133.0": 2.25,
        "3.0\u20135.0": 4.0,
        "5.0\u20138.0": 6.5,
        "8.0\u201312.0": 10.0,
    }

    outputs_dir = os.path.join(repo_dir, "outputs")

    plateau_path = os.path.join(outputs_dir, f"lensing_plateau__{dataset_suffix}.csv")
    stack_x_path = os.path.join(outputs_dir, f"t3b_stack_x__{dataset_suffix}.csv")

    if not os.path.exists(plateau_path):
        raise FileNotFoundError(f"Plateau file not found: {plateau_path}")
    if not os.path.exists(stack_x_path):
        raise FileNotFoundError(f"Stack-x file not found: {stack_x_path}")

    # Load plateau; filter to claimable stacks
    plateau = pd.read_csv(plateau_path)
    if "claimable" in plateau.columns:
        plateau = plateau[plateau["claimable"] == True].copy()

    # Map R_G_bin → numeric midpoint
    plateau["R_G"] = plateau["R_G_bin"].map(RG_MIDS)

    # sigma from CI half-width (matches CC-5)
    sig = (plateau["A_theta_CI_high"] - plateau["A_theta_CI_low"]) / 2.0
    sig = sig.replace([np.inf, -np.inf], np.nan)
    pos = sig[sig > 0]
    if len(pos) > 0:
        sig = sig.fillna(pos.median())
        sig[sig <= 0] = pos.min()
    else:
        sig[:] = 1e-3
    plateau["sigma"] = sig

    # Load stack_x; filter to the specific (R_MW_kpc, eta) row set
    stack_x_all = pd.read_csv(stack_x_path)
    stack_x = stack_x_all[
        (stack_x_all["R_MW_kpc"] == R_MW_kpc) & (stack_x_all["eta"] == eta)
    ][["Mstar_bin", "R_G_bin", "frac_x_gt"]].copy()

    if len(stack_x) == 0:
        raise ValueError(
            f"No stack_x rows for R_MW_kpc={R_MW_kpc}, eta={eta} in {stack_x_path}"
        )

    # Merge on Mstar_bin + R_G_bin
    merged = pd.merge(
        plateau, stack_x, on=["Mstar_bin", "R_G_bin"], how="inner"
    )
    merged = merged.dropna(subset=["A_theta", "R_G", "frac_x_gt", "sigma"])
    merged = merged.reset_index(drop=True)

    if len(merged) == 0:
        raise ValueError(
            f"Merge produced 0 rows for {dataset_suffix}. "
            "Check bin-label formats in plateau and stack_x files."
        )

    # Build the clean output DataFrame
    result = pd.DataFrame()
    result["mass_bin"] = merged["Mstar_bin"]
    result["R_G"] = merged["R_G"].values
    result["A_theta"] = merged["A_theta"].values
    result["sigma"] = merged["sigma"].values
    result["f_MW"] = merged["frac_x_gt"].values

    # WLS weight = 1/sigma^2
    result["weight"] = 1.0 / np.maximum(result["sigma"].values, 1e-6) ** 2

    # Filter to only our 3 mass bins
    result = result[result["mass_bin"].isin(MASS_BINS)].reset_index(drop=True)

    print(f"  [{dataset_suffix}] Loaded {len(result)} claimable stacks "
          f"across {result['mass_bin'].nunique()} mass bins")
    for mb in MASS_BINS:
        n_mb = (result["mass_bin"] == mb).sum()
        print(f"    {mb}: {n_mb} stacks")

    return result


def build_design_matrices(data, mass_bins):
    """
    Build the block-diagonal design matrices for the pooled WLS regression.

    Null model:       X_null @ β_null = Σ_m [a_m · I_m + b_m · I_m · R_G]
    Activation model: X_act  @ β_act  = Σ_m [a_m · I_m + b_m · I_m · R_G + d_m · I_m · f_MW]

    Parameters
    ----------
    data : pd.DataFrame
        Must have columns: mass_bin, R_G, f_MW, weight
    mass_bins : list of str
        The mass bin labels

    Returns
    -------
    X_null : ndarray of shape (n, k_null)
    X_act  : ndarray of shape (n, k_act)
    W      : ndarray of shape (n,)  -- sqrt of WLS weights
    """
    n = len(data)
    M = len(mass_bins)
    k_null = 2 * M  # a_m + b_m per bin
    k_act = 3 * M   # a_m + b_m + d_m per bin

    X_null = np.zeros((n, k_null))
    X_act = np.zeros((n, k_act))

    for j, mb in enumerate(mass_bins):
        mask = (data["mass_bin"] == mb).values
        # Null: [a_m, b_m] for this bin
        X_null[mask, 2 * j] = 1.0           # intercept
        X_null[mask, 2 * j + 1] = data.loc[mask, "R_G"].values  # slope

        # Activation: [a_m, b_m, d_m] for this bin
        X_act[mask, 3 * j] = 1.0            # intercept
        X_act[mask, 3 * j + 1] = data.loc[mask, "R_G"].values   # slope
        X_act[mask, 3 * j + 2] = data.loc[mask, "f_MW"].values  # activation

    W = np.sqrt(data["weight"].values)

    return X_null, X_act, W


def fit_wls(X, y, W):
    """
    Weighted least squares: minimize Σ w_i (y_i - X_i @ β)^2.

    We transform: X_w = diag(sqrt(w)) @ X, y_w = diag(sqrt(w)) @ y
    Then OLS on (X_w, y_w).

    Parameters
    ----------
    X : ndarray (n, k)
    y : ndarray (n,)
    W : ndarray (n,)  -- sqrt of weights

    Returns
    -------
    beta : ndarray (k,)
    rss  : float -- weighted RSS = Σ w_i (y_i - X_i @ β)^2
    """
    X_w = X * W[:, None]
    y_w = y * W

    # Solve via least squares (handles rank-deficient cases)
    result = np.linalg.lstsq(X_w, y_w, rcond=None)
    beta = result[0]

    # Compute weighted residuals
    resid_w = y_w - X_w @ beta
    rss = float(np.sum(resid_w ** 2))

    return beta, rss


def compute_aic(n, k, rss):
    """
    AIC = n * ln(RSS/n) + 2k

    Parameters
    ----------
    n : int  -- number of observations
    k : int  -- number of parameters
    rss : float -- residual sum of squares (weighted)

    Returns
    -------
    float
    """
    if rss <= 0:
        return -np.inf  # Perfect fit (shouldn't happen with noise)
    return n * np.log(rss / n) + 2 * k


def run_bootstrap_one_dataset(data, mass_bins, observed_delta_aic, rng,
                              n_bootstrap=N_BOOTSTRAP, dataset_name=""):
    """
    Run the full parametric bootstrap for one dataset.

    Steps:
      1. Fit the null model to the real data → get null coefficients
      2. For each bootstrap iteration:
         a. Generate A_θ^* = X_null @ β_null + ε, where ε ~ N(0, σ_i²)
         b. Fit null and activation models to A_θ^*
         c. Record ΔAIC = AIC_null - AIC_activation
      3. Compute p-value = fraction of ΔAIC^* ≥ observed_delta_aic

    Parameters
    ----------
    data : pd.DataFrame
    mass_bins : list of str
    observed_delta_aic : float
    rng : np.random.Generator
    n_bootstrap : int
    dataset_name : str

    Returns
    -------
    dict with all results
    """
    n = len(data)
    y = data["A_theta"].values
    sigma = data["sigma"].values

    X_null, X_act, W = build_design_matrices(data, mass_bins)
    k_null = X_null.shape[1]
    k_act = X_act.shape[1]

    # Step 1: Fit null model to real data
    beta_null_real, rss_null_real = fit_wls(X_null, y, W)
    _, rss_act_real = fit_wls(X_act, y, W)

    # Predicted values under null
    y_null_pred = X_null @ beta_null_real

    aic_null_real = compute_aic(n, k_null, rss_null_real)
    aic_act_real = compute_aic(n, k_act, rss_act_real)
    delta_aic_real = aic_null_real - aic_act_real

    print(f"\n  [{dataset_name}] Null model fit to real data:")
    print(f"    \u03b2_null = {beta_null_real}")
    print(f"    RSS_null = {rss_null_real:.6f},  RSS_act = {rss_act_real:.6f}")
    print(f"    AIC_null = {aic_null_real:.4f},  AIC_act = {aic_act_real:.4f}")
    print(f"    ΔAIC (recomputed) = {delta_aic_real:.4f}")
    print(f"    ΔAIC (from CC-5)  = {observed_delta_aic:.4f}")
    print(f"    n = {n}, k_null = {k_null}, k_act = {k_act}")

    # Sanity check: our recomputed ΔAIC should match CC-5 within rounding
    if abs(delta_aic_real - observed_delta_aic) > 0.5:
        warnings.warn(
            f"[{dataset_name}] Recomputed ΔAIC ({delta_aic_real:.4f}) differs from "
            f"CC-5 value ({observed_delta_aic:.4f}) by more than 0.5. "
            "Check that data and model structure match CC-5 exactly."
        )

    # Step 2: Bootstrap loop
    print(f"\n  [{dataset_name}] Running {n_bootstrap} bootstrap iterations...")
    t0 = time.time()

    delta_aic_boot = np.zeros(n_bootstrap)

    for i in range(n_bootstrap):
        # Generate synthetic data under the null
        noise = rng.normal(0, sigma)
        y_synth = y_null_pred + noise

        # Fit both models to synthetic data
        _, rss_null_boot = fit_wls(X_null, y_synth, W)
        _, rss_act_boot = fit_wls(X_act, y_synth, W)

        # Compute ΔAIC
        aic_null_boot = compute_aic(n, k_null, rss_null_boot)
        aic_act_boot = compute_aic(n, k_act, rss_act_boot)
        delta_aic_boot[i] = aic_null_boot - aic_act_boot

        # Progress
        if (i + 1) % PROGRESS_EVERY == 0:
            elapsed = time.time() - t0
            rate = (i + 1) / elapsed
            remaining = (n_bootstrap - i - 1) / rate
            print(f"    [{dataset_name}] {i+1}/{n_bootstrap} done "
                  f"({elapsed:.1f}s elapsed, ~{remaining:.1f}s remaining, "
                  f"mean ΔAIC so far = {delta_aic_boot[:i+1].mean():.3f})")

    elapsed_total = time.time() - t0
    print(f"  [{dataset_name}] Bootstrap complete in {elapsed_total:.1f}s")

    # Step 3: Compute p-value and diagnostics
    p_value = float(np.mean(delta_aic_boot >= observed_delta_aic))
    p_value_recomputed = float(np.mean(delta_aic_boot >= delta_aic_real))

    percentiles = {
        "p50": float(np.percentile(delta_aic_boot, 50)),
        "p90": float(np.percentile(delta_aic_boot, 90)),
        "p95": float(np.percentile(delta_aic_boot, 95)),
        "p99": float(np.percentile(delta_aic_boot, 99)),
        "p99.5": float(np.percentile(delta_aic_boot, 99.5)),
        "p99.9": float(np.percentile(delta_aic_boot, 99.9)),
    }

    # Summary
    print(f"\n  [{dataset_name}] RESULTS:")
    print(f"    Observed ΔAIC (CC-5):     {observed_delta_aic:.4f}")
    print(f"    Observed ΔAIC (recomp.):  {delta_aic_real:.4f}")
    print(f"    Bootstrap mean ΔAIC:      {delta_aic_boot.mean():.4f}")
    print(f"    Bootstrap std ΔAIC:       {delta_aic_boot.std():.4f}")
    print(f"    Bootstrap median ΔAIC:    {percentiles['p50']:.4f}")
    print(f"    Bootstrap 95th pctile:    {percentiles['p95']:.4f}")
    print(f"    Bootstrap 99th pctile:    {percentiles['p99']:.4f}")
    print(f"    Bootstrap 99.9th pctile:  {percentiles['p99.9']:.4f}")
    print(f"    p-value (vs CC-5 ΔAIC):   {p_value}")
    print(f"    p-value (vs recomp ΔAIC): {p_value_recomputed}")

    if p_value == 0:
        print(f"    *** p < {1/n_bootstrap} (none of {n_bootstrap} "
              "bootstrap samples exceeded observed ΔAIC) ***")

    return {
        "dataset": dataset_name,
        "n_stacks": n,
        "k_null": k_null,
        "k_act": k_act,
        "n_bootstrap": n_bootstrap,
        "random_seed": RANDOM_SEED,
        "observed_delta_aic_cc5": observed_delta_aic,
        "observed_delta_aic_recomputed": delta_aic_real,
        "null_model_coefficients": beta_null_real.tolist(),
        "null_model_rss": rss_null_real,
        "null_model_aic": aic_null_real,
        "act_model_rss_real": rss_act_real,
        "act_model_aic_real": aic_act_real,
        "null_predicted_A_theta": y_null_pred.tolist(),
        "stack_sigma": sigma.tolist(),
        "p_value_vs_cc5": p_value,
        "p_value_vs_recomputed": p_value_recomputed,
        "percentiles": percentiles,
        "bootstrap_mean": float(delta_aic_boot.mean()),
        "bootstrap_std": float(delta_aic_boot.std()),
        "bootstrap_min": float(delta_aic_boot.min()),
        "bootstrap_max": float(delta_aic_boot.max()),
        "bootstrap_delta_aic_values": delta_aic_boot.tolist(),
        "elapsed_seconds": elapsed_total,
    }


def save_diagnostic_histogram(results, output_path):
    """
    Save a simple text-based histogram of the ΔAIC distribution as a diagnostic.
    Also save the data for plotting in a separate step if matplotlib is available.
    """
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        for dataset_name, res in results.items():
            vals = np.array(res["bootstrap_delta_aic_values"])
            obs = res["observed_delta_aic_cc5"]
            p_val = res["p_value_vs_cc5"]

            fig, ax = plt.subplots(1, 1, figsize=(10, 6))
            ax.hist(vals, bins=100, density=True, alpha=0.7,
                    color="steelblue", edgecolor="white", linewidth=0.5)
            ax.axvline(obs, color="red", linewidth=2, linestyle="--",
                       label=f"Observed ΔAIC = {obs:.1f}")
            ax.axvline(res["percentiles"]["p95"], color="orange",
                       linewidth=1, linestyle=":",
                       label=f"95th percentile = {res['percentiles']['p95']:.1f}")
            ax.axvline(res["percentiles"]["p99"], color="darkred",
                       linewidth=1, linestyle=":",
                       label=f"99th percentile = {res['percentiles']['p99']:.1f}")

            ax.set_xlabel("ΔAIC (null − activation)", fontsize=12)
            ax.set_ylabel("Density", fontsize=12)
            ax.set_title(
                f"Null Bootstrap Distribution — {dataset_name.upper()}\n"
                f"p-value = {p_val}  |  n_bootstrap = {res['n_bootstrap']}",
                fontsize=13
            )
            ax.legend(fontsize=10)
            ax.grid(True, alpha=0.3)

            fig_path = output_path.replace(".json", f"_hist_{dataset_name}.png")
            fig.savefig(fig_path, dpi=150, bbox_inches="tight")
            plt.close(fig)
            print(f"  Histogram saved: {fig_path}")

    except ImportError:
        print("  matplotlib not available — skipping histogram plots.")
        print("  (Histograms can be generated later from the saved ΔAIC values.)")


# ==============================================================================
# MAIN
# ==============================================================================

def main():
    parser = argparse.ArgumentParser(
        description="CC-7: Parametric bootstrap under null hypothesis (10K sims)"
    )
    parser.add_argument(
        "--repo-dir", type=str, default=DEFAULT_REPO_DIR,
        help="Path to V2_t3_repo_v3 directory containing outputs/"
    )
    parser.add_argument(
        "--results-dir", type=str, default=DEFAULT_RESULTS_DIR,
        help="Path to prediction_T3_lensing/results/ directory"
    )
    parser.add_argument(
        "--n-bootstrap", type=int, default=N_BOOTSTRAP,
        help=f"Number of bootstrap iterations (default: {N_BOOTSTRAP})"
    )
    parser.add_argument(
        "--seed", type=int, default=RANDOM_SEED,
        help=f"Random seed (default: {RANDOM_SEED})"
    )
    parser.add_argument(
        "--dataset", type=str, default="both", choices=["dr5", "kids", "both"],
        help="Which dataset(s) to bootstrap (default: both)"
    )
    args = parser.parse_args()

    print("=" * 72)
    print("CC-7: PARAMETRIC BOOTSTRAP UNDER NULL HYPOTHESIS")
    print("=" * 72)
    print(f"  Repo dir:    {args.repo_dir}")
    print(f"  Results dir: {args.results_dir}")
    print(f"  N bootstrap: {args.n_bootstrap}")
    print(f"  Random seed: {args.seed}")
    print(f"  Dataset(s):  {args.dataset}")
    print()

    # Load CC-5 results for observed ΔAIC values
    pooled_path = os.path.join(args.results_dir, "pooled_regression_results.json")
    if not os.path.exists(pooled_path):
        print(f"ERROR: Cannot find CC-5 results at {pooled_path}")
        print("CC-5 must be completed before running CC-7.")
        sys.exit(1)

    with open(pooled_path) as f:
        cc5_results = json.load(f)

    # Initialize RNG
    rng = np.random.default_rng(args.seed)

    # Determine which datasets to run
    datasets_to_run = (
        ["dr5", "kids"] if args.dataset == "both"
        else [args.dataset]
    )

    all_results = {}

    for ds_name in datasets_to_run:
        print(f"\n{'='*72}")
        print(f"DATASET: {ds_name.upper()}")
        print(f"{'='*72}")

        cfg = DATASET_CONFIGS[ds_name]
        observed_delta_aic = cc5_results[ds_name]["delta_aic"]

        # Load data
        try:
            data = load_and_merge_data(
                repo_dir=args.repo_dir,
                dataset_suffix=cfg["suffix"],
                R_MW_kpc=cfg["R_MW_kpc"],
                eta=cfg["eta"],
            )
        except (FileNotFoundError, ValueError) as e:
            print(f"\n  ERROR loading {ds_name} data: {e}")
            print("  Skipping this dataset.")
            continue

        # Verify n_stacks matches CC-5
        expected_n = cc5_results[ds_name]["n_stacks"]
        if len(data) != expected_n:
            warnings.warn(
                f"[{ds_name}] Loaded {len(data)} stacks but CC-5 reports "
                f"{expected_n}. Check data filtering."
            )

        # Run bootstrap
        result = run_bootstrap_one_dataset(
            data=data,
            mass_bins=MASS_BINS,
            observed_delta_aic=observed_delta_aic,
            rng=rng,
            n_bootstrap=args.n_bootstrap,
            dataset_name=ds_name,
        )

        all_results[ds_name] = result

    # Save results
    output_path = os.path.join(args.results_dir, "null_bootstrap_results.json")
    os.makedirs(os.path.dirname(output_path), exist_ok=True)

    with open(output_path, "w") as f:
        json.dump(all_results, f, indent=2)
    print(f"\n  Results saved to: {output_path}")

    # Save histograms
    save_diagnostic_histogram(all_results, output_path)

    # Final summary
    print(f"\n{'='*72}")
    print("FINAL SUMMARY")
    print(f"{'='*72}")
    for ds_name, res in all_results.items():
        print(f"\n  {ds_name.upper()}:")
        print(f"    Observed ΔAIC:            {res['observed_delta_aic_cc5']:.4f}")
        print(f"    Bootstrap mean ± std:     {res['bootstrap_mean']:.4f} ± {res['bootstrap_std']:.4f}")
        print(f"    p-value:                  {res['p_value_vs_cc5']}")
        if res['p_value_vs_cc5'] == 0:
            print(f"    (p < {1/args.n_bootstrap:.1e})")
        print(f"    95th percentile (null):   {res['percentiles']['p95']:.4f}")
        print(f"    99th percentile (null):   {res['percentiles']['p99']:.4f}")
        print(f"    Pre-registered threshold: ΔAIC ≥ 10")
        thresh_exceedance = np.mean(
            np.array(res["bootstrap_delta_aic_values"]) >= 10.0
        )
        print(f"    Prob(null ΔAIC ≥ 10):     {thresh_exceedance:.6f}")

    print(f"\n{'='*72}")
    print("CC-7 COMPLETE")
    print(f"{'='*72}")


if __name__ == "__main__":
    main()
