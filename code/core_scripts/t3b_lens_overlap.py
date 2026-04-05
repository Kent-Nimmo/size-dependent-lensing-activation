#!/usr/bin/env python3
"""
CC-6: Lens Overlap Analysis — Cross-Match KiDS and DR5 Lens Catalogues
======================================================================

PURPOSE:
    Determine how much the two lens samples overlap and quantify the
    size measurement differences between the KiDS and DR5 photometric
    pipelines. This is the single most important diagnostic for
    explaining the directional discrepancy (§4.4 of the manuscript).

QUESTIONS THIS ANSWERS:
    1. How many galaxies appear in both catalogues? (N_overlap)
    2. For overlapping galaxies, how do R_G measurements compare?
       (systematic offset, scatter, correlation)
    3. What fraction of galaxies switch sides of the R_MW threshold
       between the two pipelines? (threshold-switching fraction)
    4. Does the size offset depend on stellar mass?

METHOD:
    1. Load both lens catalogues (KiDS-selected and DR5-selected)
    2. Cross-match by sky position (RA, Dec) with a 1 arcsec tolerance
    3. For matched galaxies, compare R_G, stellar mass, and derived
       quantities (f_MW at R_MW = 5.0 and 6.0 kpc)
    4. Compute statistics and generate diagnostic plots

DATA:
    The lens catalogues should be the FULL catalogues used by the
    pipeline, not just the stacked/binned versions. These are expected
    to be in the V2_t3_repo_v3 data directory.

    If the raw lens catalogues are not available as single files, this
    script will attempt to reconstruct them from the stack_x CSV files.

OUTPUT:
    results/lens_overlap_results.json containing:
      - N_kids_only, N_dr5_only, N_overlap
      - For overlapping galaxies:
        - R_G_kids vs R_G_dr5: mean offset, std, median, MAD
        - Mstar comparison: offset, correlation
        - Threshold switching fraction at R_MW = 5.0 and 6.0 kpc
        - Per-mass-bin breakdown of switching fraction
      - Diagnostic summary

    figures/fig_lens_overlap_rg.pdf:
      - Scatter plot of R_G(KiDS) vs R_G(DR5) for matched galaxies
      - 1:1 line, running median, systematic offset annotation

    figures/fig_lens_overlap_threshold.pdf:
      - Histogram of R_G differences, with threshold-switching zone marked

USAGE:
    python t3b_lens_overlap.py
    python t3b_lens_overlap.py --repo-dir /path/to/V2_t3_repo_v3

DEPENDS ON: Raw lens catalogues (not CC-5 or CC-7)
RUNTIME:    ~1-5 minutes depending on catalogue size
"""

import argparse
import json
import os
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

# ==============================================================================
# CONFIGURATION
# ==============================================================================

# Cross-match tolerance in arcseconds
MATCH_TOLERANCE_ARCSEC = 1.0

# Activation thresholds to test (from CC-5 best-fits)
R_MW_THRESHOLDS = {
    "kids_best": 5.0,   # kpc
    "dr5_best": 6.0,    # kpc
}

# Mass bins
MASS_BINS = ["10.2\u201310.5", "10.5\u201310.8", "10.8\u201311.1"]
MASS_EDGES = [(10.2, 10.5), (10.5, 10.8), (10.8, 11.1)]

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

def find_lens_catalogues(repo_dir):
    """
    Locate the lens catalogues in the repo directory.

    Strategy:
    1. Look for full lens catalogues (e.g., lens_catalogue__kids.csv,
       lens_catalogue__dr5.csv)
    2. If not found, look for the stack_x files which contain per-galaxy
       data grouped by (mass, size) bin
    3. If neither found, look in common subdirectories

    Returns dict with paths or raises FileNotFoundError.
    """
    repo = Path(repo_dir)
    outputs = repo / "outputs"

    # Strategy 1: Full lens catalogues
    candidates = {
        "kids": [
            outputs / "lens_catalogue__kids.csv",
            outputs / "lens_catalog__kids.csv",
            repo / "data" / "lens_catalogue__kids.csv",
            repo / "lens_catalogue__kids.csv",
        ],
        "dr5": [
            outputs / "lens_catalogue__dr5.csv",
            outputs / "lens_catalog__dr5.csv",
            repo / "data" / "lens_catalogue__dr5.csv",
            repo / "lens_catalogue__dr5.csv",
        ],
    }

    found = {}
    for dataset, paths in candidates.items():
        for p in paths:
            if p.exists():
                found[dataset] = str(p)
                print(f"  Found {dataset} lens catalogue: {p}")
                break

    if len(found) == 2:
        return found

    # Strategy 2: Stack-x files (contain per-stack aggregated data, not per-galaxy)
    stack_x_kids = outputs / "t3b_stack_x__kids.csv"
    stack_x_dr5 = outputs / "t3b_stack_x__dr5.csv"

    if stack_x_kids.exists() and stack_x_dr5.exists():
        print("\n  WARNING: Full lens catalogues not found. Found stack_x files,")
        print("  but these contain per-stack aggregated data, not per-galaxy data.")
        print("  Per-galaxy cross-matching requires the full lens catalogues.")
        print(f"\n  Stack-x files found:")
        print(f"    KiDS: {stack_x_kids}")
        print(f"    DR5:  {stack_x_dr5}")
        print("\n  Will attempt stack-level comparison (less informative).")
        return {
            "kids_stack_x": str(stack_x_kids),
            "dr5_stack_x": str(stack_x_dr5),
            "mode": "stack_level",
        }

    # Strategy 3: Search recursively
    print("\n  Searching recursively for lens catalogues...")
    for root, dirs, files in os.walk(repo_dir):
        for f in files:
            fl = f.lower()
            if "lens" in fl and fl.endswith(".csv"):
                print(f"    Found: {os.path.join(root, f)}")

    raise FileNotFoundError(
        f"Could not find lens catalogues in {repo_dir}. "
        "Please specify the paths manually using --kids-cat and --dr5-cat."
    )


def cross_match_by_position(ra1, dec1, ra2, dec2, tolerance_arcsec):
    """
    Simple nearest-neighbour cross-match in RA/Dec.
    Returns arrays of matched indices (idx1, idx2) and separations.

    For large catalogues, consider using astropy.coordinates.SkyCoord.match_to_catalog_sky
    if astropy is available.
    """
    try:
        from astropy.coordinates import SkyCoord
        import astropy.units as u

        cat1 = SkyCoord(ra=ra1, dec=dec1, unit="deg")
        cat2 = SkyCoord(ra=ra2, dec=dec2, unit="deg")

        idx2, sep, _ = cat1.match_to_catalog_sky(cat2)
        mask = sep.arcsec < tolerance_arcsec

        idx1 = np.where(mask)[0]
        idx2_matched = idx2[mask]
        sep_matched = sep[mask].arcsec

        return idx1, idx2_matched, sep_matched

    except ImportError:
        print("  astropy not available, using numpy cross-match (slower)...")

        # Simple brute-force for moderate catalogues
        cos_dec = np.cos(np.radians(np.mean(dec1)))
        tol_deg = tolerance_arcsec / 3600.0

        idx1_list = []
        idx2_list = []
        sep_list = []

        for i in range(len(ra1)):
            dra = (ra1[i] - ra2) * cos_dec
            ddec = dec1[i] - dec2
            dist = np.sqrt(dra**2 + ddec**2)
            j = np.argmin(dist)
            if dist[j] < tol_deg:
                idx1_list.append(i)
                idx2_list.append(j)
                sep_list.append(dist[j] * 3600)

        return np.array(idx1_list), np.array(idx2_list), np.array(sep_list)


def compute_overlap_statistics(df_matched, r_mw_thresholds):
    """
    For matched galaxies, compute R_G comparison statistics and
    threshold-switching fractions.
    """
    rg_kids = df_matched["R_G_kids"].values
    rg_dr5 = df_matched["R_G_dr5"].values

    delta_rg = rg_dr5 - rg_kids
    frac_rg = delta_rg / rg_kids

    stats = {
        "n_matched": len(df_matched),
        "R_G_comparison": {
            "mean_offset_kpc": float(np.mean(delta_rg)),
            "std_offset_kpc": float(np.std(delta_rg)),
            "median_offset_kpc": float(np.median(delta_rg)),
            "mad_offset_kpc": float(np.median(np.abs(delta_rg - np.median(delta_rg)))),
            "mean_fractional_offset": float(np.mean(frac_rg)),
            "correlation": float(np.corrcoef(rg_kids, rg_dr5)[0, 1]),
        },
        "threshold_switching": {},
    }

    # Threshold switching analysis
    for name, r_mw in r_mw_thresholds.items():
        above_kids = rg_kids >= r_mw
        above_dr5 = rg_dr5 >= r_mw

        n_agree_above = np.sum(above_kids & above_dr5)
        n_agree_below = np.sum(~above_kids & ~above_dr5)
        n_kids_above_dr5_below = np.sum(above_kids & ~above_dr5)
        n_kids_below_dr5_above = np.sum(~above_kids & above_dr5)
        n_switched = n_kids_above_dr5_below + n_kids_below_dr5_above

        stats["threshold_switching"][name] = {
            "R_MW_kpc": r_mw,
            "n_agree_above": int(n_agree_above),
            "n_agree_below": int(n_agree_below),
            "n_kids_above_dr5_below": int(n_kids_above_dr5_below),
            "n_kids_below_dr5_above": int(n_kids_below_dr5_above),
            "n_switched": int(n_switched),
            "switching_fraction": float(n_switched / len(df_matched)) if len(df_matched) > 0 else 0,
        }

    # Per-mass-bin breakdown (if Mstar available)
    if "log_Mstar_kids" in df_matched.columns:
        stats["per_mass_bin"] = {}
        for mbin, (lo, hi) in zip(MASS_BINS, MASS_EDGES):
            mask = (df_matched["log_Mstar_kids"] >= lo) & (df_matched["log_Mstar_kids"] < hi)
            n_bin = mask.sum()
            if n_bin == 0:
                continue

            rg_k = rg_kids[mask]
            rg_d = rg_dr5[mask]
            delta = rg_d - rg_k

            bin_stats = {
                "n_galaxies": int(n_bin),
                "mean_offset_kpc": float(np.mean(delta)),
                "std_offset_kpc": float(np.std(delta)),
            }

            # Switching at both thresholds
            for tname, r_mw in r_mw_thresholds.items():
                switched = np.sum((rg_k >= r_mw) != (rg_d >= r_mw))
                bin_stats[f"switching_frac_{tname}"] = float(switched / n_bin) if n_bin > 0 else 0

            stats["per_mass_bin"][mbin] = bin_stats

    return stats


def make_overlap_plots(df_matched, stats, output_dir):
    """Generate diagnostic plots for the overlap analysis."""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("  matplotlib not available, skipping plots.")
        return

    os.makedirs(output_dir, exist_ok=True)

    rg_kids = df_matched["R_G_kids"].values
    rg_dr5 = df_matched["R_G_dr5"].values

    # Plot 1: R_G scatter
    fig, ax = plt.subplots(1, 1, figsize=(5, 5))
    ax.scatter(rg_kids, rg_dr5, s=2, alpha=0.3, c="steelblue")

    rg_range = [0, max(rg_kids.max(), rg_dr5.max()) * 1.05]
    ax.plot(rg_range, rg_range, "k--", lw=1, label="1:1")

    # Running median
    bins = np.linspace(rg_range[0], rg_range[1], 20)
    bin_centers = 0.5 * (bins[:-1] + bins[1:])
    bin_medians = []
    for i in range(len(bins) - 1):
        mask = (rg_kids >= bins[i]) & (rg_kids < bins[i + 1])
        if mask.sum() > 5:
            bin_medians.append(np.median(rg_dr5[mask]))
        else:
            bin_medians.append(np.nan)
    ax.plot(bin_centers, bin_medians, "r-", lw=2, label="Running median")

    # Threshold lines
    for name, r_mw in R_MW_THRESHOLDS.items():
        ax.axhline(r_mw, color="grey", ls=":", lw=0.5)
        ax.axvline(r_mw, color="grey", ls=":", lw=0.5)

    offset = stats["R_G_comparison"]["mean_offset_kpc"]
    ax.set_xlabel("$R_G$ (KiDS) [kpc]", fontsize=11)
    ax.set_ylabel("$R_G$ (DR5) [kpc]", fontsize=11)
    ax.set_title(f"Lens Overlap: $N = {stats['n_matched']}$, "
                 f"$\\langle\\Delta R_G\\rangle = {offset:+.2f}$ kpc")
    ax.legend(fontsize=9)
    ax.set_xlim(rg_range)
    ax.set_ylim(rg_range)
    ax.set_aspect("equal")

    plt.tight_layout()
    fig.savefig(os.path.join(output_dir, "fig_lens_overlap_rg.pdf"), dpi=300)
    fig.savefig(os.path.join(output_dir, "fig_lens_overlap_rg.png"), dpi=150)
    plt.close(fig)
    print(f"  Saved: {output_dir}/fig_lens_overlap_rg.pdf")

    # Plot 2: ΔR_G histogram with threshold zones
    fig, ax = plt.subplots(1, 1, figsize=(6, 4))
    delta_rg = rg_dr5 - rg_kids

    ax.hist(delta_rg, bins=50, color="steelblue", edgecolor="navy", alpha=0.7,
            density=True)
    ax.axvline(0, color="k", ls="--", lw=1)
    ax.axvline(np.mean(delta_rg), color="red", ls="-", lw=2,
               label=f"Mean = {np.mean(delta_rg):+.2f} kpc")
    ax.axvline(np.median(delta_rg), color="orange", ls="-", lw=2,
               label=f"Median = {np.median(delta_rg):+.2f} kpc")

    ax.set_xlabel("$R_G$(DR5) $-$ $R_G$(KiDS) [kpc]", fontsize=11)
    ax.set_ylabel("Density", fontsize=11)
    ax.set_title("Size Measurement Differences")
    ax.legend(fontsize=9)

    plt.tight_layout()
    fig.savefig(os.path.join(output_dir, "fig_lens_overlap_threshold.pdf"), dpi=300)
    fig.savefig(os.path.join(output_dir, "fig_lens_overlap_threshold.png"), dpi=150)
    plt.close(fig)
    print(f"  Saved: {output_dir}/fig_lens_overlap_threshold.pdf")


# ==============================================================================
# MAIN
# ==============================================================================

def main():
    parser = argparse.ArgumentParser(description="CC-6: Lens overlap analysis")
    parser.add_argument("--repo-dir", default=DEFAULT_REPO_DIR,
                        help="Path to V2_t3_repo_v3")
    parser.add_argument("--results-dir", default=DEFAULT_RESULTS_DIR,
                        help="Path to results output directory")
    parser.add_argument("--kids-cat", default=None,
                        help="Explicit path to KiDS lens catalogue CSV")
    parser.add_argument("--dr5-cat", default=None,
                        help="Explicit path to DR5 lens catalogue CSV")
    args = parser.parse_args()

    print("=" * 70)
    print("CC-6: Lens Overlap Analysis")
    print("=" * 70)

    results_dir = Path(args.results_dir)
    results_dir.mkdir(parents=True, exist_ok=True)

    figures_dir = results_dir.parent / "figures"
    figures_dir.mkdir(parents=True, exist_ok=True)

    # Step 1: Find catalogues
    print("\n[1] Locating lens catalogues...")

    if args.kids_cat and args.dr5_cat:
        cat_paths = {"kids": args.kids_cat, "dr5": args.dr5_cat}
    else:
        cat_paths = find_lens_catalogues(args.repo_dir)

    # Step 2: Load catalogues
    print("\n[2] Loading catalogues...")

    if cat_paths.get("mode") == "stack_level":
        print("\n  *** STACK-LEVEL MODE ***")
        print("  Full per-galaxy cross-match not possible.")
        print("  Comparing aggregated stack properties instead.")
        print("  For full per-galaxy analysis, provide the lens catalogues")
        print("  with --kids-cat and --dr5-cat.")

        df_kids = pd.read_csv(cat_paths["kids_stack_x"])
        df_dr5 = pd.read_csv(cat_paths["dr5_stack_x"])

        print(f"  KiDS stacks: {len(df_kids)} rows")
        print(f"  DR5 stacks:  {len(df_dr5)} rows")

        # Stack-level comparison: match by (mass_bin, size_bin)
        result = {
            "mode": "stack_level",
            "warning": "Full per-galaxy cross-match not performed. "
                       "Stack-level comparison only. Provide full lens "
                       "catalogues for complete analysis.",
            "kids_n_stacks": len(df_kids),
            "dr5_n_stacks": len(df_dr5),
            "common_columns": sorted(set(df_kids.columns) & set(df_dr5.columns)),
        }

        output_path = results_dir / "lens_overlap_results.json"
        with open(output_path, "w") as f:
            json.dump(result, f, indent=2)
        print(f"\n  Saved: {output_path}")
        print("\n  ACTION REQUIRED: Provide full lens catalogues for per-galaxy analysis.")
        return

    # Full per-galaxy mode
    df_kids = pd.read_csv(cat_paths["kids"])
    df_dr5 = pd.read_csv(cat_paths["dr5"])

    print(f"  KiDS: {len(df_kids)} galaxies, columns: {list(df_kids.columns)}")
    print(f"  DR5:  {len(df_dr5)} galaxies, columns: {list(df_dr5.columns)}")

    # Identify coordinate columns
    ra_col = None
    dec_col = None
    rg_col = None
    mstar_col = None

    for col in df_kids.columns:
        cl = col.lower()
        if cl in ("ra", "raj2000", "alpha_j2000", "ra_gal"):
            ra_col = col
        elif cl in ("dec", "dej2000", "delta_j2000", "dec_gal", "decl"):
            dec_col = col
        elif "r_g" in cl or "r_eff" in cl or "re_" in cl or "hlr" in cl:
            rg_col = col
        elif "mstar" in cl or "m_star" in cl or "log_m" in cl:
            mstar_col = col

    if ra_col is None or dec_col is None:
        print("\n  ERROR: Could not identify RA/Dec columns.")
        print(f"  Available columns: {list(df_kids.columns)}")
        print("  Please check the catalogue format and update the column detection logic.")
        sys.exit(1)

    print(f"\n  Coordinate columns: RA={ra_col}, Dec={dec_col}")
    print(f"  Size column: {rg_col}")
    print(f"  Stellar mass column: {mstar_col}")

    # Step 3: Cross-match
    print("\n[3] Cross-matching by position...")

    idx_kids, idx_dr5, sep = cross_match_by_position(
        df_kids[ra_col].values, df_kids[dec_col].values,
        df_dr5[ra_col].values, df_dr5[dec_col].values,
        MATCH_TOLERANCE_ARCSEC
    )

    n_overlap = len(idx_kids)
    n_kids_only = len(df_kids) - n_overlap
    n_dr5_only = len(df_dr5) - n_overlap

    print(f"  Matched: {n_overlap}")
    print(f"  KiDS-only: {n_kids_only}")
    print(f"  DR5-only: {n_dr5_only}")
    print(f"  Overlap fraction (of KiDS): {n_overlap / len(df_kids):.3f}")
    print(f"  Overlap fraction (of DR5):  {n_overlap / len(df_dr5):.3f}")

    if n_overlap == 0:
        print("\n  ERROR: No matches found. Check coordinate systems and tolerance.")
        sys.exit(1)

    # Build matched DataFrame
    matched_data = {
        "sep_arcsec": sep,
    }
    if rg_col:
        matched_data["R_G_kids"] = df_kids[rg_col].values[idx_kids]
        matched_data["R_G_dr5"] = df_dr5[rg_col].values[idx_dr5]
    if mstar_col:
        matched_data["log_Mstar_kids"] = df_kids[mstar_col].values[idx_kids]
        matched_data["log_Mstar_dr5"] = df_dr5[mstar_col].values[idx_dr5]

    df_matched = pd.DataFrame(matched_data)

    # Step 4: Compute statistics
    print("\n[4] Computing overlap statistics...")

    if "R_G_kids" not in df_matched.columns:
        print("  WARNING: R_G column not identified. Cannot compute size comparison.")
        stats = {
            "n_kids": len(df_kids),
            "n_dr5": len(df_dr5),
            "n_overlap": n_overlap,
            "n_kids_only": n_kids_only,
            "n_dr5_only": n_dr5_only,
            "warning": "R_G column not found — size comparison not performed.",
        }
    else:
        stats = compute_overlap_statistics(df_matched, R_MW_THRESHOLDS)
        stats["n_kids"] = len(df_kids)
        stats["n_dr5"] = len(df_dr5)
        stats["n_overlap"] = n_overlap
        stats["n_kids_only"] = n_kids_only
        stats["n_dr5_only"] = n_dr5_only
        stats["overlap_frac_of_kids"] = n_overlap / len(df_kids)
        stats["overlap_frac_of_dr5"] = n_overlap / len(df_dr5)
        stats["match_tolerance_arcsec"] = MATCH_TOLERANCE_ARCSEC
        stats["median_separation_arcsec"] = float(np.median(sep))

    # Step 5: Save results
    output_path = results_dir / "lens_overlap_results.json"
    with open(output_path, "w") as f:
        json.dump(stats, f, indent=2, default=str)
    print(f"\n  Saved: {output_path}")

    # Step 6: Generate plots
    print("\n[5] Generating plots...")
    if "R_G_kids" in df_matched.columns:
        make_overlap_plots(df_matched, stats, str(figures_dir))
    else:
        print("  Skipping plots (no R_G data).")

    # Step 7: Summary
    print("\n" + "=" * 70)
    print("SUMMARY")
    print("=" * 70)
    print(f"  KiDS galaxies:  {len(df_kids)}")
    print(f"  DR5 galaxies:   {len(df_dr5)}")
    print(f"  Overlapping:    {n_overlap} ({n_overlap/len(df_kids)*100:.1f}% of KiDS)")

    if "R_G_comparison" in stats:
        rg = stats["R_G_comparison"]
        print(f"\n  R_G offset (DR5 - KiDS):")
        print(f"    Mean:   {rg['mean_offset_kpc']:+.3f} kpc")
        print(f"    Median: {rg['median_offset_kpc']:+.3f} kpc")
        print(f"    Std:    {rg['std_offset_kpc']:.3f} kpc")
        print(f"    Corr:   {rg['correlation']:.3f}")

        print(f"\n  Threshold switching:")
        for name, sw in stats["threshold_switching"].items():
            print(f"    R_MW = {sw['R_MW_kpc']} kpc: "
                  f"{sw['n_switched']}/{n_overlap} switched "
                  f"({sw['switching_fraction']*100:.1f}%)")

    print(f"\n  Results: {output_path}")
    print("=" * 70)


if __name__ == "__main__":
    main()
