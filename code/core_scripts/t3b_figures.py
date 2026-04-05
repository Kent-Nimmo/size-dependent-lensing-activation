#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Publication Figure Generation — Prediction Paper (MNRAS Target)
================================================================

Generates all 6 publication figures from existing result files.
Outputs PDF (for LaTeX) and PNG (for preview) at 300 DPI.

USAGE:
    python t3b_figures.py [--base-dir PATH] [--figures-dir PATH]

DEPENDENCIES:
    pip install matplotlib numpy pandas

OUTPUT:
    figures/fig1_scan_grid.pdf       — Activation scan grid (2 panels)
    figures/fig2_bootstrap.pdf       — Bootstrap null distributions (2 panels)
    figures/fig3_activation_coeffs.pdf — Per-bin d_m comparison (1 panel)
    figures/fig4_size_slopes.pdf     — Size-regression slopes (1 panel)
    figures/fig5_fmw_vs_atheta.pdf   — f_MW vs A_θ (3 panels)
    figures/fig6_pout.pdf            — P_out diagnostic (optional)
"""

import os
import sys
import json
import argparse
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator

# ==============================================================================
# CONFIGURATION
# ==============================================================================

DEFAULT_BASE = os.path.expanduser(
    r"C:\Users\kent\BeastFlow\dark_matter_papers\prediction_T3_lensing"
)

# MNRAS style
SINGLE_COL_WIDTH = 3.3   # inches
DOUBLE_COL_WIDTH = 7.0   # inches
DPI = 300

# Colour scheme
C_DR5 = "#2166ac"       # blue for DR5
C_KIDS = "#d95f02"      # orange for KiDS
C_NULL = "#999999"       # grey for null/reference
C_THRESHOLD = "#e31a1c"  # red for observed values
C_SHADE = "#fc8d62"      # orange/red for p-value shading
C_CDM = "#d9d9d9"        # light grey for CDM-expected region

# Mass bin labels (display format)
MASS_LABELS = [r"$10.2$–$10.5$", r"$10.5$–$10.8$", r"$10.8$–$11.1$"]
MASS_KEYS = ["10.2\u201310.5", "10.5\u201310.8", "10.8\u201311.1"]

RG_MIDS = {"1.5\u20133.0": 2.25, "3.0\u20135.0": 4.0,
            "5.0\u20138.0": 6.5, "8.0\u201312.0": 10.0}


def detect_scan_columns(df):
    """Detect R_seam and delta_AIC columns in scan CSVs.

    Known formats:
      Original: R_MW_kpc, eta, n, dAICc, slope_vs_frac
      Quantile: R_seam, eta, delta_aic, delta_aicc, n_stacks
    """
    r_col = None
    daic_col = None

    for c in df.columns:
        cl = c.lower()
        if cl in ("r_mw_kpc", "r_seam", "r_mw"):
            r_col = c
        # Prefer dAICc or delta_aic over raw columns
        if cl == "daicc":
            daic_col = c
        elif cl == "delta_aic" and daic_col is None:
            daic_col = c
        elif cl == "delta_aicc" and daic_col is None:
            daic_col = c

    if r_col is None:
        r_col = df.columns[0]
    if daic_col is None:
        # Last resort: first numeric column that's not r_col or eta
        for c in df.columns:
            if c not in (r_col, "eta", "n", "n_stacks") and df[c].dtype in [np.float64, np.float32]:
                daic_col = c
                break

    return r_col, daic_col


def setup_style():
    """Configure MNRAS-compatible matplotlib style."""
    plt.rcParams.update({
        "font.family": "serif",
        "font.size": 10,
        "axes.labelsize": 10,
        "axes.titlesize": 10,
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        "legend.fontsize": 8,
        "figure.dpi": DPI,
        "savefig.dpi": DPI,
        "savefig.bbox": "tight",
        "text.usetex": False,  # Set True if LaTeX is available on system
        "mathtext.fontset": "cm",
    })


def save_fig(fig, figures_dir, name):
    """Save figure as both PDF and PNG."""
    pdf_path = os.path.join(figures_dir, f"{name}.pdf")
    png_path = os.path.join(figures_dir, f"{name}.png")
    fig.savefig(pdf_path, dpi=DPI, bbox_inches="tight")
    fig.savefig(png_path, dpi=DPI, bbox_inches="tight")
    print(f"  Saved: {pdf_path}")
    print(f"  Saved: {png_path}")
    plt.close(fig)


# ==============================================================================
# FIGURE 1: Activation Scan Grid
# ==============================================================================

def _plot_scan_panel(ax, scan_file, quantile_file, color, best_r, title, label):
    """Plot a single scan panel with optional quantile overlay."""
    has_original = os.path.exists(scan_file)
    has_quantile = quantile_file and os.path.exists(quantile_file)

    if not has_original and not has_quantile:
        ax.text(0.5, 0.5, f"{os.path.basename(scan_file)}\nnot found",
                transform=ax.transAxes, ha="center", fontsize=9, color="grey")
        return

    # Original scan (eta=0 slice)
    if has_original:
        df = pd.read_csv(scan_file)
        r_col, daic_col = detect_scan_columns(df)
        if r_col and daic_col:
            subset = df[df["eta"] == 0.0].sort_values(r_col) if "eta" in df.columns else df.sort_values(r_col)
            ax.plot(subset[r_col], subset[daic_col], "o-", color=color,
                    markersize=4, linewidth=1.2, label="Original (10 stacks)")
            yrange = subset[daic_col].max() - subset[daic_col].min()
            ax.annotate(f"range = {yrange:.1f}",
                        xy=(0.95, 0.95), xycoords="axes fraction",
                        ha="right", va="top", fontsize=8,
                        bbox=dict(facecolor="white", edgecolor="grey", alpha=0.8))

    # Quantile scan overlay (if available)
    if has_quantile:
        qdf = pd.read_csv(quantile_file)
        r_col_q, daic_col_q = detect_scan_columns(qdf)
        if r_col_q and daic_col_q:
            subset_q = qdf[qdf["eta"] == 0.0].sort_values(r_col_q) if "eta" in qdf.columns else qdf.sort_values(r_col_q)
            # Drop rows where daic is NaN
            subset_q = subset_q.dropna(subset=[daic_col_q])
            if len(subset_q) > 0:
                ax.plot(subset_q[r_col_q], subset_q[daic_col_q], "s--", color=color,
                        markersize=3, linewidth=0.9, alpha=0.6,
                        label=f"Quantile ({int(subset_q['n_stacks'].iloc[0]) if 'n_stacks' in subset_q.columns else '?'} stacks)")

    ax.axvline(best_r, ls="--", color=C_THRESHOLD, linewidth=0.8,
               label=fr"$R_{{\rm MW}} = {best_r}\,$kpc")
    ax.set_xlabel(r"$R_{\rm seam}$ (kpc)")
    ax.set_ylabel(r"$\Delta$AIC")
    ax.set_title(title)
    ax.legend(loc="best", fontsize=7)
    ax.xaxis.set_minor_locator(AutoMinorLocator())


def fig1_scan_grid(results_dir, figures_dir):
    """
    Figure 1: ΔAIC landscape across (R_seam, eta) grid.
    Two panels: (a) KiDS-selected, (b) DR5-selected.
    Overlays quantile scan results if available.
    """
    print("\n  Figure 1: Activation scan grid...")

    fig, axes = plt.subplots(1, 2, figsize=(DOUBLE_COL_WIDTH, 3.5), sharey=False)

    _plot_scan_panel(
        axes[0],
        os.path.join(results_dir, "t3b_scan__kids.csv"),
        os.path.join(results_dir, "quantile_scan__kids_legacy.csv"),
        C_KIDS, 5.0,
        "(a) KiDS-selected (training)", "KiDS"
    )

    _plot_scan_panel(
        axes[1],
        os.path.join(results_dir, "t3b_scan__dr5.csv"),
        None,  # no quantile DR5 scan yet
        C_DR5, 6.0,
        "(b) DR5-selected (validation)", "DR5"
    )

    fig.tight_layout()
    save_fig(fig, figures_dir, "fig1_scan_grid")


# ==============================================================================
# FIGURE 2: Bootstrap Null Distributions
# ==============================================================================

def fig2_bootstrap(results_dir, figures_dir):
    """
    Figure 2: Parametric bootstrap null distributions.
    Two panels: (a) DR5, (b) KiDS.
    """
    print("\n  Figure 2: Bootstrap null distributions...")

    boot_file = os.path.join(results_dir, "null_bootstrap_results.json")
    if not os.path.exists(boot_file):
        print(f"    SKIP: {boot_file} not found")
        return

    with open(boot_file) as f:
        boot = json.load(f)

    fig, axes = plt.subplots(1, 2, figsize=(DOUBLE_COL_WIDTH, 3.5))

    for ax, (sample, label, obs_daic, p_val) in zip(axes, [
        ("dr5", "DR5", 22.3, 0.304),
        ("kids", "KiDS", 10.4, 0.535),
    ]):
        data = boot.get(sample, {})
        daic_vals = np.array(data.get("bootstrap_delta_aic_values",
                                       data.get("delta_aic_boot", [])))

        if len(daic_vals) == 0:
            ax.text(0.5, 0.5, f"No bootstrap data\nfor {sample}",
                    transform=ax.transAxes, ha="center")
            continue

        # Histogram
        bins = np.linspace(-10, max(150, np.percentile(daic_vals, 99.5)), 60)
        ax.hist(daic_vals, bins=bins, density=True, color="#a6cee3",
                edgecolor="#1f78b4", linewidth=0.3, alpha=0.8, zorder=2)

        # Shade p-value region
        bin_width = bins[1] - bins[0]
        hist_vals, bin_edges = np.histogram(daic_vals, bins=bins, density=True)
        for i in range(len(hist_vals)):
            if bin_edges[i] >= obs_daic:
                ax.bar(bin_edges[i], hist_vals[i], width=bin_width,
                       color=C_SHADE, alpha=0.6, edgecolor="none", zorder=3)

        # Observed ΔAIC line
        ymax = ax.get_ylim()[1]
        ax.axvline(obs_daic, color=C_THRESHOLD, linewidth=1.5, zorder=5,
                   label=fr"$\Delta$AIC$_{{\rm obs}}$ = {obs_daic}")

        # Pre-registered threshold
        ax.axvline(10, color=C_NULL, linewidth=1, ls="--", zorder=4,
                   label=r"Pre-reg threshold = 10")

        # p-value annotation
        ax.annotate(f"$p = {p_val}$",
                    xy=(0.95, 0.92), xycoords="axes fraction",
                    ha="right", va="top", fontsize=10, fontweight="bold",
                    bbox=dict(facecolor="white", edgecolor="grey", alpha=0.9))

        ax.set_xlabel(r"$\Delta$AIC")
        ax.set_ylabel("Density")
        ax.set_title(f"({chr(97 + list(axes).index(ax))}) {label} ($p = {p_val}$)")
        ax.legend(loc="upper right", fontsize=7)
        ax.set_xlim(-10, 150)
        ax.xaxis.set_minor_locator(AutoMinorLocator())

    fig.tight_layout()
    save_fig(fig, figures_dir, "fig2_bootstrap")


# ==============================================================================
# FIGURE 3: Per-Bin Activation Coefficients d_m
# ==============================================================================

def fig3_activation_coefficients(results_dir, figures_dir):
    """
    Figure 3: Per-bin d_m comparison between DR5 and KiDS.
    """
    print("\n  Figure 3: Activation coefficients d_m...")

    reg_file = os.path.join(results_dir, "pooled_regression_results.json")
    if not os.path.exists(reg_file):
        print(f"    SKIP: {reg_file} not found")
        return

    with open(reg_file) as f:
        reg = json.load(f)

    # Extract d_m and SE for each sample × mass bin
    fig, ax = plt.subplots(figsize=(SINGLE_COL_WIDTH + 1.5, 4.0))

    x_positions = np.arange(len(MASS_KEYS))
    offset = 0.12  # horizontal offset for side-by-side

    for sample, color, marker, x_off, label in [
        ("dr5", C_DR5, "o", -offset, "DR5-selected"),
        ("kids", C_KIDS, "^", +offset, "KiDS-selected"),
    ]:
        data = reg.get(sample, {})
        coeffs = data.get("per_bin_coefficients_activation", {})

        d_vals = []
        d_errs = []
        t_stats = []
        for mk in MASS_KEYS:
            c = coeffs.get(mk, {})
            d_vals.append(c.get("d_m", 0))
            d_errs.append(c.get("d_se", 0))
            t_val = c.get("t_stat_dm", 0)
            t_stats.append(t_val)

        ax.errorbar(x_positions + x_off, d_vals, yerr=d_errs,
                     fmt=marker, color=color, capsize=3, markersize=7,
                     linewidth=1.2, label=label, zorder=5)

        # Annotate t-statistics
        for i, (dv, ts) in enumerate(zip(d_vals, t_stats)):
            y_offset = 0.05 if dv >= 0 else -0.1
            if abs(dv) > 0.5:
                y_offset = 0.15 if dv >= 0 else -0.2
            ax.annotate(f"$t={ts:.1f}$",
                        xy=(x_positions[i] + x_off, dv + y_offset),
                        fontsize=7, ha="center", color=color, alpha=0.8)

    ax.axhline(0, color=C_NULL, linewidth=0.8, ls="--", zorder=1)
    ax.set_xticks(x_positions)
    ax.set_xticklabels(MASS_LABELS)
    ax.set_xlabel(r"Stellar mass bin ($\log M_*/M_\odot$)")
    ax.set_ylabel(r"$d_m$ (activation coefficient)")
    ax.legend(loc="lower left")
    ax.yaxis.set_minor_locator(AutoMinorLocator())

    # Note about high-mass DR5 outlier
    ax.annotate("DR5 high-mass:\noutlier-driven\n(single stack)",
                xy=(2 - offset, -1.44), xytext=(1.2, -1.0),
                fontsize=7, color=C_DR5, alpha=0.7,
                arrowprops=dict(arrowstyle="->", color=C_DR5, alpha=0.5))

    fig.tight_layout()
    save_fig(fig, figures_dir, "fig3_activation_coeffs")


# ==============================================================================
# FIGURE 4: Size-Regression Slopes
# ==============================================================================

def fig4_size_slopes(results_dir, figures_dir):
    """
    Figure 4: Size-regression slopes b_m comparison.
    """
    print("\n  Figure 4: Size-regression slopes...")

    reg_file = os.path.join(results_dir, "pooled_regression_results.json")
    kids_file = os.path.join(results_dir, "size_regression_robust_kids.json")

    if not os.path.exists(reg_file):
        print(f"    SKIP: {reg_file} not found")
        return

    with open(reg_file) as f:
        reg = json.load(f)

    fig, ax = plt.subplots(figsize=(SINGLE_COL_WIDTH + 0.5, 3.5))

    x_positions = np.arange(len(MASS_KEYS))
    offset = 0.12

    # CDM-expected region (negative slopes)
    ax.axhspan(-0.08, 0, color=C_CDM, alpha=0.4, zorder=0)
    ax.text(0.02, -0.04, r"$\Lambda$CDM expected", fontsize=7, color="#666666",
            transform=ax.get_yaxis_transform(), va="center")

    # DR5 slopes from pooled null model
    dr5_null = reg.get("dr5", {}).get("per_bin_coefficients_null", {})
    dr5_bm = [dr5_null.get(mk, {}).get("b_m", 0) for mk in MASS_KEYS]
    dr5_se = [dr5_null.get(mk, {}).get("b_se", 0) for mk in MASS_KEYS]

    ax.errorbar(x_positions - offset, dr5_bm, yerr=dr5_se,
                fmt="o", color=C_DR5, capsize=3, markersize=7,
                linewidth=1.2, label="DR5-selected", zorder=5)

    # KiDS slopes from size_regression_robust if available
    if os.path.exists(kids_file):
        with open(kids_file) as f:
            kids_reg = json.load(f)

        kids_slopes = []
        kids_ci_lo = []
        kids_ci_hi = []

        # Extract per-bin slopes (structure may vary)
        if isinstance(kids_reg, dict):
            for mk in MASS_KEYS:
                bin_data = kids_reg.get(mk, {})
                slope = bin_data.get("slope_Atheta_vs_RG", bin_data.get("slope", 0))
                ci16 = bin_data.get("CI_16", slope - 0.01)
                ci84 = bin_data.get("CI_84", slope + 0.01)
                kids_slopes.append(slope)
                kids_ci_lo.append(slope - ci16)
                kids_ci_hi.append(ci84 - slope)

            ax.errorbar(x_positions + offset, kids_slopes,
                        yerr=[kids_ci_lo, kids_ci_hi],
                        fmt="^", color=C_KIDS, capsize=3, markersize=7,
                        linewidth=1.2, label="KiDS-selected", zorder=5)
    else:
        # Use null model coefficients from pooled regression
        kids_null = reg.get("kids", {}).get("per_bin_coefficients_null", {})
        kids_bm = [kids_null.get(mk, {}).get("b_m", 0) for mk in MASS_KEYS]
        kids_se = [kids_null.get(mk, {}).get("b_se", 0) for mk in MASS_KEYS]
        ax.errorbar(x_positions + offset, kids_bm, yerr=kids_se,
                    fmt="^", color=C_KIDS, capsize=3, markersize=7,
                    linewidth=1.2, label="KiDS-selected", zorder=5)

    ax.axhline(0, color="black", linewidth=0.5, ls="-", zorder=1)
    ax.set_xticks(x_positions)
    ax.set_xticklabels(MASS_LABELS)
    ax.set_xlabel(r"Stellar mass bin ($\log M_*/M_\odot$)")
    ax.set_ylabel(r"Size slope $b_m$ ($A_\theta$ per kpc)")
    ax.legend(loc="upper left", fontsize=8)
    ax.yaxis.set_minor_locator(AutoMinorLocator())

    fig.tight_layout()
    save_fig(fig, figures_dir, "fig4_size_slopes")


# ==============================================================================
# FIGURE 5: f_MW vs A_theta (3 panels)
# ==============================================================================

def fig5_fmw_vs_atheta(results_dir, figures_dir):
    """
    Figure 5: Activation fraction f_MW vs plateau amplitude A_θ.
    Three panels (one per mass bin). Shows both DR5 and KiDS stacks.
    """
    print("\n  Figure 5: f_MW vs A_theta...")

    # Load plateau and stack_x data
    datasets = {}
    for sample in ["dr5", "kids"]:
        plateau_file = os.path.join(results_dir, f"lensing_plateau__{sample}.csv")
        stack_x_file = os.path.join(results_dir, f"t3b_stack_x__{sample}.csv")

        if not os.path.exists(plateau_file) or not os.path.exists(stack_x_file):
            print(f"    Missing data for {sample}: plateau={os.path.exists(plateau_file)}, "
                  f"stack_x={os.path.exists(stack_x_file)}")
            continue

        plateau = pd.read_csv(plateau_file)
        stack_x = pd.read_csv(stack_x_file)

        # Best-fit parameters
        best_r = 6.0 if sample == "dr5" else 5.0
        best_eta = 0.0

        sx = stack_x[(stack_x["R_MW_kpc"] == best_r) & (stack_x["eta"] == best_eta)]
        claimable = plateau[plateau["claimable"].astype(str).str.lower() == "true"]
        merged = pd.merge(claimable,
                          sx[["Mstar_bin", "R_G_bin", "frac_x_gt"]],
                          on=["Mstar_bin", "R_G_bin"], how="inner")
        merged["RG_mid"] = merged["R_G_bin"].map(RG_MIDS)
        # Compute sigma from CIs, handling NaN
        ci_lo = merged.get("A_theta_CI_low", pd.Series(dtype=float))
        ci_hi = merged.get("A_theta_CI_high", pd.Series(dtype=float))
        merged["sigma"] = ((ci_hi - ci_lo) / 2.0).fillna(0.01)
        datasets[sample] = merged

    if not datasets:
        print("    SKIP: No data available for Figure 5")
        return

    fig, axes = plt.subplots(1, 3, figsize=(DOUBLE_COL_WIDTH, 2.8), sharey=True)

    for ax, mk, ml in zip(axes, MASS_KEYS, MASS_LABELS):
        for sample, color, marker, label in [
            ("dr5", C_DR5, "o", "DR5"),
            ("kids", C_KIDS, "^", "KiDS"),
        ]:
            if sample not in datasets:
                continue
            d = datasets[sample]
            sub = d[d["Mstar_bin"] == mk]
            if len(sub) == 0:
                continue

            # Error bars from CI (handle missing/NaN gracefully)
            yerr_lo = (sub["A_theta"] - sub["A_theta_CI_low"]).fillna(0).abs()
            yerr_hi = (sub["A_theta_CI_high"] - sub["A_theta"]).fillna(0).abs()
            yerr = np.array([yerr_lo.values, yerr_hi.values])

            ax.errorbar(sub["frac_x_gt"], sub["A_theta"], yerr=yerr,
                        fmt=marker, color=color, capsize=2, markersize=5,
                        linewidth=0.8, label=label, alpha=0.8, zorder=5)

            # Fit line (if ≥2 points)
            if len(sub) >= 2:
                x_fit = np.linspace(sub["frac_x_gt"].min() - 0.05,
                                    sub["frac_x_gt"].max() + 0.05, 50)
                try:
                    coeffs = np.polyfit(sub["frac_x_gt"], sub["A_theta"], 1,
                                        w=1.0/np.maximum(sub["sigma"], 1e-6))
                    ax.plot(x_fit, np.polyval(coeffs, x_fit), "--",
                            color=color, linewidth=0.8, alpha=0.5)
                except (np.linalg.LinAlgError, ValueError):
                    pass

        ax.axhline(0, color=C_NULL, linewidth=0.5, ls=":")
        ax.set_xlabel(r"$f_{\rm MW}$")
        ax.set_title(ml, fontsize=9)
        ax.xaxis.set_minor_locator(AutoMinorLocator())

    axes[0].set_ylabel(r"$A_\theta$ (plateau amplitude)")
    axes[0].legend(fontsize=7, loc="best")

    fig.tight_layout()
    save_fig(fig, figures_dir, "fig5_fmw_vs_atheta")


# ==============================================================================
# FIGURE 6: P_out Bootstrap Diagnostic (Optional)
# ==============================================================================

def fig6_pout(results_dir, figures_dir):
    """
    Figure 6 (optional): P_out diagnostic visualization.
    Shows the direction of the activation signal via bootstrap medians.
    """
    print("\n  Figure 6: P_out diagnostic (placeholder)...")

    # This figure requires per-bin bootstrap data that may not be in the
    # current result files. Create a summary comparison instead.

    fig, ax = plt.subplots(figsize=(SINGLE_COL_WIDTH + 0.5, 3.0))

    # Known P_out values from the manuscript
    pout_data = {
        "DR5 low":  {"pout": np.nan, "label": r"$10.2$–$10.5$"},
        "DR5 mid":  {"pout": 0.901, "label": r"$10.5$–$10.8$"},
        "DR5 high": {"pout": 0.832, "label": r"$10.8$–$11.1$"},
        "KiDS low":  {"pout": np.nan, "label": r"$10.2$–$10.5$"},
        "KiDS mid":  {"pout": 0.039, "label": r"$10.5$–$10.8$"},
        "KiDS high": {"pout": np.nan, "label": r"$10.8$–$11.1$"},
    }

    # Plot as grouped bars
    x = np.arange(3)
    dr5_pout = [np.nan, 0.901, 0.832]
    kids_pout = [np.nan, 0.039, np.nan]

    bar_width = 0.3
    bars_dr5 = ax.bar(x - bar_width/2, dr5_pout, bar_width, color=C_DR5,
                       label="DR5-selected", alpha=0.8, zorder=3)
    bars_kids = ax.bar(x + bar_width/2, kids_pout, bar_width, color=C_KIDS,
                       label="KiDS-selected", alpha=0.8, zorder=3)

    # Reference lines
    ax.axhline(0.5, color=C_NULL, linewidth=1, ls="--", zorder=1,
               label=r"$P_{\rm out} = 0.5$ (no preference)")

    # Shading: above 0.5 = positive activation, below = suppression
    ax.axhspan(0.5, 1.0, color="#d4edda", alpha=0.3, zorder=0)
    ax.axhspan(0.0, 0.5, color="#f8d7da", alpha=0.3, zorder=0)
    ax.text(0.02, 0.8, "Positive\nactivation", fontsize=7, color="#28a745",
            transform=ax.get_yaxis_transform(), va="center")
    ax.text(0.02, 0.2, "Suppression", fontsize=7, color="#dc3545",
            transform=ax.get_yaxis_transform(), va="center")

    # Annotate values
    for i, (dv, kv) in enumerate(zip(dr5_pout, kids_pout)):
        if np.isfinite(dv):
            ax.text(x[i] - bar_width/2, dv + 0.02, f"{dv:.3f}",
                    ha="center", va="bottom", fontsize=7, color=C_DR5)
        else:
            ax.text(x[i] - bar_width/2, 0.05, "NaN",
                    ha="center", va="bottom", fontsize=7, color=C_DR5, alpha=0.5)
        if np.isfinite(kv):
            ax.text(x[i] + bar_width/2, kv + 0.02, f"{kv:.3f}",
                    ha="center", va="bottom", fontsize=7, color=C_KIDS)
        else:
            ax.text(x[i] + bar_width/2, 0.05, "NaN",
                    ha="center", va="bottom", fontsize=7, color=C_KIDS, alpha=0.5)

    ax.set_xticks(x)
    ax.set_xticklabels(MASS_LABELS)
    ax.set_xlabel(r"Stellar mass bin ($\log M_*/M_\odot$)")
    ax.set_ylabel(r"$P_{\rm out}$")
    ax.set_ylim(0, 1.05)
    ax.legend(loc="upper right", fontsize=7)

    fig.tight_layout()
    save_fig(fig, figures_dir, "fig6_pout")


# ==============================================================================
# MAIN
# ==============================================================================

def main():
    parser = argparse.ArgumentParser(description="Generate publication figures")
    parser.add_argument("--base-dir", default=DEFAULT_BASE)
    parser.add_argument("--figures-dir", default=None,
                        help="Output directory for figures")
    args = parser.parse_args()

    results_dir = os.path.join(args.base_dir, "results")
    figures_dir = args.figures_dir or os.path.join(args.base_dir, "figures")
    os.makedirs(figures_dir, exist_ok=True)

    print("=" * 60)
    print("Publication Figure Generation")
    print(f"  Results: {results_dir}")
    print(f"  Output:  {figures_dir}")
    print("=" * 60)

    setup_style()

    # Check which result files exist
    print("\nChecking result files:")
    for fname in ["pooled_regression_results.json", "null_bootstrap_results.json",
                   "t3b_scan__kids.csv", "t3b_scan__dr5.csv",
                   "quantile_scan__kids_legacy.csv",
                   "lensing_plateau__dr5.csv", "lensing_plateau__kids.csv",
                   "t3b_stack_x__dr5.csv", "t3b_stack_x__kids.csv",
                   "size_regression_robust_kids.json",
                   "size_regression_robust_dr5.json"]:
        path = os.path.join(results_dir, fname)
        exists = os.path.exists(path)
        status = "OK" if exists else "MISSING"
        print(f"  {status} {fname}")

    # Generate all figures
    fig1_scan_grid(results_dir, figures_dir)
    fig2_bootstrap(results_dir, figures_dir)
    fig3_activation_coefficients(results_dir, figures_dir)
    fig4_size_slopes(results_dir, figures_dir)
    fig5_fmw_vs_atheta(results_dir, figures_dir)
    fig6_pout(results_dir, figures_dir)

    # Print manifest
    print("\n" + "=" * 60)
    print("MANIFEST")
    print("=" * 60)
    for f in sorted(os.listdir(figures_dir)):
        fpath = os.path.join(figures_dir, f)
        size_kb = os.path.getsize(fpath) / 1024
        print(f"  {f:40s} ({size_kb:.0f} KB)")
    print(f"\nTotal: {len(os.listdir(figures_dir))} files in {figures_dir}")


if __name__ == "__main__":
    main()
