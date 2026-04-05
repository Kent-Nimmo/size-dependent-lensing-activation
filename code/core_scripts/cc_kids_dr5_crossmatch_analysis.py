#!/usr/bin/env python3
"""
KiDS-DR5 lens cross-match, threshold-switch analysis, and figure generation.

This is a catalogue-comparison script only. It does not rerun the lensing
pipeline; it consumes the exported lens FITS tables used elsewhere in the repo.
"""

from __future__ import annotations

import argparse
import json
import math
import platform
import sys
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord, search_around_sky
import astropy.units as u
from astropy.cosmology import Planck15
from astropy.io import fits
from astropy.table import Table
from scipy import stats


MATCH_RADII_ARCSEC = [0.5, 1.0, 2.0]
PRIMARY_MATCH_RADIUS_ARCSEC = 1.0
THRESHOLDS_KPC = [6.5, 7.0]
MASS_BINS = [
    (10.2, 10.5, "10.2–10.5"),
    (10.5, 10.8, "10.5–10.8"),
    (10.8, 11.1, "10.8–11.1"),
]
DISTANCE_BINS_KPC = [0.0, 0.25, 0.5, 1.0, 2.0, 5.0, np.inf]
FIGURE_SPECS = [
    ("fig_kids_dr5_crossmatch_scatter", "Figure A"),
    ("fig_kids_dr5_size_distributions", "Figure B"),
    ("fig_kids_dr5_threshold_switch", "Figure C"),
]


@dataclass(frozen=True)
class MatchOutputs:
    per_kids: pd.DataFrame
    unique_matches: pd.DataFrame
    summary: dict[str, Any]


def mass_bin_label(values: pd.Series | np.ndarray) -> pd.Series:
    arr = np.asarray(values, dtype=float)
    out = np.full(arr.shape, "out_of_range", dtype=object)
    for lo, hi, label in MASS_BINS:
        mask = (arr >= lo) & (arr < hi)
        out[mask] = label
    return pd.Series(out)


def as_native(value: Any) -> Any:
    if isinstance(value, dict):
        return {str(k): as_native(v) for k, v in value.items()}
    if isinstance(value, list):
        return [as_native(v) for v in value]
    if isinstance(value, tuple):
        return [as_native(v) for v in value]
    if isinstance(value, (np.floating,)):
        if math.isnan(float(value)):
            return None
        return float(value)
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.bool_,)):
        return bool(value)
    return value


def load_lens_catalogues(kids_path: Path, dr5_path: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    kids = Table(fits.getdata(kids_path, 1)).to_pandas()
    dr5 = Table(fits.getdata(dr5_path, 1)).to_pandas()

    dr5_rg_deg = np.sqrt(dr5["A_WORLD"].astype(float).values * dr5["B_WORLD"].astype(float).values)
    dr5_da_kpc = Planck15.angular_diameter_distance(dr5["Z_LENS"].astype(float).values).value * 1e3
    dr5["R_G_KPC"] = np.radians(dr5_rg_deg) * dr5_da_kpc

    kids["MASS_BIN_PRIMARY"] = mass_bin_label(kids["LOG_MSTAR"])
    dr5["MASS_BIN_PRIMARY"] = mass_bin_label(dr5["LOG_MSTAR"])
    return kids, dr5


def build_manifest(
    kids_path: Path,
    dr5_path: Path,
    output_dir: Path,
    figures_dir: Path,
) -> dict[str, Any]:
    return {
        "task": "KiDS-DR5 lens cross-match and threshold-switch analysis",
        "analysis_date": pd.Timestamp.utcnow().isoformat(),
        "paths": {
            "kids_catalogue": str(kids_path),
            "dr5_catalogue": str(dr5_path),
            "output_dir": str(output_dir),
            "figures_dir": str(figures_dir),
        },
        "columns": {
            "kids": {
                "id": "LENS_ID",
                "ra_deg": "RA",
                "dec_deg": "DEC",
                "redshift": "Z_LENS",
                "stellar_mass_log10": "LOG_MSTAR",
                "size_kpc": "R_G_KPC",
            },
            "dr5": {
                "id": "LENS_ID",
                "ra_deg": "RA",
                "dec_deg": "DEC",
                "redshift": "Z_LENS",
                "stellar_mass_log10": "LOG_MSTAR",
                "stellar_mass_log10_alt": "LOG_MSTAR_BEST",
                "size_formula": "R_G_kpc = radians(sqrt(A_WORLD * B_WORLD)) * D_A(z)",
                "size_inputs": ["A_WORLD", "B_WORLD", "Z_LENS"],
            },
        },
        "prefilters_applied_before_matching": [
            "None inside this script; the exported FITS tables are treated as the frozen lens samples used by the paper.",
        ],
        "matching": {
            "primary_radius_arcsec": PRIMARY_MATCH_RADIUS_ARCSEC,
            "sensitivity_radii_arcsec": MATCH_RADII_ARCSEC,
            "primary_classification": {
                "unique_good": "exactly one counterpart within radius on both sides",
                "ambiguous": "multiple candidates within radius on either side",
                "unmatched": "no counterpart within radius",
            },
        },
        "mass_binning_reference": {
            "primary_reference": "KiDS LOG_MSTAR",
            "bins_log10_msun": [[lo, hi] for lo, hi, _ in MASS_BINS],
            "note": "KiDS and DR5 stellar-mass bin assignments disagree for many matched galaxies, so primary stratification is anchored to KiDS for a stable reference sample.",
        },
        "random_seeds": None,
        "software": {
            "python": sys.version.split()[0],
            "platform": platform.platform(),
            "numpy": np.__version__,
            "pandas": pd.__version__,
            "matplotlib": matplotlib.__version__,
            "astropy": sys.modules["astropy"].__version__,
            "scipy": sys.modules["scipy"].__version__,
            "pyarrow": __import__("pyarrow").__version__,
        },
    }


def perform_crossmatch(kids: pd.DataFrame, dr5: pd.DataFrame) -> MatchOutputs:
    kids_coord = SkyCoord(kids["RA"].values * u.deg, kids["DEC"].values * u.deg)
    dr5_coord = SkyCoord(dr5["RA"].values * u.deg, dr5["DEC"].values * u.deg)

    sensitivity: dict[str, Any] = {}
    primary_pairs = None

    for radius in MATCH_RADII_ARCSEC:
        idx_dr5, idx_kids, sep2d, _ = search_around_sky(dr5_coord, kids_coord, radius * u.arcsec)
        pairs = pd.DataFrame(
            {
                "kids_idx": idx_kids.astype(np.int64),
                "dr5_idx": idx_dr5.astype(np.int64),
                "sep_arcsec": sep2d.arcsec.astype(np.float64),
            }
        ).sort_values(["kids_idx", "sep_arcsec", "dr5_idx"], ignore_index=True)
        kids_counts = Counter(pairs["kids_idx"].tolist())
        dr5_counts = Counter(pairs["dr5_idx"].tolist())
        best = pairs.groupby("kids_idx", as_index=False).first()
        best["n_dr5_within_radius"] = best["kids_idx"].map(kids_counts)
        best["n_kids_on_dr5_candidate"] = best["dr5_idx"].map(dr5_counts)
        unique_mask = (best["n_dr5_within_radius"] == 1) & (best["n_kids_on_dr5_candidate"] == 1)

        sensitivity[str(radius)] = {
            "radius_arcsec": radius,
            "pair_count": int(len(pairs)),
            "kids_with_any_match": int(len(kids_counts)),
            "dr5_with_any_match": int(len(dr5_counts)),
            "unique_good_matches": int(unique_mask.sum()),
            "kids_with_multiple_candidates": int(sum(v > 1 for v in kids_counts.values())),
            "dr5_with_multiple_candidates": int(sum(v > 1 for v in dr5_counts.values())),
        }

        if abs(radius - PRIMARY_MATCH_RADIUS_ARCSEC) < 1e-9:
            primary_pairs = (pairs, best, kids_counts, dr5_counts)

    if primary_pairs is None:
        raise RuntimeError("Primary match radius was not evaluated.")

    pairs, best, kids_counts, dr5_counts = primary_pairs
    unique_mask = (best["n_dr5_within_radius"] == 1) & (best["n_kids_on_dr5_candidate"] == 1)
    ambiguous_kids = set(best.loc[~unique_mask, "kids_idx"].tolist())
    matched_kids = set(best["kids_idx"].tolist())

    per_kids = kids.copy().reset_index(drop=True)
    per_kids["kids_index"] = np.arange(len(per_kids), dtype=np.int64)
    per_kids["match_status"] = "unmatched"
    per_kids.loc[list(ambiguous_kids), "match_status"] = "ambiguous"
    per_kids.loc[best.loc[unique_mask, "kids_idx"].to_numpy(), "match_status"] = "unique_good"
    per_kids["n_dr5_within_1as"] = 0
    per_kids.loc[list(matched_kids), "n_dr5_within_1as"] = (
        pd.Series({k: v for k, v in kids_counts.items()}).reindex(list(matched_kids)).to_numpy()
    )
    per_kids["best_sep_arcsec"] = np.nan
    per_kids["dr5_match_index"] = pd.Series([pd.NA] * len(per_kids), dtype="Int64")

    best_idx = best.set_index("kids_idx")
    per_kids.loc[best_idx.index, "best_sep_arcsec"] = best_idx["sep_arcsec"].to_numpy()
    per_kids.loc[best_idx.index, "dr5_match_index"] = best_idx["dr5_idx"].astype("Int64").to_numpy()

    unique_best = best.loc[unique_mask].copy().sort_values("kids_idx", ignore_index=True)
    unique_kids = kids.loc[unique_best["kids_idx"]].reset_index(drop=True).add_prefix("kids_")
    unique_dr5 = dr5.loc[unique_best["dr5_idx"]].reset_index(drop=True).add_prefix("dr5_")
    unique_matches = pd.concat(
        [
            unique_best.rename(columns={"kids_idx": "kids_index", "dr5_idx": "dr5_index"}),
            unique_kids,
            unique_dr5,
        ],
        axis=1,
    )
    unique_matches["kids_mass_bin_primary"] = mass_bin_label(unique_matches["kids_LOG_MSTAR"]).values
    unique_matches["dr5_mass_bin_primary"] = mass_bin_label(unique_matches["dr5_LOG_MSTAR"]).values
    unique_matches["mass_bin_agree"] = (
        unique_matches["kids_mass_bin_primary"] == unique_matches["dr5_mass_bin_primary"]
    )

    summary = {
        "primary_radius_arcsec": PRIMARY_MATCH_RADIUS_ARCSEC,
        "sensitivity": sensitivity,
        "counts": {
            "kids_total": int(len(kids)),
            "dr5_total": int(len(dr5)),
            "kids_unique_good": int((per_kids["match_status"] == "unique_good").sum()),
            "kids_ambiguous": int((per_kids["match_status"] == "ambiguous").sum()),
            "kids_unmatched": int((per_kids["match_status"] == "unmatched").sum()),
            "dr5_matched_any": int(len(dr5_counts)),
            "dr5_ambiguous": int(sum(v > 1 for v in dr5_counts.values())),
            "dr5_unmatched": int(len(dr5) - len(dr5_counts)),
        },
        "overlap_fraction": {
            "vs_kids_unique_good": float((per_kids["match_status"] == "unique_good").mean()),
            "vs_kids_any_within_1as": float(len(kids_counts) / len(kids)),
            "vs_dr5_any_within_1as": float(len(dr5_counts) / len(dr5)),
            "vs_dr5_unique_good": float(len(unique_matches) / len(dr5)),
        },
        "mass_bin_agreement_fraction": float(unique_matches["mass_bin_agree"].mean()),
    }
    return MatchOutputs(per_kids=per_kids, unique_matches=unique_matches, summary=summary)


def compute_threshold_stats(df: pd.DataFrame, threshold: float, mass_col: str) -> dict[str, Any]:
    kids_rg = df["kids_R_G_KPC"].to_numpy(dtype=float)
    dr5_rg = df["dr5_R_G_KPC"].to_numpy(dtype=float)
    kids_above = kids_rg >= threshold
    dr5_above = dr5_rg >= threshold
    switched = kids_above ^ dr5_above
    below_to_above = (~kids_above) & dr5_above
    above_to_below = kids_above & (~dr5_above)
    dist = np.minimum(np.abs(kids_rg - threshold), np.abs(dr5_rg - threshold))

    overall = {
        "threshold_kpc": threshold,
        "n": int(len(df)),
        "both_below_fraction": float((~kids_above & ~dr5_above).mean()),
        "both_above_fraction": float((kids_above & dr5_above).mean()),
        "below_to_above_fraction": float(below_to_above.mean()),
        "above_to_below_fraction": float(above_to_below.mean()),
        "switch_fraction": float(switched.mean()),
        "switch_count": int(switched.sum()),
        "directional_ratio_below_to_above": float(below_to_above.sum() / max(above_to_below.sum(), 1)),
    }

    by_mass = []
    for _, _, label in MASS_BINS:
        mask = df[mass_col] == label
        if not mask.any():
            continue
        by_mass.append(
            {
                "mass_bin": label,
                "n": int(mask.sum()),
                "both_below_fraction": float((~kids_above[mask] & ~dr5_above[mask]).mean()),
                "both_above_fraction": float((kids_above[mask] & dr5_above[mask]).mean()),
                "below_to_above_fraction": float((below_to_above[mask]).mean()),
                "above_to_below_fraction": float((above_to_below[mask]).mean()),
                "switch_fraction": float((switched[mask]).mean()),
                "switch_count": int(switched[mask].sum()),
            }
        )

    dist_bins = pd.IntervalIndex.from_breaks(DISTANCE_BINS_KPC, closed="left")
    dist_cat = pd.cut(dist, DISTANCE_BINS_KPC, right=False)
    dist_df = (
        pd.DataFrame({"distance_bin": dist_cat, "switch": switched.astype(int)})
        .groupby("distance_bin", observed=False)
        .agg(n=("switch", "size"), switch_fraction=("switch", "mean"))
        .reset_index()
    )
    dist_df["distance_bin"] = [
        f"[{iv.left:.2f}, {iv.right if np.isfinite(iv.right) else 'inf'})" for iv in dist_bins
    ]

    return {
        "overall": overall,
        "by_mass_bin_primary": by_mass,
        "switch_fraction_by_min_distance": dist_df.to_dict(orient="records"),
    }


def summarize_matches(match_outputs: MatchOutputs) -> dict[str, Any]:
    df = match_outputs.unique_matches.copy()
    delta = df["dr5_R_G_KPC"].to_numpy(dtype=float) - df["kids_R_G_KPC"].to_numpy(dtype=float)
    frac = delta / df["kids_R_G_KPC"].to_numpy(dtype=float)
    pearson = stats.pearsonr(df["kids_R_G_KPC"], df["dr5_R_G_KPC"])
    spearman = stats.spearmanr(df["kids_R_G_KPC"], df["dr5_R_G_KPC"])

    kids_rg = df["kids_R_G_KPC"].to_numpy(dtype=float)
    dr5_rg = df["dr5_R_G_KPC"].to_numpy(dtype=float)
    bin_edges = np.quantile(kids_rg, np.linspace(0, 1, 31))
    bin_edges = np.unique(bin_edges)
    binned = pd.DataFrame({"kids_rg": kids_rg, "dr5_rg": dr5_rg})
    binned["kids_bin"] = pd.cut(binned["kids_rg"], bin_edges, include_lowest=True, duplicates="drop")
    running_median = (
        binned.groupby("kids_bin", observed=False)
        .agg(kids_rg_mid=("kids_rg", "median"), dr5_rg_median=("dr5_rg", "median"), n=("kids_rg", "size"))
        .reset_index(drop=True)
    )

    threshold_stats = {str(thr): compute_threshold_stats(df, thr, "kids_mass_bin_primary") for thr in THRESHOLDS_KPC}

    compact_rows = [
        {
            "sample": "overall",
            "n_matched": int(len(df)),
            "median_offset_kpc": float(np.median(delta)),
            "mad_offset_kpc": float(np.median(np.abs(delta - np.median(delta)))),
            "switch_fraction_6p5": threshold_stats["6.5"]["overall"]["switch_fraction"],
            "switch_fraction_7p0": threshold_stats["7.0"]["overall"]["switch_fraction"],
        }
    ]
    for _, _, label in MASS_BINS:
        mask = df["kids_mass_bin_primary"] == label
        if not mask.any():
            continue
        compact_rows.append(
            {
                "sample": label,
                "n_matched": int(mask.sum()),
                "median_offset_kpc": float(np.median(delta[mask])),
                "mad_offset_kpc": float(np.median(np.abs(delta[mask] - np.median(delta[mask])))),
                "switch_fraction_6p5": threshold_stats["6.5"]["by_mass_bin_primary"][
                    [row["mass_bin"] for row in threshold_stats["6.5"]["by_mass_bin_primary"]].index(label)
                ]["switch_fraction"],
                "switch_fraction_7p0": threshold_stats["7.0"]["by_mass_bin_primary"][
                    [row["mass_bin"] for row in threshold_stats["7.0"]["by_mass_bin_primary"]].index(label)
                ]["switch_fraction"],
            }
        )

    return {
        **match_outputs.summary,
        "matched_sample": {
            "n_unique_good": int(len(df)),
            "median_sep_arcsec": float(df["sep_arcsec"].median()),
            "p95_sep_arcsec": float(df["sep_arcsec"].quantile(0.95)),
            "median_size_kids_kpc": float(np.median(kids_rg)),
            "median_size_dr5_kpc": float(np.median(dr5_rg)),
            "mean_offset_kpc": float(np.mean(delta)),
            "median_offset_kpc": float(np.median(delta)),
            "iqr_offset_kpc": float(np.subtract(*np.percentile(delta, [75, 25]))),
            "mad_offset_kpc": float(np.median(np.abs(delta - np.median(delta)))),
            "median_fractional_offset": float(np.median(frac)),
            "median_ratio_dr5_over_kids": float(np.median(dr5_rg / kids_rg)),
            "pearson_r": float(pearson.statistic),
            "pearson_p": float(pearson.pvalue),
            "spearman_rho": float(spearman.statistic),
            "spearman_p": float(spearman.pvalue),
        },
        "threshold_switching": threshold_stats,
        "running_median_scatter": running_median.to_dict(orient="records"),
        "compact_summary_table": compact_rows,
    }


def _save_both_formats(fig: plt.Figure, base_path: Path) -> None:
    fig.savefig(base_path.with_suffix(".pdf"), bbox_inches="tight")
    fig.savefig(base_path.with_suffix(".png"), bbox_inches="tight", dpi=220)
    plt.close(fig)


def make_scatter_figure(df: pd.DataFrame, summary: dict[str, Any], figures_dir: Path) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 5.4), constrained_layout=True)
    x = df["kids_R_G_KPC"].to_numpy(dtype=float)
    y = df["dr5_R_G_KPC"].to_numpy(dtype=float)

    full_max = min(15.0, max(np.percentile(x, 99.8), np.percentile(y, 99.8)) + 0.5)
    for ax, lims, title in [
        (axes[0], (0.5, full_max), "Matched Galaxies"),
        (axes[1], (4.0, 9.0), "Seam Zoom"),
    ]:
        hb = ax.hexbin(x, y, gridsize=80, cmap="viridis", mincnt=1, bins="log", extent=(lims[0], lims[1], lims[0], lims[1]))
        ax.plot(lims, lims, color="white", lw=1.5, ls="--", alpha=0.9, label="1:1")
        for thr, color in zip(THRESHOLDS_KPC, ["#d62728", "#ff7f0e"]):
            ax.axvline(thr, color=color, lw=1.2, alpha=0.8)
            ax.axhline(thr, color=color, lw=1.2, alpha=0.8)
        running = pd.DataFrame(summary["running_median_scatter"])
        ax.plot(running["kids_rg_mid"], running["dr5_rg_median"], color="#f2f2f2", lw=2.0, label="Running median")
        ax.set_xlim(*lims)
        ax.set_ylim(*lims)
        ax.set_xlabel("KiDS $R_G$ [kpc]")
        ax.set_ylabel("DR5 $R_G$ [kpc]")
        ax.set_title(title)

    cbar = fig.colorbar(hb, ax=axes.ravel().tolist(), shrink=0.92)
    cbar.set_label("log10(count)")
    axes[0].text(
        0.04,
        0.96,
        (
            f"N = {summary['matched_sample']['n_unique_good']:,}\n"
            f"median ΔR = {summary['matched_sample']['median_offset_kpc']:.2f} kpc\n"
            f"median DR5/KiDS = {summary['matched_sample']['median_ratio_dr5_over_kids']:.3f}\n"
            f"Spearman ρ = {summary['matched_sample']['spearman_rho']:.3f}"
        ),
        transform=axes[0].transAxes,
        va="top",
        ha="left",
        fontsize=10,
        bbox={"boxstyle": "round", "facecolor": "black", "alpha": 0.55, "edgecolor": "none"},
        color="white",
    )
    _save_both_formats(fig, figures_dir / "fig_kids_dr5_crossmatch_scatter")


def make_distribution_figure(df: pd.DataFrame, figures_dir: Path) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(12.5, 8.0), constrained_layout=True, sharex=False)
    bins = np.linspace(0.5, 12.5, 60)
    panels = [("overall", df)] + [
        (label, df.loc[df["kids_mass_bin_primary"] == label].copy()) for _, _, label in MASS_BINS
    ]

    for ax, (title, sub) in zip(axes.ravel(), panels):
        ax.hist(sub["kids_R_G_KPC"], bins=bins, density=True, histtype="step", lw=2.0, color="#f28e2b", label="KiDS")
        ax.hist(sub["dr5_R_G_KPC"], bins=bins, density=True, histtype="step", lw=2.0, color="#4e79a7", label="DR5")
        for thr, color in zip(THRESHOLDS_KPC, ["#d62728", "#ff7f0e"]):
            ax.axvline(thr, color=color, lw=1.2, alpha=0.75)
        ax.set_title(f"{title} (N={len(sub):,})")
        ax.set_xlabel("$R_G$ [kpc]")
        ax.set_ylabel("Density")
        if title == "overall":
            ax.legend(frameon=False)

    _save_both_formats(fig, figures_dir / "fig_kids_dr5_size_distributions")


def make_threshold_figure(summary: dict[str, Any], figures_dir: Path) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12.8, 5.4), constrained_layout=True)
    categories = ["overall"] + [label for _, _, label in MASS_BINS]
    x = np.arange(len(categories))
    width = 0.34

    for offset, thr, color in [(-width / 2, 6.5, "#d62728"), (width / 2, 7.0, "#ff7f0e")]:
        values = [summary["threshold_switching"][str(thr)]["overall"]["switch_fraction"]]
        by_mass = {row["mass_bin"]: row["switch_fraction"] for row in summary["threshold_switching"][str(thr)]["by_mass_bin_primary"]}
        values.extend(by_mass.get(label, np.nan) for label in categories[1:])
        axes[0].bar(x + offset, values, width=width, color=color, label=f"{thr:.1f} kpc")
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(categories, rotation=15)
    axes[0].set_ylabel("Switch fraction")
    axes[0].set_ylim(0, 0.32)
    axes[0].set_title("Threshold-switch fraction")
    axes[0].legend(frameon=False)

    for thr, color in [(6.5, "#d62728"), (7.0, "#ff7f0e")]:
        dist_rows = summary["threshold_switching"][str(thr)]["switch_fraction_by_min_distance"]
        mids = []
        fracs = []
        for row in dist_rows:
            label = row["distance_bin"]
            left = float(label.split("[")[1].split(",")[0])
            right_txt = label.split(", ")[1].split(")")[0]
            right = 6.0 if right_txt == "inf" else float(right_txt)
            mids.append((left + right) / 2 if np.isfinite(right) else left + 0.5)
            fracs.append(row["switch_fraction"])
        axes[1].plot(mids, fracs, marker="o", lw=2.0, color=color, label=f"{thr:.1f} kpc")
    axes[1].set_xlabel("Min distance to threshold [kpc]")
    axes[1].set_ylabel("Switch fraction")
    axes[1].set_xlim(0, 5.2)
    axes[1].set_ylim(0, 0.55)
    axes[1].set_title("Switching is concentrated near the seam")
    axes[1].legend(frameon=False)
    _save_both_formats(fig, figures_dir / "fig_kids_dr5_threshold_switch")


def write_markdown_manifest(manifest: dict[str, Any], path: Path) -> None:
    text = f"""# KiDS-DR5 Cross-Match Manifest

## Inputs
- KiDS lens catalogue: `{manifest['paths']['kids_catalogue']}`
- DR5 lens catalogue: `{manifest['paths']['dr5_catalogue']}`
- Output directory: `{manifest['paths']['output_dir']}`
- Figures directory: `{manifest['paths']['figures_dir']}`

## Columns Used
- KiDS: `LENS_ID`, `RA`, `DEC`, `Z_LENS`, `LOG_MSTAR`, `R_G_KPC`
- DR5: `LENS_ID`, `RA`, `DEC`, `Z_LENS`, `LOG_MSTAR`, `LOG_MSTAR_BEST`, `A_WORLD`, `B_WORLD`

## Size Definitions
- KiDS size: `R_G_KPC` carried directly from the exported lens catalogue.
- DR5 size: `{manifest['columns']['dr5']['size_formula']}` using `Planck15`.

## Matching
- Primary radius: `{manifest['matching']['primary_radius_arcsec']}` arcsec
- Sensitivity radii: `{', '.join(str(v) for v in manifest['matching']['sensitivity_radii_arcsec'])}` arcsec
- Unique-good match: exactly one counterpart within radius on both sides.

## Stratification
- Primary mass-bin reference: `{manifest['mass_binning_reference']['primary_reference']}`
- Mass bins: `{manifest['mass_binning_reference']['bins_log10_msun']}`

## Environment
- Python: `{manifest['software']['python']}`
- Platform: `{manifest['software']['platform']}`
- numpy/pandas/astropy/scipy/matplotlib/pyarrow:
  `{manifest['software']['numpy']}`, `{manifest['software']['pandas']}`, `{manifest['software']['astropy']}`, `{manifest['software']['scipy']}`, `{manifest['software']['matplotlib']}`, `{manifest['software']['pyarrow']}`

## Seeds
- No random seeds are used in the cross-match or descriptive statistics.
"""
    path.write_text(text, encoding="utf-8")


def write_summary_markdown(summary: dict[str, Any], path: Path) -> None:
    compact = pd.DataFrame(summary["compact_summary_table"])
    compact_rows = [
        "| Sample | N matched | Median offset (kpc) | MAD offset (kpc) | Switch @ 6.5 kpc | Switch @ 7.0 kpc |",
        "| --- | ---: | ---: | ---: | ---: | ---: |",
    ]
    for row in compact.to_dict(orient="records"):
        compact_rows.append(
            f"| {row['sample']} | {row['n_matched']:,} | {row['median_offset_kpc']:.3f} | "
            f"{row['mad_offset_kpc']:.3f} | {row['switch_fraction_6p5']:.3%} | {row['switch_fraction_7p0']:.3%} |"
        )
    sensitivity_rows = []
    for key, row in summary["sensitivity"].items():
        sensitivity_rows.append(
            f"| {row['radius_arcsec']:.1f} | {row['kids_with_any_match']:,} | {row['unique_good_matches']:,} | {row['kids_with_multiple_candidates']:,} | {row['dr5_with_multiple_candidates']:,} |"
        )

    threshold_blocks = []
    for thr in THRESHOLDS_KPC:
        block = summary["threshold_switching"][str(thr)]
        overall = block["overall"]
        rows = "\n".join(
            f"| {row['mass_bin']} | {row['n']:,} | {row['below_to_above_fraction']:.3%} | {row['above_to_below_fraction']:.3%} | {row['switch_fraction']:.3%} |"
            for row in block["by_mass_bin_primary"]
        )
        threshold_blocks.append(
            f"""### Threshold {thr:.1f} kpc

- Overall matched sample: `{overall['n']:,}`
- Both below: `{overall['both_below_fraction']:.3%}`
- Both above: `{overall['both_above_fraction']:.3%}`
- KiDS below → DR5 above: `{overall['below_to_above_fraction']:.3%}`
- KiDS above → DR5 below: `{overall['above_to_below_fraction']:.3%}`
- Total switch fraction: `{overall['switch_fraction']:.3%}`

| KiDS mass bin | N matched | Below→Above | Above→Below | Total switch |
| --- | ---: | ---: | ---: | ---: |
{rows}
"""
        )

    text = f"""# KiDS-DR5 Cross-Match Summary

## Overlap
- KiDS total: `{summary['counts']['kids_total']:,}`
- DR5 total: `{summary['counts']['dr5_total']:,}`
- Unique good matches: `{summary['counts']['kids_unique_good']:,}`
- KiDS ambiguous: `{summary['counts']['kids_ambiguous']:,}`
- KiDS unmatched: `{summary['counts']['kids_unmatched']:,}`
- Unique-good overlap relative to KiDS: `{summary['overlap_fraction']['vs_kids_unique_good']:.3%}`
- Unique-good overlap relative to DR5: `{summary['overlap_fraction']['vs_dr5_unique_good']:.3%}`

## Radius Sensitivity
| Radius (arcsec) | KiDS with any match | Unique good matches | KiDS with >1 DR5 candidate | DR5 with >1 KiDS candidate |
| ---: | ---: | ---: | ---: | ---: |
{chr(10).join(sensitivity_rows)}

## Size Comparison
- Median KiDS size: `{summary['matched_sample']['median_size_kids_kpc']:.3f}` kpc
- Median DR5 size: `{summary['matched_sample']['median_size_dr5_kpc']:.3f}` kpc
- Median offset (DR5 - KiDS): `{summary['matched_sample']['median_offset_kpc']:.3f}` kpc
- MAD offset: `{summary['matched_sample']['mad_offset_kpc']:.3f}` kpc
- Median fractional offset: `{summary['matched_sample']['median_fractional_offset']:.3%}`
- Median ratio DR5/KiDS: `{summary['matched_sample']['median_ratio_dr5_over_kids']:.3f}`
- Pearson r: `{summary['matched_sample']['pearson_r']:.3f}`
- Spearman rho: `{summary['matched_sample']['spearman_rho']:.3f}`
- Mass-bin agreement fraction: `{summary['mass_bin_agreement_fraction']:.3%}`

## Compact Summary Table
{chr(10).join(compact_rows)}

{chr(10).join(threshold_blocks)}
"""
    path.write_text(text, encoding="utf-8")


def parse_args() -> argparse.Namespace:
    base_dir = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description="KiDS-DR5 cross-match analysis")
    parser.add_argument("--kids-cat", default=str(base_dir / "data" / "lens_catalogue_kids.fits"))
    parser.add_argument("--dr5-cat", default=str(base_dir / "data" / "lens_catalogue_dr5.fits"))
    parser.add_argument("--output-dir", default=str(base_dir / "results"))
    parser.add_argument("--figures-dir", default=str(base_dir / "manuscript" / "figures"))
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    kids_path = Path(args.kids_cat)
    dr5_path = Path(args.dr5_cat)
    output_dir = Path(args.output_dir)
    figures_dir = Path(args.figures_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    figures_dir.mkdir(parents=True, exist_ok=True)

    kids, dr5 = load_lens_catalogues(kids_path, dr5_path)
    manifest = build_manifest(kids_path, dr5_path, output_dir, figures_dir)
    matches = perform_crossmatch(kids, dr5)
    summary = summarize_matches(matches)

    make_scatter_figure(matches.unique_matches, summary, figures_dir)
    make_distribution_figure(matches.unique_matches, figures_dir)
    make_threshold_figure(summary, figures_dir)

    matches.per_kids.to_parquet(output_dir / "kids_dr5_crossmatch.parquet", index=False)
    matches.unique_matches.to_parquet(output_dir / "kids_dr5_crossmatch_unique_matches.parquet", index=False)
    pd.DataFrame(summary["compact_summary_table"]).to_csv(output_dir / "kids_dr5_crossmatch_compact_table.csv", index=False)
    for thr in THRESHOLDS_KPC:
        pd.DataFrame(summary["threshold_switching"][str(thr)]["by_mass_bin_primary"]).to_csv(
            output_dir / f"kids_dr5_threshold_switch_by_mass_{str(thr).replace('.', 'p')}.csv",
            index=False,
        )
        pd.DataFrame(summary["threshold_switching"][str(thr)]["switch_fraction_by_min_distance"]).to_csv(
            output_dir / f"kids_dr5_threshold_switch_by_distance_{str(thr).replace('.', 'p')}.csv",
            index=False,
        )

    manifest_path_json = output_dir / "kids_dr5_crossmatch_manifest.json"
    summary_path_json = output_dir / "kids_dr5_crossmatch_summary.json"
    manifest_path_json.write_text(json.dumps(as_native(manifest), indent=2), encoding="utf-8")
    summary_path_json.write_text(json.dumps(as_native(summary), indent=2), encoding="utf-8")
    write_markdown_manifest(manifest, output_dir / "kids_dr5_crossmatch_manifest.md")
    write_summary_markdown(summary, output_dir / "kids_dr5_crossmatch_summary.md")

    print(f"Wrote cross-match catalogue: {output_dir / 'kids_dr5_crossmatch.parquet'}")
    print(f"Wrote summary: {summary_path_json}")
    print(f"Figure A: {figures_dir / 'fig_kids_dr5_crossmatch_scatter.pdf'}")
    print(f"Figure B: {figures_dir / 'fig_kids_dr5_size_distributions.pdf'}")
    print(f"Figure C: {figures_dir / 'fig_kids_dr5_threshold_switch.pdf'}")


if __name__ == "__main__":
    main()
