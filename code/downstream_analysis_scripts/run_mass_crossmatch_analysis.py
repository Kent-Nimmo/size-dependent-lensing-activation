#!/usr/bin/env python3
"""
Descriptive stellar-mass cross-match extension for the existing KiDS-DR5
matched lens catalogue.

This script is downstream-only. It reuses the frozen one-to-one matched
catalogue already present in the workspace and writes compact tables, figures,
and checkpoint metrics for the mass-vs-size switching question.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats


MASS_BINS = [
    (10.2, 10.5, "10.2-10.5"),
    (10.5, 10.8, "10.5-10.8"),
    (10.8, 11.1, "10.8-11.1"),
]
SIZE_THRESHOLDS = [6.5, 5.5]
JOINT_CATEGORIES = ["neither", "size_only", "mass_only", "both"]


def as_native(value: Any) -> Any:
    if isinstance(value, dict):
        return {str(k): as_native(v) for k, v in value.items()}
    if isinstance(value, list):
        return [as_native(v) for v in value]
    if isinstance(value, tuple):
        return [as_native(v) for v in value]
    if isinstance(value, (np.floating, float)):
        if pd.isna(value):
            return None
        return float(value)
    if isinstance(value, (np.integer, int)):
        return int(value)
    if isinstance(value, (np.bool_, bool)):
        return bool(value)
    return value


def assign_mass_bin(values: pd.Series) -> pd.Series:
    out = np.full(len(values), "out_of_range", dtype=object)
    arr = values.to_numpy(dtype=float)
    for lo, hi, label in MASS_BINS:
        mask = (arr >= lo) & (arr < hi)
        out[mask] = label
    return pd.Series(out, index=values.index, dtype="object")


def median_abs_deviation(values: pd.Series) -> float:
    arr = values.to_numpy(dtype=float)
    med = np.median(arr)
    return float(np.median(np.abs(arr - med)))


def interquartile_range(values: pd.Series) -> float:
    arr = values.to_numpy(dtype=float)
    q75, q25 = np.percentile(arr, [75, 25])
    return float(q75 - q25)


def format_value(value: Any) -> str:
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return ""
    if isinstance(value, (np.bool_, bool)):
        return str(bool(value))
    if isinstance(value, (np.integer, int)):
        return f"{int(value):,}"
    if isinstance(value, (np.floating, float)):
        return f"{float(value):.6f}"
    return str(value)


def dataframe_to_markdown(df: pd.DataFrame) -> str:
    cols = list(df.columns)
    lines = [
        "| " + " | ".join(cols) + " |",
        "| " + " | ".join(["---"] * len(cols)) + " |",
    ]
    for _, row in df.iterrows():
        cells = [format_value(row[col]) for col in cols]
        lines.append("| " + " | ".join(cells) + " |")
    return "\n".join(lines)


def build_matched_table(df: pd.DataFrame) -> pd.DataFrame:
    kids_mass_bin = assign_mass_bin(df["kids_LOG_MSTAR"])
    dr5_mass_bin = assign_mass_bin(df["dr5_LOG_MSTAR_BEST"])
    size_delta = df["dr5_R_G_KPC"] - df["kids_R_G_KPC"]
    mass_delta = df["dr5_LOG_MSTAR_BEST"] - df["kids_LOG_MSTAR"]

    out = pd.DataFrame(
        {
            "match_id": df["kids_LENS_ID"].astype(str) + "__" + df["dr5_LENS_ID"].astype(str),
            "kids_LENS_ID": df["kids_LENS_ID"].astype(str),
            "dr5_LENS_ID": df["dr5_LENS_ID"].astype(str),
            "sep_arcsec": df["sep_arcsec"].astype(float),
            "kids_z_lens": df["kids_Z_LENS"].astype(float),
            "dr5_z_lens": df["dr5_Z_LENS"].astype(float),
            "kids_size_kpc": df["kids_R_G_KPC"].astype(float),
            "dr5_size_kpc": df["dr5_R_G_KPC"].astype(float),
            "size_delta_kpc_dr5_minus_kids": size_delta.astype(float),
            "kids_mass_log10": df["kids_LOG_MSTAR"].astype(float),
            "dr5_mass_log10": df["dr5_LOG_MSTAR_BEST"].astype(float),
            "mass_delta_dex_dr5_minus_kids": mass_delta.astype(float),
            "kids_mass_bin": kids_mass_bin.astype(str),
            "dr5_mass_bin": dr5_mass_bin.astype(str),
        }
    )
    out["mass_bin_switch"] = out["kids_mass_bin"] != out["dr5_mass_bin"]
    for threshold in SIZE_THRESHOLDS:
        suffix = str(threshold).replace(".", "p")
        out[f"size_switch_{suffix}"] = (
            (out["kids_size_kpc"] >= threshold) ^ (out["dr5_size_kpc"] >= threshold)
        )
    return out


def build_mass_calibration_summary(matched: pd.DataFrame) -> pd.DataFrame:
    delta = matched["mass_delta_dex_dr5_minus_kids"]
    pearson = stats.pearsonr(matched["kids_mass_log10"], matched["dr5_mass_log10"])
    spearman = stats.spearmanr(matched["kids_mass_log10"], matched["dr5_mass_log10"])

    return pd.DataFrame(
        [
            {
                "n_matched": int(len(matched)),
                "mean_mass_delta_dex": float(delta.mean()),
                "median_mass_delta_dex": float(delta.median()),
                "std_mass_delta_dex": float(delta.std(ddof=1)),
                "mad_mass_delta_dex": median_abs_deviation(delta),
                "iqr_mass_delta_dex": interquartile_range(delta),
                "pearson_r": float(pearson.statistic),
                "pearson_p": float(pearson.pvalue),
                "spearman_rho": float(spearman.statistic),
                "spearman_p": float(spearman.pvalue),
                "mass_bin_switch_count": int(matched["mass_bin_switch"].sum()),
                "mass_bin_switch_fraction": float(matched["mass_bin_switch"].mean()),
                "dr5_out_of_range_count": int((matched["dr5_mass_bin"] == "out_of_range").sum()),
                "dr5_out_of_range_fraction": float((matched["dr5_mass_bin"] == "out_of_range").mean()),
            }
        ]
    )


def build_mass_bin_switch_summary(matched: pd.DataFrame) -> pd.DataFrame:
    rows: list[dict[str, Any]] = []
    total_n = len(matched)
    kids_order = [label for _, _, label in MASS_BINS]
    dr5_order = [label for _, _, label in MASS_BINS] + ["out_of_range"]
    for kids_bin in kids_order:
        sub = matched.loc[matched["kids_mass_bin"] == kids_bin]
        denom = len(sub)
        for dr5_bin in dr5_order:
            count = int((sub["dr5_mass_bin"] == dr5_bin).sum())
            if count == 0:
                continue
            rows.append(
                {
                    "kids_mass_bin": kids_bin,
                    "dr5_mass_bin": dr5_bin,
                    "n": count,
                    "fraction_of_all": count / total_n,
                    "fraction_within_kids_bin": count / denom,
                    "switch_flag": kids_bin != dr5_bin,
                }
            )
    return pd.DataFrame(rows)


def build_joint_switch_summary(matched: pd.DataFrame) -> pd.DataFrame:
    rows: list[dict[str, Any]] = []
    mass_switch = matched["mass_bin_switch"].to_numpy(dtype=bool)
    for threshold in SIZE_THRESHOLDS:
        size_switch = matched[f"size_switch_{str(threshold).replace('.', 'p')}"].to_numpy(dtype=bool)
        masks = {
            "neither": (~size_switch) & (~mass_switch),
            "size_only": size_switch & (~mass_switch),
            "mass_only": (~size_switch) & mass_switch,
            "both": size_switch & mass_switch,
        }
        size_switch_count = int(size_switch.sum())
        mass_switch_count = int(mass_switch.sum())
        for category in JOINT_CATEGORIES:
            count = int(masks[category].sum())
            rows.append(
                {
                    "threshold_kpc": float(threshold),
                    "joint_category": category,
                    "n": count,
                    "fraction": count / len(matched),
                    "fraction_among_size_switchers": (
                        count / size_switch_count if category in {"size_only", "both"} and size_switch_count else np.nan
                    ),
                    "fraction_among_mass_switchers": (
                        count / mass_switch_count if category in {"mass_only", "both"} and mass_switch_count else np.nan
                    ),
                }
            )
    return pd.DataFrame(rows)


def build_mass_switch_by_bin(matched: pd.DataFrame) -> pd.DataFrame:
    rows: list[dict[str, Any]] = []
    for reference_col, reference_name in [
        ("kids_mass_bin", "kids"),
        ("dr5_mass_bin", "dr5"),
    ]:
        labels = [label for _, _, label in MASS_BINS]
        if reference_name == "dr5":
            labels = labels + ["out_of_range"]
        for label in labels:
            sub = matched.loc[matched[reference_col] == label]
            if sub.empty:
                continue
            row: dict[str, Any] = {
                "reference_catalog": reference_name,
                "mass_bin": label,
                "n": int(len(sub)),
                "mass_bin_switch_fraction": float(sub["mass_bin_switch"].mean()),
            }
            for threshold in SIZE_THRESHOLDS:
                suffix = str(threshold).replace(".", "p")
                size_switch = sub[f"size_switch_{suffix}"].to_numpy(dtype=bool)
                mass_switch = sub["mass_bin_switch"].to_numpy(dtype=bool)
                row[f"size_switch_fraction_{suffix}"] = float(size_switch.mean())
                row[f"both_fraction_{suffix}"] = float((size_switch & mass_switch).mean())
                row[f"size_only_fraction_{suffix}"] = float((size_switch & (~mass_switch)).mean())
                row[f"mass_only_fraction_{suffix}"] = float(((~size_switch) & mass_switch).mean())
            rows.append(row)
    return pd.DataFrame(rows)


def build_checkpoint_metrics(
    matched: pd.DataFrame,
    mass_cal: pd.DataFrame,
    joint: pd.DataFrame,
    input_path: Path,
) -> dict[str, Any]:
    def summarize_mass_column(dr5_mass_col: str) -> dict[str, Any]:
        dr5_bin = assign_mass_bin(matched[dr5_mass_col])
        mass_switch = matched["kids_mass_bin"] != dr5_bin
        size_switch_6p5 = matched["size_switch_6p5"].to_numpy(dtype=bool)
        size_switch_5p5 = matched["size_switch_5p5"].to_numpy(dtype=bool)
        mass_switch_np = mass_switch.to_numpy(dtype=bool)
        summary: dict[str, Any] = {
            "dr5_mass_column": dr5_mass_col,
            "mean_mass_delta_dex": float((matched[dr5_mass_col] - matched["kids_mass_log10"]).mean()),
            "median_mass_delta_dex": float((matched[dr5_mass_col] - matched["kids_mass_log10"]).median()),
            "mass_bin_switch_fraction": float(mass_switch.mean()),
            "dr5_out_of_range_fraction": float((dr5_bin == "out_of_range").mean()),
            "joint_both_fraction_6p5": float((size_switch_6p5 & mass_switch_np).mean()),
            "joint_size_only_fraction_6p5": float((size_switch_6p5 & (~mass_switch_np)).mean()),
            "joint_mass_only_fraction_6p5": float(((~size_switch_6p5) & mass_switch_np).mean()),
            "joint_both_fraction_5p5": float((size_switch_5p5 & mass_switch_np).mean()),
            "joint_size_only_fraction_5p5": float((size_switch_5p5 & (~mass_switch_np)).mean()),
            "joint_mass_only_fraction_5p5": float(((~size_switch_5p5) & mass_switch_np).mean()),
        }
        return summary

    joint_6p5 = joint.loc[joint["threshold_kpc"] == 6.5].copy()
    joint_5p5 = joint.loc[joint["threshold_kpc"] == 5.5].copy()
    mass_row = mass_cal.iloc[0]
    size_delta = matched["size_delta_kpc_dr5_minus_kids"]
    return {
        "input_file": str(input_path),
        "row_count": int(len(matched)),
        "mass_columns_used": {
            "kids": "kids_LOG_MSTAR",
            "dr5": "dr5_LOG_MSTAR_BEST",
        },
        "size_columns_used": {
            "kids": "kids_R_G_KPC",
            "dr5": "dr5_R_G_KPC",
        },
        "mass_bins": [[lo, hi, label] for lo, hi, label in MASS_BINS],
        "size_thresholds_kpc": SIZE_THRESHOLDS,
        "mass_calibration": mass_row.to_dict(),
        "size_calibration": {
            "mean_size_delta_kpc": float(size_delta.mean()),
            "median_size_delta_kpc": float(size_delta.median()),
            "std_size_delta_kpc": float(size_delta.std(ddof=1)),
            "mad_size_delta_kpc": median_abs_deviation(size_delta),
            "iqr_size_delta_kpc": interquartile_range(size_delta),
            "size_switch_fraction_6p5": float(matched["size_switch_6p5"].mean()),
            "size_switch_fraction_5p5": float(matched["size_switch_5p5"].mean()),
        },
        "joint_summary_6p5": joint_6p5[["joint_category", "n", "fraction"]].to_dict(orient="records"),
        "joint_summary_5p5": joint_5p5[["joint_category", "n", "fraction"]].to_dict(orient="records"),
        "column_choice_sanity_check": {
            "paper_side_dr5_mass": summarize_mass_column("dr5_mass_log10"),
            "legacy_crossmatch_dr5_mass": summarize_mass_column("dr5_mass_log10_legacy"),
        },
    }


def write_markdown_files(
    matched: pd.DataFrame,
    mass_cal: pd.DataFrame,
    mass_switch: pd.DataFrame,
    joint: pd.DataFrame,
    by_bin: pd.DataFrame,
    output_dir: Path,
) -> None:
    tables_dir = output_dir / "tables"
    size_delta = matched["size_delta_kpc_dr5_minus_kids"]

    matched_preview = matched.head(12).copy()
    tables_dir.joinpath("matched_mass_size_summary.md").write_text(
        "\n".join(
            [
                "# Matched Mass-Size Summary",
                "",
                f"- Rows in CSV: `{len(matched):,}`",
                "- DR5 mass field used for bin switching: `dr5_LOG_MSTAR_BEST`",
                "- DR5 legacy mass field retained in the CSV for provenance: `dr5_LOG_MSTAR`",
                "- Size-switch flags are reported at `6.5 kpc` and `5.5 kpc`.",
                "",
                "## Size calibration snapshot",
                f"- Mean size offset (DR5 - KiDS): `{size_delta.mean():.3f}` kpc",
                f"- Median size offset (DR5 - KiDS): `{size_delta.median():.3f}` kpc",
                f"- Size MAD: `{median_abs_deviation(size_delta):.3f}` kpc",
                f"- Size IQR: `{interquartile_range(size_delta):.3f}` kpc",
                f"- Total size-switch fraction at `6.5 kpc`: `{matched['size_switch_6p5'].mean():.3%}`",
                f"- Total size-switch fraction at `5.5 kpc`: `{matched['size_switch_5p5'].mean():.3%}`",
                "",
                "## Preview",
                dataframe_to_markdown(matched_preview),
                "",
                "## Columns",
                "- `match_id`: concatenated KiDS and DR5 lens identifiers.",
                "- `size_delta_kpc_dr5_minus_kids`: DR5 physical size minus KiDS physical size.",
                "- `mass_delta_dex_dr5_minus_kids`: DR5 stellar mass minus KiDS stellar mass.",
                "- `mass_bin_switch`: `True` when the KiDS and DR5 paper-bin assignments differ.",
                "- `size_switch_6p5` and `size_switch_5p5`: `True` when the matched object changes threshold side.",
            ]
        ),
        encoding="utf-8",
    )

    mass_cal_md = mass_cal.copy()
    for col in mass_cal_md.columns:
        if col.endswith("_fraction"):
            mass_cal_md[col] = mass_cal_md[col].map(lambda x: f"{x:.3%}")
        elif col.endswith("_p"):
            mass_cal_md[col] = mass_cal_md[col].map(lambda x: f"{x:.3e}")
        elif col.startswith("pearson") or col.startswith("spearman"):
            mass_cal_md[col] = mass_cal_md[col].map(lambda x: f"{x:.6f}")
        elif col.endswith("_count") or col == "n_matched":
            mass_cal_md[col] = mass_cal_md[col].map(lambda x: f"{int(x):,}")
        else:
            mass_cal_md[col] = mass_cal_md[col].map(lambda x: f"{x:.6f}")
    tables_dir.joinpath("mass_calibration_summary.md").write_text(
        "\n".join(
            [
                "# Mass Calibration Summary",
                "",
                "- KiDS mass column: `kids_LOG_MSTAR`",
                "- DR5 mass column: `dr5_LOG_MSTAR_BEST`",
                "- Offsets are `DR5 - KiDS` in dex.",
                "",
                dataframe_to_markdown(mass_cal_md),
            ]
        ),
        encoding="utf-8",
    )

    mass_switch_md = mass_switch.copy()
    mass_switch_md["fraction_of_all"] = mass_switch_md["fraction_of_all"].map(lambda x: f"{x:.3%}")
    mass_switch_md["fraction_within_kids_bin"] = mass_switch_md["fraction_within_kids_bin"].map(lambda x: f"{x:.3%}")
    mass_switch_md["switch_flag"] = mass_switch_md["switch_flag"].map(str)
    tables_dir.joinpath("mass_bin_switch_summary.md").write_text(
        "\n".join(
            [
                "# Mass-Bin Switch Summary",
                "",
                "- Rows are grouped by KiDS mass bin and show where the same matched objects land under DR5 `LOG_MSTAR_BEST`.",
                "- `out_of_range` means the DR5 value falls outside the paper bin interval `[10.2, 11.1)`.",
                "",
                dataframe_to_markdown(mass_switch_md),
            ]
        ),
        encoding="utf-8",
    )

    joint_md = joint.copy()
    joint_md["fraction"] = joint_md["fraction"].map(lambda x: f"{x:.3%}")
    joint_md["fraction_among_size_switchers"] = joint_md["fraction_among_size_switchers"].map(
        lambda x: "" if pd.isna(x) else f"{x:.3%}"
    )
    joint_md["fraction_among_mass_switchers"] = joint_md["fraction_among_mass_switchers"].map(
        lambda x: "" if pd.isna(x) else f"{x:.3%}"
    )
    tables_dir.joinpath("size_mass_joint_switch_summary.md").write_text(
        "\n".join(
            [
                "# Size-Mass Joint Switch Summary",
                "",
                "- `neither`: no size-threshold switch and no mass-bin switch.",
                "- `size_only`: size-threshold switch only.",
                "- `mass_only`: mass-bin switch only.",
                "- `both`: both size-threshold and mass-bin switching.",
                "",
                dataframe_to_markdown(joint_md),
            ]
        ),
        encoding="utf-8",
    )

    by_bin_md = by_bin.copy()
    for col in by_bin_md.columns:
        if col.endswith("_fraction") or "_fraction_" in col:
            by_bin_md[col] = by_bin_md[col].map(lambda x: f"{x:.3%}")
        elif col == "n":
            by_bin_md[col] = by_bin_md[col].map(lambda x: f"{int(x):,}")
    tables_dir.joinpath("mass_switch_by_bin.md").write_text(
        "\n".join(
            [
                "# Mass Switch by Bin",
                "",
                "- `reference_catalog=kids` groups by the original KiDS bin.",
                "- `reference_catalog=dr5` groups by the DR5 `LOG_MSTAR_BEST` bin, including `out_of_range` when present.",
                "",
                dataframe_to_markdown(by_bin_md),
            ]
        ),
        encoding="utf-8",
    )


def make_mass_scatter_figure(matched: pd.DataFrame, output_path: Path) -> None:
    x = matched["kids_mass_log10"].to_numpy(dtype=float)
    y = matched["dr5_mass_log10"].to_numpy(dtype=float)
    fig, ax = plt.subplots(figsize=(7.0, 6.2), constrained_layout=True)
    low = min(np.percentile(x, 0.1), np.percentile(y, 0.1)) - 0.02
    high = max(np.percentile(x, 99.9), np.percentile(y, 99.9)) + 0.02
    hb = ax.hexbin(x, y, gridsize=80, mincnt=1, bins="log", cmap="viridis")
    ax.plot([low, high], [low, high], color="white", linestyle="--", linewidth=1.3)
    ax.set_xlim(low, high)
    ax.set_ylim(low, high)
    ax.set_xlabel("KiDS log10 stellar mass")
    ax.set_ylabel("DR5 log10 stellar mass")
    ax.set_title("KiDS vs DR5 stellar mass")
    delta = matched["mass_delta_dex_dr5_minus_kids"]
    ax.text(
        0.03,
        0.97,
        "\n".join(
            [
                f"N = {len(matched):,}",
                f"median delta = {delta.median():.3f} dex",
                f"switch fraction = {matched['mass_bin_switch'].mean():.1%}",
            ]
        ),
        transform=ax.transAxes,
        ha="left",
        va="top",
        color="white",
        bbox={"boxstyle": "round", "facecolor": "black", "alpha": 0.55, "edgecolor": "none"},
    )
    cbar = fig.colorbar(hb, ax=ax)
    cbar.set_label("log10(count)")
    fig.savefig(output_path, dpi=220, bbox_inches="tight")
    plt.close(fig)


def make_mass_delta_hist_figure(matched: pd.DataFrame, output_path: Path) -> None:
    delta = matched["mass_delta_dex_dr5_minus_kids"].to_numpy(dtype=float)
    fig, ax = plt.subplots(figsize=(7.0, 4.8), constrained_layout=True)
    ax.hist(delta, bins=70, color="#4c78a8", alpha=0.85)
    ax.axvline(0.0, color="black", linestyle="--", linewidth=1.2)
    ax.axvline(np.median(delta), color="#e45756", linestyle="-", linewidth=1.5)
    ax.set_xlabel("DR5 - KiDS stellar mass [dex]")
    ax.set_ylabel("Count")
    ax.set_title("Distribution of stellar-mass offsets")
    ax.text(
        0.98,
        0.97,
        "\n".join(
            [
                f"mean = {delta.mean():.3f} dex",
                f"median = {np.median(delta):.3f} dex",
                f"MAD = {median_abs_deviation(pd.Series(delta)):.3f} dex",
            ]
        ),
        transform=ax.transAxes,
        ha="right",
        va="top",
        bbox={"boxstyle": "round", "facecolor": "white", "alpha": 0.9, "edgecolor": "#cccccc"},
    )
    fig.savefig(output_path, dpi=220, bbox_inches="tight")
    plt.close(fig)


def make_joint_switch_figure(joint: pd.DataFrame, output_path: Path) -> None:
    fig, ax = plt.subplots(figsize=(8.2, 5.4), constrained_layout=True)
    categories = JOINT_CATEGORIES
    x = np.arange(len(categories))
    width = 0.34
    colors = {6.5: "#e15759", 5.5: "#76b7b2"}
    labels = {
        "neither": "Neither",
        "size_only": "Size only",
        "mass_only": "Mass only",
        "both": "Both",
    }
    for offset, threshold in [(-width / 2, 6.5), (width / 2, 5.5)]:
        subset = joint.loc[joint["threshold_kpc"] == threshold]
        values = [
            float(subset.loc[subset["joint_category"] == category, "fraction"].iloc[0]) for category in categories
        ]
        ax.bar(x + offset, values, width=width, color=colors[threshold], label=f"{threshold:.1f} kpc")
    ax.set_xticks(x)
    ax.set_xticklabels([labels[cat] for cat in categories])
    ax.set_ylabel("Fraction of matched sample")
    ax.set_ylim(0.0, 0.5)
    ax.set_title("Joint size-threshold and mass-bin switching")
    ax.legend(frameon=False)
    fig.savefig(output_path, dpi=220, bbox_inches="tight")
    plt.close(fig)


def write_narratives(
    matched: pd.DataFrame,
    mass_cal: pd.DataFrame,
    joint: pd.DataFrame,
    output_dir: Path,
) -> None:
    def joint_row(threshold: float, category: str) -> pd.Series:
        return joint.loc[
            (joint["threshold_kpc"] == threshold) & (joint["joint_category"] == category)
        ].iloc[0]

    mass_row = mass_cal.iloc[0]
    joint_both_6p5 = joint_row(6.5, "both")
    joint_size_only_6p5 = joint_row(6.5, "size_only")
    joint_mass_only_6p5 = joint_row(6.5, "mass_only")
    joint_neither_6p5 = joint_row(6.5, "neither")
    joint_both_5p5 = joint_row(5.5, "both")
    joint_size_only_5p5 = joint_row(5.5, "size_only")
    joint_mass_only_5p5 = joint_row(5.5, "mass_only")
    size_delta = matched["size_delta_kpc_dr5_minus_kids"]

    summary_text = f"""# Mass Cross-Match Summary

## Inputs
- Frozen matched catalogue: `results/kids_dr5_crossmatch_unique_matches.parquet`
- KiDS size field: `kids_R_G_KPC`
- DR5 size field: `dr5_R_G_KPC`
- KiDS mass field: `kids_LOG_MSTAR`
- DR5 mass field: `dr5_LOG_MSTAR_BEST`

## Headline numbers
- Matched objects analyzed: `{len(matched):,}`
- Mean stellar-mass offset (DR5 - KiDS): `{mass_row['mean_mass_delta_dex']:.3f}` dex
- Median stellar-mass offset (DR5 - KiDS): `{mass_row['median_mass_delta_dex']:.3f}` dex
- Pearson mass correlation: `{mass_row['pearson_r']:.3f}`
- Spearman mass correlation: `{mass_row['spearman_rho']:.3f}`
- Mass-bin switch fraction: `{mass_row['mass_bin_switch_fraction']:.3%}`
- DR5 out-of-range fraction under the paper bins: `{mass_row['dr5_out_of_range_fraction']:.3%}`
- Mean size offset (DR5 - KiDS): `{size_delta.mean():.3f}` kpc
- Median size offset (DR5 - KiDS): `{size_delta.median():.3f}` kpc
- Total size-switch fraction at `6.5 kpc`: `{matched['size_switch_6p5'].mean():.3%}`
- Total size-switch fraction at `5.5 kpc`: `{matched['size_switch_5p5'].mean():.3%}`

## Size-versus-mass switching
At the primary `6.5 kpc` threshold:
- neither switch: `{joint_neither_6p5['fraction']:.3%}` (`{int(joint_neither_6p5['n']):,}`)
- size only: `{joint_size_only_6p5['fraction']:.3%}` (`{int(joint_size_only_6p5['n']):,}`)
- mass only: `{joint_mass_only_6p5['fraction']:.3%}` (`{int(joint_mass_only_6p5['n']):,}`)
- both: `{joint_both_6p5['fraction']:.3%}` (`{int(joint_both_6p5['n']):,}`)

At the sensitivity `5.5 kpc` threshold:
- size only: `{joint_size_only_5p5['fraction']:.3%}` (`{int(joint_size_only_5p5['n']):,}`)
- mass only: `{joint_mass_only_5p5['fraction']:.3%}` (`{int(joint_mass_only_5p5['n']):,}`)
- both: `{joint_both_5p5['fraction']:.3%}` (`{int(joint_both_5p5['n']):,}`)

## Interpretation
The matched-catalogue story is mixed rather than purely size-only. Size switching across the `6.5 kpc` seam is still present and directly relevant, but stellar-mass-bin reassignment is more common overall and about half of the `6.5 kpc` size switchers also change mass bin under the paper-side DR5 mass field. The cautious read is therefore that both size and mass-bin switching contribute materially, with size remaining the seam-specific mechanism and mass-bin reassignment too large to call negligible.
"""
    output_dir.joinpath("mass_crossmatch_summary.md").write_text(summary_text, encoding="utf-8")

    note_text = (
        "Using the existing unique KiDS-DR5 matched catalogue and the paper-side DR5 mass field "
        "`dr5_LOG_MSTAR_BEST`, the catalogue-difference explanation looks mixed rather than size-only: "
        f"at the primary 6.5 kpc seam, {joint_size_only_6p5['fraction']:.3%} of matched objects are size-switch only, "
        f"{joint_mass_only_6p5['fraction']:.3%} are mass-switch only, and {joint_both_6p5['fraction']:.3%} switch both "
        f"size threshold and mass bin, while the total mass-bin reassignment rate is {mass_row['mass_bin_switch_fraction']:.3%}. "
        "That means stellar-mass-bin switching is not negligible or merely trace; it is material enough that the paper "
        "should mention it explicitly, even though the seam-specific sign-flip story still depends on the size switchers "
        "and remains directionally consistent with the existing size-calibration explanation."
    )
    output_dir.joinpath("mass_crossmatch_one_paragraph_note.md").write_text(note_text + "\n", encoding="utf-8")


def parse_args() -> argparse.Namespace:
    base_dir = Path(__file__).resolve().parents[4]
    parser = argparse.ArgumentParser(description="Run the mass cross-match extension")
    parser.add_argument(
        "--input-path",
        default=str(base_dir / "results" / "kids_dr5_crossmatch_unique_matches.parquet"),
    )
    parser.add_argument(
        "--output-dir",
        default=str(base_dir / "codex_runs" / "mass_crossmatch" / "results"),
    )
    return parser.parse_args()


def main(args: argparse.Namespace) -> None:
    input_path = Path(args.input_path)
    output_dir = Path(args.output_dir)
    tables_dir = output_dir / "tables"
    figures_dir = output_dir / "figures"
    checkpoints_dir = output_dir / "checkpoints"
    for path in [output_dir, tables_dir, figures_dir, checkpoints_dir]:
        path.mkdir(parents=True, exist_ok=True)

    source = pd.read_parquet(input_path)
    matched = build_matched_table(source)
    matched["dr5_mass_log10_legacy"] = source["dr5_LOG_MSTAR"].astype(float)

    mass_cal = build_mass_calibration_summary(matched)
    mass_switch = build_mass_bin_switch_summary(matched)
    joint = build_joint_switch_summary(matched)
    by_bin = build_mass_switch_by_bin(matched)

    matched.to_csv(tables_dir / "matched_mass_size_summary.csv", index=False)
    mass_cal.to_csv(tables_dir / "mass_calibration_summary.csv", index=False)
    mass_switch.to_csv(tables_dir / "mass_bin_switch_summary.csv", index=False)
    joint.to_csv(tables_dir / "size_mass_joint_switch_summary.csv", index=False)
    by_bin.to_csv(tables_dir / "mass_switch_by_bin.csv", index=False)

    write_markdown_files(matched, mass_cal, mass_switch, joint, by_bin, output_dir)
    make_mass_scatter_figure(matched, figures_dir / "fig_mass_kids_vs_dr5.png")
    make_mass_delta_hist_figure(matched, figures_dir / "fig_mass_delta_hist.png")
    make_joint_switch_figure(joint, figures_dir / "fig_joint_switch_summary.png")
    write_narratives(matched, mass_cal, joint, output_dir)

    metrics = build_checkpoint_metrics(matched, mass_cal, joint, input_path)
    checkpoints_dir.joinpath("mass_crossmatch_metrics.json").write_text(
        json.dumps(as_native(metrics), indent=2),
        encoding="utf-8",
    )

    print(f"Wrote matched table: {tables_dir / 'matched_mass_size_summary.csv'}")
    print(f"Wrote calibration summary: {tables_dir / 'mass_calibration_summary.csv'}")
    print(f"Wrote joint summary: {tables_dir / 'size_mass_joint_switch_summary.csv'}")
    print(f"Wrote figures into: {figures_dir}")
    print(f"Wrote checkpoint: {checkpoints_dir / 'mass_crossmatch_metrics.json'}")


if __name__ == "__main__":
    main(parse_args())
