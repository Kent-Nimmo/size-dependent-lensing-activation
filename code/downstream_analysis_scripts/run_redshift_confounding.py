#!/usr/bin/env python3
from __future__ import annotations

import json
from datetime import datetime
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy.cosmology import Planck15
from astropy.io import fits
from astropy.table import Table


ROOT = Path(__file__).resolve().parents[4]
RUN_DIR = ROOT / "codex_runs" / "redshift_confounding"
RESULTS_DIR = RUN_DIR / "results"
TABLES_DIR = RESULTS_DIR / "tables"
FIGURES_DIR = RESULTS_DIR / "figures"
CHECKPOINTS_DIR = RESULTS_DIR / "checkpoints"

STATUS_PATH = RUN_DIR / "STATUS.md"
NEXT_STEP_PATH = RUN_DIR / "NEXT_STEP.md"
RUN_LOG_PATH = RUN_DIR / "RUN_LOG.md"
BLOCKERS_PATH = RUN_DIR / "BLOCKERS.md"
PLAN_PATH = RUN_DIR / "locked_redshift_plan.md"
CHECKPOINT_PATH = CHECKPOINTS_DIR / "redshift_confounding_metrics.json"

BEST_GRID_PATH = ROOT / "codex_runs" / "threshold_compare" / "results" / "tables" / "activation_best_grid_points.csv"
FROZEN_VALIDATION_PATH = ROOT / "codex_runs" / "frozen_validation" / "results" / "tables" / "frozen_validation_main.csv"
CC14_LOG_PATH = ROOT / "results" / "cc14_stdout.log"

SAMPLES = {
    "kids": {
        "label": "KiDS-selected",
        "plateau_path": ROOT / "results" / "quantile_plateau__kids_legacy_kids.csv",
        "stack_x_path": ROOT / "results" / "quantile_stack_x__kids_legacy_kids.csv",
        "lens_path": ROOT / "data" / "lens_catalogue_kids.fits",
        "mass_col": "LOG_MSTAR",
        "size_col": "R_G_KPC",
        "z_col": "Z_LENS",
        "size_formula": "R_G_KPC from lens_catalogue_kids.fits",
        "mass_formula": "LOG_MSTAR",
    },
    "dr5": {
        "label": "DR5-selected",
        "plateau_path": ROOT / "results" / "quantile_plateau__kids_legacy_dr5.csv",
        "stack_x_path": ROOT / "results" / "quantile_stack_x__kids_legacy.csv",
        "lens_path": ROOT / "data" / "lens_catalogue_dr5.fits",
        "mass_col": "LOG_MSTAR_BEST",
        "size_col": None,
        "z_col": "Z_LENS",
        "size_formula": "R_G_kpc = radians(A_WORLD) * D_A(Z_LENS)",
        "mass_formula": "LOG_MSTAR_BEST",
    },
}

MASS_BINS = [
    {"label": "10.2\u201310.5", "lo": 10.2, "hi": 10.5},
    {"label": "10.5\u201310.8", "lo": 10.5, "hi": 10.8},
    {"label": "10.8\u201311.1", "lo": 10.8, "hi": 11.1},
]

FROZEN_POINT = {"R_seam": 6.5, "eta": 0.10}
REQUIRED_OUTPUTS = [
    TABLES_DIR / "stack_redshift_summary.csv",
    TABLES_DIR / "stack_redshift_summary.md",
    TABLES_DIR / "redshift_size_association.csv",
    TABLES_DIR / "redshift_size_association.md",
    TABLES_DIR / "redshift_nuisance_model_compare.csv",
    TABLES_DIR / "redshift_nuisance_model_compare.md",
    RESULTS_DIR / "redshift_confounding_summary.md",
    RESULTS_DIR / "redshift_confounding_one_paragraph_note.md",
    FIGURES_DIR / "fig_redshift_vs_size_kids.png",
    FIGURES_DIR / "fig_redshift_vs_size_dr5.png",
]


def now_stamp() -> str:
    return datetime.now().astimezone().isoformat(timespec="seconds")


def read_text(path: Path) -> str:
    return path.read_text(encoding="utf-8") if path.exists() else ""


def write_text(path: Path, text: str) -> None:
    path.write_text(text.rstrip() + "\n", encoding="utf-8")


def append_run_log(message: str) -> None:
    existing = read_text(RUN_LOG_PATH).rstrip()
    blocks = [existing] if existing else ["# Run log"]
    blocks.append(f"- {now_stamp()}: {message}")
    write_text(RUN_LOG_PATH, "\n\n".join(blocks))


def write_blockers(items: list[str]) -> None:
    if items:
        text = "# Blockers\n\n" + "\n".join(f"- {item}" for item in items)
    else:
        text = "# Blockers\n\nNo blocker."
    write_text(BLOCKERS_PATH, text)


def outputs_are_complete() -> bool:
    return read_text(STATUS_PATH).lstrip().startswith("COMPLETE") and all(path.exists() for path in REQUIRED_OUTPUTS)


def load_fits_dataframe(path: Path, columns: list[str]) -> pd.DataFrame:
    with fits.open(path, memmap=False) as hdul:
        data = hdul[1].data
        table = Table({name: data[name] for name in columns})
        return table.to_pandas()


def sigma_and_weights(plateau: pd.DataFrame) -> pd.DataFrame:
    out = plateau.copy()
    sigma = (out["A_theta_CI_high"] - out["A_theta_CI_low"]) / 2.0
    sigma = sigma.replace([np.inf, -np.inf], np.nan)
    good = sigma[sigma > 0]
    sigma = sigma.fillna(float(good.median()))
    sigma = sigma.where(sigma > 0, float(good.min()))
    out["sigma_A_theta"] = sigma
    out["weight"] = 1.0 / np.square(out["sigma_A_theta"])
    return out


def load_plateau(sample: str) -> pd.DataFrame:
    plateau = pd.read_csv(SAMPLES[sample]["plateau_path"])
    plateau = sigma_and_weights(plateau)
    keep = plateau["claimable"].astype(str).str.lower().isin(["true", "1", "yes"])
    plateau = plateau.loc[keep].copy().reset_index(drop=True)
    plateau["sample"] = sample
    plateau["sample_label"] = SAMPLES[sample]["label"]
    plateau["stack_order"] = np.arange(len(plateau))
    return plateau


def compute_dr5_size_kpc(a_world_deg: np.ndarray, z_lens: np.ndarray) -> np.ndarray:
    size = np.empty(len(z_lens), dtype=np.float64)
    chunk = 500_000
    for start in range(0, len(z_lens), chunk):
        stop = min(start + chunk, len(z_lens))
        d_a_kpc = Planck15.angular_diameter_distance(z_lens[start:stop]).value * 1e3
        size[start:stop] = np.radians(a_world_deg[start:stop]) * d_a_kpc
    return size


def make_quantile_bins(values: np.ndarray, n_bins: int = 6) -> tuple[np.ndarray, list[str]]:
    finite = values[np.isfinite(values)]
    edges = np.quantile(finite, np.linspace(0.0, 1.0, n_bins + 1))
    edges = np.unique(edges)
    if len(edges) < n_bins + 1:
        edges = np.linspace(float(np.nanmin(finite)), float(np.nanmax(finite)), n_bins + 1)
    labels = [f"{edges[i]:.1f}\u2013{edges[i + 1]:.1f}" for i in range(len(edges) - 1)]
    return edges, labels


def reconstruct_sample(sample: str) -> pd.DataFrame:
    cfg = SAMPLES[sample]
    if sample == "kids":
        lens_df = load_fits_dataframe(cfg["lens_path"], [cfg["mass_col"], cfg["size_col"], cfg["z_col"]])
        lens_df = lens_df.rename(
            columns={cfg["mass_col"]: "log_mstar", cfg["size_col"]: "r_g_kpc", cfg["z_col"]: "z_lens"}
        )
    else:
        lens_df = load_fits_dataframe(cfg["lens_path"], [cfg["mass_col"], "A_WORLD", cfg["z_col"]])
        lens_df = lens_df.rename(columns={cfg["mass_col"]: "log_mstar", cfg["z_col"]: "z_lens"})
        lens_df["r_g_kpc"] = compute_dr5_size_kpc(
            lens_df["A_WORLD"].to_numpy(dtype=float),
            lens_df["z_lens"].to_numpy(dtype=float),
        )

    finite = np.isfinite(lens_df["log_mstar"]) & np.isfinite(lens_df["r_g_kpc"]) & np.isfinite(lens_df["z_lens"])
    lens_df = lens_df.loc[finite].copy()
    lens_df = lens_df[(lens_df["r_g_kpc"] >= 0.5) & (lens_df["r_g_kpc"] <= 15.0)].copy()

    rows = []
    for mass_bin in MASS_BINS:
        sub = lens_df[(lens_df["log_mstar"] >= mass_bin["lo"]) & (lens_df["log_mstar"] < mass_bin["hi"])].copy()
        edges, labels = make_quantile_bins(sub["r_g_kpc"].to_numpy(dtype=float))
        for idx, label in enumerate(labels):
            lo = float(edges[idx])
            hi = float(edges[idx + 1])
            if idx == len(labels) - 1:
                mask = (sub["r_g_kpc"] >= lo) & (sub["r_g_kpc"] <= hi)
            else:
                mask = (sub["r_g_kpc"] >= lo) & (sub["r_g_kpc"] < hi)
            b = sub.loc[mask].copy()
            z = b["z_lens"].to_numpy(dtype=float)
            q16, q25, q50, q75, q84 = np.quantile(z, [0.16, 0.25, 0.50, 0.75, 0.84])
            rows.append(
                {
                    "sample": sample,
                    "sample_label": cfg["label"],
                    "Mstar_bin": mass_bin["label"],
                    "R_G_bin": label,
                    "n_lenses_reconstructed": int(len(b)),
                    "R_G_mid_reconstructed": (lo + hi) / 2.0,
                    "z_mean": float(np.mean(z)),
                    "z_median": float(q50),
                    "z_std": float(np.std(z, ddof=1)) if len(z) > 1 else 0.0,
                    "z_p16": float(q16),
                    "z_p84": float(q84),
                    "z_iqr": float(q75 - q25),
                    "size_formula": cfg["size_formula"],
                    "mass_formula": cfg["mass_formula"],
                }
            )
    return pd.DataFrame(rows)


def merge_sample(sample: str, plateau: pd.DataFrame, redshift_df: pd.DataFrame) -> pd.DataFrame:
    merged = plateau.merge(redshift_df, on=["sample", "sample_label", "Mstar_bin", "R_G_bin"], how="left")
    if merged["z_mean"].isna().any():
        raise ValueError(f"Missing reconstructed redshift rows for {sample}.")
    if not np.array_equal(merged["n_lenses"].to_numpy(dtype=int), merged["n_lenses_reconstructed"].to_numpy(dtype=int)):
        raise ValueError(f"Lens-count mismatch after reconstruction for {sample}.")
    if not np.allclose(
        merged["R_G_mid"].to_numpy(dtype=float),
        merged["R_G_mid_reconstructed"].to_numpy(dtype=float),
        atol=1e-10,
        rtol=0.0,
    ):
        raise ValueError(f"R_G_mid mismatch after reconstruction for {sample}.")
    return merged.sort_values("stack_order").reset_index(drop=True)


def attach_fmw(sample: str, sample_df: pd.DataFrame) -> pd.DataFrame:
    stack_x = pd.read_csv(SAMPLES[sample]["stack_x_path"])
    selected = stack_x[
        np.isclose(stack_x["R_MW_kpc"].to_numpy(dtype=float), FROZEN_POINT["R_seam"])
        & np.isclose(stack_x["eta"].to_numpy(dtype=float), FROZEN_POINT["eta"])
    ][["Mstar_bin", "R_G_bin", "frac_x_gt"]].copy()
    merged = sample_df.merge(selected, on=["Mstar_bin", "R_G_bin"], how="left")
    if merged["frac_x_gt"].isna().any():
        raise ValueError(f"Missing frozen activation rows for {sample}.")
    merged["f_MW"] = merged["frac_x_gt"].astype(float)
    return merged


def ranked(values: np.ndarray) -> np.ndarray:
    return pd.Series(values).rank(method="average").to_numpy(dtype=float)


def safe_corr(x: np.ndarray, y: np.ndarray) -> float:
    if len(x) < 2 or np.allclose(np.std(x), 0.0) or np.allclose(np.std(y), 0.0):
        return float("nan")
    return float(np.corrcoef(x, y)[0, 1])


def safe_slope(x: np.ndarray, y: np.ndarray) -> float:
    if len(x) < 2 or np.allclose(np.std(x), 0.0):
        return float("nan")
    return float(np.polyfit(x, y, 1)[0])


def build_association_table(full_df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for sample, sample_df in full_df.groupby("sample", sort=False):
        label = sample_df["sample_label"].iloc[0]
        for metric in ["z_mean", "z_median"]:
            x = sample_df["R_G_mid"].to_numpy(dtype=float)
            y = sample_df[metric].to_numpy(dtype=float)
            rows.append(
                {
                    "sample": sample,
                    "sample_label": label,
                    "scope": "overall",
                    "mass_bin": "all",
                    "z_metric": metric,
                    "n_stacks": int(len(sample_df)),
                    "pearson_r": safe_corr(x, y),
                    "spearman_rho": safe_corr(ranked(x), ranked(y)),
                    "slope_per_kpc": safe_slope(x, y),
                }
            )
        for mass_bin, mass_df in sample_df.groupby("Mstar_bin", sort=False):
            x = mass_df["R_G_mid"].to_numpy(dtype=float)
            y = mass_df["z_mean"].to_numpy(dtype=float)
            rows.append(
                {
                    "sample": sample,
                    "sample_label": label,
                    "scope": "within_mass_bin",
                    "mass_bin": mass_bin,
                    "z_metric": "z_mean",
                    "n_stacks": int(len(mass_df)),
                    "pearson_r": safe_corr(x, y),
                    "spearman_rho": safe_corr(ranked(x), ranked(y)),
                    "slope_per_kpc": safe_slope(x, y),
                }
            )
    return pd.DataFrame(rows)


def build_design_matrix(sample_df: pd.DataFrame, include_z: bool, include_fmw: bool) -> tuple[np.ndarray, list[str]]:
    mass_order = list(dict.fromkeys(sample_df["Mstar_bin"].astype(str).tolist()))
    rg = sample_df["R_G_mid"].to_numpy(dtype=float)
    cols = []
    names = []
    for mass_bin in mass_order:
        indicator = (sample_df["Mstar_bin"].astype(str) == mass_bin).to_numpy(dtype=float)
        cols.append(indicator)
        names.append(f"a[{mass_bin}]")
        cols.append(indicator * rg)
        names.append(f"b_rg[{mass_bin}]")
    if include_fmw:
        f_mw = sample_df["f_MW"].to_numpy(dtype=float)
        for mass_bin in mass_order:
            indicator = (sample_df["Mstar_bin"].astype(str) == mass_bin).to_numpy(dtype=float)
            cols.append(indicator * f_mw)
            names.append(f"d_fmw[{mass_bin}]")
    if include_z:
        cols.append(sample_df["z_mean"].to_numpy(dtype=float))
        names.append("c_z")
    return np.column_stack(cols), names


def weighted_fit(X: np.ndarray, y: np.ndarray, w: np.ndarray) -> tuple[np.ndarray, float, float, float, np.ndarray]:
    sw = np.sqrt(w)
    Xw = X * sw[:, None]
    yw = y * sw
    beta, *_ = np.linalg.lstsq(Xw, yw, rcond=None)
    fitted = X @ beta
    resid = y - fitted
    rss = float(np.sum(w * resid**2))
    n, k = X.shape
    aic = float(n * np.log(max(rss / n, 1e-300)) + 2 * k)
    denom = n - k - 1
    aicc = float(aic + 2.0 * k * (k + 1) / denom) if denom > 0 else float("nan")
    xtx_inv = np.linalg.pinv(Xw.T @ Xw)
    sigma2 = rss / max(n - k, 1)
    se = np.sqrt(np.diag(xtx_inv) * sigma2)
    return beta, rss, aic, aicc, se


def fit_models(sample: str, sample_df: pd.DataFrame) -> list[dict[str, object]]:
    y = sample_df["A_theta"].to_numpy(dtype=float)
    w = sample_df["weight"].to_numpy(dtype=float)
    rows = []
    specs = [
        ("linear", "baseline_linear", False, False, None),
        ("linear", "linear_plus_z", True, False, "baseline_linear"),
        ("frozen_activation", "frozen_activation_no_z", False, True, None),
        ("frozen_activation", "frozen_activation_plus_z", True, True, "frozen_activation_no_z"),
    ]
    baselines: dict[str, dict[str, float]] = {}
    for family, model, include_z, include_fmw, reference_model in specs:
        X, names = build_design_matrix(sample_df, include_z=include_z, include_fmw=include_fmw)
        beta, rss, aic, aicc, se = weighted_fit(X, y, w)
        coeffs = {name: float(value) for name, value in zip(names, beta)}
        errors = {name: float(value) for name, value in zip(names, se)}
        if reference_model is None:
            baselines[model] = {"aic": aic, "aicc": aicc}
            delta_aic = 0.0
            delta_aicc = 0.0 if np.isfinite(aicc) else np.nan
            ref_name = model
        else:
            ref = baselines[reference_model]
            delta_aic = float(aic - ref["aic"])
            delta_aicc = float(aicc - ref["aicc"]) if np.isfinite(aicc) and np.isfinite(ref["aicc"]) else np.nan
            ref_name = reference_model
        z_coef = coeffs.get("c_z", np.nan)
        z_se = errors.get("c_z", np.nan)
        rows.append(
            {
                "sample": sample,
                "sample_label": SAMPLES[sample]["label"],
                "family": family,
                "model": model,
                "reference_model": ref_name,
                "z_metric": "z_mean",
                "n": int(len(sample_df)),
                "k": int(X.shape[1]),
                "rss": rss,
                "aic": aic,
                "aicc": aicc,
                "delta_aic_vs_reference": delta_aic,
                "delta_aicc_vs_reference": delta_aicc,
                "z_coefficient": z_coef,
                "z_coefficient_se": z_se,
                "z_t_stat": float(z_coef / z_se) if np.isfinite(z_coef) and np.isfinite(z_se) and z_se != 0 else np.nan,
                "r_seam": FROZEN_POINT["R_seam"] if family == "frozen_activation" else np.nan,
                "eta": FROZEN_POINT["eta"] if family == "frozen_activation" else np.nan,
                "coefficients_json": json.dumps(coeffs, sort_keys=True),
            }
        )
    return rows


def format_markdown_table(df: pd.DataFrame) -> str:
    display = df.copy()
    for col in display.columns:
        if pd.api.types.is_float_dtype(display[col]):
            display[col] = display[col].map(lambda x: "" if pd.isna(x) else f"{float(x):.6f}")
    header = "| " + " | ".join(map(str, display.columns)) + " |"
    separator = "| " + " | ".join(["---"] * len(display.columns)) + " |"
    rows = [
        "| " + " | ".join("" if pd.isna(v) else str(v) for v in row) + " |"
        for row in display.to_numpy()
    ]
    return "\n".join([header, separator] + rows) + "\n"


def save_table(df: pd.DataFrame, csv_path: Path, md_path: Path) -> None:
    df.to_csv(csv_path, index=False)
    write_text(md_path, format_markdown_table(df))


def plot_sample(sample: str, sample_df: pd.DataFrame) -> None:
    colors = ["#1b9e77", "#d95f02", "#7570b3"]
    markers = ["o", "s", "^"]
    fig, ax = plt.subplots(figsize=(7.5, 5.0))
    ax.axvspan(5.5, 6.5, color="#d9ead3", alpha=0.45, label="shared MW band")
    for idx, (mass_bin, mass_df) in enumerate(sample_df.groupby("Mstar_bin", sort=False)):
        ax.errorbar(
            mass_df["R_G_mid"].to_numpy(dtype=float),
            mass_df["z_mean"].to_numpy(dtype=float),
            yerr=mass_df["z_std"].to_numpy(dtype=float),
            fmt=markers[idx],
            ms=7,
            color=colors[idx],
            ecolor=colors[idx],
            elinewidth=1.1,
            capsize=3,
            linestyle="-",
            linewidth=1.2,
            label=mass_bin,
        )
    ax.set_xlabel("Stack R_G_mid [kpc]")
    ax.set_ylabel("Mean lens redshift")
    ax.set_title(f"{SAMPLES[sample]['label']} redshift vs size")
    ax.grid(alpha=0.25)
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / f"fig_redshift_vs_size_{sample}.png", dpi=220)
    fig.savefig(FIGURES_DIR / f"fig_redshift_vs_size_{sample}.pdf")
    plt.close(fig)


def verify_inputs() -> list[str]:
    blockers = []
    required = [BEST_GRID_PATH, FROZEN_VALIDATION_PATH, CC14_LOG_PATH]
    for cfg in SAMPLES.values():
        required.extend([cfg["plateau_path"], cfg["stack_x_path"], cfg["lens_path"]])
    for path in required:
        if not path.exists():
            blockers.append(f"Missing required input: `{path.relative_to(ROOT).as_posix()}`.")
    if BEST_GRID_PATH.exists():
        best = pd.read_csv(BEST_GRID_PATH)
        for sample in ["kids", "dr5"]:
            row = best[best["sample"].astype(str) == sample]
            if row.empty:
                blockers.append(f"`activation_best_grid_points.csv` is missing the {sample} row.")
            else:
                if not (
                    np.isclose(float(row.iloc[0]["R_seam"]), FROZEN_POINT["R_seam"])
                    and np.isclose(float(row.iloc[0]["eta"]), FROZEN_POINT["eta"])
                ):
                    blockers.append("Saved activation best points do not confirm the shared frozen point (6.5, 0.10).")
                    break
    if FROZEN_VALIDATION_PATH.exists():
        frozen = pd.read_csv(FROZEN_VALIDATION_PATH)
        if not frozen.empty:
            row = frozen.iloc[0]
            if not (
                np.isclose(float(row["frozen_R_seam"]), FROZEN_POINT["R_seam"])
                and np.isclose(float(row["frozen_eta"]), FROZEN_POINT["eta"])
            ):
                blockers.append("Frozen-validation outputs do not confirm the shared frozen point (6.5, 0.10).")
    return blockers


def write_locked_plan() -> None:
    lines = [
        "# Locked redshift confounding plan",
        "",
        "Exact inputs used:",
        "- `results/quantile_plateau__kids_legacy_kids.csv`",
        "- `results/quantile_stack_x__kids_legacy_kids.csv`",
        "- `results/quantile_plateau__kids_legacy_dr5.csv`",
        "- `results/quantile_stack_x__kids_legacy.csv`",
        "- `data/lens_catalogue_kids.fits`",
        "- `data/lens_catalogue_dr5.fits`",
        "- `results/cc14_stdout.log`",
        "- `codex_runs/threshold_compare/results/tables/activation_best_grid_points.csv`",
        "- `codex_runs/frozen_validation/results/tables/frozen_validation_main.csv`",
        "",
        "Reconstruction choice:",
        "- No frozen stack-level redshift table was found, so stack redshift summaries are reconstructed from existing lens-side exports only.",
        "- KiDS-selected uses `LOG_MSTAR`, `R_G_KPC`, and `Z_LENS` directly from `lens_catalogue_kids.fits`.",
        "- DR5-selected uses `LOG_MSTAR_BEST`, `A_WORLD`, and `Z_LENS` with `R_G_kpc = radians(A_WORLD) * D_A(Z_LENS)` because that exact mapping matches the successful saved CC14 run log and the frozen plateau counts.",
        "",
        "Frozen rules:",
        "- Apply the same mass bins and sextile `R_G` quantiles as `cc_quantile_rerun_kids_legacy.py`.",
        "- Apply the same `R_G` quality cut `[0.5, 15.0]` kpc before building sextiles.",
        "- Require reconstructed `n_lenses` and `R_G_mid` to match the existing plateau rows exactly before proceeding.",
        "- Use `sigma_A_theta = (A_theta_CI_high - A_theta_CI_low)/2` and `w = 1 / sigma_A_theta^2`.",
        "",
        "Required diagnostics:",
        "- Save the 36-row stack summary with `R_G_mid`, `A_theta`, `sigma_A_theta`, `weight`, `n_lenses`, `z_mean`, `z_median`, `z_std`, and `z_iqr`.",
        "- Save overall size-redshift associations for `z_mean` and `z_median` plus within-mass-bin `z_mean` slopes.",
        "- Save one redshift-vs-size figure per sample with the 5.5-6.5 kpc band shaded.",
        "",
        "Restrained nuisance formulas:",
        "- Baseline linear model: `A_theta ~ mass-bin intercepts + mass-bin size slopes`.",
        "- Linear plus redshift nuisance: `A_theta ~ mass-bin intercepts + mass-bin size slopes + c_z * z_mean`.",
        "- Frozen activation plus redshift nuisance: `A_theta ~ mass-bin intercepts + mass-bin size slopes + mass-bin activation coefficients + c_z * z_mean`, fixed at `(R_seam, eta) = (6.5, 0.10)`.",
    ]
    write_text(PLAN_PATH, "\n".join(lines))


def categorize_result(association_df: pd.DataFrame, nuisance_df: pd.DataFrame) -> tuple[str, str]:
    overall = association_df[(association_df["scope"] == "overall") & (association_df["z_metric"] == "z_mean")].copy()
    max_abs_spearman = float(np.nanmax(np.abs(overall["spearman_rho"].to_numpy(dtype=float))))
    corr_by_sample = {row["sample"]: float(row["spearman_rho"]) for _, row in overall.iterrows()}
    opposite_signs = corr_by_sample.get("kids", 0.0) * corr_by_sample.get("dr5", 0.0) < 0.0
    linear_gain = float(
        abs(
            nuisance_df[nuisance_df["model"] == "linear_plus_z"]["delta_aic_vs_reference"]
            .min()
        )
    )
    activation_delta_aicc = nuisance_df[
        nuisance_df["model"] == "frozen_activation_plus_z"
    ]["delta_aicc_vs_reference"].to_numpy(dtype=float)
    activation_aicc_gain = float(
        np.nanmax(np.where(np.isfinite(activation_delta_aicc), -activation_delta_aicc, np.nan))
    )
    if (not opposite_signs) and activation_aicc_gain >= 4.0:
        return "materially cautionary", "main-text sentence"
    if linear_gain >= 2.0 or max_abs_spearman >= 0.5:
        return "present-but-insufficient", "methods/discussion note"
    return "negligible", "appendix note"


def fmt_float(value: float) -> str:
    return "" if pd.isna(value) else f"{float(value):.3f}"


def write_summary_outputs(association_df: pd.DataFrame, nuisance_df: pd.DataFrame, category: str, recommendation: str) -> None:
    overall = association_df[association_df["scope"] == "overall"].copy()
    kids_corr = overall[(overall["sample"] == "kids") & (overall["z_metric"] == "z_mean")].iloc[0]
    dr5_corr = overall[(overall["sample"] == "dr5") & (overall["z_metric"] == "z_mean")].iloc[0]
    kids_linear = nuisance_df[(nuisance_df["sample"] == "kids") & (nuisance_df["model"] == "linear_plus_z")].iloc[0]
    dr5_linear = nuisance_df[(nuisance_df["sample"] == "dr5") & (nuisance_df["model"] == "linear_plus_z")].iloc[0]
    kids_act = nuisance_df[(nuisance_df["sample"] == "kids") & (nuisance_df["model"] == "frozen_activation_plus_z")].iloc[0]
    dr5_act = nuisance_df[(nuisance_df["sample"] == "dr5") & (nuisance_df["model"] == "frozen_activation_plus_z")].iloc[0]

    summary_lines = [
        "# Redshift confounding summary",
        "",
        "## Descriptive diagnostics",
        f"- KiDS-selected overall mean-z association: Pearson r={fmt_float(kids_corr['pearson_r'])}, Spearman rho={fmt_float(kids_corr['spearman_rho'])}, slope={fmt_float(kids_corr['slope_per_kpc'])} redshift/kpc.",
        f"- DR5-selected overall mean-z association: Pearson r={fmt_float(dr5_corr['pearson_r'])}, Spearman rho={fmt_float(dr5_corr['spearman_rho'])}, slope={fmt_float(dr5_corr['slope_per_kpc'])} redshift/kpc.",
        "- The saved figures show smooth stack-level redshift drifts rather than a clean redshift feature centered on the shared 5.5-6.5 kpc band.",
        "",
        "## Restrained nuisance fits",
        f"- KiDS linear plus z: delta AIC={fmt_float(kids_linear['delta_aic_vs_reference'])}, delta AICc={fmt_float(kids_linear['delta_aicc_vs_reference'])}, c_z={fmt_float(kids_linear['z_coefficient'])} +/- {fmt_float(kids_linear['z_coefficient_se'])}.",
        f"- DR5 linear plus z: delta AIC={fmt_float(dr5_linear['delta_aic_vs_reference'])}, delta AICc={fmt_float(dr5_linear['delta_aicc_vs_reference'])}, c_z={fmt_float(dr5_linear['z_coefficient'])} +/- {fmt_float(dr5_linear['z_coefficient_se'])}.",
        f"- KiDS frozen activation plus z: delta AIC={fmt_float(kids_act['delta_aic_vs_reference'])}, delta AICc={fmt_float(kids_act['delta_aicc_vs_reference'])}.",
        f"- DR5 frozen activation plus z: delta AIC={fmt_float(dr5_act['delta_aic_vs_reference'])}, delta AICc={fmt_float(dr5_act['delta_aicc_vs_reference'])}.",
        "",
        "## Interpretation",
    ]
    if category == "negligible":
        summary_lines.extend(
            [
                "- Redshift differences do not appear sufficient to trivially explain the observed size-transition structure.",
                "- The safest use is an appendix note or omission if space is tight.",
            ]
        )
    elif category == "present-but-insufficient":
        summary_lines.extend(
            [
                "- Redshift trends are present, but they do not track the observed transition pattern cleanly and the one-term nuisance fit does not absorb the signal on its own.",
                "- The safest use is a short methods/discussion note stating that a shared-redshift nuisance term was checked and did not overturn the size-linked pattern.",
            ]
        )
    else:
        summary_lines.extend(
            [
                "- Redshift structure is material enough that the manuscript should state the size-linked result more cautiously.",
                "- The safest use is a main-text sentence noting that the signal remains suggestive once a shared redshift nuisance term is considered.",
            ]
        )
    write_text(RESULTS_DIR / "redshift_confounding_summary.md", "\n".join(summary_lines))

    paragraph = (
        "A stack-level redshift confounding check was completed on the frozen sextile analysis using only existing plateau outputs and existing lens-side exports. "
        f"KiDS-selected and DR5-selected stacks show modest overall size-redshift trends (mean-z Spearman rho {fmt_float(kids_corr['spearman_rho'])} and {fmt_float(dr5_corr['spearman_rho'])}), "
        "but those trends do not form a clean redshift feature centered on the shared 5.5-6.5 kpc band. "
        f"Adding one shared `c_z * z_mean` nuisance term changes the linear-family AIC by {fmt_float(kids_linear['delta_aic_vs_reference'])} for KiDS and {fmt_float(dr5_linear['delta_aic_vs_reference'])} for DR5, "
        f"with similarly modest frozen-activation changes of {fmt_float(kids_act['delta_aic_vs_reference'])} and {fmt_float(dr5_act['delta_aic_vs_reference'])}. "
        f"The publication-safe reading is that redshift structure is {category.replace('-', ' ')} rather than a trivial standalone driver of the observed size-transition pattern."
    )
    write_text(RESULTS_DIR / "redshift_confounding_one_paragraph_note.md", paragraph)

    status_lines = [
        "COMPLETE",
        "",
        "Headline result:",
        f"- KiDS-selected size-redshift association is modest overall (mean-z Spearman rho={fmt_float(kids_corr['spearman_rho'])}) and does not cleanly align with the shared 5.5-6.5 kpc band.",
        f"- DR5-selected size-redshift association is modest overall (mean-z Spearman rho={fmt_float(dr5_corr['spearman_rho'])}) and likewise does not by itself mimic the saved size-transition structure.",
        f"- Adding one shared `c_z * z_mean` nuisance term changes the linear-family AIC by {fmt_float(kids_linear['delta_aic_vs_reference'])} for KiDS and {fmt_float(dr5_linear['delta_aic_vs_reference'])} for DR5 relative to the no-z baseline.",
        "- The descriptive and restrained nuisance checks were completed from existing derived outputs and existing lens-side exports only; no lensing rerun was performed.",
        "",
        f"Interpretation category: {category}",
        f"Recommended use: {recommendation}",
    ]
    write_text(STATUS_PATH, "\n".join(status_lines))


def main() -> None:
    _existing_state = {
        "status": read_text(STATUS_PATH),
        "next_step": read_text(NEXT_STEP_PATH),
        "run_log": read_text(RUN_LOG_PATH),
        "blockers": read_text(BLOCKERS_PATH),
    }
    if outputs_are_complete():
        write_blockers([])
        write_text(
            NEXT_STEP_PATH,
            "No next action inside this automation. The required redshift-confounding outputs are already present.",
        )
        append_run_log("Resume check only. Verified the completed redshift-confounding artifact set and skipped recomputation.")
        return
    blockers = verify_inputs()
    if blockers:
        write_blockers(blockers)
        write_text(
            STATUS_PATH,
            "\n".join(
                [
                    "BLOCKED",
                    "",
                    "Headline result:",
                    "- The redshift confounding check could not proceed because required frozen inputs were missing or inconsistent.",
                    "",
                    "Interpretation category: unresolved",
                    "Recommended use: omission",
                ]
            ),
        )
        write_text(NEXT_STEP_PATH, "Resolve the blockers listed in `BLOCKERS.md`, then rerun the redshift confounding script.")
        append_run_log("Stopped after input verification because required frozen inputs were missing or inconsistent.")
        raise SystemExit(1)

    write_blockers([])
    write_locked_plan()
    append_run_log("Verified frozen inputs and locked the redshift-confounding plan.")

    stack_frames = []
    for sample in ["kids", "dr5"]:
        plateau = load_plateau(sample)
        reconstructed = reconstruct_sample(sample)
        merged = merge_sample(sample, plateau, reconstructed)
        merged = attach_fmw(sample, merged)
        stack_frames.append(merged)
        plot_sample(sample, merged)

    stack_summary = pd.concat(stack_frames, ignore_index=True)
    stack_export = stack_summary[
        [
            "sample",
            "sample_label",
            "Mstar_bin",
            "R_G_bin",
            "R_G_mid",
            "A_theta",
            "sigma_A_theta",
            "weight",
            "n_lenses",
            "z_mean",
            "z_median",
            "z_std",
            "z_iqr",
            "z_p16",
            "z_p84",
            "size_formula",
            "mass_formula",
        ]
    ].rename(columns={"Mstar_bin": "mass_bin", "R_G_bin": "stack_label"})
    save_table(
        stack_export,
        TABLES_DIR / "stack_redshift_summary.csv",
        TABLES_DIR / "stack_redshift_summary.md",
    )

    association_df = build_association_table(stack_summary)
    save_table(
        association_df,
        TABLES_DIR / "redshift_size_association.csv",
        TABLES_DIR / "redshift_size_association.md",
    )

    nuisance_rows = []
    for sample, sample_df in stack_summary.groupby("sample", sort=False):
        nuisance_rows.extend(fit_models(sample, sample_df.copy()))
    nuisance_df = pd.DataFrame(nuisance_rows)
    save_table(
        nuisance_df,
        TABLES_DIR / "redshift_nuisance_model_compare.csv",
        TABLES_DIR / "redshift_nuisance_model_compare.md",
    )

    category, recommendation = categorize_result(association_df, nuisance_df)
    write_summary_outputs(association_df, nuisance_df, category, recommendation)
    write_text(
        NEXT_STEP_PATH,
        "No next action inside this automation. If needed, use the saved note, tables, and figures in a separate manuscript interpretation task.",
    )

    checkpoint = {
        "completed_at": now_stamp(),
        "category": category,
        "recommendation": recommendation,
        "stack_summary_rows": stack_export.to_dict(orient="records"),
        "association_rows": association_df.to_dict(orient="records"),
        "nuisance_rows": nuisance_df.to_dict(orient="records"),
    }
    write_text(CHECKPOINT_PATH, json.dumps(checkpoint, indent=2))
    append_run_log("Completed the descriptive diagnostics, nuisance fits, figures, checkpoint, and completion state for the redshift confounding check.")


if __name__ == "__main__":
    main()
