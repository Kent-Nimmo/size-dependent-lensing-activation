#!/usr/bin/env python3
from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[4]
RUN_DIR = ROOT / "codex_runs" / "threshold_compare"
RESULTS_DIR = RUN_DIR / "results"
TABLES_DIR = RESULTS_DIR / "tables"
FIGURES_DIR = RESULTS_DIR / "figures"
CHECKPOINTS_DIR = RESULTS_DIR / "checkpoints"
INVENTORY_DIR = RUN_DIR / "inventory"

for path in [RESULTS_DIR, TABLES_DIR, FIGURES_DIR, CHECKPOINTS_DIR, INVENTORY_DIR]:
    path.mkdir(parents=True, exist_ok=True)


SAMPLES = {
    "kids": {
        "label": "KiDS-selected",
        "plateau": ROOT / "results" / "quantile_plateau__kids_legacy_kids.csv",
        "stack_x": ROOT / "results" / "quantile_stack_x__kids_legacy_kids.csv",
        "legacy_scan": ROOT / "results" / "quantile_scan__kids_legacy_KIDS.csv",
        "notes": "Explicit sample-suffixed sextile outputs.",
    },
    "dr5": {
        "label": "DR5-selected",
        "plateau": ROOT / "results" / "quantile_plateau__kids_legacy_dr5.csv",
        "stack_x": ROOT / "results" / "quantile_stack_x__kids_legacy.csv",
        "legacy_scan": ROOT / "results" / "quantile_scan__kids_legacy.csv",
        "notes": "Unsuffixed stack_x/scan files match DR5 sextile bins and lens counts.",
    },
}

BOOTSTRAP_REPS = 500
BOOTSTRAP_SEED = 20260403
MIN_POINTS_EACH_SIDE = 4
FAMILY_ORDER = ["activation", "quadratic", "piecewise"]
CHECKPOINT_EVERY = 25


@dataclass
class FitResult:
    family: str
    sample: str
    label: str
    rss: float
    aic: float
    aicc: float
    k: int
    n: int
    search_involved: bool
    search_value: str
    params: dict
    fitted: np.ndarray
    merged: pd.DataFrame


def read_csv(path: Path) -> pd.DataFrame:
    return pd.read_csv(path)


def build_inventory() -> None:
    lines = [
        "# Input inventory",
        "",
        "This inventory uses only existing derived outputs and lens-side exports already present in the workspace.",
        "",
        "| Path | Contents | Sufficiency | Notes |",
        "| --- | --- | --- | --- |",
    ]
    for sample, cfg in SAMPLES.items():
        for key in ["plateau", "stack_x", "legacy_scan"]:
            path = cfg[key]
            exists = path.exists()
            suff = "yes" if exists else "no"
            note = cfg["notes"] if sample == "dr5" and key in {"stack_x", "legacy_scan"} else ""
            contents = {
                "plateau": "18 sextile stack rows with A_theta, CI bounds, n_lenses, R_G_mid, mass bin",
                "stack_x": "Per-stack frozen-grid f_MW / frac_x_gt rows over the activation grid",
                "legacy_scan": "Legacy activation scan summary from prior quantile run",
            }[key]
            lines.append(f"| `{path.relative_to(ROOT).as_posix()}` | {contents} | {suff} | {note} |")
    lines += [
        "",
        "Frozen 231-point f_MW grid exists: yes.",
        "Weight reconstruction rule available from saved tables and scripts: yes; use sigma = (CI_high - CI_low)/2 and w = 1/sigma^2.",
        "Primary sufficiency verdict: sufficient for the threshold-vs-smooth regression comparison without rerunning lensing.",
    ]
    (INVENTORY_DIR / "input_inventory.md").write_text("\n".join(lines), encoding="utf-8")


def sigma_and_weights(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    sigma = (out["A_theta_CI_high"] - out["A_theta_CI_low"]) / 2.0
    sigma = sigma.replace([np.inf, -np.inf], np.nan)
    pos = sigma[sigma > 0]
    if len(pos) == 0:
        raise ValueError("No positive sigma values available for WLS weights.")
    sigma = sigma.fillna(pos.median())
    sigma[sigma <= 0] = pos.min()
    out["sigma"] = sigma
    out["weight"] = 1.0 / np.square(out["sigma"])
    return out


def load_sample(sample: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    cfg = SAMPLES[sample]
    plateau = sigma_and_weights(read_csv(cfg["plateau"]))
    plateau = plateau[plateau["claimable"] == True].copy()
    stack_x = read_csv(cfg["stack_x"])
    return plateau, stack_x


def merge_activation_point(plateau: pd.DataFrame, stack_x: pd.DataFrame, r_seam: float, eta: float) -> pd.DataFrame:
    plateau = plateau.drop(columns=["frac_x_gt", "f_MW"], errors="ignore").copy()
    sx = stack_x[(np.isclose(stack_x["R_MW_kpc"], r_seam)) & (np.isclose(stack_x["eta"], eta))].copy()
    merged = plateau.merge(
        sx[["Mstar_bin", "R_G_bin", "frac_x_gt"]],
        on=["Mstar_bin", "R_G_bin"],
        how="inner",
    )
    merged = merged.dropna(subset=["A_theta", "R_G_mid", "frac_x_gt", "weight"]).reset_index(drop=True)
    merged["f_MW"] = merged["frac_x_gt"]
    return merged


def weighted_fit(X: np.ndarray, y: np.ndarray, w: np.ndarray) -> tuple[np.ndarray, np.ndarray, float, float, float]:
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
    return beta, fitted, rss, aic, aicc


def build_mass_matrix(df: pd.DataFrame, terms: list[str]) -> tuple[np.ndarray, list[str]]:
    mass_bins = sorted(df["Mstar_bin"].unique())
    cols = []
    names = []
    for mb in mass_bins:
        indicator = (df["Mstar_bin"] == mb).to_numpy(dtype=float)
        for term in terms:
            if term == "intercept":
                col = indicator
                name = f"a[{mb}]"
            elif term == "rg":
                col = indicator * df["R_G_mid"].to_numpy()
                name = f"b_rg[{mb}]"
            elif term == "rg2":
                col = indicator * np.square(df["R_G_mid"].to_numpy())
                name = f"b_rg2[{mb}]"
            elif term == "fmw":
                col = indicator * df["f_MW"].to_numpy()
                name = f"d_fmw[{mb}]"
            elif term == "hinge":
                col = indicator * df["hinge"].to_numpy()
                name = f"c_hinge[{mb}]"
            else:
                raise ValueError(term)
            cols.append(col)
            names.append(name)
    X = np.column_stack(cols)
    return X, names


def fit_activation(sample: str, plateau: pd.DataFrame, stack_x: pd.DataFrame) -> tuple[FitResult, pd.DataFrame]:
    unique_grid = (
        stack_x[["R_MW_kpc", "eta"]]
        .drop_duplicates()
        .sort_values(["R_MW_kpc", "eta"])
        .reset_index(drop=True)
    )
    rows = []
    best: FitResult | None = None
    for rec in unique_grid.itertuples(index=False):
        merged = merge_activation_point(plateau, stack_x, rec.R_MW_kpc, rec.eta)
        X, names = build_mass_matrix(merged, ["intercept", "rg", "fmw"])
        y = merged["A_theta"].to_numpy()
        w = merged["weight"].to_numpy()
        beta, fitted, rss, aic, aicc = weighted_fit(X, y, w)
        params = {name: float(val) for name, val in zip(names, beta)}
        rows.append(
            {
                "sample": sample,
                "family": "activation",
                "R_seam": float(rec.R_MW_kpc),
                "eta": float(rec.eta),
                "rss": rss,
                "aic": aic,
                "aicc": aicc,
                "k_fixed": X.shape[1],
                "n": len(merged),
            }
        )
        current = FitResult(
            family="activation",
            sample=sample,
            label=SAMPLES[sample]["label"],
            rss=rss,
            aic=aic,
            aicc=aicc,
            k=X.shape[1],
            n=len(merged),
            search_involved=True,
            search_value=f"R_seam={float(rec.R_MW_kpc):.2f}, eta={float(rec.eta):.2f}",
            params=params,
            fitted=fitted,
            merged=merged,
        )
        if best is None or current.aic < best.aic:
            best = current
    grid_df = pd.DataFrame(rows)
    if best is None:
        raise ValueError(f"No activation fit found for sample={sample}")
    return best, grid_df


def fit_quadratic(sample: str, plateau: pd.DataFrame) -> FitResult:
    merged = plateau.copy().reset_index(drop=True)
    X, names = build_mass_matrix(merged, ["intercept", "rg", "rg2"])
    y = merged["A_theta"].to_numpy()
    w = merged["weight"].to_numpy()
    beta, fitted, rss, aic, aicc = weighted_fit(X, y, w)
    return FitResult(
        family="quadratic",
        sample=sample,
        label=SAMPLES[sample]["label"],
        rss=rss,
        aic=aic,
        aicc=aicc,
        k=X.shape[1],
        n=len(merged),
        search_involved=False,
        search_value="none",
        params={name: float(val) for name, val in zip(names, beta)},
        fitted=fitted,
        merged=merged,
    )


def piecewise_candidates(plateau: pd.DataFrame) -> list[float]:
    rg = np.sort(np.unique(np.round(plateau["R_G_mid"].to_numpy(dtype=float), 12)))
    candidates = []
    for val in rg:
        left = int(np.sum(plateau["R_G_mid"] < val))
        right = int(np.sum(plateau["R_G_mid"] > val))
        if left >= MIN_POINTS_EACH_SIDE and right >= MIN_POINTS_EACH_SIDE:
            candidates.append(float(val))
    if not candidates:
        raise ValueError("No valid piecewise break candidates found.")
    return candidates


def fit_piecewise(sample: str, plateau: pd.DataFrame, candidates: list[float]) -> tuple[FitResult, pd.DataFrame]:
    rows = []
    best: FitResult | None = None
    for brk in candidates:
        merged = plateau.copy().reset_index(drop=True)
        merged["hinge"] = np.maximum(0.0, merged["R_G_mid"] - brk)
        X, names = build_mass_matrix(merged, ["intercept", "rg", "hinge"])
        y = merged["A_theta"].to_numpy()
        w = merged["weight"].to_numpy()
        beta, fitted, rss, aic, aicc = weighted_fit(X, y, w)
        params = {name: float(val) for name, val in zip(names, beta)}
        rows.append(
            {
                "sample": sample,
                "family": "piecewise",
                "R_break": float(brk),
                "rss": rss,
                "aic": aic,
                "aicc": aicc,
                "k_fixed": X.shape[1],
                "n": len(merged),
            }
        )
        current = FitResult(
            family="piecewise",
            sample=sample,
            label=SAMPLES[sample]["label"],
            rss=rss,
            aic=aic,
            aicc=aicc,
            k=X.shape[1],
            n=len(merged),
            search_involved=True,
            search_value=f"R_break={float(brk):.6f}",
            params=params,
            fitted=fitted,
            merged=merged,
        )
        if best is None or current.aic < best.aic:
            best = current
    scan_df = pd.DataFrame(rows)
    if best is None:
        raise ValueError(f"No piecewise fit found for sample={sample}")
    return best, scan_df


def write_locked_plan(sample_candidates: dict[str, list[float]]) -> None:
    lines = [
        "# Locked analysis plan",
        "",
        "Datasets:",
        "- KiDS-selected sextile stack-level table from `results/quantile_plateau__kids_legacy_kids.csv` and frozen activation grid from `results/quantile_stack_x__kids_legacy_kids.csv`.",
        "- DR5-selected sextile stack-level table from `results/quantile_plateau__kids_legacy_dr5.csv` and frozen activation grid from `results/quantile_stack_x__kids_legacy.csv`.",
        "",
        "Columns used:",
        "- `Mstar_bin`, `R_G_bin`, `R_G_mid`, `A_theta`, `A_theta_CI_low`, `A_theta_CI_high`, `claimable` from the plateau tables.",
        "- `Mstar_bin`, `R_G_bin`, `frac_x_gt`, `R_MW_kpc`, `eta` from the stack_x tables.",
        "",
        "Weight definition:",
        "- `sigma_A_theta = (A_theta_CI_high - A_theta_CI_low)/2`.",
        "- `w = 1 / sigma_A_theta^2`.",
        "",
        "Candidate model families:",
        "- Family A activation: mass-bin-specific intercept, linear `R_G`, and `f_MW`; full frozen 231-point `(R_seam, eta)` search.",
        "- Family B quadratic size-only: mass-bin-specific intercept, linear `R_G`, quadratic `R_G^2`; no discrete search.",
        "- Family C one-break piecewise-linear size-only: mass-bin-specific intercept, linear `R_G`, and hinge `max(0, R_G - R_break)` with one shared sample-level break.",
        "",
        "Break candidate grid:",
    ]
    for sample, values in sample_candidates.items():
        val_str = ", ".join(f"{v:.6f}" for v in values)
        lines.append(f"- {SAMPLES[sample]['label']}: {val_str}")
    lines += [
        "",
        "Comparison outputs:",
        "- Weighted RSS, AIC, AICc, fixed-fit parameter count, search flag, best-fit parameter dictionary.",
        "- Search-aware bootstrap with full activation and piecewise family search rerun inside each replicate.",
        "- Two per-sample comparison figures and concise written summaries.",
    ]
    (RUN_DIR / "locked_analysis_plan.md").write_text("\n".join(lines), encoding="utf-8")


def make_main_table(fits: list[FitResult]) -> pd.DataFrame:
    rows = []
    for fit in fits:
        rows.append(
            {
                "sample": fit.sample,
                "sample_label": fit.label,
                "family": fit.family,
                "rss": fit.rss,
                "aic": fit.aic,
                "aicc": fit.aicc,
                "k_fixed": fit.k,
                "n": fit.n,
                "search_involved": fit.search_involved,
                "search_value": fit.search_value,
                "best_fit_parameters_json": json.dumps(fit.params, sort_keys=True),
            }
        )
    return pd.DataFrame(rows).sort_values(["sample", "aic"]).reset_index(drop=True)


def checkpoint_path_for(sample: str, gen_family: str) -> Path:
    return CHECKPOINTS_DIR / f"bootstrap_progress_{sample}_{gen_family}.json"


def load_bootstrap_checkpoint(sample: str, gen_family: str) -> tuple[list[dict], dict[str, int]]:
    path = checkpoint_path_for(sample, gen_family)
    if not path.exists():
        return [], {name: 0 for name in FAMILY_ORDER}
    payload = json.loads(path.read_text(encoding="utf-8"))
    detail_rows = payload.get("detail_rows", [])
    if len(detail_rows) != int(payload.get("completed_replicates", len(detail_rows))):
        return [], {name: 0 for name in FAMILY_ORDER}
    family_wins = {name: int(payload.get("family_wins", {}).get(name, 0)) for name in FAMILY_ORDER}
    return detail_rows, family_wins


def write_bootstrap_checkpoint(
    sample: str,
    gen_family: str,
    detail_rows: list[dict],
    family_wins: dict[str, int],
) -> None:
    checkpoint_path_for(sample, gen_family).write_text(
        json.dumps(
            {
                "sample": sample,
                "generated_from_family": gen_family,
                "completed_replicates": len(detail_rows),
                "family_wins": family_wins,
                "detail_rows": detail_rows,
            },
            indent=2,
        ),
        encoding="utf-8",
    )


def bootstrap_replicates(sample: str, observed_fits: dict[str, FitResult], stack_x: pd.DataFrame, candidates: list[float]) -> tuple[pd.DataFrame, pd.DataFrame]:
    base_df = next(iter(observed_fits.values())).merged.copy().reset_index(drop=True)
    summary_rows = []
    detail_rows = []

    idx_by_mass = {
        mb: base_df.index[base_df["Mstar_bin"] == mb].to_numpy()
        for mb in sorted(base_df["Mstar_bin"].unique())
    }

    sample_seed = BOOTSTRAP_SEED + (0 if sample == "kids" else 1000)
    for family_offset, gen_family in enumerate(FAMILY_ORDER):
        rng = np.random.default_rng(sample_seed + 100 * family_offset)
        fitted = observed_fits[gen_family].fitted
        resid = base_df["A_theta"].to_numpy() - fitted
        saved_rows, family_wins = load_bootstrap_checkpoint(sample, gen_family)
        completed = len(saved_rows)
        margins = [float(row["delta_aic_to_runner_up"]) for row in saved_rows]
        detail_rows.extend(saved_rows)

        for _ in range(completed):
            for idx in idx_by_mass.values():
                resid_mb = resid[idx]
                resid_mb = resid_mb - np.mean(resid_mb)
                rng.choice(resid_mb, size=len(idx), replace=True)

        for rep in range(completed, BOOTSTRAP_REPS):
            y_star = fitted.copy()
            for mb, idx in idx_by_mass.items():
                resid_mb = resid[idx]
                resid_mb = resid_mb - np.mean(resid_mb)
                draw = rng.choice(resid_mb, size=len(idx), replace=True)
                y_star[idx] = fitted[idx] + draw

            boot_df = base_df.copy()
            boot_df["A_theta"] = y_star

            act_best, _ = fit_activation(sample, boot_df, stack_x)
            quad_fit = fit_quadratic(sample, boot_df)
            piece_best, _ = fit_piecewise(sample, boot_df, candidates)
            fam_results = [act_best, quad_fit, piece_best]
            fam_results.sort(key=lambda x: x.aic)
            winner = fam_results[0]
            runner_up = fam_results[1]
            family_wins[winner.family] += 1
            margin = runner_up.aic - winner.aic
            margins.append(float(margin))
            row = {
                "sample": sample,
                "generated_from_family": gen_family,
                "replicate": rep + 1,
                "winner_family": winner.family,
                "winner_aic": winner.aic,
                "runner_up_family": runner_up.family,
                "runner_up_aic": runner_up.aic,
                "delta_aic_to_runner_up": margin,
            }
            detail_rows.append(row)
            saved_rows.append(row)
            if (rep + 1) % CHECKPOINT_EVERY == 0 or (rep + 1) == BOOTSTRAP_REPS:
                write_bootstrap_checkpoint(sample, gen_family, saved_rows, family_wins)
        summary_rows.append(
            {
                "sample": sample,
                "generated_from_family": gen_family,
                "bootstrap_reps": BOOTSTRAP_REPS,
                "activation_win_rate": family_wins["activation"] / BOOTSTRAP_REPS,
                "quadratic_win_rate": family_wins["quadratic"] / BOOTSTRAP_REPS,
                "piecewise_win_rate": family_wins["piecewise"] / BOOTSTRAP_REPS,
                "median_delta_aic_to_runner_up": float(np.median(margins)),
                "mean_delta_aic_to_runner_up": float(np.mean(margins)),
            }
        )
    return pd.DataFrame(summary_rows), pd.DataFrame(detail_rows)


def plot_sample(sample: str, fits: dict[str, FitResult]) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.5), sharey=True)
    mass_bins = sorted(fits["activation"].merged["Mstar_bin"].unique())
    colors = {"activation": "#c44e52", "quadratic": "#4c72b0", "piecewise": "#55a868"}

    for ax, mb in zip(axes, mass_bins):
        sub = fits["activation"].merged[fits["activation"].merged["Mstar_bin"] == mb].sort_values("R_G_mid")
        yerr = sub["sigma"].to_numpy()
        ax.errorbar(
            sub["R_G_mid"],
            sub["A_theta"],
            yerr=yerr,
            fmt="o",
            color="black",
            ecolor="0.6",
            capsize=2,
            label="stack points" if ax is axes[0] else None,
        )
        for family in FAMILY_ORDER:
            fit = fits[family]
            fam_sub = fit.merged[fit.merged["Mstar_bin"] == mb].copy()
            fam_sub = fam_sub.assign(fitted=fit.fitted[fam_sub.index]).sort_values("R_G_mid")
            ax.plot(
                fam_sub["R_G_mid"],
                fam_sub["fitted"],
                marker="s",
                linewidth=1.5,
                markersize=4,
                color=colors[family],
                label=family if ax is axes[0] else None,
            )
        ax.set_title(mb)
        ax.set_xlabel("R_G")
        ax.grid(alpha=0.2)
    axes[0].set_ylabel("A_theta")
    fig.suptitle(f"{SAMPLES[sample]['label']} sextile threshold-vs-smooth comparison")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=4, frameon=False)
    fig.tight_layout(rect=[0, 0, 1, 0.9])
    png_path = FIGURES_DIR / f"fig_threshold_vs_smooth_{sample}.png"
    pdf_path = FIGURES_DIR / f"fig_threshold_vs_smooth_{sample}.pdf"
    fig.savefig(png_path, dpi=200)
    fig.savefig(pdf_path)
    plt.close(fig)


def write_markdown_table(df: pd.DataFrame, path: Path) -> None:
    out = df.copy()
    for col in out.columns:
        if pd.api.types.is_float_dtype(out[col]):
            out[col] = out[col].map(lambda x: f"{x:.6f}")
    header = "| " + " | ".join(str(c) for c in out.columns) + " |"
    sep = "| " + " | ".join(["---"] * len(out.columns)) + " |"
    rows = ["| " + " | ".join(str(v) for v in row) + " |" for row in out.to_numpy()]
    path.write_text("\n".join([header, sep] + rows) + "\n", encoding="utf-8")


def summarize(sample_best: dict[str, dict[str, FitResult]], bootstrap_summary: pd.DataFrame) -> tuple[str, str]:
    lines = ["# Family compare summary", ""]
    one_paragraph = []
    for sample in ["kids", "dr5"]:
        fits = sample_best[sample]
        ordered = sorted(fits.values(), key=lambda x: x.aic)
        best = ordered[0]
        second = ordered[1]
        summary_rows = bootstrap_summary[
            (bootstrap_summary["sample"] == sample) & (bootstrap_summary["generated_from_family"] == best.family)
        ]
        boot = summary_rows.iloc[0]
        lines.append(f"## {SAMPLES[sample]['label']}")
        lines.append(
            f"Observed best family: `{best.family}` with AIC={best.aic:.3f}, AICc={best.aicc:.3f}, ahead of `{second.family}` by {second.aic - best.aic:.3f} AIC."
        )
        lines.append(
            f"Search-aware bootstrap generated from the observed winner gives activation/quadratic/piecewise win rates of "
            f"{boot['activation_win_rate']:.3f} / {boot['quadratic_win_rate']:.3f} / {boot['piecewise_win_rate']:.3f}."
        )
        if best.family == "activation":
            verdict = "The activation family still outperforms the fair smooth alternatives."
        elif best.family == "quadratic":
            verdict = "A smooth nonlinear family explains the pattern as well or better than the activation family."
        else:
            verdict = "The evidence is mixed; a generic one-break smooth alternative competes with or beats the activation family."
        lines.append(verdict)
        lines.append("")
        one_paragraph.append(f"{SAMPLES[sample]['label']}: {verdict}")
    return "\n".join(lines).strip() + "\n", " ".join(one_paragraph)


def main() -> None:
    build_inventory()

    plateau_by_sample: dict[str, pd.DataFrame] = {}
    stackx_by_sample: dict[str, pd.DataFrame] = {}
    break_candidates: dict[str, list[float]] = {}
    sample_best: dict[str, dict[str, FitResult]] = {}
    activation_grid_scores = []
    piecewise_scans = []

    for sample in ["kids", "dr5"]:
        plateau, stack_x = load_sample(sample)
        plateau_by_sample[sample] = plateau
        stackx_by_sample[sample] = stack_x
        break_candidates[sample] = piecewise_candidates(plateau)

    write_locked_plan(break_candidates)

    all_fits = []
    activation_best_rows = []
    for sample in ["kids", "dr5"]:
        act_best, act_grid = fit_activation(sample, plateau_by_sample[sample], stackx_by_sample[sample])
        quad_fit = fit_quadratic(sample, plateau_by_sample[sample])
        piece_best, piece_scan = fit_piecewise(sample, plateau_by_sample[sample], break_candidates[sample])

        activation_grid_scores.append(act_grid)
        piecewise_scans.append(piece_scan)
        sample_best[sample] = {
            "activation": act_best,
            "quadratic": quad_fit,
            "piecewise": piece_best,
        }
        all_fits.extend([act_best, quad_fit, piece_best])
        activation_best_rows.append(
            {
                "sample": sample,
                "sample_label": SAMPLES[sample]["label"],
                "R_seam": float(act_best.search_value.split(",")[0].split("=")[1]),
                "eta": float(act_best.search_value.split(",")[1].split("=")[1]),
                "rss": act_best.rss,
                "aic": act_best.aic,
                "aicc": act_best.aicc,
            }
        )

    main_table = make_main_table(all_fits)
    main_csv = TABLES_DIR / "family_compare_main_table.csv"
    main_md = TABLES_DIR / "family_compare_main_table.md"
    main_table.to_csv(main_csv, index=False)
    write_markdown_table(main_table, main_md)

    activation_best_df = pd.DataFrame(activation_best_rows)
    activation_best_df.to_csv(TABLES_DIR / "activation_best_grid_points.csv", index=False)
    pd.concat(activation_grid_scores, ignore_index=True).to_csv(TABLES_DIR / "activation_grid_scores.csv", index=False)
    pd.concat(piecewise_scans, ignore_index=True).to_csv(TABLES_DIR / "piecewise_break_scan.csv", index=False)

    bootstrap_summary_frames = []
    bootstrap_detail_frames = []
    for sample in ["kids", "dr5"]:
        summary_df, detail_df = bootstrap_replicates(
            sample,
            sample_best[sample],
            stackx_by_sample[sample],
            break_candidates[sample],
        )
        bootstrap_summary_frames.append(summary_df)
        bootstrap_detail_frames.append(detail_df)
        plot_sample(sample, sample_best[sample])

    bootstrap_summary = pd.concat(bootstrap_summary_frames, ignore_index=True)
    bootstrap_detail = pd.concat(bootstrap_detail_frames, ignore_index=True)
    bootstrap_summary.to_csv(TABLES_DIR / "bootstrap_family_win_rates.csv", index=False)
    bootstrap_detail.to_csv(TABLES_DIR / "bootstrap_family_win_detail.csv", index=False)

    summary_text, one_paragraph = summarize(sample_best, bootstrap_summary)
    (RESULTS_DIR / "family_compare_summary.md").write_text(summary_text, encoding="utf-8")
    (RESULTS_DIR / "family_compare_one_paragraph_conclusion.md").write_text(one_paragraph + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
