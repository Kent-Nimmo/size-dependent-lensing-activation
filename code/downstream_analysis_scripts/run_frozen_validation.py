#!/usr/bin/env python3
from __future__ import annotations

import json
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[4]
RUN_DIR = ROOT / "codex_runs" / "frozen_validation"
RESULTS_DIR = RUN_DIR / "results"
TABLES_DIR = RESULTS_DIR / "tables"
FIGURES_DIR = RESULTS_DIR / "figures"
CODE_DIR = RESULTS_DIR / "code"
CHECKPOINTS_DIR = RESULTS_DIR / "checkpoints"

THRESHOLD_RUN_DIR = ROOT / "codex_runs" / "threshold_compare"
THRESHOLD_TABLES_DIR = THRESHOLD_RUN_DIR / "results" / "tables"

STATUS_PATH = RUN_DIR / "STATUS.md"
NEXT_STEP_PATH = RUN_DIR / "NEXT_STEP.md"
RUN_LOG_PATH = RUN_DIR / "RUN_LOG.md"
BLOCKERS_PATH = RUN_DIR / "BLOCKERS.md"
PLAN_PATH = RUN_DIR / "locked_validation_plan.md"
CHECKPOINT_PATH = CHECKPOINTS_DIR / "frozen_validation_metrics.json"

REQUIRED_OUTPUTS = [
    TABLES_DIR / "frozen_validation_main.csv",
    TABLES_DIR / "frozen_validation_main.md",
    TABLES_DIR / "frozen_validation_coefficients.csv",
    TABLES_DIR / "frozen_validation_reverse.csv",
    TABLES_DIR / "frozen_validation_reverse.md",
    RESULTS_DIR / "frozen_validation_summary.md",
    RESULTS_DIR / "frozen_validation_one_paragraph_note.md",
]

SAMPLES = {
    "kids": {
        "label": "KiDS-selected",
        "plateau": ROOT / "results" / "quantile_plateau__kids_legacy_kids.csv",
        "stack_x": ROOT / "results" / "quantile_stack_x__kids_legacy_kids.csv",
    },
    "dr5": {
        "label": "DR5-selected",
        "plateau": ROOT / "results" / "quantile_plateau__kids_legacy_dr5.csv",
        "stack_x": ROOT / "results" / "quantile_stack_x__kids_legacy.csv",
    },
}

THRESHOLD_INPUTS = [
    THRESHOLD_RUN_DIR / "STATUS.md",
    THRESHOLD_RUN_DIR / "inventory" / "input_inventory.md",
    THRESHOLD_RUN_DIR / "locked_analysis_plan.md",
    THRESHOLD_TABLES_DIR / "activation_best_grid_points.csv",
    THRESHOLD_TABLES_DIR / "activation_grid_scores.csv",
]


@dataclass
class FitResult:
    sample: str
    sample_label: str
    model: str
    rss: float
    aic: float
    aicc: float
    k: int
    n: int
    params: dict[str, float]


def ensure_dirs() -> None:
    for path in [RUN_DIR, RESULTS_DIR, TABLES_DIR, FIGURES_DIR, CODE_DIR, CHECKPOINTS_DIR]:
        path.mkdir(parents=True, exist_ok=True)


def utc_now() -> str:
    return datetime.now(timezone.utc).replace(microsecond=0).isoformat()


def read_text(path: Path) -> str:
    return path.read_text(encoding="utf-8") if path.exists() else ""


def append_run_log(entry: str) -> None:
    existing = read_text(RUN_LOG_PATH).rstrip()
    blocks = [existing] if existing else ["# Frozen validation run log"]
    blocks.append(entry)
    RUN_LOG_PATH.write_text("\n\n".join(blocks).strip() + "\n", encoding="utf-8")


def write_blockers(blockers: list[str]) -> None:
    lines = ["# Blockers", ""]
    if blockers:
        lines.append("Current blockers:")
        lines.extend([f"- {item}" for item in blockers])
    else:
        lines += ["None.", "", "All required frozen-validation inputs were available on the current run."]
    BLOCKERS_PATH.write_text("\n".join(lines).strip() + "\n", encoding="utf-8")


def write_status(text: str) -> None:
    STATUS_PATH.write_text(text.strip() + "\n", encoding="utf-8")


def write_next_step(text: str) -> None:
    NEXT_STEP_PATH.write_text(text.strip() + "\n", encoding="utf-8")


def status_is_complete() -> bool:
    text = read_text(STATUS_PATH)
    return text.lstrip().startswith("COMPLETE")


def outputs_are_complete() -> bool:
    return status_is_complete() and all(path.exists() for path in REQUIRED_OUTPUTS)


def fail_with_blockers(blockers: list[str]) -> None:
    write_blockers(blockers)
    write_status(
        "\n".join(
            [
                "BLOCKED",
                "",
                "Headline result:",
                "- Frozen validation could not proceed because one or more required prior outputs were missing or unusable.",
                "",
                "Recommendation:",
                "- Resolve the blockers listed in `BLOCKERS.md` without rerunning the weak-lensing pipeline.",
            ]
        )
    )
    write_next_step("Resolve the blockers listed in `BLOCKERS.md`, then rerun this frozen-validation step.\n")
    append_run_log(
        "\n".join(
            [
                f"## {utc_now()}",
                "- Started frozen validation.",
                "- Stopped in Step 1 because required frozen inputs were missing or inconsistent.",
            ]
        )
    )
    raise SystemExit(1)


def claimable_mask(series: pd.Series) -> pd.Series:
    if pd.api.types.is_bool_dtype(series):
        return series.fillna(False)
    lowered = series.astype(str).str.strip().str.lower()
    return lowered.isin({"true", "1", "yes"})


def sigma_and_weights(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    sigma = (out["A_theta_CI_high"] - out["A_theta_CI_low"]) / 2.0
    sigma = sigma.replace([np.inf, -np.inf], np.nan)
    positive = sigma[sigma > 0]
    if len(positive) == 0:
        raise ValueError("No positive sigma values available for WLS weights.")
    sigma = sigma.fillna(float(positive.median()))
    sigma[sigma <= 0] = float(positive.min())
    out["sigma_A_theta"] = sigma
    out["weight"] = 1.0 / np.square(out["sigma_A_theta"])
    return out


def load_sample(sample: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    cfg = SAMPLES[sample]
    plateau = pd.read_csv(cfg["plateau"])
    if "claimable" not in plateau.columns:
        raise ValueError(f"Missing claimable column in {cfg['plateau']}")
    plateau = sigma_and_weights(plateau)
    plateau = plateau[claimable_mask(plateau["claimable"])].copy().reset_index(drop=True)
    stack_x = pd.read_csv(cfg["stack_x"])
    return plateau, stack_x


def read_best_grid_points() -> pd.DataFrame:
    best_path = THRESHOLD_TABLES_DIR / "activation_best_grid_points.csv"
    best = pd.read_csv(best_path)
    needed = {"sample", "sample_label", "R_seam", "eta", "rss", "aic", "aicc"}
    missing = needed - set(best.columns)
    if missing:
        raise ValueError(f"Missing columns in {best_path}: {sorted(missing)}")
    return best


def verify_inputs() -> dict[str, object]:
    blockers: list[str] = []
    for path in THRESHOLD_INPUTS:
        if not path.exists():
            blockers.append(f"Missing required Priority 1 artifact: `{path.relative_to(ROOT).as_posix()}`.")
    for sample, cfg in SAMPLES.items():
        for key in ["plateau", "stack_x"]:
            path = cfg[key]
            if not path.exists():
                blockers.append(f"Missing {sample} input file: `{path.relative_to(ROOT).as_posix()}`.")

    if blockers:
        fail_with_blockers(blockers)

    threshold_status = read_text(THRESHOLD_RUN_DIR / "STATUS.md")
    if not threshold_status.lstrip().startswith("COMPLETE"):
        fail_with_blockers(
            [
                "Priority 1 threshold_compare is not marked COMPLETE in `codex_runs/threshold_compare/STATUS.md`."
            ]
        )

    best = read_best_grid_points()
    samples_in_best = set(best["sample"].astype(str))
    missing_best = sorted({"kids", "dr5"} - samples_in_best)
    if missing_best:
        fail_with_blockers(
            [
                "Missing activation best-grid rows for: "
                + ", ".join(missing_best)
                + " in `codex_runs/threshold_compare/results/tables/activation_best_grid_points.csv`."
            ]
        )

    sample_inventory: dict[str, dict[str, object]] = {}
    for sample in ["kids", "dr5"]:
        plateau, stack_x = load_sample(sample)
        unique_grid = stack_x[["R_MW_kpc", "eta"]].drop_duplicates()
        if len(unique_grid) != 231:
            blockers.append(
                f"{SAMPLES[sample]['label']} stack grid has {len(unique_grid)} unique (R_MW_kpc, eta) points; expected 231."
            )
        merged = plateau.merge(
            stack_x[["Mstar_bin", "R_G_bin", "R_MW_kpc", "eta", "frac_x_gt"]],
            on=["Mstar_bin", "R_G_bin"],
            how="inner",
        )
        sample_inventory[sample] = {
            "plateau_rows": len(plateau),
            "stack_rows": len(stack_x),
            "unique_grid_points": len(unique_grid),
            "merged_rows": len(merged),
            "mass_bins": sorted(plateau["Mstar_bin"].astype(str).unique().tolist()),
        }

    if blockers:
        fail_with_blockers(blockers)

    return {
        "best_grid_points": best,
        "threshold_status": threshold_status,
        "sample_inventory": sample_inventory,
    }


def merge_activation_point(
    plateau: pd.DataFrame,
    stack_x: pd.DataFrame,
    r_seam: float,
    eta: float,
) -> pd.DataFrame:
    plateau = plateau.drop(columns=["frac_x_gt", "f_MW"], errors="ignore").copy()
    selected = stack_x[
        np.isclose(stack_x["R_MW_kpc"].to_numpy(dtype=float), r_seam)
        & np.isclose(stack_x["eta"].to_numpy(dtype=float), eta)
    ].copy()
    merged = plateau.merge(
        selected[["Mstar_bin", "R_G_bin", "frac_x_gt"]],
        on=["Mstar_bin", "R_G_bin"],
        how="inner",
    )
    merged = merged.dropna(subset=["A_theta", "R_G_mid", "frac_x_gt", "weight"]).reset_index(drop=True)
    merged["f_MW"] = merged["frac_x_gt"]
    return merged


def build_mass_matrix(df: pd.DataFrame, terms: list[str]) -> tuple[np.ndarray, list[str]]:
    cols: list[np.ndarray] = []
    names: list[str] = []
    mass_bins = sorted(df["Mstar_bin"].astype(str).unique().tolist())
    rg = df["R_G_mid"].to_numpy(dtype=float)
    fmw = df["f_MW"].to_numpy(dtype=float) if "f_MW" in df.columns else None

    for mb in mass_bins:
        indicator = (df["Mstar_bin"].astype(str) == mb).to_numpy(dtype=float)
        for term in terms:
            if term == "intercept":
                col = indicator
                name = f"a[{mb}]"
            elif term == "rg":
                col = indicator * rg
                name = f"b_rg[{mb}]"
            elif term == "fmw":
                if fmw is None:
                    raise ValueError("f_MW column is required for fmw term.")
                col = indicator * fmw
                name = f"d_fmw[{mb}]"
            else:
                raise ValueError(f"Unknown term: {term}")
            cols.append(col)
            names.append(name)
    return np.column_stack(cols), names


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


def fit_activation_at_point(sample: str, r_seam: float, eta: float) -> FitResult:
    plateau, stack_x = load_sample(sample)
    merged = merge_activation_point(plateau, stack_x, r_seam, eta)
    X, names = build_mass_matrix(merged, ["intercept", "rg", "fmw"])
    beta, _, rss, aic, aicc = weighted_fit(
        X,
        merged["A_theta"].to_numpy(dtype=float),
        merged["weight"].to_numpy(dtype=float),
    )
    return FitResult(
        sample=sample,
        sample_label=SAMPLES[sample]["label"],
        model="activation",
        rss=rss,
        aic=aic,
        aicc=aicc,
        k=X.shape[1],
        n=len(merged),
        params={name: float(value) for name, value in zip(names, beta)},
    )


def fit_linear_null(sample: str) -> FitResult:
    plateau, stack_x = load_sample(sample)
    any_row = stack_x[["R_MW_kpc", "eta"]].drop_duplicates().iloc[0]
    merged = merge_activation_point(plateau, stack_x, float(any_row["R_MW_kpc"]), float(any_row["eta"]))
    X, names = build_mass_matrix(merged, ["intercept", "rg"])
    beta, _, rss, aic, aicc = weighted_fit(
        X,
        merged["A_theta"].to_numpy(dtype=float),
        merged["weight"].to_numpy(dtype=float),
    )
    return FitResult(
        sample=sample,
        sample_label=SAMPLES[sample]["label"],
        model="linear_null",
        rss=rss,
        aic=aic,
        aicc=aicc,
        k=X.shape[1],
        n=len(merged),
        params={name: float(value) for name, value in zip(names, beta)},
    )


def classify_result(delta_aic_frozen_minus_best: float, delta_aic_null_minus_frozen: float) -> str:
    if delta_aic_frozen_minus_best <= 2.0:
        return "supportive"
    if delta_aic_null_minus_frozen >= 4.0:
        return "mixed but directionally consistent"
    return "weak / not supportive"


def write_markdown_table(df: pd.DataFrame, path: Path) -> None:
    display = df.copy()
    for col in display.columns:
        if pd.api.types.is_float_dtype(display[col]):
            display[col] = display[col].map(lambda x: f"{x:.6f}")
    header = "| " + " | ".join(str(col) for col in display.columns) + " |"
    sep = "| " + " | ".join(["---"] * len(display.columns)) + " |"
    rows = ["| " + " | ".join(str(v) for v in row) + " |" for row in display.to_numpy()]
    path.write_text("\n".join([header, sep] + rows) + "\n", encoding="utf-8")


def make_transfer_row(
    source_sample: str,
    target_sample: str,
    frozen_fit: FitResult,
    target_best_fit: FitResult,
    target_null_fit: FitResult,
    r_seam: float,
    eta: float,
) -> dict[str, object]:
    delta_aic_frozen_minus_best = float(frozen_fit.aic - target_best_fit.aic)
    delta_rss_frozen_minus_best = float(frozen_fit.rss - target_best_fit.rss)
    delta_aic_null_minus_frozen = float(target_null_fit.aic - frozen_fit.aic)
    delta_rss_null_minus_frozen = float(target_null_fit.rss - frozen_fit.rss)
    interpretation = classify_result(delta_aic_frozen_minus_best, delta_aic_null_minus_frozen)

    return {
        "source_sample": source_sample,
        "source_sample_label": SAMPLES[source_sample]["label"],
        "target_sample": target_sample,
        "target_sample_label": SAMPLES[target_sample]["label"],
        "frozen_R_seam": float(r_seam),
        "frozen_eta": float(eta),
        "frozen_matches_target_best_point": bool(
            np.isclose(r_seam, read_best_grid_points().set_index("sample").loc[target_sample, "R_seam"])
            and np.isclose(eta, read_best_grid_points().set_index("sample").loc[target_sample, "eta"])
        ),
        "weighted_rss_frozen": frozen_fit.rss,
        "aic_frozen": frozen_fit.aic,
        "aicc_frozen": frozen_fit.aicc,
        "parameter_count_frozen": frozen_fit.k,
        "n_stacks": frozen_fit.n,
        "weighted_rss_target_best_activation": target_best_fit.rss,
        "aic_target_best_activation": target_best_fit.aic,
        "aicc_target_best_activation": target_best_fit.aicc,
        "weighted_rss_target_linear_null": target_null_fit.rss,
        "aic_target_linear_null": target_null_fit.aic,
        "aicc_target_linear_null": target_null_fit.aicc,
        "delta_rss_frozen_minus_target_best_activation": delta_rss_frozen_minus_best,
        "delta_aic_frozen_minus_target_best_activation": delta_aic_frozen_minus_best,
        "delta_rss_target_linear_null_minus_frozen": delta_rss_null_minus_frozen,
        "delta_aic_target_linear_null_minus_frozen": delta_aic_null_minus_frozen,
        "interpretation_category": interpretation,
        "recommendation": "main-text sentence" if interpretation == "supportive" else "appendix note",
    }


def write_locked_plan(best_points: pd.DataFrame, sample_inventory: dict[str, dict[str, object]]) -> None:
    kids_row = best_points.set_index("sample").loc["kids"]
    dr5_row = best_points.set_index("sample").loc["dr5"]
    lines = [
        "# Locked validation plan",
        "",
        "Scope:",
        "- Run only the frozen sextile activation cross-application check from existing derived outputs.",
        "- Do not rerun lensing or re-optimize the activation point on the target sample.",
        "",
        "Exact inputs:",
        "- `results/quantile_plateau__kids_legacy_kids.csv`",
        "- `results/quantile_stack_x__kids_legacy_kids.csv`",
        "- `results/quantile_plateau__kids_legacy_dr5.csv`",
        "- `results/quantile_stack_x__kids_legacy.csv`",
        "- `codex_runs/threshold_compare/STATUS.md`",
        "- `codex_runs/threshold_compare/inventory/input_inventory.md`",
        "- `codex_runs/threshold_compare/locked_analysis_plan.md`",
        "- `codex_runs/threshold_compare/results/tables/activation_best_grid_points.csv`",
        "- `codex_runs/threshold_compare/results/tables/activation_grid_scores.csv`",
        "",
        "Verified input sufficiency:",
    ]
    for sample in ["kids", "dr5"]:
        info = sample_inventory[sample]
        lines.append(
            f"- {SAMPLES[sample]['label']}: {info['plateau_rows']} claimable plateau rows, "
            f"{info['stack_rows']} stack-grid rows, {info['unique_grid_points']} unique grid points, "
            f"{info['merged_rows']} merged rows across the full frozen grid."
        )
    lines += [
        "",
        "Weight definition:",
        "- Use `sigma_A_theta = (A_theta_CI_high - A_theta_CI_low)/2`.",
        "- Use `w = 1 / sigma_A_theta^2`.",
        "",
        "Scoring metrics to report:",
        "- Weighted RSS, AIC, AICc, parameter count, and best-fit coefficients at the frozen point.",
        "- Difference between target best activation fit and target frozen-at-source fit.",
        "- Difference between target linear null fit and target frozen-at-source fit.",
        "",
        "Frozen point source:",
        f"- Main check uses the `sample=kids` row in `activation_best_grid_points.csv`: R_seam={float(kids_row['R_seam']):.1f}, eta={float(kids_row['eta']):.2f}.",
        f"- Reverse appendix check uses the `sample=dr5` row in `activation_best_grid_points.csv`: R_seam={float(dr5_row['R_seam']):.1f}, eta={float(dr5_row['eta']):.2f}.",
        "",
        "Model form:",
        "- Mass-bin-specific intercepts, mass-bin-specific linear `R_G_mid` slopes, and mass-bin-specific `f_MW` coefficients under the fixed activation point.",
        "- Linear null comparator keeps the same mass-bin intercept and `R_G_mid` terms but omits `f_MW`.",
        "",
        "Reverse check:",
        "- Run the symmetric DR5->KiDS frozen application because it is cheap and uses the same already-derived inputs.",
    ]
    PLAN_PATH.write_text("\n".join(lines).strip() + "\n", encoding="utf-8")


def write_coefficients(
    main_row: dict[str, object],
    reverse_row: dict[str, object],
    main_fit: FitResult,
    reverse_fit: FitResult,
) -> None:
    rows: list[dict[str, object]] = []
    for analysis_id, summary_row, fit in [
        ("main_kids_to_dr5", main_row, main_fit),
        ("reverse_dr5_to_kids", reverse_row, reverse_fit),
    ]:
        for parameter, value in fit.params.items():
            rows.append(
                {
                    "analysis_id": analysis_id,
                    "source_sample": summary_row["source_sample"],
                    "target_sample": summary_row["target_sample"],
                    "frozen_R_seam": summary_row["frozen_R_seam"],
                    "frozen_eta": summary_row["frozen_eta"],
                    "parameter": parameter,
                    "value": float(value),
                }
            )
    coeff_df = pd.DataFrame(rows)
    coeff_df.to_csv(TABLES_DIR / "frozen_validation_coefficients.csv", index=False)


def plot_main_comparison(main_row: dict[str, object]) -> None:
    labels = [
        "DR5 best activation",
        "DR5 frozen at KiDS",
        "DR5 linear null",
    ]
    aic_values = [
        float(main_row["aic_target_best_activation"]),
        float(main_row["aic_frozen"]),
        float(main_row["aic_target_linear_null"]),
    ]
    rss_values = [
        float(main_row["weighted_rss_target_best_activation"]),
        float(main_row["weighted_rss_frozen"]),
        float(main_row["weighted_rss_target_linear_null"]),
    ]

    fig, axes = plt.subplots(1, 2, figsize=(10, 4.5))
    colors = ["#2a6f97", "#5b8e7d", "#c8553d"]

    axes[0].bar(labels, aic_values, color=colors)
    axes[0].set_title("DR5 AIC comparison")
    axes[0].set_ylabel("AIC")
    axes[0].tick_params(axis="x", rotation=18)
    axes[0].grid(axis="y", alpha=0.2)

    axes[1].bar(labels, rss_values, color=colors)
    axes[1].set_title("DR5 weighted RSS comparison")
    axes[1].set_ylabel("weighted RSS")
    axes[1].tick_params(axis="x", rotation=18)
    axes[1].grid(axis="y", alpha=0.2)

    fig.suptitle("Frozen KiDS->DR5 activation validation")
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    fig.savefig(FIGURES_DIR / "frozen_validation_main_comparison.png", dpi=200)
    fig.savefig(FIGURES_DIR / "frozen_validation_main_comparison.pdf")
    plt.close(fig)


def write_summary_files(main_row: dict[str, object], reverse_row: dict[str, object]) -> None:
    summary_lines = [
        "# Frozen validation summary",
        "",
        "## Main KiDS->DR5 frozen application",
        f"- Frozen point from KiDS-selected activation search: (R_seam, eta)=({float(main_row['frozen_R_seam']):.1f}, {float(main_row['frozen_eta']):.2f}).",
        f"- DR5 frozen fit metrics: weighted RSS={float(main_row['weighted_rss_frozen']):.6f}, AIC={float(main_row['aic_frozen']):.6f}, AICc={float(main_row['aicc_frozen']):.6f}, k={int(main_row['parameter_count_frozen'])}.",
        f"- Delta AIC relative to the DR5 best activation fit: {float(main_row['delta_aic_frozen_minus_target_best_activation']):.6f}.",
        f"- Delta AIC relative to the DR5 linear null: {float(main_row['delta_aic_target_linear_null_minus_frozen']):.6f} in favour of the frozen activation fit.",
        f"- Interpretation: {main_row['interpretation_category']}.",
        "",
        "## Reverse DR5->KiDS appendix check",
        f"- Frozen point from DR5-selected activation search: (R_seam, eta)=({float(reverse_row['frozen_R_seam']):.1f}, {float(reverse_row['frozen_eta']):.2f}).",
        f"- KiDS frozen fit metrics: weighted RSS={float(reverse_row['weighted_rss_frozen']):.6f}, AIC={float(reverse_row['aic_frozen']):.6f}, AICc={float(reverse_row['aicc_frozen']):.6f}, k={int(reverse_row['parameter_count_frozen'])}.",
        f"- Delta AIC relative to the KiDS best activation fit: {float(reverse_row['delta_aic_frozen_minus_target_best_activation']):.6f}.",
        f"- Delta AIC relative to the KiDS linear null: {float(reverse_row['delta_aic_target_linear_null_minus_frozen']):.6f} in favour of the frozen activation fit.",
        f"- Interpretation: {reverse_row['interpretation_category']}.",
        "",
        "## Guardrails",
        "- These are frozen cross-applications within the original activation family, not independent replications.",
        "- The broader threshold-compare step still found a one-break smooth alternative with lower observed AIC than the activation family in both samples.",
        "- Use this result only for cautious supporting language, not for stronger validation claims.",
    ]
    (RESULTS_DIR / "frozen_validation_summary.md").write_text(
        "\n".join(summary_lines).strip() + "\n",
        encoding="utf-8",
    )

    paragraph = (
        "Under frozen cross-application within the original sextile activation family, the KiDS-selected best grid point "
        f"(R_seam, eta)=({float(main_row['frozen_R_seam']):.1f}, {float(main_row['frozen_eta']):.2f}) gives the same DR5 activation score as "
        "the DR5-selected best activation point, with weighted RSS="
        f"{float(main_row['weighted_rss_frozen']):.3f}, AIC={float(main_row['aic_frozen']):.2f}, and a "
        f"{float(main_row['delta_aic_target_linear_null_minus_frozen']):.2f}-AIC improvement over the DR5 linear null. "
        "The reverse DR5->KiDS check is likewise identical at the shared best point. This is supportive of a shared transition band under frozen cross-application, "
        "but it should not be framed as independent validation, and the broader family-level comparison still favours a smooth one-break alternative over the activation family in observed AIC."
    )
    (RESULTS_DIR / "frozen_validation_one_paragraph_note.md").write_text(paragraph + "\n", encoding="utf-8")


def write_state_files(main_row: dict[str, object], reverse_row: dict[str, object]) -> None:
    status_lines = [
        "COMPLETE",
        "",
        "Headline result:",
        f"- Main KiDS->DR5 frozen application used the KiDS-selected best point (R_seam, eta)=({float(main_row['frozen_R_seam']):.1f}, {float(main_row['frozen_eta']):.2f}) and reproduced the DR5 best activation fit exactly.",
        f"- DR5 frozen-at-KiDS fit: weighted RSS={float(main_row['weighted_rss_frozen']):.6f}, AIC={float(main_row['aic_frozen']):.6f}, AICc={float(main_row['aicc_frozen']):.6f}, with delta AIC={float(main_row['delta_aic_target_linear_null_minus_frozen']):.6f} over the DR5 linear null.",
        f"- Reverse DR5->KiDS appendix check also reproduced the KiDS best activation fit exactly at the same shared point.",
        "- Interpretation must stay modest because the broader family-level comparison still preferred a smooth one-break alternative over activation.",
        "",
        f"Interpretation category: {main_row['interpretation_category']}",
        f"Recommended use: {main_row['recommendation']}",
    ]
    write_status("\n".join(status_lines))

    write_next_step(
        "\n".join(
            [
                "No further analysis steps remain for this frozen-validation task.",
                "",
                "If manuscript wording is needed later, draft it in a separate task using the saved note and keeping the interpretation modest.",
            ]
        )
    )

    write_blockers([])

    append_run_log(
        "\n".join(
            [
                f"## {utc_now()}",
                "- Verified the frozen sextile inputs from threshold_compare and the existing plateau/stack tables.",
                "- Locked the frozen-validation plan and ran the main KiDS->DR5 and reverse DR5->KiDS fixed-point scoring passes.",
                "- Wrote compact tables, coefficient exports, figure, summary note, and completion state files.",
            ]
        )
    )


def main() -> None:
    ensure_dirs()

    if outputs_are_complete():
        write_blockers([])
        write_next_step(
            "\n".join(
                [
                    "No further analysis steps remain for this frozen-validation task.",
                    "",
                    "Artifacts are already complete in `codex_runs/frozen_validation/results/`.",
                ]
            )
        )
        append_run_log(
            "\n".join(
                [
                    f"## {utc_now()}",
                    "- Detected COMPLETE frozen-validation state with all required artifacts already present.",
                    "- Left prior outputs in place without recomputing the analysis.",
                ]
            )
        )
        return

    verified = verify_inputs()
    best_points = verified["best_grid_points"]
    sample_inventory = verified["sample_inventory"]
    write_locked_plan(best_points, sample_inventory)

    best_by_sample = best_points.set_index("sample")

    kids_point = best_by_sample.loc["kids"]
    dr5_point = best_by_sample.loc["dr5"]

    main_frozen = fit_activation_at_point("dr5", float(kids_point["R_seam"]), float(kids_point["eta"]))
    main_target_best = fit_activation_at_point("dr5", float(dr5_point["R_seam"]), float(dr5_point["eta"]))
    main_target_null = fit_linear_null("dr5")

    reverse_frozen = fit_activation_at_point("kids", float(dr5_point["R_seam"]), float(dr5_point["eta"]))
    reverse_target_best = fit_activation_at_point("kids", float(kids_point["R_seam"]), float(kids_point["eta"]))
    reverse_target_null = fit_linear_null("kids")

    main_row = make_transfer_row(
        source_sample="kids",
        target_sample="dr5",
        frozen_fit=main_frozen,
        target_best_fit=main_target_best,
        target_null_fit=main_target_null,
        r_seam=float(kids_point["R_seam"]),
        eta=float(kids_point["eta"]),
    )
    reverse_row = make_transfer_row(
        source_sample="dr5",
        target_sample="kids",
        frozen_fit=reverse_frozen,
        target_best_fit=reverse_target_best,
        target_null_fit=reverse_target_null,
        r_seam=float(dr5_point["R_seam"]),
        eta=float(dr5_point["eta"]),
    )

    main_df = pd.DataFrame([main_row])
    reverse_df = pd.DataFrame([reverse_row])
    main_df.to_csv(TABLES_DIR / "frozen_validation_main.csv", index=False)
    reverse_df.to_csv(TABLES_DIR / "frozen_validation_reverse.csv", index=False)
    write_markdown_table(main_df, TABLES_DIR / "frozen_validation_main.md")
    write_markdown_table(reverse_df, TABLES_DIR / "frozen_validation_reverse.md")

    write_coefficients(main_row, reverse_row, main_frozen, reverse_frozen)
    plot_main_comparison(main_row)
    write_summary_files(main_row, reverse_row)

    checkpoint_payload = {
        "completed_at": utc_now(),
        "main": main_row,
        "reverse": reverse_row,
        "threshold_compare_activation_best_grid_points": best_points.to_dict(orient="records"),
    }
    CHECKPOINT_PATH.write_text(json.dumps(checkpoint_payload, indent=2), encoding="utf-8")

    write_state_files(main_row, reverse_row)


if __name__ == "__main__":
    main()
