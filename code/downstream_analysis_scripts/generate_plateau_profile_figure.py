from __future__ import annotations

import argparse
import csv
import json
import textwrap
from pathlib import Path
from typing import Iterable

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


ROOT = Path(__file__).resolve().parents[1].parent
WORKDIR = Path(__file__).resolve().parent
RESULTS_DIR = WORKDIR / "results"

HANDOFF_DIR = ROOT / "DES_Y3_HARMONIZED_FINAL_HANDOFF_2026-04-01" / "harmonized" / "results"
STACK_FILE = HANDOFF_DIR / "des_y3_stacks" / "10.5_10.8__sextile4.json"
PLATEAU_FILE = HANDOFF_DIR / "des_y3_plateau.csv"
STACK_DEF_FILE = HANDOFF_DIR / "des_y3_stack_definition.csv"
ACTIVATION_FILE = HANDOFF_DIR / "des_y3_activation_test.json"

PLATEAU_MIN = 5.0
PLATEAU_MAX = 30.0
SELECTED_STACK_ID = "10.5–10.8__sextile4"

PNG_FILE = RESULTS_DIR / "fig_representative_plateau_profile.png"
PDF_FILE = RESULTS_DIR / "fig_representative_plateau_profile.pdf"
CHOICE_FILE = RESULTS_DIR / "representative_stack_choice.md"
CAPTION_FILE = RESULTS_DIR / "plateau_profile_caption_draft.md"
NOTE_FILE = RESULTS_DIR / "plateau_profile_one_paragraph_note.md"
SENSITIVITY_FILE = RESULTS_DIR / "plateau_window_sensitivity_note.md"
MANIFEST_FILE = RESULTS_DIR / "plateau_profile_artifact_manifest.md"

EXPECTED_OUTPUTS = (
    PNG_FILE,
    PDF_FILE,
    CHOICE_FILE,
    CAPTION_FILE,
    NOTE_FILE,
    SENSITIVITY_FILE,
    MANIFEST_FILE,
)


def read_json(path: Path) -> dict:
    with path.open("r", encoding="utf-8") as handle:
        return json.load(handle)


def read_csv_rows(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def get_row(rows: Iterable[dict[str, str]], stack_id: str) -> dict[str, str]:
    for row in rows:
        if row.get("stack_id") == stack_id:
            return row
    raise FileNotFoundError(f"Could not find stack_id={stack_id!r} in saved CSV rows.")


def sci_text(value: float, digits: int = 2) -> str:
    if value == 0:
        return "0"
    exponent = int(np.floor(np.log10(abs(value))))
    mantissa = value / (10 ** exponent)
    return f"{mantissa:.{digits}f} x 10^{exponent}"


def latex_sci(value: float, digits: int = 2) -> str:
    if value == 0:
        return "0"
    exponent = int(np.floor(np.log10(abs(value))))
    mantissa = value / (10 ** exponent)
    return rf"{mantissa:.{digits}f}\times10^{{{exponent}}}"


def markdown_table(rows: list[tuple[str, float, int]]) -> str:
    header = "| Window (arcmin) | Saved-profile-only mean `A_theta` | Plateau bins |\n|---|---:|---:|"
    body = [
        f"| `{label}` | `{value:+.6e}` | `{count}` |"
        for label, value, count in rows
    ]
    return "\n".join([header, *body])


def ensure_inputs() -> None:
    required = (STACK_FILE, PLATEAU_FILE, STACK_DEF_FILE, ACTIVATION_FILE)
    missing = [path for path in required if not path.exists()]
    if missing:
        formatted = "\n".join(str(path) for path in missing)
        raise FileNotFoundError(f"Missing required saved downstream inputs:\n{formatted}")


def write_text(path: Path, content: str) -> None:
    cleaned = textwrap.dedent(content).strip() + "\n"
    path.write_text(cleaned, encoding="utf-8")


def short_circuit_ready() -> bool:
    return all(path.exists() and path.stat().st_size > 0 for path in EXPECTED_OUTPUTS)


def main() -> int:
    parser = argparse.ArgumentParser(description="Generate the representative plateau-profile figure from saved outputs.")
    parser.add_argument("--force", action="store_true", help="Regenerate artifacts even if they already exist.")
    args = parser.parse_args()

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    ensure_inputs()

    if short_circuit_ready() and not args.force:
        print("All expected artifacts already exist; short-circuiting cleanly.")
        for path in EXPECTED_OUTPUTS:
            print(f"  OK  {path.relative_to(ROOT)}")
        return 0

    stack = read_json(STACK_FILE)
    plateau_row = get_row(read_csv_rows(PLATEAU_FILE), SELECTED_STACK_ID)
    stack_def_row = get_row(read_csv_rows(STACK_DEF_FILE), SELECTED_STACK_ID)
    activation = read_json(ACTIVATION_FILE)

    theta = np.asarray(stack["theta_mids_arcmin"], dtype=float)
    gamma_t = np.asarray(stack["gamma_t"], dtype=float)
    plateau_mask = (theta >= PLATEAU_MIN) & (theta <= PLATEAU_MAX) & np.isfinite(gamma_t)
    if plateau_mask.sum() < 2:
        raise ValueError("Saved profile does not contain enough plateau bins for the locked window.")

    a_theta = float(stack["A_theta"])
    ci_low = float(stack["A_theta_CI_low"])
    ci_high = float(stack["A_theta_CI_high"])
    saved_mean = float(np.mean(gamma_t[plateau_mask]))
    if not np.isclose(a_theta, saved_mean, atol=1e-12):
        raise ValueError(
            f"Saved A_theta {a_theta:+.12e} does not match plateau-window mean {saved_mean:+.12e}."
        )

    sensitivity_windows = [
        ("5.0-30.0", 5.0, 30.0),
        ("5.0-20.0", 5.0, 20.0),
        ("6.5-30.0", 6.5, 30.0),
    ]
    sensitivity_rows: list[tuple[str, float, int]] = []
    for label, lo, hi in sensitivity_windows:
        mask = (theta >= lo) & (theta <= hi) & np.isfinite(gamma_t)
        sensitivity_rows.append((label, float(np.mean(gamma_t[mask])), int(mask.sum())))

    plt.rcParams.update(
        {
            "font.family": "DejaVu Serif",
            "font.size": 11,
            "axes.titlesize": 13,
            "axes.labelsize": 12,
            "legend.fontsize": 10,
            "xtick.labelsize": 10,
            "ytick.labelsize": 10,
        }
    )

    fig, ax = plt.subplots(figsize=(8.2, 5.6))
    ax.set_xscale("log")
    ax.axvspan(PLATEAU_MIN, PLATEAU_MAX, color="#e9d8a6", alpha=0.28, label="Accepted plateau window")
    ax.fill_between(
        np.array([PLATEAU_MIN, PLATEAU_MAX]),
        np.array([ci_low, ci_low]),
        np.array([ci_high, ci_high]),
        color="#0a9396",
        alpha=0.16,
        label=r"Saved $A_\theta$ 16-84% CI",
        zorder=1,
    )
    ax.hlines(
        a_theta,
        xmin=PLATEAU_MIN,
        xmax=PLATEAU_MAX,
        colors="#005f73",
        linewidth=2.2,
        label=r"Saved plateau amplitude $A_\theta$",
        zorder=2,
    )
    ax.plot(theta, gamma_t, color="#6c757d", linewidth=1.5, zorder=3)
    ax.scatter(
        theta[~plateau_mask],
        gamma_t[~plateau_mask],
        s=42,
        facecolor="white",
        edgecolor="#6c757d",
        linewidth=1.2,
        zorder=4,
        label=r"Saved $\gamma_t(\theta)$ bins",
    )
    ax.scatter(
        theta[plateau_mask],
        gamma_t[plateau_mask],
        s=58,
        facecolor="#005f73",
        edgecolor="white",
        linewidth=0.9,
        zorder=5,
    )

    ax.set_xlim(0.5, 30.0)
    y_pad = 0.08 * (gamma_t.max() - gamma_t.min())
    ax.set_ylim(gamma_t.min() - y_pad, gamma_t.max() + y_pad)
    ax.grid(True, which="major", color="#d9d9d9", linewidth=0.7, alpha=0.8)
    ax.grid(True, which="minor", axis="x", color="#efefef", linewidth=0.5, alpha=0.7)
    ax.set_xlabel(r"$\theta$ [arcmin]")
    ax.set_ylabel(r"Saved $\gamma_t(\theta)$")
    ax.set_title("Representative Saved Shear Profile and Plateau Window")

    stack_box = "\n".join(
        [
            "Harmonized DES Y3 sextile stack",
            r"$\log M_*/M_\odot = 10.5$-$10.8$",
            r"$R_G = 4.8$-$6.4$ kpc",
            r"$n_{\rm lenses} = 3{,}663{,}028$",
            rf"$A_\theta = {latex_sci(a_theta)}$",
        ]
    )
    ax.text(
        0.03,
        0.97,
        stack_box,
        transform=ax.transAxes,
        ha="left",
        va="top",
        bbox={"boxstyle": "round,pad=0.35", "facecolor": "white", "edgecolor": "#c9c9c9", "alpha": 0.92},
    )

    ax.annotate(
        "Saved plateau points",
        xy=(theta[plateau_mask][1], gamma_t[plateau_mask][1]),
        xytext=(7.6, -1.85e-4),
        arrowprops={"arrowstyle": "->", "color": "#495057", "lw": 0.9},
        fontsize=10,
        color="#343a40",
    )
    ax.annotate(
        r"Saved $A_\theta$",
        xy=(9.5, a_theta),
        xytext=(12.6, a_theta + 1.2e-5),
        arrowprops={"arrowstyle": "->", "color": "#005f73", "lw": 0.9},
        fontsize=10,
        color="#005f73",
    )

    legend = ax.legend(loc="lower right", frameon=True, framealpha=0.95)
    legend.get_frame().set_edgecolor("#d0d0d0")
    fig.tight_layout(rect=(0, 0.1, 1, 1))
    fig.text(
        0.013,
        0.028,
        "Per-bin error bars were not preserved in the saved checkpoint JSON; the band shows the saved 16-84% interval on A_theta only.",
        ha="left",
        va="bottom",
        fontsize=8.8,
        color="#4f4f4f",
    )

    fig.savefig(PNG_FILE, dpi=240)
    fig.savefig(PDF_FILE)
    plt.close(fig)

    choice_md = f"""
    # Representative Stack Choice

    ## Chosen Stack

    - Stack ID: `{stack["stack_id"]}`
    - Data family: harmonized DES Y3 sextile analysis
    - Saved profile checkpoint: `{STACK_FILE.relative_to(ROOT)}`
    - Matching plateau row: `{PLATEAU_FILE.relative_to(ROOT)}`
    - Matching stack-definition row: `{STACK_DEF_FILE.relative_to(ROOT)}`

    ## Why This Stack

    - It is part of the foregrounded harmonized DES sextile run described in the latest DES handoff.
    - It sits near the frozen seam scale used in the saved activation summaries: the saved stack-definition row has `R_G = {stack_def_row["R_G_bin"]}` with `R_G_mid = {float(stack_def_row["R_G_mid"]):.3f}` kpc, so it is close to the frozen `R_seam = 5.0` kpc story rather than an extreme late-sextile endpoint.
    - The saved profile already includes the full `theta_mids_arcmin` and `gamma_t` arrays, and the matching plateau table and activation summary are present beside it.
    - Its plateau is visually legible but not selected for maximal amplitude: `A_theta = {a_theta:+.6e}` with saved plateau scatter `rmse_flat = {float(stack["rmse_flat"]):.6e}`.

    ## Why Not The Root DR5-Selected Main Analysis

    - The root workspace does preserve DR5-selected plateau summaries, but the surviving DR5 per-stack JSON files are summary-only and do not retain the saved `gamma_t(theta)` arrays needed for this figure.
    - Using the harmonized DES handoff is therefore the lightest complete downstream-only route available without rerunning the lensing pipeline.
    """

    caption_md = f"""
    # Caption Draft

    Representative saved stacked tangential-shear profile for the harmonized DES Y3 mid-mass sextile-4 stack (`{stack["stack_id"]}`; `{stack["R_G_bin"]}` kpc, `{stack["n_lenses"]:,}` lenses). The shaded band marks the accepted saved plateau window (`5`-`30` arcmin) used to define the manuscript quantity `A_theta`. The horizontal line shows the saved plateau amplitude, `A_theta = {a_theta:+.6e}`, and the darker band shows the saved `16`-`84` per cent interval from the checkpoint bootstrap. Profile points are the saved `gamma_t(theta)` values from the checkpoint JSON; per-bin uncertainty bars were not preserved in the saved downstream artifact. This panel is an illustration from preserved outputs only and does not involve any lensing rerun or restacking.
    """

    note_md = f"""
    # One-Paragraph Note

    To make `A_theta` concrete without touching the pipeline, I used the saved harmonized DES Y3 stack `{stack["stack_id"]}` (`R_G = {stack["R_G_bin"]}` kpc; `{stack["n_lenses"]:,}` lenses), because the root DR5-selected paper outputs preserve plateau summaries but not a full saved `gamma_t(theta)` profile. In the figure, the shaded `5`-`30` arcmin window is exactly the saved plateau-extraction interval used by the preserved DES script, and `A_theta` is simply the mean of the plotted saved profile values inside that window, matching the saved checkpoint value `A_theta = {a_theta:+.6e}`. The panel is therefore a transparency illustration built entirely from saved downstream outputs rather than a new science measurement. A light saved-profile-only sensitivity note was also feasible, since nearby plateau windows on the same preserved profile keep the amplitude negative and of similar order.
    """

    sensitivity_md = (
        "# Plateau Window Sensitivity Note\n\n"
        f"This mini-check uses the same saved `{stack['stack_id']}` profile only. No raw catalogues, restacking, or lensing rerun were used.\n\n"
        "The locked saved plateau window is `5.0`-`30.0` arcmin, which reproduces the checkpoint value exactly:\n\n"
        f"{markdown_table(sensitivity_rows)}\n\n"
        "Interpretation:\n\n"
        "- Nearby reasonable windows on the same saved profile keep the plateau amplitude negative and within the same order of magnitude.\n"
        "- The exact numerical value shifts modestly, as expected for a short saved profile with only a handful of plateau bins.\n"
        "- This note is presentation-only and should not be framed as a new robustness analysis beyond the preserved downstream checkpoint.\n"
    )

    manifest_md = f"""
    # Plateau Profile Artifact Manifest

    ## Inputs Used

    - `{STACK_FILE.relative_to(ROOT)}`
    - `{PLATEAU_FILE.relative_to(ROOT)}`
    - `{STACK_DEF_FILE.relative_to(ROOT)}`
    - `{ACTIVATION_FILE.relative_to(ROOT)}`

    ## Derived Outputs

    - `{PNG_FILE.relative_to(ROOT)}`
    - `{PDF_FILE.relative_to(ROOT)}`
    - `{CHOICE_FILE.relative_to(ROOT)}`
    - `{CAPTION_FILE.relative_to(ROOT)}`
    - `{NOTE_FILE.relative_to(ROOT)}`
    - `{SENSITIVITY_FILE.relative_to(ROOT)}`
    - `{MANIFEST_FILE.relative_to(ROOT)}`

    ## Cross-Checks

    - Saved stack ID: `{stack["stack_id"]}`
    - Saved plateau row found: yes
    - Saved stack-definition row found: yes
    - Plateau window used for the figure: `{PLATEAU_MIN:.1f}`-`{PLATEAU_MAX:.1f}` arcmin
    - Mean of saved plateau bins: `{saved_mean:+.12e}`
    - Saved checkpoint `A_theta`: `{a_theta:+.12e}`
    - Frozen seam in activation summary: `R_seam = {activation["parameter_sets"]["frozen_kids"]["R_seam"]}`, `eta = {activation["parameter_sets"]["frozen_kids"]["eta"]}`
    """

    write_text(CHOICE_FILE, choice_md)
    write_text(CAPTION_FILE, caption_md)
    write_text(NOTE_FILE, note_md)
    write_text(SENSITIVITY_FILE, sensitivity_md)
    write_text(MANIFEST_FILE, manifest_md)

    print("Generated plateau-profile figure artifacts:")
    for path in EXPECTED_OUTPUTS:
        print(f"  WROTE  {path.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
