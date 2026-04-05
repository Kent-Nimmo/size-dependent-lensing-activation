# Input Inventory

## Read First

- No prior `codex_runs/plateau_profile_figure/STATUS.md` or `RUN_LOG.md` existed before this run.

## Candidate Saved Inputs Found

### Root main-paper DR5-selected outputs

- `results/lensing_plateau__dr5.csv`
  - Saved plateau-amplitude table for the DR5-selected main analysis.
- `results/t3b_stack_x__dr5.csv`
  - Saved stack-level companion table used elsewhere in the manuscript workflow.
- `results/cc14_stacks/*.json`
  - Saved per-stack summaries with `A_theta`, CI bounds, `R_G_bin`, and `R_G_mid`.
  - These files do **not** preserve full saved `theta_mids_arcmin` and `gamma_t` arrays, so they are not sufficient by themselves for the requested representative profile figure.

### Root DES Y3 scratch outputs

- `results/des_y3_stacks/*.json`
  - Present, but only partial checkpoints in the root workspace.
  - Not used for the figure because complete downstream artifacts exist in the handoff packs.

### Final DES Y3 handoff

- `DES_Y3_FINAL_HANDOFF_2026-03-31/results/des_y3_stacks/*.json`
  - Complete saved stacked profiles with `theta_mids_arcmin` and `gamma_t`.
- `DES_Y3_FINAL_HANDOFF_2026-03-31/results/des_y3_plateau.csv`
  - Matching saved plateau table.
- `DES_Y3_FINAL_HANDOFF_2026-03-31/results/des_y3_scan.csv`
  - Saved grid-scan summary.
- `DES_Y3_FINAL_HANDOFF_2026-03-31/reports/DES_Y3_HANDOFF_REPORT.md`
  - Engineering/science report with the sextile framing.

### Harmonized DES Y3 handoff

- `DES_Y3_HARMONIZED_FINAL_HANDOFF_2026-04-01/harmonized/results/des_y3_stacks/*.json`
  - Complete saved stacked profiles with `theta_mids_arcmin` and `gamma_t`.
- `DES_Y3_HARMONIZED_FINAL_HANDOFF_2026-04-01/harmonized/results/des_y3_plateau.csv`
  - Matching saved plateau table with `A_theta` and saved CI bounds.
- `DES_Y3_HARMONIZED_FINAL_HANDOFF_2026-04-01/harmonized/results/des_y3_stack_definition.csv`
  - Saved sextile definitions and `R_G` bounds for each stack.
- `DES_Y3_HARMONIZED_FINAL_HANDOFF_2026-04-01/harmonized/results/des_y3_activation_test.json`
  - Saved seam-scale summaries and run metadata.
- `DES_Y3_HARMONIZED_FINAL_HANDOFF_2026-04-01/DES_Y3_MASTER_HANDOFF_REPORT_2026-04-01.md`
  - Latest report recommending the harmonized DES run as the foregrounded DES result.

## Plateau-Window Definition Check

- The saved harmonized DES scripts define the preserved plateau window as `5.0`-`30.0` arcmin.
- One older engineering report still says "bins 3-12"; this appears stale relative to the saved script that produced the preserved checkpoints.
- The figure will therefore follow the saved script/output definition: `5.0 <= theta <= 30.0` arcmin.

## Inventory Decision

- For a true representative profile plot, the harmonized DES Y3 handoff is the lightest complete downstream bundle available in the current workspace.
- The locked working inputs are the harmonized DES `des_y3_stacks`, `des_y3_plateau.csv`, `des_y3_stack_definition.csv`, and `des_y3_activation_test.json` files.
