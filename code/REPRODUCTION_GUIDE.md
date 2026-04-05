# Reproduction Guide

This repository supports downstream audit and partial saved-output replay. It does not provide an end-to-end raw-data rerun path for the weak-lensing pipeline.

## What Can Be Reproduced From The Bundled Materials

- Inspection of the canonical manuscript source and figures.
- Inspection of the main fixed-bin and quantile result tables and JSON files.
- Threshold-versus-smooth family comparison from saved sextile outputs.
- Frozen validation summaries from saved sextile outputs.
- Redshift confounding summaries from saved outputs and supporting artifacts.
- Mass cross-match extension from the bundled unique-match parquet plus saved summaries.
- The representative plateau-profile figure from the saved source artifacts in `../results/plateau_profile/`.

## What This Repository Does Not Support End-To-End

- Rebuilding weak-lensing stacks from raw source catalogues.
- Recomputing plateau amplitudes from raw shear measurements.
- Re-running the full KiDS Legacy or DES Y3 measurement chains from scratch.

## Practical Reading And Replay Order

1. Read `../preregistration/PREREG_SUMMARY.md`.
2. Read `../manuscript/MANUSCRIPT_VERSION_NOTE.md`.
3. Use `../results/main_quantile_results/` for the primary manuscript-aligned outputs.
4. Use `../results/main_manuscript_results/` for the fixed-bin context files.
5. Use the per-check folders under `../results/` for downstream robustness material.
6. Use the scripts in `downstream_analysis_scripts/` only as saved-output entrypoints.

## Important Limits On The Script Copies

- Several older `t3b_*` scripts remain provenance snapshots and may retain references to earlier sibling workspaces.
- The downstream scripts are the clearest entrypoints for the follow-up analyses bundled in this public release.
- No script in this repository should be treated as an instruction to rerun the raw weak-lensing pipeline.
