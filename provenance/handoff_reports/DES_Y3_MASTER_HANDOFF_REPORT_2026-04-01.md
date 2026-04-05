# DES Y3 Master Handoff Report

## Purpose

This handoff pack contains the final DES Y3 rerun materials after the corrected official-source DES run was frozen and a narrow harmonized lens-size rerun was completed.

It is organized so the next chat can review:
- the frozen official-source half-light DES result
- the new harmonized `sof_cm_t` DES result
- the exact engineering changes and validation steps used to get there
- the comparison needed to decide which DES result should be foregrounded in the paper

## Bottom Line

- The harmonized-size rerun completed successfully.
- The source side stayed fixed to the corrected official DES Y3 weak-lensing sample and total metacal response treatment.
- Only the DES lens size definition changed for the rerun.
- The harmonized run is publication-safe on the source side and publication-safe on the lens side as a pre-declared single-proxy rerun.
- The harmonized run should replace the half-light run as the main DES cross-survey result.
- The frozen half-light run should still be kept and reported as the survey-native DES sensitivity result.

## Final Science Results

### Frozen Half-Light DES Run

- Size definition: `r_half_kpc`
- Frozen KiDS primary result: `ΔAIC = +24.80`, `ΔAICc = +9.94`
- Frozen `d_m` sign pattern: `(+,+,-)`
- Best grid point: `R_seam = 3.0`, `eta = -0.25`, `ΔAIC = +26.40`, `ΔAICc = +11.54`
- Bootstrap `p = 0.2101`

### Harmonized DES Run

- Size definition:
  `R_G_harmonized_kpc = sqrt(sof_cm_t) * D_A(z_mean_sof) * (pi / 180 / 3600)`
- Frozen KiDS primary result: `ΔAIC = -1.27`, `ΔAICc = -16.13`
- Frozen `d_m` sign pattern: `(-,+,+)`
- Quantile/original KiDS families: `ΔAIC = +16.52`, `ΔAICc = +1.65`
- Best grid point: `R_seam = 4.5`, `eta = -0.25`, `ΔAIC = +20.38`, `ΔAICc = +5.52`
- Best-grid `d_m` sign pattern: `(+,+,+)`
- Bootstrap `p = 0.2504`

## What I Did

### 1. Froze the corrected official-source DES run

- Created a dedicated frozen folder for the completed official-source / half-light result.
- Copied the final result JSON/CSVs, all 18 stack checkpoints, logs, script snapshots, watchdog log, lens summary, stack definition, and hashes into that freeze.
- Wrote a freeze report stating clearly that this run is scientifically meaningful but is not the preferred cross-survey confirmatory result because of the DES half-light threshold-degeneracy issue.

### 2. Kept the corrected source side fixed

- Did not rebuild the DES source definition for the harmonized rerun.
- Reused the already-corrected official DES weak-lensing science sample.
- Reused the total metacal response treatment.
- Reused the cleaned TreeCorr source HDF5 and the TreeCorr source patch cache from the completed official run.

Source provenance kept fixed:
- Source group: `catalog/unsheared`
- Official selected source rows: `100,204,026`
- `R_gamma = diag(0.7086199763, 0.7098185113)`
- `R_s = diag(0.0088882308, 0.0094166135)`
- `R_total = diag(0.7175867953, 0.7192731354)`

### 3. Patched the WSL TreeCorr script for a narrow lens-side rerun

Live script patched:
- `\\wsl.localhost\Ubuntu-22.04\home\kent-nimmo\work\prediction_T3_lensing_Codex_wsl\scripts\cc_des_y3_activation_test.py`

Key code changes:
- Added `--des-size-mode` with a `harmonized_cmt` option.
- Added `--reuse-treecorr-results-dir` so the harmonized rerun could reuse the official source summary/HDF5 instead of rebuilding it.
- Added `--treecorr-patch-centers` so the rerun could reuse the established patch-center geometry.
- Added a harmonized DES size conversion helper:
  `sqrt(sof_cm_t)` in arcsec, then converted to physical kpc with `D_A(z_mean_sof)`.
- Added lens summary / stack-definition / size-quantile outputs for the new size mode.
- Added the harmonized threshold diagnostic CSV and Markdown report.
- Fixed the TreeCorr cross-correlation patch issue by constructing lens catalogs with the shared patch-center definition when correlating against the file-backed low-memory source patches.

### 4. Verified the harmonized size choice before the full rerun

- Confirmed from the live DES lens file that `r_half_arcsec = sqrt(sof_cm_t / 2)` to machine precision on a large sample.
- Chose one primary harmonized size definition only:
  `sqrt(sof_cm_t)`, not a tuned family of variants.
- Wrote the explicit formula and logic into the harmonized size note.

### 5. Ran a harmonized smoke validation

- Ran a TreeCorr harmonized smoke using:
  - the reused official source HDF5
  - the reused source patch cache
  - the reused patch centers
  - harmonized DES stacks
  - `--max-lenses-per-stack 100`
- Verified:
  - stack construction
  - threshold diagnostic creation
  - TreeCorr measurement
  - checkpoint writing
  - plateau CSV output

### 6. Ran a first real full-stack production check

- Ran one real full harmonized production stack in the actual production base with:
  - `--stack-mod 18 --stack-rem 0 --measure-only`
- This wrote the first full-scale checkpoint and verified the harmonized production base before launching the full 18-stack run.
- Stack 1 full correlation time in production base: `209.1 s`

### 7. Launched and completed the full harmonized production run

Launcher script snapshot:
- `harmonized/scripts/run_des_y3_treecorr_harmonized_prod.sh`

Important run behavior:
- WSL + TreeCorr path only
- official source side reused
- harmonized DES lens size mode
- `CUDA_VISIBLE_DEVICES=1` and `--gpu-ids 1` were set because the other project was using GPU 0
- TreeCorr correlation path itself is CPU-dominant, so GPU choice mainly ensured we did not collide with the other project’s GPU assumptions

Final harmonized status:
- `stage = complete`
- `stack_index = 18`
- `total_stacks = 18`
- final status JSON saved
- all 18 stack JSON checkpoints saved

## Threshold Diagnostic Result

The harmonized proxy reduced the previous half-light degeneracy enough that the frozen seams now discriminate across the DES sextiles:

- `R_seam = 5.0`, `eta = 0.0` -> `000011`
- `R_seam = 6.5`, `eta = 0.1` -> `000001`
- `R_seam = 7.0`, `eta = 0.0` -> `000001`

Interpretation:
- This is better than the half-light situation.
- It is still a simple late-sextile split, not a strongly graded mass-dependent threshold structure.

## Recommendation For The Paper

- Foreground the harmonized DES run as the main DES cross-survey comparison result.
- Keep the frozen half-light DES run as the survey-native sensitivity result.
- Report both.
- Be explicit that the harmonized run does not deliver a frozen-parameter DES confirmation:
  the frozen KiDS primary test is `ΔAIC = -1.27`.

## Important Files In This Pack

Main harmonized outputs:
- `harmonized/results/des_y3_activation_test.json`
- `harmonized/results/des_y3_plateau.csv`
- `harmonized/results/des_y3_scan.csv`
- `harmonized/results/des_y3_run_status_treecorr_harmonized_prod.json`
- `harmonized/reports/DES_Y3_HARMONIZED_RUN_REPORT_2026-04-01.md`
- `harmonized/reports/DES_Y3_HALFLIGHT_VS_HARMONIZED_COMPARISON.md`

Frozen reference outputs:
- `frozen_half_light/results/des_y3_activation_test.json`
- `frozen_half_light/results/des_y3_plateau.csv`
- `frozen_half_light/results/des_y3_scan.csv`
- `frozen_half_light/reports/DES_Y3_OFFICIAL_HALFLIGHT_FREEZE_REPORT.md`

Engineering history:
- `engineering_history/DES_Y3_HANDOFF_REPORT.md`
- `engineering_history/DES_Y3_PUBLICATION_SAFETY_AUDIT_2026-03-31.md`
- `engineering_history/DES_Y3_RUN_PATCH_REPORT_2026-03-31.md`
- `engineering_history/DES_Y3_WINDOWS_RUN_REPORT_2026-03-31.md`

## Large Reused Artifacts Not Duplicated Into This Pack

These were intentionally reused rather than copied because they are multi-GB caches:

- Cleaned official TreeCorr source HDF5:
  `\\wsl.localhost\Ubuntu-22.04\home\kent-nimmo\work\des_y3_treecorr_official_prod\results\treecorr\des_y3_treecorr_sources_clean_official.hdf5`
- TreeCorr source patch cache:
  `\\wsl.localhost\Ubuntu-22.04\home\kent-nimmo\work\des_y3_treecorr_official_prod\results\treecorr_source_patches_n64`

This pack does include the smaller provenance files that describe and anchor those reused artifacts:
- `harmonized/results/treecorr/des_y3_treecorr_sources_official_summary.json`
- `harmonized/results/treecorr/lens_patch_centers_n64.hdf5`
