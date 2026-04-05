# DES Y3 Handoff Manifest

## Root

- `DES_Y3_MASTER_HANDOFF_REPORT_2026-04-01.md`
  Top-level narrative report with the full workflow, decisions, fixes, and result summary.

- `DES_Y3_HANDOFF_MANIFEST_2026-04-01.md`
  This manifest.

## Harmonized

- `harmonized/results/des_y3_activation_test.json`
  Final harmonized activation-model output.

- `harmonized/results/des_y3_plateau.csv`
  18-stack plateau amplitudes for the harmonized run.

- `harmonized/results/des_y3_scan.csv`
  Full 231-point grid scan for the harmonized run.

- `harmonized/results/des_y3_run_status_treecorr_harmonized_prod.json`
  Final harmonized run status file.

- `harmonized/results/des_y3_lens_summary.json`
  Harmonized lens cutflow and size-definition metadata.

- `harmonized/results/des_y3_stack_definition.csv`
- `harmonized/results/des_y3_stack_definition.json`
  Harmonized 18-stack definitions.

- `harmonized/results/des_y3_size_distribution_quantiles.csv`
  Harmonized size-quantile diagnostics.

- `harmonized/results/des_y3_stacks/*.json`
  All 18 harmonized stack checkpoints.

- `harmonized/results/treecorr/des_y3_treecorr_sources_official_summary.json`
  Official source-sample summary reused by the harmonized run.

- `harmonized/results/treecorr/lens_patch_centers_n64.hdf5`
  Patch-center artifact reused by the harmonized run.

- `harmonized/reports/DES_Y3_CM_T_HARMONIZED_SIZE_NOTE.md`
  Exact harmonized size formula and rationale.

- `harmonized/reports/DES_Y3_HARMONIZED_RUN_REPORT_2026-04-01.md`
  Harmonized run report.

- `harmonized/reports/DES_Y3_HARMONIZED_THRESHOLD_DIAGNOSTIC.csv`
- `harmonized/reports/DES_Y3_HARMONIZED_THRESHOLD_DIAGNOSTIC.md`
  Frozen-threshold diagnostic on harmonized stacks.

- `harmonized/reports/DES_Y3_HALFLIGHT_VS_HARMONIZED_COMPARISON.md`
  Side-by-side science comparison.

- `harmonized/logs/fullstack0_measure_only.log`
- `harmonized/logs/fullstack0_measure_only.err`
  First real full-stack production validation pass.

- `harmonized/logs/wsl_des_y3_treecorr_harmonized_prod.out`
- `harmonized/logs/wsl_des_y3_treecorr_harmonized_prod.err`
  Full harmonized production stdout/stderr.

- `harmonized/scripts/cc_des_y3_activation_test.py`
  Script snapshot used for the harmonized rerun.

- `harmonized/scripts/run_des_y3_treecorr_harmonized_prod.sh`
  Harmonized production launcher snapshot.

- `harmonized/scripts/monitor_des_y3_wsl.py`
  Watchdog/monitor snapshot.

- `harmonized/hashes/SHA256SUMS.txt`
  SHA-256 hashes for the main harmonized science outputs and script snapshots.

## Frozen Half-Light

- `frozen_half_light/results/des_y3_activation_test.json`
- `frozen_half_light/results/des_y3_plateau.csv`
- `frozen_half_light/results/des_y3_scan.csv`
- `frozen_half_light/results/des_y3_run_status_treecorr_official_prod.json`
  Frozen corrected official-source / half-light DES outputs.

- `frozen_half_light/results/des_y3_lens_summary.json`
- `frozen_half_light/results/des_y3_stack_definition.csv`
- `frozen_half_light/results/des_y3_stack_definition.json`
- `frozen_half_light/results/des_y3_size_distribution_quantiles.csv`
  Frozen half-light lens and stack metadata.

- `frozen_half_light/results/des_y3_stacks/*.json`
  All 18 frozen half-light stack checkpoints.

- `frozen_half_light/reports/DES_Y3_OFFICIAL_HALFLIGHT_FREEZE_REPORT.md`
  Freeze memo for the completed half-light run.

- `frozen_half_light/logs/watchdog.log`
- `frozen_half_light/logs/wsl_des_y3_treecorr_official_prod.out`
- `frozen_half_light/logs/wsl_des_y3_treecorr_official_prod.err`
  Frozen run logs.

- `frozen_half_light/scripts/*`
  Script snapshots from the frozen half-light run.

- `frozen_half_light/hashes/SHA256SUMS.txt`
  SHA-256 hashes for the frozen reference artifacts.

## Engineering History

- `engineering_history/DES_Y3_HANDOFF_REPORT.md`
  Original handoff context.

- `engineering_history/DES_Y3_PUBLICATION_SAFETY_AUDIT_2026-03-31.md`
  Audit that identified the invalid 391M-source run and forced the corrected official-source rebuild.

- `engineering_history/DES_Y3_RUN_PATCH_REPORT_2026-03-31.md`
  Earlier run patch notes.

- `engineering_history/DES_Y3_WINDOWS_RUN_REPORT_2026-03-31.md`
  Windows-path engineering record.

## Omitted Large Reused Caches

These are not duplicated into this pack:

- `\\wsl.localhost\Ubuntu-22.04\home\kent-nimmo\work\des_y3_treecorr_official_prod\results\treecorr\des_y3_treecorr_sources_clean_official.hdf5`
- `\\wsl.localhost\Ubuntu-22.04\home\kent-nimmo\work\des_y3_treecorr_official_prod\results\treecorr_source_patches_n64`

They were reused unchanged by the harmonized rerun, and the summary/provenance files needed to understand them are included above.
