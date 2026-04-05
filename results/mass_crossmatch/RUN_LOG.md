# Mass Cross-Match Run Log

## 2026-04-03
- Created the `codex_runs/mass_crossmatch/` resume-safe workspace.
- Verified that no prior `mass_crossmatch` state files existed, so this run starts from Step 1.
- Confirmed the frozen matched catalogue already exists at `results/kids_dr5_crossmatch_unique_matches.parquet`.
- Confirmed the paper mass-bin edges as `[10.2, 10.5)`, `[10.5, 10.8)`, `[10.8, 11.1)`.
- Locked the primary size thresholds at `6.5 kpc` and `5.5 kpc`.
- Chose `dr5_LOG_MSTAR_BEST` as the primary DR5 stellar-mass field for this extension because the paper-side DR5 run logs record `mass=LOG_MSTAR_BEST`; the older matched-parquet `dr5_mass_bin_primary` label is treated as legacy provenance only.
- Added the downstream analysis runner at `codex_runs/mass_crossmatch/results/code/run_mass_crossmatch_analysis.py`.
- Generated the required tables, figures, narrative notes, and checkpoint metrics under `codex_runs/mass_crossmatch/results/`.
- Verified the output inventory and recorded the final interpretation as mixed size-plus-mass switching, with stellar-mass-bin reassignment judged material and worth a manuscript paragraph.
