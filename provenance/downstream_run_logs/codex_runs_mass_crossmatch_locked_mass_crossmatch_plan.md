# Locked Mass Cross-Match Plan

## Exact matched input
- Primary matched catalogue:
  `C:\Users\kent\BeastFlow\dark_matter_papers\prediction_T3_lensing_Codex\results\kids_dr5_crossmatch_unique_matches.parquet`
- Input rationale:
  This is the existing unique one-to-one KiDS-DR5 matched catalogue produced inside the current paper workspace and already used for the saved cross-match interpretation files.

## Exact column mapping
- Match identifier:
  `kids_LENS_ID` + `dr5_LENS_ID`
- Separation:
  `sep_arcsec`
- KiDS size:
  `kids_R_G_KPC`
- DR5 size:
  `dr5_R_G_KPC`
- KiDS stellar mass:
  `kids_LOG_MSTAR`
- DR5 stellar mass:
  `dr5_LOG_MSTAR_BEST`
- Optional redshifts:
  `kids_Z_LENS`, `dr5_Z_LENS`

## Column-choice note
- The matched parquet also contains `dr5_LOG_MSTAR` and a legacy `dr5_mass_bin_primary` label.
- This extension does not use those legacy bin labels for the new switching counts.
- Reason:
  the saved DR5 run logs in `results/cc14_*stdout.log` record the paper-side DR5 mapping as `mass=LOG_MSTAR_BEST`, so the new mass-bin reassignment summary should follow that paper-side field.

## Exact stellar-mass bin boundaries
- `[10.2, 10.5)`
- `[10.5, 10.8)`
- `[10.8, 11.1)`
- Any DR5 `LOG_MSTAR_BEST` value outside those intervals is labeled `out_of_range`.

## Exact size-threshold values
- Primary threshold:
  `6.5 kpc`
- Sensitivity threshold:
  `5.5 kpc`

## Exact outputs to produce
- Tables:
  `results/tables/matched_mass_size_summary.csv`
  `results/tables/matched_mass_size_summary.md`
  `results/tables/mass_calibration_summary.csv`
  `results/tables/mass_calibration_summary.md`
  `results/tables/mass_bin_switch_summary.csv`
  `results/tables/mass_bin_switch_summary.md`
  `results/tables/size_mass_joint_switch_summary.csv`
  `results/tables/size_mass_joint_switch_summary.md`
  `results/tables/mass_switch_by_bin.csv`
  `results/tables/mass_switch_by_bin.md`
- Figures:
  `results/figures/fig_mass_kids_vs_dr5.png`
  `results/figures/fig_mass_delta_hist.png`
  `results/figures/fig_joint_switch_summary.png`
- Narrative files:
  `results/mass_crossmatch_summary.md`
  `results/mass_crossmatch_one_paragraph_note.md`
- Checkpoint:
  `results/checkpoints/mass_crossmatch_metrics.json`

## Exact interpretive question
- Is the KiDS-versus-DR5 catalogue-difference story in the matched sample mostly explained by size switching across the Milky-Way-scale seam, mostly by stellar-mass-bin reassignment, or by both together?

## Freeze rule
- Unless a real blocker appears, do not change this input choice, column mapping, binning, threshold set, or output list later in the run.
