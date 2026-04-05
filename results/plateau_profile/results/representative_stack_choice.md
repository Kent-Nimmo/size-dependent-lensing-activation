# Representative Stack Choice

## Chosen Stack

- Stack ID: `10.5–10.8__sextile4`
- Data family: harmonized DES Y3 sextile analysis
- Saved profile checkpoint: `DES_Y3_HARMONIZED_FINAL_HANDOFF_2026-04-01\harmonized\results\des_y3_stacks\10.5_10.8__sextile4.json`
- Matching plateau row: `DES_Y3_HARMONIZED_FINAL_HANDOFF_2026-04-01\harmonized\results\des_y3_plateau.csv`
- Matching stack-definition row: `DES_Y3_HARMONIZED_FINAL_HANDOFF_2026-04-01\harmonized\results\des_y3_stack_definition.csv`

## Why This Stack

- It is part of the foregrounded harmonized DES sextile run described in the latest DES handoff.
- It sits near the frozen seam scale used in the saved activation summaries: the saved stack-definition row has `R_G = 4.8–6.4` with `R_G_mid = 5.631` kpc, so it is close to the frozen `R_seam = 5.0` kpc story rather than an extreme late-sextile endpoint.
- The saved profile already includes the full `theta_mids_arcmin` and `gamma_t` arrays, and the matching plateau table and activation summary are present beside it.
- Its plateau is visually legible but not selected for maximal amplitude: `A_theta = -9.238949e-05` with saved plateau scatter `rmse_flat = 1.968609e-05`.

## Why Not The Root DR5-Selected Main Analysis

- The root workspace does preserve DR5-selected plateau summaries, but the surviving DR5 per-stack JSON files are summary-only and do not retain the saved `gamma_t(theta)` arrays needed for this figure.
- Using the harmonized DES handoff is therefore the lightest complete downstream-only route available without rerunning the lensing pipeline.
