# Mass Cross-Match Summary

## Inputs
- Frozen matched catalogue: `results/kids_dr5_crossmatch_unique_matches.parquet`
- KiDS size field: `kids_R_G_KPC`
- DR5 size field: `dr5_R_G_KPC`
- KiDS mass field: `kids_LOG_MSTAR`
- DR5 mass field: `dr5_LOG_MSTAR_BEST`

## Headline numbers
- Matched objects analyzed: `315,659`
- Mean stellar-mass offset (DR5 - KiDS): `0.121` dex
- Median stellar-mass offset (DR5 - KiDS): `0.111` dex
- Pearson mass correlation: `0.728`
- Spearman mass correlation: `0.746`
- Mass-bin switch fraction: `47.897%`
- DR5 out-of-range fraction under the paper bins: `6.273%`
- Mean size offset (DR5 - KiDS): `0.805` kpc
- Median size offset (DR5 - KiDS): `0.746` kpc
- Total size-switch fraction at `6.5 kpc`: `15.323%`
- Total size-switch fraction at `5.5 kpc`: `22.242%`

## Size-versus-mass switching
At the primary `6.5 kpc` threshold:
- neither switch: `44.780%` (`141,353`)
- size only: `7.322%` (`23,114`)
- mass only: `39.897%` (`125,938`)
- both: `8.000%` (`25,254`)

At the sensitivity `5.5 kpc` threshold:
- size only: `9.132%` (`28,827`)
- mass only: `34.788%` (`109,811`)
- both: `13.109%` (`41,381`)

## Interpretation
The matched-catalogue story is mixed rather than purely size-only. Size switching across the `6.5 kpc` seam is still present and directly relevant, but stellar-mass-bin reassignment is more common overall and about half of the `6.5 kpc` size switchers also change mass bin under the paper-side DR5 mass field. The cautious read is therefore that both size and mass-bin switching contribute materially, with size remaining the seam-specific mechanism and mass-bin reassignment too large to call negligible.
