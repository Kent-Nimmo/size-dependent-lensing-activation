# KiDS-DR5 Cross-Match Manifest

## Inputs
- KiDS lens catalogue: `C:\Users\kent\BeastFlow\dark_matter_papers\prediction_T3_lensing_Codex\data\lens_catalogue_kids.fits`
- DR5 lens catalogue: `C:\Users\kent\BeastFlow\dark_matter_papers\prediction_T3_lensing_Codex\data\lens_catalogue_dr5.fits`
- Output directory: `C:\Users\kent\BeastFlow\dark_matter_papers\prediction_T3_lensing_Codex\results`
- Figures directory: `C:\Users\kent\BeastFlow\dark_matter_papers\prediction_T3_lensing_Codex\manuscript\figures`

## Columns Used
- KiDS: `LENS_ID`, `RA`, `DEC`, `Z_LENS`, `LOG_MSTAR`, `R_G_KPC`
- DR5: `LENS_ID`, `RA`, `DEC`, `Z_LENS`, `LOG_MSTAR`, `LOG_MSTAR_BEST`, `A_WORLD`, `B_WORLD`

## Size Definitions
- KiDS size: `R_G_KPC` carried directly from the exported lens catalogue.
- DR5 size: `R_G_kpc = radians(sqrt(A_WORLD * B_WORLD)) * D_A(z)` using `Planck15`.

## Matching
- Primary radius: `1.0` arcsec
- Sensitivity radii: `0.5, 1.0, 2.0` arcsec
- Unique-good match: exactly one counterpart within radius on both sides.

## Stratification
- Primary mass-bin reference: `KiDS LOG_MSTAR`
- Mass bins: `[[10.2, 10.5], [10.5, 10.8], [10.8, 11.1]]`

## Environment
- Python: `3.11.9`
- Platform: `Windows-10-10.0.26200-SP0`
- numpy/pandas/astropy/scipy/matplotlib/pyarrow:
  `1.26.3`, `2.1.4`, `5.3.4`, `1.11.4`, `3.8.4`, `23.0.1`

## Seeds
- No random seeds are used in the cross-match or descriptive statistics.
