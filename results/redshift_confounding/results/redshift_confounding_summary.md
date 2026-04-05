# Redshift confounding summary

## Descriptive diagnostics
- KiDS-selected overall mean-z association: Pearson r=0.679, Spearman rho=0.802, slope=0.018 redshift/kpc.
- DR5-selected overall mean-z association: Pearson r=-0.702, Spearman rho=-0.754, slope=-0.014 redshift/kpc.
- The saved figures show smooth stack-level redshift drifts rather than a clean redshift feature centered on the shared 5.5-6.5 kpc band.

## Restrained nuisance fits
- KiDS linear plus z: delta AIC=-39.598, delta AICc=-36.034, c_z=0.005 +/- 0.000.
- DR5 linear plus z: delta AIC=-19.045, delta AICc=-15.481, c_z=0.002 +/- 0.000.
- KiDS frozen activation plus z: delta AIC=-6.996, delta AICc=1.932.
- DR5 frozen activation plus z: delta AIC=-2.388, delta AICc=6.541.

## Interpretation
- Redshift trends are present, but they do not track the observed transition pattern cleanly and the one-term nuisance fit does not absorb the signal on its own.
- The safest use is a short methods/discussion note stating that a shared-redshift nuisance term was checked and did not overturn the size-linked pattern.
