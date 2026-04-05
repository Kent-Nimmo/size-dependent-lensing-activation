# Preregistration Summary

Primary preregistered object:

- The manuscript describes a preregistered test of size-dependent activation in galaxy-galaxy weak lensing at a Milky-Way-anchored scale.
- The preregistration froze the prediction, the 231-point `(R_seam, eta)` grid, the train/validate split, the decision rule, the swap-grid concept for systematics, and the planned use of KiDS Legacy as the mandatory primary source upgrade with DES Y3 and HSC as fallback validation datasets.

What this manuscript still treats as preregistered:

- The prediction itself.
- The activation-vs-null model family.
- The frozen 231-point grid.
- The train/validate logic and the protocol framing.

What is downstream follow-up or robustness-only:

- The later sextile/quantile rebinning that resolves the original `n ~ k` saturation.
- The downstream threshold-vs-smooth family comparison.
- The frozen validation write-up from saved sextile outputs.
- The redshift nuisance check.
- The mass cross-match extension.
- The representative saved-profile plateau figure built from saved DES handoff outputs.

How deviations are handled:

- The current manuscript already discloses deviations in its appendix, including pooled regression/AIC handling, bug correction, additional validation context, and quantile binning.
- This package does not add new deviations; it only records and packages the already-saved artifacts.
