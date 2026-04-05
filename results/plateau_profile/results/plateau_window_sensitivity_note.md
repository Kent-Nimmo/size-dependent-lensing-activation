# Plateau Window Sensitivity Note

This mini-check uses the same saved `10.5–10.8__sextile4` profile only. No raw catalogues, restacking, or lensing rerun were used.

The locked saved plateau window is `5.0`-`30.0` arcmin, which reproduces the checkpoint value exactly:

| Window (arcmin) | Saved-profile-only mean `A_theta` | Plateau bins |
|---|---:|---:|
| `5.0-30.0` | `-9.238949e-05` | `7` |
| `5.0-20.0` | `-9.756504e-05` | `6` |
| `6.5-30.0` | `-8.966404e-05` | `6` |

Interpretation:

- Nearby reasonable windows on the same saved profile keep the plateau amplitude negative and within the same order of magnitude.
- The exact numerical value shifts modestly, as expected for a short saved profile with only a handful of plateau bins.
- This note is presentation-only and should not be framed as a new robustness analysis beyond the preserved downstream checkpoint.
