# KiDS-DR5 Sign-Flip Interpretation

## Question

Does the direct KiDS-DR5 lens cross-match support the idea that the opposite fitted activation signs are caused mainly by catalogue-dependent size measurements rather than by the absence of a shared threshold-like signal?

## Short Answer

Yes, strongly, though not absolutely exclusively.

The cross-match shows that the same overlapping galaxies are assigned systematically larger sizes in DR5 than in KiDS, and that this shift is large enough to move a substantial fraction of matched objects across the physically relevant 6.5-7.0 kpc seam. The seam-crossing is highly directional in exactly the sense needed to flip the fitted activation sign while preserving the same approximate threshold scale.

## Main Evidence

1. The overlap is large enough to test the hypothesis directly.
   The 1.0-arcsec primary match yields 315,659 unique one-to-one matches, which is 75.0 per cent of the KiDS lens sample.

2. The size offset is systematic, not just noisy scatter.
   On the matched sample, DR5 sizes exceed KiDS sizes by a median 0.746 kpc, with a median fractional offset of 16.1 per cent. The correlation is still strong (Pearson r = 0.790, Spearman rho = 0.899), so this is a coherent calibration shift rather than random mismatch.

3. The offset is large enough to move galaxies across the seam.
   At 6.5 kpc, 15.3 per cent of matched galaxies switch sides of the threshold between catalogues. At 7.0 kpc, 11.6 per cent still switch sides.

4. The switching direction matches the observed sign reversal.
   At 6.5 kpc, 14.63 per cent move from KiDS-below to DR5-above, while only 0.69 per cent move the other way. At 7.0 kpc, the imbalance is 11.12 per cent versus 0.45 per cent. Those are directional ratios of about 21:1 and 25:1 respectively.

5. The switching is concentrated exactly where a threshold model is most sensitive.
   At 6.5 kpc, the switch fraction is 47.1 per cent for galaxies lying within 0.25 kpc of the seam in either catalogue, 36.5 per cent in the 0.25-0.5 kpc shell, and only 1.1 per cent once the minimum distance exceeds 1 kpc.

6. The effect is strongest where the fitted activation should care most.
   Using KiDS mass bins as the fixed reference, the 6.5-kpc switch fraction rises from 7.2 per cent in the lowest-mass bin to 26.3 per cent in the highest-mass bin.

## Interpretation

The cleanest reading is:

- KiDS and DR5 are detecting a threshold-like transition at essentially the same physical scale, around 6.5-7.0 kpc.
- The opposite fitted signs do not require the threshold itself to disappear in one catalogue.
- Instead, the direct cross-match shows that DR5 assigns many overlapping galaxies to the "above-threshold" side that KiDS assigns to the "below-threshold" side.
- That directional reassignment is exactly the mechanism needed to reverse the sign of the fitted activation term.

In other words, the cross-match strongly supports the sign-flip explanation: the disagreement is best explained by catalogue-level size calibration, not by one catalogue lacking the structural threshold-like effect.

## What Remains Unresolved

The cross-match does not prove that size measurement is the only difference between the two lens selections.

- The overlap is large but incomplete: 75.0 per cent of KiDS lenses have unique DR5 counterparts, which means the parent samples are not identical.
- The matched sample has only 53.2 per cent agreement in mass-bin assignment under the exported KiDS and DR5 stellar-mass columns, so catalogue-dependent mass estimates also contribute to sample differences.
- The cross-match is therefore strong evidence for the dominant sign-flip mechanism, but not a proof that every residual difference between KiDS and DR5 has been exhausted.

## Bottom Line

The sign-flip explanation is supported strongly enough to put in the main paper text:

"A sharp threshold-like size effect appears at essentially the same physical scale in the KiDS-selected and DR5-selected lens samples, while the opposite fitted sign is best explained by catalogue-dependent size measurement systematics that move matched galaxies across the seam."
