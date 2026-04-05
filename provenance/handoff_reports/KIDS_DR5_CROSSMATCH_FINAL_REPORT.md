# KiDS-DR5 Cross-Match Final Report

## Scope

This task carried out the full KiDS-DR5 lens cross-match analysis requested in the package, generated publication-ready summary outputs and figures, and restructured the manuscript so the sextile/quantile analysis is the main empirical result while the original fixed-bin stage is retained only as preregistered stage-1 context.

No large shear-pipeline rerun was performed. This was a lens-catalogue comparison and manuscript-revision task built on the frozen lensing outputs already present in the repository.

## Inputs and Provenance

Primary frozen lens inputs:

- KiDS lens catalogue:
  `C:\Users\kent\BeastFlow\dark_matter_papers\prediction_T3_lensing_Codex\data\lens_catalogue_kids.fits`
- DR5 lens catalogue:
  `C:\Users\kent\BeastFlow\dark_matter_papers\prediction_T3_lensing_Codex\data\lens_catalogue_dr5.fits`

Columns used:

- KiDS: `LENS_ID`, `RA`, `DEC`, `Z_LENS`, `LOG_MSTAR`, `R_G_KPC`
- DR5: `LENS_ID`, `RA`, `DEC`, `Z_LENS`, `LOG_MSTAR`, `LOG_MSTAR_BEST`, `A_WORLD`, `B_WORLD`

Size definitions:

- KiDS: `R_G_KPC` taken directly from the exported frozen lens table
- DR5: `R_G_kpc = radians(sqrt(A_WORLD * B_WORLD)) * D_A(z)` using `Planck15`

Manifest files:

- `results/kids_dr5_crossmatch_manifest.json`
- `results/kids_dr5_crossmatch_manifest.md`

## Cross-Match Method

Implementation script:

- `scripts/cc_kids_dr5_crossmatch_analysis.py`

Method:

1. Load the frozen KiDS and DR5 lens FITS tables.
2. Reconstruct DR5 physical size from `A_WORLD`, `B_WORLD`, and `Z_LENS`.
3. Perform standard sky-coordinate matching with Astropy.
4. Use a 1.0-arcsec primary radius, with 0.5 and 2.0 arcsec sensitivity checks.
5. Classify matches as:
   - unique good: exactly one counterpart within radius on both sides
   - ambiguous: multiple candidates on either side
   - unmatched: no counterpart
6. Compute size-offset and threshold-switch statistics on the unique-good sample.
7. Generate manuscript figures and compact summary tables.

## Main Quantitative Results

### Overlap

- KiDS total lenses: 420,678
- DR5 total lenses: 9,205,536
- Unique good matches at 1.0 arcsec: 315,659
- KiDS ambiguous at 1.0 arcsec: 116
- KiDS unmatched at 1.0 arcsec: 104,903
- Unique-good overlap relative to KiDS: 75.036 per cent
- Unique-good overlap relative to DR5: 3.429 per cent

### Radius Sensitivity

- 0.5 arcsec: 315,320 unique-good matches, 14 KiDS ambiguous
- 1.0 arcsec: 315,659 unique-good matches, 97 KiDS with multiple DR5 candidates, 28 DR5 with multiple KiDS candidates
- 2.0 arcsec: 312,926 unique-good matches, ambiguity rises sharply

Interpretation:
the 1.0-arcsec radius is a reasonable publication-safe compromise. It recovers the same effective overlap as 0.5 arcsec while avoiding the rapid ambiguity growth seen at 2.0 arcsec.

### Size Comparison on the Unique-Good Matched Sample

- Matched sample size: 315,659
- Median KiDS size: 4.864 kpc
- Median DR5 size: 5.569 kpc
- Mean offset (DR5 - KiDS): 0.805 kpc
- Median offset (DR5 - KiDS): 0.746 kpc
- IQR offset: 0.698 kpc
- MAD offset: 0.348 kpc
- Median fractional offset: 16.091 per cent
- Median ratio DR5/KiDS: 1.161
- Pearson r: 0.790
- Spearman rho: 0.899

### Threshold Switching

At 6.5 kpc:

- both below: 71.930 per cent
- both above: 12.747 per cent
- KiDS below -> DR5 above: 14.631 per cent
- KiDS above -> DR5 below: 0.692 per cent
- total switch fraction: 15.323 per cent
- directional ratio: 21.15:1

By KiDS mass bin at 6.5 kpc:

- 10.2-10.5: 7.220 per cent
- 10.5-10.8: 17.835 per cent
- 10.8-11.1: 26.268 per cent

At 7.0 kpc:

- both below: 80.563 per cent
- both above: 7.869 per cent
- KiDS below -> DR5 above: 11.212 per cent
- KiDS above -> DR5 below: 0.448 per cent
- total switch fraction: 11.569 per cent
- directional ratio: 24.84:1

By KiDS mass bin at 7.0 kpc:

- 10.2-10.5: 4.877 per cent
- 10.5-10.8: 12.554 per cent
- 10.8-11.1: 22.973 per cent

### Concentration Near the Seam

At 6.5 kpc, switch fraction versus minimum distance to the seam:

- 0.00-0.25 kpc: 47.08 per cent
- 0.25-0.50 kpc: 36.48 per cent
- 0.50-1.00 kpc: 15.61 per cent
- 1.00-2.00 kpc: 1.14 per cent
- 2.00-5.00 kpc: 0.16 per cent

## Interpretation Outcome

The cross-match strongly supports the working explanation for the KiDS-versus-DR5 sign reversal.

- The matched catalogues recover highly correlated sizes, but DR5 is systematically shifted upward.
- The shift is large enough to move many matched galaxies across the 6.5-7.0 kpc seam.
- The switching is overwhelmingly one-directional in the exact sense required to make DR5 classify many overlapping galaxies as above-threshold when KiDS classifies them as below-threshold.

The evidence therefore supports this main statement:

"A threshold-like size effect appears at essentially the same physical scale in the two independently selected lens samples, while the opposite fitted sign is best explained by catalogue-dependent size measurement systematics."

The strongest caveat is that the overlap is large but not complete and the matched sample has only 53.2 per cent agreement in mass-bin assignment, so size calibration is the leading explanation rather than a proof that every catalogue-level difference has been isolated.

See also:

- `KIDS_DR5_SIGN_FLIP_INTERPRETATION.md`

## Outputs Produced

### Tables and machine-readable outputs

- `results/kids_dr5_crossmatch.parquet`
- `results/kids_dr5_crossmatch_unique_matches.parquet`
- `results/kids_dr5_crossmatch_summary.json`
- `results/kids_dr5_crossmatch_summary.md`
- `results/kids_dr5_crossmatch_compact_table.csv`
- `results/kids_dr5_threshold_switch_by_mass_6p5.csv`
- `results/kids_dr5_threshold_switch_by_mass_7p0.csv`
- `results/kids_dr5_threshold_switch_by_distance_6p5.csv`
- `results/kids_dr5_threshold_switch_by_distance_7p0.csv`

### Publication figures

- `manuscript/figures/fig_kids_dr5_crossmatch_scatter.pdf`
- `manuscript/figures/fig_kids_dr5_crossmatch_scatter.png`
- `manuscript/figures/fig_kids_dr5_size_distributions.pdf`
- `manuscript/figures/fig_kids_dr5_size_distributions.png`
- `manuscript/figures/fig_kids_dr5_threshold_switch.pdf`
- `manuscript/figures/fig_kids_dr5_threshold_switch.png`

## Manuscript Changes Made

The manuscript of record is:

- `manuscript/prediction_paper_v1.tex`

Main changes:

1. The abstract now leads with the sextile/quantile result, explicitly describes the fixed-bin stage as structurally saturated, and adds the cross-match explanation.
2. The introduction and methods now separate:
   - the preregistered frozen prediction and grid
   - the later documented sextile follow-up motivated by the `n ~ k` saturation problem
3. The results section is reordered so that:
   - quantile reanalysis comes first
   - quantile bootstrap comes second
   - cross-match explanation comes third
   - fixed-bin results are retained only as preregistered stage-1 context
4. A new compact cross-match summary table was added.
5. Three new cross-match figures were added.
6. The systematics and discussion sections now use the completed cross-match as the main explanation for the sign reversal.
7. The conclusion now foregrounds the shared threshold scale plus catalogue-dependent size-calibration explanation.
8. The legacy Markdown draft was marked as stale, with the `.tex` file designated as the manuscript of record.

## Build / Verification

Current manuscript PDF:

- `manuscript/prediction_paper_v1.pdf`

Verification performed:

- Clean sequential `pdflatex` rebuild completed successfully.
- The PDF is current and produced on 2026-04-01.
- Cross-references are now resolved.

Remaining non-fatal build warnings:

- duplicate `hyperref` destinations from `mnras` float anchors
- one `hyperref` PDF-string warning from math in a subsection title was removed during cleanup
- ordinary underfull/overfull box warnings remain in a few long URL / hash lines

These do not block the PDF build.

## Bottom Line

The requested catalogue-comparison task is complete.

- The sign-flip explanation has been tested directly with a publication-safe sky match.
- The analysis supports the size-calibration explanation strongly.
- The manuscript has been restructured so the sextile analysis is the main result and the fixed-bin stage is demoted to preregistered context.
- A clean set of outputs now exists for handoff and further manuscript refinement.
