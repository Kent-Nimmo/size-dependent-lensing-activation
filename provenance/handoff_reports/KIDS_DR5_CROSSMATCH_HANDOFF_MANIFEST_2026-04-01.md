# KiDS-DR5 Cross-Match Handoff Manifest

## Primary Entry Points

- `notes/KIDS_DR5_CROSSMATCH_FINAL_REPORT.md`
- `notes/KIDS_DR5_SIGN_FLIP_INTERPRETATION.md`
- `manuscript/prediction_paper_v1.pdf`
- `scripts/cc_kids_dr5_crossmatch_analysis.py`
- `results/kids_dr5_crossmatch_summary.json`
- `results/kids_dr5_crossmatch_summary.md`

## What Is In This Pack

### Notes

- final cross-match report
- sign-flip interpretation memo

### Task Package

- original Codex task directions copied from the attached package

### Results

- machine-readable KiDS-DR5 cross-match outputs
- compact summary table
- threshold-switch tables by mass bin and by distance to seam
- supporting quantile-result files that the manuscript now foregrounds

### Script Snapshot

- the dedicated script used to perform the cross-match analysis and generate figures

### Manuscript Snapshot

- current manuscript of record in `.tex`
- compiled PDF
- legacy `.md` working copy
- build log
- all figure files referenced in the current manuscript snapshot

### Integrity

- `SHA256SUMS.txt` gives SHA-256 hashes for every file in this bundle

## Key Science Files

- `results/kids_dr5_crossmatch.parquet`
- `results/kids_dr5_crossmatch_unique_matches.parquet`
- `results/kids_dr5_crossmatch_summary.json`
- `results/kids_dr5_crossmatch_compact_table.csv`
- `results/kids_dr5_threshold_switch_by_mass_6p5.csv`
- `results/kids_dr5_threshold_switch_by_mass_7p0.csv`
- `results/kids_dr5_threshold_switch_by_distance_6p5.csv`
- `results/kids_dr5_threshold_switch_by_distance_7p0.csv`

## Build Status

The manuscript PDF compiles successfully with `pdflatex`.

Remaining build warnings are non-fatal:

- duplicate `hyperref` float-anchor destinations from the `mnras` class
- ordinary underfull / overfull box warnings in a few long lines

Cross-references are resolved and the PDF is current.
