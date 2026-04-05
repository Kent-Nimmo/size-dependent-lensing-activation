# Provenance Note

## Canonical Source Decisions

- Canonical manuscript source of truth: `MNRAS_Submission_publication_ready_AR_context_update.zip`
- Canonical supplementary/code/provenance source of truth: `submission_ready_package.zip`

This public repository therefore uses:

- `manuscript/prediction_paper_v1.pdf`
- `manuscript/prediction_paper_v1.tex`

as the canonical manuscript files, and it uses the supplement package as the canonical source for preregistration, code, results, data-access, and provenance materials.

## Public Curation Decisions

- The existing public repository's MIT license was retained.
- The current manuscript figures were taken from the canonical manuscript package and placed under `../figures/manuscript/`.
- The supplement package's results and provenance materials were reorganized into cleaner `results/`, `figures/`, `data_access/`, and `provenance/` folders.
- Duplicate `code/` and `figures/` copies inside the downstream results folders were removed from `../results/` so each canonical copy lives in one place.
- `__pycache__/` directories and `.pyc` files were removed from the public payload.

## Size And Scope Trimming

- Large public survey datasets were not bundled.
- The public payload keeps `kids_dr5_crossmatch_unique_matches.parquet` because it is the saved input for the mass cross-match extension.
- The larger `kids_dr5_crossmatch.parquet` and `matched_mass_size_summary.csv` files were omitted from the public payload because they are bulky intermediates and the bundled smaller summaries already support review.

## Known Provenance Limits

- No standalone `.bib` file was present in the supplied materials.
- The exact preregistration commit SHA for `v0.13-protocol` was not recoverable from the supplied local materials.
- No fully pinned environment lockfile was present.
