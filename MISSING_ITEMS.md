# Missing Items

This file records gaps or intentional exclusions in the public release payload. Nothing listed here was silently invented.

| Item | Status | Impact | Note |
| --- | --- | --- | --- |
| Standalone bibliography database (`.bib`) | Not found locally | Low | The canonical LaTeX source keeps the references inline in a `thebibliography` block. |
| Exact preregistration commit SHA for `v0.13-protocol` | Not recoverable from the supplied local materials | Low | The manuscript and preregistration notes preserve the repo URL, tag name, date, and protocol-file SHA256. |
| Fully pinned environment lockfile | Not found locally | Moderate | `code/ENVIRONMENT_NOTES.md` and `code/core_scripts/requirements.txt` are the best available environment records. |
| Large public survey catalogues | Intentionally not bundled | Low | Access routes and reasons are documented in `data_access/DATA_ACCESS.md`. |
| Large local intermediate artifacts from the source package | Partially trimmed from this public repo payload | Low | The public repo keeps the unique-match parquet needed for the mass cross-match extension, but omits the larger `kids_dr5_crossmatch.parquet` and `matched_mass_size_summary.csv` files to keep the repo compact. |
| Raw weak-lensing rerun capability | Not provided | Moderate | This release is for downstream inspection and frozen-output analyses only. |
