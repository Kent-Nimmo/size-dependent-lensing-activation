# Package Build Note

Build date:

- 2026-04-04

Build rule:

- Downstream-only public release assembly from the two supplied zip files.
- No rerun of the weak-lensing pipeline.
- No raw-shear restacking.
- No manuscript rewriting.

Source packages used:

- `MNRAS_Submission_publication_ready_AR_context_update.zip`
- `submission_ready_package.zip`

Public-repo policy used during assembly:

- Use the MNRAS package as the manuscript source of truth.
- Use the supplement package as the source of truth for preregistration, code, results, data-access, and provenance material.
- Keep one canonical public copy of code and figure files rather than leaving duplicate copies embedded in multiple result folders.
- Retain compact frozen outputs and the unique-match parquet that directly support the bundled downstream analyses.
- Exclude raw survey datasets and the bulkiest redundant intermediates.

Audit outputs:

- `MANIFEST.csv` enumerates files in this public payload.
- `SHA256SUMS.txt` records hashes for the public payload files.
- The local `github_release_prep/` folder keeps a separate audit trail for the build process itself.

Current payload summary:

- File count: `205`
- Total payload size: approximately `50.37 MB`
- GitHub release tag: `mnras-submission-v1`
