# size-dependent-lensing-activation

This repository is the public, reviewer-facing support package for the current MNRAS submission:

`A Pre-Registered Test of Size-Dependent Weak-Lensing Plateaus at Fixed Stellar Mass`

It packages the canonical manuscript files, the preregistration protocol, manuscript-supporting code snapshots, frozen machine-readable results, key figures, data-access notes, and provenance records for the current submission state.

This repository is intentionally downstream-only. It supports inspection of frozen outputs and selected follow-up analyses built from those saved outputs. It does not support a full rerun of the raw weak-lensing measurement pipeline.

## What This Repository Contains

- `manuscript/`: the canonical submission PDF and LaTeX source used for this release, plus minimal source-support files.
- `preregistration/`: the local preregistration protocol, summary, and version notes referenced by the manuscript.
- `code/`: core provenance scripts plus saved-output analysis scripts for threshold comparison, frozen validation, redshift confounding, mass cross-match, and the representative plateau-profile figure.
- `results/`: machine-readable result tables, JSON outputs, compact markdown summaries, and supporting saved-output artifacts.
- `figures/`: manuscript figures plus selected supporting robustness figures.
- `data_access/`: notes describing external survey dependencies, omitted large data products, and the best available environment information.
- `provenance/`: curation notes, package-build notes, source handoff reports, and downstream run logs.
- `release_notes/`: release-scoped notes for the public MNRAS submission package.

## What This Repository Does Not Contain

- No rerun of the weak-lensing pipeline.
- No new science and no alteration of the scientific results.
- No rewrite of the manuscript text.
- No bundled copy of the large third-party survey catalogues required for a raw end-to-end rerun.
- No claim that this repository is a fully pinned execution environment for the original workspace.

## Build Rule Used For This Release

- Canonical manuscript source of truth: `MNRAS_Submission_publication_ready_AR_context_update.zip`
- Canonical supplementary/code/provenance source of truth: `submission_ready_package.zip`

The manuscript files in `manuscript/` and the manuscript figures in `figures/manuscript/` were taken from the canonical MNRAS submission package. The preregistration, code, data-access, results, and provenance material were taken from the canonical supplement package and then curated into a cleaner public layout.

## Practical Reading Order

1. Start with `manuscript/`, `preregistration/`, and `release_notes/`.
2. Use `results/main_quantile_results/` for the primary sextile outputs aligned with the current manuscript framing.
3. Use `results/main_manuscript_results/` for the fixed-bin context files still cited for audit-trail purposes.
4. Use the supporting folders under `results/` and `figures/supporting/` for downstream robustness material.
5. Use `data_access/` and `provenance/` for dataset, dependency, and audit questions.

## Scope Reminder

This repository supports downstream analyses from frozen outputs. It should not be read as a recipe for rebuilding the weak-lensing measurements from raw survey products.
