# Data Access

This public repository does not bundle the large public survey catalogues required for a raw weak-lensing rerun. It bundles only the compact frozen outputs and selected derived artifacts needed for downstream audit and saved-output analyses.

## Public Survey Data Not Bundled

| Dataset | Access route | Why not bundled |
| --- | --- | --- |
| KiDS DR4.1 SOM-gold source-shear catalogue | Public KiDS / ESO archive, as cited in the manuscript | Large public source catalogue; not appropriate to duplicate here. |
| KiDS-ESO-DR5 public catalogue products | Public KiDS / ESO archive | Public upstream survey data; not duplicated in this repo. |
| KiDS Legacy source catalogue | Public data download route documented in the source materials | Too large for a reviewer-friendly public repository. |
| DES Y3 large source products | External handoff / external storage, documented in provenance reports | Too large and outside the scope of this downstream-only release. |

## Local Intermediate Artifacts Not Bundled

| Artifact | Why not bundled |
| --- | --- |
| KiDS lens FITS export | Raw-ish local intermediate table, larger than needed for the public release. |
| DR5 lens FITS export | Large local intermediate table, not needed for the frozen-output release. |
| `results/mass_crossmatch/root_saved_artifacts/kids_dr5_crossmatch.parquet` | Trimmed from the public repo payload to keep the repository compact. |
| `results/mass_crossmatch/downstream_extension/tables/matched_mass_size_summary.csv` | Trimmed from the public repo payload because it is a large derived table and the markdown summaries plus smaller tables are already bundled. |

The lens-export reference manifest remains available under `reference_manifests/`.

## Saved Derived Artifacts Bundled Here

- Main manuscript-aligned result files under `../results/main_manuscript_results/` and `../results/main_quantile_results/`.
- Saved downstream robustness outputs under the dedicated subfolders in `../results/`.
- The KiDS-DR5 unique-match parquet retained under `../results/mass_crossmatch/root_saved_artifacts/`.
- The saved artifacts needed for the representative plateau-profile figure under `../results/plateau_profile/source_saved_artifacts/`.

## Scope Note

This repository is designed for downstream inspection and replay against frozen outputs. It should not be used as if it were a full raw-data bundle.
