# RUN LOG

## 2026-04-03

- Read task brief from `C:/Users/kent/Downloads/codex_hourly_priority5_plateau_profile_prompt.md`.
- Checked for existing `STATUS.md` and `RUN_LOG.md`; neither existed for this workspace.
- Inventoried saved plateau/profile artifacts across the root workspace, DES Y3 handoff, and harmonized DES Y3 handoff.
- Confirmed that the root main-paper DR5-selected outputs include plateau tables and summary-only stack JSONs, but no full saved `theta_mids_arcmin` + `gamma_t` arrays.
- Confirmed that the harmonized DES Y3 handoff preserves complete saved stack checkpoints with `gamma_t(theta)` arrays plus the paired plateau table and stack-definition files.
- Verified from the saved DES scripts that the preserved plateau definition is `5.0`-`30.0` arcmin.
- Locked a downstream-only fallback plan around the harmonized DES Y3 `10.5–10.8__sextile4` stack because it is near the frozen seam scale, has complete saved downstream artifacts, and looks representative rather than maximal.
- Created `codex_runs/plateau_profile_figure/generate_plateau_profile_figure.py` as an idempotent generator for the figure and derived notes.
- Generated publication-ready PNG/PDF figure plus `representative_stack_choice.md`, `plateau_profile_caption_draft.md`, `plateau_profile_one_paragraph_note.md`, `plateau_window_sensitivity_note.md`, and `plateau_profile_artifact_manifest.md`.
- Checked the PNG visually and tightened the figure layout so the saved-artifact footnote is fully visible.
- Re-ran the generator without `--force`; it short-circuited cleanly after confirming that all expected artifacts already existed.
