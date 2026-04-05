# Dependencies

## Workspace-Level Software Notes

- The only workspace-level dependency file present in the supplied materials is `../code/core_scripts/requirements.txt`.
- That file specifies:
  - Python `>= 3.9`
  - `numpy >= 1.24`
  - `scipy >= 1.10`
  - `pandas >= 2.0`
  - `matplotlib >= 3.7`
  - `astropy >= 5.0`

## Task-Specific Notes

| Task | Main dependency set | Notes |
| --- | --- | --- |
| Main saved-result inspection | Python, pandas, numpy | Reading the bundled CSV/JSON outputs is lightweight. |
| Cross-match and mass-crossmatch | `astropy`, `scipy`, `pyarrow`, `matplotlib` | Concrete versions were captured in the saved cross-match manifest. |
| Quantile provenance scripts | `astropy`, `fitsio`, `tqdm`, scientific Python stack | Included for provenance, not for a full rerun. |
| DES provenance scripts | Larger DES software stack, including TreeCorr in some workflows | Not required to inspect the bundled saved artifacts. |

## Dependency Gap

- No fully pinned environment export was found in the supplied materials.
- Use `../code/ENVIRONMENT_NOTES.md` for the best available runtime reconstruction.
