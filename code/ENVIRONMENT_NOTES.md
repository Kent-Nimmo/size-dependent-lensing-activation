# Environment Notes

Environment capture quality:

- Partial only.
- The workspace includes `requirements.txt` and several script-level dependency docstrings, but no fully pinned environment export or lockfile.

What is known:

- `requirements.txt` states `Python >= 3.9` and lists `numpy`, `scipy`, `pandas`, `matplotlib`, and `astropy`.
- The saved cross-match manifest records one concrete run environment:
  - Python `3.11.9`
  - numpy `1.26.3`
  - pandas `2.1.4`
  - astropy `5.3.4`
  - scipy `1.11.4`
  - matplotlib `3.8.4`
  - pyarrow `23.0.1`
- Compiled bytecode in some downstream run folders uses `cpython-311`, which is consistent with Python 3.11 for at least part of the saved downstream analysis work.

Additional packages referenced by specific scripts:

- `fitsio`, `tqdm`: referenced by the KiDS Legacy quantile rerun script.
- `pyarrow`: needed for parquet handling in the cross-match/mass-crossmatch workflow.
- `TreeCorr`, `torch`, and related large-data tooling: referenced by DES scripts and handoff material, but not required to inspect the already-bundled saved outputs.

Interpretation:

- Treat the copied scripts as provenance snapshots plus partial replay aids.
- For this package, the saved outputs are the authoritative artifacts; the environment description is supportive but not fully frozen.
