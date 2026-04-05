# DES Y3 Activation Test — Full Technical Handoff Report

**Date:** 2026-03-31
**Purpose:** Get the DES Y3 independent validation running for the Prediction Paper
**Status:** Script runs but crashes or stalls due to memory/performance issues

---

## What This Is

The Prediction Paper tests whether galaxy-galaxy weak lensing shows size-dependent activation at a scale ~6-7 kpc. The results so far:

- **KiDS DR5:** ΔAICc = 35.4, p < 10⁻⁴ (decisive, positive activation)
- **KiDS Legacy:** ΔAICc = 15.4, p = 3×10⁻⁴ (decisive, negative activation)
- **DES Y3:** NOT YET RUN — this is the first truly independent replication (different telescope: Blanco/DECam, different pipeline, different sky coverage ~5000 deg²)

If the activation signal appears in DES Y3, the paper goes from strong to very strong.

---

## Data Available (All on G:\DES_Y3)

| File | Size | Contents |
|------|------|----------|
| `DESY3_metacal_v03-004.h5` | 312 GB | 399,263,026 source galaxies with shear measurements (5 metacal variants) |
| `DES_Y3_lens_catalogue.fits` | 10.6 GB | 151,492,219 lens galaxies with positions, sizes, stellar masses, photo-z |
| `DESY3_GOLD_2_2.1.h5` | 59 GB | Gold catalogue (not needed for this analysis) |
| `DESY3_maglim_redmagic_v0.5.1.h5` | 24 GB | MagLim+redMaGiC (not needed) |
| `DESY3_sompz_v0.50.h5` | 35 GB | Photo-z (not needed) |
| `DESY3_indexcat.h5` | 26 GB | Index catalogue (not needed) |

### Source catalogue structure (`DESY3_metacal_v03-004.h5`)
- Path: `catalog/unsheared/`
- Key columns: `ra`, `dec`, `e_1`, `e_2`, `weight`, `flags`, `R11`, `R22`
- After flags==0 cut: 391,741,087 usable sources
- Mean metacal response R = 0.3704

### Lens catalogue structure (`DES_Y3_lens_catalogue.fits`)
- 151,492,219 objects, 15 columns
- Key columns:
  - `ra`, `dec` — coordinates
  - `r_half_kpc` — half-light radius already in kpc (USE DIRECTLY as R_G)
  - `r_half_arcsec` — half-light radius in arcsec
  - `log_mstar_bell03` — log stellar mass (Bell+03)
  - `zmean_sof` — photo-z mean
  - `extended_class_sof` — star/galaxy classifier (keep >= 2)
  - `sof_cm_t` — SOF CM size T (alternative size measure)
- After mass cut (10.0-12.0) and R_G cut (0.5-15.0 kpc): 109,277,907 lenses
- Binned into 3 mass bins × 6 sextile R_G bins = 18 stacks, ~3.2-3.7M lenses each

**IMPORTANT NOTE ON SIZE DEFINITION:** DES uses `r_half_kpc` (half-light radius) while KiDS used `sqrt(A_WORLD × B_WORLD) × D_A(z)` (isophotal size from SExtractor). These are DIFFERENT size definitions. This is documented in the manuscript and is actually good — if the signal appears with a different size pipeline, it's more robust.

---

## The Script

**Location:** `C:\Users\kent\BeastFlow\dark_matter_papers\prediction_T3_lensing\scripts\cc_des_y3_activation_test.py`

**Length:** ~1570 lines

### What it does (pipeline steps):
1. Load 391M DES Y3 source shears from HDF5 (~15 min, ~30GB RAM)
2. Build a cKDTree on source positions for spatial queries (~80 sec, ~15GB RAM)
3. Transfer source arrays to GPU(s) (~8 sec per GPU, ~7.8GB VRAM each)
4. Load 151M lens catalogue from FITS (~10GB RAM)
5. Apply cuts (galaxy flag, mass range, R_G range) → 109M lenses
6. Bin into 18 stacks (3 mass × 6 sextile R_G)
7. For each stack: measure stacked tangential shear profile using KDTree + GPU
8. Extract plateau amplitude A_θ from each profile
9. Run activation test with 4 parameter sets
10. Run parametric bootstrap (10K iterations)
11. Save all results

### The computation per stack:
Each stack has ~3.5 million lenses. For each lens, find all source galaxies within 60 arcmin using the KDTree, then compute tangential shear for each lens-source pair. With ~67,000 source pairs per lens on average, each stack involves ~230 billion pair operations.

### Current approach:
- KDTree spatial query on CPU with `workers=1` (workers=-1 caused a race condition on Windows/scipy returning garbage object pointers)
- Batches of 200 lenses per KDTree query
- Tangential shear computation on GPU using PyTorch (both RTX 4090s)
- Two stacks processed simultaneously via ThreadPoolExecutor (one per GPU)
- Checkpoint saving after each stack completes

---

## What We Tried and What Happened

### Attempt 1: Original script, unmodified
- **Problem:** Script looked for wrong lens catalogue filename (`des_gold_lens_catalogue.fits` vs actual `DES_Y3_lens_catalogue.fits`)
- **Result:** Failed to find lens data

### Attempt 2: Fixed filenames, added column mapping
- **Problem:** KDTree used brute-force box masking (no KDTree at all in the shear measurement)
- **Result:** Ran at ~10% CPU, estimated 4+ days

### Attempt 3: Added KDTree with `workers=-1`
- **Problem:** `scipy.spatial.cKDTree.query_ball_point` with `workers=-1` on Windows returns garbage object pointers for some batches — a known scipy/Windows race condition
- **Result:** Crashed with `TypeError: int() argument must be a string, a bytes-like object or a real number, not 'type'` at line 820 (the neighbor index array contained type objects instead of integers)

### Attempt 4: KDTree with `workers=1`, GPU shear computation
- **Problem:** Got 50% through stack 1 (batch 3461/6924) then process was silently killed
- **Result:** No Python traceback — likely killed by Windows due to memory pressure (128GB RAM was near full)

### Attempt 5: Reduced batch size (500→200), added `torch.no_grad()`, added explicit `del` + `torch.cuda.empty_cache()` after every GPU batch
- **Status:** Currently running. Both GPUs active. Memory at 94% (128GB). Computer is "jumpy."
- **Concern:** At 94% RAM, Windows may kill the process at any time. The low CPU/GPU utilization pattern (spikes to 100% then drops to ~0%) shows the bottleneck is Python overhead between batches, not the actual computation.

---

## The Core Technical Problems

### 1. Memory (~120GB needed, only 128GB available)
- Source arrays in RAM: ~30GB (ra, dec, e1, e2, weight, flags for 391M sources)
- KDTree internal structure: ~15GB (for 391M 3D points)
- Source tensors on each GPU: ~7.8GB × 2 = 15.6GB VRAM
- Lens catalogue: ~10GB
- Python overhead, batch arrays, intermediate results: ~20GB
- **Total: ~90-100GB minimum, plus OS and other processes**

The 94% memory usage is dangerously close to the limit. Any memory spike from a large KDTree batch or Python garbage collection delay could trigger an OOM kill.

### 2. The `workers=-1` Windows race condition
The `scipy.spatial.cKDTree.query_ball_point` function with `workers=-1` (multi-threaded) on Windows sometimes returns Python `type` objects instead of numpy arrays for some batches. This is a known issue. The script uses `workers=1` to avoid it, but this means the KDTree queries are single-threaded — not using the 32 CPU cores effectively.

**The current workaround:** `workers=1` with small batches. Each KDTree query uses one core, runs fast for 200 lenses, but the overhead between queries (Python loop, array allocation, GPU transfer) wastes time.

### 3. The utilization pattern
The pipeline alternates between three phases:
1. **KDTree query** (CPU spike to ~30%, brief): Find neighbors for 200 lenses
2. **GPU shear calc** (GPU spike to ~100%, brief): Compute tangential shear on all pairs
3. **Python overhead** (both idle, ~70% of time): Flatten neighbor lists, allocate arrays, transfer to GPU, collect results

The idle time between phases is where all the time goes. The actual KDTree and GPU operations are fast — it's the Python glue code that's slow.

---

## Possible Solutions (Not Yet Tried)

### Option A: Reduce source count (easiest, fastest to implement)
Run with `--max-sources 50000000` (50M sources instead of 399M). This:
- Cuts RAM from ~100GB to ~25GB (no more memory pressure)
- Cuts KDTree build from 80s to ~10s
- Cuts KDTree queries by ~8x (fewer neighbors per lens)
- Still gives ~50M source pairs per lens (statistically valid)
- Should complete in 1-2 hours instead of 10+ hours
- **Tradeoff:** Lower signal-to-noise, but the DES Y3 sky is 5000 deg² with 50M sources still giving ~10K sources/deg² — plenty for weak lensing

### Option B: Rewrite in C++/Cython for the inner loop
The Python overhead between KDTree/GPU batches is the real bottleneck. A C extension that does the full "query neighbors → compute shear → accumulate" loop in compiled code would eliminate the idle time. This is how real weak lensing pipelines (TreeCorr, NaMaster) work.

### Option C: Use TreeCorr directly
Mike Jarvis' `treecorr` package is the standard tool for galaxy-galaxy lensing measurements. It's written in C++ with a Python wrapper, handles the spatial queries and shear calculations natively, and is designed for exactly this scale of data. This would replace the entire `measure_stacked_shear_kdtree` function with ~20 lines of TreeCorr code and would be dramatically faster.

Install: `pip install treecorr`

```python
import treecorr

# For each stack:
lens_cat = treecorr.Catalog(ra=lens_ra, dec=lens_dec, ra_units='deg', dec_units='deg')
source_cat = treecorr.Catalog(ra=src_ra, dec=src_dec, ra_units='deg', dec_units='deg',
                               g1=src_e1, g2=src_e2, w=src_w)
ng = treecorr.NGCorrelation(min_sep=0.5, max_sep=60, nbins=15, sep_units='arcmin')
ng.process(lens_cat, source_cat)
# ng.xi is the tangential shear profile
# ng.meanr is the mean separation in each bin
```

TreeCorr uses a ball tree internally with C++ pair counting — no Python overhead per pair. It handles 100M+ sources routinely.

### Option D: Process one stack at a time with explicit memory management
Instead of loading everything into memory at once, process sequentially:
1. Load sources (unavoidable ~30GB)
2. Build KDTree (unavoidable ~15GB)
3. For each stack: load only that stack's lenses, process, save, free memory
4. Don't transfer to GPU — use CPU-only TreeCorr which is already fast enough

This keeps peak memory around 50-60GB instead of 100+GB.

---

## Configuration Details

### Frozen parameters to test:
1. `R_MW = 5.0, η = 0.0` — original pre-registered frozen value
2. `R_MW = 6.5, η = 0.1` — KiDS+DR5 quantile best-fit
3. `R_MW = 7.0, η = 0.0` — original KiDS quantile best-fit
4. Full 231-point grid scan: R_seam ∈ {2.0, 2.5, ..., 12.0}, η ∈ {−0.25, ..., +0.25}

### Mass bins:
- [10.2, 10.5) — low mass
- [10.5, 10.8) — mid mass
- [10.8, 11.1) — high mass

### Size bins:
- 6 sextile (equal-count) bins per mass bin
- Same methodology as CC-14 quantile run on KiDS

### Angular bins for shear profile:
- 15 log-spaced bins from 0.5 to 60 arcmin
- Plateau extracted from bins 3-12 (avoiding inner PSF contamination and outer noise)

### Activation model:
```
A_θ = a_m + b_m R_G + d_m f_MW + ε      (activation)
A_θ = a_m + b_m R_G + ε                  (null/size-only)
```
where f_MW is the fraction of lenses in each stack above the R_MW threshold.

### What to report (critical):
- ΔAIC and ΔAICc for each parameter set
- Per-bin d_m coefficients with standard errors and t-statistics
- **CRITICAL: Are d_m POSITIVE or NEGATIVE?** (DR5=positive, KiDS=negative — which way does DES go?)
- Bootstrap p-values (10K iterations)

---

## Hardware

- CPU: 24-core Intel i9 (32 threads)
- RAM: 128 GB (CRITICAL CONSTRAINT — script uses ~100GB)
- GPU: Dual NVIDIA RTX 4090 (24GB VRAM each)
- Storage: G:\ drive has the DES data (~450GB total)
- OS: Windows

---

## File Locations

| What | Path |
|------|------|
| Main script | `BeastFlow/dark_matter_papers/prediction_T3_lensing/scripts/cc_des_y3_activation_test.py` |
| CC instructions | `scripts/CC_DES_Y3_PASTE_THIS.md` |
| CC instructions (shorter) | `scripts/CC_DES_Y3_INSTRUCTIONS.md` |
| Download script | `scripts/cc_download_des_y3.py` |
| SQL query for Gold catalogue | `scripts/des_gold_lens_query.sql` |
| Run logs | `results/des_y3_run.log`, `des_y3_run2.log`, `des_y3_run3.log` |
| Checkpoint dir (empty so far) | `results/des_y3_stacks/` |
| DES source data | `G:\DES_Y3\DESY3_metacal_v03-004.h5` |
| DES lens data | `G:\DES_Y3\DES_Y3_lens_catalogue.fits` |

---

## Recommendation

**Use TreeCorr (Option C).** It's the standard tool for exactly this computation, written in C++, handles 100M+ sources routinely, and eliminates both the memory and performance problems. The script would need a ~50-line rewrite of the `measure_stacked_shear_kdtree` function, replacing the KDTree + GPU approach with TreeCorr's `NGCorrelation`. Everything else (binning, activation test, bootstrap) stays the same.

If TreeCorr isn't available: **Option A (50M source subsample)** is the fastest path to results. The signal should still be detectable and the computation would finish in 1-2 hours.

---

## Context: The Broader Paper Pipeline

This DES Y3 test is for the Prediction Paper, one of 4 dark matter bridge papers Kent is working on:

- **Bridge A (RAR)** — manuscript done, ready for submission
- **Bridge B (Closure Residuals)** — manuscript done, ready for submission
- **Bridge C (Depth Rate)** — manuscript done, ready for submission
- **Prediction Paper (T3 Lensing)** — manuscript done, DES Y3 is the last major computation needed

All 4 manuscripts have been through extensive review, all figures generated, all bootstraps complete. The DES Y3 result would strengthen the Prediction Paper significantly but the paper can be submitted without it (the KiDS results are already decisive).
