#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
CC-14: Quantile-bin Re-run with KiDS-Legacy Shear Catalogue
=============================================================

PURPOSE:
    Re-run the full activation test pipeline replacing KiDS-1000 sources
    with KiDS-Legacy DR5 (40.9M sources, ~2× source density) and switching
    from fixed-width R_G bins to SEXTILE (quantile) bins within each mass bin.
    This is the T3B corrections recommendation to break n≈k saturation.

    Current problem:  n=10 stacks, k_act=9 → AICc undefined (n-k-1=0)
    Expected result:  n≈18-24 stacks, k_act=9 → AICc well-defined

WHAT THIS SCRIPT DOES:
    1. Loads the existing lens catalogue (DR5/KiDS photometric lens selection)
    2. Loads the new KiDS-Legacy shear catalogue as source catalogue
    3. Bins lenses into 3 stellar mass bins (same as original: 10.2-10.5, 10.5-10.8, 10.8-11.1)
    4. Within each mass bin, uses SEXTILE bins for R_G (6 equal-count bins)
       → guarantees n ≥ 6 per mass bin (n ≥ 18 total)
    5. Cross-matches lenses with KiDS-Legacy sources within angular separation
    6. Extracts tangential shear profiles and plateau amplitudes A_θ for each stack
    7. Computes f_MW (MW-proximity fraction) on the pre-registered grid
    8. Runs pooled WLS regression (null vs activation) with ΔAIC/ΔAICc
    9. Runs the full 231-point grid scan
    10. Saves all outputs in the paper results directory

DEPENDENCIES:
    pip install numpy pandas astropy scipy fitsio

USAGE:
    python cc_quantile_rerun_kids_legacy.py [--dry-run] [--base-dir PATH]
    python cc_quantile_rerun_kids_legacy.py --verify-columns  # check column names first

OUTPUT (per sample, e.g. sample=dr5):
    results/quantile_rerun_kids_legacy_dr5.json    (per-sample results)
    results/quantile_rerun_kids_legacy.json        (combined all-sample results)
    results/quantile_plateau__kids_legacy_dr5.csv   (plateau amplitudes per stack)
    results/quantile_stack_x__kids_legacy_dr5.csv   (activation fractions per stack)
    results/quantile_scan__kids_legacy_dr5.csv      (full 231-point grid scan)
    results/quantile_pooled_regression.json        (pooled WLS at best-fit)
"""

import os
import sys
import json
import argparse
import warnings
import logging
import numpy as np
import pandas as pd
from datetime import datetime

# Force UTF-8 output on Windows to handle unicode checkmarks
if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
if hasattr(sys.stderr, "reconfigure"):
    sys.stderr.reconfigure(encoding="utf-8", errors="replace")

try:
    from tqdm import tqdm
    TQDM_AVAILABLE = True
except ImportError:
    TQDM_AVAILABLE = False
    def tqdm(iterable, **kwargs):
        return iterable

# Suppress noisy warnings
warnings.filterwarnings("ignore", category=RuntimeWarning)

# ==============================================================================
# LOGGING SETUP
# ==============================================================================
_LOG_FORMAT = "%(asctime)s  %(levelname)-7s  %(message)s"
_LOG_DATEFMT = "%Y-%m-%d %H:%M:%S"
logging.basicConfig(
    level=logging.INFO,
    format=_LOG_FORMAT,
    datefmt=_LOG_DATEFMT,
    handlers=[
        logging.StreamHandler(sys.stdout),
    ],
)
log = logging.getLogger("cc14")

# ==============================================================================
# CONFIGURATION — All tunables here
# ==============================================================================

# Base directories
DEFAULT_BASE = os.path.expanduser(
    r"C:\Users\kent\BeastFlow\dark_matter_papers\prediction_T3_lensing"
)

# Lens catalogue paths (these may need adjustment based on what CC-DS13 found)
# The pipeline expects a catalogue with: RA, DEC, log_Mstar, R_G (kpc)
LENS_CATALOGUES = {
    "dr5": {
        "description": "DR5-selected lenses (KiDS-ESO-DR5 multiband photometry)",
        "search_patterns": [
            "data/lens_catalogue_dr5.fits",   # primary path
            "lens_catalogue_dr5.fits",
            "dr5_lens_*.fits",
            "V2_t3_repo_v3/**/lens*dr5*.fits",
            "V2_t3_repo_v3/**/lens*dr5*.csv",
        ],
    },
    "kids": {
        "description": "KiDS-selected lenses (KiDS DR4 bright photometry)",
        "search_patterns": [
            "data/lens_catalogue_kids.fits",
            "lens_catalogue_kids.fits",
            "kids_lens_*.fits",
            "V2_t3_repo_v3/**/lens*kids*.fits",
            "V2_t3_repo_v3/**/lens*kids*.csv",
        ],
    },
}

# KiDS-Legacy shear catalogue
KIDS_LEGACY_PATH_DEFAULT = os.path.join(
    DEFAULT_BASE, "data", "kids_legacy", "KiDS_Legacy_NS_unblind_final.fits.gz"
)

# Mass bins (same as pre-registered protocol)
MASS_BINS = [
    {"label": "10.2\u201310.5", "log_m_lo": 10.2, "log_m_hi": 10.5},
    {"label": "10.5\u201310.8", "log_m_lo": 10.5, "log_m_hi": 10.8},
    {"label": "10.8\u201311.1", "log_m_lo": 10.8, "log_m_hi": 11.1},
]

# Number of quantile bins for R_G within each mass bin
N_QUANTILE_BINS = 6  # Sextiles — guarantees ≥6 stacks per mass bin

# Activation grid (pre-registered, frozen)
R_SEAM_VALUES = np.arange(2.0, 12.5, 0.5)   # 21 values: 2.0 to 12.0
ETA_VALUES = np.arange(-0.25, 0.30, 0.05)    # 11 values: -0.25 to +0.25
M_REF = 6e10  # Milky Way stellar mass reference

# Lensing measurement parameters
THETA_MIN_ARCMIN = 0.5    # Inner radius for tangential shear
THETA_MAX_ARCMIN = 5.0    # Outer radius (plateau region start)
THETA_PLATEAU_MIN = 5.0   # Plateau amplitude extraction range
THETA_PLATEAU_MAX = 30.0  # Plateau amplitude extraction range
N_ANGULAR_BINS = 15       # Log-spaced angular bins

# Cross-match parameters
MAX_SEPARATION_ARCMIN = 60.0  # Maximum lens-source separation

# Minimum lenses per stack to be "claimable"
MIN_LENSES_PER_STACK = 50

# Column name mappings — KiDS-Legacy expected columns
# (Verified from download inspection: 40.9M sources)
KIDS_LEGACY_COLUMNS = {
    "ra": "RAJ2000",
    "dec": "DECJ2000",
    "e1": "e1",
    "e2": "e2",
    "weight": "weight",
    "photo_z": "Z_B",
    "size": "FLUX_RADIUS",  # or autocal_scalelength_pixels
}

# ==============================================================================
# UTILITY FUNCTIONS
# ==============================================================================

def find_file(base_dir, patterns):
    """Search for a file matching any of the given patterns."""
    import glob
    for pattern in patterns:
        full_pattern = os.path.join(base_dir, pattern)
        matches = glob.glob(full_pattern, recursive=True)
        if matches:
            return matches[0]
        # Also check parent directories
        parent = os.path.dirname(base_dir)
        full_pattern = os.path.join(parent, pattern)
        matches = glob.glob(full_pattern, recursive=True)
        if matches:
            return matches[0]
    return None


def load_fits_table(path, columns=None):
    """Load a FITS table into a pandas DataFrame.

    columns: optional list of column names to load (loads all if None).
             Pass only the columns you need for large catalogues.

    For large gzip FITS files, checks for a parquet cache first (written on first
    successful load).  Falls back to chunked streaming if the full read OOMs.
    """
    import numpy as np

    def _native(arr):
        """Convert big-endian FITS arrays to native byte order for pandas."""
        arr = np.array(arr)
        if arr.dtype.byteorder not in ("=", "|"):
            arr = arr.byteswap().view(arr.dtype.newbyteorder("="))
        return arr

    # ── Parquet cache (written after first successful load, ~5× smaller) ──────
    _base = path
    for _ext in (".fits.gz", ".fits.fz", ".fits"):
        if _base.endswith(_ext):
            _base = _base[: -len(_ext)]
            break
    _cache = _base + "_shear_cache.parquet"
    if columns is not None and os.path.exists(_cache):
        log.info("  Loading from parquet cache: %s", os.path.basename(_cache))
        return pd.read_parquet(_cache, columns=list(columns))

    # ── fitsio fast path ──────────────────────────────────────────────────────
    try:
        import fitsio
        data = fitsio.read(path, columns=columns)
        df = pd.DataFrame({col: _native(data[col]) for col in data.dtype.names})
    except ImportError:
        # ── astropy single-shot ───────────────────────────────────────────────
        from astropy.io import fits
        try:
            with fits.open(path, memmap=False) as hdu:
                data = hdu[1].data
                cols = list(columns) if columns is not None else list(data.dtype.names)
                df = pd.DataFrame({col: _native(data[col]) for col in cols})
        except MemoryError:
            # ── astropy chunked fallback (streams gzip, low peak RAM) ─────────
            from astropy.table import Table
            log.warning("MemoryError on single-shot FITS load — streaming in chunks")
            print("  (MemoryError: falling back to chunked streaming read...)")
            cols = list(columns) if columns is not None else None
            chunks = []
            for tbl_chunk in Table.read(path, format="fits", chunk_size=1_000_000):
                sub = tbl_chunk[cols].to_pandas() if cols else tbl_chunk.to_pandas()
                chunks.append(sub)
            df = pd.concat(chunks, ignore_index=True)

    # ── Write parquet cache for future runs ───────────────────────────────────
    if columns is not None:
        try:
            df.to_parquet(_cache, index=False)
            log.info("  Saved parquet cache: %s (%.0f MB)",
                     os.path.basename(_cache), os.path.getsize(_cache) / 1e6)
        except Exception as _e:
            log.warning("  Could not save parquet cache: %s", _e)

    return df


def angular_separation(ra1, dec1, ra2, dec2):
    """
    Compute angular separation in arcminutes between two sets of coordinates.
    All inputs in degrees.
    """
    ra1, dec1, ra2, dec2 = map(np.radians, [ra1, dec1, ra2, dec2])
    dra = ra2 - ra1
    ddec = dec2 - dec1
    a = np.sin(ddec/2)**2 + np.cos(dec1) * np.cos(dec2) * np.sin(dra/2)**2
    sep_rad = 2 * np.arcsin(np.sqrt(np.clip(a, 0, 1)))
    return np.degrees(sep_rad) * 60.0  # to arcminutes


def tangential_shear(e1, e2, phi):
    """
    Compute tangential shear component.
    phi = position angle of source relative to lens (radians).
    """
    return -(e1 * np.cos(2*phi) + e2 * np.sin(2*phi))


def position_angle(ra_l, dec_l, ra_s, dec_s):
    """Position angle of source relative to lens, in radians."""
    dra = np.radians(ra_s - ra_l)
    dec_l_r = np.radians(dec_l)
    dec_s_r = np.radians(dec_s)
    phi = np.arctan2(
        np.sin(dra),
        np.cos(dec_l_r) * np.tan(dec_s_r) - np.sin(dec_l_r) * np.cos(dra)
    )
    return phi


def build_source_tree(src_ra, src_dec):
    """
    Build a cKDTree on 3D unit vectors for O(log N) angular radius queries.

    Converts RA/Dec (degrees) → unit vectors on the unit sphere, then
    builds scipy cKDTree.  Query with chord-length r = 2*sin(θ/2).

    Returns (tree, src_xyz) where src_xyz is shape (N, 3).
    """
    from scipy.spatial import cKDTree
    ra_r = np.radians(src_ra)
    dec_r = np.radians(src_dec)
    cos_dec = np.cos(dec_r)
    src_xyz = np.column_stack([
        cos_dec * np.cos(ra_r),
        cos_dec * np.sin(ra_r),
        np.sin(dec_r),
    ])
    return cKDTree(src_xyz), src_xyz


# ==============================================================================
# CORE PIPELINE FUNCTIONS
# ==============================================================================

def verify_columns(kids_legacy_path):
    """Verify KiDS-Legacy catalogue column names and print summary."""
    print("\n" + "="*70)
    print("COLUMN VERIFICATION: KiDS-Legacy shear catalogue")
    print("="*70)

    if not os.path.exists(kids_legacy_path):
        print(f"  ERROR: File not found: {kids_legacy_path}")
        return False

    try:
        import fitsio
        hdr = fitsio.read_header(kids_legacy_path, ext=1)
        # Get column names from the FITS file
        f = fitsio.FITS(kids_legacy_path)
        cols = f[1].get_colnames()
        nrows = f[1].get_nrows()
        f.close()
    except ImportError:
        from astropy.io import fits
        with fits.open(kids_legacy_path) as hdu:
            cols = hdu[1].columns.names
            nrows = hdu[1].data.shape[0] if hdu[1].data is not None else "unknown"

    print(f"  File: {os.path.basename(kids_legacy_path)}")
    print(f"  Rows: {nrows}")
    print(f"  Columns ({len(cols)}):")
    for c in sorted(cols):
        print(f"    {c}")

    # Check expected columns
    print("\n  Column mapping check:")
    all_found = True
    for purpose, expected_col in KIDS_LEGACY_COLUMNS.items():
        found = expected_col in cols
        status = "✓" if found else "✗ MISSING"
        print(f"    {purpose:10s} → {expected_col:30s} {status}")
        if not found:
            all_found = False
            # Try to find similar columns
            similar = [c for c in cols if purpose.lower() in c.lower() or expected_col.lower() in c.lower()]
            if similar:
                print(f"              Possible alternatives: {similar}")

    return all_found


def make_quantile_bins(values, n_bins=6):
    """
    Create quantile-based bins (sextiles by default).
    Returns bin edges and bin labels.
    """
    quantiles = np.linspace(0, 1, n_bins + 1)
    edges = np.quantile(values[np.isfinite(values)], quantiles)

    # Ensure unique edges (can happen if many identical values)
    edges = np.unique(edges)
    if len(edges) < n_bins + 1:
        # Fall back to equal-width bins if quantiles collapse
        edges = np.linspace(values.min(), values.max(), n_bins + 1)

    labels = []
    for i in range(len(edges) - 1):
        labels.append(f"{edges[i]:.1f}\u2013{edges[i+1]:.1f}")

    return edges, labels


def bin_lenses_quantile(lens_df, mass_col="log_Mstar", size_col="R_G_kpc"):
    """
    Bin lenses into mass bins (fixed) × R_G sextile bins.
    Returns list of stack dicts with metadata.
    """
    stacks = []

    for mbin in MASS_BINS:
        mask = (lens_df[mass_col] >= mbin["log_m_lo"]) & (lens_df[mass_col] < mbin["log_m_hi"])
        m_subset = lens_df[mask].copy()

        if len(m_subset) < N_QUANTILE_BINS * MIN_LENSES_PER_STACK:
            print(f"  WARNING: Mass bin {mbin['label']}: only {len(m_subset)} lenses, "
                  f"need ≥{N_QUANTILE_BINS * MIN_LENSES_PER_STACK} for {N_QUANTILE_BINS} bins")

        # Create quantile bins for R_G
        rg_values = m_subset[size_col].values
        edges, labels = make_quantile_bins(rg_values, N_QUANTILE_BINS)

        for i in range(len(labels)):
            lo, hi = edges[i], edges[min(i+1, len(edges)-1)]
            bin_mask = (m_subset[size_col] >= lo) & (m_subset[size_col] < hi)
            if i == len(labels) - 1:  # Include upper edge in last bin
                bin_mask = (m_subset[size_col] >= lo) & (m_subset[size_col] <= hi)

            bin_lenses = m_subset[bin_mask].copy()  # explicit copy — prevents pandas view dragging parent block through pickle
            rg_mid = (lo + hi) / 2.0

            stacks.append({
                "Mstar_bin": mbin["label"],
                "R_G_bin": labels[i],
                "R_G_lo": lo,
                "R_G_hi": hi,
                "R_G_mid": rg_mid,
                "n_lenses": len(bin_lenses),
                "lenses": bin_lenses,
                "claimable": len(bin_lenses) >= MIN_LENSES_PER_STACK,
            })

    return stacks


def extract_plateau_amplitude(gamma_t_profile, theta_bins):
    """
    Extract plateau amplitude A_θ from a tangential shear profile.
    A_θ = weighted mean of γ_t in the plateau region (5–30 arcmin).
    Returns A_theta, CI_low, CI_high, rmse_flat, R2_flat.
    """
    plateau_mask = (theta_bins >= THETA_PLATEAU_MIN) & (theta_bins <= THETA_PLATEAU_MAX)

    if plateau_mask.sum() < 2:
        return None, None, None, None, None

    gt_plateau = gamma_t_profile[plateau_mask]

    # Remove NaN
    valid = np.isfinite(gt_plateau)
    if valid.sum() < 2:
        return None, None, None, None, None

    gt_valid = gt_plateau[valid]
    A_theta = np.mean(gt_valid)

    # Bootstrap CI — fully vectorized (no Python loop)
    n_boot = 1000
    idx = np.random.randint(0, len(gt_valid), size=(n_boot, len(gt_valid)))
    boot_means = gt_valid[idx].mean(axis=1)

    ci_low = np.percentile(boot_means, 16)
    ci_high = np.percentile(boot_means, 84)

    # RMSE of flat model (= std of plateau points)
    rmse_flat = np.std(gt_valid)

    # R² of flat model
    ss_res = np.sum((gt_valid - A_theta)**2)
    ss_tot = np.sum((gt_valid - np.mean(gt_valid))**2)
    R2_flat = 1 - ss_res / max(ss_tot, 1e-30) if ss_tot > 0 else 0

    return A_theta, ci_low, ci_high, rmse_flat, R2_flat


def _shear_thread_worker(work_items, src_ra, src_dec, src_e1, src_e2, src_w,
                         theta_edges, n_bins):
    """Thread worker: accumulate partial sum_wgt/sum_et for a slice of lenses.

    Uses ThreadPoolExecutor — numpy releases the GIL during array ops so threads
    run truly parallel on C code with zero pickle/IPC overhead.  Each thread reads
    the shared source arrays directly (no copy).

    work_items: list of (lens_ra, lens_dec, src_idx_array) tuples.
    Returns (partial_sum_wgt, partial_sum_et).
    """
    PAIR_CHUNK = 500_000
    p_sum_wgt = np.zeros(n_bins)
    p_sum_et = np.zeros(n_bins)

    for l_ra_j, l_dec_j, src_idxs in work_items:
        for c_start in range(0, len(src_idxs), PAIR_CHUNK):
            chunk = src_idxs[c_start:c_start + PAIR_CHUNK]

            s_ra_c = src_ra[chunk];   s_dec_c = src_dec[chunk]
            s_e1_c = src_e1[chunk];   s_e2_c  = src_e2[chunk]
            s_w_c  = src_w[chunk]

            sep = angular_separation(l_ra_j, l_dec_j, s_ra_c, s_dec_c)
            phi = position_angle(l_ra_j, l_dec_j, s_ra_c, s_dec_c)
            et  = tangential_shear(s_e1_c, s_e2_c, phi)

            bin_idx = np.digitize(sep, theta_edges) - 1
            valid = (bin_idx >= 0) & (bin_idx < n_bins)
            if valid.any():
                bv = bin_idx[valid];  wv = s_w_c[valid];  etv = et[valid]
                p_sum_wgt += np.bincount(bv, weights=wv,       minlength=n_bins)
                p_sum_et  += np.bincount(bv, weights=wv * etv, minlength=n_bins)

    return p_sum_wgt, p_sum_et


def measure_stacked_shear(stack_lenses, sources, lens_ra_col, lens_dec_col,
                          _src_arrays=None, n_query_workers=1):
    """
    Measure stacked tangential shear profile for a set of lenses against sources.
    Uses the KiDS-Legacy source catalogue.

    Returns theta_mids (arcmin), gamma_t (mean tangential shear per bin).

    Parallelises KDTree queries (via query_ball_point workers) and the shear
    accumulation loop (via ThreadPoolExecutor — numpy releases the GIL so threads
    run truly parallel on the C code with zero IPC overhead).

    _src_arrays: optional pre-extracted 6-tuple
                 (src_ra, src_dec, src_e1, src_e2, src_w, src_tree)
                 where src_tree is a cKDTree on 3D unit vectors.
    n_query_workers: threads used inside cKDTree.query_ball_point (scipy >=1.6).
                     Set to cpu_count // n_parallel_stacks for full utilisation.
    """
    from concurrent.futures import ThreadPoolExecutor

    # Angular bins (log-spaced)
    theta_edges = np.logspace(
        np.log10(THETA_MIN_ARCMIN), np.log10(THETA_PLATEAU_MAX),
        N_ANGULAR_BINS + 1
    )
    theta_mids = np.sqrt(theta_edges[:-1] * theta_edges[1:])  # geometric mean

    sum_wgt = np.zeros(N_ANGULAR_BINS)
    sum_et = np.zeros(N_ANGULAR_BINS)

    # Chord-length radius for MAX_SEPARATION_ARCMIN (exact great-circle bound)
    max_sep_rad = np.radians(MAX_SEPARATION_ARCMIN / 60.0)
    chord_max = 2.0 * np.sin(max_sep_rad / 2.0)

    if _src_arrays is not None:
        src_ra, src_dec, src_e1, src_e2, src_w, src_tree = _src_arrays
    else:
        src_ra = sources[KIDS_LEGACY_COLUMNS["ra"]].values
        src_dec = sources[KIDS_LEGACY_COLUMNS["dec"]].values
        src_e1 = sources[KIDS_LEGACY_COLUMNS["e1"]].values
        src_e2 = sources[KIDS_LEGACY_COLUMNS["e2"]].values
        src_w = sources[KIDS_LEGACY_COLUMNS["weight"]].values
        src_tree, _ = build_source_tree(src_ra, src_dec)

    n_lenses = len(stack_lenses)
    n_shear_workers = os.cpu_count() or 1

    # Pre-fetch lens coordinate arrays
    l_ra_arr = stack_lenses[lens_ra_col].values
    l_dec_arr = stack_lenses[lens_dec_col].values

    # Pre-vectorize ALL lens positions into 3D unit vectors (no Python loop overhead)
    _l_ra_r   = np.radians(l_ra_arr)
    _l_dec_r  = np.radians(l_dec_arr)
    _cos_dec  = np.cos(_l_dec_r)
    l_xyz_all = np.column_stack([
        _cos_dec * np.cos(_l_ra_r),
        _cos_dec * np.sin(_l_ra_r),
        np.sin(_l_dec_r),
    ])  # shape (n_lenses, 3)
    del _l_ra_r, _l_dec_r, _cos_dec  # free intermediates

    LENS_BATCH = 500          # batch size for KDTree queries (parallel via workers=)

    # Thread pool for shear accumulation — numpy releases the GIL so threads run
    # truly parallel on C code.  Zero pickle overhead, shared memory, ~10 GB total
    # instead of 40+ GB with ProcessPoolExecutor on Windows (spawn, not fork).
    with ThreadPoolExecutor(max_workers=n_shear_workers) as pool:
        for batch_start in range(0, n_lenses, LENS_BATCH):
            batch_end   = min(batch_start + LENS_BATCH, n_lenses)
            batch_xyz   = l_xyz_all[batch_start:batch_end]
            batch_ra    = l_ra_arr[batch_start:batch_end]
            batch_dec   = l_dec_arr[batch_start:batch_end]

            # KDTree query — already parallel via workers=n_query_workers
            neighbors = src_tree.query_ball_point(batch_xyz, r=chord_max, workers=n_query_workers)
            neighbors = [x if x is not None else [] for x in neighbors]

            # Build work items: (lens_ra, lens_dec, src_indices_array) per non-empty lens
            work_items = []
            for local_j, src_list in enumerate(neighbors):
                if len(src_list) == 0:
                    continue
                work_items.append((
                    float(batch_ra[local_j]),
                    float(batch_dec[local_j]),
                    np.asarray(src_list, dtype=np.int64),
                ))

            if not work_items:
                continue

            # Split work_items evenly across n_shear_workers threads
            thread_chunks = [[] for _ in range(n_shear_workers)]
            for i, item in enumerate(work_items):
                thread_chunks[i % n_shear_workers].append(item)
            thread_chunks = [c for c in thread_chunks if c]  # drop empty

            # Dispatch to thread pool and accumulate partial results
            futures = [
                pool.submit(_shear_thread_worker, chunk,
                            src_ra, src_dec, src_e1, src_e2, src_w,
                            theta_edges, N_ANGULAR_BINS)
                for chunk in thread_chunks
            ]
            for f in futures:
                p_wgt, p_et = f.result()
                sum_wgt += p_wgt
                sum_et  += p_et

    # Compute weighted mean
    gamma_t = np.where(sum_wgt > 0, sum_et / sum_wgt, np.nan)

    return theta_mids, gamma_t


def _stack_checkpoint_path(stacks_dir, sample, stack):
    """Return the path for an individual stack checkpoint JSON file."""
    safe = (stack["Mstar_bin"] + "__" + stack["R_G_bin"]).replace("\u2013", "-").replace(
        " ", "_").replace("/", "_").replace(".", "p")
    return os.path.join(stacks_dir, f"{sample}__{safe}.json")


def _process_stack_worker(stack, src_arrays, ra_col, dec_col, checkpoint_path=None,
                          n_query_workers=1):
    """Top-level worker for parallel shear stacking (process-based).

    src_arrays: 5-tuple (ra, dec, e1, e2, w) — pickled per worker.
    Each worker builds its own cKDTree.  n_jobs capped at MAX_PARALLEL_STACKS so
    peak footprint stays safe; n_query_workers threads inside query_ball_point
    provide within-stack parallelism (n_jobs × n_query_workers ≈ cpu_count).

    checkpoint_path: if given, the result is written atomically to this JSON
                     file immediately on completion before returning.
    """
    import traceback as _tb
    import logging as _logging
    _wlog = _logging.getLogger("cc14.worker")

    stack_id = f"{stack['R_G_bin']}_{stack['Mstar_bin']}"
    try:
        _wlog.info("[worker] START  stack=%s  n_lenses=%d  n_query_workers=%d",
                   stack_id, stack["n_lenses"], n_query_workers)
        src_ra, src_dec, src_e1, src_e2, src_w = src_arrays
        _wlog.info("[worker] building cKDTree for stack=%s ...", stack_id)
        src_tree, _ = build_source_tree(src_ra, src_dec)
        _wlog.info("[worker] cKDTree built for stack=%s, starting shear measurement", stack_id)
        full_arrays = (src_ra, src_dec, src_e1, src_e2, src_w, src_tree)
        theta_mids, gamma_t = measure_stacked_shear(
            stack["lenses"], None, ra_col, dec_col, _src_arrays=full_arrays,
            n_query_workers=n_query_workers
        )
        _wlog.info("[worker] shear done for stack=%s, extracting plateau", stack_id)
        A_theta, ci_low, ci_high, rmse, r2 = extract_plateau_amplitude(gamma_t, theta_mids)
        result = {
            "stack_id": stack_id,
            "R_G_bin": stack["R_G_bin"],
            "Mstar_bin": stack["Mstar_bin"],
            "A_theta": A_theta,
            "A_theta_CI_low": ci_low,
            "A_theta_CI_high": ci_high,
            "rmse_flat": rmse,
            "R2_flat": r2,
            "n_lenses": stack["n_lenses"],
            "claimable": True,
            "R_G_mid": stack["R_G_mid"],
        }
        if checkpoint_path is not None:
            # Atomic write: write to a temp file then rename to avoid partial reads
            tmp = checkpoint_path + ".tmp"
            with open(tmp, "w") as f:
                json.dump(result, f)
            os.replace(tmp, checkpoint_path)
        _wlog.info("[worker] DONE   stack=%s  A_theta=%.4f", stack_id, A_theta or float("nan"))
        return result

    except Exception as _exc:
        _trace = _tb.format_exc()
        _wlog.error("[worker] FAILED stack=%s: %s\n%s", stack_id, _exc, _trace)
        # Write error file alongside checkpoint so we can inspect it
        if checkpoint_path is not None:
            _err_path = checkpoint_path + ".err"
            try:
                with open(_err_path, "w") as _ef:
                    _ef.write(f"stack_id: {stack_id}\nerror: {_exc}\n\n{_trace}")
            except Exception:
                pass
        raise


def compute_f_MW(R_G_mid, R_seam, eta, mass_bin):
    """
    Compute binary activation fraction f_MW.
    R_MW = R_seam × (M*/M_ref)^η
    f_MW = 1 if R_G > R_MW, else 0.
    """
    log_m_mid = (mass_bin["log_m_lo"] + mass_bin["log_m_hi"]) / 2.0
    M_star = 10**log_m_mid
    R_MW = R_seam * (M_star / M_REF)**eta
    return float(R_G_mid > R_MW), R_MW


# ==============================================================================
# WLS REGRESSION (same as CC-5 t3b_pooled_regression.py)
# ==============================================================================

def wls_fit(X, y, w):
    """Weighted least squares. Returns beta, yhat, rss, aic, cov, se."""
    n, k = X.shape
    W = np.diag(w)
    XtW = X.T @ W
    XtWX = XtW @ X
    XtWy = XtW @ y

    try:
        XtWX_inv = np.linalg.inv(XtWX)
        beta = XtWX_inv @ XtWy
    except np.linalg.LinAlgError:
        beta = np.linalg.lstsq(XtWX, XtWy, rcond=None)[0]
        XtWX_inv = np.linalg.pinv(XtWX)

    yhat = X @ beta
    resid = y - yhat
    rss = float(np.sum(w * resid**2))
    aic = n * np.log(max(rss / n, 1e-300)) + 2 * k

    dof = max(n - k, 1)
    sigma2 = rss / dof
    cov = sigma2 * XtWX_inv
    se = np.sqrt(np.maximum(np.diag(cov), 0))

    return beta, yhat, rss, aic, cov, se


def aicc(aic_val, n, k):
    """Finite-sample AIC correction. Returns NaN when n <= k+1."""
    denom = n - k - 1
    if denom <= 0:
        return float("nan")
    return aic_val + 2.0 * k * (k + 1) / denom


def build_design_matrices(df, mass_bin_labels):
    """Build null and activation design matrices with per-bin indicators."""
    n = len(df)
    M = len(mass_bin_labels)

    X_null = np.zeros((n, 2 * M))
    X_act = np.zeros((n, 3 * M))

    col_null, col_act = [], []

    for mi, mb in enumerate(mass_bin_labels):
        indicator = (df["Mstar_bin"] == mb).to_numpy().astype(float)
        rg_col = indicator * df["R_G_mid"].to_numpy()
        fmw_col = indicator * df["f_MW"].to_numpy()

        X_null[:, 2*mi] = indicator
        X_null[:, 2*mi+1] = rg_col
        col_null += [f"a_{mb}", f"b_{mb}"]

        X_act[:, 3*mi] = indicator
        X_act[:, 3*mi+1] = rg_col
        X_act[:, 3*mi+2] = fmw_col
        col_act += [f"a_{mb}", f"b_{mb}", f"d_{mb}"]

    return X_null, X_act, col_null, col_act


def run_pooled_regression(plateau_df, stack_x_df, R_MW_kpc, eta):
    """
    Run pooled WLS regression at a specific (R_MW, η) point.
    Returns result dict with AIC, coefficients, etc.
    """
    # Merge plateau with activation fractions
    sx_at_point = stack_x_df[
        (stack_x_df["R_MW_kpc"] == R_MW_kpc) & (stack_x_df["eta"] == eta)
    ].copy()

    if len(sx_at_point) == 0:
        return None

    df = pd.merge(
        plateau_df[plateau_df["claimable"] == True],
        sx_at_point[["Mstar_bin", "R_G_bin", "frac_x_gt"]],
        on=["Mstar_bin", "R_G_bin"],
        how="inner"
    )
    df = df.dropna(subset=["A_theta", "R_G_mid", "frac_x_gt"]).reset_index(drop=True)

    if len(df) < 4:
        return None

    # Compute sigma from CI
    sig = (df["A_theta_CI_high"] - df["A_theta_CI_low"]) / 2.0
    sig = sig.replace([np.inf, -np.inf], np.nan)
    pos = sig[sig > 0]
    if len(pos) > 0:
        sig = sig.fillna(pos.median())
        sig[sig <= 0] = pos.min()
    else:
        sig[:] = 1e-3

    y = df["A_theta"].to_numpy()
    w = 1.0 / np.maximum(sig.to_numpy(), 1e-6)**2

    mass_bins_present = sorted(df["Mstar_bin"].unique())
    M = len(mass_bins_present)
    df["f_MW"] = df["frac_x_gt"]

    X_null, X_act, _, _ = build_design_matrices(df, mass_bins_present)

    n = len(df)
    k_null = 2 * M
    k_act = 3 * M

    beta_null, _, rss_null, aic_null, _, se_null = wls_fit(X_null, y, w)
    beta_act, _, rss_act, aic_act, _, se_act = wls_fit(X_act, y, w)

    aicc_null = aicc(aic_null, n, k_null)
    aicc_act = aicc(aic_act, n, k_act)

    delta_aic = aic_null - aic_act
    delta_aicc = aicc_null - aicc_act

    # Per-bin d_m coefficients
    d_coeffs = {}
    for mi, mb in enumerate(mass_bins_present):
        idx = 3 * mi + 2
        if idx < len(beta_act):
            d_val = float(beta_act[idx])
            d_se = float(se_act[idx])
            d_coeffs[mb] = {
                "d_m": d_val,
                "se": d_se,
                "t_stat": d_val / d_se if d_se > 0 else float("nan"),
            }

    return {
        "n_stacks": n,
        "M_bins": M,
        "k_null": k_null,
        "k_act": k_act,
        "rss_null": float(rss_null),
        "rss_act": float(rss_act),
        "aic_null": float(aic_null),
        "aic_act": float(aic_act),
        "delta_aic": float(delta_aic),
        "aicc_null": float(aicc_null) if np.isfinite(aicc_null) else None,
        "aicc_act": float(aicc_act) if np.isfinite(aicc_act) else None,
        "delta_aicc": float(delta_aicc) if np.isfinite(delta_aicc) else None,
        "d_m_summary": d_coeffs,
    }


# ==============================================================================
# FULL GRID SCAN
# ==============================================================================

def run_grid_scan(plateau_df, stacks, results_dir, sample="unknown"):
    """
    Run the full 231-point grid scan computing f_MW and ΔAIC at each point.
    Saves stack_x CSV and scan CSV with sample-specific filenames.
    """
    print("\n" + "="*70)
    print("GRID SCAN: 231-point pre-registered parameter grid")
    print("="*70)

    # Build stack_x: for each (R_seam, eta), compute f_MW for every stack
    stack_x_rows = []

    for R_seam in R_SEAM_VALUES:
        for eta_val in ETA_VALUES:
            for _, row in plateau_df.iterrows():
                mb_label = row["Mstar_bin"]
                # Find matching mass bin config
                mbin = None
                for m in MASS_BINS:
                    if m["label"] == mb_label:
                        mbin = m
                        break
                if mbin is None:
                    continue

                f_mw, R_MW = compute_f_MW(row["R_G_mid"], R_seam, eta_val, mbin)
                stack_x_rows.append({
                    "Mstar_bin": mb_label,
                    "R_G_bin": row["R_G_bin"],
                    "R_G_mid": row["R_G_mid"],
                    "n_lenses": row.get("n_lenses", 0),
                    "frac_x_gt": f_mw,
                    "R_MW_kpc": float(R_seam),
                    "eta": float(eta_val),
                    "R_MW_threshold": float(R_MW),
                })

    stack_x_df = pd.DataFrame(stack_x_rows)
    stack_x_path = os.path.join(results_dir, f"quantile_stack_x__kids_legacy_{sample}.csv")
    stack_x_df.to_csv(stack_x_path, index=False)
    print(f"  Saved: {stack_x_path}")

    # Run regression at each grid point
    scan_results = []
    best_daic = -np.inf
    best_params = None

    log.info("Running 231-point grid scan...")
    _rseam_iter = tqdm(R_SEAM_VALUES, desc="  R_seam grid", unit="pt") if TQDM_AVAILABLE else R_SEAM_VALUES
    for R_seam in _rseam_iter:
        for eta_val in ETA_VALUES:
            result = run_pooled_regression(plateau_df, stack_x_df, float(R_seam), float(eta_val))
            if result is None:
                continue

            scan_results.append({
                "R_seam": float(R_seam),
                "eta": float(eta_val),
                "delta_aic": result["delta_aic"],
                "delta_aicc": result.get("delta_aicc"),
                "n_stacks": result["n_stacks"],
            })

            if result["delta_aic"] > best_daic:
                best_daic = result["delta_aic"]
                best_params = {
                    "R_seam": float(R_seam),
                    "eta": float(eta_val),
                    "result": result,
                }

    scan_df = pd.DataFrame(scan_results)
    scan_path = os.path.join(results_dir, f"quantile_scan__kids_legacy_{sample}.csv")
    scan_df.to_csv(scan_path, index=False)
    print(f"  Saved: {scan_path}")
    print(f"  Grid points computed: {len(scan_results)}")

    if best_params:
        print(f"\n  BEST FIT: R_seam={best_params['R_seam']:.1f}, eta={best_params['eta']:.2f}")
        print(f"  ΔAIC  = {best_params['result']['delta_aic']:.2f}")
        if best_params['result'].get('delta_aicc') is not None:
            print(f"  ΔAICc = {best_params['result']['delta_aicc']:.2f}")
        else:
            print(f"  ΔAICc = still undefined (n={best_params['result']['n_stacks']}, k_act={best_params['result']['k_act']})")
        print(f"  n_stacks = {best_params['result']['n_stacks']}")

    return best_params, scan_df, stack_x_df


# ==============================================================================
# MAIN PIPELINE
# ==============================================================================

def main():
    parser = argparse.ArgumentParser(
        description="CC-14: Quantile-bin re-run with KiDS-Legacy"
    )
    parser.add_argument("--base-dir", default=DEFAULT_BASE)
    parser.add_argument("--kids-legacy", default=KIDS_LEGACY_PATH_DEFAULT,
                        help="Path to KiDS-Legacy FITS catalogue")
    parser.add_argument("--lens-sample", default="dr5",
                        choices=["dr5", "kids", "both"],
                        help="Which lens sample to use")
    parser.add_argument("--dry-run", action="store_true",
                        help="Check data availability without running")
    parser.add_argument("--verify-columns", action="store_true",
                        help="Just verify KiDS-Legacy column names")
    parser.add_argument("--skip-shear", action="store_true",
                        help="Skip shear measurement, use existing plateau CSVs "
                             "(rebins them into sextiles for the regression only)")
    parser.add_argument("--n-jobs", type=int, default=-1,
                        help="Number of parallel workers for shear stacking "
                             "(-1 = all cores, default=-1 uses all 24 cores)")
    parser.add_argument("--max-stacks", type=int, default=None,
                        help="Limit to first N claimable stacks (for debugging/testing)")
    args = parser.parse_args()

    results_dir = os.path.join(args.base_dir, "results")
    os.makedirs(results_dir, exist_ok=True)

    timestamp = datetime.now().isoformat()

    # Add file handler so all log output is preserved
    log_path = os.path.join(results_dir, "cc14_run.log")
    fh = logging.FileHandler(log_path, mode="a", encoding="utf-8")
    fh.setFormatter(logging.Formatter(_LOG_FORMAT, datefmt=_LOG_DATEFMT))
    logging.getLogger().addHandler(fh)

    import multiprocessing
    n_cpus = multiprocessing.cpu_count()

    log.info("=" * 70)
    log.info("CC-14: Quantile-bin Re-run with KiDS-Legacy")
    log.info(f"  Date: {timestamp}")
    log.info(f"  Base: {args.base_dir}")
    log.info(f"  Lens sample: {args.lens_sample}")
    log.info(f"  Quantile bins: {N_QUANTILE_BINS} (sextiles)")
    log.info(f"  n-jobs arg: {args.n_jobs}  (system CPUs: {n_cpus})")
    log.info(f"  Log file: {log_path}")
    log.info("=" * 70)

    print("="*70)
    print("CC-14: Quantile-bin Re-run with KiDS-Legacy")
    print(f"  Date: {timestamp}")
    print(f"  Base: {args.base_dir}")
    print(f"  Lens sample: {args.lens_sample}")
    print(f"  Quantile bins: {N_QUANTILE_BINS} (sextiles)")
    print(f"  n-jobs: {args.n_jobs}  (system CPUs: {n_cpus})")
    print("="*70)

    # --- Column verification mode ---
    if args.verify_columns:
        verify_columns(args.kids_legacy)
        return

    # --- Check data availability ---
    print("\nChecking data availability...")

    # KiDS-Legacy source catalogue
    if os.path.exists(args.kids_legacy):
        size_gb = os.path.getsize(args.kids_legacy) / 1e9
        print(f"  ✓ KiDS-Legacy: {args.kids_legacy} ({size_gb:.1f} GB)")
    else:
        print(f"  ✗ KiDS-Legacy NOT FOUND: {args.kids_legacy}")
        print("    Run cc_download_kids_legacy.py first")
        if not args.skip_shear:
            sys.exit(1)

    # Lens catalogue
    samples_to_run = ["dr5", "kids"] if args.lens_sample == "both" else [args.lens_sample]

    # Check for existing plateau files (from original pipeline)
    existing_plateaus = {}
    for sample in samples_to_run:
        plateau_path = os.path.join(results_dir, f"lensing_plateau__{sample}.csv")
        if os.path.exists(plateau_path):
            print(f"  ✓ Existing plateau CSV: {plateau_path}")
            existing_plateaus[sample] = plateau_path

    if args.dry_run:
        print("\n[DRY RUN] Data check complete. Ready to proceed.")
        if args.skip_shear:
            print("  --skip-shear mode: Will rebin existing plateaus into sextiles")
        return

    # --- SKIP-SHEAR MODE ---
    # If we don't have a full lens catalogue or want to test the regression
    # framework with existing data rebinned into more bins, we can use the
    # existing plateau CSVs as-is (they already have per-stack amplitudes)
    # and just run the grid scan.
    #
    # NOTE: This does NOT produce new stacks — it uses the same 10 stacks.
    # The REAL power upgrade requires re-measuring shear with KiDS-Legacy
    # sources and sextile bins from the lens catalogue.

    if args.skip_shear:
        print("\n" + "="*70)
        print("SKIP-SHEAR MODE: Using existing plateau CSVs")
        print("  (This tests the regression framework but does NOT produce new stacks)")
        print("  For the actual power upgrade, run WITHOUT --skip-shear")
        print("="*70)

        for sample in samples_to_run:
            if sample not in existing_plateaus:
                print(f"  ERROR: No existing plateau CSV for {sample}")
                continue

            plateau_df = pd.read_csv(existing_plateaus[sample])

            # Add R_G_mid from bin edges
            RG_MIDS = {"1.5\u20133.0": 2.25, "3.0\u20135.0": 4.0,
                        "5.0\u20138.0": 6.5, "8.0\u201312.0": 10.0}
            plateau_df["R_G_mid"] = plateau_df["R_G_bin"].map(RG_MIDS)

            print(f"\n  Sample: {sample.upper()}")
            print(f"  Stacks: {len(plateau_df)} total, "
                  f"{plateau_df['claimable'].sum()} claimable")

            # Run grid scan with existing data
            best, scan_df, stack_x_df = run_grid_scan(plateau_df, None, results_dir, sample=sample)

        return

    # --- FULL PIPELINE MODE ---
    print("\n" + "="*70)
    print("FULL PIPELINE: KiDS-Legacy shear measurement + quantile bins")
    print("="*70)

    # 1. Load KiDS-Legacy source catalogue (only needed columns for speed)
    _src_needed = list({
        KIDS_LEGACY_COLUMNS["ra"], KIDS_LEGACY_COLUMNS["dec"],
        KIDS_LEGACY_COLUMNS["e1"], KIDS_LEGACY_COLUMNS["e2"],
        KIDS_LEGACY_COLUMNS["weight"],
    })
    log.info("Loading KiDS-Legacy source catalogue (%d columns: %s)...",
             len(_src_needed), _src_needed)
    print("\nLoading KiDS-Legacy source catalogue...")
    print(f"  (Loading {len(_src_needed)} columns from 40.9M sources: {_src_needed})")

    sources = load_fits_table(args.kids_legacy, columns=_src_needed)
    print(f"  Loaded: {len(sources)} sources")
    print(f"  Columns: {list(sources.columns)}")

    # Apply quality cuts
    w_col = KIDS_LEGACY_COLUMNS["weight"]
    if w_col in sources.columns:
        sources = sources[sources[w_col] > 0].copy()
        print(f"  After weight>0 cut: {len(sources)} sources")

    # 2. For each lens sample, run the pipeline
    all_results = {}

    for sample in samples_to_run:
        print(f"\n{'='*50}")
        print(f"  LENS SAMPLE: {sample.upper()}")
        print(f"{'='*50}")

        # Find lens catalogue
        # The lens catalogue paths depend on the original pipeline structure
        # Try several possible locations
        lens_file = find_file(args.base_dir, LENS_CATALOGUES[sample]["search_patterns"])

        if lens_file is None:
            # Fallback: try to reconstruct from the existing plateau CSV
            # by using the original pipeline's lens positions
            print(f"  WARNING: Lens catalogue not found for {sample}")
            print(f"  Searched: {LENS_CATALOGUES[sample]['search_patterns']}")
            print(f"  To proceed, either:")
            print(f"    1. Place the lens catalogue FITS file in {args.base_dir}/data/")
            print(f"    2. Or provide the path via the data registry")
            continue

        print(f"  Lens catalogue: {lens_file}")
        lenses = load_fits_table(lens_file)
        print(f"  Loaded: {len(lenses)} lenses")

        # Identify columns (try common names)
        mass_col = None
        size_col = None
        ra_col = None
        dec_col = None

        for col in lenses.columns:
            cl = col.lower()
            # Skip bin-label columns (string dtype or _bin suffix) for numeric cols
            is_bin_col = cl.endswith("_bin") or (
                hasattr(lenses[col], "dtype") and str(lenses[col].dtype) in ("object", "string", "large_string")
            )
            if not is_bin_col:
                if "mstar" in cl or "stellar_mass" in cl or "logm" in cl:
                    mass_col = col
                if "r_g" in cl or "r_eff" in cl or "half_light" in cl or "re_" in cl:
                    size_col = col
            if cl in ["raj2000", "ra", "ra_gal", "ra_lens"]:
                ra_col = col
            if cl in ["decj2000", "dec", "dec_gal", "dec_lens"]:
                dec_col = col

        # --- R_G_kpc fallback: compute from A_WORLD + Z_LENS (DR5 catalogues) ---
        if size_col is None:
            a_world_col = next((c for c in lenses.columns if c.upper() == "A_WORLD"), None)
            z_col = next((c for c in lenses.columns if c.upper() in ("Z_LENS", "Z_B")), None)
            if a_world_col and z_col:
                log.info("R_G_kpc not found — computing from %s + %s using Planck15 cosmology",
                         a_world_col, z_col)
                print(f"  R_G_kpc not found — computing from {a_world_col} + {z_col} "
                      f"using Planck15 cosmology...")
                try:
                    from astropy.cosmology import Planck15
                    import astropy.units as u_astropy
                    z_vals = lenses[z_col].values.astype(float)
                    a_deg = lenses[a_world_col].values.astype(float)
                    # Chunk to avoid astropy memory spike for 9M rows
                    CHUNK = 500_000
                    D_A_kpc = np.empty(len(z_vals), dtype=np.float64)
                    for _i in range(0, len(z_vals), CHUNK):
                        _sl = slice(_i, _i + CHUNK)
                        D_A_kpc[_sl] = Planck15.angular_diameter_distance(
                            z_vals[_sl]).to(u_astropy.kpc).value
                    lenses["R_G_kpc"] = np.radians(a_deg) * D_A_kpc
                    size_col = "R_G_kpc"
                    log.info("  R_G_kpc computed: median=%.2f kpc, range=%.2f–%.2f kpc",
                             float(np.nanmedian(lenses["R_G_kpc"])),
                             float(np.nanpercentile(lenses["R_G_kpc"], 1)),
                             float(np.nanpercentile(lenses["R_G_kpc"], 99)))
                    print(f"  R_G_kpc: median={np.nanmedian(lenses['R_G_kpc']):.2f} kpc, "
                          f"p1–p99={np.nanpercentile(lenses['R_G_kpc'], 1):.2f}–"
                          f"{np.nanpercentile(lenses['R_G_kpc'], 99):.2f} kpc")
                except Exception as exc:
                    log.error("Failed to compute R_G_kpc from A_WORLD: %s", exc)

        # R_G quality cut: remove artifacts/stars with unphysical sizes
        if size_col and size_col in lenses.columns:
            rg_cut = 15.0
            n_before = len(lenses)
            lenses = lenses[(lenses[size_col] >= 0.5) & (lenses[size_col] <= rg_cut)].copy()
            print(f"  R_G quality cut [0.5, {rg_cut}] kpc: {n_before} -> {len(lenses)} ({n_before - len(lenses)} removed)")

        if not all([mass_col, size_col, ra_col, dec_col]):
            print(f"  ERROR: Could not identify required columns")
            print(f"  Found: mass={mass_col}, size={size_col}, ra={ra_col}, dec={dec_col}")
            print(f"  Available: {list(lenses.columns)}")
            continue

        print(f"  Column mapping: mass={mass_col}, size={size_col}, ra={ra_col}, dec={dec_col}")

        # Rename for consistency
        lenses = lenses.rename(columns={mass_col: "log_Mstar", size_col: "R_G_kpc"})
        ra_col_final = ra_col
        dec_col_final = dec_col

        # 3. Bin lenses into mass × sextile bins
        print(f"\n  Binning lenses into {len(MASS_BINS)} mass × {N_QUANTILE_BINS} sextile bins...")
        stacks = bin_lenses_quantile(lenses)

        n_claimable = sum(1 for s in stacks if s["claimable"])
        n_total = len(stacks)
        print(f"  Total stacks: {n_total}")
        print(f"  Claimable (n≥{MIN_LENSES_PER_STACK}): {n_claimable}")

        for s in stacks:
            flag = "✓" if s["claimable"] else "✗"
            print(f"    {flag} {s['Mstar_bin']} × {s['R_G_bin']}: "
                  f"n={s['n_lenses']}, R_G_mid={s['R_G_mid']:.2f}")

        # 4. Measure stacked shear for each stack
        n_jobs = args.n_jobs
        print(f"\n  Measuring stacked tangential shear profiles...")
        print(f"  (Slow part — ~{n_claimable * 5}-{n_claimable * 15} min serial; "
              f"n_jobs={n_jobs})")

        # Extract source arrays as contiguous numpy (pickled once per worker).
        # Workers are PROCESSES (not threads) — each builds its own cKDTree.
        # Peak memory per worker: ~2.6 GB arrays + ~1 GB tree-build intermediates + ~5 GB tree ≈ 8-10 GB/worker.
        # MAX_PARALLEL_STACKS=1: single worker uses all 24 cores via query_ball_point workers=n_query_workers.
        # Prove one stack completes end-to-end before scaling up.
        # (was 3 — caused OOM when dense stacks hit shear measurement simultaneously)
        MAX_PARALLEL_STACKS = 1
        log.info("Extracting source arrays for process-based workers (cap=%d)...",
                 MAX_PARALLEL_STACKS)
        _src_ra  = np.ascontiguousarray(sources[KIDS_LEGACY_COLUMNS["ra"]].values)
        _src_dec = np.ascontiguousarray(sources[KIDS_LEGACY_COLUMNS["dec"]].values)
        _src_e1  = np.ascontiguousarray(sources[KIDS_LEGACY_COLUMNS["e1"]].values)
        _src_e2  = np.ascontiguousarray(sources[KIDS_LEGACY_COLUMNS["e2"]].values)
        _src_w   = np.ascontiguousarray(sources[KIDS_LEGACY_COLUMNS["weight"]].values)
        src_arrays = (_src_ra, _src_dec, _src_e1, _src_e2, _src_w)

        # Per-stack checkpoint directory — each completed stack writes here immediately.
        stacks_dir = os.path.join(results_dir, "cc14_stacks")
        os.makedirs(stacks_dir, exist_ok=True)

        non_claimable_rows = [
            {
                "stack_id": f"{stack['R_G_bin']}_{stack['Mstar_bin']}",
                "R_G_bin": stack["R_G_bin"],
                "Mstar_bin": stack["Mstar_bin"],
                "A_theta": None,
                "A_theta_CI_low": None,
                "A_theta_CI_high": None,
                "rmse_flat": None,
                "R2_flat": None,
                "n_lenses": stack["n_lenses"],
                "claimable": False,
                "R_G_mid": stack["R_G_mid"],
            }
            for stack in stacks if not stack["claimable"]
        ]
        claimable_stacks = [s for s in stacks if s["claimable"]]
        if args.max_stacks is not None:
            claimable_stacks = claimable_stacks[:args.max_stacks]
            log.info("--max-stacks %d: limiting to %d claimable stacks for testing",
                     args.max_stacks, len(claimable_stacks))

        # Resume support: load any stacks that already completed in a prior run.
        already_done = {}
        for stack in claimable_stacks:
            cp = _stack_checkpoint_path(stacks_dir, sample, stack)
            if os.path.exists(cp):
                try:
                    sid = f"{stack['R_G_bin']}_{stack['Mstar_bin']}"
                    with open(cp) as f:
                        already_done[sid] = json.load(f)
                    log.info("  Resuming — found checkpoint: %s", os.path.basename(cp))
                except Exception:
                    pass  # corrupt checkpoint — will recompute

        remaining_stacks = [s for s in claimable_stacks
                            if f"{s['R_G_bin']}_{s['Mstar_bin']}" not in already_done]
        if already_done:
            print(f"  Resuming: {len(already_done)} stacks already done, "
                  f"{len(remaining_stacks)} remaining.")
            log.info("Resume: %d done, %d remaining", len(already_done), len(remaining_stacks))

        n_remaining = len(remaining_stacks)
        if n_jobs == 1:
            # Serial: single process uses all cores via query_ball_point workers
            serial_qw = os.cpu_count() or 1
            log.info("Serial mode: 1 stack at a time, query_workers=%d (all cores)", serial_qw)
            new_rows = []
            for si, stack in enumerate(remaining_stacks):
                cp = _stack_checkpoint_path(stacks_dir, sample, stack)
                log.info("Stack %d/%d: %s x %s (n=%d)",
                         si+1, n_remaining, stack['Mstar_bin'], stack['R_G_bin'], stack['n_lenses'])
                print(f"\n  Stack {si+1}/{n_remaining}: {stack['Mstar_bin']} x "
                      f"{stack['R_G_bin']} (n={stack['n_lenses']})")
                new_rows.append(
                    _process_stack_worker(stack, src_arrays, ra_col_final, dec_col_final,
                                         checkpoint_path=cp, n_query_workers=serial_qw)
                )
                log.info("Stack %d/%d complete — saved %s", si+1, n_remaining, os.path.basename(cp))
        else:
            from joblib import Parallel, delayed
            effective_jobs = min(n_jobs if n_jobs > 0 else os.cpu_count(),
                                 MAX_PARALLEL_STACKS, max(n_remaining, 1))
            # n_query_workers=1: single-threaded queries per worker to minimize RAM spikes.
            # (query_ball_point internal threading caused OOM when multiple processes ran in parallel)
            n_query_workers = 1
            log.info("Parallel shear stacking: %d workers × %d query-threads = %d total threads "
                     "(cap=%d, ~%d GB peak)",
                     effective_jobs, n_query_workers, effective_jobs * n_query_workers,
                     MAX_PARALLEL_STACKS, effective_jobs * 5)
            print(f"  Parallel workers: {effective_jobs} × {n_query_workers} query-threads "
                  f"= {effective_jobs * n_query_workers} total threads  "
                  f"(processing {n_remaining} stacks, each builds own cKDTree ~5 GB)",
                  flush=True)
            new_rows = Parallel(n_jobs=effective_jobs, prefer="processes")(
                delayed(_process_stack_worker)(
                    stack, src_arrays, ra_col_final, dec_col_final,
                    checkpoint_path=_stack_checkpoint_path(stacks_dir, sample, stack),
                    n_query_workers=n_query_workers
                )
                for stack in remaining_stacks
            )
            log.info("Parallel shear stacking complete: %d new stacks done", len(new_rows))

        # Merge resumed + newly computed rows
        claimable_rows = list(already_done.values()) + new_rows

        plateau_rows = non_claimable_rows + claimable_rows

        plateau_df = pd.DataFrame(plateau_rows)
        plateau_path = os.path.join(results_dir, f"quantile_plateau__kids_legacy_{sample}.csv")
        plateau_df.to_csv(plateau_path, index=False)
        print(f"\n  Saved: {plateau_path}")

        # 5. Run grid scan
        best, scan_df, stack_x_df = run_grid_scan(plateau_df, stacks, results_dir, sample=sample)

        # 6. Save comprehensive results
        sample_result = {
            "sample": sample,
            "source_catalogue": "KiDS-Legacy DR5",
            "n_sources": len(sources),
            "n_lenses": len(lenses),
            "n_stacks_total": n_total,
            "n_stacks_claimable": n_claimable,
            "binning": f"{N_QUANTILE_BINS} sextile bins per mass bin",
            "best_fit": best,
            "n_k_status": {
                "n": n_claimable,
                "k_null": 2 * len(MASS_BINS),
                "k_act": 3 * len(MASS_BINS),
                "n_minus_k_minus_1": n_claimable - 3 * len(MASS_BINS) - 1,
                "aicc_defined": n_claimable > 3 * len(MASS_BINS) + 1,
            },
        }
        all_results[sample] = sample_result

    # 7. Save master results
    master_output = {
        "task": "CC-14: Quantile-bin re-run with KiDS-Legacy",
        "date": timestamp,
        "description": "Re-run activation test with sextile R_G bins and KiDS-Legacy sources",
        "configuration": {
            "n_quantile_bins": N_QUANTILE_BINS,
            "mass_bins": [m["label"] for m in MASS_BINS],
            "grid_R_seam": f"{R_SEAM_VALUES[0]:.1f} to {R_SEAM_VALUES[-1]:.1f} step 0.5",
            "grid_eta": f"{ETA_VALUES[0]:.2f} to {ETA_VALUES[-1]:.2f} step 0.05",
            "source_catalogue": "KiDS-Legacy DR5 (40.9M sources)",
        },
        "results": all_results,
    }

    # Save one JSON per sample, plus a combined file
    for s_name, s_res in all_results.items():
        per_sample_output = {**master_output, "results": {s_name: s_res}}
        per_path = os.path.join(results_dir, f"quantile_rerun_kids_legacy_{s_name}.json")
        with open(per_path, "w") as f:
            json.dump(per_sample_output, f, indent=2, default=str)
        print(f"[saved] {per_path}")
    combined_path = os.path.join(results_dir, "quantile_rerun_kids_legacy.json")
    with open(combined_path, "w") as f:
        json.dump(master_output, f, indent=2, default=str)
    print(f"[saved] {combined_path}")

    # Summary
    print("\n" + "="*70)
    print("SUMMARY")
    print("="*70)
    for sample, res in all_results.items():
        nk = res["n_k_status"]
        print(f"\n  {sample.upper()}:")
        print(f"    Stacks: {res['n_stacks_claimable']} claimable / {res['n_stacks_total']} total")
        print(f"    n={nk['n']}, k_act={nk['k_act']}, n-k-1={nk['n_minus_k_minus_1']}")
        print(f"    AICc defined: {'YES ✓' if nk['aicc_defined'] else 'NO ✗'}")
        if res.get("best_fit"):
            bf = res["best_fit"]
            print(f"    Best fit: R_seam={bf['R_seam']:.1f}, eta={bf['eta']:.2f}")
            print(f"    ΔAIC = {bf['result']['delta_aic']:.2f}")
            if bf['result'].get('delta_aicc') is not None:
                print(f"    ΔAICc = {bf['result']['delta_aicc']:.2f}")


if __name__ == "__main__":
    main()
