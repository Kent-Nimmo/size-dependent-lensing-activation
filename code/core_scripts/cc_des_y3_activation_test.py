#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
CC-8/9: DES Y3 Activation Test — Independent Validation
=========================================================

PURPOSE:
    Test the activation prediction on DES Y3 data — the first truly independent
    source-shear catalogue (different telescope, pipeline, and sky coverage).
    This is a pre-registered fallback dataset (Fallback #2 in the protocol).

    The test uses FROZEN parameters from the KiDS training phase:
      R_MW = 5.0 kpc, η = 0.0  (KiDS best-fit)

    If ΔAIC > 0 on DES Y3 with frozen parameters, the activation signal
    generalises beyond KiDS — the strongest possible validation.

WHAT THIS SCRIPT DOES:
    1. Loads the DES Y3 metacalibration shape catalogue (source shears)
    2. Loads a DES lens catalogue (Gold or MagLim) with stellar masses + sizes
    3. Bins lenses into the same 3 mass bins with sextile R_G bins
    4. Measures stacked tangential shear profiles using DES Y3 source shears
       → Uses cKDTree (built once) with batched query_ball_point (workers=-1)
    5. CHECKPOINTS each stack to disk — crashes don't lose work
    6. Extracts plateau amplitudes A_θ for each stack
    7. Tests activation with 4 parameter sets (frozen, DR5 best-fit, quantile, grid)
    8. Parametric bootstrap (10K iterations) on quantile data
    9. Saves all results

DATA FILES:
    G:\DES_Y3\DESY3_metacal_v03-004.h5       (399M sources)
    G:\DES_Y3\DES_Y3_lens_catalogue.fits      (lens catalogue)

LENS COLUMN MAPPING (DES_Y3_lens_catalogue.fits):
    ra                → ra
    dec               → dec
    r_half_kpc        → R_G_kpc  (already in kpc, use directly)
    log_mstar_bell03  → log_Mstar
    zmean_sof         → photo_z
    extended_class_sof→ galaxy flag (keep >= 2)

DEPENDENCIES:
    pip install numpy pandas h5py astropy scipy

USAGE:
    python cc_des_y3_activation_test.py --dry-run
    python cc_des_y3_activation_test.py --max-sources 1000000
    python cc_des_y3_activation_test.py

OUTPUT:
    results/des_y3_activation_test.json
    results/des_y3_plateau.csv
    results/des_y3_scan.csv
    results/des_y3_stacks/{stack_id}.json  (one per stack — crash-safe)
"""

import os
import sys
import json
import gc
import argparse
import warnings
import numpy as np
import pandas as pd
from datetime import datetime

try:
    import psutil as _psutil
except ImportError:
    _psutil = None

# Force UTF-8 output on Windows (avoids cp1252 encode errors for → × etc.)
# line_buffering=True keeps progress prints visible in real time.
if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace", line_buffering=True)

warnings.filterwarnings("ignore", category=RuntimeWarning)

# ==============================================================================
# CONFIGURATION
# ==============================================================================

DEFAULT_BASE = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))

DES_Y3_DIR_DEFAULT      = r"G:\DES_Y3"
DES_METACAL_FILENAME    = "DESY3_metacal_v03-004.h5"
DES_LENS_FILENAME       = "DES_Y3_lens_catalogue.fits"
RUN_STATUS_FILENAME     = "des_y3_run_status.json"
DEFAULT_RANDOM_SEED     = 42
DEFAULT_KDTREE_WORKERS  = 8
DEFAULT_VALIDATE_STACKS = 3
DEFAULT_PARTIAL_CHECKPOINT_EVERY = 250

# FROZEN parameters — KiDS pre-registered (primary test)
FROZEN_R_MW = 5.0
FROZEN_ETA  = 0.0

# Additional parameter sets
QUANTILE_R_MW = 6.5   # quantile best-fit
QUANTILE_ETA  = 0.1
ORIGINAL_R_MW = 7.0   # original KiDS best-fit
ORIGINAL_ETA  = 0.0

# Mass bins (pre-registered, same as KiDS)
MASS_BINS = [
    {"label": "10.2\u201310.5", "log_m_lo": 10.2, "log_m_hi": 10.5},
    {"label": "10.5\u201310.8", "log_m_lo": 10.5, "log_m_hi": 10.8},
    {"label": "10.8\u201311.1", "log_m_lo": 10.8, "log_m_hi": 11.1},
]

N_QUANTILE_BINS      = 6       # sextile bins per mass bin
M_REF                = 6e10    # reference mass for mass-scaling

# Lensing measurement parameters
THETA_PLATEAU_MIN    = 5.0     # arcmin
THETA_PLATEAU_MAX    = 30.0    # arcmin
N_ANGULAR_BINS       = 15
MAX_SEPARATION_ARCMIN = 32.0  # arcmin — just above 30' plateau max
MIN_LENSES_PER_STACK = 50

# R_G quality cut (kpc)
RG_CUT_LO = 0.5
RG_CUT_HI = 15.0

# Grid scan range
R_SEAM_VALUES = np.arange(2.0, 12.5, 0.5)
ETA_VALUES    = np.arange(-0.25, 0.30, 0.05)

# KDTree batch size — 500 lenses per query_ball_point call
# 500 × ~50K pairs = 25M pairs → ~200MB intermediates per GPU batch (fits in 24GB)
KDTREE_BATCH = 200   # Reduced from 500 to prevent GPU OOM at high pair counts

# Bootstrap iterations
N_BOOTSTRAP = 10_000


# ==============================================================================
# CHECKPOINT HELPERS
# ==============================================================================

def stack_checkpoint_path(results_dir, stack_id):
    stacks_dir = os.path.join(results_dir, "des_y3_stacks")
    os.makedirs(stacks_dir, exist_ok=True)
    safe_id = stack_id.replace("\u2013", "_").replace(" ", "_").replace("/", "_")
    return os.path.join(stacks_dir, f"{safe_id}.json")


def load_checkpoint(path):
    if os.path.exists(path):
        with open(path, "r") as f:
            return json.load(f)
    return None


def save_checkpoint(path, data):
    with open(path, "w") as f:
        json.dump(data, f, indent=2, default=str)


def run_status_path(results_dir):
    return os.path.join(results_dir, RUN_STATUS_FILENAME)


def reset_run_status(results_dir):
    path = run_status_path(results_dir)
    if os.path.exists(path):
        os.remove(path)
    return path


def update_run_status(results_dir, **fields):
    """
    Persist coarse-grained runtime status so long DES runs can be monitored
    without attaching to the console.
    """
    path = run_status_path(results_dir)
    current = {}
    if os.path.exists(path):
        try:
            with open(path, "r") as f:
                current = json.load(f)
        except Exception:
            current = {}

    current.update(fields)
    current["updated_at"] = datetime.now().isoformat()
    with open(path, "w") as f:
        json.dump(current, f, indent=2, default=str)
    return path


def get_memory_stats():
    if _psutil is None:
        return {}
    proc = _psutil.Process(os.getpid())
    with proc.oneshot():
        mem = proc.memory_info()
        stats = {
            "rss_gb": round(mem.rss / 1e9, 2),
            "vms_gb": round(mem.vms / 1e9, 2),
        }
        try:
            full = proc.memory_full_info()
            if hasattr(full, "uss"):
                stats["uss_gb"] = round(full.uss / 1e9, 2)
        except Exception:
            pass
        return stats


def log_memory(label, results_dir=None, **fields):
    stats = get_memory_stats()
    if stats:
        extra = f", USS={stats['uss_gb']:.2f} GB" if "uss_gb" in stats else ""
        print(f"  [mem] {label}: RSS={stats['rss_gb']:.2f} GB, VMS={stats['vms_gb']:.2f} GB{extra}")
    if results_dir is not None:
        update_run_status(results_dir, memory_label=label, **stats, **fields)
    return stats


def max_sep_3d_radius():
    max_sep_rad = np.radians(MAX_SEPARATION_ARCMIN / 60.0)
    return 2.0 * np.sin(max_sep_rad / 2.0)


def lens_xyz_from_radec(ra_deg, dec_deg):
    ra_r = np.radians(np.asarray(ra_deg, dtype=np.float64))
    dec_r = np.radians(np.asarray(dec_deg, dtype=np.float64))
    cos_d = np.cos(dec_r)
    return np.column_stack([
        cos_d * np.cos(ra_r),
        cos_d * np.sin(ra_r),
        np.sin(dec_r),
    ])


def is_complete_checkpoint(data):
    return bool(data) and data.get("checkpoint_kind") == "complete"


def is_partial_checkpoint(data):
    return bool(data) and data.get("checkpoint_kind") == "partial"


def parse_int_list(text):
    if text is None:
        return None
    raw = str(text).strip()
    if not raw or raw.lower() == "all":
        return None
    values = []
    for part in raw.split(","):
        item = part.strip()
        if item:
            values.append(int(item))
    return values


# ==============================================================================
# DES Y3 METACALIBRATION LOADER
# ==============================================================================

def load_des_metacal(des_dir, max_sources=None):
    """
    Load DES Y3 metacalibration shape catalogue from HDF5.
    Group: catalog/unsheared/
    Columns: ra, dec, e_1, e_2, weight, T, snr, flags
    Returns compact numpy arrays + mean metacal response R.
    """
    import h5py

    metacal_path = os.path.join(des_dir, DES_METACAL_FILENAME)
    if not os.path.exists(metacal_path):
        raise FileNotFoundError(f"DES metacal file not found: {metacal_path}")

    print(f"\n  Loading DES Y3 metacalibration: {metacal_path}")
    print(f"  File size: {os.path.getsize(metacal_path) / 1e9:.1f} GB")

    with h5py.File(metacal_path, "r") as f:
        print(f"  HDF5 top-level keys: {list(f.keys())}")

        # Locate data group — standard DES Y3 is catalog/unsheared
        possible_groups = ["catalog/unsheared", "catalog", ""]
        data_group = None
        for grp in possible_groups:
            try:
                g = f[grp] if grp else f
                cols = list(g.keys())
                if any(c in cols for c in ["e_1", "e1", "ra", "RA"]):
                    data_group = grp
                    break
            except (KeyError, ValueError):
                continue

        if data_group is None:
            def show_structure(g, prefix="", depth=0):
                if depth > 3:
                    return
                for key in list(g.keys())[:20]:
                    item = g[key]
                    if isinstance(item, h5py.Dataset):
                        print(f"    {prefix}{key}: shape={item.shape} dtype={item.dtype}")
                    elif isinstance(item, h5py.Group):
                        print(f"    {prefix}{key}/")
                        show_structure(item, prefix + "  ", depth + 1)
            print("  Full HDF5 structure:")
            show_structure(f)
            raise ValueError("Cannot locate data group in HDF5 file")

        print(f"  Using group: '{data_group}'")
        g = f[data_group] if data_group else f
        available = list(g.keys())
        print(f"  Columns: {available}")

        n_total = len(g[available[0]])
        print(f"  Total sources: {n_total:,}")

        if max_sources and max_sources < n_total:
            rng = np.random.default_rng(DEFAULT_RANDOM_SEED)
            idx = np.sort(rng.choice(n_total, max_sources, replace=False))
            print(f"  Subsampling to {max_sources:,}")
        else:
            idx = slice(None)

        def find_col(candidates):
            for c in candidates:
                if c in available:
                    return c
            return None

        ra_col  = find_col(["ra",    "RA",    "ALPHA_J2000"])
        dec_col = find_col(["dec",   "DEC",   "DELTA_J2000"])
        e1_col  = find_col(["e_1",   "e1",    "E1"])
        e2_col  = find_col(["e_2",   "e2",    "E2"])
        r11_col = find_col(["R11",   "r11",   "mcal_R11"])
        r22_col = find_col(["R22",   "r22",   "mcal_R22"])
        flg_col = find_col(["flags", "FLAGS", "mcal_flags"])
        wgt_col = find_col(["weight","w",     "WEIGHT"])

        print(f"  Column map: ra={ra_col} dec={dec_col} e1={e1_col} e2={e2_col} "
              f"R11={r11_col} R22={r22_col} flags={flg_col} weight={wgt_col}")

        def _load(col, dtype):
            """Read HDF5 column and force native byte order."""
            arr = g[col][idx]
            return arr.astype(dtype, copy=False)

        flags = _load(flg_col, np.int32) if flg_col else None
        valid = (flags == 0) if flags is not None else None
        if valid is not None:
            print(f"  After flags==0 cut: {int(valid.sum()):,} / {len(valid):,}")

        def _load_masked(col, dtype):
            arr = _load(col, dtype)
            if valid is not None:
                arr = arr[valid]
            return np.ascontiguousarray(arr)

        ra = _load_masked(ra_col, np.float64)
        dec = _load_masked(dec_col, np.float64)
        e1 = _load_masked(e1_col, np.float32)
        e2 = _load_masked(e2_col, np.float32)
        r11 = _load_masked(r11_col, np.float32) if r11_col else None
        r22 = _load_masked(r22_col, np.float32) if r22_col else None
        weight = _load_masked(wgt_col, np.float32) if wgt_col else None

    if weight is None:
        weight = np.ones(len(ra), dtype=np.float32)
        print("  Using uniform weights (no weight column)")

    if r11 is not None and r22 is not None:
        R_mean = float(0.5 * (r11.mean() + r22.mean()))
        print(f"  Mean metacal response R = {R_mean:.4f}")
        e1_cal = np.ascontiguousarray(e1 / R_mean, dtype=np.float32)
        e2_cal = np.ascontiguousarray(e2 / R_mean, dtype=np.float32)
    else:
        e1_cal = e1
        e2_cal = e2
        R_mean = 1.0
        print("  WARNING: No R11/R22 — shears not metacal-calibrated")

    print(f"  Final source count: {len(ra):,}")
    return {
        "ra": ra,
        "dec": dec,
        "e1_cal": e1_cal,
        "e2_cal": e2_cal,
        "weight": np.ascontiguousarray(weight, dtype=np.float32),
    }, R_mean


def prepare_cpu_source_cache(src_arrays):
    """
    Precompute CPU-only source angles once so stack measurement does not rebuild
    them on every stack.
    """
    return {
        "ra": src_arrays["ra"],
        "dec": src_arrays["dec"],
        "e1_cal": src_arrays["e1_cal"],
        "e2_cal": src_arrays["e2_cal"],
        "weight": src_arrays["weight"],
        "ra_r": np.ascontiguousarray(np.radians(src_arrays["ra"]), dtype=np.float64),
        "dec_r": np.ascontiguousarray(np.radians(src_arrays["dec"]), dtype=np.float64),
    }


# ==============================================================================
# LENS CATALOGUE LOADER
# ==============================================================================

def load_des_lens_catalogue(lens_file):
    """
    Load DES Y3 lens catalogue.
    Handles DES_Y3_lens_catalogue.fits with columns:
      ra, dec, r_half_kpc, log_mstar_bell03, zmean_sof, extended_class_sof

    Falls back to generic auto-detection for other formats.
    Returns DataFrame with: ra, dec, log_Mstar, R_G_kpc, photo_z
    """
    print(f"\n  Loading DES lens catalogue: {lens_file}")

    ext = os.path.splitext(lens_file)[1].lower()

    if ext in [".fits", ".fit"]:
        try:
            import fitsio
            raw = fitsio.read(lens_file)
            df = pd.DataFrame({col: raw[col].byteswap().newbyteorder()
                                for col in raw.dtype.names})
        except ImportError:
            from astropy.io import fits
            with fits.open(lens_file, memmap=True) as hdu:
                d = hdu[1].data
                # Force native byte order — FITS is big-endian, pandas needs native
                def _native(arr):
                    a = np.array(arr)
                    if a.dtype.byteorder not in ("=", "|", "native"):
                        a = a.byteswap().newbyteorder()
                    return a
                df = pd.DataFrame({col: _native(d[col])
                                   for col in d.dtype.names})
    elif ext == ".csv":
        df = pd.read_csv(lens_file)
    elif ext in [".h5", ".hdf5"]:
        import h5py
        with h5py.File(lens_file, "r") as f:
            keys = list(f.keys())
            g = f["catalog"] if "catalog" in keys else f
            df = pd.DataFrame({c: g[c][()] for c in g.keys()})
    else:
        raise ValueError(f"Unsupported lens file format: {ext}")

    print(f"  Loaded {len(df):,} objects")
    print(f"  Columns: {list(df.columns)}")

    # ---- DES_Y3_lens_catalogue.fits specific column mapping ----
    # Attempt exact matches first, then fall back to fuzzy detection.

    # Build the rename map
    col_map = {}
    cols_lower = {c.lower(): c for c in df.columns}

    # RA
    for candidate in ["ra"]:
        if candidate in cols_lower and "ra" not in col_map.values():
            col_map[cols_lower[candidate]] = "ra"
            break

    # DEC
    for candidate in ["dec"]:
        if candidate in cols_lower and "dec" not in col_map.values():
            col_map[cols_lower[candidate]] = "dec"
            break

    # Size — prefer r_half_kpc (already in kpc), then generic
    for candidate in ["r_half_kpc", "r_eff_kpc", "re_kpc",
                      "flux_radius", "kron_radius", "a_image",
                      "half_light_radius", "r_eff"]:
        if candidate in cols_lower:
            col_map[cols_lower[candidate]] = "R_G_raw"
            break

    # Stellar mass — prefer Bell03 estimator
    for candidate in ["log_mstar_bell03", "log_mstar", "logmstar",
                      "mass_best", "log_m_star", "stellar_mass",
                      "dnf_mass", "logm"]:
        if candidate in cols_lower:
            col_map[cols_lower[candidate]] = "log_Mstar"
            break

    # Redshift
    for candidate in ["zmean_sof", "z_mean_sof", "zmean",
                      "dnf_z", "z_mean", "z_best", "photo_z",
                      "z_photo", "bpz_z", "z"]:
        if candidate in cols_lower:
            col_map[cols_lower[candidate]] = "photo_z"
            break

    # Galaxy/star flag
    for candidate in ["extended_class_sof", "extended_class_coadd",
                      "extended_class", "class_star", "spread_model"]:
        if candidate in cols_lower:
            col_map[cols_lower[candidate]] = "gal_flag"
            break

    df = df.rename(columns=col_map)
    print(f"  Column mapping applied: {col_map}")

    # ---- Galaxy selection ----
    if "gal_flag" in df.columns:
        n_before = len(df)
        # extended_class_sof: 3 = high-confidence galaxy, 2 = likely galaxy
        df = df[df["gal_flag"] >= 2].copy()
        print(f"  Galaxy cut (flag >= 2): {len(df):,} / {n_before:,}")

    # ---- R_G in physical kpc ----
    if "R_G_raw" in df.columns:
        # If column was r_half_kpc it's already in kpc
        raw_col_name = [v for k, v in col_map.items() if v == "R_G_raw"]
        source_col = ""
        for k, v in col_map.items():
            if v == "R_G_raw":
                source_col = k.lower()
                break

        if "kpc" in source_col:
            # Already in physical kpc
            df["R_G_kpc"] = df["R_G_raw"].astype(np.float64)
            print(f"  R_G already in kpc (median: {df['R_G_kpc'].median():.2f} kpc)")
        elif df["R_G_raw"].median() < 100:
            # Likely arcsec — convert using photo-z
            if "photo_z" in df.columns:
                from astropy.cosmology import FlatLambdaCDM
                cosmo = FlatLambdaCDM(H0=70, Om0=0.3)
                z_vals  = np.clip(df["photo_z"].values.astype(float), 0.01, 5.0)
                D_A_kpc = cosmo.angular_diameter_distance(z_vals).value * 1000.0
                df["R_G_kpc"] = df["R_G_raw"].values * D_A_kpc * (np.pi / 180.0 / 3600.0)
                print(f"  Converted arcsec→kpc (median: {df['R_G_kpc'].median():.2f} kpc)")
            else:
                D_A_kpc = 900_000.0
                df["R_G_kpc"] = df["R_G_raw"].values * D_A_kpc * (np.pi / 180.0 / 3600.0)
                print("  WARNING: No photo-z — using D_A at z~0.3")
        else:
            # Assume already kpc
            df["R_G_kpc"] = df["R_G_raw"].astype(np.float64)

    # ---- Check log mass ----
    if "log_Mstar" in df.columns:
        med_m = df["log_Mstar"].median()
        if med_m > 1e6:
            df["log_Mstar"] = np.log10(df["log_Mstar"])
            print("  Converted linear→log10 mass")
        print(f"  Mass range: [{df['log_Mstar'].min():.2f}, {df['log_Mstar'].max():.2f}]")

    # ---- Quality cuts ----
    n0 = len(df)
    if "log_Mstar" in df.columns:
        df = df[(df["log_Mstar"] >= 10.0) & (df["log_Mstar"] < 12.0)].copy()
        print(f"  Mass cut (10.0–12.0): {len(df):,} / {n0:,}")

    n0 = len(df)
    if "R_G_kpc" in df.columns:
        df = df[(df["R_G_kpc"] >= RG_CUT_LO) & (df["R_G_kpc"] <= RG_CUT_HI)].copy()
        print(f"  R_G cut ({RG_CUT_LO}–{RG_CUT_HI} kpc): {len(df):,} / {n0:,}")

    return df


def load_des_lens_catalogue_arrays(lens_file):
    """
    Memory-efficient loader for the full DES Y3 lens FITS table.
    Returns only the columns needed by the DES activation pipeline as
    contiguous numpy arrays after the quality cuts.
    """
    print(f"\n  Loading DES lens catalogue (array mode): {lens_file}")

    ext = os.path.splitext(lens_file)[1].lower()
    if ext not in [".fits", ".fit"]:
        df = load_des_lens_catalogue(lens_file)
        required = ["ra", "dec", "log_Mstar", "R_G_kpc"]
        missing = [c for c in required if c not in df.columns]
        if missing:
            raise ValueError(f"Missing required columns after mapping: {missing}")
        return {
            "ra": np.ascontiguousarray(df["ra"].to_numpy(dtype=np.float64)),
            "dec": np.ascontiguousarray(df["dec"].to_numpy(dtype=np.float64)),
            "log_Mstar": np.ascontiguousarray(df["log_Mstar"].to_numpy(dtype=np.float32)),
            "R_G_kpc": np.ascontiguousarray(df["R_G_kpc"].to_numpy(dtype=np.float32)),
        }

    from astropy.io import fits

    with fits.open(lens_file, memmap=True) as hdu:
        d = hdu[1].data
        columns = list(d.dtype.names)
        print(f"  Loaded {len(d):,} objects")
        print(f"  Columns: {columns}")

        cols_lower = {c.lower(): c for c in columns}

        def _pick(candidates):
            for candidate in candidates:
                if candidate in cols_lower:
                    return cols_lower[candidate]
            return None

        ra_col = _pick(["ra"])
        dec_col = _pick(["dec"])
        size_col = _pick(["r_half_kpc", "r_eff_kpc", "re_kpc",
                          "flux_radius", "kron_radius", "a_image",
                          "half_light_radius", "r_eff"])
        mass_col = _pick(["log_mstar_bell03", "log_mstar", "logmstar",
                          "mass_best", "log_m_star", "stellar_mass",
                          "dnf_mass", "logm"])
        z_col = _pick(["zmean_sof", "z_mean_sof", "zmean",
                       "dnf_z", "z_mean", "z_best", "photo_z",
                       "z_photo", "bpz_z", "z"])
        gal_flag_col = _pick(["extended_class_sof", "extended_class_coadd",
                              "extended_class", "class_star", "spread_model"])

        col_map = {
            ra_col: "ra",
            dec_col: "dec",
            size_col: "R_G_raw",
            mass_col: "log_Mstar",
            z_col: "photo_z",
            gal_flag_col: "gal_flag",
        }
        print(f"  Column mapping applied: {col_map}")

        def _native(col_name, dtype):
            arr = np.asarray(d[col_name])
            if arr.dtype.byteorder not in ("=", "|", "native"):
                arr = arr.byteswap().newbyteorder()
            return arr.astype(dtype, copy=False)

        ra = np.ascontiguousarray(_native(ra_col, np.float64))
        dec = np.ascontiguousarray(_native(dec_col, np.float64))
        rg_raw = np.ascontiguousarray(_native(size_col, np.float64))
        log_mstar = np.ascontiguousarray(_native(mass_col, np.float64))
        photo_z = np.ascontiguousarray(_native(z_col, np.float32)) if z_col else None
        gal_flag = np.ascontiguousarray(_native(gal_flag_col, np.int16)) if gal_flag_col else None

    if gal_flag is not None:
        gal_mask = gal_flag >= 2
        print(f"  Galaxy cut (flag >= 2): {int(gal_mask.sum()):,} / {len(gal_mask):,}")
    else:
        gal_mask = np.ones(len(ra), dtype=bool)

    source_col = (size_col or "").lower()
    if "kpc" in source_col:
        rg_kpc = np.ascontiguousarray(rg_raw.astype(np.float32, copy=False))
        print(f"  R_G already in kpc (median: {float(np.median(rg_kpc)):.2f} kpc)")
    elif np.nanmedian(rg_raw) < 100 and photo_z is not None:
        from astropy.cosmology import FlatLambdaCDM
        cosmo = FlatLambdaCDM(H0=70, Om0=0.3)
        z_vals = np.clip(photo_z.astype(np.float64), 0.01, 5.0)
        d_a_kpc = cosmo.angular_diameter_distance(z_vals).value * 1000.0
        rg_kpc = np.ascontiguousarray(
            (rg_raw * d_a_kpc * (np.pi / 180.0 / 3600.0)).astype(np.float32)
        )
        print(f"  Converted arcsec→kpc (median: {float(np.median(rg_kpc)):.2f} kpc)")
    else:
        rg_kpc = np.ascontiguousarray(rg_raw.astype(np.float32, copy=False))

    med_m = float(np.nanmedian(log_mstar))
    if med_m > 1e6:
        log_mstar = np.ascontiguousarray(np.log10(log_mstar), dtype=np.float64)
        print("  Converted linear→log10 mass")

    print(f"  Mass range: [{float(np.nanmin(log_mstar)):.2f}, {float(np.nanmax(log_mstar)):.2f}]")

    mass_mask = (log_mstar >= 10.0) & (log_mstar < 12.0)
    print(f"  Mass cut (10.0–12.0): {int((gal_mask & mass_mask).sum()):,} / {int(gal_mask.sum()):,}")

    rg_mask = (rg_kpc >= RG_CUT_LO) & (rg_kpc <= RG_CUT_HI)
    final_mask = gal_mask & mass_mask & rg_mask
    print(f"  R_G cut ({RG_CUT_LO}–{RG_CUT_HI} kpc): {int(final_mask.sum()):,} / {int((gal_mask & mass_mask).sum()):,}")

    return {
        "ra": np.ascontiguousarray(ra[final_mask]),
        "dec": np.ascontiguousarray(dec[final_mask]),
        "log_Mstar": np.ascontiguousarray(log_mstar[final_mask], dtype=np.float32),
        "R_G_kpc": np.ascontiguousarray(rg_kpc[final_mask], dtype=np.float32),
    }


# ==============================================================================
# NUMBA-PARALLEL PAIR KERNEL
# ==============================================================================

# JIT-compiled, parallel shear-pair accumulation kernel.
# Uses all CPU cores via numba.prange on the outer lens loop.
# Falls back to pure numpy if numba is not available.

try:
    import numba as _numba
    _HAVE_NUMBA = True
except ImportError:
    _HAVE_NUMBA = False

if _HAVE_NUMBA:
    import numba

    @numba.njit(parallel=True, fastmath=True, cache=True)
    def _accumulate_pairs_numba(l_ra_r, l_dec_r, s_ra_r, s_dec_r,
                                 s_e1, s_e2, s_w,
                                 offsets, src_idx,
                                 theta_edges, sum_wgt, sum_et):
        """
        Numba-parallel kernel: for each lens (outer prange loop),
        compute tangential shear for its source neighbors and bin into
        angular histogram. Releases GIL via prange — uses all CPU cores.

        offsets[i]..offsets[i+1] = range of pair indices for lens i.
        src_idx contains the flat source index for each pair.
        sum_wgt, sum_et: shape (N_BINS,) output arrays.
        """
        n_bins = len(theta_edges) - 1
        n_lenses = len(l_ra_r)

        # Thread-local accumulators to avoid atomic race conditions
        # numba handles reduction in prange automatically with += on shared
        # arrays when using prange — but we need per-bin summation.
        # Use per-thread local arrays and final reduction.
        # Numba prange with += is atomic on scalars but not on array slices.
        # Workaround: accumulate into a 2D thread-local array.

        for i in numba.prange(n_lenses):
            lr  = l_ra_r[i]
            ld  = l_dec_r[i]
            cos_ld = np.cos(ld)
            sin_ld = np.sin(ld)

            i0 = offsets[i]
            i1 = offsets[i + 1]

            for k in range(i0, i1):
                j = src_idx[k]
                sr  = s_ra_r[j]
                sd  = s_dec_r[j]

                # Angular separation (haversine)
                dra  = sr - lr
                ddec = sd - ld
                hav  = (np.sin(ddec * 0.5) ** 2
                        + cos_ld * np.cos(sd) * np.sin(dra * 0.5) ** 2)
                sep_amin = 2.0 * np.arcsin(np.sqrt(max(0.0, min(1.0, hav)))) * 3437.7468  # rad -> arcmin

                # Find angular bin
                b = -1
                for ib in range(n_bins):
                    if theta_edges[ib] <= sep_amin < theta_edges[ib + 1]:
                        b = ib
                        break

                if b < 0:
                    continue

                # Position angle of source relative to lens
                cos_sd = np.cos(sd)
                phi = np.arctan2(np.sin(dra) * cos_sd,
                                 cos_ld * np.sin(sd) - sin_ld * cos_sd * np.cos(dra))

                # Tangential shear
                c2phi = np.cos(2.0 * phi)
                s2phi = np.sin(2.0 * phi)
                et    = -(s_e1[j] * c2phi + s_e2[j] * s2phi)
                w     = s_w[j]

                sum_wgt[b] += w
                sum_et[b]  += w * et

    _numba_kernel_ready = False  # will be set True after first warm-up call

else:
    _accumulate_pairs_numba = None
    _numba_kernel_ready     = False


def _warmup_numba():
    """Call the numba kernel once on tiny data to JIT-compile it."""
    global _numba_kernel_ready
    if _numba_kernel_ready or not _HAVE_NUMBA:
        return
    print("  [numba] JIT-compiling parallel shear kernel (one-time, ~10s)...")
    import time
    t0 = time.time()
    theta_edges = np.linspace(0.5, 32.0, 16)
    _accumulate_pairs_numba(
        np.array([0.0], dtype=np.float64), np.array([0.0], dtype=np.float64),
        np.array([0.0, 0.01], dtype=np.float64),
        np.array([0.0, 0.01], dtype=np.float64),
        np.array([0.0, 0.0], dtype=np.float32),
        np.array([0.0, 0.0], dtype=np.float32),
        np.array([1.0, 1.0], dtype=np.float32),
        np.array([0, 2], dtype=np.int64),
        np.array([0, 1], dtype=np.int64),
        theta_edges,
        np.zeros(15, dtype=np.float64),
        np.zeros(15, dtype=np.float64),
    )
    _numba_kernel_ready = True
    print(f"  [numba] Compilation done in {time.time()-t0:.1f}s — parallel mode active")


# ==============================================================================
# ANGULAR GEOMETRY (numpy fallback versions)
# ==============================================================================

def angular_separation_deg(ra1, dec1, ra2, dec2):
    """Haversine angular separation in degrees."""
    ra1, dec1, ra2, dec2 = map(np.radians, [ra1, dec1, ra2, dec2])
    dra  = ra2 - ra1
    ddec = dec2 - dec1
    a = np.sin(ddec/2)**2 + np.cos(dec1) * np.cos(dec2) * np.sin(dra/2)**2
    return np.degrees(2 * np.arcsin(np.sqrt(np.clip(a, 0, 1))))


def position_angle(ra_l, dec_l, ra_s, dec_s):
    """Position angle of source relative to lens (radians)."""
    dra    = np.radians(ra_s  - ra_l)
    dec_lr = np.radians(dec_l)
    dec_sr = np.radians(dec_s)
    return np.arctan2(
        np.sin(dra),
        np.cos(dec_lr) * np.tan(dec_sr) - np.sin(dec_lr) * np.cos(dra),
    )


def tangential_shear(e1, e2, phi):
    return -(e1 * np.cos(2*phi) + e2 * np.sin(2*phi))


# ==============================================================================
# KDTREE SHEAR MEASUREMENT
# ==============================================================================

def build_source_kdtree(src_ra_deg, src_dec_deg):
    """
    Convert source positions to 3D unit vectors and build cKDTree.
    Returns (tree, xyz array).
    Euclidean distance d = 2*sin(θ/2) where θ is angular separation in radians.
    """
    from scipy.spatial import cKDTree
    ra_r  = np.radians(src_ra_deg)
    dec_r = np.radians(src_dec_deg)
    cos_d = np.cos(dec_r)
    xyz   = np.column_stack([cos_d * np.cos(ra_r),
                             cos_d * np.sin(ra_r),
                             np.sin(dec_r)])
    print(f"  Building cKDTree for {len(xyz):,} sources...")
    t0 = datetime.now()
    tree = cKDTree(xyz)
    elapsed = (datetime.now() - t0).total_seconds()
    print(f"  KDTree built in {elapsed:.1f}s")
    return tree, xyz


def build_source_kdtree_compact(src_ra_deg, src_dec_deg):
    """
    Build the source cKDTree without returning the temporary xyz array.
    """
    from scipy.spatial import cKDTree
    xyz = lens_xyz_from_radec(src_ra_deg, src_dec_deg)
    print(f"  Building cKDTree for {len(xyz):,} sources...")
    t0 = datetime.now()
    tree = cKDTree(xyz)
    elapsed = (datetime.now() - t0).total_seconds()
    print(f"  KDTree built in {elapsed:.1f}s")
    if hasattr(tree, "data"):
        print(f"  KDTree backing array: {tree.data.nbytes / 1e9:.2f} GB")
    del xyz
    gc.collect()
    return tree


def validate_kdtree_workers(kdtree, lens_arrays, stacks_data, requested_workers,
                            validation_stacks=DEFAULT_VALIDATE_STACKS):
    """
    Validate a workers>1 setting against workers=1 on a few small real DES lens
    batches before committing to a long run.
    """
    requested_workers = int(max(1, requested_workers))
    if requested_workers == 1:
        print("  KDTree query workers: 1 (validation skipped)")
        return 1

    radius = max_sep_3d_radius()
    claimable = [s for s in stacks_data if s["claimable"]]
    if not claimable:
        print("  KDTree worker validation skipped: no claimable stacks yet")
        return requested_workers

    checked = 0
    for stack in claimable[:max(1, validation_stacks)]:
        idx = stack["indices"][:min(24, len(stack["indices"]))]
        if len(idx) == 0:
            continue
        lens_xyz = lens_xyz_from_radec(lens_arrays["ra"][idx], lens_arrays["dec"][idx])
        base = kdtree.query_ball_point(lens_xyz, r=radius, workers=1, return_sorted=False)
        trial = kdtree.query_ball_point(
            lens_xyz, r=radius, workers=requested_workers, return_sorted=False
        )
        if len(base) != len(trial):
            print(f"  KDTree worker validation failed on {stack['stack_id']}: lens-count mismatch")
            return 1
        for ii, (base_neighbors, trial_neighbors) in enumerate(zip(base, trial), start=1):
            if len(base_neighbors) != len(trial_neighbors):
                print(
                    f"  KDTree worker validation failed on {stack['stack_id']} lens {ii}: "
                    "neighbor-count mismatch"
                )
                return 1
            if len(base_neighbors) and not np.array_equal(
                np.sort(np.asarray(base_neighbors, dtype=np.int64)),
                np.sort(np.asarray(trial_neighbors, dtype=np.int64)),
            ):
                print(
                    f"  KDTree worker validation failed on {stack['stack_id']} lens {ii}: "
                    "neighbor-index mismatch"
                )
                return 1
        checked += 1

    print(
        f"  KDTree query workers validated: {requested_workers} "
        f"(checked {checked} stack sample(s) against workers=1)"
    )
    return requested_workers


def setup_gpu_tensors(src_arrays, device_id=0):
    """
    Transfer source catalogue to GPU VRAM (once, before all stacks).
    RTX 4090 has 24 GB — 391M sources × 5 arrays × 4 bytes ≈ 7.8 GB fits.
    Returns dict of pinned-memory CPU arrays + GPU tensors, or None if no GPU.
    """
    try:
        import os as _os
        _os.environ.setdefault("PYTORCH_CUDA_ALLOC_CONF", "expandable_segments:True")
        import torch
        if not torch.cuda.is_available():
            return None
        if device_id >= torch.cuda.device_count():
            return None
        dev = torch.device(f"cuda:{device_id}")
        n = len(src_arrays["ra"])
        gb = n * 5 * 4 / 1e9
        free, total = torch.cuda.mem_get_info(dev)
        print(f"  GPU {device_id}: {free/1e9:.1f}/{total/1e9:.1f} GB free")
        if free < gb * 1.1:
            print(f"  WARNING: GPU {device_id} needs ~{gb:.1f} GB but only {free/1e9:.1f} GB free — skipping")
            return None
        print(f"  Transferring {n:,} sources ({gb:.1f} GB) to GPU {device_id}...")
        import time
        t0 = time.time()
        gpu = {
            "ra_r":  torch.tensor(np.radians(src_arrays["ra"]).astype(np.float32),
                                  device=dev, dtype=torch.float32),
            "dec_r": torch.tensor(np.radians(src_arrays["dec"]).astype(np.float32),
                                  device=dev, dtype=torch.float32),
            "e1":    torch.tensor(src_arrays["e1_cal"].astype(np.float32),
                                  device=dev, dtype=torch.float32),
            "e2":    torch.tensor(src_arrays["e2_cal"].astype(np.float32),
                                  device=dev, dtype=torch.float32),
            "w":     torch.tensor(src_arrays["weight"].astype(np.float32),
                                  device=dev, dtype=torch.float32),
            "device": dev,
        }
        torch.cuda.synchronize(dev)
        print(f"  GPU {device_id} transfer done in {time.time()-t0:.1f}s")
        return gpu
    except Exception as e:
        print(f"  GPU {device_id} setup failed ({e}) — skipping")
        return None


def _shear_batch_gpu(gpu, src_idx_np, counts_np,
                     l_ra_r_batch, l_dec_r_batch,
                     theta_edges_t, n_bins):
    """
    Compute tangential shear for one batch of lens-source pairs entirely on GPU.

    Optimizations vs naive version:
    - src_idx transferred as int32 (halves PCIe bandwidth vs int64)
    - counts transferred (tiny: batch_size × 4 bytes)
    - lens_local_idx computed on GPU via repeat_interleave (no CPU→GPU transfer)
    - lens positions (float32) transferred directly from lens arrays
    - torch.no_grad() prevents gradient graph accumulation

    Returns (sum_wgt, sum_et) as CPU numpy arrays.
    """
    import torch
    dev = gpu["device"]
    with torch.no_grad():
        # src_idx as int32 to halve PCIe bandwidth (index values always < 2^31)
        src_idx   = torch.from_numpy(src_idx_np.astype(np.int32)).pin_memory().to(dev, non_blocking=True)
        counts_t  = torch.from_numpy(counts_np.astype(np.int32)).to(dev, non_blocking=True)
        l_ra_r_t  = torch.from_numpy(l_ra_r_batch.astype(np.float32)).to(dev, non_blocking=True)
        l_dec_r_t = torch.from_numpy(l_dec_r_batch.astype(np.float32)).to(dev, non_blocking=True)
        torch.cuda.synchronize(dev)

        # Compute lens_local_idx on GPU — no CPU→GPU transfer needed
        lens_idx = torch.repeat_interleave(
            torch.arange(len(counts_np), dtype=torch.int64, device=dev),
            counts_t.to(torch.int64)
        )

        # src_idx was transferred as int32 — convert to long for indexing
        src_idx_long = src_idx.long()

        # Gather positions and shear for each pair
        lr  = l_ra_r_t[lens_idx]
        ld  = l_dec_r_t[lens_idx]
        sr  = gpu["ra_r"][src_idx_long]
        sd  = gpu["dec_r"][src_idx_long]
        e1  = gpu["e1"][src_idx_long]
        e2  = gpu["e2"][src_idx_long]
        wt  = gpu["w"][src_idx_long]

        # Angular separation (haversine) in arcmin
        dra  = sr - lr
        ddec = sd - ld
        hav  = (torch.sin(ddec * 0.5) ** 2
                + torch.cos(ld) * torch.cos(sd) * torch.sin(dra * 0.5) ** 2)
        sep_amin = 2.0 * torch.asin(hav.clamp(0.0, 1.0).sqrt()) * 3437.7468

        # Position angle of source relative to lens
        phi = torch.atan2(torch.sin(dra) * torch.cos(sd),
                          torch.cos(ld) * torch.sin(sd)
                          - torch.sin(ld) * torch.cos(sd) * torch.cos(dra))

        # Tangential shear component
        c2 = torch.cos(2.0 * phi)
        s2 = torch.sin(2.0 * phi)
        et = -(e1 * c2 + e2 * s2)

        # Angular bin assignment via searchsorted (equivalent to digitize-1)
        bin_idx = torch.searchsorted(theta_edges_t, sep_amin) - 1
        valid   = (bin_idx >= 0) & (bin_idx < n_bins)
        bv      = bin_idx[valid].to(torch.int64)
        wv      = wt[valid].to(torch.float64)
        etv     = et[valid].to(torch.float64)

        # Accumulate via scatter_add (fast GPU histogram)
        sw = torch.zeros(n_bins, dtype=torch.float64, device=dev)
        se = torch.zeros(n_bins, dtype=torch.float64, device=dev)
        sw.scatter_add_(0, bv, wv)
        se.scatter_add_(0, bv, wv * etv)

        torch.cuda.synchronize(dev)
        result = (sw.cpu().numpy(), se.cpu().numpy())

    # Free intermediate GPU tensors to prevent VRAM accumulation across batches
    del src_idx, counts_t, l_ra_r_t, l_dec_r_t, lens_idx, src_idx_long
    del lr, ld, sr, sd, e1, e2, wt, dra, ddec, hav, sep_amin, phi, c2, s2, et
    del bin_idx, valid, bv, wv, etv, sw, se
    torch.cuda.empty_cache()
    return result


def measure_stacked_shear_kdtree(lens_ra_deg, lens_dec_deg, src_arrays, kdtree,
                                  gpu_tensors=None, progress_callback=None,
                                  checkpoint_callback=None, start_batch=0,
                                  initial_sum_wgt=None, initial_sum_et=None,
                                  query_workers=1):
    """
    Stacked tangential shear profile using pre-built cKDTree.

    PATH A — GPU (RTX 4090, recommended):
      Source data lives in GPU VRAM.  Each batch:
        1. CPU cKDTree.query_ball_point(workers=-1) finds source neighbors
        2. Transfer source indices to GPU (~272 MB → 4 ms on PCIe 4.0)
        3. GPU (16,384 CUDA cores) does ALL trig + accumulation
      Expected: ~8 min per stack, ~2.5 h for 18 stacks.

    PATH B — numba parallel (CPU, fallback):
      JIT-compiled kernel with prange across 32 CPU cores.
      Expected: ~5 h per stack, ~4 days for 18 stacks.

    PATH C — numpy (fallback-fallback):
      Vectorized numpy on flat pair arrays.
    """
    theta_edges = np.logspace(
        np.log10(0.5), np.log10(THETA_PLATEAU_MAX), N_ANGULAR_BINS + 1
    )
    theta_mids = np.sqrt(theta_edges[:-1] * theta_edges[1:])

    sum_wgt = (
        np.asarray(initial_sum_wgt, dtype=np.float64).copy()
        if initial_sum_wgt is not None else
        np.zeros(N_ANGULAR_BINS, dtype=np.float64)
    )
    sum_et = (
        np.asarray(initial_sum_et, dtype=np.float64).copy()
        if initial_sum_et is not None else
        np.zeros(N_ANGULAR_BINS, dtype=np.float64)
    )

    max_sep_3d = max_sep_3d_radius()

    l_ra_all = np.asarray(lens_ra_deg, dtype=np.float64)
    l_dec_all = np.asarray(lens_dec_deg, dtype=np.float64)
    n_lenses  = len(l_ra_all)

    l_ra_r = np.radians(l_ra_all)
    l_dec_r = np.radians(l_dec_all)
    lens_xyz = lens_xyz_from_radec(l_ra_all, l_dec_all)

    n_batches = (n_lenses + KDTREE_BATCH - 1) // KDTREE_BATCH
    prog_step = max(1, n_batches // 100)

    # Determine compute path
    use_gpu   = gpu_tensors is not None
    use_numba = (not use_gpu) and _HAVE_NUMBA and _numba_kernel_ready
    if use_gpu:
        mode = str(gpu_tensors["device"])   # e.g. "cuda:0", "cuda:1"
    else:
        mode = "numba" if use_numba else "numpy"
        if src_arrays is None:
            raise ValueError("CPU shear measurement requires source arrays in RAM")
        src_ra = src_arrays["ra"]
        src_dec = src_arrays["dec"]
        src_e1 = src_arrays["e1_cal"]
        src_e2 = src_arrays["e2_cal"]
        src_w = src_arrays["weight"]
        src_ra_r = src_arrays["ra_r"]
        src_dec_r = src_arrays["dec_r"]

    # Pre-build GPU theta_edges tensor if using GPU
    if use_gpu:
        import torch
        theta_edges_t = torch.tensor(theta_edges,
                                     dtype=torch.float32,
                                     device=gpu_tensors["device"])

    for b in range(start_batch, n_batches):
        i0 = b * KDTREE_BATCH
        i1 = min(i0 + KDTREE_BATCH, n_lenses)
        batch_size = i1 - i0

        neighbor_lists = kdtree.query_ball_point(lens_xyz[i0:i1],
                                                 r=max_sep_3d,
                                                 workers=query_workers,
                                                 return_sorted=False)

        # Flatten neighbor lists into pre-allocated buffer
        counts = np.array([len(n) for n in neighbor_lists], dtype=np.int32)
        total_pairs = int(counts.sum())
        if total_pairs == 0:
            continue

        src_idx = np.empty(total_pairs, dtype=np.int32)
        pos = 0
        for n in neighbor_lists:
            k = len(n)
            if k:
                src_idx[pos:pos + k] = np.asarray(n, dtype=np.int32)
                pos += k

        # ---- GPU path ----
        if use_gpu:
            sw, se = _shear_batch_gpu(
                gpu_tensors, src_idx,
                counts,
                l_ra_r[i0:i1].astype(np.float32),
                l_dec_r[i0:i1].astype(np.float32),
                theta_edges_t, N_ANGULAR_BINS,
            )
            sum_wgt += sw
            sum_et  += se

        # ---- Numba path ----
        elif use_numba:
            offsets = np.zeros(batch_size + 1, dtype=np.int64)
            np.cumsum(counts, out=offsets[1:])
            sw_l = np.zeros(N_ANGULAR_BINS, dtype=np.float64)
            se_l = np.zeros(N_ANGULAR_BINS, dtype=np.float64)
            _accumulate_pairs_numba(
                l_ra_r[i0:i1], l_dec_r[i0:i1],
                src_ra_r, src_dec_r,
                src_e1, src_e2, src_w,
                offsets, src_idx, theta_edges,
                sw_l, se_l,
            )
            sum_wgt += sw_l
            sum_et  += se_l

        # ---- Numpy path ----
        else:
            lens_local_idx = np.repeat(np.arange(batch_size, dtype=np.int64),
                                       counts)
            l_ra_p  = l_ra_all[i0 + lens_local_idx]
            l_dec_p = l_dec_all[i0 + lens_local_idx]
            sep_amin = angular_separation_deg(
                l_ra_p, l_dec_p,
                src_ra[src_idx], src_dec[src_idx]) * 60.0
            phi = position_angle(l_ra_p, l_dec_p,
                                 src_ra[src_idx], src_dec[src_idx])
            et  = tangential_shear(src_e1[src_idx], src_e2[src_idx], phi)
            wt  = src_w[src_idx]
            bin_idx = np.digitize(sep_amin, theta_edges) - 1
            valid   = (bin_idx >= 0) & (bin_idx < N_ANGULAR_BINS)
            if valid.any():
                bv = bin_idx[valid]; wv = wt[valid]
                sum_wgt += np.bincount(bv, weights=wv,
                                       minlength=N_ANGULAR_BINS)
                sum_et  += np.bincount(bv, weights=wv * et[valid],
                                       minlength=N_ANGULAR_BINS)

        del neighbor_lists, counts, src_idx

        if b % prog_step == 0 or b == n_batches - 1:
            frac = (i1 / n_lenses) * 100
            ppb  = total_pairs // max(batch_size, 1)
            print(f"    [{mode}] Batch {b+1}/{n_batches}  ({frac:.0f}%)  "
                  f"~{ppb:,} pairs/lens  ...", end="\r")
            if progress_callback is not None:
                progress_callback(
                    batch=b + 1,
                    n_batches=n_batches,
                    progress_pct=float(frac),
                    pairs_per_lens=int(ppb),
                    total_pairs=int(total_pairs),
                    mode=mode,
                )
        if checkpoint_callback is not None:
            checkpoint_callback(
                batch=b + 1,
                n_batches=n_batches,
                sum_wgt=sum_wgt,
                sum_et=sum_et,
            )

    print()
    gamma_t = np.where(sum_wgt > 0, sum_et / sum_wgt, np.nan)
    return theta_mids, gamma_t


# ==============================================================================
# PLATEAU EXTRACTION
# ==============================================================================

def extract_plateau(gamma_t, theta_mids):
    mask  = (theta_mids >= THETA_PLATEAU_MIN) & (theta_mids <= THETA_PLATEAU_MAX)
    if mask.sum() < 2:
        return None, None, None, None, None

    gt    = gamma_t[mask]
    valid = np.isfinite(gt)
    if valid.sum() < 2:
        return None, None, None, None, None

    gt_v = gt[valid]
    A    = float(np.mean(gt_v))

    boot = np.array([np.mean(gt_v[np.random.randint(0, len(gt_v), len(gt_v))])
                     for _ in range(1000)])
    ci_lo = float(np.percentile(boot, 16))
    ci_hi = float(np.percentile(boot, 84))
    rmse  = float(np.std(gt_v))
    ss_r  = float(np.sum((gt_v - A)**2))
    ss_t  = float(np.sum((gt_v - np.mean(gt_v))**2))
    r2    = 1.0 - ss_r / max(ss_t, 1e-30) if ss_t > 0 else 0.0

    return A, ci_lo, ci_hi, rmse, r2


# ==============================================================================
# WLS REGRESSION
# ==============================================================================

def wls_fit(X, y, w):
    n, k = X.shape
    W    = np.diag(w)
    XtW  = X.T @ W
    XtWX = XtW @ X
    XtWy = XtW @ y
    try:
        XtWX_inv = np.linalg.inv(XtWX)
        beta      = XtWX_inv @ XtWy
    except np.linalg.LinAlgError:
        beta      = np.linalg.lstsq(XtWX, XtWy, rcond=None)[0]
        XtWX_inv  = np.linalg.pinv(XtWX)
    yhat  = X @ beta
    resid = y - yhat
    rss   = float(np.sum(w * resid**2))
    aic   = n * np.log(max(rss / n, 1e-300)) + 2 * k
    dof   = max(n - k, 1)
    sig2  = rss / dof
    cov   = sig2 * XtWX_inv
    se    = np.sqrt(np.maximum(np.diag(cov), 0))
    return beta, yhat, rss, aic, cov, se


def aicc_val(aic, n, k):
    denom = n - k - 1
    if denom <= 0:
        return float("nan")
    return aic + 2.0 * k * (k + 1) / denom


def compute_f_MW(R_G_mid, R_seam, eta, mass_bin):
    log_m_mid = (mass_bin["log_m_lo"] + mass_bin["log_m_hi"]) / 2.0
    M_star    = 10**log_m_mid
    R_MW      = R_seam * (M_star / M_REF)**eta
    return float(R_G_mid > R_MW), R_MW


def run_activation_test(plateau_df, R_seam, eta, label=""):
    claimable = plateau_df[plateau_df["claimable"] == True].copy()
    if len(claimable) < 4:
        return None

    f_mw_vals = []
    for _, row in claimable.iterrows():
        mbin = next((m for m in MASS_BINS if m["label"] == row["Mstar_bin"]), None)
        if mbin:
            f, _ = compute_f_MW(row["R_G_mid"], R_seam, eta, mbin)
        else:
            f = 0.0
        f_mw_vals.append(f)
    claimable = claimable.copy()
    claimable["f_MW"] = f_mw_vals

    sig = (claimable["A_theta_CI_high"] - claimable["A_theta_CI_low"]) / 2.0
    sig = sig.replace([np.inf, -np.inf], np.nan)
    pos = sig[sig > 0]
    if len(pos) > 0:
        sig = sig.fillna(pos.median())
        sig[sig <= 0] = pos.min()
    else:
        sig[:] = 1e-3

    y = claimable["A_theta"].to_numpy()
    w = 1.0 / np.maximum(sig.to_numpy(), 1e-6)**2

    mass_bins_present = sorted(claimable["Mstar_bin"].unique())
    M      = len(mass_bins_present)
    n      = len(claimable)
    k_null = 2 * M
    k_act  = 3 * M

    X_null = np.zeros((n, k_null))
    X_act  = np.zeros((n, k_act))

    for mi, mb in enumerate(mass_bins_present):
        indicator = (claimable["Mstar_bin"] == mb).to_numpy().astype(float)
        rg        = indicator * claimable["R_G_mid"].to_numpy()
        fmw       = indicator * claimable["f_MW"].to_numpy()
        X_null[:, 2*mi    ] = indicator
        X_null[:, 2*mi + 1] = rg
        X_act[:, 3*mi    ]  = indicator
        X_act[:, 3*mi + 1]  = rg
        X_act[:, 3*mi + 2]  = fmw

    beta_null, _, rss_null, aic_null, _, se_null = wls_fit(X_null, y, w)
    beta_act,  _, rss_act,  aic_act,  _, se_act  = wls_fit(X_act,  y, w)

    d_aic  = float(aic_null - aic_act)
    d_aicc = float(aicc_val(aic_null, n, k_null) - aicc_val(aic_act, n, k_act))

    d_coeffs = {}
    for mi, mb in enumerate(mass_bins_present):
        idx = 3*mi + 2
        if idx < len(beta_act):
            dm = float(beta_act[idx])
            se = float(se_act[idx])
            d_coeffs[mb] = {
                "d_m":   dm,
                "se":    se,
                "t_stat": dm / se if se > 0 else None,
            }

    return {
        "label":       label,
        "R_seam":      float(R_seam),
        "eta":         float(eta),
        "n_stacks":    n,
        "M_bins":      M,
        "k_null":      k_null,
        "k_act":       k_act,
        "rss_null":    float(rss_null),
        "rss_act":     float(rss_act),
        "delta_aic":   d_aic,
        "delta_aicc":  d_aicc if np.isfinite(d_aicc) else None,
        "aicc_defined": bool(n > k_act + 1),
        "d_m_summary": d_coeffs,
    }


# ==============================================================================
# BOOTSTRAP
# ==============================================================================

def parametric_bootstrap(plateau_df, R_seam, eta, n_iter=N_BOOTSTRAP, label=""):
    """
    Parametric bootstrap: resample stacks with replacement, recompute ΔAIC.
    Returns p-value: fraction of bootstrap iterations with ΔAIC <= 0 (null model).
    """
    claimable = plateau_df[plateau_df["claimable"] == True].copy()
    if len(claimable) < 4:
        return None

    n = len(claimable)
    observed = run_activation_test(plateau_df, R_seam, eta, label)
    if observed is None:
        return None
    obs_daic = observed["delta_aic"]

    boot_daics = np.empty(n_iter)
    for i in range(n_iter):
        idx   = np.random.choice(n, size=n, replace=True)
        boot_df = claimable.iloc[idx].reset_index(drop=True)
        res   = run_activation_test(boot_df, R_seam, eta)
        boot_daics[i] = res["delta_aic"] if res else np.nan

    valid = boot_daics[np.isfinite(boot_daics)]
    p_val = float(np.mean(valid <= 0)) if len(valid) > 0 else np.nan

    return {
        "R_seam":         float(R_seam),
        "eta":            float(eta),
        "n_iter":         n_iter,
        "observed_daic":  obs_daic,
        "boot_daic_mean": float(np.mean(valid)) if len(valid) > 0 else None,
        "boot_daic_p16":  float(np.percentile(valid, 16)) if len(valid) > 0 else None,
        "boot_daic_p84":  float(np.percentile(valid, 84)) if len(valid) > 0 else None,
        "p_value":        p_val,
        "n_valid":        int(len(valid)),
    }


# ==============================================================================
# MAKE QUANTILE BINS
# ==============================================================================

def make_quantile_bins(values, n_bins=6):
    quantiles = np.linspace(0, 1, n_bins + 1)
    edges = np.quantile(values[np.isfinite(values)], quantiles)
    edges = np.unique(edges)
    if len(edges) < n_bins + 1:
        edges = np.linspace(values.min(), values.max(), n_bins + 1)
    labels = [f"{edges[i]:.1f}\u2013{edges[i+1]:.1f}" for i in range(len(edges)-1)]
    return edges, labels


# ==============================================================================
# PER-STACK WORKER  (called from ThreadPoolExecutor — one per GPU)
# ==============================================================================

def _run_one_stack(si, stack, n_stacks, lens_arrays, src_arrays, kdtree, gpu_tensors,
                   results_dir, query_workers, checkpoint_every_batches):
    """Process a single stack and return the plateau row dict."""
    ck_path = stack_checkpoint_path(results_dir, stack["stack_id"])

    if not stack["claimable"]:
        return {
            "stack_id":       stack["stack_id"],
            "Mstar_bin":      stack["Mstar_bin"],
            "R_G_bin":        stack["R_G_bin"],
            "R_G_mid":        stack["R_G_mid"],
            "A_theta":        None,
            "A_theta_CI_low": None, "A_theta_CI_high": None,
            "rmse_flat":      None, "R2_flat":         None,
            "n_lenses":       stack["n_lenses"],
            "claimable":      False,
        }

    dev_label = str(gpu_tensors["device"]) if gpu_tensors else "cpu"
    print(f"\n--- Stack {si+1}/{n_stacks}: "
          f"{stack['Mstar_bin']} × {stack['R_G_bin']} "
          f"(n={stack['n_lenses']:,}) [{dev_label}] ---")
    update_run_status(
        results_dir,
        stage="stack_start",
        stack_index=si + 1,
        total_stacks=n_stacks,
        stack_id=stack["stack_id"],
        mass_bin=stack["Mstar_bin"],
        size_bin=stack["R_G_bin"],
        device=dev_label,
        n_lenses=stack["n_lenses"],
    )

    ck = load_checkpoint(ck_path)
    if is_complete_checkpoint(ck):
        print(f"  [{dev_label}] [CHECKPOINT] Loaded from {ck_path}")
        A_val = ck.get("A_theta")
        if A_val is not None:
            print(f"  [{dev_label}] A_theta = {A_val:+.6f}  "
                  f"[{ck.get('A_theta_CI_low'):+.6f}, {ck.get('A_theta_CI_high'):+.6f}]")
        update_run_status(
            results_dir,
            stage="stack_checkpoint_loaded",
            stack_index=si + 1,
            total_stacks=n_stacks,
            stack_id=stack["stack_id"],
            device=dev_label,
            completed_stack=stack["stack_id"],
        )
        return ck

    start_batch = 0
    initial_sum_wgt = None
    initial_sum_et = None
    if is_partial_checkpoint(ck):
        start_batch = int(ck.get("last_completed_batch", 0))
        initial_sum_wgt = np.asarray(ck.get("sum_wgt", []), dtype=np.float64)
        initial_sum_et = np.asarray(ck.get("sum_et", []), dtype=np.float64)
        print(
            f"  [{dev_label}] [CHECKPOINT] Resuming partial stack from batch "
            f"{start_batch}/{ck.get('n_batches', '?')}"
        )

    idx = stack["indices"]
    lens_ra = np.ascontiguousarray(lens_arrays["ra"][idx], dtype=np.float64)
    lens_dec = np.ascontiguousarray(lens_arrays["dec"][idx], dtype=np.float64)

    def _progress(**payload):
        update_run_status(
            results_dir,
            stage="stack_running",
            stack_index=si + 1,
            total_stacks=n_stacks,
            stack_id=stack["stack_id"],
            device=dev_label,
            **payload,
        )

    def _checkpoint(batch, n_batches, sum_wgt, sum_et):
        if batch < n_batches and (batch % checkpoint_every_batches) != 0:
            return
        partial = {
            "checkpoint_kind": "partial",
            "stack_id": stack["stack_id"],
            "Mstar_bin": stack["Mstar_bin"],
            "R_G_bin": stack["R_G_bin"],
            "R_G_mid": stack["R_G_mid"],
            "n_lenses": stack["n_lenses"],
            "n_lenses_total": stack.get("n_lenses_total", stack["n_lenses"]),
            "claimable": True,
            "last_completed_batch": int(batch),
            "n_batches": int(n_batches),
            "sum_wgt": np.asarray(sum_wgt, dtype=np.float64).tolist(),
            "sum_et": np.asarray(sum_et, dtype=np.float64).tolist(),
        }
        save_checkpoint(ck_path, partial)
        if batch < n_batches:
            print(
                f"  [{dev_label}] [PARTIAL CHECKPOINT] batch {batch}/{n_batches} "
                f"saved → {ck_path}"
            )
        update_run_status(
            results_dir,
            stage="stack_partial_checkpoint",
            stack_index=si + 1,
            total_stacks=n_stacks,
            stack_id=stack["stack_id"],
            device=dev_label,
            last_completed_batch=int(batch),
            n_batches=int(n_batches),
            checkpoint=ck_path,
        )

    t0 = datetime.now()
    theta_mids, gamma_t = measure_stacked_shear_kdtree(
        lens_ra, lens_dec, src_arrays, kdtree,
        gpu_tensors=gpu_tensors,
        progress_callback=_progress,
        checkpoint_callback=_checkpoint,
        start_batch=start_batch,
        initial_sum_wgt=initial_sum_wgt,
        initial_sum_et=initial_sum_et,
        query_workers=query_workers,
    )
    elapsed = (datetime.now() - t0).total_seconds()
    print(f"  [{dev_label}] Shear measured in {elapsed:.1f}s")

    A, ci_lo, ci_hi, rmse, r2 = extract_plateau(gamma_t, theta_mids)
    if A is not None:
        print(f"  [{dev_label}] A_theta = {A:+.6f}  [{ci_lo:+.6f}, {ci_hi:+.6f}]  "
              f"RMSE={rmse:.6f}  R²={r2:.3f}")
    else:
        print(f"  [{dev_label}] WARNING: Could not extract plateau amplitude")

    row = {
        "checkpoint_kind":   "complete",
        "stack_id":          stack["stack_id"],
        "Mstar_bin":         stack["Mstar_bin"],
        "R_G_bin":           stack["R_G_bin"],
        "R_G_mid":           stack["R_G_mid"],
        "A_theta":           A,
        "A_theta_CI_low":    ci_lo,
        "A_theta_CI_high":   ci_hi,
        "rmse_flat":         rmse,
        "R2_flat":           r2,
        "n_lenses":          stack["n_lenses"],
        "n_lenses_total":    stack.get("n_lenses_total", stack["n_lenses"]),
        "claimable":         bool(A is not None),
        "theta_mids_arcmin": theta_mids.tolist(),
        "gamma_t":           [float(x) if np.isfinite(x) else None for x in gamma_t],
    }
    save_checkpoint(ck_path, row)
    print(f"  [{dev_label}] [CHECKPOINT] Saved → {ck_path}")
    update_run_status(
        results_dir,
        stage="stack_complete",
        stack_index=si + 1,
        total_stacks=n_stacks,
        stack_id=stack["stack_id"],
        device=dev_label,
        completed_stack=stack["stack_id"],
        stack_elapsed_sec=float(elapsed),
        checkpoint=ck_path,
    )
    return row


def plateau_csv_row(row):
    return {k: v for k, v in row.items()
            if k not in ("theta_mids_arcmin", "gamma_t")}


def load_complete_checkpoint_rows(results_dir):
    stacks_dir = os.path.join(results_dir, "des_y3_stacks")
    if not os.path.isdir(stacks_dir):
        raise FileNotFoundError(f"Checkpoint directory not found: {stacks_dir}")

    rows = []
    for path in sorted(os.listdir(stacks_dir)):
        if not path.endswith(".json"):
            continue
        full_path = os.path.join(stacks_dir, path)
        ck = load_checkpoint(full_path)
        if is_complete_checkpoint(ck):
            rows.append(ck)

    if not rows:
        raise RuntimeError(f"No completed stack checkpoints found in {stacks_dir}")
    return rows


# ==============================================================================
# MAIN
# ==============================================================================

def main():
    parser = argparse.ArgumentParser(description="CC-8/9: DES Y3 activation test")
    parser.add_argument("--base-dir",    default=DEFAULT_BASE)
    parser.add_argument("--des-dir",     default=DES_Y3_DIR_DEFAULT,
                        help="Directory containing DES Y3 files")
    parser.add_argument("--lens-file",   default=None,
                        help="Path to DES lens catalogue (.fits/.csv/.h5)")
    parser.add_argument("--verify",      action="store_true",
                        help="Check data file availability and exit")
    parser.add_argument("--dry-run",     action="store_true",
                        help="Show HDF5 structure and lens columns, then exit")
    parser.add_argument("--max-sources", type=int, default=None,
                        help="Subsample N sources (for testing)")
    parser.add_argument("--max-lenses-per-stack", type=int, default=None,
                        help="Randomly subsample each stack to at most N lenses (smoke-test mode)")
    parser.add_argument("--random-seed", type=int, default=DEFAULT_RANDOM_SEED,
                        help="Random seed for test subsampling")
    parser.add_argument("--n-jobs",      type=int, default=1,
                        help="Concurrent stacks to process (default 1 for stability)")
    parser.add_argument("--kdtree-workers", type=int, default=DEFAULT_KDTREE_WORKERS,
                        help="cKDTree query workers per stack (validated against workers=1)")
    parser.add_argument("--validation-stacks", type=int, default=DEFAULT_VALIDATE_STACKS,
                        help="Number of stack samples used to validate workers>1")
    parser.add_argument("--checkpoint-every-batches", type=int,
                        default=DEFAULT_PARTIAL_CHECKPOINT_EVERY,
                        help="Save mid-stack checkpoint every N batches")
    parser.add_argument("--stack-mod", type=int, default=1,
                        help="Only process stacks with index %% stack_mod == stack_rem")
    parser.add_argument("--stack-rem", type=int, default=0,
                        help="Remainder for stack subset selection")
    parser.add_argument("--gpu-ids", default=None,
                        help="Comma-separated GPU ids to use, or 'all'")
    parser.add_argument("--measure-only", action="store_true",
                        help="Stop after stack measurement and checkpoint writing")
    parser.add_argument("--finish-from-checkpoints", action="store_true",
                        help="Skip measurement and build final outputs from completed checkpoints")
    parser.add_argument("--status-tag", default="",
                        help="Optional suffix for the run status filename")
    args = parser.parse_args()

    global RUN_STATUS_FILENAME
    if args.status_tag:
        RUN_STATUS_FILENAME = f"des_y3_run_status_{args.status_tag}.json"

    timestamp   = datetime.now().isoformat()
    results_dir = os.path.join(args.base_dir, "results")
    os.makedirs(results_dir, exist_ok=True)
    requested_gpu_ids = parse_int_list(args.gpu_ids)
    reset_run_status(results_dir)

    # Default lens file location
    if args.lens_file is None:
        args.lens_file = os.path.join(args.des_dir, DES_LENS_FILENAME)

    print("=" * 70)
    print("CC-8/9: DES Y3 Activation Test — Independent Validation")
    print(f"  Date:     {timestamp}")
    print(f"  Des dir:  {args.des_dir}")
    print(f"  Lens:     {args.lens_file}")
    print(f"  Max src:  {args.max_sources}")
    print(f"  Max lens/stack: {args.max_lenses_per_stack}")
    print(f"  Stack workers:  {args.n_jobs}")
    print(f"  KDTree workers/stack: {args.kdtree_workers}")
    print(f"  Partial checkpoint cadence: {args.checkpoint_every_batches} batch(es)")
    print(f"  Stack subset: index % {args.stack_mod} == {args.stack_rem}")
    print(f"  GPU ids: {args.gpu_ids or 'all'}")
    print(f"  Measure only: {args.measure_only}")
    print(f"  Finish from checkpoints: {args.finish_from_checkpoints}")
    print(f"  Status tag: {args.status_tag or 'default'}")
    print("=" * 70)
    update_run_status(
        results_dir,
        stage="starting",
        pid=os.getpid(),
        base_dir=args.base_dir,
        des_dir=args.des_dir,
        lens_file=args.lens_file,
        max_sources=args.max_sources,
        max_lenses_per_stack=args.max_lenses_per_stack,
        requested_stack_workers=args.n_jobs,
        requested_kdtree_workers=args.kdtree_workers,
        stack_mod=args.stack_mod,
        stack_rem=args.stack_rem,
        gpu_ids=args.gpu_ids,
        measure_only=args.measure_only,
        finish_from_checkpoints=args.finish_from_checkpoints,
        status_tag=args.status_tag,
    )

    # ---- Verify files ----
    metacal_path = os.path.join(args.des_dir, DES_METACAL_FILENAME)
    print("\nChecking data files...")
    for path, label in [(metacal_path, "DES metacal"),
                        (args.lens_file, "Lens catalogue")]:
        if os.path.exists(path):
            size_gb = os.path.getsize(path) / 1e9
            print(f"  OK  {label}: {path} ({size_gb:.1f} GB)")
        else:
            print(f"  MISSING  {label}: {path}")
            if not args.verify:
                sys.exit(1)

    if args.verify:
        print("\nVerification complete.")
        update_run_status(results_dir, stage="verified")
        return

    # ---- Dry run ----
    if args.dry_run:
        import h5py
        print(f"\nDRY RUN — HDF5 structure of {metacal_path}:")
        with h5py.File(metacal_path, "r") as f:
            def show(g, prefix="", depth=0):
                if depth > 3:
                    return
                for key in list(g.keys())[:20]:
                    item = g[key]
                    if isinstance(item, h5py.Dataset):
                        print(f"  {prefix}{key}: shape={item.shape} dtype={item.dtype}")
                    elif isinstance(item, h5py.Group):
                        print(f"  {prefix}{key}/")
                        show(item, prefix + "  ", depth + 1)
            show(f)

        print(f"\nDRY RUN — Lens catalogue columns in {args.lens_file}:")
        lenses_dry = load_des_lens_catalogue(args.lens_file)
        print(f"  Lens columns after mapping: {list(lenses_dry.columns)}")
        print(f"  Sample rows:")
        print(lenses_dry.head(3).to_string())
        print("\n[DRY RUN COMPLETE]")
        update_run_status(results_dir, stage="dry_run_complete")
        return

    # =========================================================================
    # FULL PIPELINE
    # =========================================================================
    print("\n" + "=" * 70)
    print("STEP 1: Load DES Y3 source catalogue (399M sources)")
    print("=" * 70)
    try:
        src_arrays, R_mean = load_des_metacal(args.des_dir, max_sources=args.max_sources)
        n_sources = len(src_arrays["ra"])
        update_run_status(results_dir, stage="sources_loaded", n_sources=n_sources, metacal_response=R_mean)
        log_memory("after source load", results_dir)

        print("\n" + "=" * 70)
        print("STEP 2: Build cKDTree + GPU setup (once, for all stacks)")
        print("=" * 70)
        kdtree = build_source_kdtree_compact(src_arrays["ra"], src_arrays["dec"])
        update_run_status(
            results_dir,
            stage="kdtree_built",
            n_sources=n_sources,
            kdtree_data_gb=round(kdtree.data.nbytes / 1e9, 2) if hasattr(kdtree, "data") else None,
        )
        log_memory("after KDTree build", results_dir)

        # Set up both GPUs (dual RTX 4090). Each GPU gets its own copy of src tensors.
        gpu_list = []
        for dev_id in range(2):
            g = setup_gpu_tensors(src_arrays, device_id=dev_id)
            if g is not None:
                gpu_list.append(g)

        if gpu_list:
            requested_workers = max(1, args.n_jobs)
            if requested_workers < len(gpu_list):
                gpu_list = gpu_list[:requested_workers]
            elif requested_workers > len(gpu_list):
                print(f"  Requested {requested_workers} stack workers but only {len(gpu_list)} GPU(s) available")
            print(f"  GPU mode ACTIVE — {len(gpu_list)} GPU(s), "
                  f"{len(gpu_list)} concurrent stack(s)")
            update_run_status(results_dir, stage="gpu_ready", gpu_workers=len(gpu_list))

            # Once the KDTree and GPU tensors exist, the large CPU source arrays are
            # no longer needed for the GPU path. Freeing them is the main RAM win.
            src_arrays_for_measurement = None
            del src_arrays
            gc.collect()
            log_memory("after GPU setup + source cleanup", results_dir)
        else:
            _warmup_numba()  # JIT-compile parallel numba kernel as fallback
            gpu_list = [None]
            src_arrays_for_measurement = prepare_cpu_source_cache(src_arrays)
            update_run_status(results_dir, stage="cpu_mode_ready", gpu_workers=0)
            log_memory("after CPU source cache prep", results_dir)

        print("\n" + "=" * 70)
        print("STEP 3: Load lens catalogue")
        print("=" * 70)
        lens_arrays = load_des_lens_catalogue_arrays(args.lens_file)
        n_lenses_total = len(lens_arrays["ra"])
        update_run_status(results_dir, stage="lenses_loaded", n_lenses_total=n_lenses_total)
        log_memory("after lens load", results_dir)

        print("\n" + "=" * 70)
        print("STEP 4: Bin lenses -> mass x sextile R_G stacks")
        print("=" * 70)

        rng = np.random.default_rng(args.random_seed)
        stacks_data = []
        lens_counts = {}
        for mbin in MASS_BINS:
            mass_mask = ((lens_arrays["log_Mstar"] >= mbin["log_m_lo"]) &
                         (lens_arrays["log_Mstar"] < mbin["log_m_hi"]))
            mass_idx = np.flatnonzero(mass_mask)
            lens_counts[mbin["label"]] = int(len(mass_idx))
            rg_vals = lens_arrays["R_G_kpc"][mass_idx]
            print(f"\n  Mass bin {mbin['label']}: {len(mass_idx):,} lenses")

            if len(mass_idx) < N_QUANTILE_BINS * MIN_LENSES_PER_STACK:
                print(f"  WARNING: only {len(mass_idx)} lenses — may not fill all bins")

            edges, labels = make_quantile_bins(rg_vals, N_QUANTILE_BINS)

            for i in range(len(labels)):
                lo, hi = edges[i], edges[min(i + 1, len(edges) - 1)]
                if i < len(labels) - 1:
                    bin_mask = (rg_vals >= lo) & (rg_vals < hi)
                else:
                    bin_mask = (rg_vals >= lo) & (rg_vals <= hi)

                stack_idx = np.ascontiguousarray(mass_idx[bin_mask].astype(np.int32, copy=False))
                n_lenses_total_stack = len(stack_idx)

                if args.max_lenses_per_stack and n_lenses_total_stack > args.max_lenses_per_stack:
                    sample = np.sort(rng.choice(n_lenses_total_stack, args.max_lenses_per_stack, replace=False))
                    stack_idx = np.ascontiguousarray(stack_idx[sample], dtype=np.int32)

                rg_mid = float((lo + hi) / 2.0)
                stack_id = f"{mbin['label']}__sextile{i}"
                stacks_data.append({
                    "stack_id":  stack_id,
                    "Mstar_bin": mbin["label"],
                    "R_G_bin":   labels[i],
                    "R_G_lo":    float(lo),
                    "R_G_hi":    float(hi),
                    "R_G_mid":   rg_mid,
                    "n_lenses":  int(len(stack_idx)),
                    "n_lenses_total": int(n_lenses_total_stack),
                    "indices":   stack_idx,
                    "claimable": len(stack_idx) >= MIN_LENSES_PER_STACK,
                })
                note = ""
                if args.max_lenses_per_stack and n_lenses_total_stack > len(stack_idx):
                    note = f" (using {len(stack_idx):,} / {n_lenses_total_stack:,})"
                print(f"    Sextile {i}: R_G=[{lo:.2f},{hi:.2f}] kpc  n={len(stack_idx):,}"
                      f"{note}  {'OK' if len(stack_idx) >= MIN_LENSES_PER_STACK else 'SKIP'}")

            del mass_idx, rg_vals
            gc.collect()

        n_claimable = sum(1 for s in stacks_data if s["claimable"])
        print(f"\n  Total stacks: {len(stacks_data)},  claimable: {n_claimable}")
        print(f"  Target: 18 stacks ({len(MASS_BINS)} mass × {N_QUANTILE_BINS} sextile)")
        update_run_status(results_dir, stage="stacks_built", n_stacks=len(stacks_data), n_claimable=n_claimable)
        log_memory("after stack build", results_dir)

        effective_stack_workers = len(gpu_list) if gpu_list and gpu_list[0] is not None else 1
        query_workers = validate_kdtree_workers(
            kdtree,
            lens_arrays,
            stacks_data,
            requested_workers=max(1, args.kdtree_workers),
            validation_stacks=max(1, args.validation_stacks),
        )
        update_run_status(results_dir, stage="kdtree_workers_ready", kdtree_workers=query_workers)

        print("\n" + "=" * 70)
        print("STEP 5: Measure stacked shear profiles (checkpoint each stack)")
        print("=" * 70)

        from concurrent.futures import ThreadPoolExecutor

        n_workers = effective_stack_workers
        n_stacks  = len(stacks_data)

        def _worker(task):
            si, stack, gpu = task
            return _run_one_stack(
                si, stack, n_stacks, lens_arrays, src_arrays_for_measurement,
                kdtree, gpu, results_dir,
                query_workers=query_workers,
                checkpoint_every_batches=max(1, args.checkpoint_every_batches),
            )

        task_args = [
            (si, stack, gpu_list[si % n_workers] if gpu_list else None)
            for si, stack in enumerate(stacks_data)
        ]

        with ThreadPoolExecutor(max_workers=n_workers) as pool:
            plateau_rows = list(pool.map(_worker, task_args))

        # Build plateau DataFrame (drop theta/gamma arrays for CSV)
        def _to_csv_row(r):
            return {k: v for k, v in r.items()
                    if k not in ("theta_mids_arcmin", "gamma_t")}

        plateau_df = pd.DataFrame([_to_csv_row(r) for r in plateau_rows])
        plateau_path = os.path.join(results_dir, "des_y3_plateau.csv")
        plateau_df.to_csv(plateau_path, index=False)
        print(f"\n  Saved plateau table → {plateau_path}")
        update_run_status(results_dir, stage="plateau_saved", plateau_csv=plateau_path)

        # =========================================================================
        # STEP 6: Activation tests — 4 parameter sets
        # =========================================================================
        print("\n" + "=" * 70)
        print("STEP 6: Activation tests")
        print("=" * 70)

        param_sets = [
            (FROZEN_R_MW, FROZEN_ETA,    "Frozen KiDS (pre-registered)"),
            (QUANTILE_R_MW, QUANTILE_ETA, "Quantile best-fit"),
            (ORIGINAL_R_MW, ORIGINAL_ETA, "Original KiDS best-fit"),
        ]

        named_results = {}
        for R_s, eta_v, lbl in param_sets:
            print(f"\n  {lbl}  (R_MW={R_s}, η={eta_v})")
            res = run_activation_test(plateau_df, R_s, eta_v, label=lbl)
            named_results[lbl] = res
            if res:
                print(f"    n_stacks={res['n_stacks']}  "
                      f"ΔAIC={res['delta_aic']:+.2f}  "
                      f"ΔAICc={res['delta_aicc']:+.2f}" if res['delta_aicc'] else
                      f"    n_stacks={res['n_stacks']}  ΔAIC={res['delta_aic']:+.2f}")
                for mb, dc in res["d_m_summary"].items():
                    sign = "+" if dc["d_m"] > 0 else ""
                    print(f"    {mb}: d_m={sign}{dc['d_m']:.5f}  "
                          f"SE={dc['se']:.5f}  t={dc['t_stat']:+.2f}")
            else:
                print("    Insufficient data for regression")

        # =========================================================================
        # STEP 7: Full 231-point grid scan
        # =========================================================================
        print("\n" + "=" * 70)
        print("STEP 7: Full grid scan (231 points)")
        print("=" * 70)

        scan_rows  = []
        best_daic  = -np.inf
        best_params = None

        total_pts = len(R_SEAM_VALUES) * len(ETA_VALUES)
        for ii, R_s in enumerate(R_SEAM_VALUES):
            for jj, eta_v in enumerate(ETA_VALUES):
                res = run_activation_test(plateau_df, float(R_s), float(eta_v))
                if res is None:
                    continue
                scan_rows.append({
                    "R_seam":     float(R_s),
                    "eta":        float(eta_v),
                    "delta_aic":  res["delta_aic"],
                    "delta_aicc": res.get("delta_aicc"),
                    "n_stacks":   res["n_stacks"],
                })
                if res["delta_aic"] > best_daic:
                    best_daic   = res["delta_aic"]
                    best_params = res

        scan_df = pd.DataFrame(scan_rows)
        scan_path = os.path.join(results_dir, "des_y3_scan.csv")
        scan_df.to_csv(scan_path, index=False)
        print(f"  Grid scan complete ({len(scan_rows)} points)  →  {scan_path}")
        if best_params:
            print(f"  Best-fit: R_seam={best_params['R_seam']:.1f}  "
                  f"η={best_params['eta']:.2f}  ΔAIC={best_params['delta_aic']:+.2f}")

        # =========================================================================
        # STEP 8: Parametric bootstrap on quantile best-fit parameters
        # =========================================================================
        print("\n" + "=" * 70)
        print(f"STEP 8: Parametric bootstrap ({N_BOOTSTRAP:,} iterations) "
              f"— quantile params (R_MW={QUANTILE_R_MW}, η={QUANTILE_ETA})")
        print("=" * 70)

        bootstrap_result = parametric_bootstrap(
            plateau_df, QUANTILE_R_MW, QUANTILE_ETA,
            n_iter=N_BOOTSTRAP, label="Quantile best-fit"
        )
        if bootstrap_result:
            print(f"  Observed ΔAIC  = {bootstrap_result['observed_daic']:+.2f}")
            print(f"  Bootstrap mean = {bootstrap_result['boot_daic_mean']:+.2f}")
            print(f"  Bootstrap 16–84% = [{bootstrap_result['boot_daic_p16']:+.2f}, "
                  f"{bootstrap_result['boot_daic_p84']:+.2f}]")
            print(f"  p-value (ΔAIC≤0) = {bootstrap_result['p_value']:.4f}")
            update_run_status(results_dir, stage="bootstrap_complete", bootstrap_p=bootstrap_result["p_value"])

        # =========================================================================
        # STEP 9: Save all results
        # =========================================================================
        print("\n" + "=" * 70)
        print("STEP 9: Save comprehensive results")
        print("=" * 70)

        output = {
            "task":      "CC-8/9: DES Y3 Independent Activation Test",
            "date":      timestamp,
            "description": ("Test activation prediction on DES Y3 — "
                            "first independent survey validation (Blanco/DECam)"),
            "source_catalogue": {
                "name":              "DES Y3 metacalibration",
                "file":              metacal_path,
                "n_sources":         int(n_sources),
                "max_sources_arg":   args.max_sources,
                "metacal_response_R": float(R_mean),
            },
            "lens_catalogue": {
                "file":           args.lens_file,
                "n_lenses_total": int(n_lenses_total),
                "n_per_mass_bin": lens_counts,
                "R_G_cut_kpc":    [RG_CUT_LO, RG_CUT_HI],
            },
            "binning": {
                "mass_bins":         [m["label"] for m in MASS_BINS],
                "size_bins":         f"{N_QUANTILE_BINS} sextiles per mass bin",
                "n_stacks_total":    len(stacks_data),
                "n_stacks_claimable": n_claimable,
                "target_stacks":     18,
            },
            "parameter_sets": {
                "frozen_kids":     named_results.get("Frozen KiDS (pre-registered)"),
                "quantile_bestfit": named_results.get("Quantile best-fit"),
                "original_kids":   named_results.get("Original KiDS best-fit"),
                "grid_scan_best":  best_params,
            },
            "bootstrap": bootstrap_result,
            "interpretation": {
                "positive_daic_means": (
                    "DES Y3 data favours activation model — "
                    "signal generalises to independent survey"
                ),
                "negative_daic_means": (
                    "Activation signal does NOT generalise to DES Y3"
                ),
                "frozen_kids_daic": (
                    named_results.get("Frozen KiDS (pre-registered)", {}) or {}
                ).get("delta_aic"),
            },
        }

        out_path = os.path.join(results_dir, "des_y3_activation_test.json")
        with open(out_path, "w") as f:
            json.dump(output, f, indent=2, default=str)
        print(f"  Saved → {out_path}")
        update_run_status(results_dir, stage="results_saved", results_json=out_path)

        # =========================================================================
        # SUMMARY REPORT
        # =========================================================================
        print("\n" + "=" * 70)
        print("SUMMARY: DES Y3 Activation Test")
        print("=" * 70)
        print(f"  Sources:  {n_sources:,}  (R_mean={R_mean:.4f})")
        print(f"  Lenses:   {n_lenses_total:,}")
        print()
        for mb_label, cnt in lens_counts.items():
            print(f"    Mass bin {mb_label}: {cnt:,} lenses")
        print()
        print(f"  Claimable stacks: {n_claimable} / 18 target")
        print()
        print("  ΔAIC by parameter set:")
        for lbl, res in named_results.items():
            if res:
                verdict = "SIGNAL" if res["delta_aic"] > 0 else "NO SIGNAL"
                print(f"    [{verdict:9s}] {lbl}: "
                      f"ΔAIC={res['delta_aic']:+.2f}  "
                      f"ΔAICc={res['delta_aicc']:+.2f}" if res.get("delta_aicc") else
                      f"    [{verdict:9s}] {lbl}: ΔAIC={res['delta_aic']:+.2f}")
        if best_params:
            print(f"\n  Grid best-fit: R_seam={best_params['R_seam']:.1f}  "
                  f"η={best_params['eta']:.2f}  ΔAIC={best_params['delta_aic']:+.2f}")
        if bootstrap_result:
            print(f"\n  Bootstrap p-value (ΔAIC≤0, quantile params): "
                  f"{bootstrap_result['p_value']:.4f}")
        print()
        frozen = named_results.get("Frozen KiDS (pre-registered)")
        if frozen:
            daic = frozen["delta_aic"]
            print(f"  >>> PRIMARY RESULT (frozen KiDS): ΔAIC = {daic:+.2f}")
            if daic > 10:
                print("  >>> STRONG support — activation generalises to DES Y3")
            elif daic > 2:
                print("  >>> Moderate support")
            elif daic > 0:
                print("  >>> Weak support")
            else:
                print("  >>> Activation NOT confirmed in DES Y3 with frozen params")

            print()
            print("  d_m coefficients (CRITICAL: sign tells us if activation holds):")
            for mb, dc in frozen["d_m_summary"].items():
                sign = "POSITIVE" if dc["d_m"] > 0 else "NEGATIVE"
                print(f"    {mb}: d_m={dc['d_m']:+.5f}  SE={dc['se']:.5f}  "
                      f"t={dc['t_stat']:+.2f}  [{sign}]")

        update_run_status(
            results_dir,
            stage="complete",
            n_sources=n_sources,
            n_lenses_total=n_lenses_total,
            n_claimable=n_claimable,
            best_delta_aic=(best_params or {}).get("delta_aic"),
            bootstrap_p=(bootstrap_result or {}).get("p_value"),
            results_json=out_path,
        )
    except Exception as exc:
        update_run_status(results_dir, stage="failed", error=str(exc))
        raise


if __name__ == "__main__":
    main()
