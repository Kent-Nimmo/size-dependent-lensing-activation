#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
CC Task: Export Lens Catalogues to FITS
========================================

Assembles per-galaxy lens catalogues from the binned CSVs in V2_t3_repo_v3
and exports them as standard FITS binary tables for publication archiving
and for use by the quantile-rerun and DES Y3 cross-match scripts.

SOURCE DATA (KiDS DR4 lenses — "KiDS-selected"):
    V2_t3_repo_v3/work/bins/lenses/lenses_rg*.csv
    Columns: lens_id, ra_deg, dec_deg, z_lens, R_G_kpc, Mstar_log10,
             R_G_bin, Mstar_bin

DR5-SELECTED LENSES:
    The DR5 lens sample was downloaded via ESO TAP from KiDS_DR5_0_ugriZYJHKs.
    If the downloaded CSV exists at data/KiDS_DR5_lenssample.csv, it will also
    be exported. If not, this script documents what Kent needs to run.

OUTPUT:
    data/lens_catalogue_kids.fits   — KiDS-selected (DR4-based) lens catalogue
    data/lens_catalogue_dr5.fits    — DR5-selected lens catalogue (if source available)

USAGE:
    python cc_export_lens_catalogue.py [--repo-dir PATH] [--output-dir PATH]
    python cc_export_lens_catalogue.py --check   # just verify what's available

DEPENDENCIES:
    pip install astropy pandas numpy
"""

import os
import sys
import json
import glob
import argparse
import numpy as np
import pandas as pd

try:
    from astropy.io import fits
    from astropy.table import Table
    HAS_ASTROPY = True
except ImportError:
    HAS_ASTROPY = False
    print("WARNING: astropy not installed. Will save as CSV fallback.")
    print("  Install with: pip install astropy")

# ==============================================================================
# CONFIGURATION
# ==============================================================================

# Default paths on Kent's machine
DEFAULT_REPO = os.path.expanduser(
    r"C:\Users\kent\BeastFlow\Absolute Relativity files\AR_V2_v2.5_sims"
    r"\V2 Simulation Repositories\T3-T3b\V2_t3_repo_v3"
)
DEFAULT_OUTPUT = os.path.expanduser(
    r"C:\Users\kent\BeastFlow\dark_matter_papers\prediction_T3_lensing\data"
)

# Expected columns in the binned lens CSVs
EXPECTED_COLS = ["lens_id", "ra_deg", "dec_deg", "z_lens",
                 "R_G_kpc", "Mstar_log10", "R_G_bin", "Mstar_bin"]

# Mass bins used in the analysis
MASS_BINS = ["[10.2, 10.5)", "[10.5, 10.8)", "[10.8, 11.1)"]
RG_BINS = ["[1.5, 3.0)", "[3.0, 5.0)", "[5.0, 8.0)", "[8.0, 12.0)"]


# ==============================================================================
# KIDS-SELECTED (DR4) LENS CATALOGUE
# ==============================================================================

def load_kids_binned_lenses(repo_dir):
    """
    Load all binned lens CSVs from V2_t3_repo_v3/work/bins/lenses/
    and concatenate into a single DataFrame.

    Only loads the main lens files (not meta_ or prestack_ variants).
    """
    lens_dir = os.path.join(repo_dir, "work", "bins", "lenses")

    if not os.path.isdir(lens_dir):
        print(f"ERROR: Lens directory not found: {lens_dir}")
        return None

    # Find all main lens CSVs (not meta_ or prestack_)
    pattern = os.path.join(lens_dir, "lenses_rg*.csv")
    lens_files = sorted(glob.glob(pattern))

    if not lens_files:
        print(f"ERROR: No lens CSV files found matching {pattern}")
        return None

    print(f"\nFound {len(lens_files)} binned lens files:")
    frames = []
    total_rows = 0

    for fpath in lens_files:
        fname = os.path.basename(fpath)
        df = pd.read_csv(fpath)
        nrows = len(df)
        total_rows += nrows
        print(f"  {fname}: {nrows:,} galaxies")
        frames.append(df)

    combined = pd.concat(frames, ignore_index=True)
    print(f"\nTotal KiDS-selected lenses: {len(combined):,}")

    # Verify expected columns
    missing = [c for c in EXPECTED_COLS if c not in combined.columns]
    if missing:
        print(f"WARNING: Missing expected columns: {missing}")
        print(f"Available columns: {list(combined.columns)}")

    # Check for duplicates by lens_id
    n_unique = combined["lens_id"].nunique()
    n_total = len(combined)
    if n_unique < n_total:
        print(f"NOTE: {n_total - n_unique} duplicate lens_ids found across bins")
        print(f"  (expected — galaxies can appear in overlapping R_G bins)")

    return combined


def load_dr5_lens_sample(repo_dir, output_dir):
    """
    Look for the DR5 lens sample CSV.

    Possible locations:
    1. repo_dir/data/KiDS_DR5_lenssample.csv (from download script)
    2. output_dir/../data/KiDS_DR5_lenssample.csv
    3. Nearby directories
    """
    candidates = [
        os.path.join(repo_dir, "data", "KiDS_DR5_lenssample.csv"),
        os.path.join(output_dir, "KiDS_DR5_lenssample.csv"),
        os.path.join(repo_dir, "..", "KiDS_DR5_lenssample.csv"),
    ]

    for path in candidates:
        if os.path.exists(path):
            print(f"\nFound DR5 lens sample: {path}")
            df = pd.read_csv(path)
            print(f"  {len(df):,} galaxies")
            print(f"  Columns: {list(df.columns)}")
            return df

    return None


# ==============================================================================
# FITS EXPORT
# ==============================================================================

def export_to_fits(df, output_path, catalogue_name):
    """
    Export a lens DataFrame to FITS binary table.

    Standard columns exported:
      LENS_ID    (str)   — unique galaxy identifier
      RA         (float) — right ascension [deg]
      DEC        (float) — declination [deg]
      Z_LENS     (float) — photometric redshift
      R_G_KPC    (float) — galaxy size [kpc]
      LOG_MSTAR  (float) — log10 stellar mass [Msun]
      R_G_BIN    (str)   — size bin assignment
      MSTAR_BIN  (str)   — mass bin assignment
    """
    # Standardize column names
    col_map = {
        # KiDS DR4 binned format
        "lens_id": "LENS_ID",
        "ra_deg": "RA",
        "dec_deg": "DEC",
        "z_lens": "Z_LENS",
        "R_G_kpc": "R_G_KPC",
        "RG_kpc": "R_G_KPC",
        "Mstar_log10": "LOG_MSTAR",
        "R_G_bin": "R_G_BIN",
        "RG_bin": "R_G_BIN",
        "Mstar_bin": "MSTAR_BIN",
        # DR5 download format
        "RAJ2000": "RA",
        "DECJ2000": "DEC",
        "Z_B": "Z_LENS",
        "mstar_med": "LOG_MSTAR",
        "mstar_bestfit": "LOG_MSTAR_BEST",
        "A_WORLD": "A_WORLD",
        "B_WORLD": "B_WORLD",
        "ID": "LENS_ID",
    }

    renamed = df.rename(columns={k: v for k, v in col_map.items() if k in df.columns})
    # Drop duplicate columns produced when both old aliases (e.g. R_G_bin / RG_bin) exist
    renamed = renamed.loc[:, ~renamed.columns.duplicated()]

    if HAS_ASTROPY:
        t = Table.from_pandas(renamed)

        # Add metadata
        t.meta["CATNAME"] = catalogue_name
        t.meta["NGAL"] = len(t)
        t.meta["COMMENT"] = (
            "Lens catalogue for prediction paper: Pre-Registered "
            "Size-Dependent Activation in Galaxy-Galaxy Weak Lensing"
        )

        # Compute and store summary statistics
        if "RA" in t.colnames:
            t.meta["RA_MIN"] = float(np.min(t["RA"]))
            t.meta["RA_MAX"] = float(np.max(t["RA"]))
        if "DEC" in t.colnames:
            t.meta["DEC_MIN"] = float(np.min(t["DEC"]))
            t.meta["DEC_MAX"] = float(np.max(t["DEC"]))
        if "Z_LENS" in t.colnames:
            t.meta["Z_MIN"] = float(np.min(t["Z_LENS"]))
            t.meta["Z_MAX"] = float(np.max(t["Z_LENS"]))
            t.meta["Z_MED"] = float(np.median(t["Z_LENS"]))
        if "LOG_MSTAR" in t.colnames:
            t.meta["MS_MIN"] = float(np.min(t["LOG_MSTAR"]))
            t.meta["MS_MAX"] = float(np.max(t["LOG_MSTAR"]))

        t.write(output_path, format="fits", overwrite=True)
        print(f"\n  Saved FITS: {output_path}")
        print(f"  Size: {os.path.getsize(output_path) / 1024 / 1024:.1f} MB")
        print(f"  Columns: {t.colnames}")
        print(f"  Rows: {len(t):,}")
    else:
        # CSV fallback
        csv_path = output_path.replace(".fits", ".csv")
        renamed.to_csv(csv_path, index=False)
        print(f"\n  Saved CSV (astropy not available): {csv_path}")
        print(f"  Size: {os.path.getsize(csv_path) / 1024 / 1024:.1f} MB")


# ==============================================================================
# SUMMARY REPORT
# ==============================================================================

def print_summary(kids_df, dr5_df, output_dir):
    """Print a summary of what was exported and what's missing."""
    print("\n" + "=" * 60)
    print("EXPORT SUMMARY")
    print("=" * 60)

    if kids_df is not None:
        print(f"\n  KiDS-selected (DR4) lens catalogue:")
        print(f"    Total galaxies: {len(kids_df):,}")
        print(f"    Unique lens_ids: {kids_df['lens_id'].nunique():,}")
        if "z_lens" in kids_df.columns:
            print(f"    Redshift range: {kids_df['z_lens'].min():.3f} – {kids_df['z_lens'].max():.3f}")
            print(f"    Median redshift: {kids_df['z_lens'].median():.3f}")
        if "Mstar_log10" in kids_df.columns:
            print(f"    log M* range: {kids_df['Mstar_log10'].min():.2f} – {kids_df['Mstar_log10'].max():.2f}")
        if "R_G_kpc" in kids_df.columns:
            print(f"    R_G range: {kids_df['R_G_kpc'].min():.2f} – {kids_df['R_G_kpc'].max():.2f} kpc")

        # Per-bin counts
        print(f"\n    Per-bin galaxy counts:")
        for ms in MASS_BINS:
            for rg in RG_BINS:
                n = len(kids_df[(kids_df["Mstar_bin"] == ms) & (kids_df["R_G_bin"] == rg)])
                print(f"      M*={ms}, R_G={rg}: {n:>8,}")
    else:
        print("\n  KiDS-selected: NOT FOUND")

    if dr5_df is not None:
        print(f"\n  DR5-selected lens catalogue:")
        print(f"    Total galaxies: {len(dr5_df):,}")
    else:
        print(f"\n  DR5-selected: NOT FOUND")
        print(f"    To generate the DR5 lens catalogue, Kent needs to run:")
        print(f"      python scripts/download_kids_dr5_lenssample.py")
        print(f"    This queries the ESO TAP service for KiDS-ESO-DR5.")
        print(f"    Alternatively, use the ADQL query:")
        print(f"""
    SELECT ID, RAJ2000, DECJ2000, Z_B, mstar_med, mstar_bestfit,
           A_WORLD, B_WORLD
    FROM KiDS_DR5_0_ugriZYJHKs_cat_fits
    WHERE mstar_med BETWEEN 10.0 AND 11.5
      AND Z_B BETWEEN 0.01 AND 0.8
""")
        print(f"    Note: DR5 uses A_WORLD/B_WORLD for galaxy shape, not R_G_kpc.")
        print(f"    R_G must be derived: R_G = sqrt(A_WORLD * B_WORLD) × angular_diam_dist(z)")
        print(f"    This conversion should match whatever was used in the original pipeline.")

    # Save report
    report = {
        "kids_available": kids_df is not None,
        "kids_n_galaxies": len(kids_df) if kids_df is not None else 0,
        "dr5_available": dr5_df is not None,
        "dr5_n_galaxies": len(dr5_df) if dr5_df is not None else 0,
        "output_dir": output_dir,
        "files_created": [],
    }
    if kids_df is not None:
        report["files_created"].append("lens_catalogue_kids.fits")
    if dr5_df is not None:
        report["files_created"].append("lens_catalogue_dr5.fits")

    report_path = os.path.join(output_dir, "lens_export_report.json")
    with open(report_path, "w") as f:
        json.dump(report, f, indent=2)
    print(f"\n  Report saved: {report_path}")


# ==============================================================================
# MAIN
# ==============================================================================

def main():
    parser = argparse.ArgumentParser(
        description="Export lens catalogues to FITS for publication",
        epilog="Run with --check to see what's available without exporting."
    )
    parser.add_argument("--repo-dir", default=DEFAULT_REPO,
                        help="Path to V2_t3_repo_v3")
    parser.add_argument("--output-dir", default=DEFAULT_OUTPUT,
                        help="Output directory for FITS files")
    parser.add_argument("--check", action="store_true",
                        help="Check available data without exporting")
    parser.add_argument("--kids-only", action="store_true",
                        help="Only export KiDS-selected catalogue")
    args = parser.parse_args()

    print("=" * 60)
    print("Lens Catalogue FITS Export")
    print("=" * 60)
    print(f"  Repo dir:   {args.repo_dir}")
    print(f"  Output dir: {args.output_dir}")

    os.makedirs(args.output_dir, exist_ok=True)

    # Load KiDS-selected lenses
    kids_df = load_kids_binned_lenses(args.repo_dir)

    # Load DR5-selected lenses
    dr5_df = None
    if not args.kids_only:
        dr5_df = load_dr5_lens_sample(args.repo_dir, args.output_dir)

    if args.check:
        print_summary(kids_df, dr5_df, args.output_dir)
        return

    # Export KiDS
    if kids_df is not None:
        kids_path = os.path.join(args.output_dir, "lens_catalogue_kids.fits")
        export_to_fits(kids_df, kids_path, "KiDS-selected (DR4) Lens Catalogue")

    # Export DR5
    if dr5_df is not None:
        dr5_path = os.path.join(args.output_dir, "lens_catalogue_dr5.fits")
        export_to_fits(dr5_df, dr5_path, "DR5-selected Lens Catalogue")

    # Print summary
    print_summary(kids_df, dr5_df, args.output_dir)

    print("\n" + "=" * 60)
    print("DONE")
    print("=" * 60)


if __name__ == "__main__":
    main()
