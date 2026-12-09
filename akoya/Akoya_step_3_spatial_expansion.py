#!/usr/bin/env python3

import numpy as np
import os
import warnings
import pandas as pd
import time
from datetime import datetime
from pandas.errors import SettingWithCopyWarning

warnings.simplefilter(action='ignore', category=SettingWithCopyWarning)

# =====================================================
# PARAMETERS
# =====================================================

csv_directory = r"/data/rds/DMP/UCEC/TUMFUHET/rrota/Spatial_analysis/results/MyC-CaP_CODEX_spot_Xonly_focused/TOP8_step_2"
save_directory = r"/data/rds/DMP/UCEC/TUMFUHET/rrota/Spatial_analysis/results/MyC-CaP_CODEX_spot_Xonly_focused/TOP8_step_3"

MAX_HAMMING_DISTANCE = 2
RADIUS_UM = 20
MAX_ITERATIONS = 7
BARCODE_LENGTH = 18

# =====================================================
# HELPERS
# =====================================================

def log(msg):
    print(f"[{datetime.now().strftime('%Y-%m-%d %H:%M:%S')}] {msg}", flush=True)

def hamming_distance(str1, str2):
    return sum(c1 != c2 for c1, c2 in zip(str1, str2))

def clean_columns(df):
    """Robust column cleaner for messy CSV exports"""
    df.columns = (
        df.columns
        .str.replace("\xa0", " ", regex=False)
        .str.replace("\r", "", regex=False)
        .str.replace("\n", "", regex=False)
        .str.strip()
    )
    return df

# =====================================================
# OUTPUT DIR
# =====================================================

os.makedirs(save_directory, exist_ok=True)

files = [f for f in os.listdir(csv_directory) if f.endswith(".csv")]

log(f"Found {len(files)} CSV files to process.\n")

# =====================================================
# PROCESS FILES
# =====================================================

for file_idx, file in enumerate(files, start=1):

    start_time = time.time()

    log("=" * 60)
    log(f"Processing file {file_idx}/{len(files)}: {file}")

    file_path = os.path.join(csv_directory, file)

    # =================================================
    # LOAD CSV
    # =================================================

    df = pd.read_csv(
        file_path,
        dtype=str,
        keep_default_na=False
    )

    # =================================================
    # CLEAN COLUMNS
    # =================================================

    df = clean_columns(df)

    # =================================================
    # AUTO-DETECT COLUMNS
    # =================================================

    barcode_col = [c for c in df.columns if "barcode" in c.lower()][0]
    assigned_col = [c for c in df.columns if "assigned" in c.lower()][0]

    # =================================================
    # CLEAN BARCODE FORMAT
    # =================================================

    df[barcode_col] = (
        df[barcode_col]
        .astype(str)
        .str.strip()
        .str.zfill(BARCODE_LENGTH)
    )

    df[assigned_col] = (
        df[assigned_col]
        .astype(str)
        .str.strip()
    )

    # =================================================
    # SPATIAL COORDS
    # =================================================

    df["Centroid X µm"] = pd.to_numeric(
        df["Centroid X µm"],
        errors="coerce"
    )

    df["Centroid Y µm"] = pd.to_numeric(
        df["Centroid Y µm"],
        errors="coerce"
    )

    required_cols = [
        "Centroid X µm",
        "Centroid Y µm",
        barcode_col,
        assigned_col
    ]

    for c in required_cols:
        if c not in df.columns:
            raise ValueError(f"Missing column '{c}' in file {file}")

    # =================================================
    # STORE ORIGINAL FOUNDER BARCODE
    # =================================================

    df["Founder_BC"] = ""

    original_mask = df[assigned_col] != "No BC"

    df.loc[original_mask, "Founder_BC"] = (
        df.loc[original_mask, barcode_col]
    )

    # =================================================
    # INITIAL CLASSIFIED CELLS
    # =================================================

    classified = df.loc[original_mask].copy()

    log(f"Initially classified cells: {len(classified)}")

    cells_adjusted = ['start']
    total_adjusted = 0
    iteration = 0

    # =================================================
    # ITERATIVE CORRECTION LOOP
    # =================================================

    while len(cells_adjusted) > 0 and iteration < MAX_ITERATIONS:

        iteration += 1
        cells_adjusted = []

        log(f"  Iteration {iteration} started")

        # -------------------------------------------------
        # IMPORTANT:
        # We propagate spatially,
        # BUT always compare to original Founder_BC
        # -------------------------------------------------

        for idx, row in classified.iterrows():

            cur_x = row["Centroid X µm"]
            cur_y = row["Centroid Y µm"]

            cur_seq = row[assigned_col]

            # ALWAYS use founder barcode
            founder_barcode = str(row["Founder_BC"])

            nearby = df.loc[
                (df[assigned_col] == "No BC") &
                (
                    np.sqrt(
                        (df["Centroid X µm"] - cur_x) ** 2 +
                        (df["Centroid Y µm"] - cur_y) ** 2
                    ) <= RADIUS_UM
                )
            ]

            for n_idx, n_row in nearby.iterrows():

                if n_idx in cells_adjusted:
                    continue

                other_barcode = str(n_row[barcode_col])

                # -----------------------------------------
                # Compare ONLY to original founder barcode
                # -----------------------------------------

                dist = hamming_distance(
                    founder_barcode,
                    other_barcode
                )

                if dist <= MAX_HAMMING_DISTANCE:

                    # assign sequence
                    df.loc[n_idx, assigned_col] = cur_seq

                    # preserve founder lineage
                    df.loc[n_idx, "Founder_BC"] = founder_barcode

                    cells_adjusted.append(n_idx)

        total_adjusted += len(cells_adjusted)

        log(
            f"  Iteration {iteration} complete "
            f"— newly classified: {len(cells_adjusted)}"
        )

        # -------------------------------------------------
        # Newly corrected cells can expand spatially,
        # BUT they still use the ORIGINAL founder barcode
        # -------------------------------------------------

        classified = df.loc[cells_adjusted].copy()

    # =================================================
    # ITERATION STOP
    # =================================================

    if iteration == MAX_ITERATIONS:
        log(f"Reached maximum iterations ({MAX_ITERATIONS}) — stopping.")

    end_classified = len(
        df.loc[df[assigned_col] != "No BC"]
    )

    elapsed = time.time() - start_time

    # =================================================
    # SAVE OUTPUT
    # =================================================

    output_file = os.path.join(
        save_directory,
        file.replace(
            ".csv",
            "_2outof8_20um_7it_Extended-BC_18bp_safe.csv"
        )
    )

    df.to_csv(output_file, index=False)

    # =================================================
    # LOGGING
    # =================================================

    log(f"Finished {file}")
    log(f"  Total newly classified: {total_adjusted}")
    log(f"  Final classified cells: {end_classified}")
    log(f"  File runtime: {elapsed:.2f} sec")
    log("=" * 60)

log("✅ ALL FILES COMPLETE.")
