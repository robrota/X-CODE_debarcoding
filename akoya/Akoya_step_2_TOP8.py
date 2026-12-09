import numpy as np
import os
import warnings
import pandas as pd
import time
import sys
from pandas.errors import SettingWithCopyWarning

warnings.simplefilter(action='ignore', category=SettingWithCopyWarning)

# =====================================================
# PARAMETERS
# =====================================================

csv_directory = r"/data/rds/DMP/UCEC/TUMFUHET/rrota/Spatial_analysis/results/MyC-CaP_CODEX_spot_Xonly_focused/extracted_measurements/292"
save_directory = r"/data/rds/DMP/UCEC/TUMFUHET/rrota/Spatial_analysis/results/MyC-CaP_CODEX_spot_Xonly_focused/TOP8_step_2"
key_file = r"/data/rds/DMP/UCEC/TUMFUHET/rrota/Spatial_analysis/data/15K_key_L+S.csv"

MAX_HAMMING_DISTANCE = 0
CHUNK_SIZE = 2000   # Reduce to 1000 or 500 if RAM is tight

# =====================================================
# PREPARE OUTPUT DIRECTORY
# =====================================================

if not os.path.exists(save_directory):
    os.mkdir(save_directory)

files = [f for f in os.listdir(csv_directory) if f.endswith(".csv")]

# =====================================================
# LOAD KEY
# =====================================================

print("Loading key file...")
key = pd.read_csv(key_file)

barcode_dict = {}

for _, row in key.iterrows():

    long_val = str(row["LONG"]).strip()
    if not long_val or long_val.lower() == "nan":
        continue

    parts = [p for p in long_val.split("--") if p.strip() != ""]
    if len(parts) != 8:
        continue

    try:
        bc_numbers = [int(p) for p in parts]
    except ValueError:
        continue

    barcode = ""
    for i in range(1, 19):
        barcode += "1" if i in bc_numbers else "0"

    barcode_dict[barcode] = row["ID"]

print(f"Loaded {len(barcode_dict)} valid barcode patterns.\n")

barcode_keys = list(barcode_dict.keys())
key_ids = np.array([barcode_dict[bc] for bc in barcode_keys])

key_matrix = np.array(
    [[int(c) for c in bc] for bc in barcode_keys],
    dtype=np.uint8
)

key_sums = key_matrix.sum(axis=1)

# =====================================================
# COLUMN DEFINITIONS
# =====================================================

columns_to_include_standard = [
    "Object ID",
    "Parent",
    "Centroid X µm",
    "Centroid Y µm"
]

columns_to_include_BC = [
    f"Subcellular: Channel {x}: Num spots estimated"
    for x in range(2, 20)
]

barcode_order = [f"BC{i}" for i in range(1, 19)]

channel_to_barcode_order = {
    "2": "5", "3": "1", "4": "3",
    "5": "8", "6": "2", "7": "9",
    "8": "11", "9": "4", "10": "12",
    "11": "17", "12": "7", "13": "15",
    "14": "6", "15": "10", "16": "18",
    "17": "14", "18": "16", "19": "13"
}

# =====================================================
# PROCESS FILES
# =====================================================

for file in files:

    print("=" * 70)
    print(f"Processing file: {file}")
    print("=" * 70)

    start_time = time.time()

    file_path = os.path.join(csv_directory, file)
    org_df = pd.read_csv(file_path)

    cur_df = org_df[columns_to_include_standard + columns_to_include_BC]

    rename_dict = {}
    for column in cur_df.columns:
        if column.startswith("Subcellular"):
            channel = column.split(":")[1]
            channel_num = channel.split(" ")[-1]
            rename_dict[column] = "BC" + channel_to_barcode_order[channel_num]

    df = cur_df.rename(columns=rename_dict)
    df = df[columns_to_include_standard + barcode_order].copy()

    bc_array = df[barcode_order].values.astype(np.float32)

    row_matrix = np.zeros_like(bc_array, dtype=np.uint8)

    for i in range(bc_array.shape[0]):

        row = bc_array[i]

        positive_idx = np.where(row > 0)[0]

        if len(positive_idx) == 0:
            continue

        if len(positive_idx) <= 11:
            top11_idx = positive_idx
        else:
            top11_idx = positive_idx[
                np.argsort(row[positive_idx])[-11:]
            ]

        filtered_row = np.zeros_like(row)
        filtered_row[top11_idx] = row[top11_idx]

        first_half = filtered_row[:9]
        first_idx = np.where(first_half > 0)[0]

        if len(first_idx) > 0:

            if len(first_idx) <= 4:
                keep_first = first_idx
            else:
                keep_first = first_idx[
                    np.argsort(first_half[first_idx])[-4:]
                ]

            row_matrix[i, keep_first] = 1

        second_half = filtered_row[9:]
        second_idx = np.where(second_half > 0)[0]

        if len(second_idx) > 0:

            if len(second_idx) <= 4:
                keep_second = second_idx
            else:
                keep_second = second_idx[
                    np.argsort(second_half[second_idx])[-4:]
                ]

            row_matrix[i, keep_second + 9] = 1

    n_rows = row_matrix.shape[0]
    print(f"Total rows: {n_rows}\n")

    # =====================================================
    # RESTORE BARCODE STRING COLUMN
    # =====================================================

    print("Generating Barcode ID strings...")

    barcode_strings = np.array(
        ["".join(row.astype(str)) for row in row_matrix],
        dtype=object
    )

    df["Barcode ID"] = barcode_strings

    # =====================================================
    # MEMORY-SAFE HAMMING DISTANCE
    # =====================================================

    print("Computing Hamming distances (RAM safe)...")

    best_distances = np.empty(n_rows, dtype=np.uint8)
    best_indices = np.empty(n_rows, dtype=np.int32)

    start_compute = time.time()

    for start in range(0, n_rows, CHUNK_SIZE):

        end = min(start + CHUNK_SIZE, n_rows)
        chunk = row_matrix[start:end]

        row_sums = chunk.sum(axis=1)
        dot = chunk @ key_matrix.T

        dist_chunk = (
            row_sums[:, None]
            + key_sums[None, :]
            - 2 * dot
        )

        best_distances[start:end] = dist_chunk.min(axis=1)
        best_indices[start:end] = dist_chunk.argmin(axis=1)

        processed = end
        percent = processed / n_rows * 100
        elapsed = time.time() - start_compute
        speed = processed / elapsed if elapsed > 0 else 0
        eta = (n_rows - processed) / speed if speed > 0 else 0

        sys.stdout.write(
            f"\r{percent:6.2f}% | {speed:8.0f} rows/s | ETA: {eta:6.1f}s"
        )
        sys.stdout.flush()

    print("\nDistance computation complete.\n")

    # =====================================================
    # ASSIGNMENT
    # =====================================================

    print("Assigning barcodes...")

    assigned_ids = np.empty(n_rows, dtype=object)
    match_types = np.empty(n_rows, dtype=object)

    start_assign = time.time()

    for i in range(n_rows):

        dist = best_distances[i]

        if dist > MAX_HAMMING_DISTANCE:
            assigned_ids[i] = "No BC"
            match_types[i] = "unassigned"
        else:
            assigned_ids[i] = key_ids[best_indices[i]]
            match_types[i] = "exact" if dist == 0 else "hamming"

        if (i + 1) % CHUNK_SIZE == 0 or i == n_rows - 1:

            processed = i + 1
            percent = processed / n_rows * 100
            elapsed = time.time() - start_assign
            speed = processed / elapsed if elapsed > 0 else 0
            eta = (n_rows - processed) / speed if speed > 0 else 0

            sys.stdout.write(
                f"\r{percent:6.2f}% | {speed:8.0f} rows/s | ETA: {eta:6.1f}s"
            )
            sys.stdout.flush()

    print("\nAssignment complete.\n")

    # =====================================================
    # SAVE
    # =====================================================

    df["Assigned_ID"] = assigned_ids
    df["hamming_distance"] = best_distances
    df["match_type"] = match_types

    output_path = os.path.join(
        save_directory,
        file.replace(".csv", f"_BC_Hd_{MAX_HAMMING_DISTANCE}.csv")
    )

    df.to_csv(output_path, index=False)

    elapsed_total = time.time() - start_time

    exact_count = np.sum(match_types == "exact")
    corrected_count = np.sum(match_types == "hamming")
    unassigned_count = np.sum(match_types == "unassigned")

    print("-" * 70)
    print(f"Finished in {elapsed_total:.2f} seconds")
    print(f"Exact: {exact_count} ({exact_count/n_rows*100:.2f}%)")
    print(f"Corrected: {corrected_count} ({corrected_count/n_rows*100:.2f}%)")
    print(f"Unassigned: {unassigned_count} ({unassigned_count/n_rows*100:.2f}%)")
    print(f"Saved → {output_path}\n")

print("✅ ALL FILES COMPLETE.")
