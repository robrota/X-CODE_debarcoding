import os
import glob
import numpy as np
import pandas as pd
import sys
from collections import Counter
from scipy.spatial import cKDTree

# -------------------------
# Real-time printing
# -------------------------
if hasattr(sys.stdout, "reconfigure"):
    try:
        sys.stdout.reconfigure(line_buffering=True)
    except Exception:
        pass

# =========================
# Folders
# =========================
input_folder = r"INPUT_FOLDER"

output_folder = r"OUTPUT_FOLDER"

os.makedirs(output_folder, exist_ok=True)

# =========================
# Parameters
# =========================
r = "Radius in um"
d = "Hamming distance"

TOTAL_BCS = 8
TOP_BC_COLUMNS = [f"BC{i}" for i in range(1, TOTAL_BCS + 1)]
CORR_BC_COLUMNS = [f"Corrected_BC{i}" for i in range(1, TOTAL_BCS + 1)]

MAX_ITERS = 7
PRINT_EVERY = 10000

# =========================
# Helper functions
# =========================
def row_bcs_to_set_from(cols, row):
    vals = pd.to_numeric(row[cols], errors="coerce")
    return set(vals.dropna().astype(int).tolist())

def build_barcode8_vector(row):
    vals = pd.to_numeric(
        [row[f"Corrected_BC{i+1}"] for i in range(TOTAL_BCS)],
        errors="coerce"
    )

    active = set(pd.Series(vals).dropna().astype(int).tolist())

    return [1 if i in active else 0 for i in range(1, TOTAL_BCS + 1)]

# =========================
# Process all CSV files
# =========================
csv_files = sorted(glob.glob(os.path.join(input_folder, "*.csv")))

print(f"Found {len(csv_files)} CSV files")

for file_idx, input_csv in enumerate(csv_files, start=1):

    print("\n" + "=" * 80)
    print(f"[{file_idx}/{len(csv_files)}] Processing:")
    print(input_csv)

    base_name = os.path.splitext(os.path.basename(input_csv))[0]
    output_csv = os.path.join(
        output_folder,
        f"{base_name}_step3_7_iteration_100um_4of8_remapped_only.csv"
    )

    try:

        # =========================
        # Load data
        # =========================
        print("➡ Reading file...", flush=True)
        df = pd.read_csv(input_csv)

        # =========================
        # Sanity checks
        # =========================
        required_cols = {"X", "Y", "ID", "LONG", *TOP_BC_COLUMNS}
        missing = required_cols - set(df.columns)

        if missing:
            print(f"⚠ Skipping file. Missing columns: {sorted(missing)}")
            continue

        # =========================
        # Initialize corrected columns
        # =========================
        if "Corrected_ID" not in df.columns:
            df["Corrected_ID"] = df["ID"]

        if "Corrected_LONG" not in df.columns:
            df["Corrected_LONG"] = df["LONG"]

        for i in range(TOTAL_BCS):
            col = f"Corrected_BC{i+1}"

            if col not in df.columns:
                df[col] = df[TOP_BC_COLUMNS[i]]

        # =========================
        # Original perfect cells
        # =========================
        print("➡ Marking originally-perfect dominants...", flush=True)

        df["Original_BC_set"] = df.apply(
            lambda r: row_bcs_to_set_from(TOP_BC_COLUMNS, r),
            axis=1
        )

        df["OriginalPerfect"] = (
            df["ID"].notna()
            & df["LONG"].notna()
            & (df["Original_BC_set"].apply(len) == TOTAL_BCS)
        )

        # =========================
        # KDTree
        # =========================
        coords = df[["X", "Y"]].to_numpy()
        tree = cKDTree(coords)
        neighbors_indices_list = tree.query_ball_point(coords, r)

        # =========================
        # Iterative correction
        # =========================
        print("➡ Applying dominant-barcode spatial correction...", flush=True)

        total_corrected = 0

        for it in range(1, MAX_ITERS + 1):

            print(f"\n🔁 Iteration {it}", flush=True)

            ids = df["Corrected_ID"].to_numpy()
            longs = df["Corrected_LONG"].to_numpy()

            df["Corrected_BC_set"] = df.apply(
                lambda r: row_bcs_to_set_from(CORR_BC_COLUMNS, r),
                axis=1
            )

            bc_sets = df["Corrected_BC_set"].to_numpy()

            if it == 1:
                dominant_ok = df["OriginalPerfect"].to_numpy()
            else:
                corrected_full = (
                    df["Corrected_BC_set"].apply(len).to_numpy()
                    == TOTAL_BCS
                )

                corrected_long_ok = (
                    df["Corrected_LONG"].notna().to_numpy()
                )

                dominant_ok = corrected_full & corrected_long_ok

            corrected_this_iter = 0

            for idx, neighbors_idx in enumerate(neighbors_indices_list):

                if not neighbors_idx:
                    continue

                cand_idx = np.array(neighbors_idx, dtype=int)

                strong_mask = dominant_ok[cand_idx]

                if not np.any(strong_mask):
                    continue

                strong_idx = cand_idx[strong_mask]

                neighbor_ids = ids[strong_idx]

                valid_mask = pd.notna(neighbor_ids)

                if not np.any(valid_mask):
                    continue

                strong_idx = strong_idx[valid_mask]
                neighbor_ids = neighbor_ids[valid_mask]

                counts = Counter(neighbor_ids)
                max_count = max(counts.values())

                dominant_candidates = sorted(
                    [k for k, v in counts.items() if v == max_count],
                    key=lambda x: str(x)
                )

                dominant_id = dominant_candidates[0]

                dom_positions = [
                    i for i, j in enumerate(strong_idx)
                    if ids[j] == dominant_id
                ]

                dominant_row_idx = strong_idx[dom_positions[0]]

                cell_bc = bc_sets[idx]
                dominant_bc = bc_sets[dominant_row_idx]

                bc_diff = len(
                    cell_bc.symmetric_difference(dominant_bc)
                )

                if bc_diff <= d:

                    df.at[idx, "Corrected_ID"] = dominant_id
                    df.at[idx, "Corrected_LONG"] = longs[dominant_row_idx]

                    dom_vals_sorted = sorted(list(dominant_bc))

                    for i_b in range(TOTAL_BCS):
                        df.at[idx, f"Corrected_BC{i_b+1}"] = (
                            dom_vals_sorted[i_b]
                            if i_b < len(dom_vals_sorted)
                            else ""
                        )

                    corrected_this_iter += 1

                if idx % PRINT_EVERY == 0 and idx > 0:
                    print(
                        f" • Processed {idx} cells",
                        flush=True
                    )

            print(
                f"✅ Iteration {it} complete | Changes: {corrected_this_iter}",
                flush=True
            )

            total_corrected += corrected_this_iter

            if corrected_this_iter == 0:
                print(
                    "🟢 Converged — no further changes.",
                    flush=True
                )
                break

        # =========================
        # Rebuild barcode vectors
        # =========================
        print("➡ Rebuilding Corrected_Barcode8...", flush=True)

        barcode8_matrix = df.apply(
            build_barcode8_vector,
            axis=1,
            result_type="expand"
        )

        barcode8_matrix.columns = [
            f"Corrected_Barcode8_{i}"
            for i in range(1, TOTAL_BCS + 1)
        ]

        for col in barcode8_matrix.columns:
            df[col] = barcode8_matrix[col].astype(int)

        df["Corrected_Barcode8_str"] = df[
            [f"Corrected_Barcode8_{i}" for i in range(1, TOTAL_BCS + 1)]
        ].astype(str).agg(",".join, axis=1)

        # =========================
        # Save
        # =========================
        df.to_csv(output_csv, index=False)

        print(
            f"✅ DONE | Corrected cells: {total_corrected}"
        )

        print(
            f"💾 Saved: {output_csv}"
        )

    except Exception as e:

        print(f"❌ ERROR in {input_csv}")
        print(e)

print("\n🎉 ALL FILES COMPLETED")