import pandas as pd
import sys
from pathlib import Path

# -------------------------
# Ensure prints are flushed immediately
# -------------------------
sys.stdout.reconfigure(line_buffering=True)

# =========================
# INPUT / OUTPUT FOLDERS
# =========================
input_folder = Path(
    "input_folder"
)

key_csv = Path(
    "key_csv"
)

output_folder = Path(
    "output_folder"
)

output_folder.mkdir(parents=True, exist_ok=True)

# =========================
# Parameters
# =========================
BC_COLUMNS = [f"BC{i}" for i in range(1, 19)]
MYC_COLUMN = "MYC"

MAX_HAMMING_DISTANCE = 0

# =========================
# Helper: Find best key match
# =========================
def find_best_match(top8_set, bc_counts, key_dict, max_distance):

    # Exact match
    if top8_set in key_dict:
        return key_dict[top8_set], 0

    best_distance = float("inf")
    best_candidates = []

    for key_set, key_info in key_dict.items():

        distance = len(top8_set.symmetric_difference(key_set))

        if distance < best_distance:
            best_distance = distance
            best_candidates = [(key_set, key_info)]

        elif distance == best_distance:
            best_candidates.append((key_set, key_info))

    # Reject if above threshold
    if best_distance > max_distance:
        return {"ID": "", "LONG": ""}, best_distance

    if not best_candidates:
        return {"ID": "", "LONG": ""}, best_distance

    # Single best candidate
    if len(best_candidates) == 1:
        return best_candidates[0][1], best_distance

    # Tie-break rule
    best_score = -1
    best_key_info = {"ID": "", "LONG": ""}

    for key_set, key_info in best_candidates:

        differing_bcs = key_set.symmetric_difference(top8_set)

        score = 0

        for bc in differing_bcs:

            bc_name = f"BC{bc}"

            if bc_name in bc_counts:
                score += bc_counts[bc_name]

        if score > best_score:
            best_score = score
            best_key_info = key_info

    return best_key_info, best_distance


# =========================
# Read barcode key ONCE
# =========================
print("➡ Reading barcode key...")
df_key = pd.read_csv(key_csv)

key_dict = {}

for _, row in df_key.iterrows():

    long_val = str(row["LONG"]).strip()

    if not long_val or long_val.lower() == "nan":
        continue

    parts = [p for p in long_val.split("--") if p.strip() != ""]

    if len(parts) != 8:
        continue

    try:
        bc_set = frozenset(int(p) for p in parts)

    except ValueError:
        continue

    key_dict[bc_set] = {
        "ID": row["ID"],
        "LONG": long_val
    }

print(f"✅ Loaded {len(key_dict)} valid barcode patterns.\n")

# =========================
# Find all CSV files
# =========================
csv_files = sorted(input_folder.glob("*.csv"))

# Optional: skip already processed files
csv_files = [
    f for f in csv_files
    if "_step2_remapped_only" not in f.name
]

print(f"✅ Found {len(csv_files)} CSV files to process.\n")

# =========================
# Process each file
# =========================
for file_idx, input_csv in enumerate(csv_files, start=1):

    print("=" * 70)
    print(f"📂 Processing file {file_idx}/{len(csv_files)}")
    print(input_csv.name)

    output_csv = output_folder / (
        input_csv.stem + "_step2_remapped_only.csv"
    )

    # =========================
    # Read cell matrix
    # =========================
    print("➡ Reading cell matrix...")
    df = pd.read_csv(input_csv)

    df = df[df[MYC_COLUMN] > 1]

    print(f"✅ Cells with MYC > 1: {len(df)}")

    # =========================
    # Matching
    # =========================
    print("➡ Matching top 8 BCs per cell...")

    rows = []
    total_cells = len(df)

    exact_matches = 0
    corrected_matches = 0
    unassigned = 0

    for counter, (_, row) in enumerate(df.iterrows(), start=1):

        bc_counts = row[BC_COLUMNS]

        top8 = bc_counts.sort_values(
            ascending=False
        ).head(8)

        top8_set = frozenset(
            int(bc.replace("BC", ""))
            for bc in top8.index
            if top8[bc] > 0
        )

        # Exact match
        if top8_set in key_dict:

            key_info = key_dict[top8_set]
            distance = 0

            exact_matches += 1
            match_type = "exact"

        else:

            key_info, distance = find_best_match(
                top8_set,
                bc_counts,
                key_dict,
                MAX_HAMMING_DISTANCE
            )

            if key_info["ID"] != "":

                corrected_matches += 1
                match_type = "hamming"

            else:

                unassigned += 1
                match_type = "unassigned"

        # Output row
        out = {
            "cell_id": row["cell_id"],
            "X": row["X"],
            "Y": row["Y"],
            "MYC": row[MYC_COLUMN],
            "ID": key_info["ID"],
            "LONG": key_info["LONG"],
            "match_type": match_type,
            "hamming_distance": distance
        }

        sorted_bcs = sorted(top8_set)

        for i in range(8):
            out[f"BC{i+1}"] = (
                sorted_bcs[i]
                if i < len(sorted_bcs)
                else ""
            )

        rows.append(out)

        # Progress update
        if counter % 500 == 0:

            percent = counter / total_cells * 100

            print(
                f"{counter}/{total_cells} "
                f"({percent:.1f}%) | "
                f"Exact: {exact_matches} | "
                f"Hamming: {corrected_matches} | "
                f"Unassigned: {unassigned}"
            )

    # =========================
    # Write output
    # =========================
    print("\n➡ Writing output...")

    df_out = pd.DataFrame(rows)

    df_out.to_csv(output_csv, index=False)

    # =========================
    # Summary
    # =========================
    print("\n✅ File complete.")
    print(f"Total cells: {total_cells}")
    print(f"Exact matches: {exact_matches}")
    print(f"Hamming corrected: {corrected_matches}")
    print(f"Unassigned: {unassigned}")

    print(f"\n💾 Output written to:")
    print(output_csv)

print("\n🎉 ALL FILES COMPLETE.")