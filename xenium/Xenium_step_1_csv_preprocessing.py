import pandas as pd
from collections import defaultdict
import os
import sys

# -------------------------
# Ensure prints are flushed immediately
# -------------------------
sys.stdout.reconfigure(line_buffering=True)

# =========================
# File paths
# =========================
filtered_csv = r"path_to/Xenium_transcripts.csv"
output_csv = r"path_to/Xenium_step1.csv"

chunksize = 1_000_000

# -------------------------
# Check input file existence
# -------------------------
if not os.path.exists(filtered_csv):
    print(f"❌ ERROR: Input CSV file not found at {filtered_csv}. Exiting.", flush=True)
    sys.exit(1)

print("Step 1 skipped: Filtered CSV already exists.", flush=True)
print("Step 2: Building cell-by-feature matrix with coordinates…", flush=True)

# Dictionaries to store counts and coordinates
cell_feature_counts = defaultdict(lambda: defaultdict(int))
cell_coords_sum = defaultdict(lambda: {'x': 0.0, 'y': 0.0, 'count': 0})

chunk_count = 0

# -------------------------
# Determine total rows for progress estimation (optional)
# -------------------------
try:
    total_rows = sum(1 for _ in open(filtered_csv)) - 1  # subtract header
except Exception:
    total_rows = None
print(f"Total rows counting completed", flush=True)

# -------------------------
# Process in chunks
# -------------------------
for chunk in pd.read_csv(filtered_csv, chunksize=chunksize):
    chunk_count += 1
    
    # Aggregate feature counts per cell
    counts = chunk.groupby(['cell_id', 'feature_name']).size().reset_index(name='N')
    for _, row in counts.iterrows():
        cell_feature_counts[row['cell_id']][row['feature_name']] += row['N']
    
    # Accumulate X/Y coordinates
    for _, row in chunk.iterrows():
        cell = row['cell_id']
        cell_coords_sum[cell]['x'] += row['x_location']
        cell_coords_sum[cell]['y'] += row['y_location']
        cell_coords_sum[cell]['count'] += 1

    # Feedback
    processed_rows = min(chunk_count * chunksize, total_rows) if total_rows else "unknown"
    print(f"  ✅ Processed chunk {chunk_count} ({processed_rows} rows), aggregated {len(counts)} cell/feature pairs", flush=True)

# -------------------------
# Convert to DataFrame
# -------------------------
print("\nConverting aggregated counts and coordinates to DataFrame…", flush=True)
matrix_data = []

for i, (cell_id, feature_dict) in enumerate(cell_feature_counts.items(), start=1):
    row = {'cell_id': cell_id}
    
    # Add average coordinates
    coord_info = cell_coords_sum[cell_id]
    if coord_info['count'] > 0:
        row['X'] = coord_info['x'] / coord_info['count']
        row['Y'] = coord_info['y'] / coord_info['count']
    else:
        row['X'] = 0
        row['Y'] = 0
    
    # Add feature counts
    row.update(feature_dict)
    matrix_data.append(row)

    # Periodic feedback for large number of cells
    if i % 1000 == 0:
        print(f"  Processed {i} cells into matrix…", flush=True)

df_matrix = pd.DataFrame(matrix_data)

# Order columns: cell_id, X, Y, then features alphabetically
cols = ['cell_id', 'X', 'Y'] + sorted([c for c in df_matrix.columns if c not in ['cell_id','X','Y']])
df_matrix = df_matrix[cols]

# -------------------------
# Write CSV
# -------------------------
print(f"\nWriting final cell-by-feature matrix with coordinates to {output_csv}…", flush=True)
df_matrix.to_csv(output_csv, index=False)
print(f"✅ Done! Output written to {output_csv}", flush=True)
