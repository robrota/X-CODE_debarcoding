#!/usr/bin/env python3

import os
import time
import pyarrow as pa
import pyarrow.parquet as pq
import pyarrow.csv as pcsv
from tqdm import tqdm

# -----------------------------
# User inputs
# -----------------------------
parquet_file = "path to/transcripts.parquet"
output_dir = "path to output dir"
csv_filename = "sample_name_transcripts.csv"

# -----------------------------
# Optional: use all CPU threads
# -----------------------------
pa.set_cpu_count(os.cpu_count())

# -----------------------------
# Ensure output directory exists
# -----------------------------
os.makedirs(output_dir, exist_ok=True)
csv_file = os.path.join(output_dir, csv_filename)

# -----------------------------
# Safeguard
# -----------------------------
if os.path.isdir(csv_file):
    print(f"WARNING: '{csv_file}' exists as a directory. Removing it...")
    os.rmdir(csv_file)

# -----------------------------
# Open Parquet file
# -----------------------------
pq_file = pq.ParquetFile(parquet_file)
num_row_groups = pq_file.num_row_groups

print(f"Parquet file has {num_row_groups} row groups.", flush=True)

# -----------------------------
# Convert Parquet → CSV
# -----------------------------
total_rows = 0
start_all = time.time()

for i in tqdm(range(num_row_groups), desc="Converting Parquet"):
    start = time.time()

    print(f"\nProcessing row group {i+1}/{num_row_groups}...", flush=True)

    # Read with threading
    table = pq_file.read_row_group(i, use_threads=True)

    rows = table.num_rows
    total_rows += rows

    mode = "wb" if i == 0 else "ab"

    with open(csv_file, mode) as f:
        pcsv.write_csv(
            table,
            f,
            write_options=pcsv.WriteOptions(
                include_header=(i == 0)
            )
        )

    # Timing + progress
    elapsed = time.time() - start
    elapsed_total = time.time() - start_all

    completed = i + 1
    percent = (completed / num_row_groups) * 100

    avg_per_group = elapsed_total / completed
    remaining_groups = num_row_groups - completed
    eta = avg_per_group * remaining_groups

    print(
        f"Row group {completed}/{num_row_groups} done | "
        f"rows: {rows:,} | "
        f"group time: {elapsed:.2f}s | "
        f"total rows: {total_rows:,} | "
        f"progress: {percent:.1f}% | "
        f"ETA: {eta/60:.1f} min",
        flush=True
    )

# -----------------------------
# Final summary
# -----------------------------
total_elapsed = time.time() - start_all

print("\n==============================")
print("CONVERSION COMPLETE")
print("==============================")
print(f"CSV saved to: {csv_file}")
print(f"Total row groups: {num_row_groups}")
print(f"Total rows written: {total_rows:,}")
print(f"Total time: {total_elapsed/60:.2f} min")
print(f"Average speed: {total_rows/total_elapsed:,.0f} rows/sec")
print("==============================")