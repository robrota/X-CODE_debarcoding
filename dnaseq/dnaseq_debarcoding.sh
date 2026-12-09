#!/bin/bash
#SBATCH --job-name=XCODE_NGS
#SBATCH --output=XCODE_NGS.out
#SBATCH --error=XCODE_NGS.err
#SBATCH --partition=smp
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=4:00:00
#SBATCH --mem=16G

set -euo pipefail

############################################################
# X-CODE DNA Sequencing Debarcoding Workflow
#
# Required arguments:
#   1. Input FASTQ directory
#   2. Barcode whitelist CSV
#   3. Output directory
#
# Outputs:
#   - Per-sample barcode counts
#   - Combined count matrix
#   - Percent abundance matrix
#   - QC statistics
############################################################

if [[ $# -ne 3 ]]; then
    echo "Usage:"
    echo "  $0 <input_fastq_dir> <barcode_whitelist.csv> <output_dir>"
    exit 1
fi

############################################################
# INPUTS
############################################################

INPUT_DIR="$1"
WHITELIST="$2"
RESULT_ROOT="$3"

############################################################
# ENVIRONMENT SETUP
############################################################

module load anaconda/3
source /opt/software/easybuild/software/Mamba/23.1.0-0/etc/profile.d/conda.sh

############################################################
# OUTPUT DIRECTORIES
############################################################

TRIMMED_DIR="${RESULT_ROOT}/trimmed_reads"
MERGED_DIR="${RESULT_ROOT}/merged_reads"
FINAL_COUNTS_DIR="${RESULT_ROOT}/barcode_counts"

mkdir -p \
    "$TRIMMED_DIR" \
    "$MERGED_DIR" \
    "$FINAL_COUNTS_DIR"

############################################################
# CHECK DEPENDENCIES
############################################################

for prog in cutadapt NGmerge python3; do
    command -v "$prog" >/dev/null 2>&1 || {
        echo "ERROR: $prog not found in PATH"
        exit 1
    }
done

############################################################
# DISCOVER INPUT FILES
############################################################

shopt -s nullglob

FASTQ_FILES=("$INPUT_DIR"/*.fastq.gz)

if [[ ${#FASTQ_FILES[@]} -eq 0 ]]; then
    echo "ERROR: No FASTQ files found in:"
    echo "$INPUT_DIR"
    exit 1
fi

QC_FILES=()

############################################################
# PROCESS SAMPLES
############################################################

for FILE in "${FASTQ_FILES[@]}"; do

    BASENAME=$(basename "$FILE")

    if [[ "$BASENAME" == *_R1_001.fastq.gz ]]; then

        SAMPLE=$(basename "$FILE" _R1_001.fastq.gz)

        R1="$INPUT_DIR/${SAMPLE}_R1_001.fastq.gz"
        R2="$INPUT_DIR/${SAMPLE}_R2_001.fastq.gz"

        if [[ -f "$R2" ]]; then
            SINGLE_MODE=0
        else
            SINGLE_MODE=1
            INPUT_FASTQ="$R1"
        fi

    else

        [[ "$BASENAME" == *_R2_001.fastq.gz ]] && continue

        SAMPLE=$(basename "$FILE" .fastq.gz)
        SINGLE_MODE=1
        INPUT_FASTQ="$FILE"

    fi

    echo
    echo "================================================="
    echo "Sample       : $SAMPLE"
    echo "Single-end   : $SINGLE_MODE"
    echo "================================================="

    FINAL_COUNTS_FILE="$FINAL_COUNTS_DIR/${SAMPLE}_barcodes.csv"
    QC_FILE="$FINAL_COUNTS_DIR/${SAMPLE}_qc.csv"

    ########################################################
    # TRIMMING / MERGING
    ########################################################

    if [[ "$SINGLE_MODE" -eq 1 ]]; then

        TRIM_SINGLE="$TRIMMED_DIR/${SAMPLE}_trimmed.fastq.gz"

        if [[ ! -s "$TRIM_SINGLE" ]]; then

            cutadapt \
                -a AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC \
                -o "$TRIM_SINGLE" \
                "$INPUT_FASTQ"

        fi

        INPUT_FASTQ="$TRIM_SINGLE"

    else

        TRIM_R1="$TRIMMED_DIR/${SAMPLE}_R1_trimmed.fastq.gz"
        TRIM_R2="$TRIMMED_DIR/${SAMPLE}_R2_trimmed.fastq.gz"
        MERGED_FILE="$MERGED_DIR/${SAMPLE}_merged.fastq"

        if [[ ! -s "$TRIM_R1" || ! -s "$TRIM_R2" ]]; then

            cutadapt \
                -a AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC \
                -A AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT \
                -o "$TRIM_R1" \
                -p "$TRIM_R2" \
                "$R1" "$R2"

        fi

        if [[ ! -s "$MERGED_FILE" ]]; then

            gunzip -c "$TRIM_R1" > "${TRIM_R1%.gz}"
            gunzip -c "$TRIM_R2" > "${TRIM_R2%.gz}"

            NGmerge \
                -u 41 \
                -1 "${TRIM_R1%.gz}" \
                -2 "${TRIM_R2%.gz}" \
                -o "$MERGED_FILE"

            rm -f "${TRIM_R1%.gz}" "${TRIM_R2%.gz}"

        fi

        INPUT_FASTQ="$MERGED_FILE"

    fi

    TMP_FASTQ="${FINAL_COUNTS_DIR}/${SAMPLE}.tmp.fastq"

    if [[ "$INPUT_FASTQ" == *.gz ]]; then
        gunzip -c "$INPUT_FASTQ" > "$TMP_FASTQ"
    else
        cp "$INPUT_FASTQ" "$TMP_FASTQ"
    fi

    ########################################################
    # BARCODE EXTRACTION
    ########################################################

    python3 - "$TMP_FASTQ" "$FINAL_COUNTS_FILE" "$QC_FILE" <<'EOF'

import sys
import re

fastq, out_counts, out_qc = sys.argv[1:]

def revcomp(seq):
    return seq.translate(
        str.maketrans("ACGTacgt", "TGCAtgca")
    )[::-1]

def extract(seq):
    m = re.search(
        r"ATTC([ACGT]{4})CAATTC([ACGT]{4})GTTTT",
        seq
    )
    return m.group(1) + m.group(2) if m else None

counts = {}

total_reads = 0
pattern_reads = 0

with open(fastq) as f:

    while True:

        header = f.readline()

        if not header:
            break

        seq = f.readline().strip()

        f.readline()
        f.readline()

        total_reads += 1

        fw = extract(seq)
        rc = extract(revcomp(seq))

        if fw or rc:

            pattern_reads += 1

            if fw:
                bc = fw
            elif rc:
                bc = rc
            else:
                continue

            counts[bc] = counts.get(bc, 0) + 1

with open(out_counts, "w") as out:

    out.write("barcode,count\n")

    for bc, cnt in sorted(counts.items()):
        out.write(f"{bc},{cnt}\n")

with open(out_qc, "w") as out:

    out.write(
        "sample,total_reads,pattern_reads,total_bc_counts,unique_barcodes\n"
    )

    out.write(
        f"{fastq.split('/')[-1]},"
        f"{total_reads},"
        f"{pattern_reads},"
        f"{sum(counts.values())},"
        f"{len(counts)}\n"
    )

EOF

    rm -f "$TMP_FASTQ"

    QC_FILES+=("$QC_FILE")

    echo "Finished: $SAMPLE"

done

############################################################
# GENERATE COUNT MATRIX
############################################################

MATRIX_FILE="$FINAL_COUNTS_DIR/ALL_SAMPLES_MATRIX.csv"

python3 - "$FINAL_COUNTS_DIR" "$WHITELIST" "$MATRIX_FILE" <<'EOF'

import os
import csv
import sys

dirp, whitelist, outfile = sys.argv[1:]

files = [
    f for f in os.listdir(dirp)
    if f.endswith("_barcodes.csv")
]

samples = sorted(
    f.replace("_barcodes.csv", "")
    for f in files
)

data = {}

for f in files:

    sample = f.replace("_barcodes.csv", "")

    counts = {}

    with open(os.path.join(dirp, f)) as fh:

        next(fh)

        for line in fh:

            bc, cnt = line.strip().split(",")

            counts[bc] = int(cnt)

    data[sample] = counts

bc_list = []

with open(whitelist) as f:
    first = f.readline()
    delim = "\t" if "\t" in first else ","

with open(whitelist) as f:

    reader = csv.reader(f, delimiter=delim)

    for row in reader:

        if len(row) >= 2:
            bc_list.append((row[0], row[1]))

def sort_key(x):

    digits = ''.join(
        c for c in x[0]
        if c.isdigit()
    )

    return int(digits) if digits else 0

bc_list.sort(key=sort_key)

with open(outfile, "w") as out:

    out.write("BC_ID," + ",".join(samples) + "\n")

    for bc_id, bc_seq in bc_list:

        row = [bc_id]

        for sample in samples:

            row.append(
                str(
                    data[sample].get(bc_seq, 0)
                )
            )

        out.write(",".join(row) + "\n")

EOF

############################################################
# GENERATE QC TABLE
############################################################

GLOBAL_QC="$FINAL_COUNTS_DIR/ALL_SAMPLES_QC.csv"

echo "sample,total_reads,pattern_reads,total_bc_counts,unique_barcodes" > "$GLOBAL_QC"

for f in "${QC_FILES[@]}"; do
    tail -n 1 "$f" >> "$GLOBAL_QC"
done

############################################################
# GENERATE PERCENT MATRIX
############################################################

PCT_MATRIX="$FINAL_COUNTS_DIR/ALL_SAMPLES_PERCENT_MATRIX.csv"

python3 - "$FINAL_COUNTS_DIR" "$WHITELIST" "$PCT_MATRIX" <<'EOF'

import os
import csv
import sys

dirp, whitelist, outfile = sys.argv[1:]

files = [
    f for f in os.listdir(dirp)
    if f.endswith("_barcodes.csv")
]

samples = sorted(
    f.replace("_barcodes.csv", "")
    for f in files
)

data = {}
totals = {}

for f in files:

    sample = f.replace("_barcodes.csv", "")

    counts = {}
    total = 0

    with open(os.path.join(dirp, f)) as fh:

        next(fh)

        for line in fh:

            bc, cnt = line.strip().split(",")

            cnt = int(cnt)

            counts[bc] = cnt
            total += cnt

    data[sample] = counts
    totals[sample] = max(total, 1)

bc_list = []

with open(whitelist) as f:
    first = f.readline()
    delim = "\t" if "\t" in first else ","

with open(whitelist) as f:

    reader = csv.reader(f, delimiter=delim)

    for row in reader:

        if len(row) >= 2:
            bc_list.append((row[0], row[1]))

def sort_key(x):

    digits = ''.join(
        c for c in x[0]
        if c.isdigit()
    )

    return int(digits) if digits else 0

bc_list.sort(key=sort_key)

with open(outfile, "w") as out:

    out.write("BC_ID," + ",".join(samples) + "\n")

    for bc_id, bc_seq in bc_list:

        row = [bc_id]

        for sample in samples:

            pct = 100.0 * data[sample].get(bc_seq, 0) / totals[sample]

            row.append(f"{pct:.6f}")

        out.write(",".join(row) + "\n")

EOF

############################################################
# COMPLETE
############################################################

echo
echo "=================================================="
echo "Analysis completed successfully"
echo "=================================================="
echo "Count matrix   : $MATRIX_FILE"
echo "Percent matrix : $PCT_MATRIX"
echo "QC table       : $GLOBAL_QC"
echo "=================================================="