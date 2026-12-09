# X-CODE

Analysis workflows accompanying:

**Rota, Flittner et al.**  
**X-CODE: a dual RNA barcoding system for multi-platform clonal tracking and spatial phenotyping**

This repository contains code for three independent X-CODE debarcoding workflows:

- DNA sequencing debarcoding
- Akoya PhenoCycler debarcoding
- 10x Xenium debarcoding

15K barcode key with long and short barcodes also provided

---

## Repository Structure

```text
dnaseq/
akoya/
xenium/
reference/
example_data/
```

---

## DNA Sequencing Workflow

The DNA sequencing workflow enables clone identification directly from sequencing data.

### Workflow

1. Sequencing reads
2. Barcode extraction
3. Whitelist matching
4. Clone assignment

### Scripts

```text
dnaseq_debarcoding.sh
```
---

## Akoya PhenoCycler Workflow

The Akoya workflow recovers X-CODE barcodes from multiplexed imaging data.

### Workflow

1. Step 0: Nuclear segmentation
2. Step 1: Subcellular spot detection
3. Step 2: Debarcoding
   - TOP8
   - Thresholding
   - Clustering
4. Step 3: Spatial Expansion

### Scripts

```text
step_0_nuclear_segmentation.groovy
step_1_subcellular_detection.groovy
step_2_TOP8.py
step_2_thresholding.R
step_2_clustering.py
step_3_spatial_expansion.py
```

---

## Xenium Workflow

The Xenium workflow recovers X-CODE barcodes from spatial transcriptomics data.

### Workflow

1. Step 0: Parquet-to-CSV conversion
2. Step 1: Pre-processing
3. Step 2: Debarcoding
   - TOP8
   - Thresholding
   - Clustering
4. Step 3: Spatial Expansion

### Scripts

```text
step_0_parquet_to_csv.py
step_1_preprocessing.py
step_2_TOP8.py
step_2_thresholding.R
step_2_clustering.R
step_3_spatial_expansion.py
```

---

## Debarcoding Methods

Three barcode assignment strategies are implemented.

### TOP8

Assigns barcodes based on the eight highest detected barcode signals per cell.

### Thresholding

Assigns barcodes after binarization of barcode channel intensities using predefined thresholds.

### Clustering

Assigns barcodes through unsupervised clustering of barcode expression profiles followed by whitelist matching.

---

## Requirements

### Python Packages

```text
numpy
pandas
scanpy
anndata
scikit-learn
plotly
matplotlib
```

### R Packages

```text
data.table
ggplot2
patchwork
viridis
```

### Additional Software

```text
QuPath
Python >= 3.10
R >= 4.2
```

---

## Example Usage

Examples are provided within the corresponding workflow directories.

---

## Citation

If you use X-CODE in your research, please cite:

**Rota, Flittner et al.**  
**X-CODE: a dual RNA barcoding system for multi-platform clonal tracking and spatial phenotyping**

---

## Contact

**Roberto Rota**  
The Institute of Cancer Research, London, United Kingdom
