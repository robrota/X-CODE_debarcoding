library(data.table)
library(ggplot2)
library(patchwork)
library(viridis)

# ---- 1. Paths ----
input_dir <- "path to input folder"
key_file <- "path to key file"
output_dir <- "path to output folder"

if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

# ---- 2. Files ----
input_files <- list.files(input_dir, pattern = "\\.csv$", full.names = TRUE)

# ---- 3. Load key ----
key_dt <- fread(key_file)
setnames(key_dt, toupper(names(key_dt)))

# ---- 4. Loop ----
for (input_file in input_files) {
  
  cat("\nProcessing:", input_file, "\n")
  
  base_name <- tools::file_path_sans_ext(basename(input_file))
  
  # =========================================================
  # ✅ CREATE SAMPLE-SPECIFIC SUBFOLDER
  # =========================================================
  sample_dir <- file.path(output_dir, paste0(base_name, "_step3"))
  
  if (!dir.exists(sample_dir)) dir.create(sample_dir)
  # ---- Read ----
  dt <- fread(input_file)
  
  # ---- Remove UNASSIGNED ----
  dt <- dt[!grepl("UNASSIGNED", cell_id)]
  
  # ---- Select ----
  bc_cols <- paste0("BC", 1:18)
  data_subset <- dt[, c("cell_id", "X", "Y", bc_cols), with = FALSE]
  
  # ---- Convert ----
  data_subset[, (bc_cols) := lapply(.SD, as.numeric), .SDcols = bc_cols]
  
  # ✅ NA → 0
  data_subset[, (bc_cols) := lapply(.SD, function(x) {
    x[is.na(x)] <- 0
    x
  }), .SDcols = bc_cols]
  
  # =========================================================
  # ✅ 1. THRESHOLDS
  # =========================================================
  thresholds <- sapply(bc_cols, function(col) {
    quantile(data_subset[[col]], 0.75, na.rm = TRUE)
  })
  
  names(thresholds) <- bc_cols
  
  write.csv(
    data.frame(BC = bc_cols, Threshold = thresholds),
    file.path(sample_dir, paste0(base_name, "_BC_thresholds.csv")),
    row.names = FALSE
  )
  
  # =========================================================
  # ✅ 2. DISTRIBUTION PLOTS
  # =========================================================
  # =========================================================
  # ✅ 2. DISTRIBUTION PLOTS (EACH BC = OWN MAX SCALE)
  # =========================================================
  dist_plots <- lapply(bc_cols, function(bc) {
    
    df <- data.frame(value = data_subset[[bc]])
    
    # Each barcode gets its own TRUE maximum
    bc_max <- max(df$value, na.rm = TRUE)
    
    ggplot(df, aes(x = value)) +
      geom_histogram(
        bins = 50,
        fill = "grey70",
        color = "black"
      ) +
      geom_density(
        aes(y = ..count..),
        color = "blue",
        linewidth = 0.6
      ) +
      geom_vline(
        xintercept = thresholds[bc],
        color = "red",
        linetype = "dashed",
        linewidth = 0.4
      ) +
      scale_x_continuous(
        limits = c(0, bc_max)   # <- each plot ends at its own max
      ) +
      ggtitle(paste0(bc, " (max=", round(bc_max, 2), ")")) +
      theme_minimal() +
      theme(
        axis.text = element_text(size = 6),
        axis.title = element_text(size = 7),
        plot.title = element_text(size = 8)
      )
  })
  
  dist_panel <- wrap_plots(dist_plots, ncol = 6)
  
  ggsave(
    file.path(sample_dir, paste0(base_name, "_BC_distribution.tif")),
    dist_panel,
    width = 14,
    height = 8,
    units = "in",
    dpi = 300,
    compression = "lzw"
  )
  
  # =========================================================
  # ✅ 3. BINARIZATION
  # =========================================================
  bc_binary <- as.data.table(
    mapply(function(x, thr) {
      ifelse(x > thr, 1, 0)
    }, data_subset[, ..bc_cols], thresholds, SIMPLIFY = FALSE
    )
  )
  
  setnames(bc_binary, bc_cols)
  
  # ---- Pattern ----
  bc_binary[, BC_pattern := apply(.SD, 1, function(row) {
    pos <- which(row == 1)
    if (length(pos) == 0) NA else paste(pos, collapse = "--")
  }), .SDcols = bc_cols]
  
  # ---- Decode ----
  bc_binary[, BC_ID := key_dt$ID[match(BC_pattern, key_dt$LONG)]]
  
  # =========================================================
  # ✅ 4. OUTPUT TABLE
  # =========================================================
  output <- cbind(
    data_subset[, .(cell_id, X, Y)],
    bc_binary
  )
  
  write.csv(
    output,
    file.path(sample_dir, paste0(base_name, "_debarcoded.csv")),
    row.names = FALSE
  )
  
  # =========================================================
  # ✅ 5. FREQUENCY
  # =========================================================
  freq_table <- output[, .N, by = BC_ID][order(-N)]
  setnames(freq_table, c("BC_ID", "Frequency"))
  
  write.csv(
    freq_table,
    file.path(sample_dir, paste0(base_name, "_BC_frequencies.csv")),
    row.names = FALSE
  )
  
  # =========================================================
  # ✅ 6. SPATIAL MAP (ONLY ASSIGNED CELLS)
  # =========================================================
  plot_dt <- copy(output)
  
  # ✅ KEEP ONLY CELLS WITH A BARCODE
  plot_dt <- plot_dt[!is.na(BC_ID)]
  
  # Convert to factor
  plot_dt[, BC_ID := as.factor(BC_ID)]
  
  p_spatial <- ggplot(plot_dt, aes(x = X, y = Y, color = BC_ID)) +
    geom_point(size = 0.3, alpha = 0.8) +
    scale_color_viridis_d() +
    coord_fixed() +
    ggtitle(paste0(base_name, " - Spatial Map")) +
    theme_void() +
    theme(
      legend.position = "none"
    )
  
  ggsave(
    file.path(sample_dir, paste0(base_name, "_spatial_map.tif")),
    p_spatial,
    width = 8,
    height = 8,
    units = "in",
    dpi = 300,
    compression = "lzw"
  )
  
  
  # =========================================================
  # ✅ 7. MATCH RATE
  # =========================================================
  match_rate <- sum(!is.na(output$BC_ID)) / nrow(output)
  cat("Match rate:", round(match_rate * 100, 2), "%\n")
}

cat("\n✅ All files processed!\n")