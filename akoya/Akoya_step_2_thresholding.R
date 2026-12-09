library(data.table)
library(ggplot2)
library(patchwork)
library(viridis)

# =========================================================
# 1. PATHS
# =========================================================
input_dir <- "Z:/rrota/Spatial_analysis/results/260717_Spike_in/Focused/Extracted_measurements"
key_file <- "Z:/rrota/Spatial_analysis/data/15K_key_L+S.csv"
output_dir <- "Z:/rrota/Spatial_analysis/results/260717_Spike_in/Focused/Thresholding/Before_SC"

if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# =========================================================
# 2. FILES
# =========================================================
input_files <- list.files(input_dir, pattern = "\\.csv$", full.names = TRUE)

if (length(input_files) == 0) stop("❌ No CSV files found")

# =========================================================
# 3. LOAD KEY
# =========================================================
key_dt <- fread(key_file)
setnames(key_dt, toupper(names(key_dt)))

# =========================================================
# 4. LOOP
# =========================================================
for (input_file in input_files) {
  
  cat("\nProcessing:", input_file, "\n")
  
  base_name <- tools::file_path_sans_ext(basename(input_file))
  
  sample_dir <- file.path(output_dir, paste0(base_name, "_step3"))
  if (!dir.exists(sample_dir)) dir.create(sample_dir)
  
  # -----------------------------------------------------
  # READ
  # -----------------------------------------------------
  dt <- fread(input_file)
  
  # Remove encoding artifacts (e.g. Â)
  setnames(dt, gsub("Â", "", names(dt)))
  
  # Metadata columns
  setnames(
    dt,
    old = c("Object ID", "Centroid X µm", "Centroid Y µm"),
    new = c("cell_id", "X", "Y"),
    skip_absent = TRUE
  )
  
  # -----------------------------------------------------
  # CHANNEL -> BARCODE MAPPING
  # -----------------------------------------------------
  channel_to_barcode_order <- c(
    "2"  = "5",
    "3"  = "1",
    "4"  = "3",
    "5"  = "8",
    "6"  = "2",
    "7"  = "9",
    "8"  = "11",
    "9"  = "4",
    "10" = "12",
    "11" = "17",
    "12" = "7",
    "13" = "15",
    "14" = "6",
    "15" = "10",
    "16" = "18",
    "17" = "14",
    "18" = "16",
    "19" = "13"
  )
  
  # Rename Subcellular columns to BC columns
  for (ch in names(channel_to_barcode_order)) {
    
    old_name <- paste0(
      "Subcellular: Channel ",
      ch,
      ": Num spots estimated"
    )
    
    new_name <- paste0("BC", channel_to_barcode_order[ch])
    
    if (old_name %in% names(dt)) {
      setnames(dt, old = old_name, new = new_name)
    }
  }
  
  # -----------------------------------------------------
  # CHECK REQUIRED COLUMNS
  # -----------------------------------------------------
  if (!all(c("cell_id","X","Y") %in% names(dt))) {
    stop("Missing required columns.")
  }
  
  # -----------------------------------------------------
  # REMOVE UNASSIGNED CELLS
  # -----------------------------------------------------
  dt <- dt[!grepl("UNASSIGNED", cell_id)]
  
  # -----------------------------------------------------
  # BARCODE SIGNALS
  # -----------------------------------------------------
  bc_cols <- paste0("BC", 1:18)
  
  missing_bc <- setdiff(bc_cols, names(dt))
  
  if (length(missing_bc) > 0) {
    stop(
      paste(
        "Missing barcode columns:",
        paste(missing_bc, collapse = ", ")
      )
    )
  }
  
  # Keep only required columns
  data_subset <- dt[, c("cell_id", "X", "Y", bc_cols), with = FALSE]
  
  # Convert BC columns to numeric
  data_subset[, (bc_cols) := lapply(.SD, as.numeric), .SDcols = bc_cols]
  
  # Replace NA with 0
  data_subset[, (bc_cols) := lapply(.SD, function(x) {
    x[is.na(x)] <- 0
    x
  }), .SDcols = bc_cols]
  
  # =====================================================
  # 1. THRESHOLDS
  # =====================================================
  thresholds <- sapply(bc_cols, function(col) {
    quantile(data_subset[[col]], 0.75, na.rm = TRUE)
  })
  
  fwrite(
    data.frame(BC = bc_cols, Threshold = thresholds),
    file.path(sample_dir, paste0(base_name, "_BC_thresholds.csv"))
  )
  
  # =====================================================
  # 2. DISTRIBUTION PLOTS ✅ UPDATED
  # =====================================================
  dist_plots <- lapply(bc_cols, function(bc) {
    
    df <- data.frame(value = data_subset[[bc]])
    bc_max <- max(df$value, na.rm = TRUE)
    thr_val <- thresholds[bc]
    pct_pos <- round(mean(df$value > thr_val) * 100, 1)
    
    ggplot(df, aes(x = value)) +
      geom_histogram(bins = 50, fill = "grey70", color = "black") +
      geom_density(aes(y = after_stat(count)), color = "blue", linewidth = 0.7) +
      geom_vline(xintercept = thr_val, color = "red", linetype = "dashed", linewidth = 0.8) +
      annotate("rect", xmin = thr_val, xmax = Inf, ymin = 0, ymax = Inf,
               alpha = 0.08, fill = "red") +
      scale_x_continuous(limits = c(0, bc_max)) +
      ggtitle(paste0(bc, " (thr=", round(thr_val,2), ", +=", pct_pos, "%)")) +
      theme_minimal(base_size = 8)
  })
  
  dist_panel <- wrap_plots(dist_plots, ncol = 6)
  
  ggsave(
    file.path(sample_dir, paste0(base_name, "_BC_distribution.tif")),
    dist_panel,
    width = 14, height = 8, dpi = 300, compression = "lzw"
  )
  
  # =====================================================
  # 3. BINARIZATION
  # =====================================================
  bc_binary <- as.data.table(
    mapply(function(x, thr) ifelse(x > thr, 1, 0),
           data_subset[, ..bc_cols], thresholds, SIMPLIFY = FALSE)
  )
  
  setnames(bc_binary, bc_cols)
  
  # pattern encoding
  bc_binary[, BC_pattern := apply(.SD, 1, function(row) {
    pos <- which(row == 1)
    if (length(pos) == 0) NA else paste(pos, collapse = "--")
  }), .SDcols = bc_cols]
  
  # decode safely
  bc_binary[, BC_ID := key_dt$ID[match(BC_pattern, key_dt$LONG)]]
  
  # =====================================================
  # 4. OUTPUT
  # =====================================================
  output <- cbind(data_subset[, .(cell_id, X, Y)], bc_binary)
  
  fwrite(output, file.path(sample_dir, paste0(base_name, "_debarcoded.csv")))
  
  # =====================================================
  # 5. FREQUENCY
  # =====================================================
  freq_table <- output[, .N, by = BC_ID][order(-N)]
  setnames(freq_table, c("BC_ID", "Frequency"))
  
  fwrite(freq_table, file.path(sample_dir, paste0(base_name, "_BC_frequencies.csv")))
  
  # =====================================================
  # 6. SPATIAL
  # =====================================================
  plot_dt <- output[!is.na(BC_ID)]
  plot_dt[, BC_ID := as.factor(BC_ID)]
  
  p <- ggplot(plot_dt, aes(X, Y, color = BC_ID)) +
    geom_point(size = 0.3) +
    scale_color_viridis_d() +
    coord_fixed() +
    theme_void() +
    theme(legend.position = "none")
  
  ggsave(
    file.path(sample_dir, paste0(base_name, "_spatial_map.tif")),
    p,
    width = 8, height = 8, dpi = 300, compression = "lzw"
  )
  
  # =====================================================
  # 7. MATCH RATE ✅ IMPROVED
  # =====================================================
  match_rate <- sum(!is.na(output$BC_ID)) / nrow(output)
  
  fwrite(
    data.frame(Sample = base_name, Match_rate = match_rate),
    file.path(sample_dir, paste0(base_name, "_match_rate.csv"))
  )
  
  cat("✅ Match rate:", round(match_rate * 100, 2), "%\n")
}

# =========================
# ✅ SUMMARY FILE (NEW ✅)
# =========================

cat("\n📊 Building summary...\n")

summary_df <- data.frame(
  sample = colnames(bc_matrix)[-1],
  total_counts = colSums(bc_matrix[,-1])
)

# ✅ assigned cells = total counts
summary_df <- summary_df %>%
  mutate(
    assigned_cells = total_counts
  )

# ✅ get input cells (same logic as before)
summary_df$input_cells <- sapply(summary_df$sample, function(s) {
  
  input_file <- list.files(
    "Z:/rrota/Spatial_analysis/results/MyC-CaP_CODEX_spot_Xonly/Debarcoded_estimated_spots_all/Hamming_0",
    pattern = s,
    full.names = TRUE
  )[1]
  
  if (!is.na(input_file)) {
    nrow(read_csv(input_file, show_col_types = FALSE))
  } else {
    NA
  }
})

# ✅ compute QC metrics
summary_df <- summary_df %>%
  mutate(
    unassigned_cells = input_cells - assigned_cells,
    pct_assigned = round(assigned_cells / input_cells * 100, 2),
    pct_unassigned = 100 - pct_assigned
  )

# =========================
# ✅ SAVE
# =========================
summary_file <- file.path(folder, "threshold_assignment_summary.csv")

write_csv(summary_df, summary_file)

cat("\n✅ Summary saved:\n", summary_file, "\n")

library(ggplot2)
library(tidyr)
library(stringr)
library(dplyr)

# -----------------------------
# ✅ SET THRESHOLD
# -----------------------------
n_threshold <-   # <-- change this value

# -----------------------------
# ✅ FILTER CELLS FIRST
# (ASSUMES summary_df HAS BU_count PER CELL)
# -----------------------------
filtered_df <- summary_df %>%
  filter(BU_count > n_threshold)

# -----------------------------
# ✅ RECOMPUTE EFFICIENCY METRICS
# (IMPORTANT: adjust if your logic differs)
# -----------------------------
plot_df <- filtered_df %>%
  select(sample, pct_assigned, pct_unassigned) %>%
  pivot_longer(
    cols = c(pct_assigned, pct_unassigned),
    names_to = "type",
    values_to = "percent"
  )

# rename
plot_df$type <- recode(plot_df$type,
                       pct_assigned = "Assigned",
                       pct_unassigned = "Unassigned")

# -----------------------------
# ✅ GROUPING
# -----------------------------
plot_df <- plot_df %>%
  mutate(
    group = case_when(
      str_detect(sample, "precas") ~ "precas",
      str_detect(sample, "D4") ~ "D4",
      str_detect(sample, "D10") ~ "D10",
      str_detect(sample, "intactend") ~ "intactend",
      str_detect(sample, "castrend") ~ "castrend",
      TRUE ~ "other"
    )
  )

group_order <- c("precas", "D4", "D10", "intactend", "castrend")
plot_df$group <- factor(plot_df$group, levels = group_order)

sample_order <- plot_df %>%
  distinct(sample, group) %>%
  arrange(group, sample) %>%
  pull(sample)

plot_df$sample <- factor(plot_df$sample, levels = sample_order)

# -----------------------------
# ✅ COLORS
# -----------------------------
bar_colors <- c(
  "Assigned" = "#2F9E73",
  "Unassigned" = "#D55E00"
)

# -----------------------------
# ✅ PLOT
# -----------------------------
p_eff <- ggplot(plot_df, aes(x = sample, y = percent, fill = type)) +
  geom_bar(stat = "identity") +
  coord_flip() +
  scale_fill_manual(values = bar_colors) +
  labs(
    title = paste0("Debarcoding Efficiency (BU >", n_threshold, ")"),
    x = "Sample",
    y = "Percentage",
    fill = ""
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.y = element_text(size = 9),
    axis.text.x = element_text(size = 10),
    legend.position = "right",
    plot.title = element_text(size = 14, face = "bold")
  )

# -----------------------------
# ✅ SAVE
# -----------------------------
ggsave(
  file.path(folder, "threshold_debarcoding_efficiency_barplot.svg"),
  p_eff,
  width = 10,
  height = 6
)

cat("\n✅ Efficiency plot saved (BU threshold applied)\n")
cat("\n✅ DONE\n")
