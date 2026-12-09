#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(Seurat)
  library(plotly)
  library(htmlwidgets)
  library(scales)
})
# ============================================================
# USER CONFIGURATION
# ============================================================
# Automatically collect all CSV files
EXPRESSION_FILES <- list.files(
  path="path to input folder",
  pattern="\\.csv$",
  full.names=TRUE
)
KEY_FILE <- "path to key file"
BASE_OUTPUT <- "path to output folder"
# Parameters
PCA_COMPONENTS <- 10
N_NEIGHBORS <- 15
LEIDEN_RESOLUTION <- 1
MIN_ACTIVE_BC <- 2
MIN_CELLS_PER_CLUSTER <- 500
dir.create(
  BASE_OUTPUT,
  recursive=TRUE,
  showWarnings=FALSE
)
# ============================================================
# LOGGING
# ============================================================
log_msg <- function(msg){
  cat(
    sprintf(
      "[%s] %s\n",
      format(Sys.time(),"%Y-%m-%d %H:%M:%S"),
      msg
    ),
    flush=TRUE
  )
}
# ============================================================
# PREPROCESS FUNCTION
# ============================================================
preprocess_expression <- function(df,min_active_bc){
  log_msg("Preprocessing started")
  colnames(df)[1] <- "cell_id"
  # remove UNASSIGNED
  before <- nrow(df)
  df <-
    df[
      df$cell_id!="UNASSIGNED",
    ]
  log_msg(
    paste(
      "Removed",
      before-nrow(df),
      "UNASSIGNED cells"
    )
  )
  if(
    !all(
      c("X","Y") %in% colnames(df)
    )
  ){
    stop("Missing X/Y columns")
  }
  bc_cols <-
    paste0(
      "BC",
      1:18
    )
  bc_cols <-
    bc_cols[
      bc_cols %in% colnames(df)
    ]
  log_msg(
    paste(
      "Using BC channels:",
      paste(
        bc_cols,
        collapse=","
      )
    )
  )
  expr_raw <-
    df[
      ,
      bc_cols,
      drop=FALSE
    ]
  expr_raw[
    is.na(expr_raw)
  ] <- 0
  active_counts <-
    rowSums(
      expr_raw>0
    )
  keep <-
    active_counts>=min_active_bc
  log_msg(
    paste(
      "Cells before filter:",
      nrow(df)
    )
  )
  log_msg(
    paste(
      "Cells after filter:",
      sum(keep)
    )
  )
  df <-
    df[keep,]
  expr_raw <-
    expr_raw[keep,]
  coords <-
    df[
      ,
      c(
        "cell_id",
        "X",
        "Y"
      )
    ]
  expr <-
    log1p(
      as.matrix(expr_raw)
    )
  expr <-
    expr+
    matrix(
      rnorm(
        length(expr),
        0,
        1e-6
      ),
      nrow=nrow(expr)
    )
  colnames(expr)<-bc_cols
  return(
    list(
      coords=coords,
      expr=expr
    )
  )
}
# ============================================================
# SAMPLE PIPELINE FUNCTION
# ============================================================
run_sample <- function(EXPRESSION_FILE){
  t0 <- Sys.time()
  sample_name <-
    tools::file_path_sans_ext(
      basename(EXPRESSION_FILE)
    )
  OUTPUT_PREFIX <-
    file.path(
      BASE_OUTPUT,
      sample_name
    )
  dir.create(
    OUTPUT_PREFIX,
    recursive=TRUE,
    showWarnings=FALSE
  )
  log_msg("--------------------------------")
  log_msg(
    paste(
      "START:",
      sample_name
    )
  )
  log_msg(
    paste(
      "Input:",
      EXPRESSION_FILE
    )
  )
  # ----------------------------
  # LOAD CSV
  # ----------------------------
  df <-
    fread(
      EXPRESSION_FILE
    )
  log_msg(
    paste(
      "Loaded",
      nrow(df),
      "cells"
    )
  )
  prep <-
    preprocess_expression(
      df,
      MIN_ACTIVE_BC
    )
  coords <-
    prep$coords
  expr <-
    prep$expr
  # ============================================================
  # CREATE SEURAT OBJECT
  # ============================================================
  log_msg("Creating Seurat object")
  seu <-
    CreateSeuratObject(
      counts=t(expr),
      meta.data=coords
    )
  # Scale + PCA
  seu <-
    ScaleData(
      seu,
      verbose=FALSE
    )
  log_msg("Running PCA")
  seu <-
    RunPCA(
      seu,
      npcs=PCA_COMPONENTS,
      verbose=FALSE
    )
  # Neighbors
  log_msg("Finding neighbors")
  seu <-
    FindNeighbors(
      seu,
      dims=1:PCA_COMPONENTS,
      k.param=N_NEIGHBORS,
      verbose=FALSE
    )
  # Leiden
  log_msg("Running Leiden clustering")
  seu <-
    FindClusters(
      seu,
      resolution=LEIDEN_RESOLUTION,
      algorithm=4,
      verbose=FALSE
    )
  colnames(seu@meta.data)[
    colnames(seu@meta.data)=="seurat_clusters"
  ] <- "cluster"
  # ============================================================
  # REMOVE SMALL CLUSTERS
  # ============================================================
  log_msg("Removing small clusters")
  cluster_counts <-
    table(
      seu$cluster
    )
  valid_clusters <-
    names(
      cluster_counts[
        cluster_counts >= MIN_CELLS_PER_CLUSTER
      ]
    )
  seu <-
    subset(
      seu,
      subset=
        cluster %in% valid_clusters
    )
  log_msg(
    paste(
      "Cells after cluster filter:",
      ncol(seu)
    )
  )
  # ============================================================
  # STRICT BC FILTER
  # ============================================================
  log_msg(
    "Applying strict top-8 BC filter"
  )
  expr_df <-
    as.data.frame(
      t(
        GetAssayData(
          seu,
          layer="data"
        )
      )
    )
  expr_df$cluster <-
    as.integer(
      seu$cluster
    )
  low_group <-
    paste0(
      "BC",
      1:9
    )
  high_group <-
    paste0(
      "BC",
      10:18
    )
  keep_clusters <- c()
  for(cl in sort(unique(expr_df$cluster))){
    sub <-
      expr_df[
        expr_df$cluster==cl,
      ]
    means <-
      colMeans(
        sub[
          ,
          grep(
            "^BC",
            colnames(sub)
          )
        ]
      )
    top8 <-
      names(
        sort(
          means,
          decreasing=TRUE
        )[1:8]
      )
    low_count <-
      sum(
        top8 %in% low_group
      )
    high_count <-
      sum(
        top8 %in% high_group
      )
    keep <-
      low_count==4 &
      high_count==4
    if(keep){
      keep_clusters <-
        c(
          keep_clusters,
          cl
        )
    }
    log_msg(
      paste(
        "Cluster",
        cl,
        "low=",
        low_count,
        "high=",
        high_count,
        "kept=",
        keep
      )
    )
  }
  seu <-
    subset(
      seu,
      subset=
        cluster %in% keep_clusters
    )
  log_msg(
    paste(
      "Cells after BC filter:",
      ncol(seu)
    )
  )
  # ============================================================
  # COLORS
  # ============================================================
  clusters <-
    sort(
      unique(
        as.character(
          seu$cluster
        )
      )
    )
  cluster_colors <-
    setNames(
      hue_pal()(length(clusters)),
      clusters
    )
  # ============================================================
  # UMAP
  # ============================================================
  log_msg("Running UMAP")
  seu <-
    RunUMAP(
      seu,
      dims=1:PCA_COMPONENTS,
      verbose=FALSE
    )
  um <-
    Embeddings(
      seu,
      "umap"
    )
  umap_df <-
    data.frame(
      UMAP1=um[,1],
      UMAP2=um[,2],
      cluster=
        as.character(
          seu$cluster
        )
    )
  write.csv(
    umap_df,
    file.path(
      OUTPUT_PREFIX,
      "umap.csv"
    ),
    row.names=FALSE
  )
  fig_umap <-
    plot_ly(
      umap_df,
      x=~UMAP1,
      y=~UMAP2,
      color=~cluster,
      colors=cluster_colors,
      type="scatter",
      mode="markers"
    )
  fig_umap <-
    fig_umap %>%
    layout(
      width=800,
      height=800,
      plot_bgcolor="black",
      paper_bgcolor="black",
      xaxis=list(
        scaleanchor="y"
      )
    )
  fig_umap <-
    fig_umap %>%
    add_markers(
      marker=list(
        size=3
      )
    )
  saveWidget(
    fig_umap,
    file.path(
      OUTPUT_PREFIX,
      "umap.html"
    ),
    selfcontained=TRUE
  )
  # ============================================================
  # SPATIAL PLOT
  # ============================================================
  log_msg("Creating spatial plot")
  spatial_df <-
    data.frame(
      cell_id=
        seu$cell_id,
      X=
        seu$X,
      Y=
        seu$Y,
      cluster=
        as.character(
          seu$cluster
        )
    )
  fig_spatial <-
    plot_ly(
      spatial_df,
      x=~X,
      y=~Y,
      color=~cluster,
      colors=cluster_colors,
      type="scatter",
      mode="markers"
    )
  fig_spatial <-
    fig_spatial %>%
    layout(
      width=800,
      height=800,
      plot_bgcolor="black",
      paper_bgcolor="black",
      yaxis=list(
        autorange="reversed",
        scaleanchor="x"
      )
    )
  fig_spatial <-
    fig_spatial %>%
    add_markers(
      marker=list(
        size=2
      )
    )
  saveWidget(
    fig_spatial,
    file.path(
      OUTPUT_PREFIX,
      "spatial_clusters.html"
    ),
    selfcontained=TRUE
  )
  # ============================================================
  # MATCH CLUSTERS TO KEY
  # ============================================================
  log_msg("Matching clusters to key")
  key_df <-
    fread(
      KEY_FILE
    )
  if(
    !"LONG" %in% colnames(key_df)
  ){
    stop(
      "Key file must contain LONG column"
    )
  }
  identity_col <-
    setdiff(
      colnames(key_df),
      "LONG"
    )[1]
  key_map <-
    setNames(
      key_df[[identity_col]],
      key_df$LONG
    )
  cluster_markers <- list()
  cluster_identity <- list()
  # expression matrix
  expr_df <-
    as.data.frame(
      t(
        GetAssayData(
          seu,
          layer="data"
        )
      )
    )
  expr_df$cluster <-
    as.integer(
      seu$cluster
    )
  for(cl in sort(unique(expr_df$cluster))){
    sub <-
      expr_df[
        expr_df$cluster==cl,
      ]
    means <-
      colMeans(
        sub[
          ,
          grep(
            "^BC",
            colnames(sub)
          )
        ]
      )
    ranked <-
      sort(
        means,
        decreasing=TRUE
      )
    cluster_markers[[as.character(cl)]] <-
      names(ranked)
    top8 <-
      names(ranked)[1:8]
    nums <-
      sort(
        as.numeric(
          gsub(
            "BC",
            "",
            top8
          )
        )
      )
    pattern <-
      paste(
        nums,
        collapse="--"
      )
    identity <-
      ifelse(
        pattern %in% names(key_map),
        key_map[[pattern]],
        "UNKNOWN"
      )
    cluster_identity[[as.character(cl)]] <-
      identity
    log_msg(
      paste(
        "Cluster",
        cl,
        ":",
        pattern,
        "->",
        identity
      )
    )
  }
  # ============================================================
  # SAVE MARKER RANKING
  # ============================================================
  log_msg("Saving marker ranking")
  max_markers <-
    max(
      lengths(
        cluster_markers
      )
    )
  marker_table <-
    do.call(
      cbind,
      lapply(
        cluster_markers,
        function(x){
          length(x) <- max_markers
          x
        }
      )
    )
  marker_table <-
    as.data.frame(
      marker_table
    )
  identity_row <-
    as.data.frame(
      t(
        unlist(
          cluster_identity
        )
      )
    )
  colnames(identity_row) <-
    names(cluster_identity)
  marker_table <-
    rbind(
      identity_row,
      marker_table
    )
  write.csv(
    marker_table,
    file.path(
      OUTPUT_PREFIX,
      "cluster_marker_ranking.csv"
    ),
    row.names=FALSE
  )
  # ============================================================
  # CLUSTER SUMMARY
  # ============================================================
  cluster_summary <-
    data.frame(
      cluster=
        names(
          cluster_identity
        ),
      identity=
        unlist(
          cluster_identity
        )
    )
  cell_counts <-
    table(
      seu$cluster
    )
  cluster_summary$n_cells <-
    as.numeric(
      cell_counts[
        as.character(
          cluster_summary$cluster
        )
      ]
    )
  write.csv(
    cluster_summary,
    file.path(
      OUTPUT_PREFIX,
      "cluster_identities.csv"
    ),
    row.names=FALSE
  )
  # ============================================================
  # CELL LEVEL ANNOTATION
  # ============================================================
  log_msg(
    "Creating cell annotations"
  )
  cell_output <-
    data.frame(
      cell_id=
        seu$cell_id,
      X=
        seu$X,
      Y=
        seu$Y,
      cluster=
        as.integer(
          seu$cluster
        )
    )
  cell_output$identity <-
    cluster_summary$identity[
      match(
        cell_output$cluster,
        cluster_summary$cluster
      )
    ]
  write.csv(
    cell_output,
    file.path(
      OUTPUT_PREFIX,
      "cell_annotations.csv"
    ),
    row.names=FALSE
  )
  log_msg(
    paste(
      "Finished sample:",
      sample_name
    )
  )
  log_msg(
    paste(
      "Runtime:",
      round(
        as.numeric(
          difftime(
            Sys.time(),
            t0,
            units="mins"
          )
        ),
        2
      ),
      "minutes"
    )
  )
}
# ============================================================
# RUN ALL CSV FILES ONE BY ONE
# ============================================================
log_msg(
  paste(
    "Found",
    length(EXPRESSION_FILES),
    "CSV files"
  )
)
for(file in EXPRESSION_FILES){
  tryCatch({
    run_sample(file)
  },
  error=function(e){
    log_msg(
      paste(
        "FAILED:",
        file
      )
    )
    log_msg(
      e$message
    )
  })
}
log_msg(
  "===================================="
)
log_msg(
  "ALL SAMPLES COMPLETED"
)
log_msg(
  "===================================="
)