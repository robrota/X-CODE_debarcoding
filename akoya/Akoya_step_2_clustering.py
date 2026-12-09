#!/usr/bin/env python3

import argparse
import pandas as pd
import numpy as np
import scanpy as sc
import plotly.express as px
import os
import re
import time
import json
from sklearn.neighbors import NearestNeighbors

MAX_CELLS_CLUSTER = 200000

# ------------------------------------------------------------
# CHANNEL → BC MAPPING
# ------------------------------------------------------------
channel_to_barcode_order = {
    "2": "5", "3": "1", "4": "3",
    "5": "8", "6": "2", "7": "9",
    "8": "11", "9": "4", "10": "12",
    "11": "17", "12": "7", "13": "15",
    "14": "6", "15": "10", "16": "18",
    "17": "14", "18": "16", "19": "13"
}

# ------------------------------------------------------------
def log(msg):
    print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}", flush=True)

# ------------------------------------------------------------
def save_run_info(output_prefix, args, extra=None):
    info = {
        "timestamp": time.strftime("%Y-%m-%d %H:%M:%S"),
        "parameters": vars(args),
    }

    if extra:
        info.update(extra)

    with open(f"{output_prefix}/run_info.json", "w") as f:
        json.dump(info, f, indent=4)

# ------------------------------------------------------------
def preprocess_expression(df, min_active_bc):

    df = df.rename(columns={
        "Object ID": "cell_id",
        "Centroid X µm": "X",
        "Centroid Y µm": "Y"
    })

    df = df[df["cell_id"] != "UNASSIGNED"]

    channel_cols = [c for c in df.columns if c.startswith("Subcellular: Channel")]

    def extract_channel_num(c):
        return str(re.search(r'Channel (\d+)', c).group(1))

    mapped_cols = {}
    for col in channel_cols:
        ch = extract_channel_num(col)

        if ch not in channel_to_barcode_order:
            continue

        bc_id = channel_to_barcode_order[ch]
        mapped_cols[col] = f"BC{bc_id}"

    df = df.rename(columns=mapped_cols)

    bc_cols = [c for c in df.columns if c.startswith("BC")]
    expr_raw = df[bc_cols].fillna(0).astype(np.float32)

    keep = (expr_raw > 0).sum(axis=1) >= min_active_bc
    df = df[keep].reset_index(drop=True)
    expr_raw = expr_raw[keep].reset_index(drop=True)

    coords = df[["cell_id", "X", "Y"]]

    return coords, expr_raw

# ------------------------------------------------------------
def extract_num(bc):
    return int(bc.replace("BC", ""))

# ------------------------------------------------------------
def style_fig(fig, spatial=False, marker_size=3, opacity=0.7, bg="rgb(20,20,20)"):

    fig.update_layout(
        plot_bgcolor=bg,
        paper_bgcolor=bg,
        font=dict(color="white"),
        width=700,
        height=700,
        legend_title="Cluster",
        yaxis=dict(scaleanchor="x", scaleratio=1),
        xaxis=dict(constrain="domain")
    )

    fig.update_traces(marker=dict(size=marker_size, opacity=opacity))

    if spatial:
        fig.update_yaxes(autorange="reversed")

    fig.update_xaxes(showgrid=False, zeroline=False)
    fig.update_yaxes(showgrid=False, zeroline=False)

    return fig

# ------------------------------------------------------------
def run_single_sample(expression_file, output_prefix, args):

    log(f"Loading {expression_file}")
    df = pd.read_csv(expression_file)

    run_stats = {
        "input_cells": len(df),
        "channels_detected": len([c for c in df.columns if "Channel" in c]),
    }

    coords_all, expr_all = preprocess_expression(df, args.min_active_bc)

    run_stats["post_filter_cells"] = len(expr_all)
    run_stats["post_filter_features"] = expr_all.shape[1]

    del df

    # ------------------ SUBSET ------------------
    if len(expr_all) > MAX_CELLS_CLUSTER:
        idx = np.random.choice(len(expr_all), MAX_CELLS_CLUSTER, replace=False)
    else:
        idx = np.arange(len(expr_all))

    expr_sub = expr_all.iloc[idx].reset_index(drop=True)
    coords_sub = coords_all.iloc[idx].reset_index(drop=True)

    run_stats["subsample_cells"] = len(expr_sub)

    # ------------------ CLUSTERING ------------------
    adata = sc.AnnData(X=expr_sub.values.astype(np.float32))
    adata.obs = coords_sub.copy()
    adata.var_names = expr_sub.columns

    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)

    sc.tl.pca(adata, n_comps=args.pca_components)
    sc.pp.neighbors(adata, n_neighbors=args.n_neighbors)

    sc.tl.leiden(
        adata,
        resolution=args.leiden_resolution,
        key_added="cluster",
        flavor="igraph",
        n_iterations=2,
        directed=False
    )

    adata.obs["cluster"] = adata.obs["cluster"].astype(int)

    run_stats["clusters_initial"] = int(adata.obs["cluster"].nunique())

    # ------------------ PROJECT TO FULL ------------------
    knn = NearestNeighbors(n_neighbors=5)
    knn.fit(adata.X)

    adata_full = sc.AnnData(X=expr_all.values.astype(np.float32))
    adata_full.obs = coords_all.copy()
    adata_full.var_names = expr_all.columns

    sc.pp.normalize_total(adata_full, target_sum=1e4)
    sc.pp.log1p(adata_full)

    _, indices = knn.kneighbors(adata_full.X)

    cluster_sub = adata.obs["cluster"].to_numpy()

    predicted = []
    for neigh in indices:
        votes = cluster_sub[neigh]
        predicted.append(np.bincount(votes).argmax())

    adata_full.obs["cluster"] = np.array(predicted).astype(int)

    run_stats["clusters_projected"] = int(adata_full.obs["cluster"].nunique())

    # ------------------------------------------------------------
    # COLLAPSE WITH STRICT BC RULE
    # ------------------------------------------------------------
    log("Collapsing clusters (STRICT 4+4 BC rule)")

    expr_df = pd.DataFrame(adata_full.X, columns=adata_full.var_names)
    expr_df["cluster"] = adata_full.obs["cluster"].values

    signature_map = {}
    cluster_map = {}

    for clust in sorted(expr_df["cluster"].unique()):

        sub = expr_df[expr_df["cluster"] == clust].drop(columns=["cluster"])
        if sub.shape[0] == 0:
            continue

        means = sub.mean()
        top8 = means.sort_values(ascending=False).head(8).index.tolist()
        nums = [extract_num(bc) for bc in top8]

        low = sum(1 <= n <= 9 for n in nums)
        high = sum(10 <= n <= 18 for n in nums)

        if not (low == 4 and high == 4):
            continue

        signature = tuple(sorted(nums))

        if signature not in signature_map:
            signature_map[signature] = len(signature_map)

        cluster_map[clust] = signature_map[signature]

    run_stats["valid_signature_clusters"] = len(signature_map)

    # ------------------ APPLY MAP ------------------
    def apply_map(adata_obj):
        mask = np.isin(adata_obj.obs["cluster"].values, list(cluster_map.keys()))
        adata_obj = adata_obj[mask].copy()

        adata_obj.obs["cluster"] = (
            adata_obj.obs["cluster"]
            .map(cluster_map)
            .astype(int)
        )

        return adata_obj

    adata_full = apply_map(adata_full)
    adata = apply_map(adata)

    # ------------------------------------------------------------
    # FILTER CLUSTERS
    # ------------------------------------------------------------
    def filter_clusters(adata_obj, min_cells):
        counts = adata_obj.obs["cluster"].value_counts()
        valid = counts[counts >= min_cells].index

        adata_obj = adata_obj[adata_obj.obs["cluster"].isin(valid)].copy()

        remap = {old: i for i, old in enumerate(sorted(valid))}
        adata_obj.obs["cluster"] = adata_obj.obs["cluster"].map(remap).astype(int)

        return adata_obj

    adata_full = filter_clusters(adata_full, args.min_cluster_cells)
    adata = filter_clusters(adata, args.min_cluster_cells)

    run_stats["final_clusters"] = int(adata_full.obs["cluster"].nunique())
    run_stats["final_cells"] = int(adata_full.n_obs)

    log(f"Final clusters: {run_stats['final_clusters']}")
    log(f"Final cells: {run_stats['final_cells']}")

    os.makedirs(output_prefix, exist_ok=True)

    with open(f"{output_prefix}/filter_params.txt", "w") as f:
        f.write(f"min_cluster_cells={args.min_cluster_cells}\n")

    # ------------------------------------------------------------
    # TOP8 OUTPUT
    # ------------------------------------------------------------
    expr_df2 = pd.DataFrame(adata_full.X, columns=adata_full.var_names)
    expr_df2["cluster"] = adata_full.obs["cluster"].values

    rows = []

    for clust in sorted(expr_df2["cluster"].unique()):
        sub = expr_df2[expr_df2["cluster"] == clust].drop(columns=["cluster"])
        if sub.shape[0] == 0:
            continue

        means = sub.mean()
        top8 = means.sort_values(ascending=False).head(8).index.tolist()
        nums = sorted(extract_num(bc) for bc in top8)

        rows.append({
            "cluster": clust,
            "top8_BC_sorted": "--".join(map(str, nums))
        })

    pd.DataFrame(rows).to_csv(f"{output_prefix}/cluster_top8_BC.csv", index=False)

    # ------------------------------------------------------------
    # UMAP
    # ------------------------------------------------------------
    sc.tl.umap(adata)

    um = adata.obsm["X_umap"]

    umap_df = pd.DataFrame({
        "UMAP1": um[:, 0],
        "UMAP2": um[:, 1],
        "cluster": adata.obs["cluster"].astype(str)
    })

    fig_umap = px.scatter(umap_df, x="UMAP1", y="UMAP2", color="cluster")

    fig_umap = style_fig(fig_umap, marker_size=3, opacity=0.75)
    fig_umap.write_html(f"{output_prefix}/umap.html")

    # ------------------------------------------------------------
    # SPATIAL
    # ------------------------------------------------------------
    spatial_df = pd.DataFrame({
        "cell_id": adata_full.obs["cell_id"],
        "X": adata_full.obs["X"],
        "Y": adata_full.obs["Y"],
        "cluster": adata_full.obs["cluster"].astype(str)
    })

    fig_spatial = px.scatter(spatial_df, x="X", y="Y", color="cluster")

    fig_spatial = style_fig(fig_spatial, spatial=True, marker_size=2, opacity=0.7)

    spatial_df.to_csv(f"{output_prefix}/cell_annotations.csv", index=False)
    fig_spatial.write_html(f"{output_prefix}/spatial_clusters.html")

    # ------------------------------------------------------------
    # SAVE RUN INFO
    # ------------------------------------------------------------
    save_run_info(
        output_prefix,
        args,
        extra={
            "stats": run_stats,
            "channel_to_barcode_order": channel_to_barcode_order
        }
    )

# ------------------------------------------------------------
if __name__ == "__main__":

    parser = argparse.ArgumentParser()

    parser.add_argument("--expression", required=True)
    parser.add_argument("--output_prefix", required=True)
    parser.add_argument("--key_file", required=True)

    parser.add_argument("--pca_components", type=int, default=8)
    parser.add_argument("--n_neighbors", type=int, default=10)
    parser.add_argument("--leiden_resolution", type=float, default=0.5)
    parser.add_argument("--min_active_bc", type=int, default=2)
    parser.add_argument("--min_cluster_cells", type=int, default=50)

    args = parser.parse_args()

    run_single_sample(args.expression, args.output_prefix, args)
