#!/usr/bin/env python3
"""
train_vega.py
=============
Stage-2 (VEGA) training script, refactored from the original ``VEGA.py``.

Workflow:
    1. load a (genes x cells) CSV matrix produced by preprocess_vega_input.py;
    2. transpose to cells x genes and build an AnnData object;
    3. basic filtering / library-size normalisation / log1p /
       highly-variable-gene selection (mirrors the VEGA tutorial defaults);
    4. annotate obs['cell_type'] / obs['condition'] from cell-name prefixes
       (CD4T1..CD4T9 -> condition_1, CD8T1..CD8T9 -> condition_2);
    5. train a VEGA model and save it (params, attributes, history, AnnData).

Usage:
    python train_vega.py \
        --csv data/step2_vega/Task1_Merged_CD4T_filtered.csv \
        --gmt data/step2_vega/ImmueSet3_HS.gmt \
        --outdir model/step2_vega/CD4T \
        --epochs 50 --n-top-genes 2000
"""

import argparse
import os
import re

import numpy as np
import pandas as pd
import scanpy as sc
import vega


def load_matrix(csv_path: str) -> pd.DataFrame:
    """Read a genes x cells CSV, coerce values to float, transpose to cells x genes."""
    df = pd.read_csv(csv_path, index_col=0)
    df = df.apply(pd.to_numeric, errors="coerce").fillna(0.0)
    df_t = df.T  # cells x genes
    print(f"[load] {df_t.shape[0]} cells x {df_t.shape[1]} genes")
    return df_t


def annotate_cell_types(obs_names):
    """Assign cell_type and condition from '<CELL><k>_<barcode>' prefixes."""
    cell_types, conditions = [], []
    for name in obs_names:
        m = re.match(r"^(CD4T\d+|CD8T\d+)", str(name))
        if m:
            ct = m.group(1)
            cell_types.append(ct)
            conditions.append("condition_1" if ct.startswith("CD4T") else "condition_2")
        else:
            cell_types.append("unknown")
            conditions.append("control")
    return cell_types, conditions


def preprocess(df_t: pd.DataFrame, n_top_genes: int):
    """Build AnnData and run the standard VEGA-tutorial preprocessing."""
    adata = sc.AnnData(X=df_t.values.astype(np.float32))
    adata.var_names = df_t.columns.tolist()
    adata.obs_names = df_t.index.tolist()

    sc.pp.filter_cells(adata, min_genes=10)
    sc.pp.filter_genes(adata, min_cells=3)
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=min(n_top_genes, adata.n_vars))
    adata = adata[:, adata.var.highly_variable]

    adata.obs["n_counts"] = np.asarray(adata.X.sum(axis=1)).ravel()
    adata.obs["n_genes"] = np.asarray((adata.X > 0).sum(axis=1)).ravel()
    adata.var["n_cells"] = np.asarray((adata.X > 0).sum(axis=0)).ravel()
    adata.var["gene_symbol"] = adata.var_names

    cell_types, conditions = annotate_cell_types(adata.obs_names)
    adata.obs["cell_type"] = cell_types
    adata.obs["condition"] = conditions
    print(f"[pp] {adata.n_obs} cells x {adata.n_vars} HVGs; "
          f"cell types: {pd.Series(cell_types).value_counts().to_dict()}")
    return adata


def main() -> None:
    ap = argparse.ArgumentParser(description="Train a VEGA model on a filtered matrix")
    ap.add_argument("--csv", required=True, help="filtered genes x cells CSV")
    ap.add_argument("--gmt", required=True, help="GMT pathway file (e.g. ImmueSet3_HS.gmt)")
    ap.add_argument("--outdir", required=True, help="model output directory")
    ap.add_argument("--epochs", type=int, default=50)
    ap.add_argument("--n-top-genes", type=int, default=2000)
    ap.add_argument("--add-nodes", type=int, default=1)
    ap.add_argument("--positive-decoder", action="store_true", default=True)
    args = ap.parse_args()

    df_t = load_matrix(args.csv)
    adata = preprocess(df_t, args.n_top_genes)

    os.makedirs(args.outdir, exist_ok=True)
    h5ad_path = os.path.join(args.outdir, "anndata.h5ad")
    adata.write(h5ad_path)

    print("[train] setting up VEGA ...")
    vega.utils.setup_anndata(adata)
    model = vega.VEGA(adata, gmt_paths=args.gmt,
                      add_nodes=args.add_nodes,
                      positive_decoder=args.positive_decoder)
    print(model)
    model.train_vega(n_epochs=args.epochs)
    model.save(args.outdir, save_adata=True, save_history=True)
    print(f"[done] model saved to {args.outdir}")


if __name__ == "__main__":
    main()
