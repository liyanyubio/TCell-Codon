#!/usr/bin/env python3
"""
downstream_vega.py
==================
Stage-2 downstream analysis, consolidated from the original notebook
"vega下游.ipynb".

For a trained VEGA model directory this script:
    1. loads the model and extracts latent (pathway) scores via to_latent();
    2. removes cells labelled 'unknown';
    3. computes neighbours + UMAP on the latent representation and saves
       UMAP plots coloured by cell_type / condition;
    4. trains an MLP classifier on the latent scores using the same
       train/test cell lists as Stage 1 and reports accuracy / F1.

Usage:
    python downstream_vega.py \
        --model-dir model/step2_vega/CD4T \
        --train-list data/step2_vega/Task1_DeTestDataMistake_CD4T_filtered.txt \
        --test-list  data/step2_vega/Task1_TestData_Mistake_CD4T.txt \
        --out results/step2_vega/CD4T
"""

import argparse
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import vega
from sklearn.metrics import accuracy_score, f1_score
from sklearn.neural_network import MLPClassifier
from sklearn.preprocessing import LabelEncoder, StandardScaler


def read_cell_list(path):
    if path and os.path.exists(path):
        with open(path, "r", encoding="utf-8") as fh:
            return [ln.strip() for ln in fh if ln.strip()]
    return None


def latent_scores(model):
    X = np.asarray(model.to_latent())
    adata = model.adata
    if "cell_type" in adata.obs.columns:
        mask = (adata.obs["cell_type"] != "unknown").values
        return adata[mask].copy(), X[mask]
    return adata.copy(), X


def save_umap(adata, out_dir):
    sc.pp.neighbors(adata, use_rep="X_vega", n_neighbors=15)
    sc.tl.umap(adata, min_dist=0.5, random_state=42)
    color_keys = [c for c in ("cell_type", "condition") if c in adata.obs.columns]
    for key in color_keys:
        fig, ax = plt.subplots(figsize=(6, 5))
        sc.pl.umap(adata, color=key, ax=ax, show=False)
        fig.savefig(os.path.join(out_dir, f"umap_{key}.png"), dpi=300, bbox_inches="tight")
        plt.close(fig)
        print(f"[umap] saved umap_{key}.png")


def mlp_benchmark(adata, train_cells, test_cells):
    """Train an MLP on latent scores with the Stage-1 train/test split."""
    le = LabelEncoder().fit(adata.obs["cell_type"])
    y_all = le.transform(adata.obs["cell_type"])
    X_all = np.asarray(adata.obsm["X_vega"])
    ids = list(adata.obs_names)
    idx = {c: i for i, c in enumerate(ids)}

    train_idx = [idx[c] for c in (train_cells or []) if c in idx]
    test_idx = [idx[c] for c in (test_cells or []) if c in idx]
    if not train_idx or not test_idx:
        print("[mlp] train/test cell lists missing or empty; skipped")
        return

    scaler = StandardScaler().fit(X_all[train_idx])
    clf = MLPClassifier(max_iter=500, random_state=42)
    clf.fit(scaler.transform(X_all[train_idx]), y_all[train_idx])
    pred = clf.predict(scaler.transform(X_all[test_idx]))
    acc = accuracy_score(y_all[test_idx], pred)
    f1 = f1_score(y_all[test_idx], pred, average="weighted")
    print(f"[mlp] accuracy={acc:.4f}  weighted-F1={f1:.4f}")
    out = pd.DataFrame({"cell": [ids[i] for i in test_idx],
                        "true": le.inverse_transform(y_all[test_idx]),
                        "pred": le.inverse_transform(pred)})
    return out, acc, f1


def main() -> None:
    ap = argparse.ArgumentParser(description="VEGA downstream analysis")
    ap.add_argument("--model-dir", required=True, help="trained VEGA model directory")
    ap.add_argument("--train-list", help="txt file of training cell IDs")
    ap.add_argument("--test-list", help="txt file of test cell IDs")
    ap.add_argument("--out", required=True, help="output directory for results")
    args = ap.parse_args()

    os.makedirs(args.out, exist_ok=True)
    print(f"[load] loading VEGA model from {args.model_dir}")
    model = vega.VEGA.load(args.model_dir)

    adata, X = latent_scores(model)
    adata.obsm["X_vega"] = X
    print(f"[latent] {X.shape[0]} cells x {X.shape[1]} latent features")

    adata.write(os.path.join(args.out, "adata_latent.h5ad"))
    save_umap(adata, args.out)

    train_cells = read_cell_list(args.train_list)
    test_cells = read_cell_list(args.test_list)
    res = mlp_benchmark(adata, train_cells, test_cells)
    if res is not None:
        res[0].to_csv(os.path.join(args.out, "mlp_predictions.csv"), index=False)
    print("[done] downstream analysis finished")


if __name__ == "__main__":
    main()
