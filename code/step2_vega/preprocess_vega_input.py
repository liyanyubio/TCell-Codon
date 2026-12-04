#!/usr/bin/env python3
"""
preprocess_vega_input.py
========================
Stage-2 (VEGA) preprocessing, consolidated from the original notebook
"vega前置.ipynb".

Performs the three operations that turn raw expression matrices into the
``Task1_Merged_<cell>_filtered.csv`` files used for VEGA training:

1. remove low-quality / mistaken cells listed in a barcode file
   (e.g. ``Task1_TestData_Mistake_CD4T.txt``), matching the part of the
   column name after the first "_" against the barcode list;
2. rename matrix columns to ``<CELL><Label>_<barcode>`` using a
   Barcode/Label mapping table produced by Stage 1
   (``EnrichmatrixTest_Label_pre_Result.csv``);
3. export the header (cell-ID list) of every matrix to ``.txt`` so the
   train/test split can be tracked downstream.

Usage:
    python preprocess_vega_input.py \
        --matrix Task1_Merged_CD4T.csv \
        --barcodes Task1_TestData_Mistake_CD4T.txt \
        --label-map ../../data/step1_rf/CD4T/EnrichmatrixTest_Label_pre_Result.csv \
        --cell CD4T --out Task1_Merged_CD4T_filtered.csv
"""

import argparse
import os

import pandas as pd


def remove_mistake_cells(matrix_file: str, barcode_file: str) -> pd.DataFrame:
    """Remove columns whose barcode (suffix after '_') appears in the list."""
    df = pd.read_csv(matrix_file, index_col=0)
    with open(barcode_file, "r", encoding="utf-8") as fh:
        to_remove = {line.strip() for line in fh if line.strip()}

    keep, drop = [], []
    for col in df.columns:
        suffix = str(col).split("_")[-1] if "_" in str(col) else str(col)
        (drop if suffix in to_remove else keep).append(col)

    print(f"[remove] matched {len(drop)} mistake cells out of {len(df.columns)} columns")
    return df[keep]


def rename_by_label(df: pd.DataFrame, label_map_file: str, cell_type: str) -> pd.DataFrame:
    """Rename columns to '<CELL><Label>_<barcode>' using a Barcode/Label map."""
    lab = pd.read_csv(label_map_file)
    if "Barcode" not in lab.columns or "Label" not in lab.columns:
        raise ValueError("label map must contain 'Barcode' and 'Label' columns")
    mapping = dict(zip(lab["Barcode"], lab["Label"]))

    new_cols, renamed, missing = [], 0, 0
    for col in df.columns:
        bare = str(col).split("_")[-1] if "_" in str(col) else str(col)
        if bare in mapping:
            new_cols.append(f"{cell_type}{mapping[bare]}_{bare}")
            renamed += 1
        else:
            new_cols.append(col)
            missing += 1
    print(f"[rename] renamed {renamed} columns, {missing} unmatched (kept as-is)")
    df.columns = new_cols
    return df


def export_header_txt(df: pd.DataFrame, out_txt: str) -> None:
    """Write one column name per line (used as the cell-list reference file)."""
    with open(out_txt, "w", encoding="utf-8") as fh:
        fh.write("\n".join(map(str, df.columns)) + "\n")
    print(f"[header] wrote {len(df.columns)} cell IDs to {out_txt}")


def main() -> None:
    ap = argparse.ArgumentParser(description="Stage-2 VEGA input preprocessing")
    ap.add_argument("--matrix", required=True, help="raw expression matrix CSV (genes x cells)")
    ap.add_argument("--barcodes", help="txt list of mistake-cell barcodes to remove")
    ap.add_argument("--label-map", help="CSV with Barcode/Label columns (Stage-1 output)")
    ap.add_argument("--cell", default="CD4T", choices=["CD4T", "CD8T"])
    ap.add_argument("--out", required=True, help="output filtered CSV path")
    args = ap.parse_args()

    df = pd.read_csv(args.matrix, index_col=0)
    print(f"[load] {args.matrix}: {df.shape[0]} genes x {df.shape[1]} cells")

    if args.barcodes:
        df = remove_mistake_cells(args.matrix, args.barcodes)
    if args.label_map:
        df = rename_by_label(df, args.label_map, args.cell)

    df.to_csv(args.out)
    print(f"[save] filtered matrix written to {args.out}")

    txt_out = os.path.splitext(args.out)[0] + ".txt"
    export_header_txt(df, txt_out)


if __name__ == "__main__":
    main()
