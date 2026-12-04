# PIPELINE_STEP2 — Stage 2 (VEGA) 流程详解

Stage 2 使用 [VEGA](https://github.com/Lotfollahi-lab/VEGA)（VAE Enhanced by
Gene Annotations）对 Stage 1 已注释的细胞矩阵做通路层面的深度建模与下游分析。
该阶段由原本散落的 `vega前置.ipynb` / `VEGA.py` / `vega下游.ipynb` 整理为三个
可独立运行的脚本（原始 notebook 存档在 `code/step2_vega/notebooks/` 仅供参考）。

## 流程总览

```
原始表达矩阵 (genes × cells, Task1_Merged_<CELL>.csv)
        ↓ code/step2_vega/preprocess_vega_input.py
   ① 去除 mistake 细胞（Task1_TestData_Mistake_<CELL>.txt 中的 barcode）
   ② 按 Stage 1 预测标签重命名列为 <CELL><Label>_<barcode>
   ③ 导出细胞列表 .txt（供下游 train/test 对齐）
        ↓ Task1_Merged_<CELL>_filtered.csv（~0.7 GB，外部获取）
code/step2_vega/train_vega.py
   转置为 cells × genes → AnnData → 过滤(min_genes=10, min_cells=3)
   → normalize_total(1e4) → log1p → 2000 HVG
   → 按列名前缀标注 cell_type（CD4T1-9 / CD8T1-9）与 condition
   → vega.VEGA(gmt_paths=ImmueSet3_HS.gmt, add_nodes=1, positive_decoder=True)
   → model.train_vega(n_epochs=50) → model.save(...)
        ↓ model/step2_vega/<CELL>/（vega_params.pt / vega_attr.pkl /
          vega_history.pkl / anndata.h5ad）
code/step2_vega/downstream_vega.py
   VEGA.load → to_latent() 通路潜在得分 → 去除 unknown 细胞
   → neighbors + UMAP（按 cell_type / condition 着色，输出 PNG）
   → 用 Stage 1 的 train/test 细胞列表在潜在得分上训练 MLP 评估
   （accuracy / weighted-F1）
        ↓ results/step2_vega/<CELL>/（umap_*.png、adata_latent.h5ad、
          mlp_predictions.csv）
```

## 关键说明

- **train/test 对齐**：下游 MLP 评估使用与 Stage 1 相同的训练/测试划分
  （`Task1_DeTestDataMistake_<CELL>_filtered.txt` 与 `Task1_TestData_Mistake_<CELL>.txt`），
  保证两阶段结果可比。
- **cell_type 前缀规则**：列名形如 `CD4T4_AAACCTGTCAAGAAGT.131`，前缀
  `CD4T<k>` 即 Stage 1 预测的亚型编号；无法识别的列归为 `unknown`，在下游分析
  中被剔除。
- **GMT 通路集**：`data/step2_vega/ImmueSet3_HS.gmt` 为免疫相关通路集合，作为
  VEGA 编码器的先验结构。

## 运行示例

```bash
# 预处理（从原始矩阵生成 filtered CSV）
python code/step2_vega/preprocess_vega_input.py \
    --matrix Task1_Merged_CD4T.csv \
    --barcodes data/step2_vega/Task1_TestData_Mistake_CD4T.txt \
    --label-map data/step1_rf/CD4T/EnrichmatrixTest_Label_pre_Result.csv \
    --cell CD4T --out Task1_Merged_CD4T_filtered.csv

# 训练
python code/step2_vega/train_vega.py \
    --csv Task1_Merged_CD4T_filtered.csv \
    --gmt data/step2_vega/ImmueSet3_HS.gmt \
    --outdir model/step2_vega/CD4T --epochs 50

# 下游分析
python code/step2_vega/downstream_vega.py \
    --model-dir model/step2_vega/CD4T \
    --train-list data/step2_vega/Task1_DeTestDataMistake_CD4T_filtered.txt \
    --test-list  data/step2_vega/Task1_TestData_Mistake_CD4T.txt \
    --out results/step2_vega/CD4T
```

CD8T 同理，将 `CD4T` 替换为 `CD8T` 即可。
