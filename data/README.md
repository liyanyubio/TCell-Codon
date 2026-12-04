# data/ — 数据目录说明

本目录存放可直接随仓库分发的小型配套数据（基因集合、特征矩阵、训练/测试细胞列表等）。
**大体积原始数据与中间矩阵不随 GitHub 仓库分发**（见下方"未随仓库分发的大文件"清单）。

## 目录内容

| 子目录 | 内容 | 说明 |
|---|---|---|
| `feature_matrix/` | `GeneListCellmarker.csv`、`Tcell_no_exp2.csv`、`Gene_name.csv`、`2022.07.10_65_feature_matrix.csv` | Stage 1 阳性/阴性基因集与 T 细胞特异性特征矩阵（65 特征） |
| `genesets/` | `Candidateset.csv` | 两阶段候选基因并集（Stage 3 的输入） |
| `genesets/cellmarker/` | CD4T/CD8T 及各亚型 marker 基因表、CellMarker 原始列表 | Stage 4 富集基因集合之一 |
| `genesets/bulk_set_input/{CD4Tcell,CD8Tcell}/` | ATAC/DHS/ChromHMM/SE/TE/TF/SNP/H3K4me3/POLR2A 等调控元件计数表 | Stage 3b 输入（由 Linux shell 预计算，见 docs/PIPELINE_STEP1.md §3b） |
| `genesets/bulk_set/` | Bulk 调控特征 top 集合（Set1–Set9） | Stage 3b 产物（已预计算，随仓库分发） |
| `genesets/diff_sets/{CD4T,CD8T}/` | 各亚型差异基因集合 | Stage 3a 产物（已预计算） |
| `genesets/walk_sets/{CD4T,CD8T}/` | 随机游走拓展集合 | Stage 3c 产物（已预计算） |
| `genesets/network_sets/{CD4T,CD8T}/` | 网络邻居打分集合 | Stage 3d 产物（已预计算） |
| `genesets/network/{CD4T,CD8T}/` | GSE129785 cicero TF-peak / gene-peak 网络边文件 | Stage 3c/3d 的外部网络分析输入 |
| `step1_rf/{CD4T,CD8T}/` | `Caret_Train/Test_BatchAll.csv`、`Enrichresult_mate.csv`、`Enrichresult_info1.csv`、`*_counts_meta.csv`、预测结果 | Stage 1 训练/测试划分、富集结果元信息、最终标签预测 |
| `step2_vega/` | `ImmueSet3_HS.gmt`、`Task1_*_filtered.txt`（细胞列表） | Stage 2 的通路基因集（GMT）与训练/测试细胞列表 |

## 未随仓库分发的大文件（.gitignore 已屏蔽）

以下文件保存在作者本地 `L:\论文投稿阶段\上传\代码` 原始目录中，因超过 GitHub
单文件 100 MB 限制或属于原始隐私数据，**不直接上传**；获取方式见
[docs/DATA_ACCESS.md](../docs/DATA_ACCESS.md)。

| 文件（相对原始目录） | 大小 | 说明 |
|---|---|---|
| `T_bulk_feature/G_bulk_feature_matrix.csv` | 2.3 GB | Stage 1 G_bulk 非细胞特异特征矩阵 |
| `T_bulk_feature/G_bulk_feature_gene_result4.RData` | 342 MB | G_bulk 模型中间结果 |
| `C1-C3_GeneSets/CD4T/CD4T_counts.csv` | 1.3 GB | CD4T 原始 count 矩阵（源自 GEO GSE129785） |
| `C1-C3_GeneSets/CD8T/CD8T_counts.csv` | 911 MB | CD8T 原始 count 矩阵（同上） |
| `Step2_VEGA/Task1_Merged_CD4T_filtered.csv` | 689 MB | Stage 2 预处理后的 CD4T 表达矩阵 |
| `Step2_VEGA/Task1_Merged_CD8T_filtered.csv` | 744 MB | Stage 2 预处理后的 CD8T 表达矩阵 |
| `Step2_VEGA/Task1_DeTestDataMistake_CD4T_filtered.csv` | 651 MB | 训练集（去除 mistake 细胞后） |
| `Step2_VEGA/Task1_DeTestDataMistake_CD8T_filtered.csv` | 700 MB | 训练集（去除 mistake 细胞后） |
| `Step2_VEGA/Task1_TestData_Mistake_CD4T.csv` / `_CD8T.csv` | 38 MB / 46 MB | 测试集矩阵 |
| `Step2_VEGA/Task1_Merged_*_vega_model/anndata.h5ad` | 194 MB / 161 MB | VEGA 训练时保存的 AnnData |
| `Step1_RF/*/BatchAll_Enrichmatrix_result2_*_Set13/14/15.RData` | 104–197 MB × 6 | Stage 1 训练好的 RF 模型工作区（见 model/README.md） |

如需复现 `Enrichmatrix_result_batchAll.csv`（CD4T），请按
[docs/DATA_ACCESS.md](../docs/DATA_ACCESS.md) 下载原始数据后运行 Stage 4。
