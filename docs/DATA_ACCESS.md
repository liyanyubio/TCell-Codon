# DATA_ACCESS — 原始数据获取与预处理

> 原则：原始单细胞数据及任何可能涉及隐私的数据**不随本仓库分发**；
> 这里给出公开获取渠道与预处理代码，使结果可复现。

## 1. 单细胞表达数据（Stage 1 / Stage 2 的共同输入）

两阶段使用的 scRNA-seq / scATAC-seq 数据整理自 **GEO: GSE129785**（人外周血
T 细胞，CICRA/scATAC-seq 数据集）。网络边文件（`data/genesets/network/`）即来自
该数据集的 cicero 共开放分析结果。

- 下载：<https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE129785>
- 原始 count 矩阵（`CD4T_counts.csv` 1.3 GB / `CD8T_counts.csv` 911 MB）由该
  数据集按 barcode 拆分整理得到，过大不随仓库分发；如需请向作者索取（**TODO:
  通讯作者邮箱**），或自行按以下预处理流程从 GEO 原始数据重建。

预处理要点（与原流程一致）：

```r
file <- read.csv("CD4T_counts.csv", header = TRUE)
file[is.na(file)] <- "0"
mat <- apply(file[, -c(1, 2)], 2, as.numeric)   # 第 1 列基因名，第 2 列为辅助列
row.names(mat) <- file[, 1]
```

## 2. Stage 1 特征矩阵

- `data/feature_matrix/2022.07.10_65_feature_matrix.csv`（15 MB，已随仓库分发）：
  T 细胞特异性的 65 维特征矩阵。
- `G_bulk_feature_matrix.csv`（2.3 GB，未分发）：非细胞特异的全基因组特征矩阵，
  由 ENCODE / Roadmap 等公共表观遗传数据汇总构建（见论文 Methods）。获取：向
  作者索取或按论文补充方法重建。

## 3. Stage 2 VEGA 输入矩阵

`Task1_Merged_{CD4T,CD8T}_filtered.csv`（约 0.7 GB，未分发）由原始 count 矩阵经
`code/step2_vega/preprocess_vega_input.py` 生成（去除 mistake 细胞、按 Stage 1
预测标签重命名列）。作者保留本地副本，可按 DATA_ACCESS 索取。

## 4. 通路基因集

`data/step2_vega/ImmueSet3_HS.gmt` 已随仓库分发（免疫相关通路集合，GMT 格式）。

## 5. 隐私说明

本研究全部基于公开 GEO 数据，不含可识别个体的人类受试者隐私数据；barcode 仅
为测序随机序列。如后续加入其他队列数据，请遵循同样的"原始数据不外发、提供
获取方式 + 预处理代码"原则。
