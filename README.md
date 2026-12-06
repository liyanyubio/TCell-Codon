# TCell-Codon

> TCell-Codon：一个身份识别—状态解码的双阶段分层解码框架
> （Stage 1：随机森林富集特征分类器；Stage 2：先验基因集约束的可解释自编码器，经参考背景统计校准输出逐细胞程序活性分数）

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

---



## 1. 研究概述

本研究提出一个两阶段 T 细胞亚型注释框架：

| 阶段                       | 方法                                                                                    | 任务                                                 |
| ------------------------ | ------------------------------------------------------------------------------------- | -------------------------------------------------- |
| **Stage 1 (Step1_RF)**   | 基于 AUCell / GSVA / UCell 富集打分的随机森林集成（caret, 10 折 CV + RFE 特征选择）                       | 将 T 细胞分类为 CD4T 5 个亚型 / CD8T 4 个亚型，低置信细胞判为 "Unknow" |
| **Stage 2 (Step2_VEGA)** | [VEGA](https://github.com/Lotfollahi-lab/VEGA)（基因集约束的变分自编码器，先验功能状态集 ImmueSet3_HS.gmt） | 学习状态程序层面的潜在表示，经统计校准支撑下游可视化与 MLP 评估                 |

详细流程见 [docs/PIPELINE_STEP1.md](docs/PIPELINE_STEP1.md) 与
[docs/PIPELINE_STEP2.md](docs/PIPELINE_STEP2.md)。

## 2. 目录结构

```
# TCell-Codon
> TCell-Codon：一个身份识别—状态解码的双阶段分层解码框架
> （Stage 1：随机森林富集特征分类器；Stage 2：先验基因集约束的可解释自编码器，经参考背景统计校准输出逐细胞程序活性分数）
/
├── README.md                  # 本文件
├── LICENSE                    # MIT（公开前请确认许可证类型）
├── .gitignore                 # 屏蔽大权重 / 缓存 / 日志 / 本地配置
├── requirements.txt           # Python 依赖（Stage 2）
├── environment.yml            # conda 环境（可选）
├── install_r_packages.R       # R 依赖安装脚本（Stage 1）
├── code/
│   ├── step1_rf/
│   │   ├── run_pipeline.R     # Stage 1 一键主控脚本（--cell/--steps 参数化）
│   │   ├── functions/         # 各阶段 R 函数
│   │   └── Step1_RF分步调用R脚本的流程_CD4T.R / _CD8T.R   # 原始流程存档（参考）
│   └── step2_vega/
│       ├── preprocess_vega_input.py   # 去 mistake 细胞 + 标签重命名 + 导出细胞列表
│       ├── train_vega.py              # AnnData 预处理 + VEGA 训练
│       ├── downstream_vega.py         # 潜在表示 + UMAP + MLP 评估
│       ├── calibrate_states.R         # 统计校准（z-score/双侧P/BH-FDR）
│       └── notebooks/                 # 原始 notebook / VEGA.py 存档（参考）
├── data/                      # 小型配套数据（详见 data/README.md）
│   ├── feature_matrix/        # marker/阴性基因集、65 维 T 细胞特征矩阵
│   ├── genesets/              # 候选基因集、cellmarker、bulk/diff/walk/network 集合
│   ├── step1_rf/{CD4T,CD8T}/  # 训练/测试划分、富集结果元信息、预测结果
│   └── step2_vega/            # ImmueSet3_HS.gmt、细胞列表 txt
├── model/                     # 训练好的模型（详见 model/README.md）
│   ├── step1_rf/              # RF 工作区（*.RData，外部托管，.gitignore 屏蔽）
│   └── step2_vega/{CD4T,CD8T}/# VEGA 权重（vega_params.pt 等）
├── docs/                      # 流程详解、数据获取、已知问题
└── figures/                   # 论文图表
```

## 3. 环境依赖

### Stage 1（R ≥ 4.x）

```bash
Rscript install_r_packages.R
```

CRAN：caret, e1071, randomForest, ROCR, PRROC, naivebayes, pls, pROC, precrec, edgeR
Bioconductor：AUCell, GSEABase, GSVA, UCell, singscore（可选 ggtree）

### Stage 2（Python ≥ 3.9）

```bash
pip install -r requirements.txt
pip install git+https://github.com/Lotfollahi-lab/VEGA.git   # VEGA 不在 PyPI
# 或 conda env create -f environment.yml
```

## 4. 训练 / 推理命令

### Stage 1

```bash
# CD4T 全流程（需要大文件齐全，见 docs/DATA_ACCESS.md）
Rscript code/step1_rf/run_pipeline.R --cell CD4T --steps all

# CD8T 只复跑富集打分 + 训练预测（用随仓库分发的预计算基因集合）
Rscript code/step1_rf/run_pipeline.R --cell CD8T --steps 4,5
```

### Stage 2

```bash
# 预处理（原始矩阵 → filtered CSV）
python code/step2_vega/preprocess_vega_input.py \
    --matrix Task1_Merged_CD4T.csv \
    --barcodes data/step2_vega/Task1_TestData_Mistake_CD4T.txt \
    --label-map data/step1_rf/CD4T/EnrichmatrixTest_Label_pre_Result.csv \
    --cell CD4T --out Task1_Merged_CD4T_filtered.csv

# 训练 VEGA
python code/step2_vega/train_vega.py \
    --csv Task1_Merged_CD4T_filtered.csv \
    --gmt data/step2_vega/ImmueSet3_HS.gmt \
    --outdir model/step2_vega/CD4T --epochs 50

# 下游分析（推理 + 评估）
python code/step2_vega/downstream_vega.py \
    --model-dir model/step2_vega/CD4T \
    --train-list data/step2_vega/Task1_DeTestDataMistake_CD4T_filtered.txt \
    --test-list  data/step2_vega/Task1_TestData_Mistake_CD4T.txt \
    --out results/step2_vega/CD4T

# 统计校准（活性矩阵 → 逐细胞 z-score / 双侧P值 / BH-FDR）
Rscript code/step2_vega/calibrate_states.R \
    --activity    results/step2_vega/CD4T/gmv_activities_matrix.csv \
    --background  data/step1_rf/CD4T/Caret_Train_BatchAll.csv \
    --out_dir     results/step2_vega/CD4T/calibration \
    --fdr         0.05
```

校准输出：`Zscore_Query.csv`（逐细胞×模块的最大绝对z-score）、
`Zscorewhich_Query.csv`（产生最大偏差的背景亚群）、
`adjP_Query.csv`（原始P值与BH校正P值，FDR < 0.05 判定显著）。

CD8T 将上述 `CD4T` 替换为 `CD8T` 即可。

## 5. 模型权重下载指引

| 模型                                          | 文件                                                                         | 分发方式            |
| ------------------------------------------- | -------------------------------------------------------------------------- | --------------- |
| Stage 2 VEGA（CD4T / CD8T）                   | `model/step2_vega/<CELL>/vega_params.pt` 等（~16 MB）                         | **随仓库分发**       |
| Stage 2 VEGA AnnData                        | `anndata.h5ad`（194 / 161 MB）                                               | zenodo.24784550 |
| Stage 1 RF（CD4T / CD8T × AUCell/GSVA/UCell） | `BatchAll_Enrichmatrix_result2_<CELL>_Set{13,14,15}.RData`（104–197 MB × 6） | zenodo.24784550 |

下载后放置路径：Stage 1 → `model/step1_rf/`；Stage 2 → `model/step2_vega/<CELL>/`。
推理示例见 [docs/PIPELINE_STEP2.md](docs/PIPELINE_STEP2.md)。

## 6. 复现步骤

1. 克隆仓库并安装依赖（§4）。
2. 按 [docs/DATA_ACCESS.md](docs/DATA_ACCESS.md) 获取原始数据与大文件，放入对应目录。
3. Stage 1：`Rscript code/step1_rf/run_pipeline.R --cell CD4T --steps all`
   （CD8T 同理）；结果写入 `results/step1_rf/` 与 `model/step1_rf/`。
4. Stage 2：依次运行 `preprocess_vega_input.py` → `train_vega.py` →
   `downstream_vega.py`（命令见 §6）。

## 7. 引用格式

> 论文录用后替换。

```bibtex
@article{<citekey>2026,
  title   = {[Paper title — TODO]},
  author  = {[Author list — TODO]},
  journal = {[Journal — TODO]},
  year    = {2026},
  note    = {Manuscript submitted for publication}
}
```




