# PIPELINE_STEP1 — Stage 1 (Step1_RF) 流程详解

Stage 1 基于随机森林（caret/rf）对 CD4T / CD8T 细胞进行亚型分类。
主控脚本：`code/step1_rf/run_pipeline.R`（可由 `--steps` 参数选择只跑部分阶段）。
原始分步调用脚本存档在 `code/step1_rf/Step1_RF分步调用R脚本的流程_CD4T.R` / `_CD8T.R`（仅供参考）。

## 流程总览

```
候选基因识别 (G_bulk / T_bulk 两个 RF 模型，Stage 1-2)
        ↓ Candidateset.csv
候选基因集细化 (Stage 3a-3d：差异基因 / Bulk调控 / 随机游走 / 网络邻居)
        ↓ 6 类基因集合
富集打分 (Stage 4：AUCell + GSVA + UCell → Enrichmatrix_result_batchAll.csv)
        ↓ 富集特征矩阵
caret RF 训练 (Stage 5：10 折 CV + RFE 特征选择，3 种打分方法分别建模)
        ↓ 集成预测 + 置信度过滤 (max/次高 < 1.5 → "Unknow")
EnrichmatrixTest_Label_pre_Result.csv
```

## 各阶段说明

### Stage 1 — G_bulk model
阳性集：T cell marker 基因（`GeneListCellmarker.csv`）；阴性集：不表达基因
（`Tcell_no_exp2.csv`，随机取等量）；特征：非细胞特异的
`G_bulk_feature_matrix.csv`（2.3 GB，外部获取，见 DATA_ACCESS）。
输出：`G_bulk_allunknow_result.csv`、`*_YESset.csv`、`AUROC_AUPRC_value.csv`、`VarImp.csv`。

### Stage 2 — T_bulk model
与 Stage 1 结构相同，但使用 T 细胞特异性的 65 维特征矩阵
（`2022.07.10_65_feature_matrix.csv`，第 1 列 + 第 6–70 列）。
输出：`Foldmean_max_rfpls_unknow_preresult.csv`、`*_YESset.csv`、
`10foldmean_rf_pls_AUROC_AUPRC_value.csv`、`VarImp.csv`。
⚠️ 该阶段依赖 `functions/T_bulk_function.R`，原始资料中缺失（见 KNOWN_ISSUES.md）。

### Stage 3 — 候选基因集细化（各集合控制在 ~50 个基因）

- **3a 亚型差异基因**：edgeR（`Diff_function_part1.R`）逐亚型做 "one-vs-other"
  差异分析（FDR<0.05 / <0.01）；`Diff_function_part2.R` 取各亚型 unique 基因，
  超过 50 个时按 p 值取 top50。
- **3b Bulk 调控集合**：先在 Linux 上用 shell 统计每个候选基因的调控元件计数
  （生成 `bulk_set_input/{CD4Tcell,CD8Tcell}/` 下的 `*_num.csv`，该 shell 步骤的
  原始说明为"参考 Bulk_CD4T_Set 生成代码"，存档脚本未包含 shell 部分），再用
  `BulkSet_function.R`（CD4T）/ `BulkSet_functionCD8.R`（CD8T）按阈值或 top50 抽
  取集合。
- **3c 随机游走拓展集合**：输入 `DEscore_<Subset>_realscore.txt` 与
  `DEscore_<Subset>_Permutationscore.txt`（由外部随机游走/置换检验步骤生成，
  当前存档未包含），`Walk_function005.R` 按置换 p<0.05 过滤并截取 top50。
- **3d 网络邻居打分集合**：输入 `Network_<Subset>_scorepvalue.txt`（同上，外部
  生成），`Network_function005.R` 按 p<0.05 过滤并截取 top50。

### Stage 4 — 富集打分与矩阵合并
`Step4_Enrich_function.R` 对每个基因集合在 count 矩阵上计算 **AUCell / GSVA /
UCell** 三种打分（输出到 `results/step1_rf/<CELL>/enrichment/`），随后按
`Enrichresult_info1.csv` 的顺序把每个得分列合并为
`Enrichmatrix_result_batchAll.csv`（首列 Barcode、末列 Label，中间为 abs 得分）。

### Stage 5 — caret RF 训练与集成预测
1. 按 `Caret_Train/Test_BatchAll.csv` 划分训练/测试细胞；
2. 对 AUCell（Set13）、GSVA（Set14）、UCell（Set15）三套特征分别做
   10 折 CV：每折内 RFE 特征选择（sizes = 10..81）+ `train(method="rf",
   repeatedcv 10×3)`；
3. 每套方法对 10 折预测概率取平均 → 三种方法再取逐类最大值；
4. 置信过滤：最大概率 / 次大概率 < 1.5 的细胞判为 `"Unknow"`；
5. 输出 `EnrichmatrixTest_Label_pre_Result.csv`，并用 `Accuracy.R` 计算
   Accuracy / MicroF1 / WeightedF1 等指标。

训练产物（R 工作区）保存为 `model/step1_rf/BatchAll_Enrichmatrix_result2_<CELL>_Set{13,14,15}.RData`。

## 运行示例

```bash
# 全流程（需要大文件齐全，见 DATA_ACCESS）
Rscript code/step1_rf/run_pipeline.R --cell CD4T --steps all
# 只复跑富集 + 训练（用随仓库分发的预计算基因集合）
Rscript code/step1_rf/run_pipeline.R --cell CD8T --steps 4,5
```
