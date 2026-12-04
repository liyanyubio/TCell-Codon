# KNOWN_ISSUES — 原始资料中的已知问题与缺口

以下为整理过程中发现的问题，**未做静默修改**，请作者确认后再决定如何处理：

## 缺失文件

1. **`T_bulk_function.R` 缺失**：两份原始流程脚本（CD4T/CD8T）的 Stage 2 都
   `source("../T_bulk_function.R")`，但存档目录中只有 `G_bulk_function.R`。
   `run_pipeline.R` 对该阶段做了跳过保护（warning）。请补充该文件后删除保护逻辑。
2. **CD4T 的 `Enrichmatrix_result_batchAll.csv` 缺失**：CD8T 有该文件（17 MB，已
   收录 `data/step1_rf/CD8T/`），CD4T 目录下没有。需通过 Stage 4 重新生成。
3. **Stage 3c/3d 的外部输入缺失**：`DEscore_*_realscore.txt` /
   `DEscore_*_Permutationscore.txt` / `Network_*_scorepvalue.txt` 由 Linux shell
   网络分析步骤生成，存档未包含；`Pearson05_Pair.csv`（CD4T）与
   `CD8_Pearson05_Pair.csv`（CD8T）同样缺失。`run_pipeline.R` 对 3c/3d 做了跳过
   保护。相关 walk/network 的最终 csv 集合已随仓库分发，不影响复现 Stage 4/5。
4. **CD8T 的 bulk_set_input 不完整**：CD4Tcell 目录有 ATAC/DHS/H3K4me3/POLR2A 等
   9 个特征计数表，CD8Tcell 目录只有 ChromHMM/SNP/SE/TF 相关文件；
   `BulkSet_functionCD8` 需要的 `ATAC_num` 等文件缺失。

## 原始脚本中的问题（已在整理时修正或标注）

5. **CD4T 流程的 Subset 列表疑似笔误**：`Step1_RF分步调用R脚本的流程_CD4T.R` 中
   `Subset <- c("Subset1_NaiveCD4T","Subset2_EffectorCD4T","Subset3_Effector_memoryCD4T",
   "Subset4_Central_memoryCD4T")` 与 CD4T 实际的 5 个亚型（Naive / Treg /
   Central_memory / Effector / Effector_memory，即 Subset1/2/7/8/9）不一致，看起来
   是从 CD8T 脚本复制未改。`run_pipeline.R` 已改用实际的 Subset1/2/7/8/9 列表，
   请确认。
6. **Stage 5 最终输出越界**：原始脚本最后 `cbind(testData[,c(1,L)], preV)` 中
   `testData` 已被 apply 重定义为纯特征矩阵（无第 L 列），会越界报错；
   `run_pipeline.R` 已改为输出 `Barcode + Label + Predicted`，请确认输出格式可接受。
7. **相对路径与工作目录混乱**：原始流程混用 `setwd("../C1-C3_GeneSets/...")` 与
   相对 source 路径，隐含一个未记录的起始工作目录。整理后所有路径统一为相对
   仓库根目录。

## 其他注意事项

8. **`Step4_Enrich_function.R` 依赖全局变量 `file2`**：该函数未接收表达矩阵参数，
   直接读取调用环境中的 `file2`。`run_pipeline.R` 在 Stage 4 显式用 `<<-` 赋值；
   若单独 source 该函数请先自行定义 `file2`。
9. **`Step4_Enrich_function.R` 加载 ggtree 但未使用**：仅为 `library(ggtree)`，
   不影响运行，可从函数中删除以减少依赖。
10. **randomForest 结果不可完全复现**：原始脚本未设随机种子；`run_pipeline.R`
    统一 `set.seed(42)`，数值可能与原论文结果存在微小波动。
