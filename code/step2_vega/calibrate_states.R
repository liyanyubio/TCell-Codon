#!/usr/bin/env Rscript
# =====================================================================
# TCell-Codon Stage 2 · 统计校准（参考背景 z-score / P 值 / BH-FDR）
# =====================================================================
# 功能：将 VEGA 输出的"细胞×功能模块"活性矩阵，校准为逐细胞、逐模块的
#       统计显著性。以参考背景细胞集中各谱系亚群的模块活性分布为基线，
#       计算查询细胞相对各背景亚群的最大绝对标准化偏差（z-score），
#       基于标准正态分布计算双侧 P 值，并对全部"细胞×模块"检验执行
#       Benjamini-Hochberg（BH）校正。
#
# 设计要点：基线按谱系亚群分别设定——同一程序在不同谱系中拥有各自的
#       统计背景，状态偏移由此与谱系身份严格分离（"身份坐标内解码状态"）。
#
# 输入：
#   --activity  VEGA 活性矩阵 CSV（首列为细胞名，格式：伪亚群_条形码；
#               其余列为功能模块）
#   --background 参考背景细胞清单 CSV（首列为条形码）
# 输出：
#   Zscore_Query.csv       逐细胞×模块的最大绝对 z-score
#   Zscorewhich_Query.csv  产生最大偏差的背景亚群编号
#   adjP_Query.csv         长表格式的原始 P 值与 BH 校正 P 值
#
# 用法：
#   Rscript calibrate_states.R \
#     --activity    ./results/stage2/activity/gmv_activities_matrix.csv \
#     --background  ./data/reference/background_cells.csv \
#     --out_dir     ./results/stage2/calibration \
#     --fdr         0.05
# =====================================================================

suppressPackageStartupMessages(library(reshape2))

## ---------------- 参数解析（命令行优先，缺省回退到 config） ----------------
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(key, default) {
  hit <- grep(paste0("^--", key, "="), args, value = TRUE)
  if (length(hit)) sub(paste0("^--", key, "="), "", hit[1]) else default
}
config <- list(
  activity   = get_arg("activity",   "./results/stage2/activity/gmv_activities_matrix.csv"),
  background = get_arg("background", "./data/reference/background_cells.csv"),
  out_dir    = get_arg("out_dir",    "./results/stage2/calibration"),
  fdr        = as.numeric(get_arg("fdr", "0.05"))
)
dir.create(config$out_dir, showWarnings = FALSE, recursive = TRUE)

## ---------------- 1. 读取活性矩阵并解析细胞名 ----------------
act <- read.csv(config$activity, header = TRUE)
meta <- matrix(unlist(strsplit(act[, 1], split = "_")), ncol = 2, byrow = TRUE)
colnames(meta) <- c("Pseduo_CellType", "Barcode")
act[, 1] <- meta[, 2]                      # 以条形码作为细胞索引

## ---------------- 2. 参考背景基线：按谱系亚群分组统计 ----------------
background <- read.csv(config$background, header = TRUE)
bg_act   <- act[which(act[, 1] %in% background[, 1]), ]
bg_meta  <- meta[which(meta[, 2] %in% bg_act[, 1]), ]

## 逐模块、按背景亚群（Pseduo_CellType）计算均值与标准差
BGmean <- do.call(rbind, lapply(2:ncol(bg_act), function(x)
  tapply(bg_act[, x], bg_meta[, 1], mean)))
BGsd <- do.call(rbind, lapply(2:ncol(bg_act), function(x)
  tapply(bg_act[, x], bg_meta[, 1], sd)))
colnames(BGmean) <- colnames(BGsd) <- unique(bg_meta[, 1])
row.names(BGmean) <- row.names(BGsd) <- colnames(bg_act)[2:ncol(bg_act)]

## ---------------- 3. 查询细胞：最大绝对 z-score ----------------
query_meta <- meta[!meta[, 2] %in% bg_act[, 1], ]
query_act  <- act[which(act[, 1] %in% query_meta[, 2]), ]
query_val  <- query_act[, -1]
row.names(query_val) <- query_act[, 1]

z_score       <- matrix(0, nrow = nrow(query_val), ncol = ncol(query_val))
z_score_which <- matrix(0, nrow = nrow(query_val), ncol = ncol(query_val))
p_value       <- matrix(0, nrow = nrow(query_val), ncol = ncol(query_val))

for (j in seq_len(ncol(query_val))) {          # 遍历功能模块
  for (i in seq_len(nrow(query_val))) {        # 遍历细胞
    z_all <- abs((query_val[i, j] - BGmean[j, ]) / BGsd[j, ])
    z_score[i, j]       <- max(z_all)          # 最大绝对偏差
    z_score_which[i, j] <- which.max(z_all)    # 产生最大偏差的背景亚群
    p_value[i, j]       <- 2 * (1 - pnorm(z_score[i, j]))   # 双侧 P 值
  }
}
row.names(z_score) <- row.names(z_score_which) <- row.names(p_value) <- row.names(query_val)
colnames(z_score) <- colnames(z_score_which) <- colnames(p_value) <- colnames(query_val)

## ---------------- 4. Benjamini-Hochberg 校正（全部 细胞×模块 检验） ----------------
p_df <- cbind(Barcode = query_act[, 1], as.data.frame(p_value, check.names = FALSE))
p_long <- melt(p_df, id.vars = "Barcode",
               measure.vars = colnames(query_val), variable.name = "Module")
adjusted <- cbind(p_long, Pvalue_BH = p.adjust(p_long$value, method = "BH"))
colnames(adjusted)[3] <- "Pvalue"

## ---------------- 5. 输出 ----------------
write.csv(z_score,       file.path(config$out_dir, "Zscore_Query.csv"),       row.names = TRUE)
write.csv(z_score_which, file.path(config$out_dir, "Zscorewhich_Query.csv"),  row.names = TRUE)
write.csv(adjusted,      file.path(config$out_dir, "adjP_Query.csv"),         row.names = FALSE)

message(sprintf("校准完成：%d 个查询细胞 × %d 个功能模块；显著阈值 FDR < %g",
                nrow(query_val), ncol(query_val), config$fdr))
message(sprintf("显著条目（FDR < %g）: %d / %d",
                config$fdr, sum(adjusted$Pvalue_BH < config$fdr), nrow(adjusted)))
