# ============================================================================
# run_pipeline.R
# ----------------------------------------------------------------------------
# Stage 1 (Step1_RF) master script: T-cell subtype candidate-gene-set
# construction, enrichment-feature matrix generation, and Random-Forest
# classification for CD4T / CD8T cells.
#
# This script consolidates the original step-by-step workflow
# ("Step1_RF分步调用R脚本的流程_CD4T.R" / "_CD8T.R") into a single
# configurable pipeline. All paths are relative to the repository root.
#
# Usage (from the repository root):
#   Rscript code/step1_rf/run_pipeline.R --cell CD4T --steps all
#   Rscript code/step1_rf/run_pipeline.R --cell CD8T --steps 4,5
#
# Stages:
#   1  G_bulk model   - RF classifier on non-cell-type-specific bulk features
#   2  T_bulk model   - RF classifier on T-cell-specific features
#                       (requires functions/T_bulk_function.R, see docs/KNOWN_ISSUES.md)
#   3  Candidate gene sets refinement
#        3a diff_sets    - subtype differential genes (edgeR, unique & top50)
#        3b bulk_sets    - genes with most regulatory elements / top-ranked
#        3c walk_sets    - random-walk extension sets
#        3d network_sets - network neighbour scoring sets
#   4  Enrichment scoring (AUCell / GSVA / UCell) and matrix merge
#   5  Caret RF training (10-fold CV, RFE feature selection) + prediction
#
# NOTE: Stage 3c/3d read permutation-score files produced by an external
#       (Linux shell) network-analysis step. If those files are absent the
#       stage is skipped with a warning. See docs/PIPELINE_STEP1.md.
# ============================================================================

# ---------------------------------------------------------------------------
# 0. Argument parsing & configuration
# ---------------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(key, default) {
  hit <- grep(paste0("^--", key, "="), args, value = TRUE)
  if (length(hit) == 0) return(default)
  sub(paste0("^--", key, "="), "", hit[1])
}

CELL_TYPE  <- get_arg("cell", "CD4T")            # CD4T or CD8T
STEPS_RAW  <- get_arg("steps", "all")            # e.g. "1,2,3a,3b,4,5"
REPO_ROOT  <- get_arg("root", normalizePath(getwd()))
set.seed(42)                                     # reproducibility

steps <- if (STEPS_RAW == "all") c("1","2","3a","3b","3c","3d","4","5") else strsplit(STEPS_RAW, ",")[[1]]
cat("== Step1_RF pipeline ==" , "\n  cell type:", CELL_TYPE, "\n  steps:", paste(steps, collapse=","), "\n\n")

CFG <- list(
  repo_root   = REPO_ROOT,
  fn_dir      = file.path(REPO_ROOT, "code", "step1_rf", "functions"),
  feature_dir = file.path(REPO_ROOT, "data", "feature_matrix"),
  geneset_dir = file.path(REPO_ROOT, "data", "genesets"),
  cell_dir    = file.path(REPO_ROOT, "data", "genesets"),               # per-cell outputs live under genesets
  rf_data_dir = file.path(REPO_ROOT, "data", "step1_rf", CELL_TYPE),
  model_dir   = file.path(REPO_ROOT, "model", "step1_rf"),
  out_dir     = file.path(REPO_ROOT, "results", "step1_rf", CELL_TYPE), # intermediate / final outputs
  n_folds     = 10,
  rfe_sizes   = c(10, 20, 30, 40, 50, 60, 70, 81),
  cv_number   = 10, cv_repeats = 3,
  conf_ratio  = 1.5                        # confidence threshold: max prob / second prob
)

# Cell-type-specific settings -------------------------------------------------
if (CELL_TYPE == "CD4T") {
  CFG$counts_file <- file.path(CFG$geneset_dir, "raw_counts", "CD4T_counts.csv")   # see data/README.md
  CFG$meta_file   <- file.path(CFG$rf_data_dir, "CD4T_counts_meta.csv")
  CFG$subsets     <- c("Subset1_NaiveCD4T", "Subset2_TregCD4T",
                       "Subset7_Central_memoryCD4T", "Subset8_EffectorCD4T",
                       "Subset9_Effector_memoryCD4T")
  CFG$n_classes   <- 5
  CFG$bulk_input  <- file.path(CFG$geneset_dir, "bulk_set_input", "CD4Tcell")
  CFG$marker_main <- "CD4T_markergene.csv"
  CFG$marker_sets <- c("CD4T_markergene.csv",
                       "CD4T_markergene_Subset1_NaiveCD4T.csv",
                       "CD4T_markergene_Subset2_TregCD4T.csv",
                       "CD4T_markergene_Subset3_Memory.csv",
                       "CD4T_markergene_Subset4_Th1.csv",
                       "GeneListGOAnnotation2_CD4Tcell_assoctated_Set1.csv")
} else if (CELL_TYPE == "CD8T") {
  CFG$counts_file <- file.path(CFG$geneset_dir, "raw_counts", "CD8T_counts.csv")
  CFG$meta_file   <- file.path(CFG$rf_data_dir, "CD8T_counts_meta.csv")
  CFG$subsets     <- c("Subset1_NaiveCD8T", "Subset2_EffectorCD8T",
                       "Subset3_Effector_memoryCD8T", "Subset4_Central_memoryCD8T")
  CFG$n_classes   <- 4
  CFG$bulk_input  <- file.path(CFG$geneset_dir, "bulk_set_input", "CD8Tcell")
  CFG$marker_main <- "CD8T_markergene.csv"
  CFG$marker_sets <- c("CD8T_markergene.csv",
                       "CD8T_markergene_Subset1_NaiveCD8T.csv",
                       "CD8T_markergene_Subset2_EffectorCD8T.csv",
                       "CD8T_markergene_Subset3_Effector_memoryCD8T.csv",
                       "CD8T_markergene_Subset4_Central_memoryCD8T.csv",
                       "GeneListGOAnnotation2_CD8Tcell_assoctated_Set1.csv")
} else {
  stop("--cell must be CD4T or CD8T")
}

dir.create(CFG$out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(CFG$model_dir, recursive = TRUE, showWarnings = FALSE)

src <- function(f) source(file.path(CFG$fn_dir, f))

# ---------------------------------------------------------------------------
# Stage 1: G_bulk model (non-cell-type-specific features)
# ---------------------------------------------------------------------------
if ("1" %in% steps) {
  cat("---- Stage 1: G_bulk model ----\n")
  src("G_bulk_function.R")
  gene1 <- as.matrix(read.csv(file.path(CFG$feature_dir, "GeneListCellmarker.csv"), header = FALSE))
  noexp <- as.matrix(read.csv(file.path(CFG$feature_dir, "Tcell_no_exp2.csv"),      header = FALSE))
  allf  <- as.matrix(read.csv(file.path(CFG$feature_dir, "G_bulk_feature_matrix.csv"), header = TRUE))[, -1]
  G_bulk_function(gene1, noexp, allf, paste0(CFG$out_dir, "/"))
}

# ---------------------------------------------------------------------------
# Stage 2: T_bulk model (T-cell-specific features)
# ---------------------------------------------------------------------------
if ("2" %in% steps) {
  cat("---- Stage 2: T_bulk model ----\n")
  if (!file.exists(file.path(CFG$fn_dir, "T_bulk_function.R"))) {
    warning("functions/T_bulk_function.R is missing in the source archive; ",
            "Stage 2 skipped. See docs/KNOWN_ISSUES.md.")
  } else {
    src("T_bulk_function.R")
    gene  <- as.matrix(read.csv(file.path(CFG$feature_dir, "GeneListCellmarker.csv"), header = FALSE))
    noexp <- as.matrix(read.csv(file.path(CFG$feature_dir, "Tcell_no_exp2.csv"),      header = FALSE))
    allf  <- as.matrix(read.csv(file.path(CFG$feature_dir, "2022.07.10_65_feature_matrix.csv")))[, c(1, 6:70)]
    T_bulk_function(gene, noexp, allf, paste0(CFG$out_dir, "/"))
  }
}

# ---------------------------------------------------------------------------
# Stage 3: candidate gene sets
# ---------------------------------------------------------------------------
candidates_file <- file.path(CFG$geneset_dir, "Candidateset.csv")

if ("3a" %in% steps) {
  cat("---- Stage 3a: subtype differential genes (edgeR) ----\n")
  file <- read.csv(CFG$counts_file, header = TRUE)
  metadata <- read.csv(CFG$meta_file, header = TRUE)[, 2:3]
  file[is.na(file)] <- "0"
  file2 <- apply(file[, -c(1, 2)], 2, as.numeric)
  row.names(file2) <- file[, 1]
  src("Diff_function_part1.R")
  Diff_function_part1(file2, metadata, paste0(CFG$out_dir, "/diff_sets/"))
  Candidateset <- unique(read.csv(candidates_file, header = TRUE)[, 2])
  src("Diff_function_part2.R")
  Diff_function_part2(metadata, paste0(CFG$out_dir, "/diff_sets/"),
                      paste0(CFG$out_dir, "/diff_sets/"), Candidateset)
}

if ("3b" %in% steps) {
  cat("---- Stage 3b: bulk regulatory-element sets ----\n")
  Candidateset <- unique(read.csv(candidates_file, header = TRUE)[, 2])
  if (CELL_TYPE == "CD4T") {
    src("BulkSet_function.R")
    BulkSet_function(CFG$bulk_input, paste0(CFG$out_dir, "/bulk_sets/"), Candidateset)
  } else {
    src("BulkSet_functionCD8.R")
    name1 <- c("ATAC_num", "Common_SNP_num", "DHS_num", "H3K4me1_num", "FAIRE_num", "SE_num", "TE_num")
    name2 <- c("ChromHMM_num", "TF_num")
    BulkSet_functionCD8(name1, name2, CFG$bulk_input,
                        paste0(CFG$out_dir, "/bulk_sets/"), Candidateset)
  }
}

if ("3c" %in% steps) {
  cat("---- Stage 3c: random-walk extension sets ----\n")
  # Prerequisite permutation files DEscore_<Subset>_realscore.txt and
  # DEscore_<Subset>_Permutationscore.txt are generated by an external
  # (Linux shell) random-walk step; see docs/PIPELINE_STEP1.md section 3c.
  walk_dir <- paste0(CFG$out_dir, "/walk_sets/")
  dir.create(walk_dir, recursive = TRUE, showWarnings = FALSE)
  if (length(list.files(walk_dir, pattern = "^DEscore_.*realscore\\.txt$")) == 0) {
    warning("No DEscore_*_realscore.txt permutation files found; Stage 3c skipped.")
  } else {
    Candidateset <- as.matrix(unique(read.csv(candidates_file, header = TRUE)[, 2]))
    src("Walk_function005.R")
    Walk_function005(CFG$subsets, walk_dir, Candidateset)
  }
}

if ("3d" %in% steps) {
  cat("---- Stage 3d: network neighbour scoring sets ----\n")
  net_dir <- paste0(CFG$out_dir, "/network_sets/")
  dir.create(net_dir, recursive = TRUE, showWarnings = FALSE)
  if (length(list.files(net_dir, pattern = "_scorepvalue\\.txt$")) == 0) {
    warning("No Network_*_scorepvalue.txt files found; Stage 3d skipped.")
  } else {
    Candidateset <- as.matrix(unique(read.csv(candidates_file, header = TRUE)[, 2]))
    src("Network_function005.R")
    Network_function005(CFG$subsets, net_dir, Candidateset)
  }
}

# ---------------------------------------------------------------------------
# Stage 4: enrichment scoring (AUCell / GSVA / UCell) + matrix merge
# ---------------------------------------------------------------------------
if ("4" %in% steps) {
  cat("---- Stage 4: enrichment scoring and matrix merge ----\n")
  file <- read.csv(CFG$counts_file, header = TRUE)
  file[is.na(file)] <- "0"
  file1 <- apply(file[, -c(1, 2)], 2, as.numeric)
  row.names(file1) <- file[, 1]
  file2 <<- file1   # global variable expected by Step4_Enrich_function

  enrich_out <- paste0(CFG$out_dir, "/enrichment/")
  dir.create(enrich_out, recursive = TRUE, showWarnings = FALSE)
  src("Step4_Enrich_function.R")

  enrich_inputs <- list(
    list(dir = file.path(CFG$geneset_dir, "cellmarker"), names = CFG$marker_sets),
    list(dir = file.path(CFG$geneset_dir, "diff_sets", CELL_TYPE),
         names = list.files(file.path(CFG$geneset_dir, "diff_sets", CELL_TYPE), pattern = "\\.csv$")),
    list(dir = file.path(CFG$geneset_dir, "network_sets", CELL_TYPE),
         names = list.files(file.path(CFG$geneset_dir, "network_sets", CELL_TYPE), pattern = "\\.csv$")),
    list(dir = file.path(CFG$geneset_dir, "walk_sets", CELL_TYPE),
         names = list.files(file.path(CFG$geneset_dir, "walk_sets", CELL_TYPE), pattern = "\\.csv$")),
    list(dir = file.path(CFG$geneset_dir, "bulk_set"),
         names = list.files(file.path(CFG$geneset_dir, "bulk_set"), pattern = "\\.csv$"))
  )
  for (ei in enrich_inputs) {
    if (length(ei$names) == 0) next
    Step4_Enrich_function(paste0(ei$dir, "/"), ei$names, enrich_out)
  }

  # merge all enrichment scores into one feature matrix ---------------------
  mate <- read.csv(CFG$meta_file, header = TRUE)
  info <- read.csv(file.path(CFG$rf_data_dir, "Enrichresult_info1.csv"), header = FALSE)
  result <- NULL
  for (i in seq_len(nrow(info))) {
    part <- read.csv(paste0(enrich_out, info[i, 3], ".csv"), header = TRUE)[, 2:3]
    colnames(part) <- c("Barcode", "value")
    result <- if (is.null(result)) as.matrix(merge(mate, part, by.x = "Barcode", by.y = "Barcode", all.y = TRUE))
              else as.matrix(merge(result, part, by.x = "Barcode", by.y = "Barcode", all.x = TRUE))
    cat("merged", i, "\n")
  }
  result2 <- cbind(result[, 1], abs(apply(result[, 5:ncol(result)], 2, as.numeric)), result[, 4])
  colnames(result2) <- c("Barcode", paste0(info[, 1], "_", info[, 2]), "Label")
  write.csv(result2, file.path(CFG$rf_data_dir, "Enrichmatrix_result_batchAll.csv"), row.names = FALSE)
}

# ---------------------------------------------------------------------------
# Stage 5: Caret RF training (10-fold CV + RFE) and label prediction
# ---------------------------------------------------------------------------
if ("5" %in% steps) {
  cat("---- Stage 5: Caret RF training & prediction ----\n")
  library(caret); library(e1071); library(randomForest)
  library(ROCR); library(PRROC); library(naivebayes)
  library(pls); library(pROC); library(precrec)

  Trainname2 <- as.matrix(read.csv(file.path(CFG$rf_data_dir, "Caret_Train_BatchAll.csv"), header = FALSE))[, 2]
  Testname   <- as.matrix(read.csv(file.path(CFG$rf_data_dir, "Caret_Test_BatchAll.csv"),  header = FALSE))[, 2]
  Trainname  <- matrix(Trainname2[-which(Trainname2 %in% Testname)], ncol = 1)
  Enrichresult3_mate <- as.matrix(read.csv(file.path(CFG$rf_data_dir, "Enrichresult_mate.csv"), header = FALSE))

  # feature-set indices 13/14/15 correspond to AUCell / GSVA / UCell scores
  Set <- list(
    `13` = Enrichresult3_mate[which(Enrichresult3_mate[, 1] %in% "AUCell"), 4],
    `14` = Enrichresult3_mate[which(Enrichresult3_mate[, 1] %in% "GSVA"),   4],
    `15` = Enrichresult3_mate[which(Enrichresult3_mate[, 1] %in% "UCell"),  4]
  )

  Enrichmatrixall <- as.matrix(read.csv(file.path(CFG$rf_data_dir, "Enrichmatrix_result_batchAll.csv"), header = TRUE))

  # ---- train 10-fold CV models per scoring method -------------------------
  for (z in 13:15) {
    Enrichmatrixchai <- Enrichmatrixall[which(Enrichmatrixall[, 1] %in% Testname),
                                        c(1, which(colnames(Enrichmatrixall) %in% Set[[as.character(z)]]),
                                          length(Enrichmatrixall[1, ]))]
    L  <- ncol(Enrichmatrixchai); L2 <- L - 1
    trainData      <- apply(Enrichmatrixall[which(Enrichmatrixall[, 1] %in% Trainname),
                                            which(colnames(Enrichmatrixall) %in% Set[[as.character(z)]])], 2, as.numeric)
    trainmdrrClass <- Enrichmatrixall[which(Enrichmatrixall[, 1] %in% Trainname), length(Enrichmatrixall[1, ])]
    testData       <- apply(Enrichmatrixchai[, 2:L2], 2, as.numeric)
    testmdrrClass  <- Enrichmatrixchai[, L]
    Train_list <- createFolds(trainmdrrClass, k = CFG$n_folds, list = TRUE, returnTrain = TRUE)
    models <- list(); Pred_Testlist_rfFit1 <- list(); Var <- list()
    for (j in seq_len(CFG$n_folds)) {
      newdata2_Train      <- trainData[Train_list[[j]], ]
      newdata2_Validation <- trainData[-Train_list[[j]], ]
      mdrrClass_Train     <- trainmdrrClass[Train_list[[j]]]
      ctrl <- rfeControl(functions = rfFuncs, method = "cv")
      Profile <- rfe(as.data.frame(newdata2_Train), factor(mdrrClass_Train),
                     metric = "Accuracy", sizes = CFG$rfe_sizes, rfeControl = ctrl)
      print(Profile)
      newdata3_Train <- newdata2_Train[, Profile$optVariables]
      Var[j] <- list(Var = Profile$optVariables)
      fitControl <- trainControl(method = "repeatedcv", number = CFG$cv_number,
                                 repeats = CFG$cv_repeats, returnResamp = "all")
      rfFit1 <- train(as.data.frame(newdata3_Train), factor(mdrrClass_Train),
                      method = "rf", trControl = fitControl, tuneLength = 10, verbose = FALSE)
      models[[j]] <- list(rfFit1 = rfFit1)
      Pred_Test_rfFit1 <- predict(models[[j]]$rfFit1, as.data.frame(testData), type = "prob")
      Pred_Testlist_rfFit1[[j]] <- list(rfFit1 = Pred_Test_rfFit1)
    }
    cat("trained method index", z, "\n")
    save.image(file.path(CFG$model_dir,
                         paste0("BatchAll_Enrichmatrix_result2_", CELL_TYPE, "_Set", z, ".RData")))
  }

  # ---- ensemble over 10 folds, per scoring method --------------------------
  src("Accuracy.R")
  meth3list <- list()
  for (z in 13:15) {
    load(file.path(CFG$model_dir,
                   paste0("BatchAll_Enrichmatrix_result2_", CELL_TYPE, "_Set", z, ".RData")))
    Enrichmatrixall <- as.matrix(read.csv(file.path(CFG$rf_data_dir, "Enrichmatrix_result_batchAll.csv"), header = TRUE))
    L  <- ncol(Enrichmatrixall); L2 <- L - 1
    testData      <- apply(Enrichmatrixall[, 2:L2], 2, as.numeric)
    testmdrrClass <- Enrichmatrixall[, L]
    for (j in seq_len(CFG$n_folds)) {
      Pred_Test_rfFit1 <- predict(models[[j]]$rfFit1, as.data.frame(testData[, Var[[j]]]), type = "prob")
      Pred_Testlist_rfFit1[[j]] <- list(rfFit1 = Pred_Test_rfFit1)
    }
    meanrfFit1 <- c()
    for (i in seq_len(CFG$n_classes)) {
      meanrfFit1 <- cbind(meanrfFit1,
        unlist(lapply(seq_len(nrow(Pred_Testlist_rfFit1[[1]]$rfFit1)), function(x)
          sum(sapply(Pred_Testlist_rfFit1, function(m) m$rfFit1[x, i])) / CFG$n_folds)))
    }
    meth3list[[z]] <- meanrfFit1
  }

  # ---- final call: max probability across the 3 methods, confidence filter -
  result <- c()
  for (j in seq_len(CFG$n_classes)) {
    a <- unlist(lapply(seq_len(nrow(meth3list[[15]])), function(x)
      max(meth3list[[13]][x, j], meth3list[[14]][x, j], meth3list[[15]][x, j])))
    result <- cbind(result, matrix(a, ncol = 1))
  }
  locarfFit1 <- unlist(lapply(seq_len(nrow(result)), function(x)
    if (max(result[x, ]) / max(result[x, -unique(which.max(result[x, ]))]) < CFG$conf_ratio) "Unknow" else x))
  preV  <- unlist(lapply(seq_len(nrow(result)), function(x) which.max(result[x, ])))
  preV2 <- preV[-which(locarfFit1 %in% "Unknow")]
  y     <- testmdrrClass[-which(locarfFit1 %in% "Unknow")]
  y2    <- as.numeric(unlist(lapply(seq_len(length(y)), function(x) strsplit(y[x], split = "\\.")[[1]][1])))
  ACC1  <- Accuracy_fun4(as.numeric(preV2), as.numeric(y2))
  preV[which(locarfFit1 %in% "Unknow")] <- "Unknow"
  # NOTE: the archived flow wrote cbind(testData[,c(1,L)], preV), which
  # references a column index beyond the feature matrix (latent bug in the
  # original script). We instead output Barcode + true Label + prediction.
  write.csv(cbind(Barcode = Enrichmatrixall[, 1], Label = testmdrrClass, Predicted = preV),
            file.path(CFG$rf_data_dir, "EnrichmatrixTest_Label_pre_Result.csv"), row.names = FALSE)
  cat("Stage 5 finished. Prediction written to EnrichmatrixTest_Label_pre_Result.csv\n")
}

cat("\n== Pipeline finished ==\n")
