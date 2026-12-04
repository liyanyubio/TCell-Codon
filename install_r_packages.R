# install_r_packages.R
# Install all R packages required by Stage 1 (Step1_RF).
# Usage:  Rscript install_r_packages.R

cran_pkgs <- c("caret", "e1071", "randomForest", "ROCR", "PRROC",
               "naivebayes", "pls", "pROC", "precrec", "edgeR")
bioc_pkgs <- c("AUCell", "GSEABase", "GSVA", "UCell", "singscore")

# ggtree is loaded (but unused) in Step4_Enrich_function.R; install only if needed.
bioc_optional <- c("ggtree")

install_if_missing <- function(pkgs, installer) {
  for (p in pkgs) if (!requireNamespace(p, quietly = TRUE)) installer(p)
}

install_if_missing(cran_pkgs, function(p) install.packages(p, dependencies = TRUE))

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
install_if_missing(bioc_pkgs,       function(p) BiocManager::install(p, ask = FALSE))
install_if_missing(bioc_optional,   function(p) BiocManager::install(p, ask = FALSE))

cat("All R packages installed.\n")
