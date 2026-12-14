# =============================================================================
# install_dependencies.R - install every package the pipeline uses.
# Run once:  Rscript R/install_dependencies.R
# Splits CRAN vs Bioconductor. Some packages are optional (the scripts guard on
# requireNamespace and skip the relevant step if absent) - they are listed but
# failures to install them are not fatal to the core pipeline.
# =============================================================================

cran <- c(
  # core data / plotting
  "tidyverse", "readr", "dplyr", "tidyr", "stringr", "ggplot2", "purrr",
  "janitor", "readxl", "matrixStats", "MASS", "pheatmap", "RColorBrewer",
  "ggrepel", "patchwork",
  # gene sets
  "msigdbr",
  # networks
  "igraph",
  # machine learning (step 14)
  "glmnet", "ranger", "fastshap", "pROC", "vegan",
  # optional / guarded
  "uwot", "plotly", "htmlwidgets", "gridExtra",
  "future", "furrr", "progressr", "DALEX",
  "ordinalNet", "ordinalForest"
)

bioc <- c(
  "limma", "impute", "vsn", "variancePartition",
  "fgsea", "GSVA", "EnhancedVolcano", "BiocParallel",
  "clusterProfiler", "ReactomePA", "org.Hs.eg.db", "DOSE", "enrichplot",
  "STRINGdb", "sva",
  "mixOmics",           # sPLS-DA (step 14)
  "RCy3"                # optional: Cytoscape automation (step 13)
)

install_if_missing <- function(pkgs, installer) {
  need <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (!length(need)) { message("all present: ", paste(pkgs, collapse = ", ")); return(invisible()) }
  message("installing: ", paste(need, collapse = ", "))
  installer(need)
}

install_if_missing(cran, function(p) install.packages(p, repos = "https://cloud.r-project.org"))

if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager", repos = "https://cloud.r-project.org")
install_if_missing(bioc, function(p) BiocManager::install(p, update = FALSE, ask = FALSE))

message("\nDone. Record your environment with:  writeLines(capture.output(sessionInfo()), 'R/sessionInfo.txt')")
