packages <- c("FNN", "Matrix", "Seurat", "dplyr", "ggplot2", "grid", "hdf5r", "jsonlite", "png", "readr", "scales", "sf", "sp", "spdep", "spgwr", "tibble", "tidyr", "viridis")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly=TRUE)]
if (length(missing)) install.packages(missing, repos="https://cloud.r-project.org")
if (!requireNamespace("rhdf5", quietly=TRUE)) {
  if (!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager", repos="https://cloud.r-project.org")
  BiocManager::install("rhdf5", ask=FALSE, update=FALSE)
}
