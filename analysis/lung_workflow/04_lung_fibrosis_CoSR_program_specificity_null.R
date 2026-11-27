# ============================================================
# 04_lung_fibrosis_CoSR_program_specificity_null.R
#
# Main question
# -------------
# Are the lung-fibrosis CoSR phenotypes observed in step 03:
#   (a) reasonably stable around adapt = 0.05, and
#   (b) more specific to biological programs than to matched random
#       gene modules with similar expression/detection properties?
#
# This script deliberately separates two tasks:
#
# 04A. Exact adapt sensitivity for REAL programs
#      Uses spgwr::gwr, the same implementation and Gaussian adaptive
#      kernel as step 02, at adapt = 0.03, 0.05 and 0.075.
#
# 04B. Matched-gene-set program-specificity null
#      Uses a validated fast matrix implementation of the same local
#      plane model. The fast engine:
#        - obtains exact adaptive bandwidths from spgwr::gw.adapt;
#        - applies the same spgwr Gaussian weight function;
#        - truncates only the far Gaussian tail for computational speed;
#        - MUST reproduce stored step-02 CoSR fields before null analysis.
#
# Important null-analysis design choice
# -------------------------------------
# Random modules are evaluated on the SAME target-program reliable mask
# established in step 03 (target localR2 >= 0.10). This makes the null
# comparison conditional on identical spatial locations and avoids
# treating random-module localR2 as an additional selection mechanism.
#
# The matched-null analysis therefore tests:
#   "At spatial locations where the real target program has a reliable
#    CoSR field, is its spatial-change magnitude / residual structure
#    stronger or more fibrosis-context-linked than matched random modules?"
#
# This script does NOT:
#   - claim that adapt = 0.05 is uniquely optimal;
#   - use random-module localR2 to define new active regions;
#   - perform STExplorer comparison;
#   - perform signed-direction analysis.
# ============================================================

source(file.path(Sys.getenv("COSR_CODE_ROOT", unset = getwd()), "analysis", "lung_workflow", "00_lung_fibrosis_config.R"))

check_required_packages(c(
  "Matrix",
  "dplyr",
  "tibble",
  "ggplot2",
  "FNN",
  "sp",
  "spgwr"
))

library(Matrix)
library(dplyr)
library(tibble)
library(ggplot2)
library(FNN)
library(sp)
library(spgwr)

cat("\n[04] CoSR adapt sensitivity and program-specificity null starts...\n")

# ------------------------------------------------------------
# 1. Run mode and fixed analysis choices
# ------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)

quick_test <- "--quick-test" %in% args
skip_exact_adapt <- "--skip-exact-adapt" %in% args
skip_null <- "--skip-null" %in% args

set.seed(20260629)

main_adapt <- 0.05
adapt_sensitivity_values <- c(0.03, 0.05, 0.075)

primary_localR2 <- 0.10

target_programs <- c(
  "ECM",
  "Epithelial_stress",
  "SenMayo",
  "Myofibroblast"
)

primary_programs <- c(
  "ECM",
  "Epithelial_stress",
  "SenMayo"
)

supporting_programs <- c(
  "Myofibroblast"
)

n_null <- if (quick_test) 20L else 100L

# The fast Gaussian engine keeps the nearest
# ceiling(adapt * n * support_multiplier) observations.
# Exact Gaussian weights are then used inside that support.
#
# This is intentionally generous because the Gaussian kernel is not
# compact. The approximation is accepted only if the validation below
# reproduces stored step-02 fields.
support_multiplier <- 12

minimum_module_genes <- 3L
minimum_candidate_detected_spots <- 50L
minimum_candidate_sections <- 5L
matching_candidate_pool <- 200L
matching_sampling_pool <- 50L

validation_samples <- c(
  "V10T31-015-B1",  # FS1
  "V10T03-281-B1"   # FS2
)

quick_analysis_samples <- c(
  "V19S23-092-A1",  # FS0
  "V10T31-015-B1",  # FS1
  "V10T03-281-B1",  # FS2
  "V10T03-280-D1"   # FS3
)

# Fast-engine acceptance thresholds.
# These apply to spot-level normalized physical CoSR magnitude.
validation_min_median_rho <- 0.95
validation_min_single_rho <- 0.90
validation_max_median_q90_relative_error <- 0.15

cat("Mode:", ifelse(quick_test, "QUICK TEST", "FULL"), "\n")
cat("Main adapt:", main_adapt, "\n")
cat(
  "Exact adapt sensitivity:",
  paste(adapt_sensitivity_values, collapse = ", "),
  "\n"
)
cat("Target programs:", paste(target_programs, collapse = ", "), "\n")
cat("Matched random modules per program:", n_null, "\n")
cat("Fast Gaussian support multiplier:", support_multiplier, "\n")

# ------------------------------------------------------------
# 2. Paths
# ------------------------------------------------------------
processed_sample_dir <- file.path(
  processed_root,
  "01_preprocessed_samples"
)

preproc_summary_file <- file.path(
  processed_root,
  "tables",
  "lung_fibrosis_preprocessing_sample_summary.csv"
)

metadata_copy_file <- file.path(
  processed_root,
  "tables",
  "hs_visium_metadata_copy.csv"
)

step02_root <- file.path(
  results_root,
  "02_pathological_program_CoSR_v2"
)

step02_sample_dir <- file.path(
  step02_root,
  "tables_by_sample"
)

gene_set_file <- file.path(
  step02_root,
  "tables",
  "program_gene_sets_v1.csv"
)

step03_root <- file.path(
  results_root,
  "03_CoSR_pathological_remodeling_biology"
)

step03_spot_dir <- file.path(
  step03_root,
  "spot_metrics_by_sample"
)

out_root <- file.path(
  results_root,
  ifelse(
    quick_test,
    "04_CoSR_program_specificity_null_TEST",
    "04_CoSR_program_specificity_null"
  )
)

dir_tables <- file.path(out_root, "tables")
dir_plots <- file.path(out_root, "plots")
dir_cache <- file.path(
  results_root,
  "04_CoSR_program_specificity_shared_cache"
)

dir.create(dir_tables, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_plots, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_cache, recursive = TRUE, showWarnings = FALSE)

required_files <- c(
  preproc_summary_file,
  metadata_copy_file,
  gene_set_file
)

if (!all(file.exists(required_files))) {
  stop(
    "Missing required files:\n",
    paste(
      required_files[!file.exists(required_files)],
      collapse = "\n"
    )
  )
}

if (!dir.exists(step03_spot_dir)) {
  stop(
    "Missing step-03 spot-metric directory: ",
    step03_spot_dir
  )
}

# ------------------------------------------------------------
# 3. Safe numerical helpers
# ------------------------------------------------------------
safe_mean <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0) return(NA_real_)
  mean(x)
}

safe_median <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0) return(NA_real_)
  median(x)
}

safe_sd <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 2) return(NA_real_)
  sd(x)
}

safe_iqr <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 2) return(NA_real_)
  IQR(x)
}

safe_quantile <- function(x, prob) {
  x <- x[is.finite(x)]
  if (length(x) == 0) return(NA_real_)

  as.numeric(
    quantile(
      x,
      probs = prob,
      na.rm = TRUE,
      names = FALSE,
      type = 7
    )
  )
}

safe_spearman <- function(x, y, minimum_n = 6L) {
  ok <- is.finite(x) & is.finite(y)

  if (sum(ok) < minimum_n) return(NA_real_)

  if (
    safe_sd(x[ok]) < 1e-12 ||
      safe_sd(y[ok]) < 1e-12
  ) {
    return(NA_real_)
  }

  suppressWarnings(
    cor(
      x[ok],
      y[ok],
      method = "spearman"
    )
  )
}

safe_relative_error <- function(observed, reference) {
  if (
    !is.finite(observed) ||
      !is.finite(reference) ||
      abs(reference) < 1e-12
  ) {
    return(NA_real_)
  }

  abs(observed - reference) / abs(reference)
}

robust_z_vector <- function(x, eligible = rep(TRUE, length(x))) {
  out <- rep(NA_real_, length(x))

  ok <- (
    eligible &
      is.finite(x)
  )

  if (sum(ok) < 3) return(out)

  center <- median(x[ok])
  scale_value <- mad(
    x[ok],
    center = center,
    constant = 1.4826
  )

  if (
    !is.finite(scale_value) ||
      scale_value < 1e-12
  ) {
    scale_value <- sd(x[ok])
  }

  if (
    !is.finite(scale_value) ||
      scale_value < 1e-12
  ) {
    out[ok] <- 0
  } else {
    out[ok] <- (x[ok] - center) / scale_value
  }

  out
}

row_multiply <- function(mat, values) {
  mat * values
}

row_medians_na <- function(mat) {
  if (nrow(mat) == 0) return(numeric(0))

  apply(
    mat,
    1,
    function(x) {
      x <- x[is.finite(x)]
      if (length(x) == 0) NA_real_ else median(x)
    }
  )
}

# ------------------------------------------------------------
# 4. Metadata and program gene sets
# ------------------------------------------------------------
preproc_summary <- read.csv(
  preproc_summary_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

metadata <- read.csv(
  metadata_copy_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

fs_col <- "fibrotic_extent_score_by_pathologist_0-3"

required_meta_cols <- c(
  "sample_id",
  "condition",
  "subject_alias",
  "tissue_alias",
  fs_col,
  "replicate"
)

if (!all(required_meta_cols %in% colnames(metadata))) {
  stop(
    "Metadata is missing columns: ",
    paste(
      setdiff(required_meta_cols, colnames(metadata)),
      collapse = ", "
    )
  )
}

metadata_use <- data.frame(
  sample = metadata$sample_id,
  condition = metadata$condition,
  subject_alias = metadata$subject_alias,
  tissue_alias = metadata$tissue_alias,
  FS = as.integer(metadata[[fs_col]]),
  replicate = metadata$replicate,
  stringsAsFactors = FALSE
)

sample_info_all <- preproc_summary %>%
  left_join(
    metadata_use,
    by = "sample"
  )

if (any(is.na(sample_info_all$condition))) {
  stop(
    "Samples missing metadata: ",
    paste(
      sample_info_all$sample[
        is.na(sample_info_all$condition)
      ],
      collapse = ", "
    )
  )
}

sample_info_analysis <- sample_info_all

if (quick_test) {
  sample_info_analysis <- sample_info_analysis %>%
    filter(sample_safe %in% quick_analysis_samples)
}

if (nrow(sample_info_analysis) == 0) {
  stop("No analysis samples were selected.")
}

gene_set_long <- read.csv(
  gene_set_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

if (!all(c("program", "gene") %in% colnames(gene_set_long))) {
  stop("program_gene_sets_v1.csv must contain program and gene columns.")
}

program_gene_sets <- split(
  gene_set_long$gene,
  gene_set_long$program
)

missing_target_programs <- setdiff(
  target_programs,
  names(program_gene_sets)
)

if (length(missing_target_programs) > 0) {
  stop(
    "Target programs missing from gene-set file: ",
    paste(missing_target_programs, collapse = ", ")
  )
}

write.csv(
  sample_info_analysis,
  file.path(dir_tables, "analysis_sample_manifest.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------
# 5. Coordinate and topology helpers
# ------------------------------------------------------------
build_visium_components <- function(array_row, array_col) {
  row_i <- as.integer(round(array_row))
  col_i <- as.integer(round(array_col))
  n <- length(row_i)

  keys <- paste(row_i, col_i, sep = ":")

  if (anyDuplicated(keys)) {
    stop("Duplicated array_row/array_col coordinates detected.")
  }

  id_by_key <- setNames(
    seq_len(n),
    keys
  )

  offsets <- matrix(
    c(
       0, -2,
       0,  2,
      -1, -1,
      -1,  1,
       1, -1,
       1,  1
    ),
    ncol = 2,
    byrow = TRUE
  )

  adjacency <- vector("list", n)

  for (i in seq_len(n)) {
    candidate_keys <- paste(
      row_i[i] + offsets[, 1],
      col_i[i] + offsets[, 2],
      sep = ":"
    )

    neigh <- unname(
      id_by_key[candidate_keys]
    )

    adjacency[[i]] <- as.integer(
      unique(neigh[!is.na(neigh)])
    )
  }

  component_id <- integer(n)
  current_component <- 0L

  for (start in seq_len(n)) {
    if (component_id[start] != 0L) next

    current_component <- current_component + 1L

    queue <- integer(n)
    head <- 1L
    tail <- 1L

    queue[tail] <- start
    component_id[start] <- current_component

    while (head <= tail) {
      v <- queue[head]
      head <- head + 1L

      neigh <- adjacency[[v]]

      if (length(neigh) == 0) next

      new_nodes <- neigh[
        component_id[neigh] == 0L
      ]

      if (length(new_nodes) == 0) next

      component_id[new_nodes] <- current_component

      queue[
        (tail + 1L):(tail + length(new_nodes))
      ] <- new_nodes

      tail <- tail + length(new_nodes)
    }
  }

  component_sizes <- tabulate(
    component_id,
    nbins = max(component_id)
  )

  list(
    component_id = component_id,
    component_size = component_sizes[component_id],
    n_components = max(component_id)
  )
}

coordinate_transform_matrix <- function(coords) {
  coords$x_spot <- coords$array_col / 2
  coords$y_spot <- -coords$array_row * sqrt(3) / 2

  ok <- with(
    coords,
    is.finite(u_tissue) &
      is.finite(v_tissue) &
      is.finite(x_spot) &
      is.finite(y_spot)
  )

  if (sum(ok) < 30) {
    stop("Too few spots for coordinate transformation.")
  }

  fit_u <- lm(
    u_tissue ~ x_spot + y_spot,
    data = coords[ok, , drop = FALSE]
  )

  fit_v <- lm(
    v_tissue ~ x_spot + y_spot,
    data = coords[ok, , drop = FALSE]
  )

  cu <- coef(fit_u)
  cv <- coef(fit_v)

  M <- rbind(
    c(cu[["x_spot"]], cu[["y_spot"]]),
    c(cv[["x_spot"]], cv[["y_spot"]])
  )

  list(
    M = M,
    R2_u = summary(fit_u)$r.squared,
    R2_v = summary(fit_v)$r.squared
  )
}

transform_uv_slopes_to_normalized_physical <- function(
    beta_u,
    beta_v,
    score_matrix,
    eligible,
    M
) {
  beta_x <-
    M[1, 1] * beta_u +
    M[2, 1] * beta_v

  beta_y <-
    M[1, 2] * beta_u +
    M[2, 2] * beta_v

  magnitude_physical <- sqrt(
    beta_x^2 +
      beta_y^2
  )

  score_sd <- apply(
    score_matrix,
    2,
    function(x) {
      safe_sd(x[eligible])
    }
  )

  magnitude_normalized <- magnitude_physical

  for (j in seq_len(ncol(magnitude_normalized))) {
    if (
      is.finite(score_sd[j]) &&
        score_sd[j] > 1e-12
    ) {
      magnitude_normalized[, j] <-
        magnitude_normalized[, j] /
        score_sd[j]
    } else {
      magnitude_normalized[, j] <- NA_real_
    }
  }

  list(
    magnitude_physical = magnitude_physical,
    magnitude_normalized = magnitude_normalized,
    score_sd = score_sd
  )
}

# ------------------------------------------------------------
# 6. Load one preprocessed section plus step-03 references
# ------------------------------------------------------------
load_sample_base <- function(info_row) {
  sample_safe_value <- info_row$sample_safe[1]

  sample_dir <- file.path(
    processed_sample_dir,
    sample_safe_value
  )

  logcpm_file <- file.path(
    sample_dir,
    "filtered_logCPM_sparse.rds"
  )

  coords_file <- file.path(
    sample_dir,
    "filtered_coords_with_tissue_axes.csv"
  )

  step03_file <- file.path(
    step03_spot_dir,
    paste0(
      sample_safe_value,
      "_CoSR_remodeling_spot_metrics.rds"
    )
  )

  if (!file.exists(logcpm_file)) {
    stop("Missing logCPM file: ", logcpm_file)
  }

  if (!file.exists(coords_file)) {
    stop("Missing coordinate file: ", coords_file)
  }

  if (!file.exists(step03_file)) {
    stop("Missing step-03 spot RDS: ", step03_file)
  }

  logcpm <- readRDS(logcpm_file)

  coords <- read.csv(
    coords_file,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  if (!identical(colnames(logcpm), coords$barcode)) {
    stop(
      "Barcode order mismatch in sample ",
      sample_safe_value
    )
  }

  step03 <- readRDS(step03_file)

  if (!all(
    c(
      "barcode",
      "program",
      "program_score",
      "CoSR_norm_z_within",
      "reliable_primary",
      "component_eligible"
    ) %in% colnames(step03)
  )) {
    stop(
      "Step-03 spot RDS lacks required columns for ",
      sample_safe_value
    )
  }

  components <- build_visium_components(
    coords$array_row,
    coords$array_col
  )

  minimum_component_size <-
    ceiling(main_adapt * nrow(coords)) + 1L

  component_eligible <-
    components$component_size >= minimum_component_size

  transform_info <- coordinate_transform_matrix(coords)

  step03_programs <- sort(
    unique(as.character(step03$program))
  )

  z_matrix <- matrix(
    NA_real_,
    nrow = nrow(coords),
    ncol = length(step03_programs),
    dimnames = list(
      coords$barcode,
      step03_programs
    )
  )

  for (prog in step03_programs) {
    d_prog <- step03[
      step03$program == prog,
      ,
      drop = FALSE
    ]

    idx <- match(
      coords$barcode,
      d_prog$barcode
    )

    z_matrix[, prog] <-
      d_prog$CoSR_norm_z_within[idx]
  }

  fibrosis_rows <- step03[
    step03$program == "Fibrotic_niche",
    ,
    drop = FALSE
  ]

  fibrosis_idx <- match(
    coords$barcode,
    fibrosis_rows$barcode
  )

  fibrosis_score <-
    fibrosis_rows$program_score[fibrosis_idx]

  fibrosis_percentile <- rep(
    NA_real_,
    nrow(coords)
  )

  fibrosis_ok <- (
    component_eligible &
      is.finite(fibrosis_score)
  )

  if (sum(fibrosis_ok) > 0) {
    fibrosis_percentile[fibrosis_ok] <-
      rank(
        fibrosis_score[fibrosis_ok],
        ties.method = "average"
      ) /
      (sum(fibrosis_ok) + 1)
  }

  target_references <- list()

  for (target in target_programs) {
    target_rows <- step03[
      step03$program == target,
      ,
      drop = FALSE
    ]

    target_idx <- match(
      coords$barcode,
      target_rows$barcode
    )

    target_reliable <-
      target_rows$reliable_primary[target_idx]

    target_reliable[
      is.na(target_reliable)
    ] <- FALSE

    other_programs <- setdiff(
      step03_programs,
      target
    )

    leave_one_target_out_template <-
      row_medians_na(
        z_matrix[
          ,
          other_programs,
          drop = FALSE
        ]
      )

    target_references[[target]] <- list(
      reliable_mask = (
        target_reliable &
          component_eligible
      ),
      common_template =
        leave_one_target_out_template
    )
  }

  list(
    logcpm = logcpm,
    coords = coords,
    component_eligible = component_eligible,
    component_id = components$component_id,
    component_size = components$component_size,
    minimum_component_size = minimum_component_size,
    transform_info = transform_info,
    fibrosis_score = fibrosis_score,
    fibrosis_percentile = fibrosis_percentile,
    target_references = target_references
  )
}

# ------------------------------------------------------------
# 7. Global gene statistics for matched random modules
# ------------------------------------------------------------
gene_stats_cache <- file.path(
  dir_cache,
  "global_gene_matching_statistics.csv"
)

compute_global_gene_statistics <- function() {
  cat("\n[04] Computing global gene matching statistics...\n")

  stats_list <- vector(
    "list",
    nrow(sample_info_all)
  )

  total_spots <- 0

  for (ii in seq_len(nrow(sample_info_all))) {
    info <- sample_info_all[ii, , drop = FALSE]

    logcpm_file <- file.path(
      processed_sample_dir,
      info$sample_safe,
      "filtered_logCPM_sparse.rds"
    )

    if (!file.exists(logcpm_file)) {
      stop("Missing logCPM file: ", logcpm_file)
    }

    cat(
      "  Gene statistics:",
      info$sample,
      "\n"
    )

    mat <- readRDS(logcpm_file)

    total_spots <- total_spots + ncol(mat)

    gene_sum <- Matrix::rowSums(mat)
    gene_sumsq <- Matrix::rowSums(mat^2)
    gene_detected <- Matrix::rowSums(mat > 0)

    stats_list[[ii]] <- data.frame(
      gene = rownames(mat),
      sum_expression = as.numeric(gene_sum),
      sumsq_expression = as.numeric(gene_sumsq),
      detected_spots = as.numeric(gene_detected),
      sections_present = 1L,
      stringsAsFactors = FALSE
    )

    rm(mat)
    invisible(gc())
  }

  all_stats <- bind_rows(stats_list)

  aggregated <- all_stats %>%
    group_by(gene) %>%
    summarise(
      sum_expression = sum(sum_expression),
      sumsq_expression = sum(sumsq_expression),
      detected_spots = sum(detected_spots),
      sections_present = sum(sections_present),
      .groups = "drop"
    )

  aggregated$mean_expression <-
    aggregated$sum_expression / total_spots

  variance_value <- (
    aggregated$sumsq_expression -
      (aggregated$sum_expression^2 / total_spots)
  ) / max(total_spots - 1, 1)

  variance_value[
    !is.finite(variance_value) |
      variance_value < 0
  ] <- 0

  aggregated$sd_expression <- sqrt(
    variance_value
  )

  aggregated$detection_fraction <-
    aggregated$detected_spots / total_spots

  aggregated$total_spots <- total_spots

  aggregated
}

if (file.exists(gene_stats_cache)) {
  cat(
    "\n[04] Loading cached global gene statistics:\n",
    gene_stats_cache,
    "\n"
  )

  gene_stats <- read.csv(
    gene_stats_cache,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
} else {
  gene_stats <- compute_global_gene_statistics()

  write.csv(
    gene_stats,
    gene_stats_cache,
    row.names = FALSE
  )
}

write.csv(
  gene_stats,
  file.path(
    dir_tables,
    "global_gene_matching_statistics.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 8. Generate expression/detection/variance-matched null sets
# ------------------------------------------------------------
all_true_program_genes <- unique(
  toupper(gene_set_long$gene)
)

gene_stats$gene_upper <- toupper(
  gene_stats$gene
)

excluded_pattern <- grepl(
  "^(MT-|RPL|RPS|HB[ABDG])",
  gene_stats$gene_upper
)

candidate_stats <- gene_stats %>%
  filter(
    detected_spots >= minimum_candidate_detected_spots,
    sections_present >= minimum_candidate_sections,
    is.finite(mean_expression),
    is.finite(sd_expression),
    is.finite(detection_fraction),
    sd_expression > 0,
    !(gene_upper %in% all_true_program_genes),
    !excluded_pattern
  )

if (nrow(candidate_stats) < 1000) {
  stop(
    "Too few candidate genes after matching filters: ",
    nrow(candidate_stats)
  )
}

feature_table <- gene_stats %>%
  mutate(
    feature_mean = log1p(mean_expression),
    feature_sd = log1p(sd_expression),
    detection_clipped = pmin(
      pmax(detection_fraction, 1e-6),
      1 - 1e-6
    ),
    feature_detection = qlogis(detection_clipped)
  )

candidate_features <- feature_table %>%
  filter(gene %in% candidate_stats$gene)

feature_names <- c(
  "feature_mean",
  "feature_sd",
  "feature_detection"
)

feature_center <- vapply(
  feature_names,
  function(nm) {
    median(
      candidate_features[[nm]],
      na.rm = TRUE
    )
  },
  numeric(1)
)

feature_scale <- vapply(
  feature_names,
  function(nm) {
    x <- candidate_features[[nm]]

    s <- mad(
      x,
      center = median(x, na.rm = TRUE),
      constant = 1.4826,
      na.rm = TRUE
    )

    if (!is.finite(s) || s < 1e-8) {
      s <- sd(x, na.rm = TRUE)
    }

    if (!is.finite(s) || s < 1e-8) {
      s <- 1
    }

    s
  },
  numeric(1)
)

standardize_features <- function(df) {
  out <- as.matrix(
    df[, feature_names, drop = FALSE]
  )

  for (j in seq_along(feature_names)) {
    out[, j] <-
      (out[, j] - feature_center[j]) /
      feature_scale[j]
  }

  out
}

candidate_matrix <- standardize_features(
  candidate_features
)

rownames(candidate_matrix) <-
  candidate_features$gene

generate_null_sets_one_program <- function(
    program_name,
    real_genes,
    n_random,
    seed_value
) {
  set.seed(seed_value)

  real_available <- intersect(
    real_genes,
    feature_table$gene
  )

  if (length(real_available) < minimum_module_genes) {
    stop(
      "Too few globally available genes for ",
      program_name,
      ": ",
      length(real_available)
    )
  }

  real_feature_df <- feature_table[
    match(real_available, feature_table$gene),
    ,
    drop = FALSE
  ]

  real_matrix <- standardize_features(
    real_feature_df
  )

  candidate_rankings <- vector(
    "list",
    length(real_available)
  )

  candidate_distances <- vector(
    "list",
    length(real_available)
  )

  for (g in seq_along(real_available)) {
    dif <- sweep(
      candidate_matrix,
      2,
      real_matrix[g, ],
      "-"
    )

    dist2 <- rowSums(dif^2)

    ord <- order(
      dist2,
      decreasing = FALSE
    )

    keep_n <- min(
      matching_candidate_pool,
      length(ord)
    )

    candidate_rankings[[g]] <-
      rownames(candidate_matrix)[
        ord[seq_len(keep_n)]
      ]

    candidate_distances[[g]] <-
      sqrt(
        dist2[
          ord[seq_len(keep_n)]
        ]
      )
  }

  module_rows <- list()
  matching_rows <- list()

  module_rows[[1]] <- data.frame(
    program = program_name,
    module_id = "real",
    null_index = 0L,
    is_real = TRUE,
    gene = real_available,
    stringsAsFactors = FALSE
  )

  for (b in seq_len(n_random)) {
    used <- character(0)
    selected <- character(
      length(real_available)
    )

    for (g in seq_along(real_available)) {
      pool_genes <- candidate_rankings[[g]]
      pool_dist <- candidate_distances[[g]]

      available <- !(pool_genes %in% used)

      pool_genes <- pool_genes[available]
      pool_dist <- pool_dist[available]

      if (length(pool_genes) == 0) {
        stop(
          "No unused matched candidate remained for ",
          program_name,
          " null ",
          b,
          " target gene ",
          real_available[g]
        )
      }

      use_n <- min(
        matching_sampling_pool,
        length(pool_genes)
      )

      pool_genes <- pool_genes[
        seq_len(use_n)
      ]

      pool_dist <- pool_dist[
        seq_len(use_n)
      ]

      temperature <- median(
        pool_dist[is.finite(pool_dist)]
      )

      if (
        !is.finite(temperature) ||
          temperature < 1e-8
      ) {
        probability <- rep(
          1 / length(pool_genes),
          length(pool_genes)
        )
      } else {
        probability <- exp(
          -pool_dist / temperature
        )

        probability <-
          probability / sum(probability)
      }

      selected_gene <- sample(
        pool_genes,
        size = 1,
        prob = probability
      )

      selected[g] <- selected_gene
      used <- c(used, selected_gene)

      selected_distance <- pool_dist[
        match(selected_gene, pool_genes)
      ]

      matching_rows[[
        length(matching_rows) + 1L
      ]] <- data.frame(
        program = program_name,
        null_index = b,
        module_id = sprintf(
          "null_%03d",
          b
        ),
        target_gene = real_available[g],
        matched_gene = selected_gene,
        matching_distance = selected_distance,
        stringsAsFactors = FALSE
      )
    }

    module_rows[[
      length(module_rows) + 1L
    ]] <- data.frame(
      program = program_name,
      module_id = sprintf(
        "null_%03d",
        b
      ),
      null_index = b,
      is_real = FALSE,
      gene = selected,
      stringsAsFactors = FALSE
    )
  }

  list(
    modules = bind_rows(module_rows),
    matching = bind_rows(matching_rows)
  )
}

module_set_list <- list()
matching_qc_list <- list()

for (p in seq_along(target_programs)) {
  program_name <- target_programs[p]

  generated <- generate_null_sets_one_program(
    program_name = program_name,
    real_genes = program_gene_sets[[program_name]],
    n_random = n_null,
    seed_value = 20260629 + p * 1000L
  )

  module_set_list[[program_name]] <-
    generated$modules

  matching_qc_list[[program_name]] <-
    generated$matching
}

module_sets <- bind_rows(module_set_list)
matching_qc <- bind_rows(matching_qc_list)

write.csv(
  module_sets,
  file.path(
    dir_tables,
    "matched_real_and_random_gene_sets.csv"
  ),
  row.names = FALSE
)

write.csv(
  matching_qc,
  file.path(
    dir_tables,
    "matched_random_gene_selection_QC.csv"
  ),
  row.names = FALSE
)

matching_summary <- matching_qc %>%
  group_by(program) %>%
  summarise(
    n_matches = n(),
    median_matching_distance =
      safe_median(matching_distance),
    q90_matching_distance =
      safe_quantile(matching_distance, 0.90),
    max_matching_distance =
      max(matching_distance, na.rm = TRUE),
    .groups = "drop"
  )

write.csv(
  matching_summary,
  file.path(
    dir_tables,
    "matched_random_gene_selection_summary.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 9. Efficient module-score matrix
# ------------------------------------------------------------
compute_module_score_matrix <- function(
    logcpm,
    module_gene_table
) {
  module_ids <- unique(
    module_gene_table$module_id
  )

  gene_index <- setNames(
    seq_len(nrow(logcpm)),
    rownames(logcpm)
  )

  sparse_i <- integer(0)
  sparse_j <- integer(0)
  sparse_x <- numeric(0)

  usage <- vector(
    "list",
    length(module_ids)
  )

  invalid_modules <- logical(
    length(module_ids)
  )

  for (j in seq_along(module_ids)) {
    module_id <- module_ids[j]

    requested_genes <-
      module_gene_table$gene[
        module_gene_table$module_id == module_id
      ]

    used_genes <- intersect(
      requested_genes,
      rownames(logcpm)
    )

    n_used <- length(used_genes)

    usage[[j]] <- data.frame(
      module_id = module_id,
      n_genes_requested =
        length(requested_genes),
      n_genes_used = n_used,
      genes_used =
        paste(used_genes, collapse = ";"),
      stringsAsFactors = FALSE
    )

    if (n_used < minimum_module_genes) {
      invalid_modules[j] <- TRUE
      next
    }

    idx <- unname(
      gene_index[used_genes]
    )

    sparse_i <- c(
      sparse_i,
      idx
    )

    sparse_j <- c(
      sparse_j,
      rep(j, n_used)
    )

    sparse_x <- c(
      sparse_x,
      rep(1 / n_used, n_used)
    )
  }

  membership <- Matrix::sparseMatrix(
    i = sparse_i,
    j = sparse_j,
    x = sparse_x,
    dims = c(
      nrow(logcpm),
      length(module_ids)
    ),
    dimnames = list(
      rownames(logcpm),
      module_ids
    )
  )

  scores <- as.matrix(
    Matrix::t(logcpm) %*%
      membership
  )

  colnames(scores) <- module_ids

  if (any(invalid_modules)) {
    scores[, invalid_modules] <- NA_real_
  }

  list(
    scores = scores,
    usage = bind_rows(usage)
  )
}

# ------------------------------------------------------------
# 10. Exact spgwr fit for real-program adapt sensitivity
# ------------------------------------------------------------
run_exact_gwr_one_score <- function(
    score,
    coords,
    adapt_value,
    transform_info,
    component_eligible
) {
  model_df <- data.frame(
    program_score = as.numeric(score),
    u_tissue = coords$u_tissue,
    v_tissue = coords$v_tissue,
    stringsAsFactors = FALSE
  )

  ok <- with(
    model_df,
    is.finite(program_score) &
      is.finite(u_tissue) &
      is.finite(v_tissue)
  )

  if (
    sum(ok) < 30 ||
      safe_sd(model_df$program_score[ok]) < 1e-8
  ) {
    return(NULL)
  }

  spdf <- SpatialPointsDataFrame(
    coords = cbind(
      model_df$u_tissue[ok],
      model_df$v_tissue[ok]
    ),
    data = model_df[ok, , drop = FALSE],
    proj4string = CRS(as.character(NA))
  )

  fit <- tryCatch(
    {
      spgwr::gwr(
        program_score ~ u_tissue + v_tissue,
        data = spdf,
        adapt = adapt_value,
        gweight = spgwr::gwr.Gauss,
        hatmatrix = FALSE
      )
    },
    error = function(e) {
      message(
        "Exact GWR failed at adapt=",
        adapt_value,
        ": ",
        e$message
      )
      NULL
    }
  )

  if (is.null(fit)) return(NULL)

  sdf <- fit$SDF@data

  beta_u <- rep(
    NA_real_,
    nrow(coords)
  )

  beta_v <- rep(
    NA_real_,
    nrow(coords)
  )

  localR2 <- rep(
    NA_real_,
    nrow(coords)
  )

  beta_u[ok] <- sdf$u_tissue
  beta_v[ok] <- sdf$v_tissue
  localR2[ok] <- sdf$localR2

  score_matrix <- matrix(
    score,
    ncol = 1
  )

  transformed <-
    transform_uv_slopes_to_normalized_physical(
      beta_u = matrix(beta_u, ncol = 1),
      beta_v = matrix(beta_v, ncol = 1),
      score_matrix = score_matrix,
      eligible = component_eligible,
      M = transform_info$M
    )

  list(
    beta_u = beta_u,
    beta_v = beta_v,
    localR2 = localR2,
    magnitude_normalized =
      transformed$magnitude_normalized[, 1],
    magnitude_physical =
      transformed$magnitude_physical[, 1],
    score_sd = transformed$score_sd[1]
  )
}

transform_step02_program <- function(
    step02_program,
    coords,
    transform_info,
    component_eligible
) {
  idx <- match(
    coords$barcode,
    step02_program$barcode
  )

  beta_u <- step02_program$CoSRu[idx]
  beta_v <- step02_program$CoSRv[idx]
  score <- step02_program$program_score[idx]
  localR2 <- step02_program$localR2[idx]

  transformed <-
    transform_uv_slopes_to_normalized_physical(
      beta_u = matrix(beta_u, ncol = 1),
      beta_v = matrix(beta_v, ncol = 1),
      score_matrix = matrix(score, ncol = 1),
      eligible = component_eligible,
      M = transform_info$M
    )

  list(
    magnitude_normalized =
      transformed$magnitude_normalized[, 1],
    magnitude_physical =
      transformed$magnitude_physical[, 1],
    localR2 = localR2,
    score = score
  )
}

# ------------------------------------------------------------
# 11. Fast Gaussian local-plane engine
# ------------------------------------------------------------
build_fast_gaussian_engine <- function(
    coords,
    transform_info,
    adapt_value
) {
  xy <- as.matrix(
    coords[, c(
      "u_tissue",
      "v_tissue"
    )]
  )

  n <- nrow(xy)

  if (n < 30) {
    stop("Too few spots for fast local-plane engine.")
  }

  exact_bandwidth <- spgwr::gw.adapt(
    dp = xy,
    fp = xy,
    quant = adapt_value,
    longlat = FALSE
  )

  k_main <- max(
    3L,
    ceiling(adapt_value * n)
  )

  k_support <- min(
    n - 1L,
    max(
      k_main,
      ceiling(
        adapt_value *
          n *
          support_multiplier
      )
    )
  )

  knn <- FNN::get.knn(
    xy,
    k = k_support
  )

  neighbor_matrix <- cbind(
    seq_len(n),
    knn$nn.index
  )

  distance_matrix <- cbind(
    0,
    knn$nn.dist
  )

  row_index <- rep(
    seq_len(n),
    each = k_support + 1L
  )

  column_index <- as.vector(
    t(neighbor_matrix)
  )

  distance_vector <- as.vector(
    t(distance_matrix)
  )

  bandwidth_vector <- rep(
    exact_bandwidth,
    each = k_support + 1L
  )

  weight_vector <- exp(
    -0.5 *
      (
        distance_vector^2 /
          bandwidth_vector^2
      )
  )

  keep <- (
    is.finite(weight_vector) &
      weight_vector > 1e-10
  )

  W <- Matrix::sparseMatrix(
    i = row_index[keep],
    j = column_index[keep],
    x = weight_vector[keep],
    dims = c(n, n)
  )

  u <- coords$u_tissue
  v <- coords$v_tissue

  s0 <- as.numeric(
    W %*% rep(1, n)
  )

  su <- as.numeric(
    W %*% u
  )

  sv <- as.numeric(
    W %*% v
  )

  suu <- as.numeric(
    W %*% (u^2)
  )

  svv <- as.numeric(
    W %*% (v^2)
  )

  suv <- as.numeric(
    W %*% (u * v)
  )

  A <- s0
  B <- su
  C <- sv
  D <- suu
  E <- suv
  F <- svv

  determinant <- (
    A * (D * F - E^2) -
      B * (B * F - C * E) +
      C * (B * E - C * D)
  )

  valid_inverse <- (
    is.finite(determinant) &
      abs(determinant) > 1e-12
  )

  inv11 <- inv12 <- inv13 <-
    inv22 <- inv23 <- inv33 <-
    rep(NA_real_, n)

  inv11[valid_inverse] <-
    (D[valid_inverse] * F[valid_inverse] -
       E[valid_inverse]^2) /
    determinant[valid_inverse]

  inv12[valid_inverse] <-
    (C[valid_inverse] * E[valid_inverse] -
       B[valid_inverse] * F[valid_inverse]) /
    determinant[valid_inverse]

  inv13[valid_inverse] <-
    (B[valid_inverse] * E[valid_inverse] -
       C[valid_inverse] * D[valid_inverse]) /
    determinant[valid_inverse]

  inv22[valid_inverse] <-
    (A[valid_inverse] * F[valid_inverse] -
       C[valid_inverse]^2) /
    determinant[valid_inverse]

  inv23[valid_inverse] <-
    (B[valid_inverse] * C[valid_inverse] -
       A[valid_inverse] * E[valid_inverse]) /
    determinant[valid_inverse]

  inv33[valid_inverse] <-
    (A[valid_inverse] * D[valid_inverse] -
       B[valid_inverse]^2) /
    determinant[valid_inverse]

  list(
    W = W,
    u = u,
    v = v,
    s0 = s0,
    inv11 = inv11,
    inv12 = inv12,
    inv13 = inv13,
    inv22 = inv22,
    inv23 = inv23,
    inv33 = inv33,
    valid_inverse = valid_inverse,
    transform_info = transform_info,
    adapt_value = adapt_value,
    k_main = k_main,
    k_support = k_support,
    bandwidth = exact_bandwidth,
    retained_weight_fraction_lower_bound =
      exp(
        -0.5 *
          (
            safe_median(
              knn$nn.dist[, k_support] /
                exact_bandwidth
            )^2
          )
      )
  )
}

fit_fast_local_plane <- function(
    engine,
    score_matrix,
    component_eligible,
    compute_localR2 = FALSE
) {
  Y <- as.matrix(score_matrix)

  if (is.null(colnames(Y))) {
    colnames(Y) <- paste0(
      "module_",
      seq_len(ncol(Y))
    )
  }

  W <- engine$W
  u <- engine$u
  v <- engine$v

  b0 <- as.matrix(
    W %*% Y
  )

  bu <- as.matrix(
    W %*%
      row_multiply(Y, u)
  )

  bv <- as.matrix(
    W %*%
      row_multiply(Y, v)
  )

  beta0 <- (
    row_multiply(
      b0,
      engine$inv11
    ) +
      row_multiply(
        bu,
        engine$inv12
      ) +
      row_multiply(
        bv,
        engine$inv13
      )
  )

  beta_u <- (
    row_multiply(
      b0,
      engine$inv12
    ) +
      row_multiply(
        bu,
        engine$inv22
      ) +
      row_multiply(
        bv,
        engine$inv23
      )
  )

  beta_v <- (
    row_multiply(
      b0,
      engine$inv13
    ) +
      row_multiply(
        bu,
        engine$inv23
      ) +
      row_multiply(
        bv,
        engine$inv33
      )
  )

  invalid_rows <- !engine$valid_inverse

  if (any(invalid_rows)) {
    beta0[invalid_rows, ] <- NA_real_
    beta_u[invalid_rows, ] <- NA_real_
    beta_v[invalid_rows, ] <- NA_real_
  }

  transformed <-
    transform_uv_slopes_to_normalized_physical(
      beta_u = beta_u,
      beta_v = beta_v,
      score_matrix = Y,
      eligible = component_eligible,
      M = engine$transform_info$M
    )

  localR2 <- NULL

  if (compute_localR2) {
    prediction <- (
      beta0 +
        row_multiply(beta_u, u) +
        row_multiply(beta_v, v)
    )

    residual_sq <- (
      Y - prediction
    )^2

    RSS <- as.matrix(
      W %*% residual_sq
    )

    weighted_y2 <- as.matrix(
      W %*% (Y^2)
    )

    weighted_mean_term <- (
      b0^2 /
        engine$s0
    )

    TSS <- (
      weighted_y2 -
        weighted_mean_term
    )

    localR2 <- 1 - RSS / TSS

    localR2[
      !is.finite(localR2) |
        TSS <= 1e-12
    ] <- NA_real_
  }

  list(
    beta0 = beta0,
    beta_u = beta_u,
    beta_v = beta_v,
    magnitude_physical =
      transformed$magnitude_physical,
    magnitude_normalized =
      transformed$magnitude_normalized,
    score_sd = transformed$score_sd,
    localR2 = localR2
  )
}

# ------------------------------------------------------------
# 12. Common-template + geometry residualization
# ------------------------------------------------------------
residualize_common_geometry <- function(
    magnitude_matrix,
    common_template,
    coords,
    component_eligible
) {
  magnitude_matrix <- as.matrix(
    magnitude_matrix
  )

  z_matrix <- matrix(
    NA_real_,
    nrow = nrow(magnitude_matrix),
    ncol = ncol(magnitude_matrix),
    dimnames = dimnames(magnitude_matrix)
  )

  for (j in seq_len(ncol(magnitude_matrix))) {
    z_matrix[, j] <- robust_z_vector(
      magnitude_matrix[, j],
      eligible = component_eligible
    )
  }

  u <- coords$u_tissue
  v <- coords$v_tissue

  design <- cbind(
    intercept = 1,
    common_template = common_template,
    u = u,
    v = v,
    u2 = u^2,
    v2 = v^2,
    uv = u * v
  )

  residual_matrix <- matrix(
    NA_real_,
    nrow = nrow(z_matrix),
    ncol = ncol(z_matrix),
    dimnames = dimnames(z_matrix)
  )

  for (j in seq_len(ncol(z_matrix))) {
    ok <- (
      component_eligible &
        apply(
          design,
          1,
          function(x) all(is.finite(x))
        ) &
        is.finite(z_matrix[, j])
    )

    if (sum(ok) < 30) next

    fit <- lm.fit(
      x = design[ok, , drop = FALSE],
      y = z_matrix[ok, j]
    )

    residual_matrix[ok, j] <-
      fit$residuals
  }

  list(
    z_magnitude = z_matrix,
    residual = residual_matrix
  )
}

# ------------------------------------------------------------
# 13. Section-level metrics for real and null modules
# ------------------------------------------------------------
summarize_module_fields <- function(
    program_name,
    module_table,
    score_matrix,
    fast_fit,
    residualized,
    sample_base,
    info_row
) {
  module_ids <- colnames(
    score_matrix
  )

  target_reference <-
    sample_base$target_references[[
      program_name
    ]]

  evaluation_mask <- (
    target_reference$reliable_mask &
      sample_base$component_eligible
  )

  result_list <- vector(
    "list",
    length(module_ids)
  )

  for (j in seq_along(module_ids)) {
    module_id <- module_ids[j]

    module_info <- module_table[
      module_table$module_id == module_id,
      ,
      drop = FALSE
    ]

    module_info <- module_info[1, , drop = FALSE]

    magnitude <-
      fast_fit$magnitude_normalized[, j]

    residual <-
      residualized$residual[, j]

    score <- score_matrix[, j]

    eval_mag <- (
      evaluation_mask &
        is.finite(magnitude)
    )

    eval_resid <- (
      evaluation_mask &
        is.finite(residual)
    )

    continuum_ok <- (
      eval_mag &
        is.finite(
          sample_base$fibrosis_percentile
        )
    )

    result_list[[j]] <- data.frame(
      sample = info_row$sample,
      sample_safe = info_row$sample_safe,
      condition = info_row$condition,
      subject_alias = info_row$subject_alias,
      tissue_alias = info_row$tissue_alias,
      FS = info_row$FS,
      replicate = info_row$replicate,
      program = program_name,
      program_role = ifelse(
        program_name %in% primary_programs,
        "primary",
        "supporting_overlap_family"
      ),
      module_id = module_id,
      null_index = module_info$null_index,
      is_real = module_info$is_real,
      n_target_reliable_spots =
        sum(evaluation_mask),
      n_evaluable_magnitude_spots =
        sum(eval_mag),
      n_evaluable_residual_spots =
        sum(eval_resid),
      n_genes_requested =
        length(unique(module_table$gene[
          module_table$module_id == module_id
        ])),
      score_sd = fast_fit$score_sd[j],
      mean_module_score =
        safe_mean(
          score[
            sample_base$component_eligible
          ]
        ),
      median_CoSR_norm_fixed_mask =
        safe_median(
          magnitude[eval_mag]
        ),
      q90_CoSR_norm_fixed_mask =
        safe_quantile(
          magnitude[eval_mag],
          0.90
        ),
      IQR_CoSR_norm_fixed_mask =
        safe_iqr(
          magnitude[eval_mag]
        ),
      q90_template_geometry_residual =
        safe_quantile(
          residual[eval_resid],
          0.90
        ),
      median_abs_template_geometry_residual =
        safe_median(
          abs(residual[eval_resid])
        ),
      fibrosis_continuum_spearman =
        safe_spearman(
          sample_base$fibrosis_percentile[
            continuum_ok
          ],
          magnitude[continuum_ok],
          minimum_n = 30L
        ),
      stringsAsFactors = FALSE
    )
  }

  bind_rows(result_list)
}

# ------------------------------------------------------------
# 14. Exact adapt sensitivity
# ------------------------------------------------------------
exact_adapt_section_list <- list()
exact_reproduction_list <- list()

if (!skip_exact_adapt) {
  cat(
    "\n[04A] Running exact spgwr adapt sensitivity for real programs...\n"
  )

  exact_sample_info <- sample_info_analysis

  for (ii in seq_len(nrow(exact_sample_info))) {
    info <- exact_sample_info[ii, , drop = FALSE]

    cat(
      "\n[04A] Sample:",
      info$sample,
      "\n"
    )

    sample_base <- load_sample_base(info)

    step02_file <- file.path(
      step02_sample_dir,
      paste0(
        info$sample_safe,
        "_program_CoSR_full.rds"
      )
    )

    if (!file.exists(step02_file)) {
      stop(
        "Missing step-02 RDS: ",
        step02_file
      )
    }

    step02 <- readRDS(step02_file)

    for (program_name in target_programs) {
      score_result <- compute_gene_set_score(
        sample_base$logcpm,
        program_gene_sets[[program_name]],
        min_genes = minimum_module_genes
      )

      score <- score_result$score

      for (adapt_value in adapt_sensitivity_values) {
        cat(
          "  Exact GWR:",
          program_name,
          "adapt=",
          adapt_value,
          "\n"
        )

        exact_fit <- run_exact_gwr_one_score(
          score = score,
          coords = sample_base$coords,
          adapt_value = adapt_value,
          transform_info =
            sample_base$transform_info,
          component_eligible =
            sample_base$component_eligible
        )

        if (is.null(exact_fit)) next

        reliable <- (
          sample_base$component_eligible &
            is.finite(exact_fit$localR2) &
            exact_fit$localR2 >=
              primary_localR2 &
            is.finite(
              exact_fit$magnitude_normalized
            )
        )

        exact_adapt_section_list[[
          length(exact_adapt_section_list) + 1L
        ]] <- data.frame(
          sample = info$sample,
          sample_safe = info$sample_safe,
          condition = info$condition,
          subject_alias = info$subject_alias,
          tissue_alias = info$tissue_alias,
          FS = info$FS,
          replicate = info$replicate,
          program = program_name,
          adapt_value = adapt_value,
          n_spots = nrow(sample_base$coords),
          n_reliable_spots = sum(reliable),
          fraction_reliable =
            sum(reliable) /
            nrow(sample_base$coords),
          median_CoSR_norm =
            safe_median(
              exact_fit$magnitude_normalized[
                reliable
              ]
            ),
          q90_CoSR_norm =
            safe_quantile(
              exact_fit$magnitude_normalized[
                reliable
              ],
              0.90
            ),
          median_localR2 =
            safe_median(
              exact_fit$localR2[
                reliable
              ]
            ),
          stringsAsFactors = FALSE
        )

        if (
          abs(adapt_value - main_adapt) <
            1e-12
        ) {
          step02_program <- step02[
            step02$program == program_name &
              abs(
                step02$adapt_value -
                  main_adapt
              ) < 1e-12,
            ,
            drop = FALSE
          ]

          stored <- transform_step02_program(
            step02_program = step02_program,
            coords = sample_base$coords,
            transform_info =
              sample_base$transform_info,
            component_eligible =
              sample_base$component_eligible
          )

          compare_ok <- (
            sample_base$component_eligible &
              is.finite(
                exact_fit$magnitude_normalized
              ) &
              is.finite(
                stored$magnitude_normalized
              )
          )

          exact_reproduction_list[[
            length(exact_reproduction_list) + 1L
          ]] <- data.frame(
            sample = info$sample,
            program = program_name,
            n_compared = sum(compare_ok),
            rho_exact_rerun_vs_step02 =
              safe_spearman(
                exact_fit$magnitude_normalized[
                  compare_ok
                ],
                stored$magnitude_normalized[
                  compare_ok
                ]
              ),
            q90_exact =
              safe_quantile(
                exact_fit$magnitude_normalized[
                  compare_ok
                ],
                0.90
              ),
            q90_step02 =
              safe_quantile(
                stored$magnitude_normalized[
                  compare_ok
                ],
                0.90
              ),
            stringsAsFactors = FALSE
          )
        }
      }
    }

    rm(sample_base, step02)
    invisible(gc())
  }
}

exact_adapt_section <- bind_rows(
  exact_adapt_section_list
)

exact_reproduction <- bind_rows(
  exact_reproduction_list
)

write.csv(
  exact_adapt_section,
  file.path(
    dir_tables,
    "exact_spgwr_adapt_sensitivity_by_section.csv"
  ),
  row.names = FALSE
)

write.csv(
  exact_reproduction,
  file.path(
    dir_tables,
    "exact_adapt_0p05_reproduction_of_step02.csv"
  ),
  row.names = FALSE
)

if (nrow(exact_adapt_section) > 0) {
  exact_adapt_unit <- exact_adapt_section %>%
    group_by(
      subject_alias,
      tissue_alias,
      FS,
      condition,
      program,
      adapt_value
    ) %>%
    summarise(
      n_sections = n(),
      fraction_reliable =
        safe_median(fraction_reliable),
      median_CoSR_norm =
        safe_median(median_CoSR_norm),
      q90_CoSR_norm =
        safe_median(q90_CoSR_norm),
      median_localR2 =
        safe_median(median_localR2),
      .groups = "drop"
    )

  adapt_compare_list <- list()

  adapt_metrics <- c(
    "fraction_reliable",
    "median_CoSR_norm",
    "q90_CoSR_norm",
    "median_localR2"
  )

  for (program_name in target_programs) {
    d_program <- exact_adapt_unit %>%
      filter(program == program_name)

    reference <- d_program %>%
      filter(
        abs(adapt_value - main_adapt) <
          1e-12
      )

    for (alternative_adapt in setdiff(
      adapt_sensitivity_values,
      main_adapt
    )) {
      alternative <- d_program %>%
        filter(
          abs(
            adapt_value -
              alternative_adapt
          ) < 1e-12
        )

      joined <- reference %>%
        inner_join(
          alternative,
          by = c(
            "subject_alias",
            "tissue_alias",
            "FS",
            "condition",
            "program"
          ),
          suffix = c(
            "_main",
            "_alternative"
          )
        )

      for (metric_name in adapt_metrics) {
        main_col <- paste0(
          metric_name,
          "_main"
        )

        alt_col <- paste0(
          metric_name,
          "_alternative"
        )

        adapt_compare_list[[
          length(adapt_compare_list) + 1L
        ]] <- data.frame(
          program = program_name,
          reference_adapt = main_adapt,
          alternative_adapt =
            alternative_adapt,
          metric = metric_name,
          n_biological_units =
            nrow(joined),
          spearman_across_units =
            safe_spearman(
              joined[[main_col]],
              joined[[alt_col]]
            ),
          median_absolute_difference =
            safe_median(
              abs(
                joined[[main_col]] -
                  joined[[alt_col]]
              )
            ),
          stringsAsFactors = FALSE
        )
      }
    }
  }

  exact_adapt_comparison <- bind_rows(
    adapt_compare_list
  )
} else {
  exact_adapt_unit <- data.frame()
  exact_adapt_comparison <- data.frame()
}

write.csv(
  exact_adapt_unit,
  file.path(
    dir_tables,
    "exact_spgwr_adapt_sensitivity_by_biological_unit.csv"
  ),
  row.names = FALSE
)

write.csv(
  exact_adapt_comparison,
  file.path(
    dir_tables,
    "exact_spgwr_adapt_stability_summary.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 15. Validate fast engine against stored step-02 fields
# ------------------------------------------------------------
cat(
  "\n[04B] Validating fast Gaussian engine against step 02...\n"
)

fast_validation_list <- list()
engine_diagnostic_list <- list()

validation_info <- sample_info_all %>%
  filter(sample_safe %in% validation_samples)

if (nrow(validation_info) == 0) {
  stop("No fast-engine validation samples were found.")
}

for (ii in seq_len(nrow(validation_info))) {
  info <- validation_info[ii, , drop = FALSE]

  cat(
    "\n[04B validation] Sample:",
    info$sample,
    "\n"
  )

  sample_base <- load_sample_base(info)

  engine <- build_fast_gaussian_engine(
    coords = sample_base$coords,
    transform_info =
      sample_base$transform_info,
    adapt_value = main_adapt
  )

  engine_diagnostic_list[[
    length(engine_diagnostic_list) + 1L
  ]] <- data.frame(
    sample = info$sample,
    n_spots = nrow(sample_base$coords),
    adapt_value = main_adapt,
    k_main = engine$k_main,
    k_support = engine$k_support,
    median_adaptive_bandwidth =
      safe_median(engine$bandwidth),
    median_outer_retained_weight =
      engine$retained_weight_fraction_lower_bound,
    coordinate_transform_R2_u =
      sample_base$transform_info$R2_u,
    coordinate_transform_R2_v =
      sample_base$transform_info$R2_v,
    stringsAsFactors = FALSE
  )

  real_score_matrix <- matrix(
    NA_real_,
    nrow = nrow(sample_base$coords),
    ncol = length(target_programs),
    dimnames = list(
      sample_base$coords$barcode,
      target_programs
    )
  )

  for (program_name in target_programs) {
    score_result <- compute_gene_set_score(
      sample_base$logcpm,
      program_gene_sets[[program_name]],
      min_genes = minimum_module_genes
    )

    real_score_matrix[, program_name] <-
      score_result$score
  }

  fast_fit <- fit_fast_local_plane(
    engine = engine,
    score_matrix = real_score_matrix,
    component_eligible =
      sample_base$component_eligible,
    compute_localR2 = FALSE
  )

  step02_file <- file.path(
    step02_sample_dir,
    paste0(
      info$sample_safe,
      "_program_CoSR_full.rds"
    )
  )

  step02 <- readRDS(step02_file)

  for (program_name in target_programs) {
    step02_program <- step02[
      step02$program == program_name &
        abs(
          step02$adapt_value -
            main_adapt
        ) < 1e-12,
      ,
      drop = FALSE
    ]

    stored <- transform_step02_program(
      step02_program = step02_program,
      coords = sample_base$coords,
      transform_info =
        sample_base$transform_info,
      component_eligible =
        sample_base$component_eligible
    )

    fast_magnitude <-
      fast_fit$magnitude_normalized[
        ,
        program_name
      ]

    compare_ok <- (
      sample_base$component_eligible &
        is.finite(fast_magnitude) &
        is.finite(
          stored$magnitude_normalized
        )
    )

    q90_fast <- safe_quantile(
      fast_magnitude[compare_ok],
      0.90
    )

    q90_step02 <- safe_quantile(
      stored$magnitude_normalized[
        compare_ok
      ],
      0.90
    )

    fast_validation_list[[
      length(fast_validation_list) + 1L
    ]] <- data.frame(
      sample = info$sample,
      program = program_name,
      n_compared = sum(compare_ok),
      spot_spearman =
        safe_spearman(
          fast_magnitude[compare_ok],
          stored$magnitude_normalized[
            compare_ok
          ]
        ),
      q90_fast = q90_fast,
      q90_step02 = q90_step02,
      q90_relative_error =
        safe_relative_error(
          q90_fast,
          q90_step02
        ),
      median_fast =
        safe_median(
          fast_magnitude[compare_ok]
        ),
      median_step02 =
        safe_median(
          stored$magnitude_normalized[
            compare_ok
          ]
        ),
      stringsAsFactors = FALSE
    )
  }

  rm(
    sample_base,
    engine,
    fast_fit,
    step02,
    real_score_matrix
  )

  invisible(gc())
}

fast_validation <- bind_rows(
  fast_validation_list
)

engine_diagnostics <- bind_rows(
  engine_diagnostic_list
)

write.csv(
  fast_validation,
  file.path(
    dir_tables,
    "fast_engine_validation_against_step02.csv"
  ),
  row.names = FALSE
)

write.csv(
  engine_diagnostics,
  file.path(
    dir_tables,
    "fast_engine_weight_support_diagnostics.csv"
  ),
  row.names = FALSE
)

validation_median_rho <-
  safe_median(
    fast_validation$spot_spearman
  )

validation_min_rho <-
  min(
    fast_validation$spot_spearman,
    na.rm = TRUE
  )

validation_median_q90_error <-
  safe_median(
    fast_validation$q90_relative_error
  )

validation_pass <- (
  is.finite(validation_median_rho) &&
    is.finite(validation_min_rho) &&
    is.finite(validation_median_q90_error) &&
    validation_median_rho >=
      validation_min_median_rho &&
    validation_min_rho >=
      validation_min_single_rho &&
    validation_median_q90_error <=
      validation_max_median_q90_relative_error
)

validation_summary <- data.frame(
  median_spot_spearman =
    validation_median_rho,
  minimum_spot_spearman =
    validation_min_rho,
  median_q90_relative_error =
    validation_median_q90_error,
  required_median_spot_spearman =
    validation_min_median_rho,
  required_minimum_spot_spearman =
    validation_min_single_rho,
  allowed_median_q90_relative_error =
    validation_max_median_q90_relative_error,
  validation_pass = validation_pass,
  stringsAsFactors = FALSE
)

write.csv(
  validation_summary,
  file.path(
    dir_tables,
    "fast_engine_validation_summary.csv"
  ),
  row.names = FALSE
)

print(fast_validation)
print(validation_summary)

if (!validation_pass) {
  stop(
    paste0(
      "Fast engine did not reproduce step-02 CoSR closely enough. ",
      "Null analysis was intentionally stopped. Inspect ",
      file.path(
        dir_tables,
        "fast_engine_validation_against_step02.csv"
      ),
      " and consider increasing support_multiplier."
    )
  )
}

if (skip_null) {
  cat(
    "\n[04] --skip-null requested. Exact adapt sensitivity and ",
    "fast-engine validation are complete.\n"
  )

  quit(
    save = "no",
    status = 0
  )
}

# ------------------------------------------------------------
# 16. Full matched-null section analysis
# ------------------------------------------------------------
cat(
  "\n[04B] Running matched-gene-set CoSR null analysis...\n"
)

section_null_metric_list <- list()
module_usage_list <- list()
main_engine_diag_list <- list()

for (ii in seq_len(nrow(sample_info_analysis))) {
  info <- sample_info_analysis[ii, , drop = FALSE]

  cat(
    "\n[04B null] Sample:",
    info$sample,
    "\n"
  )

  sample_base <- load_sample_base(info)

  engine <- build_fast_gaussian_engine(
    coords = sample_base$coords,
    transform_info =
      sample_base$transform_info,
    adapt_value = main_adapt
  )

  main_engine_diag_list[[
    length(main_engine_diag_list) + 1L
  ]] <- data.frame(
    sample = info$sample,
    sample_safe = info$sample_safe,
    condition = info$condition,
    subject_alias = info$subject_alias,
    tissue_alias = info$tissue_alias,
    FS = info$FS,
    replicate = info$replicate,
    n_spots = nrow(sample_base$coords),
    k_main = engine$k_main,
    k_support = engine$k_support,
    median_adaptive_bandwidth =
      safe_median(engine$bandwidth),
    median_outer_retained_weight =
      engine$retained_weight_fraction_lower_bound,
    stringsAsFactors = FALSE
  )

  for (program_name in target_programs) {
    cat(
      "  Program/null family:",
      program_name,
      "\n"
    )

    module_table <- module_sets[
      module_sets$program == program_name,
      ,
      drop = FALSE
    ]

    score_result <- compute_module_score_matrix(
      logcpm = sample_base$logcpm,
      module_gene_table = module_table
    )

    score_matrix <- score_result$scores

    usage <- score_result$usage

    usage$sample <- info$sample
    usage$sample_safe <- info$sample_safe
    usage$program <- program_name

    module_usage_list[[
      length(module_usage_list) + 1L
    ]] <- usage

    fast_fit <- fit_fast_local_plane(
      engine = engine,
      score_matrix = score_matrix,
      component_eligible =
        sample_base$component_eligible,
      compute_localR2 = FALSE
    )

    common_template <-
      sample_base$target_references[[
        program_name
      ]]$common_template

    residualized <-
      residualize_common_geometry(
        magnitude_matrix =
          fast_fit$magnitude_normalized,
        common_template = common_template,
        coords = sample_base$coords,
        component_eligible =
          sample_base$component_eligible
      )

    section_metrics <-
      summarize_module_fields(
        program_name = program_name,
        module_table = module_table,
        score_matrix = score_matrix,
        fast_fit = fast_fit,
        residualized = residualized,
        sample_base = sample_base,
        info_row = info
      )

    section_null_metric_list[[
      length(section_null_metric_list) + 1L
    ]] <- section_metrics

    rm(
      score_result,
      score_matrix,
      fast_fit,
      residualized,
      section_metrics
    )

    invisible(gc())
  }

  rm(sample_base, engine)
  invisible(gc())
}

section_null_metrics <- bind_rows(
  section_null_metric_list
)

module_usage <- bind_rows(
  module_usage_list
)

main_engine_diagnostics <- bind_rows(
  main_engine_diag_list
)

write.csv(
  section_null_metrics,
  file.path(
    dir_tables,
    "section_level_matched_module_CoSR_metrics.csv"
  ),
  row.names = FALSE
)

write.csv(
  module_usage,
  file.path(
    dir_tables,
    "section_level_matched_module_gene_usage.csv"
  ),
  row.names = FALSE
)

write.csv(
  main_engine_diagnostics,
  file.path(
    dir_tables,
    "main_null_fast_engine_diagnostics.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 17. Collapse technical replicates to biological units
# ------------------------------------------------------------
metric_columns <- c(
  "n_target_reliable_spots",
  "n_evaluable_magnitude_spots",
  "n_evaluable_residual_spots",
  "n_genes_requested",
  "score_sd",
  "mean_module_score",
  "median_CoSR_norm_fixed_mask",
  "q90_CoSR_norm_fixed_mask",
  "IQR_CoSR_norm_fixed_mask",
  "q90_template_geometry_residual",
  "median_abs_template_geometry_residual",
  "fibrosis_continuum_spearman"
)

biological_unit_metrics <-
  section_null_metrics %>%
  group_by(
    subject_alias,
    tissue_alias,
    FS,
    condition,
    program,
    program_role,
    module_id,
    null_index,
    is_real
  ) %>%
  summarise(
    n_sections = n(),
    across(
      all_of(metric_columns),
      safe_median
    ),
    .groups = "drop"
  )

write.csv(
  biological_unit_metrics,
  file.path(
    dir_tables,
    "biological_unit_matched_module_CoSR_metrics.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 18. Technical-replicate consistency for every module
# ------------------------------------------------------------
replicate_pair_table <-
  section_null_metrics %>%
  group_by(
    subject_alias,
    tissue_alias,
    FS,
    condition,
    program,
    module_id,
    null_index,
    is_real
  ) %>%
  filter(n() >= 2) %>%
  arrange(
    replicate,
    sample,
    .by_group = TRUE
  ) %>%
  summarise(
    sample_1 = sample[1],
    sample_2 = sample[2],
    q90_1 =
      q90_CoSR_norm_fixed_mask[1],
    q90_2 =
      q90_CoSR_norm_fixed_mask[2],
    residual_q90_1 =
      q90_template_geometry_residual[1],
    residual_q90_2 =
      q90_template_geometry_residual[2],
    continuum_1 =
      fibrosis_continuum_spearman[1],
    continuum_2 =
      fibrosis_continuum_spearman[2],
    .groups = "drop"
  )

write.csv(
  replicate_pair_table,
  file.path(
    dir_tables,
    "matched_module_technical_replicate_pairs.csv"
  ),
  row.names = FALSE
)

replicate_summary_list <- list()

for (program_name in target_programs) {
  program_modules <- unique(
    biological_unit_metrics$module_id[
      biological_unit_metrics$program ==
        program_name
    ]
  )

  for (module_id_value in program_modules) {
    d <- replicate_pair_table %>%
      filter(
        program == program_name,
        module_id == module_id_value
      )

    module_row <- module_sets %>%
      filter(
        program == program_name,
        module_id == module_id_value
      ) %>%
      slice(1)

    replicate_summary_list[[
      length(replicate_summary_list) + 1L
    ]] <- data.frame(
      program = program_name,
      module_id = module_id_value,
      null_index = module_row$null_index,
      is_real = module_row$is_real,
      n_replicate_groups = nrow(d),
      replicate_rho_q90 =
        safe_spearman(
          d$q90_1,
          d$q90_2,
          minimum_n = 4L
        ),
      replicate_rho_residual_q90 =
        safe_spearman(
          d$residual_q90_1,
          d$residual_q90_2,
          minimum_n = 4L
        ),
      replicate_rho_continuum =
        safe_spearman(
          d$continuum_1,
          d$continuum_2,
          minimum_n = 4L
        ),
      stringsAsFactors = FALSE
    )
  }
}

replicate_summary <- bind_rows(
  replicate_summary_list
)

write.csv(
  replicate_summary,
  file.path(
    dir_tables,
    "matched_module_technical_replicate_summary.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 19. Program-level real-versus-null statistics
# ------------------------------------------------------------
compute_module_statistics <- function(
    unit_metrics,
    replicate_metrics
) {
  program_names <- unique(
    unit_metrics$program
  )

  result_list <- list()

  for (program_name in program_names) {
    module_ids <- unique(
      unit_metrics$module_id[
        unit_metrics$program ==
          program_name
      ]
    )

    for (module_id_value in module_ids) {
      d <- unit_metrics %>%
        filter(
          program == program_name,
          module_id == module_id_value
        )

      module_info <- d[1, , drop = FALSE]

      d_hc <- d %>%
        filter(
          tolower(condition) == "control"
        )

      d_ipf <- d %>%
        filter(
          tolower(condition) == "ipf"
        )

      d_fs12 <- d_ipf %>%
        filter(FS %in% c(1, 2))

      d_fs3 <- d_ipf %>%
        filter(FS == 3)

      rep_row <- replicate_metrics %>%
        filter(
          program == program_name,
          module_id == module_id_value
        )

      if (nrow(rep_row) == 0) {
        rep_q90 <- NA_real_
        rep_resid <- NA_real_
        rep_continuum <- NA_real_
      } else {
        rep_q90 <-
          rep_row$replicate_rho_q90[1]

        rep_resid <-
          rep_row$replicate_rho_residual_q90[1]

        rep_continuum <-
          rep_row$replicate_rho_continuum[1]
      }

      result_list[[
        length(result_list) + 1L
      ]] <- data.frame(
        program = program_name,
        module_id = module_id_value,
        null_index = module_info$null_index,
        is_real = module_info$is_real,
        n_HC_units = nrow(d_hc),
        n_IPF_units = nrow(d_ipf),
        IPF_minus_HC_q90_CoSR =
          safe_median(
            d_ipf$q90_CoSR_norm_fixed_mask
          ) -
          safe_median(
            d_hc$q90_CoSR_norm_fixed_mask
          ),
        IPF_minus_HC_residual_q90 =
          safe_median(
            d_ipf$q90_template_geometry_residual
          ) -
          safe_median(
            d_hc$q90_template_geometry_residual
          ),
        IPF_median_fibrosis_continuum_rho =
          safe_median(
            d_ipf$fibrosis_continuum_spearman
          ),
        FS12_minus_FS3_continuum_rho =
          safe_median(
            d_fs12$fibrosis_continuum_spearman
          ) -
          safe_median(
            d_fs3$fibrosis_continuum_spearman
          ),
        IPF_IQR_q90_CoSR =
          safe_iqr(
            d_ipf$q90_CoSR_norm_fixed_mask
          ),
        replicate_rho_q90 = rep_q90,
        replicate_rho_residual_q90 =
          rep_resid,
        replicate_rho_continuum =
          rep_continuum,
        stringsAsFactors = FALSE
      )
    }
  }

  bind_rows(result_list)
}

module_statistics <- compute_module_statistics(
  unit_metrics = biological_unit_metrics,
  replicate_metrics = replicate_summary
)

write.csv(
  module_statistics,
  file.path(
    dir_tables,
    "real_and_null_program_level_statistics.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 20. Empirical null percentiles and p-values
# ------------------------------------------------------------
statistic_names <- c(
  "IPF_minus_HC_q90_CoSR",
  "IPF_minus_HC_residual_q90",
  "IPF_median_fibrosis_continuum_rho",
  "FS12_minus_FS3_continuum_rho",
  "IPF_IQR_q90_CoSR",
  "replicate_rho_q90",
  "replicate_rho_residual_q90",
  "replicate_rho_continuum"
)

empirical_list <- list()

for (program_name in target_programs) {
  d_program <- module_statistics %>%
    filter(program == program_name)

  real_row <- d_program %>%
    filter(is_real)

  null_rows <- d_program %>%
    filter(!is_real)

  if (nrow(real_row) != 1) {
    stop(
      "Expected one real module row for ",
      program_name
    )
  }

  for (statistic_name in statistic_names) {
    real_value <- real_row[[statistic_name]][1]

    null_values <- null_rows[[statistic_name]]
    null_values <- null_values[
      is.finite(null_values)
    ]

    if (
      !is.finite(real_value) ||
        length(null_values) == 0
    ) {
      empirical_percentile <- NA_real_
      p_upper <- NA_real_
      p_lower <- NA_real_
      p_two_sided <- NA_real_
      null_median <- NA_real_
      null_q05 <- NA_real_
      null_q95 <- NA_real_
    } else {
      empirical_percentile <-
        mean(null_values <= real_value)

      p_upper <- (
        1 +
          sum(null_values >= real_value)
      ) / (
        1 +
          length(null_values)
      )

      p_lower <- (
        1 +
          sum(null_values <= real_value)
      ) / (
        1 +
          length(null_values)
      )

      p_two_sided <- min(
        1,
        2 * min(
          p_upper,
          p_lower
        )
      )

      null_median <-
        safe_median(null_values)

      null_q05 <-
        safe_quantile(
          null_values,
          0.05
        )

      null_q95 <-
        safe_quantile(
          null_values,
          0.95
        )
    }

    empirical_list[[
      length(empirical_list) + 1L
    ]] <- data.frame(
      program = program_name,
      program_role = ifelse(
        program_name %in% primary_programs,
        "primary",
        "supporting_overlap_family"
      ),
      statistic = statistic_name,
      real_value = real_value,
      n_valid_nulls = length(null_values),
      null_median = null_median,
      null_q05 = null_q05,
      null_q95 = null_q95,
      empirical_percentile =
        empirical_percentile,
      empirical_p_upper = p_upper,
      empirical_p_lower = p_lower,
      empirical_p_two_sided =
        p_two_sided,
      exceeds_null_95 =
        is.finite(empirical_percentile) &&
        empirical_percentile >= 0.95,
      below_null_05 =
        is.finite(empirical_percentile) &&
        empirical_percentile <= 0.05,
      stringsAsFactors = FALSE
    )
  }
}

empirical_results <- bind_rows(
  empirical_list
)

write.csv(
  empirical_results,
  file.path(
    dir_tables,
    "real_program_empirical_null_results.csv"
  ),
  row.names = FALSE
)

program_evidence_summary <-
  empirical_results %>%
  group_by(
    program,
    program_role
  ) %>%
  summarise(
    n_statistics_with_valid_null =
      sum(is.finite(empirical_percentile)),
    n_statistics_above_null_95 =
      sum(
        empirical_percentile >= 0.95,
        na.rm = TRUE
      ),
    n_statistics_below_null_05 =
      sum(
        empirical_percentile <= 0.05,
        na.rm = TRUE
      ),
    best_empirical_percentile =
      ifelse(
        all(is.na(empirical_percentile)),
        NA_real_,
        max(
          empirical_percentile,
          na.rm = TRUE
        )
      ),
    minimum_two_sided_empirical_p =
      ifelse(
        all(is.na(empirical_p_two_sided)),
        NA_real_,
        min(
          empirical_p_two_sided,
          na.rm = TRUE
        )
      ),
    .groups = "drop"
  )

write.csv(
  program_evidence_summary,
  file.path(
    dir_tables,
    "program_specificity_evidence_summary.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 21. Plots
# ------------------------------------------------------------
if (nrow(empirical_results) > 0) {
  plot_empirical <- empirical_results %>%
    mutate(
      program = factor(
        program,
        levels = target_programs
      ),
      statistic = factor(
        statistic,
        levels = rev(statistic_names)
      )
    )

  p_percentile <- ggplot(
    plot_empirical,
    aes(
      x = program,
      y = statistic,
      fill = empirical_percentile
    )
  ) +
    geom_tile(
      color = "white",
      linewidth = 0.5
    ) +
    geom_text(
      aes(
        label = ifelse(
          is.finite(empirical_percentile),
          sprintf(
            "%.2f",
            empirical_percentile
          ),
          "NA"
        )
      ),
      size = 3.1
    ) +
    scale_fill_viridis_c(
      limits = c(0, 1),
      option = "viridis",
      name = "Real-program\nnull percentile",
      na.value = "grey85"
    ) +
    labs(
      title =
        "Matched-gene-set empirical specificity of CoSR phenotypes",
      subtitle =
        "Percentile of the real program within its matched random-module distribution",
      x = NULL,
      y = NULL
    ) +
    theme_classic(
      base_size = 11,
      base_family = "Arial"
    ) +
    theme(
      axis.text.x = element_text(
        angle = 30,
        hjust = 1
      ),
      plot.title = element_text(
        face = "bold"
      )
    )

  ggsave(
    file.path(
      dir_plots,
      "real_program_empirical_null_percentiles.png"
    ),
    p_percentile,
    width = 9.5,
    height = 6.7,
    dpi = 300,
    bg = "white"
  )
}

if (nrow(exact_adapt_comparison) > 0) {
  p_adapt <- exact_adapt_comparison %>%
    mutate(
      alternative_adapt = factor(
        alternative_adapt,
        levels = setdiff(
          adapt_sensitivity_values,
          main_adapt
        )
      )
    ) %>%
    ggplot(
      aes(
        x = metric,
        y = spearman_across_units,
        shape = alternative_adapt
      )
    ) +
    geom_hline(
      yintercept = 0.8,
      linetype = "dashed",
      color = "grey55"
    ) +
    geom_point(
      size = 2.4,
      position = position_dodge(
        width = 0.4
      )
    ) +
    facet_wrap(
      ~ program,
      ncol = 2
    ) +
    coord_cartesian(
      ylim = c(-1, 1)
    ) +
    labs(
      title =
        "Biological-unit stability around adapt = 0.05",
      x = NULL,
      y =
        "Spearman correlation with adapt = 0.05",
      shape = "Alternative adapt"
    ) +
    theme_classic(
      base_size = 10.5,
      base_family = "Arial"
    ) +
    theme(
      axis.text.x = element_text(
        angle = 35,
        hjust = 1
      ),
      strip.text = element_text(
        face = "bold"
      ),
      plot.title = element_text(
        face = "bold"
      )
    )

  ggsave(
    file.path(
      dir_plots,
      "exact_adapt_sensitivity_stability.png"
    ),
    p_adapt,
    width = 10,
    height = 7,
    dpi = 300,
    bg = "white"
  )
}

# ------------------------------------------------------------
# 22. Run manifest and completion
# ------------------------------------------------------------
run_manifest <- data.frame(
  parameter = c(
    "mode",
    "main_adapt",
    "adapt_sensitivity_values",
    "primary_localR2",
    "target_programs",
    "primary_programs",
    "n_null",
    "support_multiplier",
    "minimum_module_genes",
    "minimum_candidate_detected_spots",
    "minimum_candidate_sections",
    "validation_pass",
    "skip_exact_adapt",
    "skip_null"
  ),
  value = c(
    ifelse(
      quick_test,
      "quick_test",
      "full"
    ),
    as.character(main_adapt),
    paste(
      adapt_sensitivity_values,
      collapse = ";"
    ),
    as.character(primary_localR2),
    paste(
      target_programs,
      collapse = ";"
    ),
    paste(
      primary_programs,
      collapse = ";"
    ),
    as.character(n_null),
    as.character(support_multiplier),
    as.character(minimum_module_genes),
    as.character(
      minimum_candidate_detected_spots
    ),
    as.character(
      minimum_candidate_sections
    ),
    as.character(validation_pass),
    as.character(skip_exact_adapt),
    as.character(skip_null)
  ),
  stringsAsFactors = FALSE
)

write.csv(
  run_manifest,
  file.path(
    dir_tables,
    "run_manifest.csv"
  ),
  row.names = FALSE
)

cat("\n[04] Done.\n")
cat("Output root:", out_root, "\n")
cat(
  "Analysis samples:",
  nrow(sample_info_analysis),
  "\n"
)
cat(
  "Target programs:",
  length(target_programs),
  "\n"
)
cat(
  "Random modules per program:",
  n_null,
  "\n"
)
cat(
  "Section-level real/null rows:",
  nrow(section_null_metrics),
  "\n"
)
cat(
  "Biological-unit real/null rows:",
  nrow(biological_unit_metrics),
  "\n"
)

cat("\nMost important outputs:\n")
cat(
  "1) exact_spgwr_adapt_stability_summary.csv\n",
  "2) fast_engine_validation_summary.csv\n",
  "3) matched_random_gene_selection_summary.csv\n",
  "4) biological_unit_matched_module_CoSR_metrics.csv\n",
  "5) real_program_empirical_null_results.csv\n",
  "6) program_specificity_evidence_summary.csv\n",
  sep = ""
)
