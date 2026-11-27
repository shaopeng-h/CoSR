# ============================================================
# 03_lung_fibrosis_CoSR_pathological_remodeling_biology.R
#
# Main biological question:
#   Does CoSR capture pathological-program spatial remodeling states
#   that are distinct from program-expression burden in human lung
#   fibrosis?
#
# This stage uses the existing step-02 GWR outputs. It does NOT refit GWR.
#
# Core analyses:
#   1) Convert CoSR from section-standardized PCA axes to a common
#      Visium spot-spacing coordinate system.
#   2) Separate pathological burden (program score) from spatial
#      remodeling (normalized physical CoSR).
#   3) Build HC-referenced abnormal-CoSR thresholds without forcing
#      every section to contain an abnormal region.
#   4) Quantify abnormal remodeling area and its focal/contiguous
#      spatial organization.
#   5) Test stage-specific remodeling trajectories at biological-unit
#      level, accounting for technical replicates and subjects.
#   6) Evaluate load-adjusted CoSR and leave-one-subject-out incremental
#      value beyond expression burden.
#   7) Examine target-program remodeling along a continuous molecular
#      fibrosis background, without defining an artificial binary edge.
#   8) Quantify sensitivity to a shared cross-program spatial template.
#
# Not included here:
#   - STExplorer benchmark
#   - random matched-gene-set GWR nulls
#   - signed CoSR direction analysis
#
# Those require separate analyses and should only be added after the
# present CoSR remodeling phenotype is shown to be stable.
# ============================================================

source(file.path(Sys.getenv("COSR_CODE_ROOT", unset = getwd()), "analysis", "lung_workflow", "00_lung_fibrosis_config.R"))

check_required_packages(c(
  "ggplot2", "dplyr", "tibble", "png"
))

library(ggplot2)
library(dplyr)
library(tibble)

cat("\n[03] Lung-fibrosis CoSR pathological-remodeling biology starts...\n")

# ------------------------------------------------------------
# 1. Parameters and run mode
# ------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
quick_test <- "--quick-test" %in% args

set.seed(20260629)

main_adapt <- 0.05

localR2_cutoffs <- c(0.05, 0.10, 0.15, 0.20)
primary_localR2 <- 0.10

hc_reference_quantiles <- c(0.90, 0.95, 0.975)
primary_hc_quantile <- 0.95

continuum_bins <- 10L
minimum_reliable_spots <- 30L

n_bootstrap <- if (quick_test) 100L else 1000L

representative_samples <- c(
  "V19S23-092-A1",  # FS0
  "V10T31-015-B1",  # FS1
  "V10T03-281-B1",  # FS2
  "V10T03-280-D1"   # FS3
)

main_programs <- c(
  "ECM",
  "Myofibroblast",
  "Epithelial_stress",
  "SenMayo"
)

continuum_programs <- c(
  "ECM",
  "Myofibroblast",
  "Epithelial_stress",
  "SenMayo",
  "AT2",
  "Macrophage",
  "Endothelial"
)

cat("Mode:", ifelse(quick_test, "QUICK TEST", "FULL"), "\n")
cat("Main adapt:", main_adapt, "\n")
cat("Primary localR2 cutoff:", primary_localR2, "\n")
cat("HC reference quantile:", primary_hc_quantile, "\n")
cat("Bootstrap replicates:", n_bootstrap, "\n")

# ------------------------------------------------------------
# 2. Paths
# ------------------------------------------------------------
input_by_sample <- file.path(
  results_root,
  "02_pathological_program_CoSR_v2",
  "tables_by_sample"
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

gene_set_file <- file.path(
  results_root,
  "02_pathological_program_CoSR_v2",
  "tables",
  "program_gene_sets_v1.csv"
)

out_root <- file.path(
  results_root,
  ifelse(
    quick_test,
    "03_CoSR_pathological_remodeling_biology_TEST",
    "03_CoSR_pathological_remodeling_biology"
  )
)

dir_tables <- file.path(out_root, "tables")
dir_plots <- file.path(out_root, "plots")
dir_maps <- file.path(out_root, "HE_maps")
dir_spot_rds <- file.path(out_root, "spot_metrics_by_sample")

dir.create(dir_tables, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_plots, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_maps, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_spot_rds, recursive = TRUE, showWarnings = FALSE)

required_files <- c(
  preproc_summary_file,
  metadata_copy_file,
  gene_set_file
)

if (!all(file.exists(required_files))) {
  stop(
    "Missing required files:\n",
    paste(required_files[!file.exists(required_files)], collapse = "\n")
  )
}

# ------------------------------------------------------------
# 3. Safe utility functions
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

safe_spearman <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 6) return(NA_real_)
  if (sd(x[ok]) < 1e-12 || sd(y[ok]) < 1e-12) {
    return(NA_real_)
  }
  suppressWarnings(
    cor(x[ok], y[ok], method = "spearman")
  )
}

safe_ratio <- function(a, b) {
  if (!is.finite(a) || !is.finite(b) || abs(b) < 1e-12) {
    return(NA_real_)
  }
  a / b
}

robust_z <- function(x) {
  out <- rep(NA_real_, length(x))
  ok <- is.finite(x)

  if (sum(ok) < 3) return(out)

  center <- median(x[ok])
  scale_value <- mad(x[ok], center = center, constant = 1.4826)

  if (!is.finite(scale_value) || scale_value < 1e-12) {
    scale_value <- sd(x[ok])
  }

  if (!is.finite(scale_value) || scale_value < 1e-12) {
    out[ok] <- 0
  } else {
    out[ok] <- (x[ok] - center) / scale_value
  }

  out
}

safe_numeric_median <- function(x) {
  if (all(is.na(x))) return(NA_real_)
  median(x, na.rm = TRUE)
}

safe_numeric_q25 <- function(x) {
  if (all(is.na(x))) return(NA_real_)
  as.numeric(quantile(x, 0.25, na.rm = TRUE, names = FALSE))
}

safe_numeric_q75 <- function(x) {
  if (all(is.na(x))) return(NA_real_)
  as.numeric(quantile(x, 0.75, na.rm = TRUE, names = FALSE))
}

# ------------------------------------------------------------
# 4. Exact Visium graph
#
# Array-coordinate neighbors:
#   same row: col +/- 2
#   adjacent row: col +/- 1
# ------------------------------------------------------------
build_visium_graph <- function(array_row, array_col) {
  row_i <- as.integer(round(array_row))
  col_i <- as.integer(round(array_col))
  n <- length(row_i)

  if (n == 0) stop("Cannot build a graph with zero spots.")

  keys <- paste(row_i, col_i, sep = ":")
  if (anyDuplicated(keys)) {
    stop("Duplicated array_row/array_col coordinates detected.")
  }

  id_by_key <- setNames(seq_len(n), keys)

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

    neigh <- unname(id_by_key[candidate_keys])
    neigh <- neigh[!is.na(neigh)]
    adjacency[[i]] <- unique(as.integer(neigh))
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

      new_nodes <- neigh[component_id[neigh] == 0L]
      if (length(new_nodes) == 0) next

      component_id[new_nodes] <- current_component
      queue[(tail + 1L):(tail + length(new_nodes))] <- new_nodes
      tail <- tail + length(new_nodes)
    }
  }

  component_sizes <- tabulate(
    component_id,
    nbins = max(component_id)
  )

  list(
    adjacency = adjacency,
    component_id = component_id,
    component_size = component_sizes[component_id],
    n_components = max(component_id)
  )
}

active_component_summary <- function(active_mask, graph) {
  active_mask <- as.logical(active_mask)
  active_mask[is.na(active_mask)] <- FALSE

  active_idx <- which(active_mask)
  n_active <- length(active_idx)

  if (n_active == 0) {
    return(data.frame(
      n_active_components = 0L,
      largest_active_component = 0L,
      median_active_component = 0,
      mean_active_component = 0,
      largest_component_share = NA_real_,
      active_components_per_1000_spots = 0,
      stringsAsFactors = FALSE
    ))
  }

  visited <- rep(FALSE, length(active_mask))
  component_sizes <- integer(0)

  for (start in active_idx) {
    if (visited[start]) next

    queue <- integer(n_active)
    head <- 1L
    tail <- 1L
    queue[tail] <- start
    visited[start] <- TRUE
    size_now <- 0L

    while (head <= tail) {
      v <- queue[head]
      head <- head + 1L
      size_now <- size_now + 1L

      neigh <- graph$adjacency[[v]]
      neigh <- neigh[active_mask[neigh] & !visited[neigh]]

      if (length(neigh) == 0) next

      visited[neigh] <- TRUE
      queue[(tail + 1L):(tail + length(neigh))] <- neigh
      tail <- tail + length(neigh)
    }

    component_sizes <- c(component_sizes, size_now)
  }

  data.frame(
    n_active_components = length(component_sizes),
    largest_active_component = max(component_sizes),
    median_active_component = median(component_sizes),
    mean_active_component = mean(component_sizes),
    largest_component_share =
      max(component_sizes) / sum(component_sizes),
    active_components_per_1000_spots =
      length(component_sizes) / length(active_mask) * 1000,
    stringsAsFactors = FALSE
  )
}

# ------------------------------------------------------------
# 5. Coordinate transformation
#
# Step 02 estimated slopes in section-standardized PCA coordinates:
#   score ~ CoSRu * u_tissue + CoSRv * v_tissue
#
# To compare sections, transform those slopes to a common Visium
# hex-grid coordinate system where adjacent spots are one unit apart:
#   x_spot = array_col / 2
#   y_spot = -array_row * sqrt(3) / 2
#
# If [u,v]^T = M [x_spot,y_spot]^T + c, then:
#   gradient_spot = M^T * [CoSRu,CoSRv]^T
#
# CoSR_norm_spot divides the physical gradient magnitude by the
# section-specific SD of program score:
#   score-SD change per one adjacent-spot distance.
# ------------------------------------------------------------
transform_program_cosr <- function(df_prog) {
  needed <- c(
    "barcode", "program_score", "CoSRu", "CoSRv", "localR2",
    "u_tissue", "v_tissue", "array_row", "array_col"
  )

  if (!all(needed %in% colnames(df_prog))) {
    stop(
      "Step-02 RDS is missing columns: ",
      paste(setdiff(needed, colnames(df_prog)), collapse = ", ")
    )
  }

  df_prog$x_spot <- df_prog$array_col / 2
  df_prog$y_spot <- -df_prog$array_row * sqrt(3) / 2

  coord_ok <- with(
    df_prog,
    is.finite(u_tissue) &
      is.finite(v_tissue) &
      is.finite(x_spot) &
      is.finite(y_spot)
  )

  if (sum(coord_ok) < 30) {
    stop("Too few spots for coordinate transformation.")
  }

  fit_u <- lm(
    u_tissue ~ x_spot + y_spot,
    data = df_prog[coord_ok, , drop = FALSE]
  )

  fit_v <- lm(
    v_tissue ~ x_spot + y_spot,
    data = df_prog[coord_ok, , drop = FALSE]
  )

  cu <- coef(fit_u)
  cv <- coef(fit_v)

  M <- rbind(
    c(cu[["x_spot"]], cu[["y_spot"]]),
    c(cv[["x_spot"]], cv[["y_spot"]])
  )

  df_prog$CoSR_x_spot <-
    M[1, 1] * df_prog$CoSRu +
    M[2, 1] * df_prog$CoSRv

  df_prog$CoSR_y_spot <-
    M[1, 2] * df_prog$CoSRu +
    M[2, 2] * df_prog$CoSRv

  df_prog$CoSR_magnitude_spot <- sqrt(
    df_prog$CoSR_x_spot^2 +
      df_prog$CoSR_y_spot^2
  )

  score_sd <- safe_sd(df_prog$program_score)

  if (!is.finite(score_sd) || score_sd < 1e-12) {
    df_prog$CoSR_norm_spot <- NA_real_
  } else {
    df_prog$CoSR_norm_spot <-
      df_prog$CoSR_magnitude_spot / score_sd
  }

  df_prog$CoSR_norm_z_within <-
    robust_z(df_prog$CoSR_norm_spot)

  transform_qc <- data.frame(
    program = unique(df_prog$program)[1],
    score_sd = score_sd,
    coordinate_transform_R2_u = summary(fit_u)$r.squared,
    coordinate_transform_R2_v = summary(fit_v)$r.squared,
    M_u_x = M[1, 1],
    M_u_y = M[1, 2],
    M_v_x = M[2, 1],
    M_v_y = M[2, 2],
    stringsAsFactors = FALSE
  )

  list(
    data = df_prog,
    transform_qc = transform_qc
  )
}

process_one_sample <- function(rds_file, info_row) {
  df_all <- readRDS(rds_file)
  df_all <- df_all[
    is.finite(df_all$adapt_value) &
      abs(df_all$adapt_value - main_adapt) < 1e-12,
    ,
    drop = FALSE
  ]

  if (nrow(df_all) == 0) {
    stop("No rows at adapt=", main_adapt, " in ", rds_file)
  }

  programs <- sort(unique(as.character(df_all$program)))
  processed_list <- vector("list", length(programs))
  transform_qc_list <- vector("list", length(programs))

  for (j in seq_along(programs)) {
    prog <- programs[j]
    d <- df_all[df_all$program == prog, , drop = FALSE]

    transformed <- transform_program_cosr(d)
    processed_list[[j]] <- transformed$data
    transform_qc_list[[j]] <- transformed$transform_qc
  }

  # Exact barcode membership is expected across programs. Enforce the
  # same barcode order before any graph- or template-based calculation.
  reference_barcodes <- processed_list[[1]]$barcode

  for (j in seq_along(processed_list)) {
    if (!setequal(reference_barcodes, processed_list[[j]]$barcode)) {
      stop(
        "Programs do not contain the same barcodes in sample ",
        info_row$sample
      )
    }

    reorder_idx <- match(
      reference_barcodes,
      processed_list[[j]]$barcode
    )

    processed_list[[j]] <-
      processed_list[[j]][reorder_idx, , drop = FALSE]

    stopifnot(identical(
      as.character(processed_list[[j]]$barcode),
      as.character(reference_barcodes)
    ))
  }

  # Shared spatial-template sensitivity control. For each program, use
  # the median robust-z CoSR of all OTHER programs at the same spot.
  # Excluding the target program avoids self-inflating the template.
  z_matrix <- do.call(
    cbind,
    lapply(
      processed_list,
      function(x) x$CoSR_norm_z_within
    )
  )

  for (j in seq_along(processed_list)) {
    other_cols <- setdiff(seq_along(processed_list), j)

    if (length(other_cols) == 0) {
      template_j <- rep(NA_real_, nrow(z_matrix))
    } else if (length(other_cols) == 1) {
      template_j <- z_matrix[, other_cols]
    } else {
      template_j <- apply(
        z_matrix[, other_cols, drop = FALSE],
        1,
        safe_median
      )
    }

    processed_list[[j]]$common_CoSR_template <-
      as.numeric(template_j)

    processed_list[[j]]$program_specific_CoSR <-
      processed_list[[j]]$CoSR_norm_z_within -
      processed_list[[j]]$common_CoSR_template
  }

  processed <- bind_rows(processed_list)

  # Build the Visium graph once using one row per barcode.
  reference_df <- processed_list[[1]]
  graph <- build_visium_graph(
    reference_df$array_row,
    reference_df$array_col
  )

  # Small disconnected components cannot contain the adaptive GWR
  # neighborhood used in step 02. Exclude them from biological summaries.
  minimum_component_size <-
    ceiling(main_adapt * nrow(reference_df)) + 1L

  eligible_reference <-
    graph$component_size >= minimum_component_size

  eligibility_df <- data.frame(
    barcode = reference_df$barcode,
    tissue_component_id = graph$component_id,
    tissue_component_size = graph$component_size,
    component_eligible = eligible_reference,
    stringsAsFactors = FALSE
  )

  processed <- processed %>%
    left_join(eligibility_df, by = "barcode")

  transform_qc <- bind_rows(transform_qc_list) %>%
    mutate(
      sample = info_row$sample,
      sample_safe = info_row$sample_safe,
      condition = info_row$condition,
      subject_alias = info_row$subject_alias,
      tissue_alias = info_row$tissue_alias,
      FS = info_row$FS,
      replicate = info_row$replicate
    )

  component_table <- data.frame(
    sample = info_row$sample,
    sample_safe = info_row$sample_safe,
    condition = info_row$condition,
    subject_alias = info_row$subject_alias,
    tissue_alias = info_row$tissue_alias,
    FS = info_row$FS,
    replicate = info_row$replicate,
    component_id = seq_len(graph$n_components),
    component_size = tabulate(
      graph$component_id,
      nbins = graph$n_components
    ),
    minimum_component_size = minimum_component_size,
    stringsAsFactors = FALSE
  )

  component_table$component_eligible <-
    component_table$component_size >=
      component_table$minimum_component_size

  list(
    data = processed,
    graph = graph,
    transform_qc = transform_qc,
    component_qc = component_table
  )
}

# ------------------------------------------------------------
# 6. Metadata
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
  left_join(metadata_use, by = "sample")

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
    filter(sample_safe %in% representative_samples)
}

if (nrow(sample_info_analysis) == 0) {
  stop("No analysis samples were selected.")
}

gene_sets <- read.csv(
  gene_set_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

write.csv(
  sample_info_analysis,
  file.path(dir_tables, "analysis_sample_manifest.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------
# 7. First pass: HC-referenced abnormal-CoSR thresholds
#
# Threshold construction:
#   section quantile
#     -> median across technical sections from the same biological unit
#     -> median across HC biological units
#
# This avoids weighting one HC tissue more heavily merely because it
# has multiple sections or more spots.
# ------------------------------------------------------------
cat("\n[03] Building HC-referenced CoSR thresholds...\n")

hc_info <- sample_info_all %>%
  filter(tolower(condition) == "control", FS == 0)

if (nrow(hc_info) == 0) {
  stop("No HC/FS0 samples are available for threshold calibration.")
}

hc_section_threshold_list <- list()
hc_transform_qc_list <- list()
hc_component_qc_list <- list()

for (ii in seq_len(nrow(hc_info))) {
  info <- hc_info[ii, , drop = FALSE]

  rds_file <- file.path(
    input_by_sample,
    paste0(info$sample_safe, "_program_CoSR_full.rds")
  )

  if (!file.exists(rds_file)) {
    warning("Missing HC RDS: ", rds_file)
    next
  }

  cat("  HC calibration:", info$sample, "\n")

  sample_obj <- process_one_sample(rds_file, info)
  d <- sample_obj$data

  hc_transform_qc_list[[length(hc_transform_qc_list) + 1L]] <-
    sample_obj$transform_qc

  hc_component_qc_list[[length(hc_component_qc_list) + 1L]] <-
    sample_obj$component_qc

  programs <- sort(unique(d$program))

  for (prog in programs) {
    dp <- d[d$program == prog, , drop = FALSE]

    for (r2_cut in localR2_cutoffs) {
      valid <- with(
        dp,
        component_eligible &
          is.finite(CoSR_norm_spot) &
          is.finite(localR2) &
          localR2 >= r2_cut
      )

      for (q in hc_reference_quantiles) {
        hc_section_threshold_list[[
          length(hc_section_threshold_list) + 1L
        ]] <- data.frame(
          sample = info$sample,
          sample_safe = info$sample_safe,
          subject_alias = info$subject_alias,
          tissue_alias = info$tissue_alias,
          FS = info$FS,
          replicate = info$replicate,
          program = prog,
          localR2_cutoff = r2_cut,
          hc_quantile = q,
          n_valid_spots = sum(valid),
          section_threshold =
            safe_quantile(dp$CoSR_norm_spot[valid], q),
          stringsAsFactors = FALSE
        )
      }
    }
  }

  rm(sample_obj, d)
  invisible(gc())
}

hc_section_thresholds <- bind_rows(hc_section_threshold_list)

if (nrow(hc_section_thresholds) == 0) {
  stop("HC threshold calibration produced no results.")
}

hc_unit_thresholds <- hc_section_thresholds %>%
  group_by(
    subject_alias,
    tissue_alias,
    FS,
    program,
    localR2_cutoff,
    hc_quantile
  ) %>%
  summarise(
    n_sections = n(),
    unit_threshold =
      safe_numeric_median(section_threshold),
    .groups = "drop"
  )

hc_reference_thresholds <- hc_unit_thresholds %>%
  group_by(
    program,
    localR2_cutoff,
    hc_quantile
  ) %>%
  summarise(
    n_HC_units = n(),
    threshold_value =
      safe_numeric_median(unit_threshold),
    min_unit_threshold =
      ifelse(
        all(is.na(unit_threshold)),
        NA_real_,
        min(unit_threshold, na.rm = TRUE)
      ),
    max_unit_threshold =
      ifelse(
        all(is.na(unit_threshold)),
        NA_real_,
        max(unit_threshold, na.rm = TRUE)
      ),
    .groups = "drop"
  )

write.csv(
  hc_section_thresholds,
  file.path(dir_tables, "HC_section_CoSR_reference_quantiles.csv"),
  row.names = FALSE
)

write.csv(
  hc_unit_thresholds,
  file.path(dir_tables, "HC_biological_unit_CoSR_reference_quantiles.csv"),
  row.names = FALSE
)

write.csv(
  hc_reference_thresholds,
  file.path(dir_tables, "HC_reference_thresholds_by_program.csv"),
  row.names = FALSE
)

cat("\nPrimary HC thresholds:\n")
print(
  hc_reference_thresholds %>%
    filter(
      abs(localR2_cutoff - primary_localR2) < 1e-12,
      abs(hc_quantile - primary_hc_quantile) < 1e-12
    )
)

get_hc_threshold <- function(program_name, r2_cut, q_value) {
  x <- hc_reference_thresholds %>%
    filter(
      program == program_name,
      abs(localR2_cutoff - r2_cut) < 1e-12,
      abs(hc_quantile - q_value) < 1e-12
    )

  if (nrow(x) != 1) return(NA_real_)
  x$threshold_value[1]
}

# ------------------------------------------------------------
# 8. Plot helpers
# ------------------------------------------------------------
read_sample_lowres <- function(info_row) {
  lowres_img_file <- file.path(
    info_row$spatial_dir[1],
    "tissue_lowres_image.png"
  )

  if (!file.exists(lowres_img_file)) return(NULL)

  img <- png::readPNG(lowres_img_file)

  list(
    img = img,
    img_h = dim(img)[1],
    img_w = dim(img)[2]
  )
}

plot_he_remodeling <- function(
    df,
    he,
    title,
    file_path,
    active_threshold
) {
  if (is.null(he)) return(NULL)

  d <- add_plot_xy(df, he$img_h)

  reliable <- with(
    d,
    component_eligible &
      is.finite(CoSR_norm_spot) &
      is.finite(localR2) &
      localR2 >= primary_localR2
  )

  d_reliable <- d[reliable, , drop = FALSE]
  d_active <- d[
    reliable &
      is.finite(active_threshold) &
      d$CoSR_norm_spot > active_threshold,
    ,
    drop = FALSE
  ]

  p <- ggplot() +
    annotation_raster(
      he$img,
      xmin = 0,
      xmax = he$img_w,
      ymin = 0,
      ymax = he$img_h
    ) +
    geom_point(
      data = d,
      aes(x = plot_x, y = plot_y),
      color = "grey78",
      size = 0.52,
      alpha = 0.35
    ) +
    geom_point(
      data = d_reliable,
      aes(
        x = plot_x,
        y = plot_y,
        color = CoSR_norm_spot
      ),
      size = 0.74,
      alpha = 0.88
    ) +
    geom_point(
      data = d_active,
      aes(x = plot_x, y = plot_y),
      shape = 21,
      fill = NA,
      color = "#00FFFF",
      stroke = 0.42,
      size = 1.12
    ) +
    coord_fixed(
      xlim = c(0, he$img_w),
      ylim = c(0, he$img_h),
      expand = FALSE
    ) +
    scale_color_viridis_c(
      option = "magma",
      name = "Normalized\nphysical CoSR",
      na.value = "grey80"
    ) +
    labs(
      title = title,
      subtitle = paste0(
        "Colored: localR2 >= ",
        primary_localR2,
        "; cyan: above HC ",
        primary_hc_quantile * 100,
        "% reference"
      )
    ) +
    theme_void(base_size = 11, base_family = "Arial") +
    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold"
      ),
      plot.subtitle = element_text(
        hjust = 0.5,
        size = 8.5
      )
    )

  ggsave(
    file_path,
    p,
    width = 6.7,
    height = 6.0,
    dpi = 300,
    bg = "white"
  )
}

# ------------------------------------------------------------
# 9. Main pass: section-level remodeling phenotypes
# ------------------------------------------------------------
cat("\n[03] Calculating section-level remodeling phenotypes...\n")

section_sensitivity_list <- list()
active_threshold_sensitivity_list <- list()
transform_qc_list <- hc_transform_qc_list
component_qc_list <- hc_component_qc_list
shared_template_list <- list()
continuum_section_list <- list()

for (ii in seq_len(nrow(sample_info_analysis))) {
  info <- sample_info_analysis[ii, , drop = FALSE]
  sample_id <- info$sample
  sample_safe_value <- info$sample_safe

  cat("\n[03] Sample:", sample_id, "\n")

  rds_file <- file.path(
    input_by_sample,
    paste0(sample_safe_value, "_program_CoSR_full.rds")
  )

  if (!file.exists(rds_file)) {
    warning("Missing step-02 RDS, skipped: ", rds_file)
    next
  }

  sample_obj <- process_one_sample(rds_file, info)
  d <- sample_obj$data
  graph <- sample_obj$graph

  transform_qc_list[[length(transform_qc_list) + 1L]] <-
    sample_obj$transform_qc

  component_qc_list[[length(component_qc_list) + 1L]] <-
    sample_obj$component_qc

  programs <- sort(unique(as.character(d$program)))
  he <- read_sample_lowres(info)

  sample_spot_output_list <- list()

  for (prog in programs) {
    dp <- d[d$program == prog, , drop = FALSE]

    if (nrow(dp) == 0) next

    # Shared-template sensitivity metrics
    template_valid <- with(
      dp,
      component_eligible &
        is.finite(CoSR_norm_z_within) &
        is.finite(common_CoSR_template) &
        is.finite(program_specific_CoSR) &
        is.finite(localR2) &
        localR2 >= primary_localR2
    )

    shared_template_list[[
      length(shared_template_list) + 1L
    ]] <- data.frame(
      sample = sample_id,
      sample_safe = sample_safe_value,
      condition = info$condition,
      subject_alias = info$subject_alias,
      tissue_alias = info$tissue_alias,
      FS = info$FS,
      replicate = info$replicate,
      program = prog,
      n_template_valid = sum(template_valid),
      shared_template_rho =
        safe_spearman(
          dp$CoSR_norm_z_within[template_valid],
          dp$common_CoSR_template[template_valid]
        ),
      median_program_specific_CoSR =
        safe_median(
          dp$program_specific_CoSR[template_valid]
        ),
      q90_program_specific_CoSR =
        safe_quantile(
          dp$program_specific_CoSR[template_valid],
          0.90
        ),
      median_abs_program_specific_CoSR =
        safe_median(
          abs(dp$program_specific_CoSR[template_valid])
        ),
      fraction_program_specific_gt1 =
        ifelse(
          sum(template_valid) > 0,
          mean(
            dp$program_specific_CoSR[template_valid] > 1
          ),
          NA_real_
        ),
      stringsAsFactors = FALSE
    )

    for (r2_cut in localR2_cutoffs) {
      valid <- with(
        dp,
        component_eligible &
          is.finite(program_score) &
          is.finite(CoSR_norm_spot) &
          is.finite(localR2) &
          localR2 >= r2_cut
      )

      threshold_primary <- get_hc_threshold(
        prog,
        r2_cut,
        primary_hc_quantile
      )

      active <- (
        valid &
          is.finite(threshold_primary) &
          dp$CoSR_norm_spot > threshold_primary
      )

      component_metrics <- active_component_summary(
        active_mask = active,
        graph = graph
      )

      section_sensitivity_list[[
        length(section_sensitivity_list) + 1L
      ]] <- data.frame(
        sample = sample_id,
        sample_safe = sample_safe_value,
        condition = info$condition,
        subject_alias = info$subject_alias,
        tissue_alias = info$tissue_alias,
        FS = info$FS,
        replicate = info$replicate,
        program = prog,
        adapt_value = main_adapt,
        localR2_cutoff = r2_cut,
        n_total_spots = nrow(dp),
        n_component_eligible =
          sum(dp$component_eligible, na.rm = TRUE),
        n_reliable_spots = sum(valid),
        fraction_reliable_all_spots =
          sum(valid) / nrow(dp),
        fraction_reliable_eligible_spots =
          ifelse(
            sum(dp$component_eligible, na.rm = TRUE) > 0,
            sum(valid) /
              sum(dp$component_eligible, na.rm = TRUE),
            NA_real_
          ),
        mean_program_score =
          safe_mean(
            dp$program_score[
              dp$component_eligible &
                is.finite(dp$program_score)
            ]
          ),
        median_program_score =
          safe_median(
            dp$program_score[
              dp$component_eligible &
                is.finite(dp$program_score)
            ]
          ),
        q90_program_score =
          safe_quantile(
            dp$program_score[
              dp$component_eligible &
                is.finite(dp$program_score)
            ],
            0.90
          ),
        sd_program_score =
          safe_sd(
            dp$program_score[
              dp$component_eligible &
                is.finite(dp$program_score)
            ]
          ),
        median_CoSR_norm_reliable =
          safe_median(dp$CoSR_norm_spot[valid]),
        q90_CoSR_norm_reliable =
          safe_quantile(dp$CoSR_norm_spot[valid], 0.90),
        IQR_CoSR_norm_reliable =
          safe_iqr(dp$CoSR_norm_spot[valid]),
        median_localR2_reliable =
          safe_median(dp$localR2[valid]),
        cor_score_CoSR_norm_reliable =
          safe_spearman(
            dp$program_score[valid],
            dp$CoSR_norm_spot[valid]
          ),
        hc_reference_quantile =
          primary_hc_quantile,
        hc_active_threshold =
          threshold_primary,
        n_active_spots = sum(active),
        fraction_active_all_spots =
          sum(active) / nrow(dp),
        fraction_active_eligible_spots =
          ifelse(
            sum(dp$component_eligible, na.rm = TRUE) > 0,
            sum(active) /
              sum(dp$component_eligible, na.rm = TRUE),
            NA_real_
          ),
        fraction_active_among_reliable =
          ifelse(
            sum(valid) > 0,
            sum(active) / sum(valid),
            NA_real_
          ),
        n_active_components =
          component_metrics$n_active_components,
        largest_active_component =
          component_metrics$largest_active_component,
        median_active_component =
          component_metrics$median_active_component,
        mean_active_component =
          component_metrics$mean_active_component,
        largest_component_share =
          component_metrics$largest_component_share,
        active_components_per_1000_spots =
          component_metrics$active_components_per_1000_spots,
        sufficient_reliable_spots =
          sum(valid) >= minimum_reliable_spots,
        stringsAsFactors = FALSE
      )
    }

    # HC-threshold sensitivity at the primary localR2 cutoff.
    valid_primary <- with(
      dp,
      component_eligible &
        is.finite(program_score) &
        is.finite(CoSR_norm_spot) &
        is.finite(localR2) &
        localR2 >= primary_localR2
    )

    for (q in hc_reference_quantiles) {
      threshold_q <- get_hc_threshold(
        prog,
        primary_localR2,
        q
      )

      active_q <- (
        valid_primary &
          is.finite(threshold_q) &
          dp$CoSR_norm_spot > threshold_q
      )

      active_threshold_sensitivity_list[[
        length(active_threshold_sensitivity_list) + 1L
      ]] <- data.frame(
        sample = sample_id,
        sample_safe = sample_safe_value,
        condition = info$condition,
        subject_alias = info$subject_alias,
        tissue_alias = info$tissue_alias,
        FS = info$FS,
        replicate = info$replicate,
        program = prog,
        localR2_cutoff = primary_localR2,
        hc_quantile = q,
        hc_active_threshold = threshold_q,
        n_reliable_spots = sum(valid_primary),
        n_active_spots = sum(active_q),
        fraction_active_all_spots =
          sum(active_q) / nrow(dp),
        fraction_active_among_reliable =
          ifelse(
            sum(valid_primary) > 0,
            sum(active_q) / sum(valid_primary),
            NA_real_
          ),
        stringsAsFactors = FALSE
      )
    }

    # Save spot-level data required for later comparison/direction work.
    threshold_primary_main <- get_hc_threshold(
      prog,
      primary_localR2,
      primary_hc_quantile
    )

    dp$reliable_primary <- with(
      dp,
      component_eligible &
        is.finite(CoSR_norm_spot) &
        is.finite(localR2) &
        localR2 >= primary_localR2
    )

    dp$active_primary <- (
      dp$reliable_primary &
        is.finite(threshold_primary_main) &
        dp$CoSR_norm_spot > threshold_primary_main
    )

    keep_cols <- intersect(
      c(
        "sample", "barcode", "program", "adapt_value",
        "program_score", "CoSRu", "CoSRv",
        "CoSR_magnitude", "localR2",
        "CoSR_x_spot", "CoSR_y_spot",
        "CoSR_magnitude_spot", "CoSR_norm_spot",
        "CoSR_norm_z_within", "common_CoSR_template",
        "program_specific_CoSR",
        "reliable_primary", "active_primary",
        "component_eligible",
        "tissue_component_id", "tissue_component_size",
        "array_row", "array_col",
        "u_tissue", "v_tissue",
        "pixel_x_lowres", "pixel_y_lowres"
      ),
      colnames(dp)
    )

    sample_spot_output_list[[prog]] <- dp[, keep_cols, drop = FALSE]

    if (
      sample_safe_value %in% representative_samples &&
        prog %in% main_programs
    ) {
      map_file <- file.path(
        dir_maps,
        paste0(
          sample_safe_value,
          "_",
          safe_name(prog),
          "_normalized_CoSR_active_map.png"
        )
      )

      plot_he_remodeling(
        df = dp,
        he = he,
        title = paste0(
          sample_id,
          " | FS",
          info$FS,
          " | ",
          prog,
          " remodeling"
        ),
        file_path = map_file,
        active_threshold = threshold_primary_main
      )
    }
  }

  # Continuous molecular-fibrosis background analysis.
  if ("Fibrotic_niche" %in% programs) {
    fibrosis_df <- d[
      d$program == "Fibrotic_niche",
      c("barcode", "program_score", "component_eligible"),
      drop = FALSE
    ]

    colnames(fibrosis_df)[
      colnames(fibrosis_df) == "program_score"
    ] <- "fibrosis_background_score"

    eligible_fib <- (
      fibrosis_df$component_eligible &
        is.finite(fibrosis_df$fibrosis_background_score)
    )

    fibrosis_df$fibrosis_percentile_within_section <- NA_real_

    fibrosis_df$fibrosis_percentile_within_section[
      eligible_fib
    ] <- rank(
      fibrosis_df$fibrosis_background_score[eligible_fib],
      ties.method = "average"
    ) / (sum(eligible_fib) + 1)

    fibrosis_df$fibrosis_bin <- NA_integer_
    fibrosis_df$fibrosis_bin[eligible_fib] <- pmin(
      continuum_bins,
      pmax(
        1L,
        ceiling(
          fibrosis_df$fibrosis_percentile_within_section[
            eligible_fib
          ] * continuum_bins
        )
      )
    )

    for (prog in intersect(continuum_programs, programs)) {
      dp <- d[d$program == prog, , drop = FALSE]

      match_idx <- match(
        fibrosis_df$barcode,
        dp$barcode
      )

      if (any(is.na(match_idx))) {
        stop(
          "Barcode mismatch in fibrosis-continuum analysis: ",
          sample_id,
          " | ",
          prog
        )
      }

      dp <- dp[match_idx, , drop = FALSE]

      for (bin_id in seq_len(continuum_bins)) {
        in_bin <- (
          fibrosis_df$fibrosis_bin == bin_id &
            fibrosis_df$component_eligible
        )

        reliable_bin <- (
          in_bin &
            dp$component_eligible &
            is.finite(dp$CoSR_norm_spot) &
            is.finite(dp$localR2) &
            dp$localR2 >= primary_localR2
        )

        continuum_section_list[[
          length(continuum_section_list) + 1L
        ]] <- data.frame(
          sample = sample_id,
          sample_safe = sample_safe_value,
          condition = info$condition,
          subject_alias = info$subject_alias,
          tissue_alias = info$tissue_alias,
          FS = info$FS,
          replicate = info$replicate,
          target_program = prog,
          fibrosis_bin = bin_id,
          fibrosis_percentile_midpoint =
            (bin_id - 0.5) / continuum_bins,
          n_spots_in_bin = sum(in_bin, na.rm = TRUE),
          n_reliable_spots_in_bin =
            sum(reliable_bin, na.rm = TRUE),
          mean_fibrosis_background_score =
            safe_mean(
              fibrosis_df$fibrosis_background_score[in_bin]
            ),
          mean_target_program_score =
            safe_mean(dp$program_score[in_bin]),
          median_target_CoSR_norm =
            safe_median(dp$CoSR_norm_spot[reliable_bin]),
          q90_target_CoSR_norm =
            safe_quantile(
              dp$CoSR_norm_spot[reliable_bin],
              0.90
            ),
          fraction_target_reliable =
            ifelse(
              sum(in_bin, na.rm = TRUE) > 0,
              sum(reliable_bin, na.rm = TRUE) /
                sum(in_bin, na.rm = TRUE),
              NA_real_
            ),
          stringsAsFactors = FALSE
        )
      }
    }
  }

  sample_spot_output <- bind_rows(sample_spot_output_list)

  saveRDS(
    sample_spot_output,
    file.path(
      dir_spot_rds,
      paste0(
        sample_safe_value,
        "_CoSR_remodeling_spot_metrics.rds"
      )
    )
  )

  rm(sample_obj, d, sample_spot_output)
  invisible(gc())
}

# ------------------------------------------------------------
# 10. Save section-level outputs
# ------------------------------------------------------------
section_sensitivity <- bind_rows(section_sensitivity_list)
active_threshold_sensitivity <- bind_rows(
  active_threshold_sensitivity_list
)
transform_qc <- bind_rows(transform_qc_list) %>%
  distinct(sample, program, .keep_all = TRUE)
component_qc <- bind_rows(component_qc_list) %>%
  distinct(sample, component_id, .keep_all = TRUE)
shared_template_metrics <- bind_rows(shared_template_list)
continuum_section <- bind_rows(continuum_section_list)

section_primary <- section_sensitivity %>%
  filter(
    abs(localR2_cutoff - primary_localR2) < 1e-12
  ) %>%
  left_join(
    shared_template_metrics,
    by = c(
      "sample", "sample_safe", "condition",
      "subject_alias", "tissue_alias", "FS",
      "replicate", "program"
    )
  )

write.csv(
  transform_qc,
  file.path(dir_tables, "coordinate_transform_QC.csv"),
  row.names = FALSE
)

write.csv(
  component_qc,
  file.path(dir_tables, "tissue_component_QC.csv"),
  row.names = FALSE
)

write.csv(
  section_sensitivity,
  file.path(
    dir_tables,
    "section_level_CoSR_remodeling_localR2_sensitivity.csv"
  ),
  row.names = FALSE
)

write.csv(
  active_threshold_sensitivity,
  file.path(
    dir_tables,
    "section_level_active_fraction_HC_threshold_sensitivity.csv"
  ),
  row.names = FALSE
)

write.csv(
  shared_template_metrics,
  file.path(
    dir_tables,
    "section_level_shared_spatial_template_metrics.csv"
  ),
  row.names = FALSE
)

write.csv(
  continuum_section,
  file.path(
    dir_tables,
    "fibrosis_continuum_by_section_program_bin.csv"
  ),
  row.names = FALSE
)

write.csv(
  section_primary,
  file.path(
    dir_tables,
    "section_level_CoSR_remodeling_metrics_primary.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 11. Biological-unit aggregation
#
# Technical sections are collapsed only when subject, tissue_alias,
# and FS agree.
# ------------------------------------------------------------
metric_cols <- c(
  "n_total_spots",
  "n_component_eligible",
  "n_reliable_spots",
  "fraction_reliable_all_spots",
  "fraction_reliable_eligible_spots",
  "mean_program_score",
  "median_program_score",
  "q90_program_score",
  "sd_program_score",
  "median_CoSR_norm_reliable",
  "q90_CoSR_norm_reliable",
  "IQR_CoSR_norm_reliable",
  "median_localR2_reliable",
  "cor_score_CoSR_norm_reliable",
  "hc_active_threshold",
  "n_active_spots",
  "fraction_active_all_spots",
  "fraction_active_eligible_spots",
  "fraction_active_among_reliable",
  "n_active_components",
  "largest_active_component",
  "median_active_component",
  "mean_active_component",
  "largest_component_share",
  "active_components_per_1000_spots",
  "shared_template_rho",
  "median_program_specific_CoSR",
  "q90_program_specific_CoSR",
  "median_abs_program_specific_CoSR",
  "fraction_program_specific_gt1"
)

metric_cols <- intersect(metric_cols, colnames(section_primary))

biological_unit_metrics <- section_primary %>%
  group_by(
    subject_alias,
    tissue_alias,
    FS,
    condition,
    program
  ) %>%
  summarise(
    n_sections = n(),
    across(
      all_of(metric_cols),
      safe_numeric_median
    ),
    .groups = "drop"
  )

write.csv(
  biological_unit_metrics,
  file.path(
    dir_tables,
    "biological_unit_CoSR_remodeling_metrics_primary.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 12. Stage summaries
# ------------------------------------------------------------
stage_metric_cols <- c(
  "mean_program_score",
  "median_CoSR_norm_reliable",
  "q90_CoSR_norm_reliable",
  "IQR_CoSR_norm_reliable",
  "fraction_reliable_all_spots",
  "fraction_reliable_eligible_spots",
  "fraction_active_all_spots",
  "fraction_active_eligible_spots",
  "fraction_active_among_reliable",
  "n_active_components",
  "largest_component_share",
  "active_components_per_1000_spots",
  "shared_template_rho",
  "q90_program_specific_CoSR"
)

stage_metric_cols <- intersect(
  stage_metric_cols,
  colnames(biological_unit_metrics)
)

stage_summary_list <- list()

for (metric_name in stage_metric_cols) {
  d_metric <- biological_unit_metrics[,
    c(
      "subject_alias", "tissue_alias", "FS",
      "condition", "program", metric_name
    ),
    drop = FALSE
  ]
  colnames(d_metric)[ncol(d_metric)] <- "value"

  stage_summary_list[[
    length(stage_summary_list) + 1L
  ]] <- d_metric %>%
    group_by(program, FS, condition) %>%
    summarise(
      metric = metric_name,
      n_biological_units =
        sum(is.finite(value)),
      median = safe_numeric_median(value),
      q25 = safe_numeric_q25(value),
      q75 = safe_numeric_q75(value),
      .groups = "drop"
    )
}

stage_summary <- bind_rows(stage_summary_list)

write.csv(
  stage_summary,
  file.path(
    dir_tables,
    "stage_summary_CoSR_remodeling_primary.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 13. Subject-cluster bootstrap stage slopes
#
# Two scopes:
#   all stages: FS0-FS3
#   IPF only:   FS1-FS3
#
# The bootstrap resamples subjects, keeping all tissues/sections from
# a sampled subject together.
# ------------------------------------------------------------
simple_slope <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]
  y <- y[ok]

  if (length(x) < 4 || length(unique(x)) < 2) {
    return(NA_real_)
  }

  vx <- var(x)
  if (!is.finite(vx) || vx < 1e-12) return(NA_real_)

  cov(x, y) / vx
}

cluster_bootstrap_slope <- function(
    data,
    metric_name,
    n_boot
) {
  d <- data[
    is.finite(data$FS) &
      is.finite(data[[metric_name]]),
    ,
    drop = FALSE
  ]

  subjects <- unique(d$subject_alias)

  if (
    nrow(d) < 6 ||
      length(subjects) < 3 ||
      length(unique(d$FS)) < 2
  ) {
    return(c(
      observed_slope = NA_real_,
      bootstrap_median = NA_real_,
      ci_low = NA_real_,
      ci_high = NA_real_
    ))
  }

  observed <- simple_slope(
    d$FS,
    d[[metric_name]]
  )

  boot_values <- rep(NA_real_, n_boot)

  for (b in seq_len(n_boot)) {
    sampled_subjects <- sample(
      subjects,
      size = length(subjects),
      replace = TRUE
    )

    pieces <- lapply(
      sampled_subjects,
      function(s) {
        d[d$subject_alias == s, , drop = FALSE]
      }
    )

    db <- bind_rows(pieces)

    boot_values[b] <- simple_slope(
      db$FS,
      db[[metric_name]]
    )
  }

  boot_values <- boot_values[is.finite(boot_values)]

  if (length(boot_values) < max(20, n_boot * 0.5)) {
    return(c(
      observed_slope = observed,
      bootstrap_median = NA_real_,
      ci_low = NA_real_,
      ci_high = NA_real_
    ))
  }

  c(
    observed_slope = observed,
    bootstrap_median = median(boot_values),
    ci_low = as.numeric(
      quantile(boot_values, 0.025, names = FALSE)
    ),
    ci_high = as.numeric(
      quantile(boot_values, 0.975, names = FALSE)
    )
  )
}

bootstrap_metrics <- intersect(
  c(
    "mean_program_score",
    "median_CoSR_norm_reliable",
    "q90_CoSR_norm_reliable",
    "fraction_active_all_spots",
    "q90_program_specific_CoSR"
  ),
  colnames(biological_unit_metrics)
)

bootstrap_results_list <- list()

for (prog in unique(biological_unit_metrics$program)) {
  d_prog <- biological_unit_metrics %>%
    filter(program == prog)

  for (scope_name in c("all_stages", "IPF_only")) {
    d_scope <- if (scope_name == "IPF_only") {
      d_prog %>% filter(tolower(condition) == "ipf")
    } else {
      d_prog
    }

    for (metric_name in bootstrap_metrics) {
      boot <- cluster_bootstrap_slope(
        data = d_scope,
        metric_name = metric_name,
        n_boot = n_bootstrap
      )

      bootstrap_results_list[[
        length(bootstrap_results_list) + 1L
      ]] <- data.frame(
        program = prog,
        scope = scope_name,
        metric = metric_name,
        n_units =
          sum(is.finite(d_scope[[metric_name]])),
        n_subjects =
          length(unique(
            d_scope$subject_alias[
              is.finite(d_scope[[metric_name]])
            ]
          )),
        spearman_FS_metric =
          safe_spearman(
            d_scope$FS,
            d_scope[[metric_name]]
          ),
        observed_linear_slope =
          boot[["observed_slope"]],
        bootstrap_median_slope =
          boot[["bootstrap_median"]],
        bootstrap_ci_low =
          boot[["ci_low"]],
        bootstrap_ci_high =
          boot[["ci_high"]],
        n_bootstrap = n_bootstrap,
        stringsAsFactors = FALSE
      )
    }
  }
}

bootstrap_results <- bind_rows(bootstrap_results_list)

write.csv(
  bootstrap_results,
  file.path(
    dir_tables,
    "subject_cluster_bootstrap_stage_slopes.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 14. Load-adjusted CoSR
#
# The residual asks:
#   Is remodeling higher/lower than expected from program burden?
#
# Results are provided for all stages and IPF-only units separately.
# ------------------------------------------------------------
load_adjusted_list <- list()

for (prog in unique(biological_unit_metrics$program)) {
  d_prog <- biological_unit_metrics %>%
    filter(program == prog)

  for (scope_name in c("all_stages", "IPF_only")) {
    d_scope <- if (scope_name == "IPF_only") {
      d_prog %>% filter(tolower(condition) == "ipf")
    } else {
      d_prog
    }

    ok <- with(
      d_scope,
      is.finite(mean_program_score) &
        is.finite(median_CoSR_norm_reliable)
    )

    if (sum(ok) < 6) next

    fit <- lm(
      median_CoSR_norm_reliable ~ mean_program_score,
      data = d_scope[ok, , drop = FALSE]
    )

    d_out <- d_scope[ok, , drop = FALSE]
    d_out$load_adjustment_scope <- scope_name
    d_out$expected_CoSR_from_load <- fitted(fit)
    d_out$load_adjusted_CoSR_residual <- residuals(fit)
    d_out$load_CoSR_model_R2 <- summary(fit)$r.squared
    d_out$load_CoSR_slope <-
      coef(fit)[["mean_program_score"]]

    load_adjusted_list[[
      length(load_adjusted_list) + 1L
    ]] <- d_out
  }
}

load_adjusted <- bind_rows(load_adjusted_list)

write.csv(
  load_adjusted,
  file.path(
    dir_tables,
    "load_adjusted_CoSR_residuals_by_biological_unit.csv"
  ),
  row.names = FALSE
)

if (nrow(load_adjusted) > 0) {
  load_adjusted_stage_summary <- load_adjusted %>%
    group_by(
      program,
      load_adjustment_scope,
      FS,
      condition
    ) %>%
    summarise(
      n_biological_units = n(),
      median_residual =
        safe_numeric_median(load_adjusted_CoSR_residual),
      q25_residual =
        safe_numeric_q25(load_adjusted_CoSR_residual),
      q75_residual =
        safe_numeric_q75(load_adjusted_CoSR_residual),
      .groups = "drop"
    )
} else {
  load_adjusted_stage_summary <- data.frame()
}

write.csv(
  load_adjusted_stage_summary,
  file.path(
    dir_tables,
    "load_adjusted_CoSR_stage_summary.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 15. Leave-one-subject-out incremental value
#
# Model A: FS ~ expression burden
# Model B: FS ~ expression burden + normalized CoSR
#
# This is deliberately simple because the number of subjects is small.
# Positive delta_MAE means adding CoSR improves held-out prediction.
# ------------------------------------------------------------
fit_predict_loso <- function(d, held_subject) {
  train <- d[d$subject_alias != held_subject, , drop = FALSE]
  test <- d[d$subject_alias == held_subject, , drop = FALSE]

  needed_ok <- with(
    train,
    is.finite(FS) &
      is.finite(mean_program_score) &
      is.finite(median_CoSR_norm_reliable)
  )

  train <- train[needed_ok, , drop = FALSE]

  test_ok <- with(
    test,
    is.finite(FS) &
      is.finite(mean_program_score) &
      is.finite(median_CoSR_norm_reliable)
  )

  test <- test[test_ok, , drop = FALSE]

  if (
    nrow(train) < 6 ||
      nrow(test) == 0 ||
      length(unique(train$FS)) < 2
  ) {
    return(NULL)
  }

  load_mean <- mean(train$mean_program_score)
  load_sd <- sd(train$mean_program_score)
  cosr_mean <- mean(train$median_CoSR_norm_reliable)
  cosr_sd <- sd(train$median_CoSR_norm_reliable)

  if (
    !is.finite(load_sd) || load_sd < 1e-12 ||
      !is.finite(cosr_sd) || cosr_sd < 1e-12
  ) {
    return(NULL)
  }

  train$z_load <-
    (train$mean_program_score - load_mean) / load_sd
  train$z_cosr <-
    (train$median_CoSR_norm_reliable - cosr_mean) / cosr_sd

  test$z_load <-
    (test$mean_program_score - load_mean) / load_sd
  test$z_cosr <-
    (test$median_CoSR_norm_reliable - cosr_mean) / cosr_sd

  fit_A <- lm(FS ~ z_load, data = train)
  fit_B <- lm(FS ~ z_load + z_cosr, data = train)

  pred_A <- as.numeric(predict(fit_A, newdata = test))
  pred_B <- as.numeric(predict(fit_B, newdata = test))

  # FS is bounded from 0 to 3.
  pred_A_clipped <- pmin(3, pmax(0, pred_A))
  pred_B_clipped <- pmin(3, pmax(0, pred_B))

  data.frame(
    subject_alias = test$subject_alias,
    tissue_alias = test$tissue_alias,
    FS = test$FS,
    condition = test$condition,
    observed_FS = test$FS,
    prediction_expression_only = pred_A_clipped,
    prediction_expression_plus_CoSR = pred_B_clipped,
    abs_error_expression_only =
      abs(test$FS - pred_A_clipped),
    abs_error_expression_plus_CoSR =
      abs(test$FS - pred_B_clipped),
    stringsAsFactors = FALSE
  )
}

loso_prediction_list <- list()

for (prog in unique(biological_unit_metrics$program)) {
  d_prog <- biological_unit_metrics %>%
    filter(program == prog)

  for (scope_name in c("all_stages", "IPF_only")) {
    d_scope <- if (scope_name == "IPF_only") {
      d_prog %>% filter(tolower(condition) == "ipf")
    } else {
      d_prog
    }

    subjects <- unique(d_scope$subject_alias)

    for (held_subject in subjects) {
      pred <- fit_predict_loso(
        d = d_scope,
        held_subject = held_subject
      )

      if (is.null(pred)) next

      pred$program <- prog
      pred$scope <- scope_name
      pred$held_out_subject <- held_subject

      loso_prediction_list[[
        length(loso_prediction_list) + 1L
      ]] <- pred
    }
  }
}

loso_predictions <- bind_rows(loso_prediction_list)

write.csv(
  loso_predictions,
  file.path(
    dir_tables,
    "leave_one_subject_out_predictions.csv"
  ),
  row.names = FALSE
)

if (nrow(loso_predictions) > 0) {
  loso_summary <- loso_predictions %>%
    group_by(program, scope) %>%
    summarise(
      n_predictions = n(),
      n_held_out_subjects =
        n_distinct(held_out_subject),
      MAE_expression_only =
        mean(abs_error_expression_only, na.rm = TRUE),
      MAE_expression_plus_CoSR =
        mean(
          abs_error_expression_plus_CoSR,
          na.rm = TRUE
        ),
      delta_MAE =
        MAE_expression_only -
        MAE_expression_plus_CoSR,
      fraction_predictions_improved =
        mean(
          abs_error_expression_plus_CoSR <
            abs_error_expression_only,
          na.rm = TRUE
        ),
      .groups = "drop"
    )
} else {
  loso_summary <- data.frame()
}

write.csv(
  loso_summary,
  file.path(
    dir_tables,
    "leave_one_subject_out_incremental_value_summary.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 16. Technical-replicate consistency
# ------------------------------------------------------------
replicate_groups <- section_primary %>%
  group_by(
    subject_alias,
    tissue_alias,
    FS,
    condition,
    program
  ) %>%
  filter(n() >= 2) %>%
  arrange(replicate, sample, .by_group = TRUE) %>%
  summarise(
    n_sections = n(),
    sample_1 = sample[1],
    sample_2 = sample[2],
    score_1 = mean_program_score[1],
    score_2 = mean_program_score[2],
    cosr_1 = median_CoSR_norm_reliable[1],
    cosr_2 = median_CoSR_norm_reliable[2],
    active_fraction_1 = fraction_active_all_spots[1],
    active_fraction_2 = fraction_active_all_spots[2],
    reliable_fraction_1 =
      fraction_reliable_all_spots[1],
    reliable_fraction_2 =
      fraction_reliable_all_spots[2],
    .groups = "drop"
  )

write.csv(
  replicate_groups,
  file.path(
    dir_tables,
    "technical_replicate_pairs.csv"
  ),
  row.names = FALSE
)

replicate_correlation_list <- list()

for (prog in unique(replicate_groups$program)) {
  d_prog <- replicate_groups %>%
    filter(program == prog)

  pairs <- list(
    program_score = c("score_1", "score_2"),
    normalized_CoSR = c("cosr_1", "cosr_2"),
    active_fraction =
      c("active_fraction_1", "active_fraction_2"),
    reliable_fraction =
      c("reliable_fraction_1", "reliable_fraction_2")
  )

  for (metric_name in names(pairs)) {
    cols <- pairs[[metric_name]]

    replicate_correlation_list[[
      length(replicate_correlation_list) + 1L
    ]] <- data.frame(
      program = prog,
      metric = metric_name,
      n_replicate_groups = nrow(d_prog),
      spearman_replicate_correlation =
        safe_spearman(
          d_prog[[cols[1]]],
          d_prog[[cols[2]]]
        ),
      median_absolute_difference =
        safe_median(
          abs(
            d_prog[[cols[1]]] -
              d_prog[[cols[2]]]
          )
        ),
      stringsAsFactors = FALSE
    )
  }
}

replicate_correlations <- bind_rows(
  replicate_correlation_list
)

write.csv(
  replicate_correlations,
  file.path(
    dir_tables,
    "technical_replicate_consistency_summary.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 17. Fibrosis-continuum aggregation
# ------------------------------------------------------------
if (nrow(continuum_section) > 0) {
  continuum_metric_cols <- c(
    "n_spots_in_bin",
    "n_reliable_spots_in_bin",
    "mean_fibrosis_background_score",
    "mean_target_program_score",
    "median_target_CoSR_norm",
    "q90_target_CoSR_norm",
    "fraction_target_reliable"
  )

  continuum_unit <- continuum_section %>%
    group_by(
      subject_alias,
      tissue_alias,
      FS,
      condition,
      target_program,
      fibrosis_bin,
      fibrosis_percentile_midpoint
    ) %>%
    summarise(
      n_sections = n(),
      across(
        all_of(continuum_metric_cols),
        safe_numeric_median
      ),
      .groups = "drop"
    )

  continuum_stage <- continuum_unit %>%
    group_by(
      target_program,
      FS,
      condition,
      fibrosis_bin,
      fibrosis_percentile_midpoint
    ) %>%
    summarise(
      n_biological_units = n(),
      median_fibrosis_background_score =
        safe_numeric_median(
          mean_fibrosis_background_score
        ),
      median_target_program_score =
        safe_numeric_median(
          mean_target_program_score
        ),
      stage_median_target_CoSR_norm =
        safe_numeric_median(
          .data[["median_target_CoSR_norm"]]
        ),
      stage_q25_target_CoSR_norm =
        safe_numeric_q25(
          .data[["median_target_CoSR_norm"]]
        ),
      stage_q75_target_CoSR_norm =
        safe_numeric_q75(
          .data[["median_target_CoSR_norm"]]
        ),
      median_q90_target_CoSR_norm =
        safe_numeric_median(
          q90_target_CoSR_norm
        ),
      .groups = "drop"
    )
} else {
  continuum_unit <- data.frame()
  continuum_stage <- data.frame()
}

write.csv(
  continuum_unit,
  file.path(
    dir_tables,
    "fibrosis_continuum_by_biological_unit.csv"
  ),
  row.names = FALSE
)

write.csv(
  continuum_stage,
  file.path(
    dir_tables,
    "fibrosis_continuum_stage_summary.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 18. Summary plots
# ------------------------------------------------------------
plot_program_order <- intersect(
  main_programs,
  unique(biological_unit_metrics$program)
)

plot_units <- biological_unit_metrics %>%
  filter(program %in% plot_program_order) %>%
  mutate(
    FS_label = factor(
      paste0("FS", FS),
      levels = paste0("FS", 0:3)
    ),
    program = factor(
      program,
      levels = plot_program_order
    )
  )

if (nrow(plot_units) > 0) {
  p_score <- ggplot(
    plot_units,
    aes(
      x = FS_label,
      y = mean_program_score,
      group = subject_alias
    )
  ) +
    geom_point(
      aes(color = subject_alias),
      size = 2.2,
      alpha = 0.82,
      position = position_jitter(width = 0.08)
    ) +
    facet_wrap(
      ~ program,
      scales = "free_y",
      ncol = 2
    ) +
    labs(
      title = "Pathological-program burden across fibrosis stages",
      x = "Pathologist fibrosis stage",
      y = "Mean program score",
      color = "Subject"
    ) +
    theme_classic(base_size = 11, base_family = "Arial") +
    theme(
      strip.text = element_text(face = "bold"),
      plot.title = element_text(face = "bold")
    )

  ggsave(
    file.path(
      dir_plots,
      "stage_trajectory_program_burden.png"
    ),
    p_score,
    width = 9.2,
    height = 6.8,
    dpi = 300,
    bg = "white"
  )

  p_cosr <- ggplot(
    plot_units,
    aes(
      x = FS_label,
      y = median_CoSR_norm_reliable,
      group = subject_alias
    )
  ) +
    geom_point(
      aes(color = subject_alias),
      size = 2.2,
      alpha = 0.82,
      position = position_jitter(width = 0.08)
    ) +
    facet_wrap(
      ~ program,
      scales = "free_y",
      ncol = 2
    ) +
    labs(
      title = "CoSR spatial-remodeling state across fibrosis stages",
      subtitle = paste0(
        "Median normalized physical CoSR; localR2 >= ",
        primary_localR2
      ),
      x = "Pathologist fibrosis stage",
      y = "Median normalized CoSR",
      color = "Subject"
    ) +
    theme_classic(base_size = 11, base_family = "Arial") +
    theme(
      strip.text = element_text(face = "bold"),
      plot.title = element_text(face = "bold")
    )

  ggsave(
    file.path(
      dir_plots,
      "stage_trajectory_normalized_CoSR.png"
    ),
    p_cosr,
    width = 9.2,
    height = 6.8,
    dpi = 300,
    bg = "white"
  )

  p_active <- ggplot(
    plot_units,
    aes(
      x = FS_label,
      y = fraction_active_all_spots,
      group = subject_alias
    )
  ) +
    geom_point(
      aes(color = subject_alias),
      size = 2.2,
      alpha = 0.82,
      position = position_jitter(width = 0.08)
    ) +
    facet_wrap(
      ~ program,
      scales = "free_y",
      ncol = 2
    ) +
    labs(
      title = "Tissue fraction with HC-abnormal CoSR remodeling",
      subtitle = paste0(
        "Above HC ",
        primary_hc_quantile * 100,
        "% reference and localR2 >= ",
        primary_localR2
      ),
      x = "Pathologist fibrosis stage",
      y = "Abnormal active fraction",
      color = "Subject"
    ) +
    theme_classic(base_size = 11, base_family = "Arial") +
    theme(
      strip.text = element_text(face = "bold"),
      plot.title = element_text(face = "bold")
    )

  ggsave(
    file.path(
      dir_plots,
      "stage_trajectory_HC_abnormal_active_fraction.png"
    ),
    p_active,
    width = 9.2,
    height = 6.8,
    dpi = 300,
    bg = "white"
  )

  p_load_activity <- ggplot(
    plot_units,
    aes(
      x = mean_program_score,
      y = median_CoSR_norm_reliable,
      shape = FS_label
    )
  ) +
    geom_point(
      size = 2.5,
      alpha = 0.82
    ) +
    facet_wrap(
      ~ program,
      scales = "free",
      ncol = 2
    ) +
    labs(
      title = "Pathological burden versus spatial-remodeling state",
      x = "Mean program score (burden)",
      y = "Median normalized CoSR (remodeling)",
      shape = "Stage"
    ) +
    theme_classic(base_size = 11, base_family = "Arial") +
    theme(
      strip.text = element_text(face = "bold"),
      plot.title = element_text(face = "bold")
    )

  ggsave(
    file.path(
      dir_plots,
      "burden_vs_spatial_remodeling.png"
    ),
    p_load_activity,
    width = 9.2,
    height = 6.8,
    dpi = 300,
    bg = "white"
  )

  p_components <- ggplot(
    plot_units,
    aes(
      x = FS_label,
      y = largest_component_share,
      color = subject_alias
    )
  ) +
    geom_point(
      size = 2.2,
      alpha = 0.82,
      position = position_jitter(width = 0.08)
    ) +
    facet_wrap(
      ~ program,
      scales = "free_y",
      ncol = 2
    ) +
    labs(
      title = "Spatial organization of HC-abnormal remodeling spots",
      subtitle = "Higher value: one active component dominates",
      x = "Pathologist fibrosis stage",
      y = "Largest active-component share",
      color = "Subject"
    ) +
    theme_classic(base_size = 11, base_family = "Arial") +
    theme(
      strip.text = element_text(face = "bold"),
      plot.title = element_text(face = "bold")
    )

  ggsave(
    file.path(
      dir_plots,
      "active_spatial_organization_largest_component_share.png"
    ),
    p_components,
    width = 9.2,
    height = 6.8,
    dpi = 300,
    bg = "white"
  )
}

if (nrow(load_adjusted) > 0) {
  p_residual <- load_adjusted %>%
    filter(
      load_adjustment_scope == "all_stages",
      program %in% plot_program_order
    ) %>%
    mutate(
      FS_label = factor(
        paste0("FS", FS),
        levels = paste0("FS", 0:3)
      ),
      program = factor(
        program,
        levels = plot_program_order
      )
    ) %>%
    ggplot(
      aes(
        x = FS_label,
        y = load_adjusted_CoSR_residual,
        color = subject_alias
      )
    ) +
    geom_hline(
      yintercept = 0,
      linetype = "dashed",
      color = "grey50"
    ) +
    geom_point(
      size = 2.2,
      alpha = 0.82,
      position = position_jitter(width = 0.08)
    ) +
    facet_wrap(
      ~ program,
      scales = "free_y",
      ncol = 2
    ) +
    labs(
      title = "CoSR remodeling after adjustment for expression burden",
      x = "Pathologist fibrosis stage",
      y = "Load-adjusted CoSR residual",
      color = "Subject"
    ) +
    theme_classic(base_size = 11, base_family = "Arial") +
    theme(
      strip.text = element_text(face = "bold"),
      plot.title = element_text(face = "bold")
    )

  ggsave(
    file.path(
      dir_plots,
      "stage_trajectory_load_adjusted_CoSR.png"
    ),
    p_residual,
    width = 9.2,
    height = 6.8,
    dpi = 300,
    bg = "white"
  )
}

if (nrow(continuum_stage) > 0) {
  plot_continuum <- continuum_stage %>%
    filter(
      target_program %in%
        intersect(
          c(
            "Epithelial_stress",
            "SenMayo",
            "AT2",
            "Macrophage",
            "ECM",
            "Myofibroblast"
          ),
          unique(continuum_stage$target_program)
        )
    ) %>%
    mutate(
      FS_label = factor(
        paste0("FS", FS),
        levels = paste0("FS", 0:3)
      )
    )

  p_continuum <- ggplot(
    plot_continuum,
    aes(
      x = fibrosis_percentile_midpoint,
      y = stage_median_target_CoSR_norm,
      group = FS_label,
      linetype = FS_label
    )
  ) +
    geom_line(linewidth = 0.7) +
    geom_point(size = 1.3) +
    facet_wrap(
      ~ target_program,
      scales = "free_y",
      ncol = 3
    ) +
    labs(
      title = "Program remodeling along the continuous molecular-fibrosis background",
      subtitle = "Fibrotic-niche percentile is defined within each section; no binary boundary is imposed",
      x = "Within-section Fibrotic-niche percentile",
      y = "Median normalized target-program CoSR",
      linetype = "Stage"
    ) +
    theme_classic(base_size = 10.5, base_family = "Arial") +
    theme(
      strip.text = element_text(face = "bold"),
      plot.title = element_text(face = "bold")
    )

  ggsave(
    file.path(
      dir_plots,
      "continuous_fibrosis_background_CoSR_curves.png"
    ),
    p_continuum,
    width = 11.0,
    height = 7.4,
    dpi = 300,
    bg = "white"
  )
}

# ------------------------------------------------------------
# 19. Run manifest and final checks
# ------------------------------------------------------------
run_manifest <- data.frame(
  parameter = c(
    "mode",
    "main_adapt",
    "primary_localR2",
    "localR2_cutoffs",
    "primary_hc_quantile",
    "hc_reference_quantiles",
    "continuum_bins",
    "minimum_reliable_spots",
    "n_bootstrap"
  ),
  value = c(
    ifelse(quick_test, "quick_test", "full"),
    as.character(main_adapt),
    as.character(primary_localR2),
    paste(localR2_cutoffs, collapse = ";"),
    as.character(primary_hc_quantile),
    paste(hc_reference_quantiles, collapse = ";"),
    as.character(continuum_bins),
    as.character(minimum_reliable_spots),
    as.character(n_bootstrap)
  ),
  stringsAsFactors = FALSE
)

write.csv(
  run_manifest,
  file.path(dir_tables, "run_manifest.csv"),
  row.names = FALSE
)

cat("\n[03] Done.\n")
cat("Output root:", out_root, "\n")
cat(
  "Samples analyzed:",
  length(unique(section_primary$sample)),
  "\n"
)
cat(
  "Programs analyzed:",
  length(unique(section_primary$program)),
  "\n"
)
cat(
  "Primary section-level rows:",
  nrow(section_primary),
  "\n"
)
cat(
  "Biological-unit rows:",
  nrow(biological_unit_metrics),
  "\n"
)
cat(
  "Fibrosis-continuum rows:",
  nrow(continuum_section),
  "\n"
)

cat("\nMost important output files:\n")
cat(
  "1) section_level_CoSR_remodeling_metrics_primary.csv\n",
  "2) biological_unit_CoSR_remodeling_metrics_primary.csv\n",
  "3) stage_summary_CoSR_remodeling_primary.csv\n",
  "4) subject_cluster_bootstrap_stage_slopes.csv\n",
  "5) load_adjusted_CoSR_residuals_by_biological_unit.csv\n",
  "6) leave_one_subject_out_incremental_value_summary.csv\n",
  "7) technical_replicate_consistency_summary.csv\n",
  "8) fibrosis_continuum_stage_summary.csv\n",
  "9) section_level_shared_spatial_template_metrics.csv\n",
  sep = ""
)
