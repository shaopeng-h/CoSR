# ============================================================
# 05_lung_fibrosis_CoSR_vs_STExplorer_coupling.R
#
# Main biological question
# ------------------------
# Do expression burden, local SenMayo-ECM coupling, shared ECM CoSR
# remodeling, and Epithelial-stress-specific CoSR remodeling describe
# complementary spatial states in human lung fibrosis?
#
# This is a harmonized STExplorer-style benchmark, not a literal
# reproduction of every published STExplorer preprocessing choice.
#
# The benchmark uses the SAME program scores, coordinates, samples and
# biological-unit hierarchy as steps 02-04 so that the comparison is fair.
#
# Four spatial quantities are compared:
#
#   1) Burden:
#        section-level ECM, SenMayo and Epithelial-stress program scores.
#
#   2) Coupling:
#        local GWR coefficient from
#          z(SenMayo score) ~ z(ECM score)
#        using adapt = 0.05.
#
#   3) Shared fibrotic remodeling:
#        ECM HC-referenced CoSR-active spots from step 03.
#
#   4) Program-specific remodeling:
#        Epithelial-stress CoSR residual after adjustment for the
#        leave-one-program-out common CoSR template and simple tissue
#        geometry, thresholded against an HC residual reference.
#
# SenMayo CoSR-active spots are retained as an informative benchmark,
# because step 04 did not support strong standalone SenMayo CoSR
# specificity beyond matched random modules.
#
# Primary coupling definition
# ---------------------------
# Scores are standardized within each section before GWR. Therefore the
# local ECM coefficient is dimensionless:
#
#   beta_ECM = local SD change in SenMayo per 1 SD change in ECM.
#
# Primary coupling-high spots:
#   beta_ECM > 0.50 AND coupling localR2 >= 0.10.
#
# Sensitivity:
#   beta threshold = 0.25, 0.50, 0.75
#   localR2 cutoff = 0.05, 0.10, 0.15
#
# Statistical unit
# ----------------
# Spots are used only to construct spatial phenotypes and descriptive
# overlap metrics. Technical sections are collapsed at:
#
#   subject_alias + tissue_alias + FS
#
# No spot-level p-values are interpreted as biological replication.
# ============================================================

source(file.path(Sys.getenv("COSR_CODE_ROOT", unset = getwd()), "analysis", "lung_workflow", "00_lung_fibrosis_config.R"))

check_required_packages(c(
  "dplyr",
  "tibble",
  "ggplot2",
  "sp",
  "spgwr",
  "png",
  "tidyr",
  "scales"
))

library(dplyr)
library(tibble)
library(ggplot2)
library(sp)
library(spgwr)

cat("\n[05] CoSR versus STExplorer-style coupling benchmark starts...\n")

# ------------------------------------------------------------
# 1. Fixed analysis choices
# ------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
quick_test <- "--quick-test" %in% args

set.seed(20260629)

main_adapt <- 0.05

coupling_beta_thresholds <- c(0.25, 0.50, 0.75)
primary_coupling_beta <- 0.50

coupling_localR2_cutoffs <- c(0.05, 0.10, 0.15)
primary_coupling_localR2 <- 0.10

epi_residual_hc_quantiles <- c(0.90, 0.95, 0.975)
primary_epi_residual_hc_quantile <- 0.95

n_bootstrap <- if (quick_test) 200L else 2000L

quick_samples <- c(
  "V19S23-092-A1",  # FS0
  "V10T31-015-B1",  # FS1
  "V10T03-281-B1",  # FS2
  "V10T03-280-D1"   # FS3
)

representative_map_samples <- c(
  "V10T31-015-B1",  # TD021A FS1
  "V10T03-281-B1",  # TD031 FS2
  "V10T31-051-D1"   # TD042 FS3
)

cat("Mode:", ifelse(quick_test, "QUICK TEST", "FULL"), "\n")
cat("Adapt:", main_adapt, "\n")
cat("Primary coupling beta:", primary_coupling_beta, "\n")
cat("Primary coupling localR2:", primary_coupling_localR2, "\n")
cat(
  "Primary epithelial residual HC quantile:",
  primary_epi_residual_hc_quantile,
  "\n"
)

# ------------------------------------------------------------
# 2. Paths
# ------------------------------------------------------------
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
    "05_CoSR_vs_STExplorer_coupling_TEST",
    "05_CoSR_vs_STExplorer_coupling"
  )
)

dir_tables <- file.path(out_root, "tables")
dir_plots <- file.path(out_root, "plots")
dir_maps <- file.path(out_root, "HE_maps")
dir_spot <- file.path(out_root, "spot_metrics_by_sample")

dir.create(dir_tables, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_plots, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_maps, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_spot, recursive = TRUE, showWarnings = FALSE)

required_files <- c(
  preproc_summary_file,
  metadata_copy_file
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
    "Missing step-03 spot directory: ",
    step03_spot_dir
  )
}

# ------------------------------------------------------------
# 3. Safe helpers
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

safe_numeric_median <- function(x) {
  if (all(is.na(x))) return(NA_real_)
  median(x, na.rm = TRUE)
}

safe_numeric_q25 <- function(x) {
  if (all(is.na(x))) return(NA_real_)

  as.numeric(
    quantile(
      x,
      0.25,
      na.rm = TRUE,
      names = FALSE
    )
  )
}

safe_numeric_q75 <- function(x) {
  if (all(is.na(x))) return(NA_real_)

  as.numeric(
    quantile(
      x,
      0.75,
      na.rm = TRUE,
      names = FALSE
    )
  )
}

standardize_within <- function(x, eligible) {
  out <- rep(NA_real_, length(x))

  ok <- eligible & is.finite(x)

  if (sum(ok) < 3) return(out)

  center <- mean(x[ok])
  scale_value <- sd(x[ok])

  if (
    !is.finite(scale_value) ||
      scale_value < 1e-12
  ) {
    return(out)
  }

  out[ok] <- (x[ok] - center) / scale_value
  out
}

robust_z_within <- function(x, eligible) {
  out <- rep(NA_real_, length(x))

  ok <- eligible & is.finite(x)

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

safe_fraction <- function(mask, denominator_mask = NULL) {
  mask <- as.logical(mask)
  mask[is.na(mask)] <- FALSE

  if (is.null(denominator_mask)) {
    denominator_mask <- rep(TRUE, length(mask))
  }

  denominator_mask <- as.logical(denominator_mask)
  denominator_mask[is.na(denominator_mask)] <- FALSE

  denominator_n <- sum(denominator_mask)

  if (denominator_n == 0) return(NA_real_)

  sum(mask & denominator_mask) / denominator_n
}

# ------------------------------------------------------------
# 4. Metadata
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
    filter(sample_safe %in% quick_samples)
}

write.csv(
  sample_info_analysis,
  file.path(dir_tables, "analysis_sample_manifest.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------
# 5. Load and align step-03 program fields
# ------------------------------------------------------------
required_programs <- c(
  "ECM",
  "SenMayo",
  "Epithelial_stress"
)

load_step03_sample <- function(info_row) {
  sample_safe_value <- info_row$sample_safe[1]

  rds_file <- file.path(
    step03_spot_dir,
    paste0(
      sample_safe_value,
      "_CoSR_remodeling_spot_metrics.rds"
    )
  )

  if (!file.exists(rds_file)) {
    stop("Missing step-03 spot RDS: ", rds_file)
  }

  d <- readRDS(rds_file)

  missing_programs <- setdiff(
    required_programs,
    unique(as.character(d$program))
  )

  if (length(missing_programs) > 0) {
    stop(
      "Missing programs in ",
      sample_safe_value,
      ": ",
      paste(missing_programs, collapse = ", ")
    )
  }

  program_list <- lapply(
    required_programs,
    function(program_name) {
      x <- d[
        d$program == program_name,
        ,
        drop = FALSE
      ]

      x <- x[
        !duplicated(x$barcode),
        ,
        drop = FALSE
      ]

      rownames(x) <- x$barcode
      x
    }
  )

  names(program_list) <- required_programs

  reference_barcodes <-
    program_list[["ECM"]]$barcode

  for (program_name in required_programs) {
    if (!setequal(
      reference_barcodes,
      program_list[[program_name]]$barcode
    )) {
      stop(
        "Barcode mismatch across programs in ",
        sample_safe_value
      )
    }

    program_list[[program_name]] <-
      program_list[[program_name]][
        match(
          reference_barcodes,
          program_list[[program_name]]$barcode
        ),
        ,
        drop = FALSE
      ]
  }

  ecm <- program_list[["ECM"]]
  sen <- program_list[["SenMayo"]]
  epi <- program_list[["Epithelial_stress"]]

  required_columns <- c(
    "barcode",
    "program_score",
    "CoSR_norm_spot",
    "localR2",
    "active_primary",
    "reliable_primary",
    "component_eligible",
    "common_CoSR_template",
    "u_tissue",
    "v_tissue",
    "array_row",
    "array_col",
    "pixel_x_lowres",
    "pixel_y_lowres"
  )

  for (program_name in required_programs) {
    missing_columns <- setdiff(
      required_columns,
      colnames(program_list[[program_name]])
    )

    if (length(missing_columns) > 0) {
      stop(
        "Step-03 RDS for ",
        sample_safe_value,
        " / ",
        program_name,
        " lacks: ",
        paste(missing_columns, collapse = ", ")
      )
    }
  }

  component_eligible <- as.logical(
    ecm$component_eligible
  )
  component_eligible[
    is.na(component_eligible)
  ] <- FALSE

  out <- data.frame(
    sample = info_row$sample[1],
    sample_safe = sample_safe_value,
    condition = info_row$condition[1],
    subject_alias = info_row$subject_alias[1],
    tissue_alias = info_row$tissue_alias[1],
    FS = info_row$FS[1],
    replicate = info_row$replicate[1],
    barcode = reference_barcodes,
    u_tissue = ecm$u_tissue,
    v_tissue = ecm$v_tissue,
    array_row = ecm$array_row,
    array_col = ecm$array_col,
    pixel_x_lowres = ecm$pixel_x_lowres,
    pixel_y_lowres = ecm$pixel_y_lowres,
    component_eligible = component_eligible,
    ECM_score = ecm$program_score,
    SenMayo_score = sen$program_score,
    Epithelial_stress_score = epi$program_score,
    ECM_CoSR_norm = ecm$CoSR_norm_spot,
    SenMayo_CoSR_norm = sen$CoSR_norm_spot,
    Epithelial_stress_CoSR_norm =
      epi$CoSR_norm_spot,
    ECM_reliable = as.logical(ecm$reliable_primary),
    SenMayo_reliable = as.logical(
      sen$reliable_primary
    ),
    Epithelial_stress_reliable =
      as.logical(epi$reliable_primary),
    ECM_CoSR_active = as.logical(ecm$active_primary),
    SenMayo_CoSR_active =
      as.logical(sen$active_primary),
    Epithelial_common_template =
      epi$common_CoSR_template,
    stringsAsFactors = FALSE
  )

  logical_columns <- c(
    "ECM_reliable",
    "SenMayo_reliable",
    "Epithelial_stress_reliable",
    "ECM_CoSR_active",
    "SenMayo_CoSR_active"
  )

  for (nm in logical_columns) {
    out[[nm]][is.na(out[[nm]])] <- FALSE
  }

  out
}

# ------------------------------------------------------------
# 6. Epithelial-stress-specific residual CoSR
# ------------------------------------------------------------
compute_epi_specific_residual <- function(d) {
  d$Epithelial_CoSR_robust_z <-
    robust_z_within(
      d$Epithelial_stress_CoSR_norm,
      eligible = d$component_eligible
    )

  design <- cbind(
    intercept = 1,
    common_template =
      d$Epithelial_common_template,
    u = d$u_tissue,
    v = d$v_tissue,
    u2 = d$u_tissue^2,
    v2 = d$v_tissue^2,
    uv = d$u_tissue * d$v_tissue
  )

  design_ok <- apply(
    design,
    1,
    function(x) all(is.finite(x))
  )

  fit_ok <- (
    d$component_eligible &
      design_ok &
      is.finite(d$Epithelial_CoSR_robust_z)
  )

  d$Epithelial_specific_CoSR_residual <-
    NA_real_

  if (sum(fit_ok) >= 30) {
    fit <- lm.fit(
      x = design[fit_ok, , drop = FALSE],
      y =
        d$Epithelial_CoSR_robust_z[fit_ok]
    )

    d$Epithelial_specific_CoSR_residual[
      fit_ok
    ] <- fit$residuals
  }

  d
}

# ------------------------------------------------------------
# 7. HC reference for epithelial-specific residual
#
# Section quantile -> biological-unit median -> HC-unit median.
# ------------------------------------------------------------
cat(
  "\n[05] Building HC reference for Epithelial-stress-specific residual...\n"
)

hc_info <- sample_info_all %>%
  filter(
    tolower(condition) == "control",
    FS == 0
  )

epi_hc_section_list <- list()

for (ii in seq_len(nrow(hc_info))) {
  info <- hc_info[ii, , drop = FALSE]

  cat("  HC:", info$sample, "\n")

  d <- load_step03_sample(info)
  d <- compute_epi_specific_residual(d)

  reliable <- (
    d$component_eligible &
      d$Epithelial_stress_reliable &
      is.finite(
        d$Epithelial_specific_CoSR_residual
      )
  )

  for (q in epi_residual_hc_quantiles) {
    epi_hc_section_list[[
      length(epi_hc_section_list) + 1L
    ]] <- data.frame(
      sample = info$sample,
      sample_safe = info$sample_safe,
      subject_alias = info$subject_alias,
      tissue_alias = info$tissue_alias,
      FS = info$FS,
      replicate = info$replicate,
      hc_quantile = q,
      n_reliable_spots = sum(reliable),
      section_threshold =
        safe_quantile(
          d$Epithelial_specific_CoSR_residual[
            reliable
          ],
          q
        ),
      stringsAsFactors = FALSE
    )
  }

  rm(d)
  invisible(gc())
}

epi_hc_section <- bind_rows(
  epi_hc_section_list
)

epi_hc_unit <- epi_hc_section %>%
  group_by(
    subject_alias,
    tissue_alias,
    FS,
    hc_quantile
  ) %>%
  summarise(
    n_sections = n(),
    unit_threshold =
      safe_numeric_median(section_threshold),
    .groups = "drop"
  )

epi_hc_reference <- epi_hc_unit %>%
  group_by(hc_quantile) %>%
  summarise(
    n_HC_units = n(),
    threshold_value =
      safe_numeric_median(unit_threshold),
    min_unit_threshold =
      min(unit_threshold, na.rm = TRUE),
    max_unit_threshold =
      max(unit_threshold, na.rm = TRUE),
    .groups = "drop"
  )

write.csv(
  epi_hc_section,
  file.path(
    dir_tables,
    "HC_section_epithelial_specific_residual_thresholds.csv"
  ),
  row.names = FALSE
)

write.csv(
  epi_hc_unit,
  file.path(
    dir_tables,
    "HC_biological_unit_epithelial_specific_residual_thresholds.csv"
  ),
  row.names = FALSE
)

write.csv(
  epi_hc_reference,
  file.path(
    dir_tables,
    "HC_reference_epithelial_specific_residual_thresholds.csv"
  ),
  row.names = FALSE
)

get_epi_threshold <- function(q_value) {
  x <- epi_hc_reference %>%
    filter(
      abs(hc_quantile - q_value) < 1e-12
    )

  if (nrow(x) != 1) return(NA_real_)
  x$threshold_value[1]
}

print(epi_hc_reference)

# ------------------------------------------------------------
# 8. Exact STExplorer-style local coupling
# ------------------------------------------------------------
fit_local_senmayo_ecm_coupling <- function(d) {
  eligible <- (
    d$component_eligible &
      is.finite(d$ECM_score) &
      is.finite(d$SenMayo_score) &
      is.finite(d$u_tissue) &
      is.finite(d$v_tissue)
  )

  d$ECM_score_z <- standardize_within(
    d$ECM_score,
    eligible
  )

  d$SenMayo_score_z <- standardize_within(
    d$SenMayo_score,
    eligible
  )

  model_ok <- (
    eligible &
      is.finite(d$ECM_score_z) &
      is.finite(d$SenMayo_score_z)
  )

  d$coupling_intercept <- NA_real_
  d$coupling_beta_ECM <- NA_real_
  d$coupling_localR2 <- NA_real_

  if (sum(model_ok) < 30) return(d)

  model_df <- data.frame(
    SenMayo_z = d$SenMayo_score_z[model_ok],
    ECM_z = d$ECM_score_z[model_ok],
    u_tissue = d$u_tissue[model_ok],
    v_tissue = d$v_tissue[model_ok],
    stringsAsFactors = FALSE
  )

  spdf <- SpatialPointsDataFrame(
    coords = cbind(
      model_df$u_tissue,
      model_df$v_tissue
    ),
    data = model_df,
    proj4string = CRS(as.character(NA))
  )

  fit <- tryCatch(
    {
      spgwr::gwr(
        SenMayo_z ~ ECM_z,
        data = spdf,
        adapt = main_adapt,
        gweight = spgwr::gwr.Gauss,
        hatmatrix = FALSE
      )
    },
    error = function(e) {
      message(
        "Coupling GWR failed for ",
        unique(d$sample),
        ": ",
        e$message
      )
      NULL
    }
  )

  if (is.null(fit)) return(d)

  fit_data <- fit$SDF@data

  d$coupling_intercept[model_ok] <-
    fit_data$`(Intercept)`

  d$coupling_beta_ECM[model_ok] <-
    fit_data$ECM_z

  d$coupling_localR2[model_ok] <-
    fit_data$localR2

  d
}

# ------------------------------------------------------------
# 9. Descriptive overlap metrics
# ------------------------------------------------------------
binary_overlap_metrics <- function(
    mask_a,
    mask_b,
    eligible,
    label_a,
    label_b
) {
  eligible <- as.logical(eligible)
  eligible[is.na(eligible)] <- FALSE

  a <- as.logical(mask_a)
  b <- as.logical(mask_b)

  a[is.na(a)] <- FALSE
  b[is.na(b)] <- FALSE

  a <- a & eligible
  b <- b & eligible

  n11 <- sum(a & b)
  n10 <- sum(a & !b & eligible)
  n01 <- sum(!a & b & eligible)
  n00 <- sum(!a & !b & eligible)

  union_n <- sum(a | b)
  a_n <- sum(a)
  b_n <- sum(b)

  # Haldane-Anscombe correction for descriptive odds ratio.
  odds_ratio <- (
    (n11 + 0.5) *
      (n00 + 0.5)
  ) / (
    (n10 + 0.5) *
      (n01 + 0.5)
  )

  data.frame(
    feature_a = label_a,
    feature_b = label_b,
    n_eligible = sum(eligible),
    n_a = a_n,
    n_b = b_n,
    n_both = n11,
    fraction_a = safe_fraction(a, eligible),
    fraction_b = safe_fraction(b, eligible),
    fraction_both = safe_fraction(a & b, eligible),
    fraction_a_overlapping_b =
      ifelse(a_n > 0, n11 / a_n, NA_real_),
    fraction_b_overlapping_a =
      ifelse(b_n > 0, n11 / b_n, NA_real_),
    jaccard =
      ifelse(union_n > 0, n11 / union_n, NA_real_),
    descriptive_odds_ratio = odds_ratio,
    stringsAsFactors = FALSE
  )
}

four_state_metrics <- function(
    mask_a,
    mask_b,
    eligible,
    label_a,
    label_b
) {
  eligible <- as.logical(eligible)
  eligible[is.na(eligible)] <- FALSE

  a <- as.logical(mask_a)
  b <- as.logical(mask_b)

  a[is.na(a)] <- FALSE
  b[is.na(b)] <- FALSE

  a <- a & eligible
  b <- b & eligible

  data.frame(
    feature_a = label_a,
    feature_b = label_b,
    n_eligible = sum(eligible),
    fraction_neither =
      safe_fraction(!a & !b, eligible),
    fraction_a_only =
      safe_fraction(a & !b, eligible),
    fraction_b_only =
      safe_fraction(!a & b, eligible),
    fraction_both =
      safe_fraction(a & b, eligible),
    stringsAsFactors = FALSE
  )
}

# ------------------------------------------------------------
# 10. H&E plotting helpers
# ------------------------------------------------------------
read_lowres_image <- function(sample_safe_value) {
  image_file <- file.path(
    spaceranger_root,
    sample_safe_value,
    "spatial",
    "tissue_lowres_image.png"
  )

  if (!file.exists(image_file)) return(NULL)

  img <- png::readPNG(image_file)

  list(
    image_file = image_file,
    img = img,
    img_h = dim(img)[1],
    img_w = dim(img)[2]
  )
}

add_plot_coordinates <- function(d, img_h) {
  d$plot_x <- d$pixel_x_lowres
  d$plot_y <- img_h - d$pixel_y_lowres
  d
}

plot_coupling_map <- function(
    d,
    he,
    file_path
) {
  if (is.null(he)) return(FALSE)

  dp <- add_plot_coordinates(d, he$img_h)

  reliable <- (
    dp$component_eligible &
      is.finite(dp$coupling_beta_ECM) &
      is.finite(dp$coupling_localR2) &
      dp$coupling_localR2 >=
        primary_coupling_localR2
  )

  high <- (
    reliable &
      dp$coupling_beta_ECM >
        primary_coupling_beta
  )

  color_upper <- safe_quantile(
    dp$coupling_beta_ECM[reliable],
    0.99
  )

  color_lower <- safe_quantile(
    dp$coupling_beta_ECM[reliable],
    0.01
  )

  if (!is.finite(color_lower)) color_lower <- -1
  if (!is.finite(color_upper)) color_upper <- 1

  max_abs <- max(
    abs(c(color_lower, color_upper)),
    na.rm = TRUE
  )

  p <- ggplot() +
    annotation_raster(
      he$img,
      xmin = 0,
      xmax = he$img_w,
      ymin = 0,
      ymax = he$img_h
    ) +
    geom_point(
      data = dp,
      aes(x = plot_x, y = plot_y),
      color = "grey76",
      size = 0.45,
      alpha = 0.28
    ) +
    geom_point(
      data = dp[reliable, , drop = FALSE],
      aes(
        x = plot_x,
        y = plot_y,
        color = coupling_beta_ECM
      ),
      size = 0.78,
      alpha = 0.90
    ) +
    geom_point(
      data = dp[high, , drop = FALSE],
      aes(x = plot_x, y = plot_y),
      shape = 21,
      fill = NA,
      color = "#00FFFF",
      stroke = 0.45,
      size = 1.15
    ) +
    coord_fixed(
      xlim = c(0, he$img_w),
      ylim = c(0, he$img_h),
      expand = FALSE
    ) +
    scale_color_gradient2(
      low = "#2166AC",
      mid = "white",
      high = "#B2182B",
      midpoint = 0,
      limits = c(-max_abs, max_abs),
      oob = scales::squish,
      name = "Local standardized\nECM coefficient"
    ) +
    labs(
      title = paste0(
        unique(dp$tissue_alias),
        " | ",
        unique(dp$sample),
        " | FS",
        unique(dp$FS),
        " | SenMayo ~ ECM coupling"
      ),
      subtitle = paste0(
        "Cyan: beta > ",
        primary_coupling_beta,
        " and localR2 >= ",
        primary_coupling_localR2,
        "; high fraction = ",
        sprintf("%.1f", 100 * mean(high)),
        "%"
      )
    ) +
    theme_void(
      base_size = 11,
      base_family = "Arial"
    ) +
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
    width = 7.2,
    height = 6.2,
    dpi = 300,
    bg = "white"
  )

  TRUE
}

plot_state_comparison_map <- function(
    d,
    he,
    mask_a,
    mask_b,
    label_a,
    label_b,
    file_path
) {
  if (is.null(he)) return(FALSE)

  dp <- add_plot_coordinates(d, he$img_h)

  eligible <- dp$component_eligible

  a <- as.logical(mask_a)
  b <- as.logical(mask_b)

  a[is.na(a)] <- FALSE
  b[is.na(b)] <- FALSE

  state <- rep("Neither", nrow(dp))
  state[a & !b & eligible] <- paste0(label_a, " only")
  state[!a & b & eligible] <- paste0(label_b, " only")
  state[a & b & eligible] <- "Both"
  state[!eligible] <- NA_character_

  state_levels <- c(
    "Neither",
    paste0(label_a, " only"),
    paste0(label_b, " only"),
    "Both"
  )

  dp$state <- factor(
    state,
    levels = state_levels
  )

  p <- ggplot() +
    annotation_raster(
      he$img,
      xmin = 0,
      xmax = he$img_w,
      ymin = 0,
      ymax = he$img_h
    ) +
    geom_point(
      data = dp[
        !is.na(dp$state),
        ,
        drop = FALSE
      ],
      aes(
        x = plot_x,
        y = plot_y,
        color = state
      ),
      size = 0.78,
      alpha = 0.88
    ) +
    coord_fixed(
      xlim = c(0, he$img_w),
      ylim = c(0, he$img_h),
      expand = FALSE
    ) +
    scale_color_manual(
      values = c(
        "Neither" = "grey78",
        setNames("#1B9E77", paste0(label_a, " only")),
        setNames("#D95F02", paste0(label_b, " only")),
        "Both" = "#7570B3"
      ),
      drop = FALSE,
      name = "Spatial state"
    ) +
    labs(
      title = paste0(
        unique(dp$tissue_alias),
        " | ",
        unique(dp$sample),
        " | FS",
        unique(dp$FS)
      ),
      subtitle = paste0(
        label_a,
        " versus ",
        label_b
      )
    ) +
    theme_void(
      base_size = 11,
      base_family = "Arial"
    ) +
    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold"
      ),
      plot.subtitle = element_text(
        hjust = 0.5,
        size = 9
      )
    )

  ggsave(
    file_path,
    p,
    width = 7.2,
    height = 6.2,
    dpi = 300,
    bg = "white"
  )

  TRUE
}

# ------------------------------------------------------------
# 11. Main section analysis
# ------------------------------------------------------------
cat("\n[05] Fitting local SenMayo-ECM coupling...\n")

section_metrics_list <- list()
coupling_sensitivity_list <- list()
epi_threshold_sensitivity_list <- list()
overlap_list <- list()
state_list <- list()

for (ii in seq_len(nrow(sample_info_analysis))) {
  info <- sample_info_analysis[ii, , drop = FALSE]

  cat("\n[05] Sample:", info$sample, "\n")

  d <- load_step03_sample(info)
  d <- compute_epi_specific_residual(d)
  d <- fit_local_senmayo_ecm_coupling(d)

  primary_epi_threshold <- get_epi_threshold(
    primary_epi_residual_hc_quantile
  )

  d$Epithelial_specific_active <- (
    d$component_eligible &
      d$Epithelial_stress_reliable &
      is.finite(
        d$Epithelial_specific_CoSR_residual
      ) &
      is.finite(primary_epi_threshold) &
      d$Epithelial_specific_CoSR_residual >
        primary_epi_threshold
  )

  d$coupling_reliable_primary <- (
    d$component_eligible &
      is.finite(d$coupling_beta_ECM) &
      is.finite(d$coupling_localR2) &
      d$coupling_localR2 >=
        primary_coupling_localR2
  )

  d$coupling_high_primary <- (
    d$coupling_reliable_primary &
      d$coupling_beta_ECM >
        primary_coupling_beta
  )

  eligible <- d$component_eligible

  section_metrics_list[[
    length(section_metrics_list) + 1L
  ]] <- data.frame(
    sample = info$sample,
    sample_safe = info$sample_safe,
    condition = info$condition,
    subject_alias = info$subject_alias,
    tissue_alias = info$tissue_alias,
    FS = info$FS,
    replicate = info$replicate,
    n_spots = nrow(d),
    n_component_eligible = sum(eligible),
    mean_ECM_score =
      safe_mean(d$ECM_score[eligible]),
    mean_SenMayo_score =
      safe_mean(d$SenMayo_score[eligible]),
    mean_Epithelial_stress_score =
      safe_mean(
        d$Epithelial_stress_score[eligible]
      ),
    global_score_rho_ECM_SenMayo =
      safe_spearman(
        d$ECM_score[eligible],
        d$SenMayo_score[eligible],
        minimum_n = 30L
      ),
    n_coupling_reliable =
      sum(d$coupling_reliable_primary),
    fraction_coupling_reliable =
      safe_fraction(
        d$coupling_reliable_primary,
        eligible
      ),
    median_coupling_beta =
      safe_median(
        d$coupling_beta_ECM[
          d$coupling_reliable_primary
        ]
      ),
    q90_coupling_beta =
      safe_quantile(
        d$coupling_beta_ECM[
          d$coupling_reliable_primary
        ],
        0.90
      ),
    fraction_positive_coupling =
      safe_fraction(
        d$coupling_reliable_primary &
          d$coupling_beta_ECM > 0,
        eligible
      ),
    fraction_coupling_high =
      safe_fraction(
        d$coupling_high_primary,
        eligible
      ),
    fraction_ECM_CoSR_active =
      safe_fraction(
        d$ECM_CoSR_active,
        eligible
      ),
    fraction_SenMayo_CoSR_active =
      safe_fraction(
        d$SenMayo_CoSR_active,
        eligible
      ),
    fraction_Epithelial_specific_active =
      safe_fraction(
        d$Epithelial_specific_active,
        eligible
      ),
    median_Epithelial_specific_residual =
      safe_median(
        d$Epithelial_specific_CoSR_residual[
          d$Epithelial_stress_reliable &
            eligible
        ]
      ),
    q90_Epithelial_specific_residual =
      safe_quantile(
        d$Epithelial_specific_CoSR_residual[
          d$Epithelial_stress_reliable &
            eligible
        ],
        0.90
      ),
    stringsAsFactors = FALSE
  )

  # Coupling threshold sensitivity.
  for (r2_cut in coupling_localR2_cutoffs) {
    coupling_reliable <- (
      eligible &
        is.finite(d$coupling_beta_ECM) &
        is.finite(d$coupling_localR2) &
        d$coupling_localR2 >= r2_cut
    )

    for (beta_cut in coupling_beta_thresholds) {
      coupling_high <- (
        coupling_reliable &
          d$coupling_beta_ECM > beta_cut
      )

      coupling_sensitivity_list[[
        length(coupling_sensitivity_list) + 1L
      ]] <- data.frame(
        sample = info$sample,
        sample_safe = info$sample_safe,
        condition = info$condition,
        subject_alias = info$subject_alias,
        tissue_alias = info$tissue_alias,
        FS = info$FS,
        replicate = info$replicate,
        coupling_localR2_cutoff = r2_cut,
        coupling_beta_threshold = beta_cut,
        n_coupling_reliable =
          sum(coupling_reliable),
        fraction_coupling_reliable =
          safe_fraction(
            coupling_reliable,
            eligible
          ),
        fraction_coupling_high =
          safe_fraction(
            coupling_high,
            eligible
          ),
        median_coupling_beta =
          safe_median(
            d$coupling_beta_ECM[
              coupling_reliable
            ]
          ),
        q90_coupling_beta =
          safe_quantile(
            d$coupling_beta_ECM[
              coupling_reliable
            ],
            0.90
          ),
        stringsAsFactors = FALSE
      )
    }
  }

  # Epithelial residual HC-threshold sensitivity.
  for (q in epi_residual_hc_quantiles) {
    threshold_q <- get_epi_threshold(q)

    epi_active_q <- (
      eligible &
        d$Epithelial_stress_reliable &
        is.finite(
          d$Epithelial_specific_CoSR_residual
        ) &
        is.finite(threshold_q) &
        d$Epithelial_specific_CoSR_residual >
          threshold_q
    )

    epi_threshold_sensitivity_list[[
      length(epi_threshold_sensitivity_list) + 1L
    ]] <- data.frame(
      sample = info$sample,
      sample_safe = info$sample_safe,
      condition = info$condition,
      subject_alias = info$subject_alias,
      tissue_alias = info$tissue_alias,
      FS = info$FS,
      replicate = info$replicate,
      hc_quantile = q,
      hc_threshold = threshold_q,
      fraction_Epithelial_specific_active =
        safe_fraction(
          epi_active_q,
          eligible
        ),
      stringsAsFactors = FALSE
    )
  }

  pair_definitions <- list(
    coupling_vs_ECM_CoSR = list(
      a = d$coupling_high_primary,
      b = d$ECM_CoSR_active,
      label_a = "Coupling_high",
      label_b = "ECM_CoSR_active"
    ),
    coupling_vs_Epithelial_specific = list(
      a = d$coupling_high_primary,
      b = d$Epithelial_specific_active,
      label_a = "Coupling_high",
      label_b = "Epithelial_specific_active"
    ),
    coupling_vs_SenMayo_CoSR = list(
      a = d$coupling_high_primary,
      b = d$SenMayo_CoSR_active,
      label_a = "Coupling_high",
      label_b = "SenMayo_CoSR_active"
    ),
    ECM_CoSR_vs_Epithelial_specific = list(
      a = d$ECM_CoSR_active,
      b = d$Epithelial_specific_active,
      label_a = "ECM_CoSR_active",
      label_b = "Epithelial_specific_active"
    )
  )

  for (pair_name in names(pair_definitions)) {
    pair <- pair_definitions[[pair_name]]

    overlap <- binary_overlap_metrics(
      mask_a = pair$a,
      mask_b = pair$b,
      eligible = eligible,
      label_a = pair$label_a,
      label_b = pair$label_b
    )

    overlap$sample <- info$sample
    overlap$sample_safe <- info$sample_safe
    overlap$condition <- info$condition
    overlap$subject_alias <- info$subject_alias
    overlap$tissue_alias <- info$tissue_alias
    overlap$FS <- info$FS
    overlap$replicate <- info$replicate
    overlap$comparison <- pair_name

    overlap_list[[
      length(overlap_list) + 1L
    ]] <- overlap

    states <- four_state_metrics(
      mask_a = pair$a,
      mask_b = pair$b,
      eligible = eligible,
      label_a = pair$label_a,
      label_b = pair$label_b
    )

    states$sample <- info$sample
    states$sample_safe <- info$sample_safe
    states$condition <- info$condition
    states$subject_alias <- info$subject_alias
    states$tissue_alias <- info$tissue_alias
    states$FS <- info$FS
    states$replicate <- info$replicate
    states$comparison <- pair_name

    state_list[[
      length(state_list) + 1L
    ]] <- states
  }

  keep_spot_columns <- c(
    "sample",
    "sample_safe",
    "condition",
    "subject_alias",
    "tissue_alias",
    "FS",
    "replicate",
    "barcode",
    "u_tissue",
    "v_tissue",
    "array_row",
    "array_col",
    "pixel_x_lowres",
    "pixel_y_lowres",
    "component_eligible",
    "ECM_score",
    "SenMayo_score",
    "Epithelial_stress_score",
    "ECM_score_z",
    "SenMayo_score_z",
    "coupling_beta_ECM",
    "coupling_localR2",
    "coupling_reliable_primary",
    "coupling_high_primary",
    "ECM_CoSR_norm",
    "SenMayo_CoSR_norm",
    "ECM_CoSR_active",
    "SenMayo_CoSR_active",
    "Epithelial_stress_CoSR_norm",
    "Epithelial_common_template",
    "Epithelial_CoSR_robust_z",
    "Epithelial_specific_CoSR_residual",
    "Epithelial_stress_reliable",
    "Epithelial_specific_active"
  )

  saveRDS(
    d[, keep_spot_columns, drop = FALSE],
    file.path(
      dir_spot,
      paste0(
        info$sample_safe,
        "_coupling_and_CoSR_spot_metrics.rds"
      )
    )
  )

  # Representative maps.
  if (
    info$sample_safe %in%
      representative_map_samples
  ) {
    he <- read_lowres_image(
      info$sample_safe
    )

    plot_coupling_map(
      d = d,
      he = he,
      file_path = file.path(
        dir_maps,
        paste0(
          info$tissue_alias,
          "_",
          info$sample_safe,
          "_FS",
          info$FS,
          "_SenMayo_ECM_coupling.png"
        )
      )
    )

    plot_state_comparison_map(
      d = d,
      he = he,
      mask_a = d$coupling_high_primary,
      mask_b = d$ECM_CoSR_active,
      label_a = "Coupling",
      label_b = "ECM remodeling",
      file_path = file.path(
        dir_maps,
        paste0(
          info$tissue_alias,
          "_",
          info$sample_safe,
          "_FS",
          info$FS,
          "_coupling_vs_ECM_CoSR_states.png"
        )
      )
    )

    plot_state_comparison_map(
      d = d,
      he = he,
      mask_a = d$coupling_high_primary,
      mask_b = d$Epithelial_specific_active,
      label_a = "Coupling",
      label_b = "Epithelial specific",
      file_path = file.path(
        dir_maps,
        paste0(
          info$tissue_alias,
          "_",
          info$sample_safe,
          "_FS",
          info$FS,
          "_coupling_vs_Epithelial_specific_states.png"
        )
      )
    )
  }

  rm(d)
  invisible(gc())
}

section_metrics <- bind_rows(
  section_metrics_list
)

coupling_sensitivity <- bind_rows(
  coupling_sensitivity_list
)

epi_threshold_sensitivity <- bind_rows(
  epi_threshold_sensitivity_list
)

section_overlap <- bind_rows(
  overlap_list
)

section_states <- bind_rows(
  state_list
)

write.csv(
  section_metrics,
  file.path(
    dir_tables,
    "section_level_burden_coupling_remodeling_metrics.csv"
  ),
  row.names = FALSE
)

write.csv(
  coupling_sensitivity,
  file.path(
    dir_tables,
    "section_level_coupling_threshold_sensitivity.csv"
  ),
  row.names = FALSE
)

write.csv(
  epi_threshold_sensitivity,
  file.path(
    dir_tables,
    "section_level_epithelial_residual_threshold_sensitivity.csv"
  ),
  row.names = FALSE
)

write.csv(
  section_overlap,
  file.path(
    dir_tables,
    "section_level_spatial_overlap_metrics.csv"
  ),
  row.names = FALSE
)

write.csv(
  section_states,
  file.path(
    dir_tables,
    "section_level_four_state_fractions.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 12. Biological-unit aggregation
# ------------------------------------------------------------
section_metric_columns <- setdiff(
  colnames(section_metrics),
  c(
    "sample",
    "sample_safe",
    "condition",
    "subject_alias",
    "tissue_alias",
    "FS",
    "replicate"
  )
)

biological_unit_metrics <- section_metrics %>%
  group_by(
    subject_alias,
    tissue_alias,
    FS,
    condition
  ) %>%
  summarise(
    n_sections = n(),
    across(
      all_of(section_metric_columns),
      safe_numeric_median
    ),
    .groups = "drop"
  )

write.csv(
  biological_unit_metrics,
  file.path(
    dir_tables,
    "biological_unit_burden_coupling_remodeling_metrics.csv"
  ),
  row.names = FALSE
)

overlap_numeric_columns <- c(
  "n_eligible",
  "n_a",
  "n_b",
  "n_both",
  "fraction_a",
  "fraction_b",
  "fraction_both",
  "fraction_a_overlapping_b",
  "fraction_b_overlapping_a",
  "jaccard",
  "descriptive_odds_ratio"
)

biological_unit_overlap <- section_overlap %>%
  group_by(
    subject_alias,
    tissue_alias,
    FS,
    condition,
    comparison,
    feature_a,
    feature_b
  ) %>%
  summarise(
    n_sections = n(),
    across(
      all_of(overlap_numeric_columns),
      safe_numeric_median
    ),
    .groups = "drop"
  )

write.csv(
  biological_unit_overlap,
  file.path(
    dir_tables,
    "biological_unit_spatial_overlap_metrics.csv"
  ),
  row.names = FALSE
)

state_numeric_columns <- c(
  "n_eligible",
  "fraction_neither",
  "fraction_a_only",
  "fraction_b_only",
  "fraction_both"
)

biological_unit_states <- section_states %>%
  group_by(
    subject_alias,
    tissue_alias,
    FS,
    condition,
    comparison,
    feature_a,
    feature_b
  ) %>%
  summarise(
    n_sections = n(),
    across(
      all_of(state_numeric_columns),
      safe_numeric_median
    ),
    .groups = "drop"
  )

write.csv(
  biological_unit_states,
  file.path(
    dir_tables,
    "biological_unit_four_state_fractions.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 13. Stage summaries
# ------------------------------------------------------------
primary_metric_names <- c(
  "mean_ECM_score",
  "mean_SenMayo_score",
  "mean_Epithelial_stress_score",
  "fraction_coupling_reliable",
  "median_coupling_beta",
  "q90_coupling_beta",
  "fraction_positive_coupling",
  "fraction_coupling_high",
  "fraction_ECM_CoSR_active",
  "fraction_SenMayo_CoSR_active",
  "fraction_Epithelial_specific_active",
  "q90_Epithelial_specific_residual"
)

stage_summary_list <- list()

for (metric_name in primary_metric_names) {
  d_metric <- biological_unit_metrics %>%
    select(
      subject_alias,
      tissue_alias,
      FS,
      condition,
      value = all_of(metric_name)
    )

  stage_summary_list[[
    length(stage_summary_list) + 1L
  ]] <- d_metric %>%
    group_by(FS, condition) %>%
    summarise(
      metric = metric_name,
      n_biological_units =
        sum(is.finite(value)),
      median =
        safe_numeric_median(value),
      q25 =
        safe_numeric_q25(value),
      q75 =
        safe_numeric_q75(value),
      .groups = "drop"
    )
}

stage_summary <- bind_rows(
  stage_summary_list
)

write.csv(
  stage_summary,
  file.path(
    dir_tables,
    "stage_summary_burden_coupling_remodeling.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 14. Cross-axis nonredundancy
#
# Pairwise correlations are descriptive because the number of independent
# subjects is small. Results are reported for all units and IPF only.
# ------------------------------------------------------------
axis_columns <- c(
  ECM_burden = "mean_ECM_score",
  SenMayo_burden = "mean_SenMayo_score",
  Epithelial_burden =
    "mean_Epithelial_stress_score",
  local_coupling = "fraction_coupling_high",
  ECM_remodeling = "fraction_ECM_CoSR_active",
  SenMayo_remodeling =
    "fraction_SenMayo_CoSR_active",
  Epithelial_specific_remodeling =
    "fraction_Epithelial_specific_active"
)

pairwise_axis_list <- list()

axis_names <- names(axis_columns)

for (scope_name in c("all_units", "IPF_only")) {
  d_scope <- if (scope_name == "IPF_only") {
    biological_unit_metrics %>%
      filter(tolower(condition) == "ipf")
  } else {
    biological_unit_metrics
  }

  for (i in seq_along(axis_names)) {
    for (j in seq_along(axis_names)) {
      if (j <= i) next

      axis_a <- axis_names[i]
      axis_b <- axis_names[j]

      col_a <- axis_columns[[axis_a]]
      col_b <- axis_columns[[axis_b]]

      pairwise_axis_list[[
        length(pairwise_axis_list) + 1L
      ]] <- data.frame(
        scope = scope_name,
        axis_a = axis_a,
        axis_b = axis_b,
        n_biological_units =
          sum(
            is.finite(d_scope[[col_a]]) &
              is.finite(d_scope[[col_b]])
          ),
        spearman =
          safe_spearman(
            d_scope[[col_a]],
            d_scope[[col_b]]
          ),
        stringsAsFactors = FALSE
      )
    }
  }
}

pairwise_axis_correlations <- bind_rows(
  pairwise_axis_list
)

write.csv(
  pairwise_axis_correlations,
  file.path(
    dir_tables,
    "biological_unit_cross_axis_correlations.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 15. Burden-adjusted spatial phenotypes
#
# These residuals test whether coupling/remodeling remains unusual after
# accounting for the corresponding mean program scores. They are not used
# as causal estimates.
# ------------------------------------------------------------
burden_adjustment_list <- list()

adjustment_definitions <- list(
  coupling = list(
    outcome = "fraction_coupling_high",
    predictors = c(
      "mean_ECM_score",
      "mean_SenMayo_score"
    )
  ),
  ECM_remodeling = list(
    outcome = "fraction_ECM_CoSR_active",
    predictors = c("mean_ECM_score")
  ),
  Epithelial_specific_remodeling = list(
    outcome =
      "fraction_Epithelial_specific_active",
    predictors = c(
      "mean_Epithelial_stress_score"
    )
  )
)

for (scope_name in c("all_units", "IPF_only")) {
  d_scope <- if (scope_name == "IPF_only") {
    biological_unit_metrics %>%
      filter(tolower(condition) == "ipf")
  } else {
    biological_unit_metrics
  }

  for (
    phenotype_name in
      names(adjustment_definitions)
  ) {
    definition <-
      adjustment_definitions[[
        phenotype_name
      ]]

    needed_columns <- c(
      definition$outcome,
      definition$predictors
    )

    ok <- apply(
      d_scope[
        ,
        needed_columns,
        drop = FALSE
      ],
      1,
      function(x) {
        all(is.finite(as.numeric(x)))
      }
    )

    if (
      sum(ok) <
        length(needed_columns) + 4
    ) {
      next
    }

    formula_text <- paste(
      definition$outcome,
      "~",
      paste(
        definition$predictors,
        collapse = " + "
      )
    )

    fit <- lm(
      as.formula(formula_text),
      data = d_scope[ok, , drop = FALSE]
    )

    d_out <- d_scope[ok, , drop = FALSE]

    d_out$scope <- scope_name
    d_out$spatial_phenotype <-
      phenotype_name
    d_out$observed_value <-
      d_out[[definition$outcome]]
    d_out$expected_from_burden <-
      fitted(fit)
    d_out$burden_adjusted_residual <-
      residuals(fit)
    d_out$model_R2 <-
      summary(fit)$r.squared

    burden_adjustment_list[[
      length(burden_adjustment_list) + 1L
    ]] <- d_out
  }
}

burden_adjusted <- bind_rows(
  burden_adjustment_list
)

write.csv(
  burden_adjusted,
  file.path(
    dir_tables,
    "burden_adjusted_spatial_phenotypes.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 16. Subject-cluster bootstrap: IPF minus HC differences
# ------------------------------------------------------------
cluster_bootstrap_difference <- function(
    d,
    metric_name,
    n_boot
) {
  hc_subjects <- unique(
    d$subject_alias[
      tolower(d$condition) == "control"
    ]
  )

  ipf_subjects <- unique(
    d$subject_alias[
      tolower(d$condition) == "ipf"
    ]
  )

  observed <- (
    safe_median(
      d[[metric_name]][
        tolower(d$condition) == "ipf"
      ]
    ) -
      safe_median(
        d[[metric_name]][
          tolower(d$condition) == "control"
        ]
      )
  )

  if (
    length(hc_subjects) < 2 ||
      length(ipf_subjects) < 2
  ) {
    return(c(
      observed = observed,
      bootstrap_median = NA_real_,
      ci_low = NA_real_,
      ci_high = NA_real_
    ))
  }

  boot_values <- rep(
    NA_real_,
    n_boot
  )

  for (b in seq_len(n_boot)) {
    sampled_hc <- sample(
      hc_subjects,
      size = length(hc_subjects),
      replace = TRUE
    )

    sampled_ipf <- sample(
      ipf_subjects,
      size = length(ipf_subjects),
      replace = TRUE
    )

    hc_values <- unlist(
      lapply(
        sampled_hc,
        function(subject_value) {
          d[[metric_name]][
            d$subject_alias ==
              subject_value &
              tolower(d$condition) ==
                "control"
          ]
        }
      ),
      use.names = FALSE
    )

    ipf_values <- unlist(
      lapply(
        sampled_ipf,
        function(subject_value) {
          d[[metric_name]][
            d$subject_alias ==
              subject_value &
              tolower(d$condition) ==
                "ipf"
          ]
        }
      ),
      use.names = FALSE
    )

    boot_values[b] <- (
      safe_median(ipf_values) -
        safe_median(hc_values)
    )
  }

  boot_values <- boot_values[
    is.finite(boot_values)
  ]

  c(
    observed = observed,
    bootstrap_median =
      safe_median(boot_values),
    ci_low =
      safe_quantile(boot_values, 0.025),
    ci_high =
      safe_quantile(boot_values, 0.975)
  )
}

bootstrap_metric_names <- c(
  "mean_ECM_score",
  "mean_SenMayo_score",
  "mean_Epithelial_stress_score",
  "fraction_coupling_high",
  "fraction_ECM_CoSR_active",
  "fraction_SenMayo_CoSR_active",
  "fraction_Epithelial_specific_active"
)

bootstrap_list <- list()

for (metric_name in bootstrap_metric_names) {
  boot <- cluster_bootstrap_difference(
    d = biological_unit_metrics,
    metric_name = metric_name,
    n_boot = n_bootstrap
  )

  bootstrap_list[[
    length(bootstrap_list) + 1L
  ]] <- data.frame(
    metric = metric_name,
    observed_IPF_minus_HC =
      boot[["observed"]],
    bootstrap_median =
      boot[["bootstrap_median"]],
    bootstrap_ci_low =
      boot[["ci_low"]],
    bootstrap_ci_high =
      boot[["ci_high"]],
    n_bootstrap = n_bootstrap,
    stringsAsFactors = FALSE
  )
}

bootstrap_results <- bind_rows(
  bootstrap_list
)

write.csv(
  bootstrap_results,
  file.path(
    dir_tables,
    "subject_cluster_bootstrap_IPF_minus_HC.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 17. Sensitivity summaries
# ------------------------------------------------------------
coupling_sensitivity_unit <-
  coupling_sensitivity %>%
  group_by(
    subject_alias,
    tissue_alias,
    FS,
    condition,
    coupling_localR2_cutoff,
    coupling_beta_threshold
  ) %>%
  summarise(
    n_sections = n(),
    fraction_coupling_reliable =
      safe_numeric_median(
        fraction_coupling_reliable
      ),
    fraction_coupling_high =
      safe_numeric_median(
        fraction_coupling_high
      ),
    median_coupling_beta =
      safe_numeric_median(
        median_coupling_beta
      ),
    q90_coupling_beta =
      safe_numeric_median(
        q90_coupling_beta
      ),
    .groups = "drop"
  )

coupling_sensitivity_stage <-
  coupling_sensitivity_unit %>%
  group_by(
    FS,
    condition,
    coupling_localR2_cutoff,
    coupling_beta_threshold
  ) %>%
  summarise(
    n_biological_units = n(),
    median_fraction_coupling_high =
      safe_numeric_median(
        fraction_coupling_high
      ),
    q25_fraction_coupling_high =
      safe_numeric_q25(
        fraction_coupling_high
      ),
    q75_fraction_coupling_high =
      safe_numeric_q75(
        fraction_coupling_high
      ),
    median_coupling_beta =
      safe_numeric_median(
        median_coupling_beta
      ),
    .groups = "drop"
  )

write.csv(
  coupling_sensitivity_unit,
  file.path(
    dir_tables,
    "biological_unit_coupling_threshold_sensitivity.csv"
  ),
  row.names = FALSE
)

write.csv(
  coupling_sensitivity_stage,
  file.path(
    dir_tables,
    "stage_summary_coupling_threshold_sensitivity.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 18. Summary plots
# ------------------------------------------------------------
plot_long <- biological_unit_metrics %>%
  select(
    subject_alias,
    tissue_alias,
    FS,
    condition,
    mean_ECM_score,
    mean_SenMayo_score,
    mean_Epithelial_stress_score,
    fraction_coupling_high,
    fraction_ECM_CoSR_active,
    fraction_SenMayo_CoSR_active,
    fraction_Epithelial_specific_active
  ) %>%
  tidyr::pivot_longer(
    cols = c(
      mean_ECM_score,
      mean_SenMayo_score,
      mean_Epithelial_stress_score,
      fraction_coupling_high,
      fraction_ECM_CoSR_active,
      fraction_SenMayo_CoSR_active,
      fraction_Epithelial_specific_active
    ),
    names_to = "metric",
    values_to = "value"
  ) %>%
  mutate(
    FS_label = factor(
      paste0("FS", FS),
      levels = paste0("FS", 0:3)
    )
  )

p_stage <- ggplot(
  plot_long,
  aes(
    x = FS_label,
    y = value,
    shape = subject_alias
  )
) +
  geom_point(
    size = 2.1,
    alpha = 0.82,
    position = position_jitter(
      width = 0.08
    )
  ) +
  facet_wrap(
    ~ metric,
    scales = "free_y",
    ncol = 3
  ) +
  labs(
    title =
      "Burden, local coupling and CoSR remodeling across fibrosis stages",
    x = "Pathologist fibrosis stage",
    y = NULL,
    shape = "Subject"
  ) +
  theme_classic(
    base_size = 10.5,
    base_family = "Arial"
  ) +
  theme(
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
    "stage_comparison_burden_coupling_remodeling.png"
  ),
  p_stage,
  width = 11,
  height = 8,
  dpi = 300,
  bg = "white"
)

overlap_plot_data <- biological_unit_overlap %>%
  mutate(
    FS_label = factor(
      paste0("FS", FS),
      levels = paste0("FS", 0:3)
    )
  )

p_overlap <- ggplot(
  overlap_plot_data,
  aes(
    x = FS_label,
    y = jaccard,
    shape = subject_alias
  )
) +
  geom_point(
    size = 2.1,
    alpha = 0.82,
    position = position_jitter(
      width = 0.08
    )
  ) +
  facet_wrap(
    ~ comparison,
    scales = "free_y",
    ncol = 2
  ) +
  labs(
    title =
      "Spatial overlap between coupling and remodeling states",
    x = "Pathologist fibrosis stage",
    y = "Jaccard overlap",
    shape = "Subject"
  ) +
  theme_classic(
    base_size = 10.5,
    base_family = "Arial"
  ) +
  theme(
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
    "stage_comparison_spatial_overlap.png"
  ),
  p_overlap,
  width = 10,
  height = 7,
  dpi = 300,
  bg = "white"
)

p_coupling_sensitivity <- ggplot(
  coupling_sensitivity_stage,
  aes(
    x = factor(coupling_beta_threshold),
    y = median_fraction_coupling_high,
    group = factor(
      coupling_localR2_cutoff
    ),
    linetype = factor(
      coupling_localR2_cutoff
    )
  )
) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 1.8) +
  facet_wrap(
    ~ paste0("FS", FS),
    ncol = 2,
    scales = "free_y"
  ) +
  labs(
    title =
      "Sensitivity of coupling-high tissue fraction",
    x = "Standardized local ECM coefficient threshold",
    y = "Median coupling-high fraction",
    linetype = "Local R2 cutoff"
  ) +
  theme_classic(
    base_size = 10.5,
    base_family = "Arial"
  ) +
  theme(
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
    "coupling_threshold_sensitivity.png"
  ),
  p_coupling_sensitivity,
  width = 8.5,
  height = 6.7,
  dpi = 300,
  bg = "white"
)

# ------------------------------------------------------------
# 19. Run manifest
# ------------------------------------------------------------
run_manifest <- data.frame(
  parameter = c(
    "mode",
    "main_adapt",
    "coupling_beta_thresholds",
    "primary_coupling_beta",
    "coupling_localR2_cutoffs",
    "primary_coupling_localR2",
    "epi_residual_hc_quantiles",
    "primary_epi_residual_hc_quantile",
    "n_bootstrap"
  ),
  value = c(
    ifelse(
      quick_test,
      "quick_test",
      "full"
    ),
    as.character(main_adapt),
    paste(
      coupling_beta_thresholds,
      collapse = ";"
    ),
    as.character(
      primary_coupling_beta
    ),
    paste(
      coupling_localR2_cutoffs,
      collapse = ";"
    ),
    as.character(
      primary_coupling_localR2
    ),
    paste(
      epi_residual_hc_quantiles,
      collapse = ";"
    ),
    as.character(
      primary_epi_residual_hc_quantile
    ),
    as.character(n_bootstrap)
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

cat("\n[05] Done.\n")
cat("Output root:", out_root, "\n")
cat(
  "Sections analyzed:",
  nrow(section_metrics),
  "\n"
)
cat(
  "Biological units:",
  nrow(biological_unit_metrics),
  "\n"
)
cat(
  "Spot-level output files:",
  length(
    list.files(
      dir_spot,
      pattern = "\\.rds$"
    )
  ),
  "\n"
)

cat("\nMost important outputs:\n")
cat(
  "1) biological_unit_burden_coupling_remodeling_metrics.csv\n",
  "2) stage_summary_burden_coupling_remodeling.csv\n",
  "3) biological_unit_spatial_overlap_metrics.csv\n",
  "4) biological_unit_four_state_fractions.csv\n",
  "5) biological_unit_cross_axis_correlations.csv\n",
  "6) burden_adjusted_spatial_phenotypes.csv\n",
  "7) subject_cluster_bootstrap_IPF_minus_HC.csv\n",
  "8) stage_summary_coupling_threshold_sensitivity.csv\n",
  sep = ""
)
