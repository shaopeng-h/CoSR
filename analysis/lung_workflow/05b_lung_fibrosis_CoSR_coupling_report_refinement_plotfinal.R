# ============================================================
# 05b_lung_fibrosis_CoSR_coupling_report_refinement.R
#
# Purpose
# -------
# Refine the reporting layer of step 05 without rerunning GWR.
#
# Existing input:
#   05_CoSR_vs_STExplorer_coupling/
#     spot_metrics_by_sample/
#       *_coupling_and_CoSR_spot_metrics.rds
#
# Main changes
# ------------
# 1) Treat median and q90 local coupling coefficients as primary
#    continuous coupling metrics.
# 2) Add subject-cluster bootstrap for continuous coupling.
# 3) Build HC-referenced coupling thresholds at 90%, 95%, 97.5%.
# 4) Replace fixed beta > 0.5 as the primary binary definition with
#    HC-reference-exceeding coupling.
# 5) Compare fixed beta > 0.5 against the HC-referenced definition.
# 6) Recalculate spatial overlap without descriptive odds ratios.
# 7) Generate a four-axis biological-unit state heatmap:
#      ECM burden
#      local coupling
#      ECM CoSR remodeling
#      Epithelial-specific CoSR remodeling
#
# This script does NOT rerun spgwr::gwr.
# ============================================================

source(file.path(Sys.getenv("COSR_CODE_ROOT", unset = getwd()), "analysis", "lung_workflow", "00_lung_fibrosis_config.R"))

check_required_packages(c(
  "dplyr",
  "tidyr",
  "ggplot2",
  "png",
  "scales"
))

library(dplyr)
library(tidyr)
library(ggplot2)
library(png)
library(scales)

cat("\n[05b] Coupling report refinement starts...\n")
cat("[05b] No GWR will be rerun.\n")

# ------------------------------------------------------------
# 1. Fixed reporting choices
# ------------------------------------------------------------
primary_localR2 <- 0.10

hc_quantiles <- c(
  0.90,
  0.95,
  0.975
)

primary_hc_quantile <- 0.95
fixed_beta_threshold <- 0.50

n_bootstrap <- 5000L
set.seed(20260630)

representative_map_samples <- c(
  "V10T31-015-B1",  # TD021A / FS1
  "V10T03-281-B1",  # TD031 / FS2
  "V10T31-051-D1"   # TD042 / FS3
)

# ------------------------------------------------------------
# 2. Paths
# ------------------------------------------------------------
step05_root <- file.path(
  results_root,
  "05_CoSR_vs_STExplorer_coupling"
)

step05_spot_dir <- file.path(
  step05_root,
  "spot_metrics_by_sample"
)

out_root <- file.path(
  results_root,
  "05b_CoSR_coupling_report_refinement"
)

dir_tables <- file.path(
  out_root,
  "tables"
)

dir_plots <- file.path(
  out_root,
  "plots"
)

dir_maps <- file.path(
  out_root,
  "HE_maps"
)

dir.create(
  dir_tables,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  dir_plots,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  dir_maps,
  recursive = TRUE,
  showWarnings = FALSE
)

if (!dir.exists(step05_spot_dir)) {
  stop(
    "Missing step-05 spot directory: ",
    step05_spot_dir
  )
}

spot_files <- list.files(
  step05_spot_dir,
  pattern = "_coupling_and_CoSR_spot_metrics\\.rds$",
  full.names = TRUE
)

if (length(spot_files) == 0) {
  stop(
    "No step-05 spot-level RDS files found in: ",
    step05_spot_dir
  )
}

cat(
  "[05b] Spot-level files found:",
  length(spot_files),
  "\n"
)

# ------------------------------------------------------------
# 3. Safe helpers
# ------------------------------------------------------------
safe_mean <- function(x) {
  x <- x[is.finite(x)]

  if (length(x) == 0) {
    return(NA_real_)
  }

  mean(x)
}

safe_median <- function(x) {
  x <- x[is.finite(x)]

  if (length(x) == 0) {
    return(NA_real_)
  }

  median(x)
}

safe_sd <- function(x) {
  x <- x[is.finite(x)]

  if (length(x) < 2) {
    return(NA_real_)
  }

  sd(x)
}

safe_quantile <- function(x, prob) {
  x <- x[is.finite(x)]

  if (length(x) == 0) {
    return(NA_real_)
  }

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

safe_iqr <- function(x) {
  x <- x[is.finite(x)]

  if (length(x) < 2) {
    return(NA_real_)
  }

  IQR(x)
}

safe_spearman <- function(
    x,
    y,
    minimum_n = 5L
) {
  ok <- (
    is.finite(x) &
      is.finite(y)
  )

  if (sum(ok) < minimum_n) {
    return(NA_real_)
  }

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

safe_fraction <- function(
    mask,
    denominator_mask
) {
  mask <- as.logical(mask)
  denominator_mask <- as.logical(
    denominator_mask
  )

  mask[is.na(mask)] <- FALSE
  denominator_mask[
    is.na(denominator_mask)
  ] <- FALSE

  denominator_n <- sum(
    denominator_mask
  )

  if (denominator_n == 0) {
    return(NA_real_)
  }

  sum(
    mask &
      denominator_mask
  ) / denominator_n
}

safe_numeric_median <- function(x) {
  if (all(is.na(x))) {
    return(NA_real_)
  }

  median(
    x,
    na.rm = TRUE
  )
}

safe_numeric_q25 <- function(x) {
  if (all(is.na(x))) {
    return(NA_real_)
  }

  as.numeric(
    quantile(
      x,
      probs = 0.25,
      na.rm = TRUE,
      names = FALSE
    )
  )
}

safe_numeric_q75 <- function(x) {
  if (all(is.na(x))) {
    return(NA_real_)
  }

  as.numeric(
    quantile(
      x,
      probs = 0.75,
      na.rm = TRUE,
      names = FALSE
    )
  )
}

robust_z <- function(x) {
  out <- rep(
    NA_real_,
    length(x)
  )

  ok <- is.finite(x)

  if (sum(ok) < 3) {
    return(out)
  }

  center <- median(
    x[ok]
  )

  scale_value <- mad(
    x[ok],
    center = center,
    constant = 1.4826
  )

  if (
    !is.finite(scale_value) ||
      scale_value < 1e-12
  ) {
    scale_value <- sd(
      x[ok]
    )
  }

  if (
    !is.finite(scale_value) ||
      scale_value < 1e-12
  ) {
    out[ok] <- 0
  } else {
    out[ok] <- (
      x[ok] -
        center
    ) / scale_value
  }

  out
}

binary_overlap_metrics <- function(
    mask_a,
    mask_b,
    eligible,
    label_a,
    label_b
) {
  eligible <- as.logical(eligible)
  mask_a <- as.logical(mask_a)
  mask_b <- as.logical(mask_b)

  eligible[is.na(eligible)] <- FALSE
  mask_a[is.na(mask_a)] <- FALSE
  mask_b[is.na(mask_b)] <- FALSE

  a <- (
    mask_a &
      eligible
  )

  b <- (
    mask_b &
      eligible
  )

  n_a <- sum(a)
  n_b <- sum(b)
  n_both <- sum(
    a &
      b
  )
  n_union <- sum(
    a |
      b
  )

  data.frame(
    feature_a = label_a,
    feature_b = label_b,
    n_eligible = sum(eligible),
    n_a = n_a,
    n_b = n_b,
    n_both = n_both,
    fraction_a = safe_fraction(
      a,
      eligible
    ),
    fraction_b = safe_fraction(
      b,
      eligible
    ),
    fraction_both = safe_fraction(
      a & b,
      eligible
    ),
    fraction_a_overlapping_b =
      ifelse(
        n_a > 0,
        n_both / n_a,
        NA_real_
      ),
    fraction_b_overlapping_a =
      ifelse(
        n_b > 0,
        n_both / n_b,
        NA_real_
      ),
    jaccard =
      ifelse(
        n_union > 0,
        n_both / n_union,
        NA_real_
      ),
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
  mask_a <- as.logical(mask_a)
  mask_b <- as.logical(mask_b)

  eligible[is.na(eligible)] <- FALSE
  mask_a[is.na(mask_a)] <- FALSE
  mask_b[is.na(mask_b)] <- FALSE

  a <- (
    mask_a &
      eligible
  )

  b <- (
    mask_b &
      eligible
  )

  data.frame(
    feature_a = label_a,
    feature_b = label_b,
    n_eligible = sum(eligible),
    fraction_neither =
      safe_fraction(
        !a & !b,
        eligible
      ),
    fraction_a_only =
      safe_fraction(
        a & !b,
        eligible
      ),
    fraction_b_only =
      safe_fraction(
        !a & b,
        eligible
      ),
    fraction_both =
      safe_fraction(
        a & b,
        eligible
      ),
    stringsAsFactors = FALSE
  )
}

# ------------------------------------------------------------
# 4. Read all existing step-05 spot fields
# ------------------------------------------------------------
required_columns <- c(
  "sample",
  "sample_safe",
  "condition",
  "subject_alias",
  "tissue_alias",
  "FS",
  "replicate",
  "barcode",
  "component_eligible",
  "ECM_score",
  "SenMayo_score",
  "Epithelial_stress_score",
  "coupling_beta_ECM",
  "coupling_localR2",
  "ECM_CoSR_active",
  "SenMayo_CoSR_active",
  "Epithelial_specific_active",
  "pixel_x_lowres",
  "pixel_y_lowres"
)

spot_list <- list()

sample_manifest_list <- vector(
  "list",
  length(spot_files)
)

for (ii in seq_along(spot_files)) {
  d <- readRDS(
    spot_files[ii]
  )

  missing_columns <- setdiff(
    required_columns,
    colnames(d)
  )

  if (length(missing_columns) > 0) {
    stop(
      "Missing columns in ",
      basename(spot_files[ii]),
      ": ",
      paste(
        missing_columns,
        collapse = ", "
      )
    )
  }

  logical_columns <- c(
    "component_eligible",
    "ECM_CoSR_active",
    "SenMayo_CoSR_active",
    "Epithelial_specific_active"
  )

  for (nm in logical_columns) {
    d[[nm]] <- as.logical(
      d[[nm]]
    )

    d[[nm]][
      is.na(d[[nm]])
    ] <- FALSE
  }

  sample_safe_value <- unique(
    as.character(
      d$sample_safe
    )
  )

  if (length(sample_safe_value) != 1) {
    stop(
      "Expected one sample_safe per RDS: ",
      basename(spot_files[ii])
    )
  }

  spot_list[[
    sample_safe_value
  ]] <- d

  sample_manifest_list[[ii]] <-
    d[1, c(
      "sample",
      "sample_safe",
      "condition",
      "subject_alias",
      "tissue_alias",
      "FS",
      "replicate"
    )]
}

sample_manifest <- bind_rows(
  sample_manifest_list
) %>%
  arrange(
    FS,
    subject_alias,
    tissue_alias,
    replicate,
    sample_safe
  )

write.csv(
  sample_manifest,
  file.path(
    dir_tables,
    "analysis_sample_manifest.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 5. Build HC-referenced coupling thresholds
#
# Hierarchy:
#   section quantile
#   -> median across technical replicates in the same HC tissue
#   -> median across independent HC biological units
# ------------------------------------------------------------
cat(
  "\n[05b] Building HC-referenced coupling thresholds...\n"
)

hc_section_threshold_list <- list()

for (
  sample_safe_value in
    names(spot_list)
) {
  d <- spot_list[[
    sample_safe_value
  ]]

  if (
    tolower(
      unique(d$condition)
    ) != "control" ||
      unique(d$FS) != 0
  ) {
    next
  }

  reliable <- (
    d$component_eligible &
      is.finite(
        d$coupling_beta_ECM
      ) &
      is.finite(
        d$coupling_localR2
      ) &
      d$coupling_localR2 >=
        primary_localR2
  )

  for (q in hc_quantiles) {
    hc_section_threshold_list[[
      length(
        hc_section_threshold_list
      ) + 1L
    ]] <- data.frame(
      sample = unique(d$sample),
      sample_safe =
        unique(d$sample_safe),
      subject_alias =
        unique(d$subject_alias),
      tissue_alias =
        unique(d$tissue_alias),
      FS = unique(d$FS),
      replicate =
        unique(d$replicate),
      hc_quantile = q,
      n_reliable_spots =
        sum(reliable),
      section_threshold =
        safe_quantile(
          d$coupling_beta_ECM[
            reliable
          ],
          q
        ),
      stringsAsFactors = FALSE
    )
  }
}

hc_section_thresholds <- bind_rows(
  hc_section_threshold_list
)

if (nrow(hc_section_thresholds) == 0) {
  stop(
    "No HC section thresholds were generated."
  )
}

hc_unit_thresholds <-
  hc_section_thresholds %>%
  group_by(
    subject_alias,
    tissue_alias,
    FS,
    hc_quantile
  ) %>%
  summarise(
    n_sections = n(),
    unit_threshold =
      safe_numeric_median(
        section_threshold
      ),
    .groups = "drop"
  )

hc_reference_thresholds <-
  hc_unit_thresholds %>%
  group_by(
    hc_quantile
  ) %>%
  summarise(
    n_HC_biological_units = n(),
    threshold_value =
      safe_numeric_median(
        unit_threshold
      ),
    min_HC_unit_threshold =
      min(
        unit_threshold,
        na.rm = TRUE
      ),
    max_HC_unit_threshold =
      max(
        unit_threshold,
        na.rm = TRUE
      ),
    .groups = "drop"
  )

write.csv(
  hc_section_thresholds,
  file.path(
    dir_tables,
    "HC_section_coupling_beta_thresholds.csv"
  ),
  row.names = FALSE
)

write.csv(
  hc_unit_thresholds,
  file.path(
    dir_tables,
    "HC_biological_unit_coupling_beta_thresholds.csv"
  ),
  row.names = FALSE
)

write.csv(
  hc_reference_thresholds,
  file.path(
    dir_tables,
    "HC_reference_coupling_beta_thresholds.csv"
  ),
  row.names = FALSE
)

print(
  hc_reference_thresholds
)

get_hc_threshold <- function(q_value) {
  x <- hc_reference_thresholds %>%
    filter(
      abs(
        hc_quantile -
          q_value
      ) < 1e-12
    )

  if (nrow(x) != 1) {
    return(NA_real_)
  }

  x$threshold_value[1]
}

primary_hc_threshold <-
  get_hc_threshold(
    primary_hc_quantile
  )

if (!is.finite(primary_hc_threshold)) {
  stop(
    "Primary HC coupling threshold is not finite."
  )
}

cat(
  "[05b] Primary HC95 coupling beta threshold:",
  signif(
    primary_hc_threshold,
    6
  ),
  "\n"
)

# ------------------------------------------------------------
# 6. Recalculate continuous, fixed and HC-referenced metrics
# ------------------------------------------------------------
section_metric_list <- list()
section_overlap_list <- list()
section_state_list <- list()
section_agreement_list <- list()

for (
  sample_safe_value in
    names(spot_list)
) {
  d <- spot_list[[
    sample_safe_value
  ]]

  eligible <- d$component_eligible

  coupling_reliable <- (
    eligible &
      is.finite(
        d$coupling_beta_ECM
      ) &
      is.finite(
        d$coupling_localR2
      ) &
      d$coupling_localR2 >=
        primary_localR2
  )

  fixed_mask <- (
    coupling_reliable &
      d$coupling_beta_ECM >
        fixed_beta_threshold
  )

  hc_masks <- list()

  for (q in hc_quantiles) {
    q_name <- paste0(
      "HC",
      gsub(
        "\\.",
        "p",
        as.character(
          q * 100
        )
      )
    )

    q_threshold <-
      get_hc_threshold(q)

    hc_masks[[q_name]] <- (
      coupling_reliable &
        d$coupling_beta_ECM >
          q_threshold
    )
  }

  primary_hc_mask <-
    hc_masks[["HC95"]]

  section_metric_list[[
    length(section_metric_list) + 1L
  ]] <- data.frame(
    sample = unique(d$sample),
    sample_safe =
      unique(d$sample_safe),
    condition =
      unique(d$condition),
    subject_alias =
      unique(d$subject_alias),
    tissue_alias =
      unique(d$tissue_alias),
    FS = unique(d$FS),
    replicate =
      unique(d$replicate),
    n_spots = nrow(d),
    n_component_eligible =
      sum(eligible),
    n_coupling_reliable =
      sum(coupling_reliable),
    fraction_coupling_reliable =
      safe_fraction(
        coupling_reliable,
        eligible
      ),
    mean_ECM_score =
      safe_mean(
        d$ECM_score[
          eligible
        ]
      ),
    mean_SenMayo_score =
      safe_mean(
        d$SenMayo_score[
          eligible
        ]
      ),
    mean_Epithelial_stress_score =
      safe_mean(
        d$Epithelial_stress_score[
          eligible
        ]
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
    q95_coupling_beta =
      safe_quantile(
        d$coupling_beta_ECM[
          coupling_reliable
        ],
        0.95
      ),
    fraction_coupling_fixed_0p5 =
      safe_fraction(
        fixed_mask,
        eligible
      ),
    fraction_coupling_HC90 =
      safe_fraction(
        hc_masks[["HC90"]],
        eligible
      ),
    fraction_coupling_HC95 =
      safe_fraction(
        hc_masks[["HC95"]],
        eligible
      ),
    fraction_coupling_HC97p5 =
      safe_fraction(
        hc_masks[["HC97p5"]],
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
    stringsAsFactors = FALSE
  )

  agreement <- binary_overlap_metrics(
    mask_a = fixed_mask,
    mask_b = primary_hc_mask,
    eligible = eligible,
    label_a = "Fixed_beta_0p5",
    label_b = "HC95_reference"
  )

  agreement$sample <-
    unique(d$sample)
  agreement$sample_safe <-
    unique(d$sample_safe)
  agreement$condition <-
    unique(d$condition)
  agreement$subject_alias <-
    unique(d$subject_alias)
  agreement$tissue_alias <-
    unique(d$tissue_alias)
  agreement$FS <-
    unique(d$FS)
  agreement$replicate <-
    unique(d$replicate)

  section_agreement_list[[
    length(section_agreement_list) + 1L
  ]] <- agreement

  comparison_list <- list(
    HC95_coupling_vs_ECM_CoSR = list(
      a = primary_hc_mask,
      b = d$ECM_CoSR_active,
      label_a =
        "HC95_coupling_active",
      label_b =
        "ECM_CoSR_active"
    ),
    HC95_coupling_vs_Epithelial_specific = list(
      a = primary_hc_mask,
      b =
        d$Epithelial_specific_active,
      label_a =
        "HC95_coupling_active",
      label_b =
        "Epithelial_specific_active"
    ),
    HC95_coupling_vs_SenMayo_CoSR = list(
      a = primary_hc_mask,
      b =
        d$SenMayo_CoSR_active,
      label_a =
        "HC95_coupling_active",
      label_b =
        "SenMayo_CoSR_active"
    ),
    ECM_CoSR_vs_Epithelial_specific = list(
      a = d$ECM_CoSR_active,
      b =
        d$Epithelial_specific_active,
      label_a =
        "ECM_CoSR_active",
      label_b =
        "Epithelial_specific_active"
    )
  )

  for (
    comparison_name in
      names(comparison_list)
  ) {
    comparison <-
      comparison_list[[
        comparison_name
      ]]

    overlap <- binary_overlap_metrics(
      mask_a = comparison$a,
      mask_b = comparison$b,
      eligible = eligible,
      label_a = comparison$label_a,
      label_b = comparison$label_b
    )

    overlap$sample <-
      unique(d$sample)
    overlap$sample_safe <-
      unique(d$sample_safe)
    overlap$condition <-
      unique(d$condition)
    overlap$subject_alias <-
      unique(d$subject_alias)
    overlap$tissue_alias <-
      unique(d$tissue_alias)
    overlap$FS <-
      unique(d$FS)
    overlap$replicate <-
      unique(d$replicate)
    overlap$comparison <-
      comparison_name

    section_overlap_list[[
      length(section_overlap_list) + 1L
    ]] <- overlap

    states <- four_state_metrics(
      mask_a = comparison$a,
      mask_b = comparison$b,
      eligible = eligible,
      label_a = comparison$label_a,
      label_b = comparison$label_b
    )

    states$sample <-
      unique(d$sample)
    states$sample_safe <-
      unique(d$sample_safe)
    states$condition <-
      unique(d$condition)
    states$subject_alias <-
      unique(d$subject_alias)
    states$tissue_alias <-
      unique(d$tissue_alias)
    states$FS <-
      unique(d$FS)
    states$replicate <-
      unique(d$replicate)
    states$comparison <-
      comparison_name

    section_state_list[[
      length(section_state_list) + 1L
    ]] <- states
  }

  d$coupling_reliable_05b <-
    coupling_reliable

  d$coupling_fixed_0p5_05b <-
    fixed_mask

  d$coupling_HC90_05b <-
    hc_masks[["HC90"]]

  d$coupling_HC95_05b <-
    hc_masks[["HC95"]]

  d$coupling_HC97p5_05b <-
    hc_masks[["HC97p5"]]

  spot_list[[
    sample_safe_value
  ]] <- d
}

section_metrics <- bind_rows(
  section_metric_list
)

section_overlap <- bind_rows(
  section_overlap_list
)

section_states <- bind_rows(
  section_state_list
)

section_agreement <- bind_rows(
  section_agreement_list
)

write.csv(
  section_metrics,
  file.path(
    dir_tables,
    "section_level_continuous_and_HC_referenced_coupling.csv"
  ),
  row.names = FALSE
)

write.csv(
  section_overlap,
  file.path(
    dir_tables,
    "section_level_HC95_spatial_overlap.csv"
  ),
  row.names = FALSE
)

write.csv(
  section_states,
  file.path(
    dir_tables,
    "section_level_HC95_four_state_fractions.csv"
  ),
  row.names = FALSE
)

write.csv(
  section_agreement,
  file.path(
    dir_tables,
    "section_level_fixed0p5_vs_HC95_agreement.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 7. Collapse technical replicates to biological units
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

biological_unit_metrics <-
  section_metrics %>%
  group_by(
    subject_alias,
    tissue_alias,
    FS,
    condition
  ) %>%
  summarise(
    n_sections = n(),
    across(
      all_of(
        section_metric_columns
      ),
      safe_numeric_median
    ),
    .groups = "drop"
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
  "jaccard"
)

biological_unit_overlap <-
  section_overlap %>%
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
      all_of(
        overlap_numeric_columns
      ),
      safe_numeric_median
    ),
    .groups = "drop"
  )

state_numeric_columns <- c(
  "n_eligible",
  "fraction_neither",
  "fraction_a_only",
  "fraction_b_only",
  "fraction_both"
)

biological_unit_states <-
  section_states %>%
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
      all_of(
        state_numeric_columns
      ),
      safe_numeric_median
    ),
    .groups = "drop"
  )

agreement_numeric_columns <- c(
  "n_eligible",
  "n_a",
  "n_b",
  "n_both",
  "fraction_a",
  "fraction_b",
  "fraction_both",
  "fraction_a_overlapping_b",
  "fraction_b_overlapping_a",
  "jaccard"
)

biological_unit_agreement <-
  section_agreement %>%
  group_by(
    subject_alias,
    tissue_alias,
    FS,
    condition,
    feature_a,
    feature_b
  ) %>%
  summarise(
    n_sections = n(),
    across(
      all_of(
        agreement_numeric_columns
      ),
      safe_numeric_median
    ),
    .groups = "drop"
  )

write.csv(
  biological_unit_metrics,
  file.path(
    dir_tables,
    "biological_unit_continuous_and_HC_referenced_coupling.csv"
  ),
  row.names = FALSE
)

write.csv(
  biological_unit_overlap,
  file.path(
    dir_tables,
    "biological_unit_HC95_spatial_overlap.csv"
  ),
  row.names = FALSE
)

write.csv(
  biological_unit_states,
  file.path(
    dir_tables,
    "biological_unit_HC95_four_state_fractions.csv"
  ),
  row.names = FALSE
)

write.csv(
  biological_unit_agreement,
  file.path(
    dir_tables,
    "biological_unit_fixed0p5_vs_HC95_agreement.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 8. Stage summaries
# ------------------------------------------------------------
stage_metric_names <- c(
  "mean_ECM_score",
  "mean_SenMayo_score",
  "mean_Epithelial_stress_score",
  "median_coupling_beta",
  "q90_coupling_beta",
  "fraction_coupling_fixed_0p5",
  "fraction_coupling_HC90",
  "fraction_coupling_HC95",
  "fraction_coupling_HC97p5",
  "fraction_ECM_CoSR_active",
  "fraction_SenMayo_CoSR_active",
  "fraction_Epithelial_specific_active"
)

stage_summary_list <- list()

for (
  metric_name in
    stage_metric_names
) {
  stage_summary_list[[
    length(stage_summary_list) + 1L
  ]] <- biological_unit_metrics %>%
    group_by(
      FS,
      condition
    ) %>%
    summarise(
      metric = metric_name,
      n_biological_units =
        sum(
          is.finite(
            .data[[
              metric_name
            ]]
          )
        ),
      median =
        safe_numeric_median(
          .data[[
            metric_name
          ]]
        ),
      q25 =
        safe_numeric_q25(
          .data[[
            metric_name
          ]]
        ),
      q75 =
        safe_numeric_q75(
          .data[[
            metric_name
          ]]
        ),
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
    "stage_summary_continuous_and_HC_referenced_coupling.csv"
  ),
  row.names = FALSE
)

stage_overlap_summary <-
  biological_unit_overlap %>%
  group_by(
    FS,
    condition,
    comparison,
    feature_a,
    feature_b
  ) %>%
  summarise(
    n_biological_units = n(),
    median_jaccard =
      safe_numeric_median(
        jaccard
      ),
    q25_jaccard =
      safe_numeric_q25(
        jaccard
      ),
    q75_jaccard =
      safe_numeric_q75(
        jaccard
      ),
    median_fraction_a_overlapping_b =
      safe_numeric_median(
        fraction_a_overlapping_b
      ),
    median_fraction_b_overlapping_a =
      safe_numeric_median(
        fraction_b_overlapping_a
      ),
    .groups = "drop"
  )

write.csv(
  stage_overlap_summary,
  file.path(
    dir_tables,
    "stage_summary_HC95_spatial_overlap.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 9. Subject-cluster bootstrap
#
# Subject is the independent unit. First take the median across each
# subject's biological tissues, then resample subjects within condition.
# ------------------------------------------------------------
subject_cluster_bootstrap <- function(
    unit_table,
    metric_name,
    n_boot
) {
  subject_metric <-
    unit_table %>%
    group_by(
      subject_alias,
      condition
    ) %>%
    summarise(
      subject_value =
        safe_numeric_median(
          .data[[
            metric_name
          ]]
        ),
      .groups = "drop"
    )

  hc_values <- subject_metric %>%
    filter(
      tolower(condition) ==
        "control"
    ) %>%
    pull(subject_value)

  ipf_values <- subject_metric %>%
    filter(
      tolower(condition) ==
        "ipf"
    ) %>%
    pull(subject_value)

  hc_values <- hc_values[
    is.finite(hc_values)
  ]

  ipf_values <- ipf_values[
    is.finite(ipf_values)
  ]

  observed <- (
    safe_median(ipf_values) -
      safe_median(hc_values)
  )

  if (
    length(hc_values) < 2 ||
      length(ipf_values) < 2
  ) {
    return(
      data.frame(
        metric = metric_name,
        n_HC_subjects =
          length(hc_values),
        n_IPF_subjects =
          length(ipf_values),
        observed_IPF_minus_HC =
          observed,
        bootstrap_median =
          NA_real_,
        bootstrap_ci_low =
          NA_real_,
        bootstrap_ci_high =
          NA_real_,
        probability_difference_gt_zero =
          NA_real_,
        n_bootstrap = n_boot,
        stringsAsFactors = FALSE
      )
    )
  }

  bootstrap_values <- rep(
    NA_real_,
    n_boot
  )

  for (b in seq_len(n_boot)) {
    sampled_hc <- sample(
      hc_values,
      size = length(hc_values),
      replace = TRUE
    )

    sampled_ipf <- sample(
      ipf_values,
      size = length(ipf_values),
      replace = TRUE
    )

    bootstrap_values[b] <- (
      median(sampled_ipf) -
        median(sampled_hc)
    )
  }

  bootstrap_values <-
    bootstrap_values[
      is.finite(
        bootstrap_values
      )
    ]

  data.frame(
    metric = metric_name,
    n_HC_subjects =
      length(hc_values),
    n_IPF_subjects =
      length(ipf_values),
    observed_IPF_minus_HC =
      observed,
    bootstrap_median =
      safe_median(
        bootstrap_values
      ),
    bootstrap_ci_low =
      safe_quantile(
        bootstrap_values,
        0.025
      ),
    bootstrap_ci_high =
      safe_quantile(
        bootstrap_values,
        0.975
      ),
    probability_difference_gt_zero =
      safe_mean(
        bootstrap_values > 0
      ),
    n_bootstrap = n_boot,
    stringsAsFactors = FALSE
  )
}

bootstrap_metric_names <- c(
  "median_coupling_beta",
  "q90_coupling_beta",
  "fraction_coupling_fixed_0p5",
  "fraction_coupling_HC90",
  "fraction_coupling_HC95",
  "fraction_coupling_HC97p5",
  "fraction_ECM_CoSR_active",
  "fraction_Epithelial_specific_active"
)

bootstrap_results <- bind_rows(
  lapply(
    bootstrap_metric_names,
    function(metric_name) {
      subject_cluster_bootstrap(
        unit_table =
          biological_unit_metrics,
        metric_name =
          metric_name,
        n_boot =
          n_bootstrap
      )
    }
  )
)

write.csv(
  bootstrap_results,
  file.path(
    dir_tables,
    "subject_cluster_bootstrap_continuous_and_HC_referenced_coupling.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 10. Agreement between fixed beta > 0.5 and HC95 definition
# ------------------------------------------------------------
agreement_summary <- data.frame(
  metric = c(
    "fraction correlation across all biological units",
    "fraction correlation across IPF biological units",
    "median Jaccard across all biological units",
    "median Jaccard across IPF biological units",
    "median fixed beta > 0.5 fraction",
    "median HC95-referenced fraction"
  ),
  value = c(
    safe_spearman(
      biological_unit_metrics$
        fraction_coupling_fixed_0p5,
      biological_unit_metrics$
        fraction_coupling_HC95
    ),
    safe_spearman(
      biological_unit_metrics$
        fraction_coupling_fixed_0p5[
          tolower(
            biological_unit_metrics$
              condition
          ) == "ipf"
        ],
      biological_unit_metrics$
        fraction_coupling_HC95[
          tolower(
            biological_unit_metrics$
              condition
          ) == "ipf"
        ]
    ),
    safe_median(
      biological_unit_agreement$
        jaccard
    ),
    safe_median(
      biological_unit_agreement$
        jaccard[
          tolower(
            biological_unit_agreement$
              condition
          ) == "ipf"
        ]
    ),
    safe_median(
      biological_unit_metrics$
        fraction_coupling_fixed_0p5
    ),
    safe_median(
      biological_unit_metrics$
        fraction_coupling_HC95
    )
  ),
  stringsAsFactors = FALSE
)

write.csv(
  agreement_summary,
  file.path(
    dir_tables,
    "fixed0p5_vs_HC95_agreement_summary.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 11. Updated cross-axis correlations
# ------------------------------------------------------------
axis_columns <- c(
  ECM_burden =
    "mean_ECM_score",
  SenMayo_burden =
    "mean_SenMayo_score",
  local_coupling_median =
    "median_coupling_beta",
  local_coupling_q90 =
    "q90_coupling_beta",
  HC95_coupling_area =
    "fraction_coupling_HC95",
  ECM_remodeling =
    "fraction_ECM_CoSR_active",
  Epithelial_specific_remodeling =
    "fraction_Epithelial_specific_active"
)

correlation_list <- list()

for (
  scope_name in
    c(
      "all_units",
      "IPF_only"
    )
) {
  d_scope <- if (
    scope_name == "IPF_only"
  ) {
    biological_unit_metrics %>%
      filter(
        tolower(condition) ==
          "ipf"
      )
  } else {
    biological_unit_metrics
  }

  axis_names <- names(
    axis_columns
  )

  for (
    ii in seq_along(
      axis_names
    )
  ) {
    for (
      jj in seq_along(
        axis_names
      )
    ) {
      if (jj <= ii) {
        next
      }

      axis_a <- axis_names[ii]
      axis_b <- axis_names[jj]

      column_a <-
        axis_columns[[axis_a]]

      column_b <-
        axis_columns[[axis_b]]

      correlation_list[[
        length(correlation_list) + 1L
      ]] <- data.frame(
        scope = scope_name,
        axis_a = axis_a,
        axis_b = axis_b,
        n_biological_units =
          sum(
            is.finite(
              d_scope[[
                column_a
              ]]
            ) &
              is.finite(
                d_scope[[
                  column_b
                ]]
              )
          ),
        spearman =
          safe_spearman(
            d_scope[[
              column_a
            ]],
            d_scope[[
              column_b
            ]]
          ),
        stringsAsFactors = FALSE
      )
    }
  }
}

cross_axis_correlations <-
  bind_rows(
    correlation_list
  )

write.csv(
  cross_axis_correlations,
  file.path(
    dir_tables,
    "updated_biological_unit_cross_axis_correlations.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 12. Four-axis biological-unit heatmap
#
# Coupling is represented by q90 beta, not a binary threshold.
# ------------------------------------------------------------
four_axis_raw <-
  biological_unit_metrics %>%
  transmute(
    subject_alias,
    tissue_alias,
    FS,
    condition,
    unit_label = paste0(
      "FS",
      FS,
      " | ",
      subject_alias,
      " | ",
      tissue_alias
    ),
    ECM_burden =
      mean_ECM_score,
    local_coupling =
      q90_coupling_beta,
    ECM_remodeling =
      fraction_ECM_CoSR_active,
    Epithelial_specific_remodeling =
      fraction_Epithelial_specific_active
  ) %>%
  arrange(
    FS,
    subject_alias,
    tissue_alias
  )

four_axis_z <- four_axis_raw

axis_names <- c(
  "ECM_burden",
  "local_coupling",
  "ECM_remodeling",
  "Epithelial_specific_remodeling"
)

for (axis_name in axis_names) {
  four_axis_z[[
    axis_name
  ]] <- robust_z(
    four_axis_raw[[
      axis_name
    ]]
  )
}

write.csv(
  four_axis_raw,
  file.path(
    dir_tables,
    "four_axis_biological_unit_state_raw.csv"
  ),
  row.names = FALSE
)

write.csv(
  four_axis_z,
  file.path(
    dir_tables,
    "four_axis_biological_unit_state_robust_z.csv"
  ),
  row.names = FALSE
)

unit_order <- four_axis_z$
  unit_label

four_axis_long <- four_axis_z %>%
  select(
    unit_label,
    all_of(axis_names)
  ) %>%
  pivot_longer(
    cols = all_of(
      axis_names
    ),
    names_to = "axis",
    values_to = "robust_z"
  ) %>%
  mutate(
    unit_label = factor(
      unit_label,
      levels = rev(
        unit_order
      )
    ),
    axis = factor(
      axis,
      levels = axis_names,
      labels = c(
        "ECM burden",
        "Local coupling q90",
        "ECM CoSR remodeling",
        "Epithelial-specific CoSR"
      )
    )
  )

p_heatmap <- ggplot(
  four_axis_long,
  aes(
    x = axis,
    y = unit_label,
    fill = robust_z
  )
) +
  geom_tile(
    color = "white",
    linewidth = 0.45
  ) +
  geom_text(
    aes(
      label = ifelse(
        is.finite(
          robust_z
        ),
        sprintf(
          "%.2f",
          robust_z
        ),
        "NA"
      )
    ),
    size = 2.7
  ) +
  scale_fill_gradient2(
    midpoint = 0,
    limits = c(
      -max(
        abs(
          four_axis_long$
            robust_z
        ),
        na.rm = TRUE
      ),
      max(
        abs(
          four_axis_long$
            robust_z
        ),
        na.rm = TRUE
      )
    ),
    oob = squish,
    name = "Robust z"
  ) +
  labs(
    title =
      "Four complementary lung-fibrosis spatial states",
    subtitle =
      "Biological units ordered by fibrosis stage; coupling is represented continuously",
    x = NULL,
    y = NULL
  ) +
  theme_classic(
    base_size = 10.5,
    base_family = "Arial"
  ) +
  theme(
    axis.text.x = element_text(
      angle = 25,
      hjust = 1
    ),
    axis.text.y = element_text(
      size = 8
    ),
    plot.title = element_text(
      face = "bold"
    )
  )

ggsave(
  file.path(
    dir_plots,
    "four_axis_biological_unit_state_heatmap.png"
  ),
  p_heatmap,
  width = 9.2,
  height = 8.2,
  dpi = 300,
  bg = "white"
)

# ------------------------------------------------------------
# 13. Updated stage plots
# ------------------------------------------------------------
stage_plot_data <-
  biological_unit_metrics %>%
  select(
    subject_alias,
    tissue_alias,
    FS,
    condition,
    median_coupling_beta,
    q90_coupling_beta,
    fraction_coupling_fixed_0p5,
    fraction_coupling_HC95,
    fraction_ECM_CoSR_active,
    fraction_Epithelial_specific_active
  ) %>%
  pivot_longer(
    cols = c(
      median_coupling_beta,
      q90_coupling_beta,
      fraction_coupling_fixed_0p5,
      fraction_coupling_HC95,
      fraction_ECM_CoSR_active,
      fraction_Epithelial_specific_active
    ),
    names_to = "metric",
    values_to = "value"
  ) %>%
  mutate(
    FS_label = factor(
      paste0(
        "FS",
        FS
      ),
      levels = paste0(
        "FS",
        0:3
      )
    )
  )

p_stage <- ggplot(
  stage_plot_data,
  aes(
    x = FS_label,
    y = value,
    shape = subject_alias
  )
) +
  geom_point(
    size = 2.1,
    alpha = 0.82,
    position =
      position_jitter(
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
      "Continuous and HC-referenced coupling across fibrosis stages",
    x =
      "Pathologist fibrosis stage",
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
    "stage_continuous_and_HC_referenced_coupling.png"
  ),
  p_stage,
  width = 11,
  height = 7.5,
  dpi = 300,
  bg = "white"
)

p_fixed_vs_hc <- ggplot(
  biological_unit_metrics,
  aes(
    x =
      fraction_coupling_fixed_0p5,
    y =
      fraction_coupling_HC95,
    shape = subject_alias
  )
) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed"
  ) +
  geom_point(
    size = 2.5,
    alpha = 0.85
  ) +
  facet_wrap(
    ~ paste0(
      "FS",
      FS
    ),
    ncol = 2
  ) +
  labs(
    title =
      "Fixed beta > 0.5 versus HC95-referenced coupling area",
    x =
      "Fixed beta > 0.5 tissue fraction",
    y =
      "HC95-reference-exceeding tissue fraction",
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
    "fixed0p5_vs_HC95_coupling_fraction.png"
  ),
  p_fixed_vs_hc,
  width = 8.5,
  height = 7,
  dpi = 300,
  bg = "white"
)

overlap_plot_data <-
  biological_unit_overlap %>%
  mutate(
    FS_label = factor(
      paste0(
        "FS",
        FS
      ),
      levels = paste0(
        "FS",
        0:3
      )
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
    position =
      position_jitter(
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
      "HC95-referenced coupling and CoSR remodeling overlap",
    x =
      "Pathologist fibrosis stage",
    y =
      "Jaccard overlap",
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
    "HC95_coupling_spatial_overlap.png"
  ),
  p_overlap,
  width = 10,
  height = 7,
  dpi = 300,
  bg = "white"
)

# ------------------------------------------------------------
# 14. Updated representative H&E maps
# ------------------------------------------------------------
read_lowres_image <- function(
    sample_safe_value
) {
  image_file <- file.path(
    spaceranger_root,
    sample_safe_value,
    "spatial",
    "tissue_lowres_image.png"
  )

  if (!file.exists(image_file)) {
    warning(
      "Missing H&E image: ",
      image_file
    )

    return(NULL)
  }

  img <- png::readPNG(
    image_file
  )

  list(
    image_file = image_file,
    img = img,
    img_h = dim(img)[1],
    img_w = dim(img)[2]
  )
}

add_plot_coordinates <- function(
    d,
    img_h
) {
  d$plot_x <-
    d$pixel_x_lowres

  d$plot_y <-
    img_h -
    d$pixel_y_lowres

  d
}

get_spot_plot_limits <- function(
    d,
    he,
    padding_fraction = 0.02
) {
  keep <- (
    d$component_eligible %in% TRUE &
      is.finite(d$plot_x) &
      is.finite(d$plot_y)
  )

  if (!any(keep)) {
    return(list(
      xlim = c(0, he$img_w),
      ylim = c(0, he$img_h)
    ))
  }

  x_range <- range(
    d$plot_x[keep],
    na.rm = TRUE
  )

  y_range <- range(
    d$plot_y[keep],
    na.rm = TRUE
  )

  x_padding <- max(
    6,
    diff(x_range) * padding_fraction
  )

  y_padding <- max(
    6,
    diff(y_range) * padding_fraction
  )

  list(
    xlim = c(
      max(0, x_range[1] - x_padding),
      min(he$img_w, x_range[2] + x_padding)
    ),
    ylim = c(
      max(0, y_range[1] - y_padding),
      min(he$img_h, y_range[2] + y_padding)
    )
  )
}

plot_HC95_coupling_map <- function(
    d,
    he,
    file_path
) {
  if (is.null(he)) {
    return(FALSE)
  }

  dp <- add_plot_coordinates(
    d,
    he$img_h
  )

  plot_limits <- get_spot_plot_limits(
    dp,
    he
  )

  reliable <-
    dp$coupling_reliable_05b

  active <-
    dp$coupling_HC95_05b

  color_lower <- safe_quantile(
    dp$coupling_beta_ECM[
      reliable
    ],
    0.01
  )

  color_upper <- safe_quantile(
    dp$coupling_beta_ECM[
      reliable
    ],
    0.99
  )

  if (!is.finite(color_lower)) {
    color_lower <- -1
  }

  if (!is.finite(color_upper)) {
    color_upper <- 1
  }

  max_abs <- max(
    abs(
      c(
        color_lower,
        color_upper
      )
    )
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
        reliable,
        ,
        drop = FALSE
      ],
      aes(
        x = plot_x,
        y = plot_y,
        color =
          coupling_beta_ECM
      ),
      size = 0.78,
      alpha = 0.90
    ) +
    coord_fixed(
      xlim = plot_limits$xlim,
      ylim = plot_limits$ylim,
      expand = FALSE
    ) +
    scale_color_gradient2(
      midpoint = 0,
      limits = c(
        -max_abs,
        max_abs
      ),
      oob = squish,
      name =
        "Local standardized\nECM coefficient"
    ) +
    labs(
      title = paste0(
        unique(
          dp$tissue_alias
        ),
        " | ",
        unique(
          dp$sample
        ),
        " | FS",
        unique(
          dp$FS
        ),
        " | SenMayo ~ ECM coupling"
      ),
      subtitle = paste0(
        "Reliable local coefficients; HC95 threshold = ",
        sprintf(
          "%.3f",
          primary_hc_threshold
        ),
        "; HC95-active fraction = ",
        sprintf(
          "%.1f",
          100 *
            safe_fraction(
              active,
              dp$component_eligible
            )
        ),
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
        size = 8.3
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

plot_state_map <- function(
    d,
    he,
    mask_a,
    mask_b,
    label_a,
    label_b,
    file_path
) {
  if (is.null(he)) {
    return(FALSE)
  }

  dp <- add_plot_coordinates(
    d,
    he$img_h
  )

  plot_limits <- get_spot_plot_limits(
    dp,
    he
  )

  eligible <-
    dp$component_eligible

  a <- as.logical(mask_a)
  b <- as.logical(mask_b)

  a[is.na(a)] <- FALSE
  b[is.na(b)] <- FALSE

  state <- rep(
    "Neither",
    nrow(dp)
  )

  state[
    a &
      !b &
      eligible
  ] <- paste0(
    label_a,
    " only"
  )

  state[
    !a &
      b &
      eligible
  ] <- paste0(
    label_b,
    " only"
  )

  state[
    a &
      b &
      eligible
  ] <- "Both"

  state[
    !eligible
  ] <- NA_character_

  state_levels <- c(
    "Neither",
    paste0(
      label_a,
      " only"
    ),
    paste0(
      label_b,
      " only"
    ),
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
        !is.na(dp$state) &
          dp$state == "Neither",
        ,
        drop = FALSE
      ],
      aes(
        x = plot_x,
        y = plot_y
      ),
      color = "grey78",
      size = 0.32,
      alpha = 0.12
    ) +
    geom_point(
      data = dp[
        !is.na(dp$state) &
          dp$state != "Neither",
        ,
        drop = FALSE
      ],
      aes(
        x = plot_x,
        y = plot_y,
        color = state
      ),
      size = 0.78,
      alpha = 0.90
    ) +
    coord_fixed(
      xlim = plot_limits$xlim,
      ylim = plot_limits$ylim,
      expand = FALSE
    ) +
    scale_color_manual(
      values = c(
        "Neither" = "grey78",
        setNames(
          "#1B9E77",
          paste0(
            label_a,
            " only"
          )
        ),
        setNames(
          "#D95F02",
          paste0(
            label_b,
            " only"
          )
        ),
        "Both" = "#7570B3"
      ),
      drop = FALSE,
      name = "Spatial state"
    ) +
    labs(
      title = paste0(
        unique(
          dp$tissue_alias
        ),
        " | ",
        unique(
          dp$sample
        ),
        " | FS",
        unique(
          dp$FS
        )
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

map_qc_list <- list()

for (
  sample_safe_value in
    representative_map_samples
) {
  if (
    !sample_safe_value %in%
      names(spot_list)
  ) {
    warning(
      "Representative sample missing from step 05: ",
      sample_safe_value
    )

    next
  }

  d <- spot_list[[
    sample_safe_value
  ]]

  he <- read_lowres_image(
    sample_safe_value
  )

  map_count <- 0L

  if (
    plot_HC95_coupling_map(
      d = d,
      he = he,
      file_path = file.path(
        dir_maps,
        paste0(
          unique(
            d$tissue_alias
          ),
          "_",
          sample_safe_value,
          "_FS",
          unique(
            d$FS
          ),
          "_HC95_SenMayo_ECM_coupling.png"
        )
      )
    )
  ) {
    map_count <- map_count + 1L
  }

  if (
    plot_state_map(
      d = d,
      he = he,
      mask_a =
        d$coupling_HC95_05b,
      mask_b =
        d$ECM_CoSR_active,
      label_a =
        "HC95 coupling",
      label_b =
        "ECM remodeling",
      file_path = file.path(
        dir_maps,
        paste0(
          unique(
            d$tissue_alias
          ),
          "_",
          sample_safe_value,
          "_FS",
          unique(
            d$FS
          ),
          "_HC95_coupling_vs_ECM_CoSR.png"
        )
      )
    )
  ) {
    map_count <- map_count + 1L
  }

  if (
    plot_state_map(
      d = d,
      he = he,
      mask_a =
        d$coupling_HC95_05b,
      mask_b =
        d$Epithelial_specific_active,
      label_a =
        "HC95 coupling",
      label_b =
        "Epithelial specific",
      file_path = file.path(
        dir_maps,
        paste0(
          unique(
            d$tissue_alias
          ),
          "_",
          sample_safe_value,
          "_FS",
          unique(
            d$FS
          ),
          "_HC95_coupling_vs_Epithelial_specific.png"
        )
      )
    )
  ) {
    map_count <- map_count + 1L
  }

  map_qc_list[[
    length(map_qc_list) + 1L
  ]] <- data.frame(
    sample =
      unique(d$sample),
    sample_safe =
      sample_safe_value,
    tissue_alias =
      unique(d$tissue_alias),
    FS =
      unique(d$FS),
    H_and_E_found =
      !is.null(he),
    maps_written =
      map_count,
    stringsAsFactors = FALSE
  )
}

map_qc <- bind_rows(
  map_qc_list
)

write.csv(
  map_qc,
  file.path(
    dir_tables,
    "representative_HE_map_QC.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 15. Run manifest
# ------------------------------------------------------------
run_manifest <- data.frame(
  parameter = c(
    "input_step05_root",
    "primary_localR2",
    "hc_quantiles",
    "primary_hc_quantile",
    "primary_hc_threshold",
    "fixed_beta_threshold",
    "n_bootstrap",
    "GWR_rerun"
  ),
  value = c(
    step05_root,
    as.character(
      primary_localR2
    ),
    paste(
      hc_quantiles,
      collapse = ";"
    ),
    as.character(
      primary_hc_quantile
    ),
    as.character(
      primary_hc_threshold
    ),
    as.character(
      fixed_beta_threshold
    ),
    as.character(
      n_bootstrap
    ),
    "FALSE"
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

cat("\n[05b] Done.\n")
cat(
  "Output root:",
  out_root,
  "\n"
)
cat(
  "Sections:",
  nrow(section_metrics),
  "\n"
)
cat(
  "Biological units:",
  nrow(biological_unit_metrics),
  "\n"
)
cat(
  "Primary HC95 coupling threshold:",
  primary_hc_threshold,
  "\n"
)

cat("\nMost important outputs:\n")
cat(
  "1) HC_reference_coupling_beta_thresholds.csv\n",
  "2) biological_unit_continuous_and_HC_referenced_coupling.csv\n",
  "3) subject_cluster_bootstrap_continuous_and_HC_referenced_coupling.csv\n",
  "4) biological_unit_fixed0p5_vs_HC95_agreement.csv\n",
  "5) biological_unit_HC95_spatial_overlap.csv\n",
  "6) updated_biological_unit_cross_axis_correlations.csv\n",
  "7) four_axis_biological_unit_state_raw.csv\n",
  "8) four_axis_biological_unit_state_robust_z.csv\n",
  sep = ""
)
