# ============================================================
# 05d_Figure6_refine_summary_panels.R
#
# Rebuild Figure 6 panels A-E from auditable source results.
#
# No GWR or CoSR model is rerun.
# Existing step-03, step-04 and step-05b outputs are read.
# ============================================================

source(file.path(Sys.getenv("COSR_CODE_ROOT", unset = getwd()), "analysis", "lung_workflow", "00_lung_fibrosis_config.R"))

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(grid)
})

# ------------------------------------------------------------
# 1. Paths
# ------------------------------------------------------------

panel_dir <- file.path(
  results_root,
  "06_Figure6_publication_panels"
)

step03_spot_dir <- file.path(
  results_root,
  "03_CoSR_pathological_remodeling_biology",
  "spot_metrics_by_sample"
)

step04_table_dir <- file.path(
  results_root,
  "04_CoSR_program_specificity_null",
  "tables"
)

step05b_table_dir <- file.path(
  results_root,
  "05b_CoSR_coupling_report_refinement",
  "tables"
)

null_file <- file.path(
  step04_table_dir,
  "real_program_empirical_null_results.csv"
)

manifest_file <- file.path(
  step04_table_dir,
  "analysis_sample_manifest.csv"
)

residual_metric_file <- file.path(
  step04_table_dir,
  "biological_unit_matched_module_CoSR_metrics.csv"
)

coupling_metric_file <- file.path(
  step05b_table_dir,
  "biological_unit_continuous_and_HC_referenced_coupling.csv"
)

overlap_file <- file.path(
  step05b_table_dir,
  "biological_unit_HC95_spatial_overlap.csv"
)

required_files <- c(
  null_file,
  manifest_file,
  residual_metric_file,
  coupling_metric_file,
  overlap_file
)

dir.create(
  panel_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

cat("\n========================================\n")
cat("FIGURE 6 A-E REFINEMENT\n")
cat("========================================\n\n")

input_check <- data.frame(
  file = required_files,
  exists = file.exists(required_files),
  stringsAsFactors = FALSE
)

print(
  input_check,
  row.names = FALSE
)

if (!all(input_check$exists)) {
  stop(
    "Missing required files:\n",
    paste(
      input_check$file[
        !input_check$exists
      ],
      collapse = "\n"
    )
  )
}

# ------------------------------------------------------------
# 2. Helpers
# ------------------------------------------------------------

safe_median <- function(x) {
  x <- x[is.finite(x)]

  if (length(x) == 0L) {
    return(NA_real_)
  }

  median(x)
}

safe_quantile <- function(
    x,
    probability
) {
  x <- x[is.finite(x)]

  if (length(x) == 0L) {
    return(NA_real_)
  }

  as.numeric(
    quantile(
      x,
      probs = probability,
      names = FALSE,
      type = 7
    )
  )
}

safe_spearman <- function(
    x,
    y,
    minimum_n = 30L
) {
  ok <- (
    is.finite(x) &
      is.finite(y)
  )

  if (sum(ok) < minimum_n) {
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

row_medians_na <- function(matrix_value) {
  matrix_value <- as.matrix(
    matrix_value
  )

  apply(
    matrix_value,
    1,
    function(x) {
      x <- x[is.finite(x)]

      if (length(x) == 0L) {
        return(NA_real_)
      }

      median(x)
    }
  )
}

scale_by_max_abs <- function(x) {
  maximum <- max(
    abs(x),
    na.rm = TRUE
  )

  if (
    !is.finite(maximum) ||
      maximum == 0
  ) {
    return(
      rep(
        NA_real_,
        length(x)
      )
    )
  }

  x / maximum
}

save_panel <- function(
    plot_object,
    filename,
    width,
    height
) {
  output_file <- file.path(
    panel_dir,
    filename
  )

  ggsave(
    output_file,
    plot_object,
    width = width,
    height = height,
    dpi = 300,
    bg = "white"
  )

  cat(
    "[written] ",
    output_file,
    "\n",
    sep = ""
  )

  output_file
}

target_programs <- c(
  "ECM",
  "Myofibroblast",
  "Epithelial_stress",
  "SenMayo"
)

program_labels <- c(
  "ECM" = "ECM",
  "Myofibroblast" = "Myofibroblast",
  "Epithelial_stress" =
    "Epithelial\nstress",
  "SenMayo" = "SenMayo"
)

# ------------------------------------------------------------
# 3. Panel A
#
# Coupling is shown as a modelled local relationship,
# not as a symmetric correlation or causal arrow.
# ------------------------------------------------------------

concept_boxes <- data.frame(
  xmin = c(
    0.00,
    1.08,
    2.16
  ),
  xmax = c(
    0.96,
    2.04,
    3.12
  ),
  ymin = 0,
  ymax = 1
)

p_A <- ggplot() +
  geom_rect(
    data = concept_boxes,
    aes(
      xmin = xmin,
      xmax = xmax,
      ymin = ymin,
      ymax = ymax
    ),
    fill = "white",
    color = "#CBD5E1",
    linewidth = 0.7
  ) +

  # Program CoSR
  annotate(
    "text",
    x = 0.48,
    y = 0.89,
    label = "Program CoSR",
    fontface = "bold",
    size = 4.3
  ) +
  annotate(
    "point",
    x = c(
      0.25,
      0.37,
      0.49,
      0.61,
      0.73
    ),
    y = c(
      0.52,
      0.60,
      0.44,
      0.66,
      0.50
    ),
    size = c(
      2.0,
      2.5,
      3.4,
      2.5,
      2.0
    ),
    color = "#159D9A"
  ) +
  annotate(
    "segment",
    x = 0.28,
    xend = 0.70,
    y = 0.34,
    yend = 0.71,
    linewidth = 0.9,
    color = "#159D9A",
    arrow = arrow(
      length = unit(
        0.11,
        "inches"
      )
    )
  ) +
  annotate(
    "text",
    x = 0.48,
    y = 0.18,
    label =
      "Where does one program\nchange strongly across tissue?",
    size = 3.2
  ) +

  # Shared / residual
  annotate(
    "text",
    x = 1.56,
    y = 0.89,
    label = "Shared / residual CoSR",
    fontface = "bold",
    size = 4.3
  ) +
  annotate(
    "point",
    x = 1.45,
    y = 0.55,
    shape = 21,
    size = 18,
    fill = NA,
    color = "#159D9A",
    stroke = 1.0
  ) +
  annotate(
    "point",
    x = 1.67,
    y = 0.55,
    shape = 21,
    size = 18,
    fill = NA,
    color = "#7C4DAB",
    stroke = 1.0
  ) +
  annotate(
    "text",
    x = 1.56,
    y = 0.55,
    label = "shared",
    fontface = "bold",
    size = 2.8
  ) +
  annotate(
    "text",
    x = 1.31,
    y = 0.55,
    label = "residual",
    size = 2.25,
    angle = 90
  ) +
  annotate(
    "text",
    x = 1.81,
    y = 0.55,
    label = "residual",
    size = 2.25,
    angle = 90
  ) +
  annotate(
    "text",
    x = 1.56,
    y = 0.18,
    label =
      "Which remodeling is shared,\nand which is program-specific?",
    size = 3.2
  ) +

  # Local coupling
  annotate(
    "text",
    x = 2.64,
    y = 0.89,
    label = "Local coupling",
    fontface = "bold",
    size = 4.3
  ) +
  annotate(
    "point",
    x = c(
      2.43,
      2.85
    ),
    y = c(
      0.55,
      0.55
    ),
    size = 10,
    shape = 21,
    fill = c(
      "#E8D9F2",
      "#F9DFDA"
    ),
    color = c(
      "#7C4DAB",
      "#D95F70"
    ),
    stroke = 1.0
  ) +
  annotate(
    "text",
    x = c(
      2.43,
      2.85
    ),
    y = c(
      0.55,
      0.55
    ),
    label = c(
      "Sen",
      "ECM"
    ),
    size = 3.0
  ) +
  annotate(
    "segment",
    x = 2.55,
    xend = 2.73,
    y = 0.55,
    yend = 0.55,
    linewidth = 1.0,
    color = "#64748B"
  ) +
  annotate(
    "text",
    x = 2.64,
    y = 0.64,
    label =
      "local ECM coefficient",
    size = 2.35,
    color = "#475569"
  ) +
  annotate(
    "text",
    x = 2.64,
    y = 0.18,
    label =
      "Where does SenMayo vary\nlocally with ECM?",
    size = 3.2
  ) +

  annotate(
    "text",
    x = 1.56,
    y = -0.10,
    label =
      "Spatial change is not equivalent to local association",
    fontface = "bold",
    size = 3.8,
    color = "#334155"
  ) +

  coord_cartesian(
    xlim = c(
      -0.04,
      3.16
    ),
    ylim = c(
      -0.18,
      1.04
    ),
    clip = "off"
  ) +
  theme_void(
    base_family = "Arial"
  ) +
  theme(
    plot.margin = margin(
      8,
      8,
      18,
      8
    )
  )

file_A <- save_panel(
  p_A,
  "Fig6A_conceptual_distinction.png",
  width = 9.0,
  height = 3.7
)

# ------------------------------------------------------------
# 4. Panel B: empirical-null rankings
# ------------------------------------------------------------

null_results <- read.csv(
  null_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

plot_B <- null_results %>%
  filter(
    program %in% target_programs,
    statistic %in% c(
      "IPF_minus_HC_q90_CoSR",
      "IPF_minus_HC_residual_q90"
    )
  ) %>%
  mutate(
    program = factor(
      program,
      levels = target_programs,
      labels =
        unname(
          program_labels[
            target_programs
          ]
        )
    ),
    statistic_label = recode(
      statistic,
      IPF_minus_HC_q90_CoSR =
        "Disease-associated CoSR",
      IPF_minus_HC_residual_q90 =
        "Residual CoSR"
    ),
    statistic_label = factor(
      statistic_label,
      levels = c(
        "Disease-associated CoSR",
        "Residual CoSR"
      )
    )
  )

if (nrow(plot_B) != 8L) {
  stop(
    "Panel B expected 8 rows; found ",
    nrow(plot_B),
    "."
  )
}

write.csv(
  plot_B,
  file.path(
    panel_dir,
    "Fig6B_empirical_null_source_values.csv"
  ),
  row.names = FALSE
)

p_B <- ggplot(
  plot_B,
  aes(
    x = program,
    y = empirical_percentile,
    fill = statistic_label
  )
) +
  geom_hline(
    yintercept = 0.95,
    linetype = "dashed",
    linewidth = 0.5,
    color = "#64748B"
  ) +
  geom_col(
    position = position_dodge(
      width = 0.72
    ),
    width = 0.62
  ) +
  geom_text(
    aes(
      label = sprintf(
        "%.2f",
        empirical_percentile
      )
    ),
    position = position_dodge(
      width = 0.72
    ),
    vjust = -0.30,
    size = 3.2
  ) +
  scale_fill_manual(
    values = c(
      "Disease-associated CoSR" =
        "#159D9A",
      "Residual CoSR" =
        "#7C4DAB"
    ),
    name = NULL
  ) +
  scale_y_continuous(
    limits = c(
      0,
      1.08
    ),
    breaks = c(
      0,
      0.5,
      0.95,
      1
    ),
    expand = expansion(
      mult = c(
        0,
        0
      )
    )
  ) +
  labs(
    title = "Matched random-module null",
    subtitle =
      "Dashed line marks a 0.95 upper-tail ranking guide, not a conventional P-value threshold",
    x = NULL,
    y = "Empirical percentile"
  ) +
  theme_classic(
    base_size = 10.5,
    base_family = "Arial"
  ) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 12
    ),
    plot.subtitle = element_text(
      size = 8.5
    ),
    axis.text.x = element_text(
      size = 9
    ),
    legend.position = "bottom",
    legend.justification = "left"
  )

file_B <- save_panel(
  p_B,
  "Fig6B_matched_random_module_null.png",
  width = 6.7,
  height = 4.6
)

# ------------------------------------------------------------
# 5. Panel C: reconstruct shared component
#
# Shared raw value:
#   median IPF biological-unit Spearman correlation between
#   target CoSR and its leave-one-target-out common template.
#
# Residual raw value:
#   median IPF q90 residual minus median HC q90 residual,
#   using step-04 biological-unit real-program metrics.
#
# Each metric family is scaled by its own maximum absolute value.
# ------------------------------------------------------------

manifest <- read.csv(
  manifest_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

required_manifest_columns <- c(
  "sample_safe",
  "subject_alias",
  "tissue_alias",
  "FS",
  "condition"
)

if (!all(
  required_manifest_columns %in%
    colnames(manifest)
)) {
  stop(
    "Step-04 manifest lacks required columns."
  )
}

shared_section_list <- list()

for (ii in seq_len(nrow(manifest))) {
  info <- manifest[
    ii,
    ,
    drop = FALSE
  ]

  spot_file <- file.path(
    step03_spot_dir,
    paste0(
      info$sample_safe,
      "_CoSR_remodeling_spot_metrics.rds"
    )
  )

  if (!file.exists(spot_file)) {
    warning(
      "Missing step-03 RDS: ",
      spot_file
    )
    next
  }

  spot <- readRDS(
    spot_file
  )

  required_spot_columns <- c(
    "barcode",
    "program",
    "CoSR_norm_z_within",
    "reliable_primary",
    "component_eligible"
  )

  if (!all(
    required_spot_columns %in%
      colnames(spot)
  )) {
    stop(
      "Step-03 RDS lacks required columns: ",
      info$sample_safe
    )
  }

  barcodes <- unique(
    as.character(
      spot$barcode
    )
  )

  all_programs <- sort(
    unique(
      as.character(
        spot$program
      )
    )
  )

  z_matrix <- matrix(
    NA_real_,
    nrow = length(barcodes),
    ncol = length(all_programs),
    dimnames = list(
      barcodes,
      all_programs
    )
  )

  for (program_name in all_programs) {
    program_rows <- spot[
      spot$program == program_name,
      ,
      drop = FALSE
    ]

    program_index <- match(
      barcodes,
      as.character(
        program_rows$barcode
      )
    )

    z_matrix[
      ,
      program_name
    ] <- program_rows$
      CoSR_norm_z_within[
        program_index
      ]
  }

  for (target in target_programs) {
    if (!target %in% all_programs) {
      next
    }

    target_rows <- spot[
      spot$program == target,
      ,
      drop = FALSE
    ]

    target_index <- match(
      barcodes,
      as.character(
        target_rows$barcode
      )
    )

    target_z <- target_rows$
      CoSR_norm_z_within[
        target_index
      ]

    target_reliable <- as.logical(
      target_rows$
        reliable_primary[
          target_index
        ]
    )

    target_eligible <- as.logical(
      target_rows$
        component_eligible[
          target_index
        ]
    )

    target_reliable[
      is.na(target_reliable)
    ] <- FALSE

    target_eligible[
      is.na(target_eligible)
    ] <- FALSE

    other_programs <- setdiff(
      all_programs,
      target
    )

    common_template <- row_medians_na(
      z_matrix[
        ,
        other_programs,
        drop = FALSE
      ]
    )

    evaluation_mask <- (
      target_reliable &
        target_eligible
    )

    shared_section_list[[
      length(shared_section_list) + 1L
    ]] <- data.frame(
      sample_safe =
        info$sample_safe,
      subject_alias =
        info$subject_alias,
      tissue_alias =
        info$tissue_alias,
      FS =
        info$FS,
      condition =
        info$condition,
      program = target,
      n_evaluable =
        sum(
          evaluation_mask &
            is.finite(target_z) &
            is.finite(common_template)
        ),
      shared_template_spearman =
        safe_spearman(
          target_z[
            evaluation_mask
          ],
          common_template[
            evaluation_mask
          ]
        ),
      stringsAsFactors = FALSE
    )
  }
}

shared_section <- bind_rows(
  shared_section_list
)

shared_unit <- shared_section %>%
  group_by(
    subject_alias,
    tissue_alias,
    FS,
    condition,
    program
  ) %>%
  summarise(
    n_sections = n(),
    shared_template_spearman =
      safe_median(
        shared_template_spearman
      ),
    .groups = "drop"
  )

shared_summary <- shared_unit %>%
  filter(
    tolower(condition) ==
      "ipf"
  ) %>%
  group_by(program) %>%
  summarise(
    n_IPF_units =
      sum(
        is.finite(
          shared_template_spearman
        )
      ),
    shared_raw =
      safe_median(
        shared_template_spearman
      ),
    .groups = "drop"
  )

residual_units <- read.csv(
  residual_metric_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

residual_units$is_real_flag <- (
  tolower(
    as.character(
      residual_units$is_real
    )
  ) %in% c(
    "true",
    "t",
    "1"
  )
)

residual_summary <- residual_units %>%
  filter(
    is_real_flag,
    program %in%
      target_programs
  ) %>%
  group_by(program) %>%
  summarise(
    n_HC_units = sum(
      tolower(condition) ==
        "control" &
        is.finite(
          q90_template_geometry_residual
        )
    ),
    n_IPF_units_residual = sum(
      tolower(condition) ==
        "ipf" &
        is.finite(
          q90_template_geometry_residual
        )
    ),
    HC_residual_q90 =
      safe_median(
        q90_template_geometry_residual[
          tolower(condition) ==
            "control"
        ]
      ),
    IPF_residual_q90 =
      safe_median(
        q90_template_geometry_residual[
          tolower(condition) ==
            "ipf"
        ]
      ),
    residual_raw =
      IPF_residual_q90 -
        HC_residual_q90,
    .groups = "drop"
  )

panel_C_source <- full_join(
  shared_summary,
  residual_summary,
  by = "program"
) %>%
  filter(
    program %in%
      target_programs
  ) %>%
  mutate(
    program = factor(
      program,
      levels =
        target_programs
    )
  ) %>%
  arrange(program) %>%
  mutate(
    shared_scaled =
      scale_by_max_abs(
        shared_raw
      ),
    residual_scaled =
      scale_by_max_abs(
        residual_raw
      )
  )

write.csv(
  shared_section,
  file.path(
    panel_dir,
    "Fig6C_section_level_shared_template_correlations.csv"
  ),
  row.names = FALSE
)

write.csv(
  shared_unit,
  file.path(
    panel_dir,
    "Fig6C_biological_unit_shared_template_correlations.csv"
  ),
  row.names = FALSE
)

write.csv(
  panel_C_source,
  file.path(
    panel_dir,
    "Fig6C_reconstructed_source_values.csv"
  ),
  row.names = FALSE
)

plot_C <- panel_C_source %>%
  select(
    program,
    shared_scaled,
    residual_scaled
  ) %>%
  pivot_longer(
    cols = c(
      shared_scaled,
      residual_scaled
    ),
    names_to = "component",
    values_to = "scaled_value"
  ) %>%
  mutate(
    program = factor(
      program,
      levels = target_programs,
      labels =
        unname(
          program_labels[
            target_programs
          ]
        )
    ),
    component = recode(
      component,
      shared_scaled =
        "Shared-template association",
      residual_scaled =
        "Program-specific residual"
    ),
    component = factor(
      component,
      levels = c(
        "Shared-template association",
        "Program-specific residual"
      )
    )
  )

y_min_C <- min(
  -0.05,
  plot_C$scaled_value,
  na.rm = TRUE
)

p_C <- ggplot(
  plot_C,
  aes(
    x = program,
    y = scaled_value,
    fill = component
  )
) +
  geom_hline(
    yintercept = 0,
    linewidth = 0.4,
    color = "#64748B"
  ) +
  geom_col(
    position = position_dodge(
      width = 0.72
    ),
    width = 0.62
  ) +
  geom_text(
    aes(
      label = sprintf(
        "%.2f",
        scaled_value
      )
    ),
    position = position_dodge(
      width = 0.72
    ),
    vjust = ifelse(
      plot_C$scaled_value >= 0,
      -0.30,
      1.25
    ),
    size = 3.2
  ) +
  scale_fill_manual(
    values = c(
      "Shared-template association" =
        "#E67E22",
      "Program-specific residual" =
        "#7C4DAB"
    ),
    name = NULL
  ) +
  scale_y_continuous(
    limits = c(
      y_min_C,
      1.10
    ),
    breaks = seq(
      -1,
      1,
      by = 0.5
    ),
    expand = expansion(
      mult = c(
        0,
        0
      )
    )
  ) +
  labs(
    title = "Shared versus residual CoSR",
    subtitle =
      "Each component is reconstructed from source results and scaled separately to its maximum absolute value",
    x = NULL,
    y = "Scaled summary"
  ) +
  theme_classic(
    base_size = 10.5,
    base_family = "Arial"
  ) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 12
    ),
    plot.subtitle = element_text(
      size = 8.4
    ),
    axis.text.x = element_text(
      size = 8.5
    ),
    legend.position = "bottom",
    legend.justification = "left"
  )

file_C <- save_panel(
  p_C,
  "Fig6C_shared_vs_residual_CoSR.png",
  width = 6.7,
  height = 4.6
)

# ------------------------------------------------------------
# 6. Panel D: simplified coupling summaries
# ------------------------------------------------------------

coupling_units <- read.csv(
  coupling_metric_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

metric_map_D <- c(
  "median_coupling_beta" =
    "Median local coefficient",
  "q90_coupling_beta" =
    "Upper-tail local coefficient (q90)",
  "fraction_coupling_HC95" =
    "HC95-active fraction"
)

plot_D_units <- coupling_units %>%
  select(
    subject_alias,
    tissue_alias,
    FS,
    condition,
    all_of(
      names(metric_map_D)
    )
  ) %>%
  pivot_longer(
    cols = all_of(
      names(metric_map_D)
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
      levels =
        paste0(
          "FS",
          0:3
        )
    ),
    metric_label = factor(
      unname(
        metric_map_D[
          metric
        ]
      ),
      levels =
        unname(
          metric_map_D
        )
    )
  )

plot_D_summary <- plot_D_units %>%
  group_by(
    metric,
    metric_label,
    FS_label
  ) %>%
  summarise(
    n_units =
      sum(
        is.finite(value)
      ),
    median =
      safe_median(value),
    q25 =
      safe_quantile(
        value,
        0.25
      ),
    q75 =
      safe_quantile(
        value,
        0.75
      ),
    .groups = "drop"
  )

write.csv(
  plot_D_summary,
  file.path(
    panel_dir,
    "Fig6D_stage_summary_values.csv"
  ),
  row.names = FALSE
)

p_D <- ggplot() +
  geom_point(
    data = plot_D_units,
    aes(
      x = FS_label,
      y = value
    ),
    position =
      position_jitter(
        width = 0.065,
        height = 0
      ),
    shape = 21,
    fill = "white",
    color = "#475569",
    stroke = 0.6,
    size = 2.1,
    alpha = 0.75
  ) +
  geom_line(
    data = plot_D_summary,
    aes(
      x = FS_label,
      y = median,
      group = metric_label
    ),
    color = "#0F766E",
    linewidth = 0.9
  ) +
  geom_errorbar(
    data = plot_D_summary,
    aes(
      x = FS_label,
      ymin = q25,
      ymax = q75
    ),
    color = "#0F766E",
    linewidth = 0.65,
    width = 0.11
  ) +
  geom_point(
    data = plot_D_summary,
    aes(
      x = FS_label,
      y = median
    ),
    shape = 21,
    fill = "#0F766E",
    color = "white",
    stroke = 0.45,
    size = 3.0
  ) +
  facet_wrap(
    ~ metric_label,
    scales = "free_y",
    nrow = 1
  ) +
  labs(
    title =
      "Local SenMayo–ECM coupling varies across fibrosis stages",
    subtitle =
      "Open points are cross-sectional biological units; filled points and lines show stage medians with interquartile ranges",
    x =
      "Pathologist fibrosis stage",
    y = NULL
  ) +
  theme_classic(
    base_size = 10.5,
    base_family = "Arial"
  ) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 12
    ),
    plot.subtitle = element_text(
      size = 8.6
    ),
    strip.background =
      element_blank(),
    strip.text = element_text(
      face = "bold",
      size = 9.4
    ),
    panel.spacing = unit(
      1.0,
      "lines"
    )
  )

file_D <- save_panel(
  p_D,
  "Fig6D_stage_local_coupling.png",
  width = 9.3,
  height = 3.8
)

# ------------------------------------------------------------
# 7. Panel E: concise IPF Jaccard summary
# ------------------------------------------------------------

overlap_units <- read.csv(
  overlap_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

comparison_order <- c(
  "HC95_coupling_vs_ECM_CoSR",
  "HC95_coupling_vs_Epithelial_specific",
  "ECM_CoSR_vs_Epithelial_specific"
)

comparison_labels <- c(
  "HC95_coupling_vs_ECM_CoSR" =
    "Coupling vs ECM CoSR",
  "HC95_coupling_vs_Epithelial_specific" =
    "Coupling vs epithelial-specific CoSR",
  "ECM_CoSR_vs_Epithelial_specific" =
    "ECM CoSR vs epithelial-specific CoSR"
)

plot_E_summary <- overlap_units %>%
  filter(
    tolower(condition) ==
      "ipf",
    comparison %in%
      comparison_order
  ) %>%
  group_by(comparison) %>%
  summarise(
    n_IPF_units =
      sum(
        is.finite(jaccard)
      ),
    median_jaccard =
      safe_median(jaccard),
    q25_jaccard =
      safe_quantile(
        jaccard,
        0.25
      ),
    q75_jaccard =
      safe_quantile(
        jaccard,
        0.75
      ),
    .groups = "drop"
  ) %>%
  mutate(
    comparison_label = factor(
      unname(
        comparison_labels[
          comparison
        ]
      ),
      levels = rev(
        unname(
          comparison_labels[
            comparison_order
          ]
        )
      )
    )
  )

write.csv(
  plot_E_summary,
  file.path(
    panel_dir,
    "Fig6E_IPF_Jaccard_summary_values.csv"
  ),
  row.names = FALSE
)

maximum_E <- max(
  plot_E_summary$q75_jaccard,
  plot_E_summary$median_jaccard,
  na.rm = TRUE
)

p_E <- ggplot(
  plot_E_summary,
  aes(
    x = median_jaccard,
    y = comparison_label,
    fill = comparison
  )
) +
  geom_col(
    width = 0.54,
    alpha = 0.92
  ) +
  geom_segment(
    aes(
      x = q25_jaccard,
      xend = q75_jaccard,
      y = comparison_label,
      yend = comparison_label
    ),
    color = "#1F2937",
    linewidth = 0.85
  ) +
  geom_point(
    aes(
      x = median_jaccard,
      y = comparison_label
    ),
    shape = 21,
    fill = "white",
    color = "#1F2937",
    stroke = 0.65,
    size = 2.6
  ) +
  geom_text(
    aes(
      label = sprintf(
        "%.2f",
        median_jaccard
      )
    ),
    hjust = -0.25,
    size = 3.4
  ) +
  scale_fill_manual(
    values = c(
      "HC95_coupling_vs_ECM_CoSR" =
        "#159D9A",
      "HC95_coupling_vs_Epithelial_specific" =
        "#7C4DAB",
      "ECM_CoSR_vs_Epithelial_specific" =
        "#E67E22"
    ),
    guide = "none"
  ) +
  scale_x_continuous(
    limits = c(
      0,
      maximum_E * 1.35
    ),
    expand = expansion(
      mult = c(
        0,
        0
      )
    )
  ) +
  labs(
    title =
      "Coupling and CoSR show only partial spatial overlap",
    subtitle =
      "Bars show median IPF biological-unit Jaccard overlap; lines show interquartile ranges",
    x = "Jaccard overlap",
    y = NULL
  ) +
  theme_classic(
    base_size = 10.5,
    base_family = "Arial"
  ) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 12
    ),
    plot.subtitle = element_text(
      size = 8.6
    ),
    axis.text.y = element_text(
      size = 9.0
    )
  )

file_E <- save_panel(
  p_E,
  "Fig6E_coupling_CoSR_spatial_overlap.png",
  width = 7.0,
  height = 3.8
)

# ------------------------------------------------------------
# 8. Audit manifest
# ------------------------------------------------------------

audit_manifest <- data.frame(
  panel = c(
    "A",
    "B",
    "C",
    "D",
    "E"
  ),
  output_file = c(
    file_A,
    file_B,
    file_C,
    file_D,
    file_E
  ),
  source = c(
    "Conceptual schematic; no quantitative input",
    basename(null_file),
    paste(
      basename(manifest_file),
      basename(residual_metric_file),
      sep = " + "
    ),
    basename(coupling_metric_file),
    basename(overlap_file)
  ),
  stringsAsFactors = FALSE
)

write.csv(
  audit_manifest,
  file.path(
    panel_dir,
    "Figure6_A_to_E_audit_manifest.csv"
  ),
  row.names = FALSE
)

cat("\n========================================\n")
cat("FIGURE 6 A-E REFINEMENT COMPLETED\n")
cat("========================================\n\n")

print(
  audit_manifest,
  row.names = FALSE
)

cat("\nPanel C reconstructed values:\n")
print(
  panel_C_source,
  row.names = FALSE
)

cat("\nPanel D stage summaries:\n")
print(
  plot_D_summary,
  row.names = FALSE
)

cat("\nPanel E Jaccard summaries:\n")
print(
  plot_E_summary,
  row.names = FALSE
)

cat("\nOutput directory:\n")
cat(panel_dir, "\n")
