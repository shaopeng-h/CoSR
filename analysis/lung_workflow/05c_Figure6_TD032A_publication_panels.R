# ============================================================
# 05c_Figure6_TD032A_publication_panels.R
#
# Purpose
# -------
# Generate and consolidate all Figure 6 publication panels.
#
# No GWR, CoSR or HC-threshold calculation is rerun.
# Existing step-04/05/05b results are read as inputs.
# ============================================================

source(file.path(Sys.getenv("COSR_CODE_ROOT", unset = getwd()), "analysis", "lung_workflow", "00_lung_fibrosis_config.R"))

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(png)
  library(grid)
  library(scales)
})

# ------------------------------------------------------------
# 1. Fixed publication choices
# ------------------------------------------------------------

sample_safe <- "V10T03-281-C1"  # TD032A / FS2

primary_localR2 <- 0.10
stexplorer_reference_cutoff <- 0.50
he_visibility <- 0.12

panel_dir <- file.path(
  results_root,
  "06_Figure6_publication_panels"
)

dir.create(
  panel_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

cat("\n========================================\n")
cat("FIGURE 6 PUBLICATION PANEL GENERATION\n")
cat("Representative sample:", sample_safe, "\n")
cat("Output directory:", panel_dir, "\n")
cat("========================================\n\n")

# ------------------------------------------------------------
# 2. Input paths
# ------------------------------------------------------------

step04_table_dir <- file.path(
  results_root,
  "04_CoSR_program_specificity_null",
  "tables"
)

step05_spot_file <- file.path(
  results_root,
  "05_CoSR_vs_STExplorer_coupling",
  "spot_metrics_by_sample",
  paste0(
    sample_safe,
    "_coupling_and_CoSR_spot_metrics.rds"
  )
)

step05b_root <- file.path(
  results_root,
  "05b_CoSR_coupling_report_refinement"
)

threshold_file <- file.path(
  step05b_root,
  "tables",
  "HC_reference_coupling_beta_thresholds.csv"
)

null_file <- file.path(
  step04_table_dir,
  "real_program_empirical_null_results.csv"
)

source_D <- file.path(
  step05b_root,
  "plots",
  "stage_continuous_and_HC_referenced_coupling.png"
)

source_E <- file.path(
  step05b_root,
  "plots",
  "HC95_coupling_spatial_overlap.png"
)

he_file <- file.path(
  spaceranger_root,
  sample_safe,
  "spatial",
  "tissue_lowres_image.png"
)

required_files <- c(
  step05_spot_file,
  threshold_file,
  null_file,
  source_D,
  source_E,
  he_file
)

required_check <- data.frame(
  file = required_files,
  exists = file.exists(required_files),
  stringsAsFactors = FALSE
)

cat("[Input-file check]\n")
print(required_check, row.names = FALSE)

if (!all(required_check$exists)) {
  stop(
    "Missing required files:\n",
    paste(
      required_check$file[!required_check$exists],
      collapse = "\n"
    )
  )
}

# ------------------------------------------------------------
# 3. Helper functions
# ------------------------------------------------------------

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

  cat("[written] ", output_file, "\n", sep = "")

  output_file
}

copy_panel <- function(
    source_file,
    destination_name
) {
  destination_file <- file.path(
    panel_dir,
    destination_name
  )

  ok <- file.copy(
    source_file,
    destination_file,
    overwrite = TRUE
  )

  if (!ok) {
    stop(
      "Failed to copy panel:\n",
      source_file
    )
  }

  cat("[copied] ", destination_file, "\n", sep = "")

  destination_file
}

fade_he_image <- function(
    image,
    visibility = 0.12
) {
  faded <- image

  if (length(dim(image)) == 3L) {
    n_channels <- min(
      3L,
      dim(image)[3]
    )

    faded[
      ,
      ,
      seq_len(n_channels)
    ] <- (
      visibility *
        image[
          ,
          ,
          seq_len(n_channels)
        ] +
        (1 - visibility)
    )
  } else {
    faded <- (
      visibility * image +
        (1 - visibility)
    )
  }

  faded
}

add_plot_coordinates <- function(
    d,
    image_height
) {
  d$plot_x <- d$pixel_x_lowres
  d$plot_y <- image_height - d$pixel_y_lowres

  d
}

get_common_limits <- function(
    d,
    image_width,
    image_height,
    padding_fraction = 0.018
) {
  keep <- (
    d$component_eligible %in% TRUE &
      is.finite(d$plot_x) &
      is.finite(d$plot_y)
  )

  if (!any(keep)) {
    stop("No component-eligible coordinates were available.")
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
    5,
    diff(x_range) * padding_fraction
  )

  y_padding <- max(
    5,
    diff(y_range) * padding_fraction
  )

  list(
    xlim = c(
      max(0, x_range[1] - x_padding),
      min(
        image_width,
        x_range[2] + x_padding
      )
    ),
    ylim = c(
      max(0, y_range[1] - y_padding),
      min(
        image_height,
        y_range[2] + y_padding
      )
    )
  )
}

base_spatial_plot <- function(
    he_image,
    image_width,
    image_height,
    plot_limits
) {
  ggplot() +
    annotation_raster(
      he_image,
      xmin = 0,
      xmax = image_width,
      ymin = 0,
      ymax = image_height
    ) +
    coord_fixed(
      xlim = plot_limits$xlim,
      ylim = plot_limits$ylim,
      expand = FALSE
    ) +
    theme_void(
      base_size = 10.5,
      base_family = "Arial"
    ) +
    theme(
      plot.title = element_text(
        face = "bold",
        size = 11.5,
        hjust = 0
      ),
      plot.subtitle = element_text(
        size = 9,
        hjust = 0
      ),
      legend.title = element_text(
        size = 9.2,
        face = "bold"
      ),
      legend.text = element_text(
        size = 8.2
      ),
      legend.position = "right",
      plot.margin = margin(
        5,
        5,
        5,
        5
      )
    )
}

safe_fraction <- function(
    mask,
    eligible
) {
  mask <- as.logical(mask)
  eligible <- as.logical(eligible)

  mask[is.na(mask)] <- FALSE
  eligible[is.na(eligible)] <- FALSE

  denominator <- sum(eligible)

  if (denominator == 0L) {
    return(NA_real_)
  }

  sum(mask & eligible) / denominator
}

# ------------------------------------------------------------
# 4. Panel A: conceptual distinction
# ------------------------------------------------------------

concept_boxes <- data.frame(
  xmin = c(0.00, 1.08, 2.16),
  xmax = c(0.96, 2.04, 3.12),
  ymin = c(0.00, 0.00, 0.00),
  ymax = c(1.00, 1.00, 1.00),
  stringsAsFactors = FALSE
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
    size = 3.1
  ) +
  annotate(
    "text",
    x = 1.56,
    y = 0.18,
    label =
      "Which remodeling is shared,\nand which is program-specific?",
    size = 3.2
  ) +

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
      2.44,
      2.84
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
      2.44,
      2.84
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
    x = 2.56,
    xend = 2.72,
    y = 0.55,
    yend = 0.55,
    linewidth = 1.0,
    color = "#64748B",
    arrow = arrow(
      ends = "both",
      length = unit(
        0.08,
        "inches"
      )
    )
  ) +
  annotate(
    "text",
    x = 2.64,
    y = 0.18,
    label =
      "Where do two programs\ncovary locally?",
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
# 5. Panel B: matched random-module null
# ------------------------------------------------------------

null_results <- read.csv(
  null_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

target_programs <- c(
  "ECM",
  "Myofibroblast",
  "Epithelial_stress",
  "SenMayo"
)

target_statistics <- c(
  "IPF_minus_HC_q90_CoSR",
  "IPF_minus_HC_residual_q90"
)

plot_B <- null_results %>%
  filter(
    program %in% target_programs,
    statistic %in% target_statistics
  ) %>%
  mutate(
    program = factor(
      program,
      levels = target_programs,
      labels = c(
        "ECM",
        "Myofibroblast",
        "Epithelial\nstress",
        "SenMayo"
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
    "Panel B expected 8 rows but found ",
    nrow(plot_B),
    "."
  )
}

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
      "Real-program percentile within expression-matched random modules",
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
      size = 9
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
# 6. Panel C: shared versus residual CoSR
#
# These are the scaled display values already used in the
# current Figure 6C. They are saved separately for provenance.
# They are relative display summaries, not raw CoSR units.
# ------------------------------------------------------------

panel_C_values <- data.frame(
  program = factor(
    c(
      "ECM",
      "Myofibroblast",
      "Epithelial stress",
      "SenMayo"
    ),
    levels = c(
      "ECM",
      "Myofibroblast",
      "Epithelial stress",
      "SenMayo"
    )
  ),
  shared_component = c(
    0.83,
    0.84,
    0.43,
    0.68
  ),
  residual_component = c(
    0.34,
    0.41,
    1.00,
    0.51
  ),
  stringsAsFactors = FALSE
)

write.csv(
  panel_C_values,
  file.path(
    panel_dir,
    "Fig6C_scaled_display_values.csv"
  ),
  row.names = FALSE
)

plot_C <- panel_C_values %>%
  tidyr::pivot_longer(
    cols = c(
      shared_component,
      residual_component
    ),
    names_to = "component",
    values_to = "scaled_value"
  ) %>%
  mutate(
    component = recode(
      component,
      shared_component =
        "Shared-template component",
      residual_component =
        "Program-specific residual"
    ),
    component = factor(
      component,
      levels = c(
        "Shared-template component",
        "Program-specific residual"
      )
    )
  )

p_C <- ggplot(
  plot_C,
  aes(
    x = program,
    y = scaled_value,
    fill = component
  )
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
    vjust = -0.30,
    size = 3.2
  ) +
  scale_fill_manual(
    values = c(
      "Shared-template component" =
        "#E57A1F",
      "Program-specific residual" =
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
    title = "Shared versus residual CoSR",
    subtitle =
      "Scaled comparison of shared-dominant and program-specific remodeling",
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
      size = 9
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
# 7. Panels D and E: collect existing 05b plots
# ------------------------------------------------------------

file_D <- copy_panel(
  source_D,
  "Fig6D_stage_local_coupling.png"
)

file_E <- copy_panel(
  source_E,
  "Fig6E_coupling_CoSR_spatial_overlap.png"
)

# ------------------------------------------------------------
# 8. Read TD032A spatial data and HC95 threshold
# ------------------------------------------------------------

d <- readRDS(
  step05_spot_file
)

threshold_table <- read.csv(
  threshold_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

threshold_row <- threshold_table[
  abs(
    threshold_table$hc_quantile -
      0.95
  ) < 1e-12,
  ,
  drop = FALSE
]

if (nrow(threshold_row) != 1L) {
  stop(
    "A unique HC95 threshold could not be identified."
  )
}

hc95_threshold <-
  threshold_row$threshold_value[1]

if (
  !is.finite(hc95_threshold) ||
  hc95_threshold <= 0.35 ||
  hc95_threshold >=
    stexplorer_reference_cutoff
) {
  stop(
    "Unexpected HC95 threshold: ",
    hc95_threshold
  )
}

he_original <- png::readPNG(
  he_file
)

image_height <- dim(he_original)[1]
image_width <- dim(he_original)[2]

he_faded <- fade_he_image(
  he_original,
  visibility = he_visibility
)

d <- add_plot_coordinates(
  d,
  image_height
)

eligible <- as.logical(
  d$component_eligible
)

eligible[is.na(eligible)] <- FALSE

reliable <- (
  eligible &
    is.finite(d$coupling_beta_ECM) &
    is.finite(d$coupling_localR2) &
    d$coupling_localR2 >=
      primary_localR2
)

coupling_active <- (
  reliable &
    d$coupling_beta_ECM >
      hc95_threshold
)

ecm_active <- (
  eligible &
    as.logical(d$ECM_CoSR_active)
)

ecm_active[is.na(ecm_active)] <- FALSE

plot_limits <- get_common_limits(
  d,
  image_width,
  image_height
)

fraction_reliable <-
  safe_fraction(
    reliable,
    eligible
  )

fraction_coupling <-
  safe_fraction(
    coupling_active,
    eligible
  )

fraction_ecm <-
  safe_fraction(
    ecm_active,
    eligible
  )

fraction_coupling_only <-
  safe_fraction(
    coupling_active &
      !ecm_active,
    eligible
  )

fraction_ecm_only <-
  safe_fraction(
    !coupling_active &
      ecm_active,
    eligible
  )

fraction_both <-
  safe_fraction(
    coupling_active &
      ecm_active,
    eligible
  )

fraction_neither <-
  safe_fraction(
    !coupling_active &
      !ecm_active,
    eligible
  )

# ------------------------------------------------------------
# 9. Panel F1: local coupling coefficient
#
# Fixed bins explicitly show:
# - negative/weak coupling
# - approach to HC95
# - HC95-exceeding coupling
# - coefficient > 0.50 reference
# ------------------------------------------------------------

coupling_breaks <- c(
  -Inf,
  0,
  0.25,
  0.35,
  hc95_threshold,
  stexplorer_reference_cutoff,
  Inf
)

coupling_labels <- c(
  "< 0",
  "0–0.25",
  "0.25–0.35",
  paste0(
    "0.35–HC95\n(",
    sprintf(
      "%.3f",
      hc95_threshold
    ),
    ")"
  ),
  paste0(
    "HC95–",
    sprintf(
      "%.2f",
      stexplorer_reference_cutoff
    )
  ),
  paste0(
    "> ",
    sprintf(
      "%.2f",
      stexplorer_reference_cutoff
    )
  )
)

d$coupling_bin <- NA_character_

d$coupling_bin[
  reliable
] <- as.character(
  cut(
    d$coupling_beta_ECM[
      reliable
    ],
    breaks = coupling_breaks,
    labels = coupling_labels,
    include.lowest = TRUE,
    right = TRUE
  )
)

d$coupling_bin <- factor(
  d$coupling_bin,
  levels = coupling_labels
)

coupling_palette <- setNames(
  c(
    "#1B2A6B",  # < 0: deep blue
    "#2456A6",  # 0-0.25: blue
    "#6A3D9A",  # 0.25-0.35: deep purple
    "#00A6A6",  # 0.35-HC95: cyan/teal
    "#F28E2B",  # HC95-0.50: orange
    "#FF0000"   # > 0.50: bright red
  ),
  coupling_labels
)

p_F1 <- base_spatial_plot(
  he_faded,
  image_width,
  image_height,
  plot_limits
) +
  geom_point(
    data = d[
      reliable,
      ,
      drop = FALSE
    ],
    aes(
      x = plot_x,
      y = plot_y,
      color = coupling_bin
    ),
    size = 0.90,
    alpha = 1.00
  ) +
  scale_color_manual(
    values = coupling_palette,
    drop = TRUE,
    name =
      "Local standardized\nECM coefficient"
  ) +
  labs(
    title =
      "TD032A | Local SenMayo–ECM coupling",
    subtitle = paste0(
      "Reliable spots: ",
      sprintf(
        "%.1f%%",
        100 * fraction_reliable
      ),
      "; HC95 threshold: ",
      sprintf(
        "%.3f",
        hc95_threshold
      ),
      "; HC95-active: ",
      sprintf(
        "%.1f%%",
        100 * fraction_coupling
      )
    )
  ) +
  guides(
    color = guide_legend(
      override.aes = list(
        size = 3,
        alpha = 1
      ),
      ncol = 1
    )
  )

file_F1 <- save_panel(
  p_F1,
  "Fig6F1_TD032A_local_coupling.png",
  width = 7.0,
  height = 6.2
)

# ------------------------------------------------------------
# 10. Panel F2: ECM CoSR-active remodeling
# ------------------------------------------------------------

p_F2 <- base_spatial_plot(
  he_faded,
  image_width,
  image_height,
  plot_limits
) +
  geom_point(
    data = d[
      eligible &
        !ecm_active,
      ,
      drop = FALSE
    ],
    aes(
      x = plot_x,
      y = plot_y
    ),
    color = "#CBD5E1",
    size = 0.34,
    alpha = 0.16
  ) +
  geom_point(
    data = d[
      ecm_active,
      ,
      drop = FALSE
    ],
    aes(
      x = plot_x,
      y = plot_y
    ),
    color = "#E67E22",
    size = 0.84,
    alpha = 0.96
  ) +
  labs(
    title =
      "TD032A | ECM CoSR-active remodeling",
    subtitle = paste0(
      "Active fraction: ",
      sprintf(
        "%.1f%%",
        100 * fraction_ecm
      )
    )
  )

file_F2 <- save_panel(
  p_F2,
  "Fig6F2_TD032A_ECM_CoSR_active.png",
  width = 6.4,
  height = 6.2
)

# ------------------------------------------------------------
# 11. Panel G: four-state decomposition
# ------------------------------------------------------------

d$spatial_state <- "Neither"

d$spatial_state[
  coupling_active &
    !ecm_active
] <- "Coupling only"

d$spatial_state[
  !coupling_active &
    ecm_active
] <- "ECM remodeling only"

d$spatial_state[
  coupling_active &
    ecm_active
] <- "Both"

d$spatial_state[
  !eligible
] <- NA_character_

state_levels <- c(
  "Neither",
  "Coupling only",
  "ECM remodeling only",
  "Both"
)

d$spatial_state <- factor(
  d$spatial_state,
  levels = state_levels
)

state_palette <- c(
  "Neither" = "#CBD5E1",
  "Coupling only" = "#009E95",
  "ECM remodeling only" = "#E67E22",
  "Both" = "#6A51A3"
)

p_G <- base_spatial_plot(
  he_faded,
  image_width,
  image_height,
  plot_limits
) +
  geom_point(
    data = d[
      !is.na(d$spatial_state) &
        d$spatial_state == "Neither",
      ,
      drop = FALSE
    ],
    aes(
      x = plot_x,
      y = plot_y
    ),
    color = state_palette[["Neither"]],
    size = 0.28,
    alpha = 0.13
  ) +
  geom_point(
    data = d[
      !is.na(d$spatial_state) &
        d$spatial_state != "Neither",
      ,
      drop = FALSE
    ],
    aes(
      x = plot_x,
      y = plot_y,
      color = spatial_state
    ),
    size = 0.86,
    alpha = 0.97
  ) +
  scale_color_manual(
    values = state_palette,
    breaks = c(
      "Coupling only",
      "ECM remodeling only",
      "Both"
    ),
    drop = FALSE,
    name = "Spatial state"
  ) +
  labs(
    title =
      "TD032A | Coupling–ECM CoSR decomposition",
    subtitle = paste0(
      "Coupling only ",
      sprintf(
        "%.1f%%",
        100 * fraction_coupling_only
      ),
      " | Both ",
      sprintf(
        "%.1f%%",
        100 * fraction_both
      ),
      " | ECM only ",
      sprintf(
        "%.1f%%",
        100 * fraction_ecm_only
      )
    )
  ) +
  guides(
    color = guide_legend(
      override.aes = list(
        size = 3,
        alpha = 1
      )
    )
  )

file_G <- save_panel(
  p_G,
  "Fig6G_TD032A_coupling_CoSR_states.png",
  width = 7.0,
  height = 6.2
)

# ------------------------------------------------------------
# 12. Panel G composition bar
# ------------------------------------------------------------

composition <- data.frame(
  state = factor(
    state_levels,
    levels = state_levels
  ),
  fraction = c(
    fraction_neither,
    fraction_coupling_only,
    fraction_ecm_only,
    fraction_both
  ),
  stringsAsFactors = FALSE
)

p_G_bar <- ggplot(
  composition,
  aes(
    x = fraction,
    y = "TD032A",
    fill = state
  )
) +
  geom_col(
    width = 0.58,
    color = "white",
    linewidth = 0.45
  ) +
  geom_text(
    aes(
      label = ifelse(
        fraction >= 0.06,
        sprintf(
          "%.1f%%",
          100 * fraction
        ),
        ""
      )
    ),
    position = position_stack(
      vjust = 0.5
    ),
    color = "white",
    fontface = "bold",
    size = 3.4
  ) +
  scale_fill_manual(
    values = state_palette,
    breaks = state_levels,
    drop = FALSE,
    name = NULL
  ) +
  scale_x_continuous(
    limits = c(
      0,
      1
    ),
    labels = percent_format(
      accuracy = 1
    ),
    expand = c(
      0,
      0
    )
  ) +
  labs(
    title =
      "TD032A spatial-state composition",
    x = "Fraction of component-eligible spots",
    y = NULL
  ) +
  theme_classic(
    base_size = 10.5,
    base_family = "Arial"
  ) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 11.5
    ),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    legend.position = "bottom",
    legend.justification = "left"
  )

file_G_bar <- save_panel(
  p_G_bar,
  "Fig6G_TD032A_state_composition.png",
  width = 7.0,
  height = 2.3
)

# ------------------------------------------------------------
# 13. Save numerical summary
# ------------------------------------------------------------

map_summary <- data.frame(
  sample_safe = sample_safe,
  sample = unique(d$sample),
  tissue_alias = unique(d$tissue_alias),
  subject_alias = unique(d$subject_alias),
  FS = unique(d$FS),
  replicate = unique(d$replicate),
  n_total_spots = nrow(d),
  n_component_eligible =
    sum(eligible),
  n_reliable_coupling =
    sum(reliable),
  HC95_threshold =
    hc95_threshold,
  STExplorer_reference_cutoff =
    stexplorer_reference_cutoff,
  fraction_reliable =
    fraction_reliable,
  fraction_coupling_HC95 =
    fraction_coupling,
  fraction_ECM_CoSR_active =
    fraction_ecm,
  fraction_neither =
    fraction_neither,
  fraction_coupling_only =
    fraction_coupling_only,
  fraction_ECM_only =
    fraction_ecm_only,
  fraction_both =
    fraction_both,
  stringsAsFactors = FALSE
)

write.csv(
  map_summary,
  file.path(
    panel_dir,
    "Fig6_TD032A_map_summary.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 14. Panel manifest
# ------------------------------------------------------------

manifest <- data.frame(
  panel = c(
    "A",
    "B",
    "C",
    "D",
    "E",
    "F1",
    "F2",
    "G",
    "G composition"
  ),
  description = c(
    "Conceptual distinction",
    "Matched random-module null",
    "Shared versus residual CoSR",
    "Stage-level local coupling",
    "Coupling–CoSR spatial overlap",
    "TD032A local coupling coefficient",
    "TD032A ECM CoSR-active remodeling",
    "TD032A four-state spatial map",
    "TD032A state-composition bar"
  ),
  file = c(
    file_A,
    file_B,
    file_C,
    file_D,
    file_E,
    file_F1,
    file_F2,
    file_G,
    file_G_bar
  ),
  exists = file.exists(
    c(
      file_A,
      file_B,
      file_C,
      file_D,
      file_E,
      file_F1,
      file_F2,
      file_G,
      file_G_bar
    )
  ),
  stringsAsFactors = FALSE
)

write.csv(
  manifest,
  file.path(
    panel_dir,
    "Figure6_panel_manifest.csv"
  ),
  row.names = FALSE
)

cat("\n========================================\n")
cat("FIGURE 6 PANELS COMPLETED\n")
cat("========================================\n\n")

print(
  manifest,
  row.names = FALSE
)

cat("\nTD032A summary:\n")
print(
  map_summary,
  row.names = FALSE
)

cat("\nOutput directory:\n")
cat(panel_dir, "\n")
