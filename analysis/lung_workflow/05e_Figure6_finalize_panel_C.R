# ============================================================
# 05e_Figure6_finalize_panel_C.R
#
# Replace separately scaled paired bars with a raw-metric
# two-dimensional shared/residual profile.
#
# No upstream analysis is rerun.
# ============================================================

source(file.path(Sys.getenv("COSR_CODE_ROOT", unset = getwd()), "analysis", "lung_workflow", "00_lung_fibrosis_config.R"))

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})

panel_dir <- file.path(
  results_root,
  "06_Figure6_publication_panels"
)

source_file <- file.path(
  panel_dir,
  "Fig6C_reconstructed_source_values.csv"
)

output_file <- file.path(
  panel_dir,
  "Fig6C_shared_vs_residual_CoSR.png"
)

if (!file.exists(source_file)) {
  stop(
    "Missing reconstructed Panel C source table: ",
    source_file
  )
}

d <- read.csv(
  source_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

required_columns <- c(
  "program",
  "shared_raw",
  "residual_raw"
)

if (!all(
  required_columns %in%
    colnames(d)
)) {
  stop(
    "Panel C source table lacks required columns: ",
    paste(
      setdiff(
        required_columns,
        colnames(d)
      ),
      collapse = ", "
    )
  )
}

program_order <- c(
  "ECM",
  "Myofibroblast",
  "Epithelial_stress",
  "SenMayo"
)

program_labels <- c(
  "ECM" = "ECM",
  "Myofibroblast" = "Myofibroblast",
  "Epithelial_stress" = "Epithelial stress",
  "SenMayo" = "SenMayo"
)

program_colors <- c(
  "ECM" = "#159D9A",
  "Myofibroblast" = "#3B6FB6",
  "Epithelial_stress" = "#7C4DAB",
  "SenMayo" = "#D95F70"
)

d <- d %>%
  filter(
    program %in%
      program_order
  ) %>%
  mutate(
    program = factor(
      program,
      levels = program_order
    ),
    program_label =
      unname(
        program_labels[
          as.character(program)
        ]
      )
  ) %>%
  arrange(program)

if (nrow(d) != 4L) {
  stop(
    "Expected four target programs; found ",
    nrow(d),
    "."
  )
}

if (
  any(!is.finite(d$shared_raw)) ||
  any(!is.finite(d$residual_raw))
) {
  stop(
    "Panel C contains non-finite raw metrics."
  )
}

write.csv(
  d,
  file.path(
    panel_dir,
    "Fig6C_final_scatter_source_values.csv"
  ),
  row.names = FALSE
)

x_min <- max(
  0,
  min(d$shared_raw) - 0.10
)

x_max <- min(
  1.08,
  max(d$shared_raw) + 0.14
)

y_range <- range(
  c(
    0,
    d$residual_raw
  ),
  na.rm = TRUE
)

y_padding <- max(
  diff(y_range) * 0.14,
  0.015
)

y_min <- min(
  0,
  y_range[1] - 0.20 * y_padding
)

y_max <- y_range[2] +
  1.60 * y_padding

p_C <- ggplot(
  d,
  aes(
    x = shared_raw,
    y = residual_raw
  )
) +
  geom_hline(
    yintercept = 0,
    linewidth = 0.45,
    color = "#94A3B8"
  ) +
  geom_point(
    aes(
      fill = program
    ),
    shape = 21,
    color = "white",
    stroke = 0.9,
    size = 6.5
  ) +
  geom_text(
    aes(
      label = program_label
    ),
    hjust = -0.12,
    vjust = 0.45,
    fontface = "bold",
    size = 3.7
  ) +
  scale_fill_manual(
    values = program_colors,
    guide = "none"
  ) +
  scale_x_continuous(
    limits = c(
      x_min,
      x_max
    ),
    breaks = seq(
      0,
      1,
      by = 0.2
    ),
    expand = expansion(
      mult = c(
        0,
        0
      )
    )
  ) +
  scale_y_continuous(
    limits = c(
      y_min,
      y_max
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
      "Programs separate along shared and program-specific remodeling axes",
    subtitle =
      "Raw source metrics; no cross-component scaling",
    x =
      "Shared-template association\nMedian IPF Spearman correlation",
    y =
      "Program-specific residual shift\nIPF minus HC q90 residual"
  ) +
  coord_cartesian(
    clip = "off"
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
    axis.title = element_text(
      size = 10
    ),
    axis.text = element_text(
      size = 9
    ),
    plot.margin = margin(
      8,
      68,
      8,
      8
    )
  )

ggsave(
  output_file,
  p_C,
  width = 6.7,
  height = 4.6,
  dpi = 300,
  bg = "white"
)

cat("\n========================================\n")
cat("FIGURE 6 PANEL C FINALIZED\n")
cat("========================================\n\n")

print(
  d[
    ,
    c(
      "program",
      "shared_raw",
      "residual_raw"
    )
  ],
  row.names = FALSE
)

cat("\nOutput:\n")
cat(output_file, "\n")
