suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(viridis)
})

project_root <- normalizePath(Sys.getenv("COSR_WORK_ROOT", unset = getwd()), mustWork = TRUE)

res_root <- file.path(
  project_root,
  "newresults_lung_fibrosis_Franzen",
  "02_pathological_program_CoSR_v2"
)

tables_by_sample_dir <- file.path(res_root, "tables_by_sample")
plot_root <- file.path(res_root, "plots")

dir.create(plot_root, recursive = TRUE, showWarnings = FALSE)

safe_name <- function(x) {
  x <- as.character(x)
  x <- gsub("[^A-Za-z0-9_.-]+", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  x
}

full_files <- list.files(
  tables_by_sample_dir,
  pattern = "_program_CoSR_full\\.csv$",
  recursive = TRUE,
  full.names = TRUE
)

if (length(full_files) == 0) {
  stop("没有找到 *_program_CoSR_full.csv，请检查 tables_by_sample 目录。")
}

cat("[02b] Found full result files:", length(full_files), "\n")

plot_one_metric <- function(df, sample_id, program_id, metric_col, out_file) {
  if (!metric_col %in% colnames(df)) return(NULL)

  d <- df %>%
    filter(program == program_id) %>%
    filter(!is.na(.data[[metric_col]]))

  if (nrow(d) == 0) return(NULL)

  signed_metric <- metric_col %in% c("CoSRu", "CoSRv")

  p <- ggplot(d, aes(x = pixel_x_lowres, y = pixel_y_lowres, color = .data[[metric_col]])) +
    geom_point(size = 0.45, alpha = 0.9) +
    coord_fixed() +
    scale_y_reverse() +
    labs(
      title = paste0(sample_id, " | ", program_id, " | ", metric_col),
      x = "H&E low-resolution pixel X",
      y = "H&E low-resolution pixel Y",
      color = metric_col
    ) +
    theme_classic(base_size = 10) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.line = element_line(linewidth = 0.4),
      axis.text = element_text(size = 8),
      axis.title = element_text(size = 9),
      legend.title = element_text(size = 8),
      legend.text = element_text(size = 7)
    )

  if (signed_metric) {
    lim <- max(abs(d[[metric_col]]), na.rm = TRUE)
    p <- p + scale_color_gradient2(
      low = "#2166AC",
      mid = "white",
      high = "#B2182B",
      midpoint = 0,
      limits = c(-lim, lim)
    )
  } else {
    p <- p + scale_color_viridis_c(option = "magma")
  }

  ggsave(out_file, p, width = 5.2, height = 4.6, dpi = 300)
}

plot_vector_map <- function(df, sample_id, program_id, out_file) {
  d <- df %>%
    filter(program == program_id) %>%
    filter(!is.na(program_score), !is.na(CoSRu), !is.na(CoSRv), !is.na(CoSR_magnitude))

  if (nrow(d) == 0) return(NULL)

  set.seed(1)
  max_arrows <- 650
  if (nrow(d) > max_arrows) {
    d_arrow <- d[sample(seq_len(nrow(d)), max_arrows), ]
  } else {
    d_arrow <- d
  }

  q_mag <- quantile(d_arrow$CoSR_magnitude, 0.90, na.rm = TRUE)
  if (is.na(q_mag) || q_mag == 0) q_mag <- 1

  arrow_scale <- diff(range(d$pixel_x_lowres, na.rm = TRUE)) * 0.020 / q_mag

  d_arrow <- d_arrow %>%
    mutate(
      xend = pixel_x_lowres + CoSRu * arrow_scale,
      yend = pixel_y_lowres - CoSRv * arrow_scale
    )

  p <- ggplot(d, aes(x = pixel_x_lowres, y = pixel_y_lowres)) +
    geom_point(aes(color = program_score), size = 0.45, alpha = 0.85) +
    geom_segment(
      data = d_arrow,
      aes(xend = xend, yend = yend),
      arrow = arrow(length = unit(0.04, "inches")),
      linewidth = 0.22,
      alpha = 0.7,
      color = "black"
    ) +
    coord_fixed() +
    scale_y_reverse() +
    scale_color_viridis_c(option = "magma") +
    labs(
      title = paste0(sample_id, " | ", program_id, " | CoSR vector on program score"),
      x = "H&E low-resolution pixel X",
      y = "H&E low-resolution pixel Y",
      color = "Program score"
    ) +
    theme_classic(base_size = 10) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.line = element_line(linewidth = 0.4),
      axis.text = element_text(size = 8),
      axis.title = element_text(size = 9),
      legend.title = element_text(size = 8),
      legend.text = element_text(size = 7)
    )

  ggsave(out_file, p, width = 5.2, height = 4.6, dpi = 300)
}

for (f in full_files) {
  df <- read.csv(f, stringsAsFactors = FALSE)

  sample_id <- unique(df$sample)[1]
  sample_out <- file.path(plot_root, safe_name(sample_id))
  dir.create(sample_out, recursive = TRUE, showWarnings = FALSE)

  programs <- unique(df$program)

  cat("[02b] Plotting sample:", sample_id, "\n")
  cat("[02b] Programs:", paste(programs, collapse = ", "), "\n")

  for (prog in programs) {
    prog_safe <- safe_name(prog)

    for (metric in c("program_score", "CoSR_magnitude", "CoSRu", "CoSRv", "localR2")) {
      out_file <- file.path(
        sample_out,
        paste0(safe_name(sample_id), "_", prog_safe, "_", metric, ".png")
      )
      plot_one_metric(df, sample_id, prog, metric, out_file)
    }

    vector_file <- file.path(
      sample_out,
      paste0(safe_name(sample_id), "_", prog_safe, "_CoSR_vector_on_score.png")
    )
    plot_vector_map(df, sample_id, prog, vector_file)
  }
}

cat("[02b] Done. Plots saved to:\n")
cat(plot_root, "\n")
