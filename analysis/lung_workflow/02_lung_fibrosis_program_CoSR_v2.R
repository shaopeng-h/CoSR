# ============================================================
# 02_lung_fibrosis_program_CoSR_v2.R
# Purpose:
#   对 human lung fibrosis Visium 每张切片计算病理程序 module scores，
#   并在 H&E-aligned tissue coordinate system 下估计 CoSR vector。
# Model:
#   program_score ~ u_tissue + v_tissue
# Outputs:
#   CoSRu, CoSRv, |CoSR|, localR2, expression/program score maps and vector maps
# ============================================================

source(file.path(Sys.getenv("COSR_CODE_ROOT", unset = getwd()), "analysis", "lung_workflow", "00_lung_fibrosis_config.R"))

check_required_packages(c(
  "Matrix", "ggplot2", "dplyr", "tibble", "readr", "png", "jsonlite", "viridis", "sp", "spgwr"
))

library(Matrix)
library(ggplot2)
library(dplyr)
library(tibble)
library(sp)
library(spgwr)

cat("\n[02] Lung fibrosis pathological-program CoSR starts...\n")

# -----------------------------
# parameters
# -----------------------------
# 第一轮建议只跑 0.05；做通后再改成 c(0.05, 0.10, 0.15, 0.20)
adapt_values <- c(0.05)
main_adapt <- 0.05

# 如果只想先测试某几个样本，在这里填 sample_safe；NULL 表示全部样本
# target_samples <- c("example_sample")
target_samples <- NULL

# 重点绘图的 program
plot_programs <- c("ECM", "Fibrotic_niche", "SenMayo", "TGFb_response", "EMT", "Myofibroblast", "AT2")

# -----------------------------
# outputs
# -----------------------------
processed_sample_dir <- file.path(processed_root, "01_preprocessed_samples")
preproc_summary_file <- file.path(processed_root, "tables", "lung_fibrosis_preprocessing_sample_summary.csv")

out_root <- file.path(results_root, "02_pathological_program_CoSR_v2")
dir_tables <- file.path(out_root, "tables")
dir_by_sample <- file.path(out_root, "tables_by_sample")
dir_plots <- file.path(out_root, "plots")
dir.create(dir_tables, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_by_sample, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_plots, recursive = TRUE, showWarnings = FALSE)

# -----------------------------
# gene sets
# 注：这是第一版可解释病理程序 gene set。后续可根据 Franzen / STExplorer 的 SenMayo、ECM、EMT 列表进一步替换。
# -----------------------------
program_gene_sets <- list(
  ECM = c("COL1A1", "COL1A2", "COL3A1", "COL5A1", "COL6A1", "COL6A2", "FN1", "DCN", "LUM", "POSTN", "TNC", "THY1", "MMP2", "MMP7", "MMP9", "SPP1", "ITGA5", "CTGF", "LOX", "VCAN"),
  Fibrotic_niche = c("COL1A1", "COL1A2", "COL3A1", "FN1", "POSTN", "CTHRC1", "SPP1", "MMP7", "MMP2", "TNC", "ACTA2", "TAGLN", "MYL9", "PDGFRB", "LOX", "CTGF", "THY1", "SPARC"),
  SenMayo = c("CDKN1A", "CDKN2A", "IL6", "CXCL8", "CCL2", "MMP1", "MMP3", "MMP10", "MMP12", "SERPINE1", "IGFBP3", "IGFBP7", "TGFB1", "TNF", "VEGFA", "ANGPTL4", "EREG", "AREG", "CCN1", "CCN2", "PLAUR", "NOX4"),
  EMT = c("VIM", "FN1", "SNAI1", "SNAI2", "TWIST1", "TWIST2", "ZEB1", "ZEB2", "CDH2", "ITGA5", "MMP2", "MMP9", "SPARC", "COL1A1", "COL3A1"),
  TGFb_response = c("TGFB1", "TGFBR1", "TGFBR2", "SMAD2", "SMAD3", "SMAD7", "SERPINE1", "CTGF", "COL1A1", "COL1A2", "FN1", "ID1", "ID2", "NOX4", "ACTA2"),
  AT2 = c("SFTPC", "SFTPA1", "SFTPA2", "SFTPB", "SLC34A2", "ABCA3", "NAPSA", "LAMP3", "ETV5", "PGC"),
  Myofibroblast = c("ACTA2", "TAGLN", "MYL9", "COL1A1", "COL3A1", "POSTN", "PDGFRB", "THY1", "LOX", "CTHRC1", "SPARC", "CNN1"),
  Macrophage = c("C1QA", "C1QB", "C1QC", "CD68", "LST1", "TYROBP", "APOE", "MARCO", "SPP1", "MSR1", "FCGR3A", "MRC1"),
  Endothelial = c("PECAM1", "VWF", "KDR", "CLDN5", "EMCN", "RAMP2", "FLT1"),
  Epithelial_stress = c("KRT8", "KRT17", "KRT19", "CLDN4", "TACSTD2", "CEACAM6", "MUC1", "EPCAM")
)

# 保存 gene set
program_gene_set_df <- bind_rows(lapply(names(program_gene_sets), function(nm) {
  data.frame(program = nm, gene = program_gene_sets[[nm]], stringsAsFactors = FALSE)
}))
write.csv(program_gene_set_df, file.path(dir_tables, "program_gene_sets_v1.csv"), row.names = FALSE)

# -----------------------------
# plotting helpers
# -----------------------------
read_sample_lowres <- function(sample_info) {
  spatial_dir <- sample_info$spatial_dir[1]
  lowres_img_file <- file.path(spatial_dir, "tissue_lowres_image.png")
  if (!file.exists(lowres_img_file)) return(NULL)
  img <- png::readPNG(lowres_img_file)
  list(img = img, img_h = dim(img)[1], img_w = dim(img)[2])
}

plot_he_continuous <- function(df, he, value_col, title, legend_title, file_path, option = "viridis", point_size = 0.85) {
  if (is.null(he)) return(NULL)
  df_plot <- add_plot_xy(df, he$img_h)
  p <- ggplot() +
    annotation_raster(he$img, xmin = 0, xmax = he$img_w, ymin = 0, ymax = he$img_h) +
    geom_point(data = df_plot, aes(x = plot_x, y = plot_y, color = .data[[value_col]]), size = point_size, alpha = 0.86) +
    coord_fixed(xlim = c(0, he$img_w), ylim = c(0, he$img_h), expand = FALSE) +
    scale_color_viridis_c(option = option, name = legend_title, na.value = "grey85") +
    labs(title = title) +
    theme_void(base_size = 11, base_family = "Arial") +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"), legend.position = "right")
  ggsave(file_path, p, width = 6.4, height = 6, dpi = 300, bg = "white")
}

plot_he_signed <- function(df, he, value_col, title, legend_title, file_path, point_size = 0.85) {
  if (is.null(he)) return(NULL)
  df_plot <- add_plot_xy(df, he$img_h)
  lim <- max(abs(df_plot[[value_col]]), na.rm = TRUE)
  if (!is.finite(lim) || lim == 0) lim <- 1
  p <- ggplot() +
    annotation_raster(he$img, xmin = 0, xmax = he$img_w, ymin = 0, ymax = he$img_h) +
    geom_point(data = df_plot, aes(x = plot_x, y = plot_y, color = .data[[value_col]]), size = point_size, alpha = 0.86) +
    coord_fixed(xlim = c(0, he$img_w), ylim = c(0, he$img_h), expand = FALSE) +
    scale_color_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-lim, lim), name = legend_title) +
    labs(title = title) +
    theme_void(base_size = 11, base_family = "Arial") +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"), legend.position = "right")
  ggsave(file_path, p, width = 6.4, height = 6, dpi = 300, bg = "white")
}

plot_expression_with_vector <- function(df, he, title, file_path, background_col = "program_score") {
  if (is.null(he)) return(NULL)
  df_plot <- add_plot_xy(df, he$img_h)
  df_arrow <- df_plot %>%
    filter(is.finite(vx_pixel), is.finite(vy_pixel), is.finite(CoSR_magnitude)) %>%
    mutate(
      vec_norm = sqrt(vx_pixel^2 + vy_pixel^2),
      ax = ifelse(vec_norm > 0, vx_pixel / vec_norm, 0),
      ay = ifelse(vec_norm > 0, vy_pixel / vec_norm, 0)
    )
  arrow_len_pixel <- 10
  p <- ggplot() +
    annotation_raster(he$img, xmin = 0, xmax = he$img_w, ymin = 0, ymax = he$img_h) +
    geom_point(data = df_plot, aes(x = plot_x, y = plot_y, color = .data[[background_col]]), size = 0.75, alpha = 0.82) +
    geom_segment(
      data = df_arrow,
      aes(x = plot_x, y = plot_y, xend = plot_x + arrow_len_pixel * ax, yend = plot_y - arrow_len_pixel * ay),
      arrow = arrow(length = unit(0.04, "inches")), linewidth = 0.23, alpha = 0.62, inherit.aes = FALSE
    ) +
    coord_fixed(xlim = c(0, he$img_w), ylim = c(0, he$img_h), expand = FALSE) +
    scale_color_viridis_c(option = "viridis", name = "score", na.value = "grey85") +
    labs(title = title) +
    theme_void(base_size = 11, base_family = "Arial") +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"), legend.position = "right")
  ggsave(file_path, p, width = 6.4, height = 6, dpi = 300, bg = "white")
}

# -----------------------------
# GWR helper
# -----------------------------
run_gwr_one_program <- function(df, sample_id, program_name, adapt_value) {
  df_model <- df %>%
    filter(is.finite(program_score), is.finite(u_tissue), is.finite(v_tissue))

  if (nrow(df_model) < 30 || sd(df_model$program_score, na.rm = TRUE) < 1e-8) {
    return(NULL)
  }

  spdf <- SpatialPointsDataFrame(
    coords = cbind(df_model$u_tissue, df_model$v_tissue),
    data = df_model,
    proj4string = CRS(as.character(NA))
  )

  fit <- tryCatch({
    spgwr::gwr(
      program_score ~ u_tissue + v_tissue,
      data = spdf,
      bandwidth = adapt_value,
      adapt = adapt_value,
      hatmatrix = TRUE
    )
  }, error = function(e) {
    message("GWR failed: ", sample_id, " | ", program_name, " | adapt=", adapt_value, " | ", e$message)
    NULL
  })

  if (is.null(fit)) return(NULL)

  sdf <- fit$SDF@data
  CoSRu <- if ("u_tissue" %in% colnames(sdf)) sdf$u_tissue else rep(NA_real_, nrow(df_model))
  CoSRv <- if ("v_tissue" %in% colnames(sdf)) sdf$v_tissue else rep(NA_real_, nrow(df_model))
  localR2 <- if ("localR2" %in% colnames(sdf)) sdf$localR2 else rep(NA_real_, nrow(df_model))

  df_model %>%
    mutate(
      sample = sample_id,
      program = program_name,
      adapt_value = adapt_value,
      CoSRu = CoSRu,
      CoSRv = CoSRv,
      CoSR_magnitude = sqrt(CoSRu^2 + CoSRv^2),
      localR2 = localR2,
      # CoSR vector in H&E pixel coordinate: approximate mapping via PCA components
      vx_HE = CoSRu,
      vy_HE = CoSRv,
      vx_pixel = vx_HE,
      vy_pixel = -vy_HE
    )
}

# -----------------------------
# -----------------------------
# Run mode: pilot/full server run
# -----------------------------
# TRUE  = 只跑少数样本/少数 program，用于测试
# FALSE = 正式全量运行所有样本和所有 program
pilot_mode <- FALSE

if (pilot_mode) {
  target_samples <- c("V10T03-279-B1", "V10T03-280-D1")
  run_programs <- c("ECM", "SenMayo", "TGFb_response")

  program_gene_sets <- program_gene_sets[names(program_gene_sets) %in% run_programs]
  plot_programs <- names(program_gene_sets)

  cat("\n[02] Pilot mode ON\n")
  cat("Pilot samples:", paste(target_samples, collapse = ", "), "\n")
  cat("Pilot programs:", paste(names(program_gene_sets), collapse = ", "), "\n")

} else {
  target_samples <- NULL

  # 正式运行时，默认对 program_gene_sets 中所有 program 作图
  plot_programs <- names(program_gene_sets)

  cat("\n[02] Full mode ON\n")
  cat("Samples: all samples in preprocessing summary\n")
  cat("Programs:", paste(names(program_gene_sets), collapse = ", "), "\n")
}

if (length(program_gene_sets) == 0) {
  stop("[02] program_gene_sets 为空：请检查 program gene set 定义。")
}

if (!exists("plot_programs") || length(plot_programs) == 0) {
  plot_programs <- names(program_gene_sets)
}

plot_programs <- intersect(plot_programs, names(program_gene_sets))

if (length(plot_programs) == 0) {
  stop("[02] plot_programs 为空：没有 program 会被画图。")
}

# load samples
# -----------------------------
if (!file.exists(preproc_summary_file)) {
  stop("找不到预处理 summary，请先运行 01_lung_fibrosis_preprocessing.R")
}
preproc_summary <- read.csv(preproc_summary_file, stringsAsFactors = FALSE)
if (!is.null(target_samples)) preproc_summary <- preproc_summary %>% filter(sample_safe %in% target_samples | sample %in% target_samples)

sample_level_summary <- list()
all_summary_list <- list()

for (ii in seq_len(nrow(preproc_summary))) {
  info <- preproc_summary[ii, ]
  sample_id <- info$sample
  sample_safe <- info$sample_safe
  cat("\n[02] Sample:", sample_id, "\n")

  sample_dir <- file.path(processed_sample_dir, sample_safe)
  counts_file <- file.path(sample_dir, "filtered_counts_sparse.rds")
  logcpm_file <- file.path(sample_dir, "filtered_logCPM_sparse.rds")
  coords_file <- file.path(sample_dir, "filtered_coords_with_tissue_axes.csv")
  if (!file.exists(logcpm_file) || !file.exists(coords_file)) {
    warning("缺少预处理文件，跳过: ", sample_id)
    next
  }

  logcpm <- readRDS(logcpm_file)
  coords <- read.csv(coords_file, stringsAsFactors = FALSE)
  stopifnot(identical(colnames(logcpm), coords$barcode))

  # module scores long table
  score_list <- list()
  gene_usage_list <- list()
  for (prog in names(program_gene_sets)) {
    sc <- compute_gene_set_score(logcpm, program_gene_sets[[prog]], min_genes = 3)
    score_list[[prog]] <- data.frame(
      sample = sample_id,
      barcode = coords$barcode,
      program = prog,
      program_score = sc$score,
      n_genes_used = sc$n_genes,
      stringsAsFactors = FALSE
    )
    gene_usage_list[[prog]] <- data.frame(
      sample = sample_id,
      program = prog,
      n_genes_used = sc$n_genes,
      genes_used = paste(sc$genes_used, collapse = ";"),
      stringsAsFactors = FALSE
    )
  }

  score_df <- bind_rows(score_list) %>%
    left_join(coords, by = c("sample", "barcode"))
  gene_usage_df <- bind_rows(gene_usage_list)

  write.csv(score_df, file.path(dir_by_sample, paste0(sample_safe, "_program_scores.csv")), row.names = FALSE)
  write.csv(gene_usage_df, file.path(dir_by_sample, paste0(sample_safe, "_program_gene_usage.csv")), row.names = FALSE)

  he <- read_sample_lowres(info)
  sample_plot_dir <- file.path(dir_plots, sample_safe)
  dir.create(sample_plot_dir, recursive = TRUE, showWarnings = FALSE)

  # GWR for each program and bandwidth
  sample_cosr_list <- list()
  for (prog in names(program_gene_sets)) {
    df_prog <- score_df %>% filter(program == prog)
    for (bw in adapt_values) {
      cat("  GWR:", prog, "adapt=", bw, "\n")
      res <- run_gwr_one_program(df_prog, sample_id, prog, bw)
      if (is.null(res)) next
      sample_cosr_list[[length(sample_cosr_list) + 1]] <- res
    }
  }

  sample_cosr <- bind_rows(sample_cosr_list)
  saveRDS(sample_cosr, file.path(dir_by_sample, paste0(sample_safe, "_program_CoSR_full.rds")))
  write.csv(
    sample_cosr %>% select(sample, barcode, program, adapt_value, program_score, CoSRu, CoSRv, CoSR_magnitude, localR2, u_tissue, v_tissue, pixel_x_lowres, pixel_y_lowres),
    file.path(dir_by_sample, paste0(sample_safe, "_program_CoSR_full.csv")),
    row.names = FALSE
  )

  # summary
  sample_summary <- sample_cosr %>%
    group_by(sample, program, adapt_value) %>%
    summarise(
      n_spots = n(),
      mean_program_score = mean(program_score, na.rm = TRUE),
      sd_program_score = sd(program_score, na.rm = TRUE),
      median_CoSR_magnitude = median(CoSR_magnitude, na.rm = TRUE),
      mean_CoSR_magnitude = mean(CoSR_magnitude, na.rm = TRUE),
      sd_CoSR_magnitude = sd(CoSR_magnitude, na.rm = TRUE),
      mean_localR2 = mean(localR2, na.rm = TRUE),
      median_localR2 = median(localR2, na.rm = TRUE),
      cor_score_CoSR_magnitude = suppressWarnings(cor(program_score, CoSR_magnitude, method = "spearman", use = "complete.obs")),
      .groups = "drop"
    )
  all_summary_list[[length(all_summary_list) + 1]] <- sample_summary

  # plots at main_adapt
  plot_df <- sample_cosr %>% filter(adapt_value == main_adapt, program %in% plot_programs)
  for (prog in unique(plot_df$program)) {
    dfp <- plot_df %>% filter(program == prog)
    if (nrow(dfp) == 0) next
    sp <- safe_name(prog)
    bw_safe <- safe_bw(main_adapt)

    plot_he_continuous(dfp, he, "program_score", paste0(sample_id, " | ", prog, " score over H&E"), "score", file.path(sample_plot_dir, paste0("HE_score_", sp, "_adapt_", bw_safe, ".png")), option = "viridis")
    plot_he_signed(dfp, he, "CoSRu", paste0(sample_id, " | ", prog, " signed CoSRu"), "CoSRu", file.path(sample_plot_dir, paste0("HE_signed_CoSRu_", sp, "_adapt_", bw_safe, ".png")))
    plot_he_signed(dfp, he, "CoSRv", paste0(sample_id, " | ", prog, " signed CoSRv"), "CoSRv", file.path(sample_plot_dir, paste0("HE_signed_CoSRv_", sp, "_adapt_", bw_safe, ".png")))
    plot_he_continuous(dfp, he, "CoSR_magnitude", paste0(sample_id, " | ", prog, " |CoSR| over H&E"), "|CoSR|", file.path(sample_plot_dir, paste0("HE_CoSR_magnitude_", sp, "_adapt_", bw_safe, ".png")), option = "magma")
    plot_he_continuous(dfp, he, "localR2", paste0(sample_id, " | ", prog, " local R²"), "local R²", file.path(sample_plot_dir, paste0("HE_localR2_", sp, "_adapt_", bw_safe, ".png")), option = "cividis")
    plot_expression_with_vector(dfp, he, paste0(sample_id, " | ", prog, " score with CoSR vector"), file.path(sample_plot_dir, paste0("HE_score_with_CoSR_vector_", sp, "_adapt_", bw_safe, ".png")))
  }
}

program_summary <- bind_rows(all_summary_list)
write.csv(program_summary, file.path(dir_tables, "program_CoSR_summary_by_sample_program_bw.csv"), row.names = FALSE)

cat("\n[02] Done. Outputs:\n")
cat("Tables:", dir_tables, "\n")
cat("Per-sample tables:", dir_by_sample, "\n")
cat("Plots:", dir_plots, "\n")
