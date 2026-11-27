# ============================================================
# 03b_lung_fibrosis_regenerate_HE_maps.R
#
# Purpose:
#   Regenerate representative H&E + CoSR remodeling maps from the
#   completed 03 outputs without rerunning the full biological analysis.
#
# Key fixes:
#   1) Selects biologically relevant tissue aliases rather than only four
#      hard-coded sample IDs.
#   2) Searches registered low-resolution and high-resolution 10x H&E images
#      in several sample-local candidate locations.
#   3) Never skips a missing image silently; writes a QC table and warnings.
#   4) Uses the current server spaceranger_root instead of stale Windows paths.
#   5) Uses a common color scale within each program across selected sections.
# ============================================================

source(file.path(Sys.getenv("COSR_CODE_ROOT", unset = getwd()), "analysis", "lung_workflow", "00_lung_fibrosis_config.R"))

check_required_packages(c(
  "ggplot2", "dplyr", "png", "jsonlite", "scales"
))

library(ggplot2)
library(dplyr)

cat("\n[03b] Regenerating representative H&E CoSR maps...\n")

# ------------------------------------------------------------
# 1. Paths and biological targets
# ------------------------------------------------------------
out_root <- file.path(
  results_root,
  "03_CoSR_pathological_remodeling_biology"
)

manifest_file <- file.path(
  out_root,
  "tables",
  "analysis_sample_manifest.csv"
)

spot_dir <- file.path(
  out_root,
  "spot_metrics_by_sample"
)

map_dir <- file.path(
  out_root,
  "HE_maps"
)

dir.create(map_dir, recursive = TRUE, showWarnings = FALSE)

target_tissues <- c(
  "TD021A",  # FS1
  "TD031",   # FS2
  "TD013",   # FS3
  "TD022",   # FS3
  "TD042"    # FS3, high burden / low reliability example
)

target_programs <- c(
  "ECM",
  "Myofibroblast",
  "Epithelial_stress",
  "SenMayo"
)

primary_localR2 <- 0.10
primary_hc_quantile <- 0.95

if (!file.exists(manifest_file)) {
  stop("Missing manifest: ", manifest_file)
}

if (!dir.exists(spot_dir)) {
  stop("Missing spot-metric directory: ", spot_dir)
}

manifest <- read.csv(
  manifest_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

required_manifest_cols <- c(
  "sample", "sample_safe", "subject_alias",
  "tissue_alias", "FS", "replicate", "spatial_dir"
)

if (!all(required_manifest_cols %in% colnames(manifest))) {
  stop(
    "Manifest is missing columns: ",
    paste(
      setdiff(required_manifest_cols, colnames(manifest)),
      collapse = ", "
    )
  )
}

selected <- manifest %>%
  filter(tissue_alias %in% target_tissues) %>%
  arrange(FS, tissue_alias, replicate, sample_safe)

if (nrow(selected) == 0) {
  stop(
    "No samples matched target tissue aliases: ",
    paste(target_tissues, collapse = ", ")
  )
}

write.csv(
  selected,
  file.path(map_dir, "HE_map_selected_sections.csv"),
  row.names = FALSE
)

cat("Selected sections:", nrow(selected), "\n")
print(
  selected[, c(
    "sample", "sample_safe", "subject_alias",
    "tissue_alias", "FS", "replicate"
  )],
  row.names = FALSE
)

# ------------------------------------------------------------
# 2. Image resolution helpers
#
# Important:
#   analysis_sample_manifest.csv may contain Windows spatial_dir paths
#   because preprocessing was originally run on Windows. On Linux, those
#   paths must not be used as the source of truth. The current server-side
#   spaceranger_root from 00_lung_fibrosis_config.R is authoritative.
# ------------------------------------------------------------
first_existing <- function(paths) {
  paths <- unique(paths[!is.na(paths) & nzchar(paths)])

  if (length(paths) == 0) {
    return(NA_character_)
  }

  hit <- paths[file.exists(paths)]

  if (length(hit) == 0) {
    return(NA_character_)
  }

  normalizePath(hit[1], winslash = "/", mustWork = TRUE)
}

if (!exists("spaceranger_root")) {
  stop(
    "00_lung_fibrosis_config.R did not define spaceranger_root."
  )
}

if (!dir.exists(spaceranger_root)) {
  stop(
    "Configured server spaceranger_root does not exist: ",
    spaceranger_root
  )
}

cat(
  "Authoritative server spaceranger_root:",
  normalizePath(
    spaceranger_root,
    winslash = "/",
    mustWork = TRUE
  ),
  "\n"
)

build_file_index <- function(root, filename) {
  hits <- list.files(
    root,
    pattern = paste0(
      "^",
      gsub("\\.", "\\\\.", filename),
      "$"
    ),
    recursive = TRUE,
    full.names = TRUE,
    ignore.case = FALSE
  )

  hits <- unique(hits[file.exists(hits)])

  if (length(hits) == 0) {
    return(character(0))
  }

  normalizePath(
    hits,
    winslash = "/",
    mustWork = TRUE
  )
}

lowres_index <- build_file_index(
  spaceranger_root,
  "tissue_lowres_image.png"
)

hires_index <- build_file_index(
  spaceranger_root,
  "tissue_hires_image.png"
)

scalefactor_index <- build_file_index(
  spaceranger_root,
  "scalefactors_json.json"
)

cat("Indexed lowres images:", length(lowres_index), "\n")
cat("Indexed hires images:", length(hires_index), "\n")
cat("Indexed scalefactor files:", length(scalefactor_index), "\n")

if (
  length(lowres_index) == 0 &&
    length(hires_index) == 0
) {
  stop(
    paste0(
      "No registered tissue_lowres_image.png or ",
      "tissue_hires_image.png was found under the current ",
      "server spaceranger_root: ",
      spaceranger_root
    )
  )
}

path_contains_sample <- function(paths, sample_safe_value) {
  if (length(paths) == 0) return(character(0))

  normalized <- gsub("\\\\", "/", paths)

  exact_component <- vapply(
    strsplit(normalized, "/", fixed = TRUE),
    function(path_parts) {
      sample_safe_value %in% path_parts
    },
    logical(1)
  )

  hits <- paths[exact_component]

  # Fallback for unusual directory names containing the sample ID plus
  # an extra suffix. This is used only when exact path-component matching
  # found nothing.
  if (length(hits) == 0) {
    hits <- paths[
      grepl(
        sample_safe_value,
        normalized,
        fixed = TRUE
      )
    ]
  }

  unique(hits)
}

rank_image_candidates <- function(paths) {
  if (length(paths) <= 1) return(paths)

  normalized <- gsub("\\\\", "/", paths)

  preferred_outs_spatial <- grepl(
    "/outs/spatial/tissue_(lowres|hires)_image\\.png$",
    normalized,
    perl = TRUE
  )

  preferred_spatial <- grepl(
    "/spatial/tissue_(lowres|hires)_image\\.png$",
    normalized,
    perl = TRUE
  )

  rank_value <- ifelse(
    preferred_outs_spatial,
    1L,
    ifelse(preferred_spatial, 2L, 3L)
  )

  paths[
    order(
      rank_value,
      nchar(normalized),
      normalized
    )
  ]
}

resolve_registered_image <- function(info_row) {
  sample_safe_value <- as.character(
    info_row$sample_safe[1]
  )

  manifest_spatial_dir <- as.character(
    info_row$spatial_dir[1]
  )

  lowres_hits <- rank_image_candidates(
    path_contains_sample(
      lowres_index,
      sample_safe_value
    )
  )

  if (length(lowres_hits) > 0) {
    selected_lowres <- lowres_hits[1]

    return(list(
      status = "ok",
      image_file = selected_lowres,
      image_type = "lowres",
      coordinate_multiplier = 1,
      resolved_spatial_dir = dirname(selected_lowres),
      note = paste0(
        "Resolved from current server spaceranger_root. ",
        "Manifest spatial_dir was: ",
        manifest_spatial_dir,
        if (length(lowres_hits) > 1) {
          paste0(
            ". Multiple candidates found; selected preferred path: ",
            selected_lowres
          )
        } else {
          ""
        }
      )
    ))
  }

  hires_hits <- rank_image_candidates(
    path_contains_sample(
      hires_index,
      sample_safe_value
    )
  )

  if (length(hires_hits) == 0) {
    return(list(
      status = "missing_registered_image",
      image_file = NA_character_,
      image_type = NA_character_,
      coordinate_multiplier = NA_real_,
      resolved_spatial_dir = NA_character_,
      note = paste0(
        "No registered lowres/hires image matched sample ",
        sample_safe_value,
        " under server spaceranger_root: ",
        spaceranger_root,
        ". Manifest spatial_dir was: ",
        manifest_spatial_dir
      )
    ))
  }

  selected_hires <- hires_hits[1]
  selected_hires_dir <- dirname(selected_hires)

  scale_file_same_dir <- file.path(
    selected_hires_dir,
    "scalefactors_json.json"
  )

  scale_file <- first_existing(
    scale_file_same_dir
  )

  if (is.na(scale_file)) {
    scale_hits <- path_contains_sample(
      scalefactor_index,
      sample_safe_value
    )

    # Prefer a scalefactor file in the same directory as the selected
    # hires image; otherwise use the same ranking logic.
    if (length(scale_hits) > 0) {
      same_dir <- scale_hits[
        dirname(scale_hits) == selected_hires_dir
      ]

      if (length(same_dir) > 0) {
        scale_file <- same_dir[1]
      } else {
        scale_hits <- scale_hits[
          order(
            nchar(scale_hits),
            scale_hits
          )
        ]
        scale_file <- scale_hits[1]
      }
    }
  }

  if (is.na(scale_file)) {
    return(list(
      status = "hires_without_scalefactors",
      image_file = selected_hires,
      image_type = "hires",
      coordinate_multiplier = NA_real_,
      resolved_spatial_dir = selected_hires_dir,
      note = paste0(
        "Hires image found under server spaceranger_root, but ",
        "scalefactors_json.json was not found for sample ",
        sample_safe_value
      )
    ))
  }

  sf <- jsonlite::fromJSON(scale_file)

  lowres_scale <- suppressWarnings(
    as.numeric(info_row$lowres_scale[1])
  )

  if (
    !is.finite(lowres_scale) &&
      "tissue_lowres_scalef" %in% names(sf)
  ) {
    lowres_scale <- as.numeric(
      sf$tissue_lowres_scalef
    )
  }

  hires_scale <- suppressWarnings(
    as.numeric(sf$tissue_hires_scalef)
  )

  if (
    !is.finite(lowres_scale) ||
      lowres_scale <= 0 ||
      !is.finite(hires_scale) ||
      hires_scale <= 0
  ) {
    return(list(
      status = "invalid_scalefactors",
      image_file = selected_hires,
      image_type = "hires",
      coordinate_multiplier = NA_real_,
      resolved_spatial_dir = selected_hires_dir,
      note = paste0(
        "Invalid scale factors. lowres=",
        lowres_scale,
        "; hires=",
        hires_scale,
        "; scalefactor file=",
        scale_file
      )
    ))
  }

  list(
    status = "ok",
    image_file = selected_hires,
    image_type = "hires",
    coordinate_multiplier =
      hires_scale / lowres_scale,
    resolved_spatial_dir = selected_hires_dir,
    note = paste0(
      "Resolved from current server spaceranger_root. ",
      "Coordinates converted from lowres to hires by multiplier ",
      signif(hires_scale / lowres_scale, 6),
      ". Manifest spatial_dir was: ",
      manifest_spatial_dir
    )
  )
}

# ------------------------------------------------------------
# 3. Read selected spot data and image metadata
# ------------------------------------------------------------
sample_objects <- list()
image_qc <- list()

for (ii in seq_len(nrow(selected))) {
  info <- selected[ii, , drop = FALSE]
  sample_safe_value <- info$sample_safe[1]

  rds_file <- file.path(
    spot_dir,
    paste0(
      sample_safe_value,
      "_CoSR_remodeling_spot_metrics.rds"
    )
  )

  image_info <- resolve_registered_image(info)

  qc_row <- data.frame(
    sample = info$sample[1],
    sample_safe = sample_safe_value,
    subject_alias = info$subject_alias[1],
    tissue_alias = info$tissue_alias[1],
    FS = info$FS[1],
    replicate = info$replicate[1],
    manifest_spatial_dir = info$spatial_dir[1],
    resolved_spatial_dir = image_info$resolved_spatial_dir,
    spot_rds_exists = file.exists(rds_file),
    image_status = image_info$status,
    image_type = image_info$image_type,
    image_file = image_info$image_file,
    coordinate_multiplier = image_info$coordinate_multiplier,
    maps_written = 0L,
    note = image_info$note,
    stringsAsFactors = FALSE
  )

  image_qc[[length(image_qc) + 1L]] <- qc_row

  if (!file.exists(rds_file)) {
    warning("Missing spot RDS: ", rds_file)
    next
  }

  if (!identical(image_info$status, "ok")) {
    warning(
      "H&E unavailable for ", sample_safe_value,
      ": ", image_info$status,
      " — ", image_info$note
    )
    next
  }

  d <- readRDS(rds_file)

  required_spot_cols <- c(
    "program", "barcode",
    "pixel_x_lowres", "pixel_y_lowres",
    "CoSR_norm_spot", "localR2",
    "reliable_primary", "active_primary"
  )

  if (!all(required_spot_cols %in% colnames(d))) {
    warning(
      "Spot RDS missing columns for ", sample_safe_value, ": ",
      paste(
        setdiff(required_spot_cols, colnames(d)),
        collapse = ", "
      )
    )
    next
  }

  d <- d[
    d$program %in% target_programs,
    ,
    drop = FALSE
  ]

  sample_objects[[sample_safe_value]] <- list(
    info = info,
    data = d,
    image_info = image_info
  )
}

image_qc_df <- bind_rows(image_qc)

write.csv(
  image_qc_df,
  file.path(map_dir, "HE_map_generation_QC_before_plotting.csv"),
  row.names = FALSE
)

if (length(sample_objects) == 0) {
  stop(
    paste0(
      "No selected section had both a spot RDS and a registered 10x H&E image.\n",
      "Inspect: ",
      file.path(
        map_dir,
        "HE_map_generation_QC_before_plotting.csv"
      )
    )
  )
}

# ------------------------------------------------------------
# 4. Common per-program CoSR color ranges
# ------------------------------------------------------------
program_scale_limits <- data.frame(
  program = target_programs,
  color_upper_q99 = NA_real_,
  stringsAsFactors = FALSE
)

for (prog in target_programs) {
  vals <- unlist(
    lapply(
      sample_objects,
      function(obj) {
        x <- obj$data
        x <- x[
          x$program == prog &
            x$reliable_primary %in% TRUE &
            is.finite(x$CoSR_norm_spot),
          "CoSR_norm_spot"
        ]
        as.numeric(x)
      }
    ),
    use.names = FALSE
  )

  vals <- vals[is.finite(vals)]

  if (length(vals) > 0) {
    program_scale_limits$color_upper_q99[
      program_scale_limits$program == prog
    ] <- as.numeric(
      stats::quantile(
        vals,
        probs = 0.99,
        na.rm = TRUE,
        names = FALSE
      )
    )
  }
}

write.csv(
  program_scale_limits,
  file.path(map_dir, "HE_map_program_color_scales.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------
# 5. Plot maps
# ------------------------------------------------------------
plot_one_map <- function(obj, prog, color_upper, file_path) {
  info <- obj$info
  d <- obj$data
  image_info <- obj$image_info

  dp <- d[d$program == prog, , drop = FALSE]

  if (nrow(dp) == 0) {
    return(FALSE)
  }

  he_img <- png::readPNG(image_info$image_file)
  img_h <- dim(he_img)[1]
  img_w <- dim(he_img)[2]
  mult <- image_info$coordinate_multiplier

  dp$plot_x <- dp$pixel_x_lowres * mult
  dp$plot_y <- img_h - dp$pixel_y_lowres * mult

  reliable <- (
    dp$reliable_primary %in% TRUE &
      is.finite(dp$CoSR_norm_spot) &
      is.finite(dp$localR2) &
      dp$localR2 >= primary_localR2
  )

  active <- (
    dp$active_primary %in% TRUE &
      reliable
  )

  d_reliable <- dp[reliable, , drop = FALSE]
  d_active <- dp[active, , drop = FALSE]

  if (!is.finite(color_upper) || color_upper <= 0) {
    finite_values <- dp$CoSR_norm_spot[
      is.finite(dp$CoSR_norm_spot)
    ]

    color_upper <- if (
      length(finite_values) > 0
    ) {
      max(finite_values, na.rm = TRUE)
    } else {
      1
    }
  }

  subtitle_text <- paste0(
    "reliable: ", sum(reliable), "/", nrow(dp),
    " (", sprintf("%.1f", 100 * mean(reliable)), "%); ",
    "HC-abnormal active: ", sum(active),
    " (", sprintf("%.1f", 100 * mean(active)), "%); ",
    "localR2 >= ", primary_localR2
  )

  p <- ggplot() +
    annotation_raster(
      he_img,
      xmin = 0,
      xmax = img_w,
      ymin = 0,
      ymax = img_h
    ) +
    geom_point(
      data = dp,
      aes(x = plot_x, y = plot_y),
      color = "grey75",
      size = 0.48,
      alpha = 0.30
    ) +
    geom_point(
      data = d_reliable,
      aes(
        x = plot_x,
        y = plot_y,
        color = CoSR_norm_spot
      ),
      size = 0.78,
      alpha = 0.90
    ) +
    geom_point(
      data = d_active,
      aes(x = plot_x, y = plot_y),
      shape = 21,
      fill = NA,
      color = "#00FFFF",
      stroke = 0.45,
      size = 1.15
    ) +
    coord_fixed(
      xlim = c(0, img_w),
      ylim = c(0, img_h),
      expand = FALSE
    ) +
    scale_color_viridis_c(
      option = "magma",
      limits = c(0, color_upper),
      oob = scales::squish,
      name = "Normalized\nphysical CoSR",
      na.value = "grey80"
    ) +
    labs(
      title = paste0(
        info$tissue_alias[1],
        " | ",
        info$sample[1],
        " | FS",
        info$FS[1],
        " | ",
        prog
      ),
      subtitle = subtitle_text,
      caption = paste0(
        "Cyan outlines: above HC ",
        primary_hc_quantile * 100,
        "% CoSR reference; image: ",
        image_info$image_type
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
        size = 8.4
      ),
      plot.caption = element_text(
        hjust = 0.5,
        size = 7.5
      )
    )

  ggsave(
    filename = file_path,
    plot = p,
    width = 7.2,
    height = 6.2,
    dpi = 300,
    bg = "white"
  )

  TRUE
}

maps_written_by_sample <- setNames(
  integer(length(sample_objects)),
  names(sample_objects)
)

for (sample_safe_value in names(sample_objects)) {
  obj <- sample_objects[[sample_safe_value]]
  info <- obj$info

  for (prog in target_programs) {
    color_upper <- program_scale_limits$color_upper_q99[
      program_scale_limits$program == prog
    ][1]

    map_file <- file.path(
      map_dir,
      paste0(
        info$tissue_alias[1],
        "_",
        sample_safe_value,
        "_FS",
        info$FS[1],
        "_",
        gsub("[^A-Za-z0-9._-]+", "_", prog),
        "_HE_CoSR_remodeling.png"
      )
    )

    ok <- plot_one_map(
      obj = obj,
      prog = prog,
      color_upper = color_upper,
      file_path = map_file
    )

    if (isTRUE(ok)) {
      maps_written_by_sample[sample_safe_value] <-
        maps_written_by_sample[sample_safe_value] + 1L
    }
  }
}

for (ii in seq_len(nrow(image_qc_df))) {
  s <- image_qc_df$sample_safe[ii]

  if (s %in% names(maps_written_by_sample)) {
    image_qc_df$maps_written[ii] <-
      maps_written_by_sample[[s]]
  }
}

write.csv(
  image_qc_df,
  file.path(map_dir, "HE_map_generation_QC.csv"),
  row.names = FALSE
)

cat("\n[03b] Done.\n")
cat("Map directory:", map_dir, "\n")
cat(
  "Maps written:",
  sum(image_qc_df$maps_written, na.rm = TRUE),
  "\n"
)
cat(
  "Sections with registered H&E:",
  sum(image_qc_df$image_status == "ok"),
  "/",
  nrow(image_qc_df),
  "\n"
)
cat(
  "QC table:",
  file.path(map_dir, "HE_map_generation_QC.csv"),
  "\n"
)
