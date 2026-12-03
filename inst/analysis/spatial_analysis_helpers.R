# Helper functions for the manuscript spatial-autocorrelation analysis.
#
# These functions deliberately keep connectivity geometry and residual spatial
# structure separate. Edge-to-edge distances are used upstream to construct
# OPCA scores. Spatial covariates here are derived from representative patch
# locations and are never constructed from the edge-distance response matrix.

required_spatial_packages <- function(residual_nsim = 500) {
  c(
    "sf", "dplyr", "readr", "ggplot2",
    "vegan", "adespatial", "sdmTMB", "knitr",
    if (residual_nsim > 0) "DHARMa"
  )
}

assert_spatial_packages <- function(packages = required_spatial_packages()) {
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) {
    stop(
      "Install the packages required by the spatial report: ",
      paste(missing, collapse = ", "),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

normalise_species_id <- function(x) {
  x <- as.character(x)
  x <- sub("^Sorted_", "", x)
  x <- sub("_(broad|narrow)_.*$", "", x)
  x <- tolower(x)
  x <- gsub("[^a-z0-9]+", "_", x)
  gsub("^_+|_+$", "", x)
}

pretty_species_name <- function(x) {
  x <- gsub("_", " ", normalise_species_id(x), fixed = TRUE)
  tools::toTitleCase(x)
}

parse_scenario <- function(x) {
  x <- as.character(x)
  matched <- regexec("^(broad|narrow)_(High|Medium|Low)$", x)
  pieces <- regmatches(x, matched)
  ok <- lengths(pieces) == 3L
  if (!all(ok)) {
    stop(
      "Scenario names must use '<broad|narrow>_<High|Medium|Low>'. Invalid: ",
      paste(unique(x[!ok]), collapse = ", "),
      call. = FALSE
    )
  }
  data.frame(
    mapping = vapply(pieces, `[[`, character(1), 2L),
    quality = vapply(pieces, `[[`, character(1), 3L),
    stringsAsFactors = FALSE
  )
}

spatial_variant_spec <- function(variant = c("zero", "10m", "20m")) {
  variant <- match.arg(variant)
  switch(
    variant,
    zero = list(
      lookup_prefix = "PolygonToFinal_",
      area_prefix = "PatchAreas_CorrectedSuperpolygons_",
      distance_suffix = "_distances_corrected_superpolygons.rds",
      label = "0 m (touching polygons only)"
    ),
    `10m` = list(
      lookup_prefix = "PolygonToFinal_10m_",
      area_prefix = "PatchAreas_CorrectedSuperpolygons_10m_",
      distance_suffix = "_distances_corrected_superpolygons_10m.rds",
      label = "10 m merge distance"
    ),
    `20m` = list(
      lookup_prefix = "PolygonToFinal_20m_",
      area_prefix = "PatchAreas_CorrectedSuperpolygons_20m_",
      distance_suffix = "_distances_corrected_superpolygons_20m.rds",
      label = "20 m merge distance"
    )
  )
}

read_opca_patch_scores <- function(results_dir, results_file = NULL, merge_variant = NULL) {
  if (is.null(results_file)) {
    results_file <- file.path(results_dir, "patch_opca_results.rds")
    legacy_file <- file.path(results_dir, "patch_fpca_results.rds")
    if (!file.exists(results_file) && file.exists(legacy_file)) results_file <- legacy_file
  }
  if (!file.exists(results_file)) {
    stop(
      "Missing patch-level OPCA results: ", results_file,
      ". Set opca_results_dir to the directory containing this file, or ",
      "generate it with patchOPCA::save_opca_results().",
      call. = FALSE
    )
  }

  results <- readRDS(results_file)
  if (!is.list(results) || is.null(names(results))) {
    stop("patch_opca_results.rds must contain a named result list.", call. = FALSE)
  }

  score_variant <- attr(results, "settings")$merge_variant
  if (!is.null(merge_variant) && !is.null(score_variant) &&
      !identical(score_variant, merge_variant)) {
    stop("Score file uses the ", score_variant, " correction; report requested ",
         merge_variant, ".", call. = FALSE)
  }

  rows <- lapply(names(results), function(scenario) {
    result <- results[[scenario]]
    dat <- result$opca_patch_df
    if (is.null(dat)) dat <- result$fpca_patch_df
    if (is.null(dat) || !nrow(dat)) return(NULL)

    score_col <- intersect(c("OPCA1", "FPCA1", "PC1"), names(dat))
    id_col <- intersect(c("final_id_1", "final_id", "patch_id"), names(dat))
    if (!length(score_col) || !length(id_col)) {
      stop(
        "Scenario ", scenario,
        " lacks an OPCA1 score or final patch identifier.",
        call. = FALSE
      )
    }
    score_col <- score_col[[1L]]
    id_col <- id_col[[1L]]

    if ("species_full" %in% names(dat)) {
      species_id <- normalise_species_id(dat$species_full)
    } else if ("species" %in% names(dat)) {
      species_id <- normalise_species_id(dat$species)
    } else {
      stop("Scenario ", scenario, " lacks a species column.", call. = FALSE)
    }

    # PCA signs are arbitrary. Orient OPCA1 so larger scores consistently mean
    # shorter distances / greater structural connectivity. For the observed
    # positive, same-sign PC1 loadings this reverses the raw score sign.
    loadings <- result$loadings
    multiplier <- 1
    if (!is.null(loadings) && ncol(as.matrix(loadings)) >= 1L) {
      mean_loading <- mean(as.matrix(loadings)[, 1L], na.rm = TRUE)
      multiplier <- if (is.finite(mean_loading) && mean_loading > 0) -1 else 1
    } else {
      warning(
        "Scenario ", scenario,
        " has no loadings; OPCA1 sign was retained. Check its interpretation."
      )
    }

    parsed <- parse_scenario(scenario)
    data.frame(
      scenario = scenario,
      mapping = parsed$mapping[[1L]],
      quality = parsed$quality[[1L]],
      species_id = species_id,
      species = if ("species" %in% names(dat)) {
        as.character(dat$species)
      } else {
        pretty_species_name(species_id)
      },
      final_id = as.character(dat[[id_col]]),
      OPCA1_raw = as.numeric(dat[[score_col]]),
      OPCA1 = multiplier * as.numeric(dat[[score_col]]),
      opca_orientation_multiplier = multiplier,
      stringsAsFactors = FALSE
    )
  })

  scores <- dplyr::bind_rows(rows)
  if (!nrow(scores)) {
    stop("No patch-level OPCA tables were found in the result object.", call. = FALSE)
  }

  key <- c("species_id", "mapping", "quality", "final_id")
  duplicates <- scores |>
    dplyr::count(dplyr::across(dplyr::all_of(key)), name = "n") |>
    dplyr::filter(.data$n > 1L)
  if (nrow(duplicates)) {
    stop(
      "OPCA patch identifiers are duplicated within species/scenario. First duplicate: ",
      paste(unlist(duplicates[1L, key]), collapse = " / "),
      call. = FALSE
    )
  }
  scores
}

scenario_file_stem <- function(species_id, mapping, quality) {
  paste(species_id, mapping, quality, sep = "_")
}

read_final_patch_geometry <- function(
    patch_dir,
    species_id,
    mapping,
    quality,
    merge_variant = c("zero", "10m", "20m"),
    analysis_crs = 25832) {
  merge_variant <- match.arg(merge_variant)
  spec <- spatial_variant_spec(merge_variant)
  stem <- scenario_file_stem(species_id, mapping, quality)
  polygon_file <- file.path(patch_dir, paste0(stem, ".shp"))
  lookup_file <- file.path(patch_dir, paste0(spec$lookup_prefix, stem, ".csv"))
  area_file <- file.path(patch_dir, paste0(spec$area_prefix, stem, ".csv"))

  missing <- c(polygon_file, lookup_file, area_file)[
    !file.exists(c(polygon_file, lookup_file, area_file))
  ]
  if (length(missing)) {
    stop(
      "Missing files for ", stem, " (", spec$label, "): ",
      paste(missing, collapse = "; "),
      call. = FALSE
    )
  }

  polygons <- suppressWarnings(sf::st_read(polygon_file, quiet = TRUE))
  if (!nrow(polygons)) stop("Empty polygon file: ", polygon_file, call. = FALSE)
  if (is.na(sf::st_crs(polygons))) {
    stop("Polygon file has no CRS: ", polygon_file, call. = FALSE)
  }
  polygons <- sf::st_make_valid(polygons)
  polygons <- sf::st_transform(polygons, analysis_crs)
  polygons$polygon_id <- seq_len(nrow(polygons))

  lookup <- readr::read_csv(lookup_file, show_col_types = FALSE) |>
    dplyr::transmute(
      polygon_id = as.integer(.data$polygon_id),
      final_id = as.character(.data$final_id)
    )
  areas_raw <- readr::read_csv(area_file, show_col_types = FALSE)
  has_n_polygons <- "n_polygons" %in% names(areas_raw)
  areas <- areas_raw |>
    dplyr::transmute(
      final_id = as.character(.data$final_id),
      area_sq_m_file = as.numeric(.data$area_sq_m),
      n_polygons_file = if (has_n_polygons) {
        as.integer(.data$n_polygons)
      } else {
        NA_integer_
      }
    )

  if (anyNA(lookup$polygon_id) || anyNA(lookup$final_id)) {
    stop("Lookup contains missing polygon_id or final_id values: ", lookup_file, call. = FALSE)
  }
  if (anyDuplicated(lookup$polygon_id)) {
    stop("Lookup contains duplicated polygon_id values: ", lookup_file, call. = FALSE)
  }
  if (anyNA(areas$final_id) || anyDuplicated(areas$final_id)) {
    stop("Area table contains missing or duplicated final_id values: ", area_file, call. = FALSE)
  }

  missing_lookup <- setdiff(polygons$polygon_id, lookup$polygon_id)
  if (length(missing_lookup)) {
    stop(
      "Lookup does not cover every source polygon in ", stem,
      ". Missing polygon IDs include: ",
      paste(utils::head(missing_lookup, 8L), collapse = ", "),
      call. = FALSE
    )
  }
  unexpected_lookup <- setdiff(lookup$polygon_id, polygons$polygon_id)
  if (length(unexpected_lookup)) {
    stop(
      "Lookup contains polygon IDs absent from the shapefile in ", stem,
      ". Unexpected IDs include: ",
      paste(utils::head(unexpected_lookup, 8L), collapse = ", "),
      call. = FALSE
    )
  }

  final_polygons <- polygons |>
    dplyr::select("polygon_id") |>
    dplyr::left_join(lookup, by = "polygon_id") |>
    dplyr::group_by(.data$final_id) |>
    dplyr::summarise(n_source_polygons = dplyr::n(), .groups = "drop") |>
    dplyr::left_join(areas, by = "final_id")

  area_sq_m_geometry <- as.numeric(sf::st_area(final_polygons))
  perimeter_m <- as.numeric(sf::st_length(sf::st_boundary(final_polygons)))
  compactness <- 4 * pi * area_sq_m_geometry / (perimeter_m^2)

  point_surface <- suppressWarnings(sf::st_point_on_surface(final_polygons))
  centroid <- suppressWarnings(sf::st_centroid(final_polygons))
  point_xy <- sf::st_coordinates(point_surface)
  centroid_xy <- sf::st_coordinates(centroid)
  point_lonlat <- sf::st_coordinates(sf::st_transform(point_surface, 4326))

  final_polygons$species_id <- species_id
  final_polygons$mapping <- mapping
  final_polygons$quality <- quality
  final_polygons$scenario <- paste(mapping, quality, sep = "_")
  final_polygons$area_sq_m_geometry <- area_sq_m_geometry
  final_polygons$area_sq_m <- ifelse(
    is.finite(final_polygons$area_sq_m_file),
    final_polygons$area_sq_m_file,
    area_sq_m_geometry
  )
  final_polygons$area_relative_error <- abs(
    final_polygons$area_sq_m_file - area_sq_m_geometry
  ) / pmax(area_sq_m_geometry, 1)
  final_polygons$area_km2 <- final_polygons$area_sq_m / 1e6
  final_polygons$perimeter_km <- perimeter_m / 1000
  final_polygons$compactness <- compactness
  final_polygons$longitude <- point_lonlat[, 1L]
  final_polygons$latitude <- point_lonlat[, 2L]
  final_polygons$point_X_km <- point_xy[, 1L] / 1000
  final_polygons$point_Y_km <- point_xy[, 2L] / 1000
  final_polygons$centroid_X_km <- centroid_xy[, 1L] / 1000
  final_polygons$centroid_Y_km <- centroid_xy[, 2L] / 1000
  final_polygons$centroid_to_surface_km <- as.numeric(
    sf::st_distance(centroid, point_surface, by_element = TRUE)
  ) / 1000
  final_polygons$source_polygon_file <- polygon_file
  final_polygons$source_lookup_file <- lookup_file
  final_polygons$source_area_file <- area_file
  final_polygons
}

assemble_spatial_analysis_data <- function(
    scores,
    patch_dir,
    merge_variant = c("zero", "10m", "20m"),
    analysis_crs = 25832,
    strict = TRUE) {
  merge_variant <- match.arg(merge_variant)
  combinations <- scores |>
    dplyr::distinct(.data$species_id, .data$mapping, .data$quality) |>
    dplyr::arrange(.data$species_id, .data$mapping, .data$quality)

  geometries <- lapply(seq_len(nrow(combinations)), function(i) {
    read_final_patch_geometry(
      patch_dir = patch_dir,
      species_id = combinations$species_id[[i]],
      mapping = combinations$mapping[[i]],
      quality = combinations$quality[[i]],
      merge_variant = merge_variant,
      analysis_crs = analysis_crs
    )
  })
  geometry <- do.call(rbind, geometries)

  join_key <- c("species_id", "mapping", "quality", "scenario", "final_id")
  missing_geometry <- dplyr::anti_join(
    scores,
    sf::st_drop_geometry(geometry),
    by = join_key
  )
  if (strict && nrow(missing_geometry)) {
    examples <- missing_geometry |>
      dplyr::select(dplyr::all_of(join_key)) |>
      utils::head(8L)
    stop(
      "OPCA IDs do not match the selected geometry/area variant. ",
      "This usually means that OPCA was run on a different 0 m/10 m/20 m correction. ",
      "Examples:\n", paste(utils::capture.output(print(examples)), collapse = "\n"),
      call. = FALSE
    )
  }

  analysis_sf <- geometry |>
    dplyr::inner_join(scores, by = join_key)

  if (!nrow(analysis_sf)) {
    stop("No OPCA rows matched the final patch geometries.", call. = FALSE)
  }
  analysis_sf
}

prepare_model_data <- function(analysis_sf, area_transform = c("log_m2", "log1p_ha")) {
  area_transform <- match.arg(area_transform)
  dat <- sf::st_drop_geometry(analysis_sf)
  dat$mapping <- factor(dat$mapping, levels = c("broad", "narrow"))
  dat$quality <- factor(dat$quality, levels = c("High", "Medium", "Low"))
  dat$species <- factor(dat$species)
  dat$scenario <- factor(
    dat$scenario,
    levels = c(
      "broad_High", "broad_Medium", "broad_Low",
      "narrow_High", "narrow_Medium", "narrow_Low"
    )
  )
  if (any(!is.finite(dat$area_sq_m) | dat$area_sq_m <= 0)) {
    stop("Patch areas must be positive and finite before log transformation.", call. = FALSE)
  }
  required_numeric <- c(
    "OPCA1", "longitude", "latitude", "point_X_km", "point_Y_km",
    "centroid_X_km", "centroid_Y_km"
  )
  keep <- Reduce(`&`, lapply(dat[required_numeric], is.finite)) &
    stats::complete.cases(dat[c("species", "mapping", "quality")])
  if (any(!keep)) warning(sum(!keep), " incomplete rows were omitted from model data.")
  dat <- droplevels(dat[keep, , drop = FALSE])
  if (nrow(dat) < 20L) stop("Too few complete patch observations.", call. = FALSE)

  standardize <- function(x, column) {
    spread <- stats::sd(x)
    if (!is.finite(spread) || spread == 0) {
      stop(column, " has no finite variation and cannot be standardized.", call. = FALSE)
    }
    (x - mean(x)) / spread
  }
  dat$log_area <- switch(
    area_transform, log_m2 = log(dat$area_sq_m), log1p_ha = log1p(dat$area_sq_m / 1e4)
  )
  dat$log_area_z <- standardize(dat$log_area, "Transformed patch area")
  dat$OPCA1_z <- standardize(dat$OPCA1, "OPCA1")
  dat$longitude_z <- standardize(dat$longitude, "Longitude")
  dat$latitude_z <- standardize(dat$latitude, "Latitude")
  dat
}

coordinate_trend_block <- function(data) {
  matrix <- stats::model.matrix(~ longitude_z * latitude_z, data = data)
  list(matrix = matrix[, -1L, drop = FALSE])
}

geometry_support_summary <- function(model_data) {
  probs <- c(0, 0.5, 0.75, 0.9, 0.95, 0.99, 1)
  variables <- c(
    "area_km2", "compactness", "centroid_to_surface_km",
    "area_relative_error"
  )
  rows <- lapply(variables, function(variable) {
    values <- model_data[[variable]]
    qs <- stats::quantile(values, probs = probs, na.rm = TRUE, names = FALSE)
    data.frame(
      variable = variable,
      quantile = paste0(probs * 100, "%"),
      value = as.numeric(qs),
      stringsAsFactors = FALSE
    )
  })
  dplyr::bind_rows(rows)
}

assign_spatial_cells <- function(data, xy_cols, grid_km) {
  if (length(xy_cols) != 2L || !all(xy_cols %in% names(data))) {
    stop("xy_cols must name two coordinate columns.", call. = FALSE)
  }
  if (!is.numeric(grid_km) || length(grid_km) != 1L || grid_km <= 0) {
    stop("grid_km must be one positive number.", call. = FALSE)
  }
  x_index <- floor(data[[xy_cols[[1L]]]] / grid_km)
  y_index <- floor(data[[xy_cols[[2L]]]] / grid_km)
  paste(x_index, y_index, sep = ":")
}

select_mem_block <- function(
    data,
    xy_cols,
    grid_km = 10,
    ecological_formula = OPCA1_z ~ log_area_z + species + mapping + quality,
    method = c("MIR", "FWD"),
    nperm = 999,
    nperm_global = 9999) {
  method <- match.arg(method)
  residual_value <- stats::residuals(stats::lm(ecological_formula, data = data, model = FALSE))
  cell_id <- assign_spatial_cells(data, xy_cols = xy_cols, grid_km = grid_km)

  cell_data <- data.frame(
    cell_id = cell_id,
    residual = residual_value,
    X = data[[xy_cols[[1L]]]],
    Y = data[[xy_cols[[2L]]]],
    stringsAsFactors = FALSE
  ) |>
    dplyr::group_by(.data$cell_id) |>
    dplyr::summarise(
      residual = mean(.data$residual),
      X = mean(.data$X),
      Y = mean(.data$Y),
      n_patches = dplyr::n(),
      .groups = "drop"
    ) |>
    dplyr::arrange(.data$cell_id)

  if (nrow(cell_data) < 10L) {
    stop("Fewer than 10 occupied spatial cells; dbMEM is not informative.", call. = FALSE)
  }

  mem_all <- adespatial::dbmem(
    as.matrix(cell_data[, c("X", "Y")]),
    MEM.autocor = "positive",
    store.listw = TRUE,
    silent = TRUE
  )
  listw <- attr(mem_all, "listw")
  selection <- adespatial::mem.select(
    x = cell_data$residual,
    listw = listw,
    method = method,
    MEM.autocor = "positive",
    MEM.all = TRUE,
    nperm = nperm,
    nperm.global = nperm_global,
    verbose = FALSE
  )

  selected <- selection$MEM.select
  if (is.null(selected)) {
    selected <- matrix(numeric(0), nrow = nrow(cell_data), ncol = 0L)
  } else {
    selected <- as.matrix(selected)
    if (is.null(dim(selected))) selected <- matrix(selected, ncol = 1L)
    colnames(selected) <- paste0("MEM", seq_len(ncol(selected)))
  }

  observation_mem <- selected[match(cell_id, cell_data$cell_id), , drop = FALSE]
  rownames(observation_mem) <- NULL
  list(
    matrix = observation_mem,
    selected_at_cells = selected,
    cells = cell_data,
    cell_id = cell_id,
    all_mem_count = ncol(as.matrix(mem_all)),
    selected_mem_count = ncol(selected),
    selection = selection,
    xy_cols = xy_cols,
    grid_km = grid_km,
    method = method
  )
}

run_variance_partition <- function(data, spatial_block) {
  if (nrow(spatial_block$matrix) != nrow(data)) {
    stop("Spatial block rows do not match the model data.", call. = FALSE)
  }
  response <- data$OPCA1_z
  area <- data.frame(log_area_z = data$log_area_z)
  species <- stats::model.matrix(~ species, data = data)[, -1L, drop = FALSE]
  habitat <- stats::model.matrix(~ mapping + quality, data = data)[, -1L, drop = FALSE]
  spatial <- spatial_block$matrix

  if (ncol(spatial)) {
    partition <- vegan::varpart(response, area, species, habitat, spatial)
    blocks <- c("Area", "Species", "Habitat", "Spatial")
  } else {
    partition <- vegan::varpart(response, area, species, habitat)
    blocks <- c("Area", "Species", "Habitat")
  }

  # varpart lists each block first, followed by the combinations and full fit.
  fractions <- partition$part
  rows <- seq_along(blocks)
  full <- utils::tail(fractions$fract$Adj.R.square, 1L)
  table <- data.frame(
    block = blocks,
    marginal_adjusted_r2 = fractions$fract$Adj.R.square[rows],
    unique_adjusted_r2 = fractions$indfract$Adj.R.square[rows],
    full_model_adjusted_r2 = full
  )
  if (!ncol(spatial)) {
    table <- rbind(table, data.frame(
      block = "Spatial", marginal_adjusted_r2 = 0, unique_adjusted_r2 = 0,
      full_model_adjusted_r2 = full
    ))
  }
  list(varpart = partition, table = table, block_names = blocks)
}

varpart_fraction_table <- function(partition, support) {
  fractions <- as.data.frame(partition$part$indfract)
  if (!nrow(fractions)) {
    return(data.frame())
  }
  fractions$fraction <- rownames(fractions)
  rownames(fractions) <- NULL
  fractions$support <- support
  fractions |>
    dplyr::relocate("support", "fraction")
}

fit_spde_suite <- function(
    data,
    xy_cols = c("point_X_km", "point_Y_km"),
    cutoffs_km = c(10, 20, 40),
    formula = OPCA1_z ~ log_area_z + mapping + quality + (1 | species),
    include_trend = FALSE,
    nonspatial = NULL) {
  cutoffs_km <- sort(unique(as.numeric(cutoffs_km)))
  if (!length(cutoffs_km) || any(!is.finite(cutoffs_km)) || any(cutoffs_km <= 0)) {
    stop("Mesh cutoffs must be positive finite numbers.", call. = FALSE)
  }

  if (is.null(nonspatial)) {
    nonspatial <- sdmTMB::sdmTMB(
      formula = formula, data = data, family = stats::gaussian(),
      spatial = "off", reml = FALSE
    )
  }
  trend <- if (isTRUE(include_trend)) {
    trend_formula <- stats::update.formula(formula, . ~ . + longitude_z * latitude_z)
    sdmTMB::sdmTMB(
      formula = trend_formula, data = data, family = stats::gaussian(),
      spatial = "off", reml = FALSE
    )
  }
  meshes <- lapply(cutoffs_km, function(cutoff) {
    sdmTMB::make_mesh(data, xy_cols = xy_cols, cutoff = cutoff)
  })
  spatial <- lapply(meshes, function(mesh) {
    sdmTMB::sdmTMB(
      formula = formula,
      data = data,
      mesh = mesh,
      family = stats::gaussian(),
      spatial = "on", reml = FALSE
    )
  })
  names(meshes) <- paste0("cutoff_", cutoffs_km, "km")
  names(spatial) <- names(meshes)
  list(
    nonspatial = nonspatial,
    trend = trend,
    spatial = spatial,
    meshes = meshes,
    cutoffs_km = cutoffs_km,
    xy_cols = xy_cols,
    formula = formula
  )
}

mesh_vertex_count <- function(mesh) {
  candidates <- list(
    try(mesh$mesh$loc, silent = TRUE),
    try(mesh$mesh$loc[, 1:2, drop = FALSE], silent = TRUE),
    try(mesh$loc, silent = TRUE)
  )
  for (candidate in candidates) {
    if (!inherits(candidate, "try-error") && !is.null(candidate)) {
      n <- nrow(candidate)
      if (length(n) && is.finite(n)) return(as.integer(n))
    }
  }
  NA_integer_
}

tidy_spde_suite <- function(suite, confidence = 0.95) {
  models <- c(list(nonspatial = suite$nonspatial), suite$spatial)
  labels <- c("nonspatial", rep("SPDE", length(suite$spatial)))
  cutoffs <- c(NA_real_, suite$cutoffs_km)
  vertices <- c(NA_integer_, vapply(suite$meshes, mesh_vertex_count, integer(1L)))
  if (!is.null(suite$trend)) {
    models <- append(models, list(trend = suite$trend), after = 1L)
    labels <- append(labels, "coordinate_trend", after = 1L)
    cutoffs <- append(cutoffs, NA_real_, after = 1L)
    vertices <- append(vertices, NA_integer_, after = 1L)
  }
  fixed <- dplyr::bind_rows(Map(function(fit, label, cutoff) {
    dplyr::mutate(
      as.data.frame(sdmTMB::tidy(fit, conf.int = TRUE, conf.level = confidence)),
      model = label, cutoff_km = cutoff
    )
  }, models, labels, cutoffs))

  random_parameters <- dplyr::bind_rows(lapply(seq_along(suite$spatial), function(i) {
    dplyr::mutate(
      as.data.frame(sdmTMB::tidy(
        suite$spatial[[i]], effects = "ran_pars", conf.int = TRUE,
        conf.level = confidence
      )),
      model = "SPDE",
      cutoff_km = suite$cutoffs_km[[i]]
    )
  }))

  aic <- data.frame(
    model = labels, cutoff_km = cutoffs,
    AIC = vapply(models, stats::AIC, numeric(1L)), mesh_vertices = vertices,
    row.names = NULL
  )
  aic$delta_AIC <- aic$AIC - min(aic$AIC, na.rm = TRUE)
  list(fixed = fixed, random_parameters = random_parameters, aic = aic)
}

spde_sanity_log <- function(suite) {
  models <- c(list(nonspatial = suite$nonspatial, coordinate_trend = suite$trend),
              suite$spatial)
  models <- Filter(Negate(is.null), models)
  unlist(lapply(names(models), function(name) {
    logged <- character()
    output <- utils::capture.output(withCallingHandlers(
      sdmTMB::sanity(models[[name]]),
      message = function(m) {
        logged <<- c(logged, conditionMessage(m))
        invokeRestart("muffleMessage")
      },
      warning = function(w) {
        logged <<- c(logged, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ))
    c(paste0("Model: ", name), output, logged, "")
  }), use.names = FALSE)
}

compare_fixed_effects <- function(tidy_fixed, primary_cutoff_km) {
  nonspatial <- tidy_fixed |>
    dplyr::filter(.data$model == "nonspatial") |>
    dplyr::select(
      .data$term,
      nonspatial_estimate = .data$estimate,
      nonspatial_se = .data$std.error,
      nonspatial_low = .data$conf.low,
      nonspatial_high = .data$conf.high
    )
  spatial <- tidy_fixed |>
    dplyr::filter(
      .data$model == "SPDE",
      .data$cutoff_km == primary_cutoff_km
    ) |>
    dplyr::select(
      .data$term,
      spatial_estimate = .data$estimate,
      spatial_se = .data$std.error,
      spatial_low = .data$conf.low,
      spatial_high = .data$conf.high
    )
  dplyr::inner_join(nonspatial, spatial, by = "term") |>
    dplyr::mutate(
      absolute_change = .data$spatial_estimate - .data$nonspatial_estimate,
      proportional_change = dplyr::if_else(
        abs(.data$nonspatial_estimate) > 1e-8,
        .data$absolute_change / abs(.data$nonspatial_estimate),
        NA_real_
      ),
      same_sign = sign(.data$nonspatial_estimate) == sign(.data$spatial_estimate)
    )
}

make_dharma_residuals <- function(model, nsim = 500, seed = 37) {
  set.seed(seed)
  simulations <- stats::simulate(model, nsim = nsim, type = "mle-mvn")
  sdmTMB::dharma_residuals(
    simulations,
    model,
    plot = FALSE,
    return_DHARMa = TRUE
  )
}

dharma_spatial_test_from_residuals <- function(
    residuals,
    data,
    xy_cols,
    grid_km = 5,
    seed = 37,
    nsim = NA_integer_) {
  cell_id <- assign_spatial_cells(data, xy_cols = xy_cols, grid_km = grid_km)
  cell_factor <- factor(cell_id, levels = sort(unique(cell_id)))
  grouped <- DHARMa::recalculateResiduals(
    residuals,
    group = cell_factor,
    seed = seed
  )
  locations <- data.frame(
    cell_id = cell_factor,
    X = data[[xy_cols[[1L]]]],
    Y = data[[xy_cols[[2L]]]],
    stringsAsFactors = FALSE
  ) |>
    dplyr::group_by(.data$cell_id) |>
    dplyr::summarise(X = mean(.data$X), Y = mean(.data$Y), .groups = "drop") |>
    dplyr::arrange(.data$cell_id)

  test <- DHARMa::testSpatialAutocorrelation(
    grouped,
    x = locations$X,
    y = locations$Y,
    plot = FALSE
  )
  estimates <- test$statistic
  if (!"observed" %in% names(estimates) && length(test$estimate)) {
    estimates <- test$estimate
  }
  if (!length(estimates)) stop("DHARMa did not return Moran's I.", call. = FALSE)
  observed <- if ("observed" %in% names(estimates)) {
    unname(estimates[["observed"]])
  } else {
    unname(estimates[[1L]])
  }
  expected <- if ("expected" %in% names(estimates)) {
    unname(estimates[["expected"]])
  } else {
    NA_real_
  }
  result_table <- data.frame(
    moran_observed = observed,
    moran_expected = expected,
    p_value = test$p.value,
    n_spatial_cells = nrow(locations),
    grid_km = grid_km,
    nsim = nsim,
    stringsAsFactors = FALSE
  )
  list(
    table = result_table,
    test = test,
    grouped_residuals = grouped,
    locations = locations
  )
}

dharma_spatial_test <- function(
    model,
    data,
    xy_cols,
    grid_km = 5,
    nsim = 500,
    seed = 37) {
  residuals <- make_dharma_residuals(model, nsim = nsim, seed = seed)
  dharma_spatial_test_from_residuals(
    residuals = residuals,
    data = data,
    xy_cols = xy_cols,
    grid_km = grid_km,
    seed = seed,
    nsim = nsim
  )
}

spatial_field_at_observations <- function(model, data, grid_km = 5) {
  prediction <- as.data.frame(stats::predict(model))
  if (!"omega_s" %in% names(prediction)) {
    stop("The fitted model did not return an omega_s spatial field.", call. = FALSE)
  }
  data.frame(
    X = data$point_X_km,
    Y = data$point_Y_km,
    omega_s = prediction$omega_s,
    stringsAsFactors = FALSE
  ) |>
    dplyr::mutate(
      grid_x = floor(.data$X / grid_km) * grid_km + grid_km / 2,
      grid_y = floor(.data$Y / grid_km) * grid_km + grid_km / 2
    ) |>
    dplyr::group_by(.data$grid_x, .data$grid_y) |>
    dplyr::summarise(omega_s = mean(.data$omega_s), .groups = "drop")
}
