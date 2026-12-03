test_that("single-patch species contribute their own patch to the training set", {
  profiles <- matrix(seq_len(20), ncol = 4)
  fit <- fit_patch_opca(profiles, species = c("a", "a", "b", "b", "c"), orient_pc1 = TRUE)
  expect_identical(fit$training_rows[3], 5L)
  expect_true(all(fit$loadings[, 1] < 0))
  expect_equal(project_patch_opca(fit, profiles)$OPCA1, fit$scores$PC1)
})

test_that("polygon profiles group chains and agree with all polygon distances", {
  skip_if_not_installed("sf")
  skip_if_not_installed("igraph")
  square <- function(x, y, width = 1) {
    sf::st_polygon(list(cbind(x + width * c(0, 1, 1, 0, 0), y + c(0, 0, 1, 1, 0))))
  }
  polygons <- sf::st_sf(geometry = sf::st_sfc(
    square(0, 0), square(11, 0), square(22, 0), square(40, 12),
    square(1, 16, 40), square(90, 45), crs = 25832
  ))
  patches <- build_patch_distances(polygons, merge_distance_m = 10, k_max = 2)
  expect_equal(patches$lookup$final_id[1:3], rep(1, 3))
  expect_equal(patches$areas$area_sq_m[1], 3)
  expect_true(all(patches$distances$final_id_1 != patches$distances$final_id_2))

  n <- nrow(patches$patches)
  all_distances <- matrix(as.numeric(sf::st_distance(patches$patches)), nrow = n)
  diag(all_distances) <- Inf
  for (i in seq_len(n)) {
    expected <- head(order(all_distances[i, ]), 2)
    observed <- patches$distances[patches$distances$final_id_1 == i, ]
    expect_identical(observed$final_id_2, expected)
    expect_equal(observed$distance_m, all_distances[i, expected])
  }

  two <- polygons[c(1L, 6L), ]
  distance <- build_patch_distances(two, k_max = 5)$distances
  expect_equal(nrow(distance), 2L)
  expect_equal(distance$distance_m, rep(as.numeric(sf::st_distance(two)[1, 2]), 2L))
})

test_that("landscape summaries pool available distances and retain all patch areas", {
  raw <- data.frame(
    final_id_1 = c(1L, 1L, 2L), final_id_2 = c(2L, 3L, 1L),
    distance_m = c(10, 1, 1)
  )
  areas <- data.frame(final_id = 1:3, area_sq_m = c(10, 20, 90))
  metrics <- summarize_patch_metrics(raw, areas, "A b", "broad_High", k_max = 1L)
  expect_equal(metrics$n_patches, 3)
  expect_equal(metrics$Total, 120)
  expect_equal(metrics$MedianNN, 1)

  others <- metrics[rep(1, 2), ]
  others$Species <- c("Coenonympha tullia", "C d")
  others$n_patches <- c(1, 8)
  others$MeanArea <- c(1e3, 80)
  correlations <- landscape_correlations(rbind(metrics, others), exclude_species = "coenonympha_tullia")
  expect_equal(correlations$correlations$broad_High["n_patches", "MeanArea"], 1)
})

test_that("rank sensitivity keeps the same eligible patches and archives the score correction", {
  dir <- tempfile("patch-opca-")
  on.exit(unlink(dir, recursive = TRUE))
  dir.create(dir)
  input <- file.path(dir, "raw")
  dir.create(input)
  for (species in c("genus_a", "genus_b")) {
    focal <- rep(1:5, c(5, 5, 5, 5, 3))
    rank <- sequence(c(5, 5, 5, 5, 3))
    distances <- data.frame(
      final_id_1 = focal, final_id_2 = (focal + rank - 1) %% 6 + 1,
      distance_m = 10 * focal + rank^1.2 + focal * rank * as.integer(species == "genus_b")
    )
    for (variant in c("", "_10m")) {
      saveRDS(distances, file.path(input, paste0(
        species, "_broad_High_distances_corrected_superpolygons", variant, ".rds"
      )))
    }
  }

  results <- run_opca_sensitivity(
    c(zero = input, `10m` = input), file.path(dir, "opca"),
    k_values = c(5, 3), schemes = "broad_High", plots = FALSE
  )
  expect_equal(results$manifest$n_profiles, rep(8, 4))
  expect_setequal(results$manifest$variant, c("zero", "10m"))
  scores <- readRDS(file.path(dir, "opca", "10m", "patch_opca_results.rds"))
  expect_equal(nrow(scores$broad_High$opca_patch_df), 8)
  expect_identical(attr(scores, "settings")$merge_variant, "10m")
})

test_that("grouped residual checks extract Moran's I from DHARMa", {
  skip_if_not_installed("dplyr")
  skip_if_not_installed("DHARMa")
  helpers <- new.env()
  sys.source(system.file("analysis", "spatial_analysis_helpers.R", package = "patchOPCA"), helpers)
  set.seed(37)
  locations <- expand.grid(x = seq(5, 25, by = 5), y = seq(5, 25, by = 5))
  locations <- rbind(locations, locations)
  n <- nrow(locations)
  residuals <- DHARMa::createDHARMa(
    simulatedResponse = matrix(rnorm(n * 50), nrow = n),
    observedResponse = rnorm(n), fittedPredictedResponse = rep(0, n),
    integerResponse = FALSE
  )
  result <- helpers$dharma_spatial_test_from_residuals(
    residuals, locations, c("x", "y"), grid_km = 5, nsim = 50
  )$table
  expect_equal(result$n_spatial_cells, 25)
  expect_true(is.finite(result$moran_observed))
  expect_true(is.finite(result$p_value))
})

test_that("the bundled landscapes run through the new and legacy score interfaces", {
  raw <- opca_demo$distances$zero
  ordered <- lapply(raw, function(records) reorder_distance_data(records)$distances)
  results <- run_all_opca(ordered, schemes = "broad_High", orient_pc1 = TRUE)
  expect_s3_class(results, "patch_opca_collection")
  expect_true("OPCA1" %in% names(results$broad_High$opca_patch_df))

  legacy <- results$broad_High
  class(legacy) <- "patch_fpca"
  new_profiles <- as.matrix(ordered[[1L]][1L, paste0("distance_", 1:5)])
  expect_equal(project_patch_fpca(legacy, new_profiles)$FPCA1,
               project_patch_opca(legacy, new_profiles)$OPCA1)

  dir <- tempfile("legacy-opca-")
  on.exit(unlink(dir, recursive = TRUE))
  save_fpca_results(results, dir)
  expect_true(file.exists(file.path(dir, "patch_fpca_results.rds")))
  legacy_result <- readRDS(file.path(dir, "patch_fpca_results.rds"))
  expect_true("FPCA1" %in% names(legacy_result$broad_High$fpca_patch_df))
})
