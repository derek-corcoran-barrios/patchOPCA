.write_opca_tables <- function(tables, directory) {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  for (name in names(tables)) {
    utils::write.csv(tables[[name]], file.path(directory, paste0(name, ".csv")), row.names = FALSE)
  }
}

.opca_correlation_table <- function(matrices) {
  do.call(rbind, lapply(names(matrices), function(scheme) {
    table <- as.data.frame(as.table(matrices[[scheme]]), stringsAsFactors = FALSE)
    names(table) <- c("metric_1", "metric_2", "rho")
    data.frame(scheme = scheme, table)
  }))
}

.plot_correlation <- function(correlation, title) {
  correlation <- correlation[, rev(seq_len(ncol(correlation))), drop = FALSE]
  n <- nrow(correlation)
  graphics::image(seq_len(n), seq_len(n), correlation, zlim = c(-1, 1),
                   col = grDevices::hcl.colors(25L, "Blue-Red 3"),
                   axes = FALSE, xlab = "", ylab = "", main = title)
  graphics::axis(1, seq_len(n), rownames(correlation), las = 2, cex.axis = 0.75)
  graphics::axis(2, seq_len(n), colnames(correlation), las = 2, cex.axis = 0.75)
  graphics::text(expand.grid(seq_len(n), seq_len(n)), labels = round(correlation, 2),
                 cex = 0.7)
  graphics::box()
}

.plot_opca_fit <- function(fit) {
  old <- graphics::par(mfrow = c(1, 3), mar = c(4, 4, 3, 1))
  on.exit(graphics::par(old))
  plot(fit, which = "loadings", components = seq_len(ncol(fit$loadings)))
  plot(fit, which = "component_share")
  scores <- fit$species_scores
  rows <- unique(round(seq(1, nrow(scores), length.out = min(nrow(scores), 2500L))))
  species <- fit$species_centroids$species
  colors <- grDevices::hcl.colors(length(species), "Dark 3")
  graphics::plot(scores$PC1[rows], scores$PC2[rows], xlab = "OPCA1", ylab = "OPCA2",
                 main = fit$scheme, pch = 16, cex = 0.45,
                 col = grDevices::adjustcolor(colors[match(scores$species[rows], species)], 0.4))
  graphics::points(fit$species_centroids$PC1_mean, fit$species_centroids$PC2_mean,
                   pch = 21, bg = colors, cex = 1.4)
  graphics::legend("topright", species, pch = 21, pt.bg = colors, bty = "n", cex = 0.65)
}

#' Run the manuscript's patch-correction and neighbour-rank sensitivity
#'
#' Fits each variant independently using patches with complete profiles at
#' the largest requested rank count. Shorter fits use the first ranks of
#' those same profiles. Outputs include loadings, component shares, loading
#' shape and local-regional contrasts, cosine similarities, and species
#' means, ranks and Spearman correlations. Optional landscape metrics add
#' correlations with and without Coenonympha tullia, and with OPCA1.
#'
#' @param raw_dirs Named character vector of input directories. Names are
#'   any of `zero`, `10m` and `20m`. Each directory is searched for matching
#'   `<species>_<mapping>_<quality>_distances_corrected_superpolygons*.rds`
#'   files, with no suffix for `zero`, and `_10m` or `_20m` before `.rds`
#'   for buffered corrections.
#' @param output_dir Directory for variant and rank-specific tables and plots.
#' @param metrics Optional named list of landscape metric data frames or CSV
#'   paths, with names matching `raw_dirs`. See [landscape_correlations()].
#' @param k_values Neighbour counts, each at least three. The manuscript
#'   uses five ranks, then checks four and three.
#' @param schemes Habitat definitions to fit.
#' @param seed Species-balancing seed.
#' @param save_patch_scores Write the patch-level scores and loadings from
#'   the largest requested rank count as `patch_opca_results.rds` per variant.
#'   These compact results are accepted by [render_spatial_report()].
#' @param plots Write a diagnostic PDF for each variant and neighbour count.
#' @return Invisibly, a list of combined `species_ranks` and a run `manifest`.
#' @export
run_opca_sensitivity <- function(
    raw_dirs, output_dir, metrics = NULL, k_values = c(5L, 4L, 3L),
    schemes = default_opca_schemes(), seed = 37L, save_patch_scores = TRUE, plots = TRUE) {
  variants <- names(raw_dirs)
  if (!is.character(raw_dirs) || !length(raw_dirs) || is.null(variants) ||
      anyDuplicated(variants) || !all(variants %in% c("zero", "10m", "20m"))) {
    stop("raw_dirs must be a character vector named with zero, 10m, or 20m.", call. = FALSE)
  }
  if (!all(dir.exists(raw_dirs))) stop("Some raw_dirs do not exist.", call. = FALSE)
  if (!is.null(metrics) && (!is.list(metrics) || is.null(names(metrics)) ||
      anyDuplicated(names(metrics)) || !all(names(metrics) %in% variants))) {
    stop("Name each metrics entry with its patch correction.", call. = FALSE)
  }
  if (!length(schemes) || anyDuplicated(schemes) ||
      !all(schemes %in% default_opca_schemes())) {
    stop("schemes must contain distinct manuscript habitat definitions.", call. = FALSE)
  }
  k_values <- unique(vapply(k_values, .assert_positive_integer, integer(1L), name = "k_values"))
  if (!length(k_values) || any(k_values < 3L)) {
    stop("k_values must contain neighbour counts of at least three.", call. = FALSE)
  }
  k_largest <- max(k_values)
  ranks <- manifest <- list()

  for (variant in variants) {
    suffix <- if (variant == "zero") "" else paste0("_", variant)
    pattern <- paste0("_distances_corrected_superpolygons", suffix, "\\.rds$")
    files <- list.files(raw_dirs[[variant]], pattern = pattern, full.names = TRUE)
    stem <- sub(pattern, "", basename(files))
    sources <- lapply(schemes, function(scheme) {
      files[endsWith(stem, paste0("_", scheme))]
    })
    names(sources) <- schemes
    if (any(lengths(sources) == 0L)) {
      stop(variant, " is missing distance files for ",
           paste(schemes[lengths(sources) == 0L], collapse = ", "), ".", call. = FALSE)
    }

    variant_dir <- file.path(output_dir, variant)
    summaries <- stats::setNames(vector("list", length(k_values)), k_values)
    patch_results <- list()
    for (scheme in schemes) {
      # Keep raw distance records for one habitat definition in memory at a time.
      inputs <- sources[[scheme]]
      reordered <- lapply(inputs, function(file) {
        wide <- reorder_distance_data(
          readRDS(file), min_neighbors = k_largest, max_neighbors = k_largest
        )$distances
        if (nrow(wide)) {
          columns <- paste0("distance_", seq_len(k_largest))
          wide <- wide[stats::complete.cases(wide[columns]), , drop = FALSE]
        }
        wide
      })
      names(reordered) <- tools::file_path_sans_ext(basename(inputs))

      for (k in k_values) {
        key <- as.character(k)
        directory <- file.path(variant_dir, paste0("k", k))
        dir.create(directory, recursive = TRUE, showWarnings = FALSE)
        keep_scores <- isTRUE(save_patch_scores) && k == k_largest
        pooled <- pool_distance_profiles(reordered, schemes = scheme, k_max = k)
        fit <- run_opca_analysis(
          scheme, pooled$Y_by_scheme, pooled$species_id_by_scheme,
          data_rds = if (keep_scores) reordered,
          k_max = k, seed = seed, profiles_are_logged = FALSE,
          orient_pc1 = TRUE
        )
        rm(pooled)
        if (isTRUE(plots)) {
          grDevices::pdf(file.path(directory, paste0(scheme, "_opca.pdf")), width = 12, height = 4)
          tryCatch(.plot_opca_fit(fit), finally = grDevices::dev.off())
        }
        if (keep_scores) {
          patch_results[[scheme]] <- fit[c("loadings", "opca_patch_df")]
        }
        summaries[[key]][[scheme]] <- fit[c(
          "loadings", "component_share", "cumulative_component_share",
          "component_share_type", "species_centroids", "n_profiles", "n_training"
        )]
        rm(fit)
      }
    }

    for (k in k_values) {
      results <- summaries[[as.character(k)]]
      directory <- file.path(variant_dir, paste0("k", k))
      tables <- .opca_summary_tables(results, variant, k, seed)
      if (!is.null(metrics[[variant]])) {
        landscape <- landscape_correlations(metrics[[variant]], results = results)
        landscape <- landscape$metrics[landscape$metrics$scheme %in% schemes, ]
        tables <- c(tables, .opca_landscape_tables(landscape, results, directory, plots))
      }
      .write_opca_tables(tables, directory)
      name <- paste(variant, k, sep = "_")
      ranks[[name]] <- tables$species_ranks
      manifest[[name]] <- tables$run_manifest
      if (isTRUE(plots)) {
        grDevices::pdf(file.path(directory, "species_rank_correlations.pdf"), width = 7, height = 7)
        tryCatch({
          graphics::par(mar = c(8, 8, 2.5, 1))
          .plot_correlation(species_rank_correlations(results), "Spearman rank correlations")
        }, finally = grDevices::dev.off())
      }
    }
    if (isTRUE(save_patch_scores)) {
      attr(patch_results, "settings") <- list(
        merge_variant = variant, k_max = k_largest, seed = seed
      )
      saveRDS(patch_results, file.path(variant_dir, "patch_opca_results.rds"))
    }
  }

  combined <- list(species_ranks = do.call(rbind, ranks), manifest = do.call(rbind, manifest))
  .write_opca_tables(combined, output_dir)
  if (isTRUE(plots)) .plot_opca_ranks(combined$species_ranks, output_dir)
  invisible(combined)
}

.opca_summary_tables <- function(results, variant, k, seed) {
  schemes <- names(results)
  shapes <- compare_loading_shapes(results)
  local <- lapply(schemes, function(scheme) {
    contrast <- local_regional_test(results[[scheme]]$loadings[, 1L])
    data.frame(scheme = scheme, local = contrast[[1L]], regional = contrast[[2L]],
               difference = contrast[[3L]])
  })
  loadings <- lapply(schemes, function(scheme) {
    values <- results[[scheme]]$loadings
    colnames(values) <- paste0("OPCA", seq_len(ncol(values)))
    data.frame(scheme = scheme, rank = seq_len(nrow(values)), values)
  })
  ranks <- rank_species_across_scenarios(results, digits = Inf, decreasing = FALSE)
  ranks$variant <- variant
  ranks$k <- k
  run <- data.frame(
    variant = variant, k = k, scheme = schemes, seed = seed,
    n_profiles = vapply(results, function(x) as.numeric(x$n_profiles), numeric(1L)),
    n_training = vapply(results, function(x) as.numeric(x$n_training), numeric(1L))
  )
  tables <- list(
    run_manifest = run, component_shares = component_share_table(results),
    loadings = do.call(rbind, loadings), loading_shapes = shapes$comparison,
    best_loading_shapes = shapes$best, local_regional = do.call(rbind, local),
    species_means = species_centroid_table(results), species_ranks = ranks,
    species_rank_correlations = data.frame(
      scheme = schemes, species_rank_correlations(results), check.names = FALSE
    )
  )
  centroids <- lapply(schemes, function(scheme) {
    data.frame(scheme = scheme, results[[scheme]]$species_centroids)
  })
  tables$species_centroids <- do.call(rbind, centroids)
  all_qualities <- c("High", "Medium", "Low")
  pairs <- all_qualities[paste0("broad_", all_qualities) %in% schemes &
                         paste0("narrow_", all_qualities) %in% schemes]
  if (length(pairs)) tables$mapping_invariance <- compare_mapping_invariance(results, qualities = pairs)
  for (mapping in c("broad", "narrow")) {
    qualities <- all_qualities[paste0(mapping, "_", all_qualities) %in% schemes]
    if (length(qualities) >= 2L) {
      tables[[paste0(mapping, "_quality_invariance")]] <- compare_quality_invariance(
        results, mapping, qualities = qualities
      )
    }
  }
  tables
}

.opca_landscape_tables <- function(metrics, results, directory, plots) {
  all <- landscape_correlations(metrics, results = results)
  excluded <- "Coenonympha tullia"
  other <- if (any(all$metrics$species != excluded)) {
    landscape_correlations(metrics, exclude_species = excluded)
  }
  if (isTRUE(plots)) {
    grDevices::pdf(file.path(directory, "landscape_correlations.pdf"), width = 7, height = 7)
    tryCatch({
      graphics::par(mar = c(7, 7, 2.5, 1))
      for (scheme in names(all$correlations)) {
        .plot_correlation(all$correlations[[scheme]], scheme)
      }
      for (scheme in names(other$correlations)) {
        .plot_correlation(other$correlations[[scheme]], paste(scheme, "excluding C. tullia"))
      }
    }, finally = grDevices::dev.off())
  }
  tables <- list(
    landscape_metrics = all$metrics, opca_metric_correlations = all$opca_correlations,
    landscape_correlations = .opca_correlation_table(all$correlations)
  )
  if (!is.null(other)) {
    tables$landscape_correlations_excluding_tullia <- .opca_correlation_table(other$correlations)
  }
  tables
}

.plot_opca_ranks <- function(ranks, output_dir) {
  schemes <- intersect(default_opca_schemes(), names(ranks))
  species <- rev(sort(unique(ranks$species)))
  grDevices::pdf(file.path(output_dir, "species_isolation_ranks.pdf"), width = 11, height = 6)
  on.exit(grDevices::dev.off())
  graphics::par(mar = c(9, 10, 3, 1))
  for (variant in unique(ranks$variant)) {
    rows <- ranks[ranks$variant == variant, ]
    panels <- lapply(unique(rows$k), function(k) {
      at_k <- rows[rows$k == k, ]
      mat <- t(as.matrix(at_k[match(species, at_k$species), schemes, drop = FALSE]))
      rownames(mat) <- paste0(schemes, " / ", k)
      mat
    })
    rank_matrix <- do.call(rbind, panels)
    x <- seq_len(nrow(rank_matrix))
    y <- seq_along(species)
    graphics::image(x, y, rank_matrix, zlim = c(0.5, length(species) + 0.5),
                    col = grDevices::hcl.colors(length(species), "YlGnBu", rev = TRUE),
                    axes = FALSE, xlab = "", ylab = "", main = paste("Isolation rank", variant))
    graphics::axis(1, x, rownames(rank_matrix), las = 2, cex.axis = 0.7)
    graphics::axis(2, y, species, las = 2, cex.axis = 0.8)
    graphics::text(expand.grid(x, y), labels = rank_matrix)
    graphics::box()
  }
}
