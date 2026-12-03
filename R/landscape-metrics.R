#' Summarize patch area and nearest-neighbour distances
#'
#' Distance summaries pool the first `k_max` available distances per focal
#' patch. Area summaries use all patches in the area table, including patches
#' with too few neighbours to enter OPCA.
#'
#' @param distances Long-form records with `final_id_1`, `final_id_2`,
#'   and `distance_m`.
#' @param areas Data frame with one row per `final_id` and positive
#'   `area_sq_m`.
#' @param species Scientific name or underscore-separated species identifier.
#' @param scheme Habitat-definition scenario from [default_opca_schemes()].
#' @param k_max Number of available neighbour distances to retain per patch.
#' @return One row in the format of the manuscript's landscape metrics CSV.
#' @export
summarize_patch_metrics <- function(distances, areas, species, scheme, k_max = 5L) {
  .assert_columns(areas, c("final_id", "area_sq_m"), "areas")
  .assert_columns(distances, c("final_id_1", "final_id_2", "distance_m"), "distances")
  k_max <- .assert_positive_integer(k_max, "k_max")
  if (length(species) != 1L || is.na(species) || !nzchar(species)) {
    stop("Supply one species name.", call. = FALSE)
  }
  if (length(scheme) != 1L || !scheme %in% default_opca_schemes()) {
    stop("Supply one of the six habitat-definition scenarios.", call. = FALSE)
  }
  if (!nrow(areas) || anyNA(areas$final_id) || anyDuplicated(areas$final_id) ||
      !is.numeric(areas$area_sq_m) || any(!is.finite(areas$area_sq_m) | areas$area_sq_m <= 0)) {
    stop("areas must contain unique patch IDs and positive finite areas.", call. = FALSE)
  }
  if (!all(c(distances$final_id_1, distances$final_id_2) %in% areas$final_id)) {
    stop("Some distance-record IDs are absent from areas.", call. = FALSE)
  }
  if (!is.numeric(distances$distance_m) ||
      any(!is.na(distances$distance_m) &
          (!is.finite(distances$distance_m) | distances$distance_m < 0))) {
    stop("Distances must be non-negative and finite where available.", call. = FALSE)
  }
  wide <- reorder_distance_data(distances, min_neighbors = 1L, max_neighbors = k_max)
  nn <- unlist(wide$distances[-1L], use.names = FALSE)
  nn <- nn[!is.na(nn)]
  definition <- strsplit(scheme, "_", fixed = TRUE)[[1L]]
  data.frame(
    Species = clean_species_name(species),
    Definition = definition[1L], Threshold = definition[2L],
    n_patches = nrow(areas), Total = sum(areas$area_sq_m),
    MedianArea = stats::median(areas$area_sq_m), MeanArea = mean(areas$area_sq_m),
    MedianNN = if (length(nn)) stats::median(nn) else NA_real_,
    MeanNN = if (length(nn)) mean(nn) else NA_real_
  )
}

#' Correlate classical landscape metrics within habitat definitions
#'
#' @param metrics Data frame or CSV path with the manuscript fields `Species`,
#'   `Definition`, `Threshold`, `n_patches`, `MedianArea`, `MeanArea`,
#'   `MedianNN`, and `MeanNN`. `Total` is calculated when absent.
#'   Supply one patch correction at a time.
#' @param results Optional named scenario fits from [run_all_opca()].
#' @param statistic Species OPCA1 summary to join. Use `"median"` to match
#'   the original script's correlation with map metrics and `"mean"` for
#'   the score used in species isolation rankings.
#' @param exclude_species Optional species names to omit before correlation.
#' @return A list with the joined `metrics` and a list of Spearman
#'   `correlations` matrices by habitat definition. When `results` is
#'   supplied, `opca_correlations` contains OPCA1 against each metric.
#' @export
landscape_correlations <- function(
    metrics, results = NULL, statistic = c("median", "mean"),
    exclude_species = character()) {
  statistic <- match.arg(statistic)
  if (is.character(metrics) && length(metrics) == 1L) {
    metrics <- utils::read.csv(metrics)
  }
  if (!is.data.frame(metrics) || !nrow(metrics)) {
    stop("metrics must be a non-empty data frame or CSV.", call. = FALSE)
  }
  fields <- c("n_patches", "MedianArea", "MeanArea", "MedianNN", "MeanNN")
  .assert_columns(metrics, c("Species", "Definition", "Threshold", fields), "metrics")
  metrics <- as.data.frame(metrics)
  if (!all(vapply(metrics[fields], is.numeric, logical(1)))) {
    stop("Landscape metric columns must be numeric.", call. = FALSE)
  }
  if (is.null(metrics$Total)) metrics$Total <- metrics$n_patches * metrics$MeanArea
  if (!is.numeric(metrics$Total)) stop("Total must be numeric.", call. = FALSE)
  if ("MergeDistanceM" %in% names(metrics) && length(unique(metrics$MergeDistanceM)) > 1L) {
    stop("Supply landscape metrics for one patch correction at a time.", call. = FALSE)
  }

  metrics$species <- clean_species_name(metrics$Species)
  metrics$scheme <- paste(metrics$Definition, metrics$Threshold, sep = "_")
  if (anyNA(metrics$species) || !all(metrics$scheme %in% default_opca_schemes())) {
    stop("Every row needs a species and a valid habitat definition.", call. = FALSE)
  }
  if (anyDuplicated(metrics[c("species", "scheme")])) {
    stop("Expected one metrics row per species and habitat definition.", call. = FALSE)
  }
  metrics <- metrics[!metrics$species %in% clean_species_name(exclude_species), , drop = FALSE]
  if (!nrow(metrics)) stop("No species remain after exclusion.", call. = FALSE)

  if (!is.null(results)) {
    centroids <- species_centroid_table(results, statistic = statistic)
    metrics$OPCA1 <- NA_real_
    for (scheme in intersect(unique(metrics$scheme), names(results))) {
      rows <- which(metrics$scheme == scheme)
      metrics$OPCA1[rows] <- centroids[[scheme]][match(metrics$species[rows], centroids$species)]
    }
  }

  fields <- c("n_patches", "Total", fields[-1L])
  by_scheme <- split(metrics, metrics$scheme)
  correlations <- lapply(by_scheme, function(x) {
    # Constant metrics and scenarios with one species have undefined correlations.
    suppressWarnings(stats::cor(x[fields], method = "spearman", use = "pairwise.complete.obs"))
  })
  opca_correlations <- NULL
  if (!is.null(results)) {
    opca_correlations <- do.call(rbind, lapply(by_scheme, function(x) {
      rho <- suppressWarnings(stats::cor(
        x[fields], x$OPCA1, method = "spearman", use = "pairwise.complete.obs"
      ))
      data.frame(scheme = x$scheme[1L], metric = fields, rho = as.numeric(rho))
    }))
    rownames(opca_correlations) <- NULL
  }
  list(metrics = metrics, correlations = correlations, opca_correlations = opca_correlations)
}
