.patch_windows <- function(bounds, radius, crs) {
  sf::st_sfc(lapply(seq_len(nrow(bounds)), function(i) {
    b <- bounds[i, ] + c(-radius, -radius, radius, radius)
    sf::st_polygon(list(rbind(
      b[c(1L, 2L)], b[c(3L, 2L)], b[c(3L, 4L)], b[c(1L, 4L)], b[c(1L, 2L)]
    )))
  }), crs = crs)
}

.patch_candidates <- function(geometry, bounds, focal, radius, upper_only = FALSE) {
  windows <- .patch_windows(bounds[focal, , drop = FALSE], radius, sf::st_crs(geometry))
  hits <- sf::st_intersects(windows, geometry)
  neighbors <- unlist(hits, use.names = FALSE)
  from <- rep(focal, lengths(hits))
  keep <- if (upper_only) neighbors > from else neighbors != from
  from <- from[keep]
  neighbors <- neighbors[keep]
  distance <- if (length(from)) {
    as.numeric(sf::st_distance(geometry[from], geometry[neighbors], by_element = TRUE))
  } else {
    numeric()
  }
  data.frame(final_id_1 = from, final_id_2 = neighbors, distance_m = distance)
}

.patch_bounds <- function(geometry) {
  t(vapply(geometry, function(x) as.numeric(sf::st_bbox(x)), numeric(4L)))
}

#' Build corrected patches and exact edge-distance profiles
#'
#' Groups polygons that touch or are connected by a chain of gaps no greater
#' than `merge_distance_m`. Each final patch is the union of its member
#' polygons, so the area excludes intervening gaps. Neighbours are selected
#' by planar polygon distance in a projected metre CRS. The search expands
#' each focal bounding box until all polygons capable of improving the
#' retained neighbours have been considered.
#'
#' @param polygons A non-empty `sf` layer of habitat polygons for one
#'   species and habitat definition, with a known CRS.
#' @param merge_distance_m Maximum edge-to-edge merging gap in metres.
#'   With zero, touching or overlapping polygons are grouped.
#' @param k_max Maximum neighbours per final patch. Maps with fewer than
#'   `k_max + 1` final patches return the available neighbours.
#' @param crs Projected metre-based CRS to use for distance and area.
#'   The default, EPSG 25832, matches the Danish study.
#' @return A list with `patches` (final polygons), `lookup` (source row
#'   number to final ID), `areas` (square metres), and `distances` (long
#'   records compatible with [reorder_distance_data()]).
#' @export
build_patch_distances <- function(polygons, merge_distance_m = 0, k_max = 5L,
                                  crs = 25832) {
  requirements <- c("sf", "igraph")
  missing <- requirements[!vapply(requirements, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) {
    stop("Install the geometry packages: ", paste(missing, collapse = ", "), call. = FALSE)
  }
  if (!inherits(polygons, "sf") || !nrow(polygons) || is.na(sf::st_crs(polygons))) {
    stop("polygons must be a non-empty sf layer with a CRS.", call. = FALSE)
  }
  if (!is.numeric(merge_distance_m) || length(merge_distance_m) != 1L ||
      !is.finite(merge_distance_m) || merge_distance_m < 0) {
    stop("merge_distance_m must be a non-negative finite distance.", call. = FALSE)
  }
  k_max <- .assert_positive_integer(k_max, "k_max")
  target <- sf::st_crs(crs)
  if (is.na(target) || !identical(target$IsGeographic, FALSE) ||
      !target$units_gdal %in% c("metre", "meter", "m")) {
    stop("crs must be a projected CRS with metre units.", call. = FALSE)
  }

  geometry <- sf::st_geometry(sf::st_transform(polygons, target))
  geometry <- sf::st_make_valid(sf::st_zm(geometry))
  if (any(sf::st_is_empty(geometry)) ||
      !all(sf::st_geometry_type(geometry) %in% c("POLYGON", "MULTIPOLYGON")) ||
      any(as.numeric(sf::st_area(geometry)) <= 0)) {
    stop("Every feature must have a non-empty polygon with positive area.", call. = FALSE)
  }

  n <- length(geometry)
  if (merge_distance_m == 0) {
    hits <- sf::st_intersects(geometry, retain_unique = TRUE)
    edges <- rbind(rep(seq_len(n), lengths(hits)), unlist(hits, use.names = FALSE))
  } else {
    candidates <- .patch_candidates(geometry, .patch_bounds(geometry), seq_len(n),
                                     merge_distance_m, upper_only = TRUE)
    edges <- t(as.matrix(candidates[candidates$distance_m <= merge_distance_m, 1:2]))
  }
  graph <- igraph::make_empty_graph(n, directed = FALSE)
  if (length(edges)) graph <- igraph::add_edges(graph, as.vector(edges))
  membership <- igraph::components(graph)$membership
  groups <- split(seq_len(n), membership)
  final_geometry <- sf::st_sfc(lapply(groups, function(rows) {
    if (length(rows) == 1L) geometry[[rows]] else sf::st_union(geometry[rows])[[1L]]
  }), crs = target)
  lookup <- data.frame(polygon_id = seq_len(n), final_id = membership)
  areas <- data.frame(
    final_id = seq_along(groups), area_sq_m = as.numeric(sf::st_area(final_geometry)),
    n_polygons = lengths(groups), row.names = NULL
  )
  patches <- sf::st_sf(areas, geometry = final_geometry)
  n_final <- nrow(patches)
  nearest <- data.frame(final_id_1 = integer(), final_id_2 = integer(), distance_m = numeric())
  if (n_final > 1L) {
    k <- min(k_max, n_final - 1L)
    bounds <- .patch_bounds(final_geometry)
    extent <- as.numeric(sf::st_bbox(final_geometry))
    full_radius <- sum(extent[3:4] - extent[1:2])
    radius <- full_radius / sqrt(n_final)
    remaining <- seq_len(n_final)
    profiles <- vector("list", n_final)
    while (length(remaining)) {
      pairs <- .patch_candidates(final_geometry, bounds, remaining, radius)
      pairs <- pairs[pairs$distance_m <= radius, , drop = FALSE]
      pairs <- pairs[order(pairs$final_id_1, pairs$distance_m, pairs$final_id_2), ]
      counts <- tabulate(pairs$final_id_1, nbins = n_final)
      ready <- remaining[counts[remaining] >= k]
      grouped <- split(pairs, pairs$final_id_1)
      profiles[ready] <- lapply(grouped[as.character(ready)], utils::head, n = k)
      remaining <- setdiff(remaining, ready)
      if (length(remaining) && radius >= full_radius) {
        stop("Could not resolve all neighbours across the polygon extent.", call. = FALSE)
      }
      radius <- min(full_radius, 2 * radius)
    }
    nearest <- do.call(rbind, profiles)
    rownames(nearest) <- NULL
  }
  list(patches = patches, lookup = lookup, areas = areas, distances = nearest)
}
