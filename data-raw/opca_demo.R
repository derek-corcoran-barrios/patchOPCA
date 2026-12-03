# Rebuild the bundled fictional landscapes from the package root.
pkgload::load_all()
set.seed(37)
dir.create("data", showWarnings = FALSE)

square <- function(x, y, side) {
  sf::st_polygon(list(cbind(
    x + c(0, side, side, 0, 0), y + c(0, 0, side, side, 0)
  )))
}

species <- c("species_alpha", "species_beta", "species_gamma")
thresholds <- c(High = 3L, Medium = 2L, Low = 1L)
merge_gaps <- c(zero = 0, `10m` = 10, `20m` = 20)
distances <- metrics <- stats::setNames(vector("list", length(merge_gaps)), names(merge_gaps))

for (j in seq_along(species)) {
  n_sites <- 21L
  sites <- expand.grid(column = seq_len(7L), row = seq_len(3L))
  spacing <- 130 + 35 * j
  x <- 530000 + sites$column * spacing + runif(n_sites, -45, 45)
  y <- 6200000 + sites$row * spacing * 1.6 + runif(n_sites, -45, 45)
  quality <- sample(rep(1:3, length.out = n_sites))
  gap <- sample(c(0, 6, 14, 30), n_sites, replace = TRUE)
  side <- sample(14:27, n_sites, replace = TRUE)

  for (scheme in default_opca_schemes()) {
    definition <- strsplit(scheme, "_", fixed = TRUE)[[1L]]
    eligible <- which(quality >= thresholds[[definition[2L]]])
    width <- side + if (definition[1L] == "broad") 8 else 0
    twin <- if (definition[1L] == "broad") eligible else eligible[eligible %% 3L != 0L]
    layer <- sf::st_sf(geometry = sf::st_sfc(c(
      Map(square, x[eligible], y[eligible], width[eligible]),
      Map(square, x[twin] + width[twin] + gap[twin], y[twin], width[twin])
    ), crs = 25832))

    for (variant in names(merge_gaps)) {
      patches <- build_patch_distances(layer, merge_distance_m = merge_gaps[[variant]])
      suffix <- if (variant == "zero") "" else paste0("_", variant)
      key <- paste0(species[j], "_", scheme, "_distances_corrected_superpolygons", suffix)
      distances[[variant]][[key]] <- patches$distances
      metrics[[variant]][[key]] <- summarize_patch_metrics(
        patches$distances, patches$areas, species[j], scheme
      )
    }
  }
}

opca_demo <- list(
  distances = distances,
  metrics = lapply(metrics, function(rows) {
    table <- do.call(rbind, rows)
    rownames(table) <- NULL
    table
  })
)
save(opca_demo, file = "data/opca_demo.rda", compress = "xz", version = 2)
