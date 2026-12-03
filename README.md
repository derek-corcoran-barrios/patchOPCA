
- [1 patchOPCA](#1-patchopca)
- [2 Motivation for the package](#2-motivation-for-the-package)
- [3 Required data files](#3-required-data-files)
  - [3.1 Nearest-neighbour distances](#31-nearest-neighbour-distances)
  - [3.2 Habitat polygons and patch
    areas](#32-habitat-polygons-and-patch-areas)
  - [3.3 Classical landscape metrics](#33-classical-landscape-metrics)
- [4 Using patchOPCA manually](#4-using-patchopca-manually)
  - [4.1 Step 1. Order the distances for each
    patch](#41-step-1-order-the-distances-for-each-patch)
  - [4.2 Step 2. Fit OPCA and project the
    patches](#42-step-2-fit-opca-and-project-the-patches)
  - [4.3 Step 3. Compare loadings and species
    rankings](#43-step-3-compare-loadings-and-species-rankings)
- [5 Running the manuscript
  workflow](#5-running-the-manuscript-workflow)
  - [5.1 Patch correction and neighbour
    count](#51-patch-correction-and-neighbour-count)
  - [5.2 Spatial models of patch-level
    OPCA1](#52-spatial-models-of-patch-level-opca1)
- [6 Where to find each result](#6-where-to-find-each-result)

<!-- README.md is generated from README.Rmd. Please edit README.Rmd. -->

# 1 patchOPCA

The goal of **patchOPCA** is to compare structural connectivity across
species-specific habitat maps using ordered distances between habitat
patches. The package fits an ordinal principal component analysis (OPCA)
for each habitat definition and projects all patches with complete
distance profiles.

Install from the package directory.

``` r
install.packages(".", repos = NULL, type = "source")
```

You can also install the GitHub version.

``` r
# install.packages("remotes")
remotes::install_github("derek-corcoran-barrios/patchFPCA")
```

``` r
library(patchOPCA)
```

# 2 Motivation for the package

A patch can have one close neighbour and several distant neighbours, or
several neighbours at roughly the same distance. A single
nearest-neighbour summary can obscure this difference. An ordered
profile preserves the distance at each rank and gives us a way to ask
which ranks contribute most to differences among patches.

In the Danish butterfly study, each species has a broad and a narrow
habitat map at three nested quality thresholds. We fit one OPCA per
habitat definition and give each species equal representation in the
training data. The scored patches then let us compare two questions. How
similar are the OPCA loadings across habitat definitions, and how much
do the species rankings shift when we change the map?

# 3 Required data files

## 3.1 Nearest-neighbour distances

Use one long-format data frame or RDS file per species, habitat
definition and patch correction. Each row gives a focal patch ID
(`final_id_1`), a neighbouring patch ID (`final_id_2`), and the
edge-to-edge distance in metres (`distance_m`).

Name the manuscript files with the species, mapping, quality and
correction. For example, the 10 m high-quality broad map for *Aglais
urticae* uses
`aglais_urticae_broad_High_distances_corrected_superpolygons_10m.rds`.
The corresponding 0 m file ends in
`_distances_corrected_superpolygons.rds` and the 20 m file ends in
`_distances_corrected_superpolygons_20m.rds`. `Medium` includes high and
medium habitat, and `Low` includes all three quality classes.

## 3.2 Habitat polygons and patch areas

If you start from a habitat polygon layer, `build_patch_distances()` can
group patches and compute exact nearest edge distances in a projected
metre CRS. Run it on each species and habitat definition. The 0 m
correction groups touching or overlapping polygons, and the 10 m and 20
m corrections also group polygons connected by gaps up to the stated
distance. Final patch area is measured on the union of the member
polygons.

``` r
# install.packages(c("sf", "igraph"))
stem <- "aglais_urticae_broad_High"
patch_dir <- "DerivedPatches"
dir.create(patch_dir, showWarnings = FALSE)
polygons <- sf::st_read(file.path("NewHabitatMaps", paste0(stem, ".shp")), quiet = TRUE)
patches <- build_patch_distances(polygons, merge_distance_m = 10, k_max = 5)
sf::st_write(polygons, file.path(patch_dir, paste0(stem, ".shp")), quiet = TRUE)
saveRDS(patches$distances,
        file.path(patch_dir, paste0(stem, "_distances_corrected_superpolygons_10m.rds")))
write.csv(patches$lookup, file.path(patch_dir, paste0("PolygonToFinal_10m_", stem, ".csv")),
          row.names = FALSE)
write.csv(patches$areas,
          file.path(patch_dir, paste0("PatchAreas_CorrectedSuperpolygons_10m_", stem, ".csv")),
          row.names = FALSE)
```

The spatial report uses the original species–habitat shapefile, a lookup
from its row numbers to final patch IDs, and a table of final patch
areas. All three must use the same correction as the score file. For the
10 m example above, the required tables are
`PolygonToFinal_10m_aglais_urticae_broad_High.csv` and
`PatchAreas_CorrectedSuperpolygons_10m_aglais_urticae_broad_High.csv`.
Use the corresponding `_20m_` prefixes for 20 m and omit the threshold
token for 0 m. The lookup uses `polygon_id` and `final_id`, and the area
table uses `final_id` and `area_sq_m`.

The expert suitability scores and habitat mapping are inputs to this
workflow. Start with the study’s habitat polygons or its distance
exports to reproduce the study. The polygon search is useful for new
maps. Historical exports can differ if they selected candidate
neighbours by centroid proximity before measuring polygon distances.

## 3.3 Classical landscape metrics

The manuscript’s
`AllSpecies_PatchDistanceStats_CorrectedSuperpolygons*.csv` tables
contain one row per species and habitat definition. The fields are
`Species`, `Definition`, `Threshold`, `n_patches`, `MedianArea`,
`MeanArea`, `MedianNN` and `MeanNN`. Use the table that matches the
distance correction. From long distances and a complete patch area
table, `summarize_patch_metrics()` calculates the same measures. It
pools the first five available distances per focal patch for the
landscape mean and median, and counts all patches in the area table.

# 4 Using patchOPCA manually

## 4.1 Step 1. Order the distances for each patch

The package includes `opca_demo`, a synthetic dataset with three
fictional species, six habitat definitions, and three patch corrections.
The distances come from fictional polygon layouts and the matching area
and distance summaries are bundled with them. Here we start with the
unbuffered correction.

``` r
raw <- opca_demo$distances$zero
one_file <- raw[[1]]
ordered <- reorder_distance_data(one_file, min_neighbors = 5)
knitr::kable(head(ordered$distances, 4), caption = "Ordered distances for four example patches.")
```

| final_id_1 | distance_1 | distance_2 | distance_3 | distance_4 | distance_5 |
|-----------:|-----------:|-----------:|-----------:|-----------:|-----------:|
|          1 |   499.0713 |   510.2569 |   638.0176 |   778.5801 |   781.4964 |
|         10 |    14.0000 |   413.6759 |   510.2569 |   516.0204 |   599.3317 |
|         11 |    14.0000 |   159.9516 |   233.8893 |   238.3007 |   303.6976 |
|          2 |     6.0000 |   217.8773 |   237.8937 |   281.6584 |   458.7485 |

<span id="tab:example-data"></span>Table 4.1: Ordered distances for four
example patches.

Use `reorder_distance_files()` for RDS files on disk. The function
writes both ordered distances and the matching neighbour IDs.
`read_reordered_data()` reads these two sets of files.

## 4.2 Step 2. Fit OPCA and project the patches

``` r
reordered <- lapply(raw, function(x) reorder_distance_data(x)$distances)
fits <- run_all_opca(reordered, k_max = 5, seed = 37, orient_pc1 = TRUE)

knitr::kable(
  subset(component_share_table(fits), component == 1, c(scenario, share)),
  digits = 3,
  caption = "Share of uncentred inertia on OPCA1 in the example."
)
```

|     | scenario      | share |
|-----|:--------------|------:|
| 1   | broad_High    | 0.990 |
| 6   | broad_Medium  | 0.992 |
| 11  | broad_Low     | 0.993 |
| 16  | narrow_High   | 0.987 |
| 21  | narrow_Medium | 0.989 |
| 26  | narrow_Low    | 0.990 |

<span id="tab:opca-fit"></span>Table 4.2: Share of uncentred inertia on
OPCA1 in the example.

By default, the fit applies `log1p()` and samples each species down to
the smallest eligible species count in the scenario. PCA is fitted
without centering or scaling, so the component shares describe squared
magnitude about the origin (uncentred inertia). Set `orient_pc1 = TRUE`
to orient the axis toward shorter distances when the loadings have the
same sign. Use `compare_centering()` to compare with conventional
column-centred PCA on the same distances.

``` r
plot(fits$broad_High, which = "loadings", components = 1:2)
```

<div class="figure" style="text-align: center">

<img src="man/figures/README-plot-loadings-1.png" alt="Loadings across the five neighbour ranks for the broad, high-quality scenario." width="100%" />

<p class="caption">

<span id="fig:plot-loadings"></span>Figure 4.1: Loadings across the five
neighbour ranks for the broad, high-quality scenario.

</p>

</div>

## 4.3 Step 3. Compare loadings and species rankings

Compare constant, linear and exponential loading curves using AIC on the
loading scale. Cosine similarity compares loading shape after aligning
the component signs.

``` r
shapes <- compare_loading_shapes(fits)
knitr::kable(shapes$best[c("scheme", "model", "slope", "AIC")], digits = 3,
             caption = "Best loading model by habitat definition.")
```

| scheme        | model  |  slope |     AIC |
|:--------------|:-------|-------:|--------:|
| broad_High    | Linear | -0.056 |  -9.190 |
| broad_Medium  | Linear | -0.054 |  -9.812 |
| broad_Low     | Linear | -0.053 | -11.032 |
| narrow_High   | Linear | -0.050 | -11.637 |
| narrow_Medium | Linear | -0.044 | -12.750 |
| narrow_Low    | Linear | -0.042 | -13.694 |

<span id="tab:diagnostic-tables"></span>Table 4.3: Best loading model by
habitat definition.

``` r

knitr::kable(compare_mapping_invariance(fits), digits = 4,
             caption = "OPCA1 loading similarity between broad and narrow maps.")
```

| quality | cosine_similarity | angle_degrees |
|:--------|------------------:|--------------:|
| High    |            0.9995 |        1.8582 |
| Medium  |            0.9990 |        2.5580 |
| Low     |            0.9992 |        2.3168 |

<span id="tab:diagnostic-tables"></span>Table 4.3: OPCA1 loading
similarity between broad and narrow maps.

``` r

ranks <- rank_species_across_scenarios(fits, decreasing = FALSE, digits = Inf)
knitr::kable(ranks, caption = "Example species isolation ranks, with rank 1 most isolated.")
```

| species       | broad_High | broad_Medium | broad_Low | narrow_High | narrow_Medium | narrow_Low |
|:--------------|-----------:|-------------:|----------:|------------:|--------------:|-----------:|
| Species alpha |          2 |            3 |         3 |           3 |             3 |          3 |
| Species beta  |          3 |            2 |         2 |           2 |             2 |          2 |
| Species gamma |          1 |            1 |         1 |           1 |             1 |          1 |

<span id="tab:diagnostic-tables"></span>Table 4.3: Example species
isolation ranks, with rank 1 most isolated.

For species-level comparisons, the manuscript uses the mean OPCA1 of all
projected patches. `species_rank_correlations()` compares these
positions with Spearman correlation. For the classical metrics
comparison, the archived analysis correlates **median** species OPCA1
with the metrics. Pass `statistic = "mean"` to
`landscape_correlations()` to use species means there too.

# 5 Running the manuscript workflow

## 5.1 Patch correction and neighbour count

We can run the full OPCA workflow in one call. Give it the original RDS
directories and, when available, the classical landscape metric CSV for
each correction.

``` r
dirs <- c(zero = "Distances/0m", `10m` = "Distances/10m", `20m` = "Distances/20m")
metrics <- list(
  zero = "Metrics/AllSpecies_PatchDistanceStats_CorrectedSuperpolygons.csv",
  `10m` = "Metrics/AllSpecies_PatchDistanceStats_CorrectedSuperpolygons_10m.csv",
  `20m` = "Metrics/AllSpecies_PatchDistanceStats_CorrectedSuperpolygons_20m.csv"
)

sensitivity <- run_opca_sensitivity(
  raw_dirs = dirs, metrics = metrics, output_dir = "Results/OPCA", k_values = c(5, 4, 3)
)
sensitivity$manifest
```

Each correction and rank count gets its own output directory. Within a
correction, the three- and four-rank fits use the first ranks of the
complete five-rank profiles, so the eligible patches stay the same. Use
the PDFs for loading curves, component shares, OPCA1–OPCA2 projections
with species means, and rank and landscape correlation heatmaps. The
CSVs provide the underlying values, including local-versus-regional
loading weights and metric correlations with and without *Coenonympha
tullia*. The workflow saves scores and loadings for the largest
requested rank count in each correction’s `patch_opca_results.rds`. Use
five ranks when preparing the inputs to the spatial report.

## 5.2 Spatial models of patch-level OPCA1

The revised spatial analysis uses the 0 m correction as the primary
dataset and the 10 m correction as a sensitivity check. For each one,
the main predictor is standardized `log1p(area in hectares)` and the
area sensitivity uses standardized `log(area in square metres)`.

``` r
install.packages(c("sf", "dplyr", "readr", "vegan", "adespatial",
                   "sdmTMB", "DHARMa", "ggplot2", "bookdown"))

for (correction in c("zero", "10m")) {
  for (area in c("log1p_ha", "log_m2")) {
    render_spatial_report(
      project_root = "/path/to/ButterflyHabitats",
      opca_results_dir = file.path("Results/OPCA", correction),
      patch_dir = "Species_PatchDistances",
      merge_variant = correction,
      area_transform = area,
      output_format = "html"
    )
  }
}
```

The report writes the variance partitions for the coordinate trend and
selected dbMEMs, AIC and fixed effects for the Gaussian mixed models,
convergence logs, and grouped residual Moran tests when enabled. The
SPDE comparison uses 10, 20 and 40 km mesh cutoffs for points on patch
surfaces and a 20 km cutoff for the centroid check. The 10 m run
defaults to 500 residual simulations and the 0 m run defaults to zero,
matching the reported analyses. To render a PDF, use
`output_format = "pdf"` with LaTeX installed.

# 6 Where to find each result

| Manuscript or supplement                                             | Package output                                                                                  |
|:---------------------------------------------------------------------|:------------------------------------------------------------------------------------------------|
| Supplementary Figure 1 and OPCA1 correlations with classical metrics | `landscape_correlations()` and landscape CSVs and PDFs                                          |
| Supplementary Figure 2 and Tables 1–3                                | Component shares, loadings, AIC model comparisons and cosine similarities                       |
| Supplementary Figures 3–5                                            | OPCA projections, species centroids, rank correlations and rank heatmaps                        |
| Main Table 1 and Supplementary Table S4                              | `variance_partition_support_sensitivity.csv`, filtered to `coordinate_trend` for the main table |
| Supplementary Tables S5–S7                                           | `spde_effect_change.csv`, `spde_model_aic.csv` and `dharma_spatial_autocorrelation.csv`         |

The dated analysis scripts and bibliography are under `inst/analysis/`
in the source repository and `analysis/` in the installed package. The
original supplied R scripts are archived under `inst/original-scripts/`.
