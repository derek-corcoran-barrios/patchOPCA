# Reproducible manuscript analysis

The repository README walks through the package with runnable simulated data.
For the revised manuscript, run `patchOPCA::run_opca_sensitivity()` on the
0 m, 10 m and 20 m distance exports using five, four and three neighbours.
Pass the classical landscape summary CSV for each correction to generate
rank and metric correlations alongside the OPCA tables and figures.

The earlier scripts `01_reorder_data.R`, `02_run_opca.R` and
`03_hypothesis_tests.R` remain available for a single correction. They use
the environment variables `PATCHOPCA_RAW_DIR`, `PATCHOPCA_REORDERED_DIR`
and `PATCHOPCA_RESULTS_DIR`. Keep the corrections in separate reordered
directories when using those scripts.

## Spatial report

The revised manuscript uses unbuffered patches for the main analyses and
10 m patch merging for the sensitivity analysis. Fit the report separately
for each correction and area specification. The 10 m report runs 500 grouped
DHARMa simulations by default, while the 0 m report disables them.

```r
for (correction in c("zero", "10m")) {
  for (area in c("log1p_ha", "log_m2")) {
    patchOPCA::render_spatial_report(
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

Each run uses its own correction and area-specific report directory and
output tables. Use `output_format = "pdf"` if LaTeX is available. The score
RDS produced by the sensitivity workflow and full results from
`save_opca_results()` both work. Each score file must use the same patch
correction as the polygon lookup and area files.

The report exports coordinate-trend and dbMEM variance partitions,
fixed effects and AIC for the nonspatial, trend and SPDE fits, polygon support
and mesh comparisons, model sanity logs and grouped Moran tests for the runs
with simulations enabled.

## Checks against the supplied supplement

The archived 10 m and 20 m distance exports produce 3,345,189 and 2,899,522
five-rank patch scores, respectively. All six habitat definitions and all
three neighbour counts were fitted for both corrections. The cosine
similarities and angles match Supplementary Tables 3b and 3c to the printed
precision.

In Supplementary Tables 2b and 2c, exchanging the Medium and Low labels
within each mapping makes the printed loading-shape statistics agree with the
distance exports at every neighbour count. The package uses the input file
labels, which agree with Tables 3b and 3c. The five-rank 10 m narrow-Medium
loading column in Supplementary Table 1.b.1 also differs from the rerun.
The other 10 m and 20 m loadings agree within 0.00001 after aligning OPCA2
signs.
