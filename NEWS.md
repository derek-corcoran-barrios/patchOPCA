# patchOPCA 0.2.0

- Renamed the package and its active interface to match the manuscript’s
  ordinal principal component analysis (OPCA) terminology.
- Added a reproducible synthetic patch dataset, a worked vignette, and
  automated pkgdown documentation.
- The spatial report supports both current OPCA scores and archived FPCA
  score files. Legacy function names are available after loading patchOPCA.

# patchFPCA 0.1.2

- Added exact polygon-edge distances and connected patch corrections.
- Added manuscript sensitivity runs across patch corrections and neighbour
  counts, with loading-shape AIC, landscape metrics and rank diagnostics.
- Updated the spatial report with coordinate-trend comparisons, both area
  transformations, per-fit convergence logs, and optional residual simulations.
- Added an executable README with a worked example and manuscript workflow.

# patchFPCA 0.1.1

- Added a bookdown spatial-robustness report that replaces linear coordinate
  terms with selected dbMEM variables, compares non-spatial and SPDE species
  mixed models, evaluates patch spatial support and mesh resolution, and checks
  grouped DHARMa residual spatial autocorrelation.
- Added `render_spatial_report()` so the bundled report can be rendered from an
  installed package without relying on source-repository `inst/` paths.

# patchFPCA 0.1.0

- Converted the five supplied manuscript scripts into path-safe package
  functions.
- Preserved the manuscript's uncentred and unscaled default FPCA.
- Added explicit uncentred-inertia terminology and a centred sensitivity
  comparison.
- Added tests, manual pages, workflow scripts, and archived source scripts.
