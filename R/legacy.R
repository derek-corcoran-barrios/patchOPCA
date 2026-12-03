#' Legacy wrapper for the supplied manuscript function name
#'
#' @param scheme_name,Y_log_list,species_id_by_scheme,data_rds,k_max,thin_frac,seed
#'   Arguments used by the original `run_FPCA_analysis()` function.
#' @param center,scale. PCA settings.
#' @return A `patch_opca` scenario result.
#' @keywords internal
#' @export
run_FPCA_0_analysis <- function(
    scheme_name,
    Y_log_list,
    species_id_by_scheme,
    data_rds = NULL,
    k_max = 5L,
    thin_frac = 0.05,
    seed = 37L,
    center = FALSE,
    scale. = FALSE) {
  run_fpca_analysis(
    scheme_name = scheme_name,
    profiles_by_scheme = Y_log_list,
    species_id_by_scheme = species_id_by_scheme,
    data_rds = data_rds,
    k_max = k_max,
    thin_frac = thin_frac,
    seed = seed,
    center = center,
    scale. = scale.,
    profiles_are_logged = TRUE,
    log_transform = TRUE
  )
}

#' Legacy patchFPCA function names
#'
#' Existing scripts can call these aliases after loading patchOPCA.
#' New scripts use [fit_patch_opca()], [project_patch_opca()],
#' [run_opca_analysis()], [run_all_opca()] and [save_opca_results()].
#' The spatial report can read score files created by the original package.
#'
#' @param results,output_dir Passed to [save_opca_results()].
#' @param ... Arguments to the corresponding OPCA function.
#' @param object,profiles,profiles_are_logged Passed to [project_patch_opca()].
#' @return The corresponding OPCA result, with legacy projection column
#'   names available to scripts that use the old projection entry point.
#' @keywords internal
#' @name fpca-compatibility
NULL

#' @rdname fpca-compatibility
#' @export
default_fpca_schemes <- function() default_opca_schemes()

#' @rdname fpca-compatibility
#' @export
fit_patch_fpca <- function(...) fit_patch_opca(...)

#' @rdname fpca-compatibility
#' @export
project_patch_fpca <- function(object, profiles, profiles_are_logged = FALSE) {
  scores <- project_patch_opca(object, profiles, profiles_are_logged)
  names(scores) <- sub("^OPCA", "FPCA", names(scores))
  scores
}

.with_legacy_patch_scores <- function(fit) {
  if (!is.null(fit$opca_patch_df)) {
    scores <- fit$opca_patch_df
    names(scores) <- sub("^OPCA", "FPCA", names(scores))
    fit$fpca_patch_df <- scores
  }
  fit
}

#' @rdname fpca-compatibility
#' @export
run_fpca_analysis <- function(...) .with_legacy_patch_scores(run_opca_analysis(...))

#' @rdname fpca-compatibility
#' @export
run_all_fpca <- function(...) {
  results <- run_all_opca(...)
  results[] <- lapply(results, .with_legacy_patch_scores)
  results
}

#' @rdname fpca-compatibility
#' @export
save_fpca_results <- function(results, output_dir) {
  .save_opca_results(results, output_dir, legacy = TRUE)
}
