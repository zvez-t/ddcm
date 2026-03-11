# R/zzz.R — Package startup hooks and compute-engine detection.
#
# .onAttach() : prints a one-line message telling the user whether the C++
#               acceleration layer is active.  Silent when called non-interactively
#               (e.g. in CRAN/CI test runs) so as not to pollute test output.
#
# The @useDynLib and @importFrom tags below are picked up by roxygen2 when
# NAMESPACE is regenerated (devtools::document()).  They ensure the compiled
# shared library is loaded at attach-time and that Rcpp's evalCpp is importable.

#' @useDynLib ddcm, .registration = TRUE
#' @importFrom Rcpp evalCpp
NULL

.onAttach <- function(libname, pkgname) {
  if (!interactive()) return(invisible(NULL))

  if (.ddcm_rcpp_loaded()) {
    packageStartupMessage(
      "[ddcm] C++ engine active (Rcpp/Armadillo).  ",
      "Pass engine = \"r\" to any solver to use the pure-R fallback."
    )
  } else {
    packageStartupMessage(
      "[ddcm] Running in pure-R mode (Rcpp not compiled).  ",
      "Re-install without --configure-args=\"--without-rcpp\" to enable ",
      "C++ acceleration."
    )
  }
}
