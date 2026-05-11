// omp_utils.cpp — Thin wrappers around omp_set_num_threads / omp_get_max_threads.
//
// Extension 11 — Parallelism Layer.
//
// These allow R-level code (ddcm_parallel_plan) to set the OpenMP thread
// count without depending on RcppParallel.  Both functions are no-ops when
// OpenMP is unavailable at compile time (CRAN macOS builders).

// [[Rcpp::depends(RcppArmadillo)]]
#include "ddcm_internal.h"
#ifdef _OPENMP
#include <omp.h>
#endif

//' Set the number of OpenMP threads used by ddcm C++ parallel regions
//'
//' Calls `omp_set_num_threads(n)` when the package was compiled with OpenMP
//' support.  On platforms without OpenMP (e.g. some macOS CRAN builders) the
//' call is a no-op and the function returns `1L` invisibly.
//'
//' Users should call [ddcm_parallel_plan()] rather than this function directly.
//'
//' @param n Positive integer.  Number of threads.
//' @return Invisibly returns the number of threads that will be used
//'   (`n` when OpenMP is available, `1L` otherwise).
//' @keywords internal
// [[Rcpp::export]]
int omp_set_threads(int n) {
#ifdef _OPENMP
  if (n < 1) n = 1;
  omp_set_num_threads(n);
  return n;
#else
  return 1;
#endif
}

//' Query the current maximum OpenMP thread count
//'
//' Returns `omp_get_max_threads()` when compiled with OpenMP, otherwise `1L`.
//'
//' @return Integer scalar.
//' @keywords internal
// [[Rcpp::export]]
int omp_get_threads() {
#ifdef _OPENMP
  return omp_get_max_threads();
#else
  return 1;
#endif
}
