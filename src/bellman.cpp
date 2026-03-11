// bellman.cpp — Rcpp/Armadillo Bellman value-function iteration.
//
// Provides bellman_iterate_cpp(), a drop-in C++ replacement for the inner
// VFI loop in bellman_operator().  The function accepts the same inputs as
// the pure-R reference implementation and returns an identically structured
// named list so the R dispatch wrapper requires no logic changes.
//
// Notation follows Rust (1987) / Aguirregabiria & Mira (2010):
//   S   — number of discrete states
//   K   — number of discrete actions
//   P   — list of K sparse S × S transition matrices (dgCMatrix)
//   U   — S × K per-period utility matrix
//   V   — S-vector value function
//   EV  — S × K matrix  EV[s,k] = P[k] %*% V  (expected continuation)
//   γ   — Euler–Mascheroni constant ≈ 0.5772

#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

using namespace Rcpp;
using namespace arma;


// ── Internal helpers ──────────────────────────────────────────────────────────

// Convert an R dgCMatrix (compressed-sparse-column) to arma::sp_mat.
// Exploits Armadillo's CSC constructor (no sorting required; dgCMatrix entries
// are already column-sorted).
static sp_mat dgCMatrix_to_sp_mat(SEXP x_) {
  S4            mat(x_);
  IntegerVector Dim = mat.slot("Dim");
  IntegerVector ri  = mat.slot("i");   // 0-based row indices
  IntegerVector cp  = mat.slot("p");   // column pointers  (length ncol + 1)
  NumericVector xv  = mat.slot("x");   // non-zero values

  uword nr  = (uword) Dim[0];
  uword nc  = (uword) Dim[1];
  uword nnz = (uword) xv.size();

  if (nnz == 0L) return sp_mat(nr, nc);

  uvec row_indices(nnz);
  uvec col_ptrs(nc + 1L);
  vec  values(nnz);

  for (uword k = 0; k < nnz; k++) {
    row_indices[k] = (uword) ri[k];
    values[k]      = xv[k];
  }
  for (uword c = 0; c <= nc; c++) {
    col_ptrs[c] = (uword) cp[c];
  }

  // sp_mat(row_indices, col_ptrs, values, n_rows, n_cols)
  // Armadillo CSC batch-insert constructor — does not re-sort entries.
  return sp_mat(row_indices, col_ptrs, values, nr, nc);
}

// Row-wise log-sum-exp + Euler–Mascheroni constant.
// v: S × K matrix.  Returns length-S column vector.
// This is the Emax / social surplus function under Type I EV errors:
//   Emax(s) = log Σ_a exp(v(s,a)) + γ
static vec emax_ev1(const mat& v) {
  vec rm  = max(v, 1);           // row-wise max: S × 1
  mat vs  = v.each_col() - rm;  // subtract per-row max (broadcast across cols)
  vec lse = log(sum(exp(vs), 1)); // row-wise log-sum-exp: S × 1
  return lse + rm + 0.5772156649015329;  // + Euler–Mascheroni γ
}

// Row-wise numerically stable softmax.
// v: S × K.  Returns S × K CCP matrix (rows sum to 1).
static mat softmax_rows(const mat& v) {
  vec rm = max(v, 1);
  mat ev = exp(v.each_col() - rm);
  vec rs = sum(ev, 1);               // row sums: S × 1
  return ev.each_col() / rs;         // broadcast division across columns
}


// ── Exported: VFI Bellman contraction loop ────────────────────────────────────

//' Bellman value-function iteration — C++/Armadillo inner loop
//'
//' Drop-in replacement for the pure-R Bellman contraction loop.
//' Called by [bellman_operator()] when `engine = "cpp"` (or `"auto"` with
//' Rcpp compiled in).  Returns a named list with exactly the same structure
//' as the pure-R implementation so the R dispatch wrapper works unchanged.
//'
//' @param P_list   R list of K dgCMatrix sparse S × S transition matrices.
//' @param util     Numeric matrix, S × K.  Per-period utilities.
//' @param V_init   Numeric vector, length S.  Starting value function.
//' @param beta     Discount factor in \[0, 1).
//' @param tol      Sup-norm convergence tolerance.  Default `1e-10`.
//' @param max_iter Maximum VFI iterations.  Default `10000`.
//' @param warn     If `TRUE` (default), warn when `max_iter` is reached
//'   without convergence.  Set `FALSE` for finite-horizon single-step calls.
//'
//' @return Named list: `V`, `EV`, `ccp`, `iter`, `tol_achieved`, `converged`.
//' @keywords internal
// [[Rcpp::export]]
List bellman_iterate_cpp(List          P_list,
                         NumericMatrix util,
                         NumericVector V_init,
                         double        beta,
                         double        tol      = 1e-10,
                         int           max_iter = 10000,
                         bool          warn     = true) {
  int S = util.nrow();
  int K = util.ncol();

  // Convert R sparse matrices to Armadillo sp_mat (one-time cost per call)
  std::vector<sp_mat> P(K);
  for (int k = 0; k < K; k++) {
    P[k] = dgCMatrix_to_sp_mat(P_list[k]);
  }

  // Utility matrix: borrow R memory (no copy; U is read-only inside the loop)
  mat U(util.begin(), S, K, false);
  vec V = as<vec>(V_init);           // copy into arma::vec for in-place update

  bool   converged = false;
  double delta     = R_PosInf;
  int    iter      = 0;
  mat    EV(S, K, fill::zeros);

  while (iter < max_iter) {
    iter++;

    // EV[:,k] = P[k] * V  (sparse mat–vec, one product per action)
    for (int k = 0; k < K; k++) {
      EV.col(k) = P[k] * V;
    }

    mat v    = U + beta * EV;   // choice-specific value function  S × K
    vec Vnew = emax_ev1(v);     // integrated emax (Emax / social surplus)
    delta    = max(abs(Vnew - V));
    V        = Vnew;

    if (delta < tol) { converged = true; break; }
  }

  if (!converged && warn) {
    Rcpp::warning(
      "bellman_iterate_cpp: did not converge after %d iterations. "
      "Final sup-norm: %.4g.",
      max_iter, delta
    );
  }

  // Recover EV and CCP at the converged V for the returned list
  for (int k = 0; k < K; k++) EV.col(k) = P[k] * V;
  mat v   = U + beta * EV;
  mat ccp = softmax_rows(v);

  return List::create(
    Named("V")            = NumericVector(V.begin(), V.end()),
    Named("EV")           = wrap(EV),
    Named("ccp")          = wrap(ccp),
    Named("iter")         = iter,
    Named("tol_achieved") = delta,
    Named("converged")    = converged
  );
}
