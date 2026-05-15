# Finite-Mixture Estimation

## Overview

Standard DDC estimation assumes **homogeneous agents**: every individual
in the panel shares the same utility parameters $`\theta`$. In practice,
populations are often heterogeneous in ways that are **unobserved** to
the researcher.

**Extension 6b** relaxes this assumption by modelling the population as
a **finite mixture of K latent types**. Each type $`k`$ has its own
utility parameters $`\theta_k`$ and mixing weight $`\pi_k`$:

\$\$ L(\theta\_{1:K},\\\pi\_{1:K}) = \sum\_{i=1}^{N} \log\\\Bigl(
\sum\_{k=1}^{K} \pi_k \exp\\\bigl(\ell\_{ik}(\theta_k)\bigr) \Bigr),
\qquad \sum\_{k=1}^{K} \pi_k = 1 \$\$

where $`\ell_{ik}(\theta_k)`$ is the log-likelihood contribution of
individual $`i`$ under the assumption that they are type $`k`$.

### Two estimation strategies

| Method | Description |
|----|----|
| `"mle"` | Joint MLE: flat parameter vector $`(\theta_{1:K}, \pi_{1:K})`$ optimised jointly with `nlminb`. |
| `"em"` | EM-NFXP: alternates between computing posterior type weights (E-step) and maximising per-type NFXP likelihoods (M-step). Guaranteed non-decreasing LL path. |

``` r
library(ddcm)
library(data.table)
set.seed(42L)
```

------------------------------------------------------------------------

## 1. Declaring a Mixture DGP

Use
[`new_mixture_dgp()`](https://zvez-t.github.io/ddcm/reference/new_mixture_dgp.md)
to bundle two or more individually solved DGPs into a mixture. The
`weights` argument controls the population mixing probabilities.

``` r
S    <- 5L
beta <- 0.9

# Utility function shared across types: linear in state index
util_fn <- function(theta, S, K) {
  cbind(
    theta["cost"] * seq_len(S),
    rep(theta["cost"] + theta["RC"], S)
  )
}

# Build a deterministic bus transition matrix
make_bus_P <- function(S) {
  P_maintain <- Matrix::sparseMatrix(
    i    = seq_len(S),
    j    = pmin(seq_len(S) + 1L, S),
    x    = rep(1.0, S),
    dims = c(S, S)
  )
  P_replace <- Matrix::sparseMatrix(
    i    = seq_len(S),
    j    = rep(1L, S),
    x    = rep(1.0, S),
    dims = c(S, S)
  )
  structure(
    list(maintain = P_maintain, replace = P_replace),
    class         = c("ddcm_transitions", "ddcm_transition", "list"),
    n_states      = S,
    n_actions     = 2L,
    action_levels = c("maintain", "replace")
  )
}

P <- make_bus_P(S)

# Type 1: low-cost type (maintains longer)
dgp1 <- solve_dgp(
  new_dgp(util_fn    = util_fn,
          theta      = c(cost = -0.15, RC = -2.0),
          transitions = P,
          beta       = beta,
          error_dist = "ev1")
)

# Type 2: high-cost type (replaces sooner)
dgp2 <- solve_dgp(
  new_dgp(util_fn    = util_fn,
          theta      = c(cost = -0.60, RC = -4.0),
          transitions = P,
          beta       = beta,
          error_dist = "ev1")
)

# Declare the mixture: 70% type 1, 30% type 2
mix_dgp <- new_mixture_dgp(
  dgp_list = list(type1 = dgp1, type2 = dgp2),
  weights  = c(0.7, 0.3)
)
mix_dgp
#> <ddcm_dgp>  [unsolved]  S = 5,  K = 2,  β = 0.9000
#>   Error dist  : ev1
#>   Initial dist: ergodic
#>   Actions     : maintain, replace 
#>   True theta  :
#>     cost                  -0.150000
#>     RC                    -2.000000
```

------------------------------------------------------------------------

## 2. Simulating Panel Data from a Mixture DGP

[`simulate_dgp()`](https://zvez-t.github.io/ddcm/reference/simulate_dgp.md)
dispatches automatically to `.simulate_mixture_dgp()` when the DGP
inherits from `"ddcm_mixture_dgp"`. Each agent is drawn from a type
independently; the type label is stored in the `type` column.

``` r
set.seed(42L)
dt <- simulate_dgp(
  mix_dgp,
  n_agents  = 200L,
  n_periods = 30L,
  seed      = 42L
)

cat("Panel dimensions:", nrow(dt), "rows,", ncol(dt), "columns\n")
#> Panel dimensions: 6000 rows, 7 columns
cat("Columns:", paste(names(dt), collapse = ", "), "\n")
#> Columns: agent_id, period, state_id, action, obs_state_id, obs_action, type

# Check empirical type proportions
ag <- unique(dt[, .(agent_id, type)])
cat("\nEmpirical type proportions (true = 0.7 / 0.3):\n")
#> 
#> Empirical type proportions (true = 0.7 / 0.3):
print(ag[, .N / nrow(ag), by = type])
#> 
#>      type    V1
#>    <char> <num>
#> 1:  type2 0.355
#> 2:  type1 0.645
```

------------------------------------------------------------------------

## 3. MLE-NFXP Estimation

The simplest call to
[`ddcm_mixture()`](https://zvez-t.github.io/ddcm/reference/ddcm_mixture.md)
uses `method = "mle"` (the default). All per-type utility parameters and
mixing weights are optimised jointly by `nlminb`.

``` r
fit_mle <- ddcm_mixture(
  data       = dt,
  formula    = action ~ state_id | period,
  util_fn    = util_fn,
  theta_init = list(
    type1 = c(cost = -0.2, RC = -2.5),
    type2 = c(cost = -0.5, RC = -3.5)
  ),
  beta       = 0.9,
  n_types    = 2L,
  id_var     = "agent_id",
  method     = "mle",
  control    = list(eval.max = 500L, iter.max = 300L)
)

fit_mle
#> <ddcm_mixture: K = 2 types, method = "mle">
#>   Log-lik : -3171.1475  |  n_par : 5  |  BIC :  6368.7865
#>   n_obs   : 6000  |  n_indiv : 200
#>   Converged : FALSE
#> 
#> Mixing weights:
#>  type1  type2 
#> 0.6257 0.3743 
#> 
#> Type-specific utility parameters (theta):
#>   [type1] cost=-0.2000  RC=-2.5000
#>   [type2] cost=-0.5000  RC=-3.5000
```

### Inspecting the fit

``` r
# Log-likelihood and information criteria
logLik(fit_mle)
#> 'log Lik.' -3171.147 (df=5)
cat("BIC:", fit_mle$bic, "  AIC:", fit_mle$aic, "\n")
#> BIC: 6368.787   AIC: 6352.295

# All coefficients including weights
coef(fit_mle, which = "all")
#> type1.cost   type1.RC type2.cost   type2.RC   pi.type1   pi.type2 
#> -0.1999975 -2.5000000 -0.5000001 -3.5000000  0.6256572  0.3743428

# Just the mixing weights
coef(fit_mle, which = "weights")
#>     type1     type2 
#> 0.6256572 0.3743428

# Theta parameters per type
coef(fit_mle, which = "theta")
#> type1.cost   type1.RC type2.cost   type2.RC 
#> -0.1999975 -2.5000000 -0.5000001 -3.5000000
```

### Standard errors via numerical Hessian

``` r
# vcov() uses optimHess() at the MLE solution
vc <- suppressWarnings(vcov(fit_mle))
if (!all(is.na(vc))) {
  se <- sqrt(pmax(diag(vc), 0.0))
  cat("\nParameter SEs (structural params only):\n")
  print(round(se, 4L))
}
#> 
#> Parameter SEs (structural params only):
#>    cost_t1      RC_t1    cost_t2      RC_t2 pi_logit_1 
#>     0.0210     0.1529     0.0549     0.3016     0.2963
```

------------------------------------------------------------------------

## 4. EM-NFXP Estimation

`method = "em"` alternates between the E-step (posterior type
assignment) and the M-step (per-type NFXP optimisation). This guarantees
a non-decreasing log-likelihood path and often converges from cruder
starting values.

``` r
fit_em <- ddcm_mixture(
  data       = dt,
  formula    = action ~ state_id | period,
  util_fn    = util_fn,
  theta_init = list(
    type1 = c(cost = -0.2, RC = -2.5),
    type2 = c(cost = -0.5, RC = -3.5)
  ),
  beta       = 0.9,
  n_types    = 2L,
  id_var     = "agent_id",
  method     = "em",
  em_control = list(max_iter = 30L, tol = 1e-4)
)

cat("EM converged:", fit_em$converged, "\n")
#> EM converged: TRUE
cat("EM final log-lik:", round(fit_em$loglik, 4L), "\n")
#> EM final log-lik: -3155.842

# LL path: must be non-decreasing
if (length(fit_em$ll_path) >= 2L) {
  diffs <- diff(fit_em$ll_path)
  cat("Max LL decrease across EM steps:", min(diffs), "(expect >= -1e-3)\n")
}
#> Max LL decrease across EM steps: 6.370009e-05 (expect >= -1e-3)
```

------------------------------------------------------------------------

## 5. Posterior Type Probabilities

[`predict()`](https://rdrr.io/r/stats/predict.html) returns either the
**posterior** responsibility matrix ($`\tau_{ik}`$: probability that
agent $`i`$ is type $`k`$) or **probability-weighted average CCPs**
across types.

``` r
# Posterior probabilities (n_indiv x K matrix)
tau <- predict(fit_mle, type = "posterior")
cat("Posterior matrix dim:", dim(tau), "\n")
#> Posterior matrix dim: 200 2
cat("Row sums (all should be 1):", range(rowSums(tau)), "\n")
#> Row sums (all should be 1): 1 1

# Most likely type assignment
pred_type <- apply(tau, 1L, which.max)
cat("\nPredicted type distribution:\n")
#> 
#> Predicted type distribution:
print(table(pred_type))
#> pred_type
#>   1   2 
#> 123  77

# Probability-weighted average CCPs
ccp_avg <- predict(fit_mle, type = "prob")
cat("\nDim of weighted-average CCP matrix:", dim(ccp_avg), "\n")
#> 
#> Dim of weighted-average CCP matrix: 200 2
```

------------------------------------------------------------------------

## 6. Summary and Print Methods

``` r
summary(fit_mle)
#> 
#> Finite-Mixture DDC Model
#> ------------------------
#> Call: ddcm_mixture(data = dt, formula = action ~ state_id | period, 
#>     util_fn = util_fn, theta_init = list(type1 = c(cost = -0.2, 
#>         RC = -2.5), type2 = c(cost = -0.5, RC = -3.5)), beta = 0.9, 
#>     n_types = 2L, id_var = "agent_id", method = "mle", control = list(eval.max = 500L, 
#>         iter.max = 300L))
#> 
#> K = 2 types  |  method = "mle"  |  converged = FALSE
#> Log-lik = -3171.1475  |  BIC = 6368.7865  |  AIC = 6352.2949
#> n_obs = 6000  |  n_indiv = 200  |  n_par = 5
#> 
#> Mixing weights:
#>  type1  type2 
#> 0.6257 0.3743 
#> 
#> Coefficients:
#>         Estimate Std.Error  z.value Pr(>|z|)
#> cost_t1     -0.2    0.0210  -9.5445        0
#> RC_t1       -2.5    0.1529 -16.3541        0
#> cost_t2     -0.5    0.0549  -9.1129        0
#> RC_t2       -3.5    0.3016 -11.6038        0
```

------------------------------------------------------------------------

## 7. Single-Type Limit (K = 1)

Setting `n_types = 1L` recovers the standard homogeneous DDC model. With
a single type the mixture collapses to a plain NFXP likelihood.

``` r
fit_k1 <- ddcm_mixture(
  data       = dt,
  formula    = action ~ state_id | period,
  util_fn    = util_fn,
  theta_init = list(type1 = c(cost = -0.35, RC = -2.5)),
  beta       = 0.9,
  n_types    = 1L,
  id_var     = "agent_id",
  control    = list(eval.max = 300L, iter.max = 200L)
)

cat("K=1 log-lik:", round(fit_k1$loglik, 4L), "\n")
#> K=1 log-lik: -3201.36
cat("K=2 log-lik:", round(fit_mle$loglik, 4L), "\n")
#> K=2 log-lik: -3171.148
cat("K=2 should be >= K=1:", fit_mle$loglik >= fit_k1$loglik, "\n")
#> K=2 should be >= K=1: TRUE
```

------------------------------------------------------------------------

## 8. BIC-Based Type-Count Selection

[`select_n_types()`](https://zvez-t.github.io/ddcm/reference/select_n_types.md)
fits
[`ddcm_mixture()`](https://zvez-t.github.io/ddcm/reference/ddcm_mixture.md)
for $`K = 1, \ldots,`$`max_types` and returns the BIC table together
with the best-BIC model.

``` r
sel <- select_n_types(
  data             = dt,
  formula          = action ~ state_id | period,
  util_fn          = util_fn,
  theta_init_1type = c(cost = -0.35, RC = -2.5),
  beta             = 0.9,
  id_var           = "agent_id",
  max_types        = 3L,
  method           = "mle",
  control          = list(eval.max = 300L, iter.max = 150L),
  verbose          = FALSE
)

print(sel)
#> <ddcm_type_selection>
#>   Best K : 2 types (lowest BIC)
#> 
#> BIC table:
#>  n_types    loglik n_par      bic      aic
#>        1 -3201.360     2 6413.318 6406.721
#>        2 -3185.876     5 6398.244 6381.752
#>        3 -3201.360     8 6445.107 6418.721
cat("\nBest number of types:", sel$best_n_types, "\n")
#> 
#> Best number of types: 2
```

------------------------------------------------------------------------

## 9. Converting to a Mixture DGP for Simulation

[`as_dgp()`](https://zvez-t.github.io/ddcm/reference/as_dgp.md)
re-solves the fitted model and returns a `"ddcm_mixture_dgp"` object,
enabling downstream simulation (Monte Carlo studies, policy
counterfactuals, etc.).

``` r
mix_fitted <- as_dgp(fit_mle)
class(mix_fitted)
#> [1] "ddcm_mixture_dgp" "ddcm_dgp"
cat("Solved:", mix_fitted$solved, "\n")
#> Solved: TRUE
cat("Weights:", round(mix_fitted$weights, 4L), "\n")
#> Weights: 0.6257 0.3743

# Simulate from the fitted mixture
set.seed(99L)
dt_sim <- simulate_dgp(mix_fitted, n_agents = 50L, n_periods = 20L, seed = 99L)
cat("Simulated panel dim:", dim(dt_sim), "\n")
#> Simulated panel dim: 1000 7
```

------------------------------------------------------------------------

## Summary of New Functions

| Function | Purpose |
|----|----|
| `new_mixture_dgp(dgp_list, weights)` | Declare a mixture of solved DGPs |
| `ddcm_mixture(data, formula, ...)` | Fit a finite-mixture DDC model (MLE or EM) |
| `select_n_types(data, formula, ...)` | BIC-based number-of-types selection |
| `indiv_loglik(ccp, ...)` | Per-individual log-likelihood vector |
| `em_mixture_loop(...)` | Low-level EM-NFXP loop (advanced use) |
| `predict.ddcm_mixture(fit, type=)` | Posterior responsibilities or weighted CCPs |
| `as_dgp.ddcm_mixture(fit)` | Convert fitted model to a mixture DGP |

``` r
sessionInfo()
#> R version 4.5.3 (2026-03-11)
#> Platform: x86_64-pc-linux-gnu
#> Running under: Ubuntu 22.04.5 LTS
#> 
#> Matrix products: default
#> BLAS:   /usr/lib/x86_64-linux-gnu/blas/libblas.so.3.10.0 
#> LAPACK: /usr/lib/x86_64-linux-gnu/lapack/liblapack.so.3.10.0  LAPACK version 3.10.0
#> 
#> locale:
#>  [1] LC_CTYPE=en_CA.UTF-8       LC_NUMERIC=C              
#>  [3] LC_TIME=en_CA.UTF-8        LC_COLLATE=en_CA.UTF-8    
#>  [5] LC_MONETARY=en_CA.UTF-8    LC_MESSAGES=en_CA.UTF-8   
#>  [7] LC_PAPER=en_CA.UTF-8       LC_NAME=C                 
#>  [9] LC_ADDRESS=C               LC_TELEPHONE=C            
#> [11] LC_MEASUREMENT=en_CA.UTF-8 LC_IDENTIFICATION=C       
#> 
#> time zone: America/Toronto
#> tzcode source: system (glibc)
#> 
#> attached base packages:
#> [1] stats     graphics  grDevices utils     datasets  methods   base     
#> 
#> other attached packages:
#> [1] data.table_1.18.4 ddcm_0.19.0      
#> 
#> loaded via a namespace (and not attached):
#>  [1] cli_3.6.6         knitr_1.51        rlang_1.2.0       xfun_0.57        
#>  [5] otel_0.2.0        textshaping_1.0.5 jsonlite_2.0.0    htmltools_0.5.9  
#>  [9] ragg_1.5.2        sass_0.4.10       rmarkdown_2.31    grid_4.5.3       
#> [13] evaluate_1.0.5    jquerylib_0.1.4   fastmap_1.2.0     yaml_2.3.12      
#> [17] lifecycle_1.0.5   compiler_4.5.3    fs_2.1.0          htmlwidgets_1.6.4
#> [21] Rcpp_1.1.1-1.1    rstudioapi_0.18.0 lattice_0.22-9    systemfonts_1.3.2
#> [25] digest_0.6.39     R6_2.6.1          Matrix_1.7-5      bslib_0.10.0     
#> [29] tools_4.5.3       pkgdown_2.2.0     cachem_1.1.0      desc_1.4.3
```

------------------------------------------------------------------------

## 4. Application: IO Entry/Exit with Two Firm Types

The mixture framework maps naturally onto **industrial-organisation**
settings where heterogeneous firms face the same market but differ in
their fixed cost. Here we illustrate with CBP-calibrated entry/exit and
two firm types.

``` r
S_io <- 8L; beta_io <- 0.9

util_fn_io <- function(theta, S, K) {
  cbind(rep(0, S), theta["delta"] * log(seq_len(S)) - theta["FC"])
}

# Demand transition: mean-reverting random walk on log-demand
make_io_P <- function(S) {
  p_up <- 0.30; p_st <- 0.50; p_dn <- 0.20
  rows <- integer(0); cols <- integer(0); vals <- numeric(0)
  for (s in seq_len(S)) {
    if (s == 1L) {
      rows <- c(rows, s, s); cols <- c(cols, 1L, 2L)
      vals <- c(vals, p_st + p_dn, p_up)
    } else if (s == S) {
      rows <- c(rows, s, s); cols <- c(cols, s - 1L, s)
      vals <- c(vals, p_dn, p_st + p_up)
    } else {
      rows <- c(rows, s, s, s); cols <- c(cols, s - 1L, s, s + 1L)
      vals <- c(vals, p_dn, p_st, p_up)
    }
  }
  Pm <- Matrix::sparseMatrix(i = rows, j = cols, x = vals, dims = c(S, S))
  structure(list(exit = Pm, operate = Pm),
            class = c("ddcm_transitions", "list"),
            n_states = S, n_actions = 2L, action_levels = c("exit", "operate"))
}

P_io <- make_io_P(S_io)

# Two firm types: low-cost incumbent (high delta, low FC) vs. high-cost entrant
dgp_lo <- solve_dgp(new_dgp(util_fn_io, c(delta = 1.2, FC = 0.8), P_io, beta_io, "ev1"))
dgp_hi <- solve_dgp(new_dgp(util_fn_io, c(delta = 0.7, FC = 1.8), P_io, beta_io, "ev1"))
mix_io <- new_mixture_dgp(list(incumbent = dgp_lo, entrant = dgp_hi),
                           weights = c(0.6, 0.4))
dt_io  <- simulate_dgp(mix_io, n_agents = 120L, n_periods = 20L, seed = 22L)
cat("IO panel:", nrow(dt_io), "market-periods\n")
#> IO panel: 2400 market-periods
```

``` r
fit_io <- ddcm_mixture(
  data       = dt_io,
  formula    = action ~ state_id | period,
  util_fn    = util_fn_io,
  theta_init = list(incumbent = c(delta = 1.2, FC = 0.8),
                    entrant   = c(delta = 0.7, FC = 1.8)),
  beta       = beta_io,
  n_types    = 2L,
  id_var     = "agent_id",
  method     = "em",
  em_control = list(max_iter = 60L, tol_ll = 1e-3)
)
cat("Weights  :", round(coef(fit_io, which = "weights"), 3), "\n")
#> Weights  : 0.648 0.352
cat("Incumbent delta:", round(coef(fit_io, which = "theta")[["incumbent.delta"]], 3), "\n")
#> Incumbent delta: 0.875
cat("Entrant   delta:", round(coef(fit_io, which = "theta")[["entrant.delta"]], 3), "\n")
#> Entrant   delta: 0.628
```

For a full application using real `cbp_entry_exit_raw` data, see the
`domain-io` vignette.
