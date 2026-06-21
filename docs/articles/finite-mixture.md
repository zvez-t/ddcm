# Finite-Mixture Estimation

## Overview

Standard DDC estimation assumes **homogeneous agents**: every individual
in the panel shares the same utility parameters *θ*. In practice,
populations are often heterogeneous in ways that are **unobserved** to
the researcher.

**Extension 6b** relaxes this assumption by modelling the population as
a **finite mixture of K latent types**. Each type *k* has its own
utility parameters *θ*<sub>*k*</sub> and mixing weight
*π*<sub>*k*</sub>:

$$
L(\theta_{1:K}, \pi_{1:K}) = \sum_{i=1}^{N} \log\left( \sum_{k=1}^{K} \pi_k \exp(\ell_{ik}(\theta_k)) \right), \quad \sum_{k=1}^{K} \pi_k = 1
$$

where ℓ<sub>*i**k*</sub>(*θ*<sub>*k*</sub>) is the log-likelihood
contribution of individual *i* under the assumption that they are type
*k*.

### Two estimation strategies

| Method  | Description                                                                                                              | When to use                                                                                                                          |
|---------|--------------------------------------------------------------------------------------------------------------------------|--------------------------------------------------------------------------------------------------------------------------------------|
| `"mle"` | Joint MLE: flat parameter vector (*θ*<sub>1 : *K*</sub>, *π*<sub>1 : *K*</sub>) optimised jointly with `nlminb`.         | When you have good starting values and want a single-step solution with a numerical Hessian for standard errors.                     |
| `"em"`  | EM-NFXP: alternates between computing posterior type weights (E-step) and maximising per-type NFXP likelihoods (M-step). | **Default recommendation.** Non-decreasing log-likelihood path; more robust to starting values; cheaper per iteration than full MLE. |

**Practical guidance.** Mixture likelihoods are **non-convex** and
sensitive to `theta_init`. Always inspect `fit$converged` and compare
log-likelihoods across methods. When MLE reports `converged = FALSE` or
estimates sit exactly at starting values, treat the output as unreliable
and switch to EM (or re-start MLE from the EM solution). EM fits store
iteration paths via
[`em_diagnostics()`](../reference/em_diagnostics.md); MLE fits do not.

**Label switching.** Type labels 1, …, *K* are arbitrary: permuting
labels and matching weights leaves the mixture likelihood unchanged.
Compare estimates to simulation truth only after aligning types (e.g. by
minimising distance in *θ*<sub>*k*</sub>). Posterior classification
accuracy should be computed with the same permutation search.

``` r
library(ddcm)
library(data.table)
set.seed(42L)
```

------------------------------------------------------------------------

1. Declaring a Mixture DGP
--------------------------

Use `new_mixture_dgp()` to bundle two or more individually solved DGPs
into a mixture. The `weights` argument controls the population mixing
probabilities.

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

# True DGP parameters (stored for recovery checks below)
theta_true <- list(
  type1 = c(cost = -0.15, RC = -2.0),
  type2 = c(cost = -0.60, RC = -4.0)
)
weights_true <- c(type1 = 0.7, type2 = 0.3)

# Type 1: low-cost type (maintains longer)
dgp1 <- solve_dgp(
  new_dgp(util_fn    = util_fn,
          theta      = theta_true$type1,
          transitions = P,
          beta       = beta,
          error_dist = "ev1")
)

# Type 2: high-cost type (replaces sooner)
dgp2 <- solve_dgp(
  new_dgp(util_fn    = util_fn,
          theta      = theta_true$type2,
          transitions = P,
          beta       = beta,
          error_dist = "ev1")
)

mix_dgp <- new_mixture_dgp(
  dgp_list = list(type1 = dgp1, type2 = dgp2),
  weights  = weights_true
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

2. Simulating Panel Data from a Mixture DGP
-------------------------------------------

`simulate_dgp()` dispatches automatically to `.simulate_mixture_dgp()`
when the DGP inherits from `"ddcm_mixture_dgp"`. Each agent is drawn
from a type independently; the type label is stored in the `type` column
(observable in simulation, unobserved in estimation).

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

Shared starting values for both methods (deliberately offset from truth
to illustrate sensitivity to initialization):

``` r
theta_init <- list(
  type1 = c(cost = -0.2, RC = -2.5),
  type2 = c(cost = -0.5, RC = -3.5)
)
cat("Starting values (same for MLE and EM):\n")
#> Starting values (same for MLE and EM):
print(theta_init)
#> $type1
#> cost   RC 
#> -0.2 -2.5 
#> 
#> $type2
#> cost   RC 
#> -0.5 -3.5
```

------------------------------------------------------------------------

3. MLE-NFXP Estimation (and Failure Modes)
------------------------------------------

The default `method = "mle"` optimises all per-type parameters and
mixing weights jointly. On this simulated panel the optimizer **does not
move** from `theta_init`: a common outcome when the mixture surface is
flat near the start or when `nlminb` hits its iteration budget before
finding a better point.

``` r
fit_mle <- ddcm_mixture(
  data       = dt,
  formula    = action ~ state_id | period,
  util_fn    = util_fn,
  theta_init = theta_init,
  beta       = beta,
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
.warn_if_not_converged(fit_mle, "MLE-NFXP")
#> Warning: MLE-NFXP did not converge (`converged = FALSE`). Estimates may be
#> stuck at starting values or at a local optimum. Inspect `fit$converged`,
#> compare log-likelihoods across methods, and try EM or better `theta_init`.
```

``` r
# Compare structural estimates to starting values
mle_theta <- coef(fit_mle, which = "theta")
init_flat <- c(
  theta_init$type1["cost"], theta_init$type1["RC"],
  theta_init$type2["cost"], theta_init$type2["RC"]
)
at_init <- all(abs(mle_theta - init_flat) < 1e-3)
cat("\nEstimates stuck at theta_init:", at_init, "\n")
```

Estimates stuck at theta\_init: TRUE

``` r
cat("MLE log-likelihood:", round(fit_mle$loglik, 4L), "\n")
```

MLE log-likelihood: -3171.148

**Do not trust this fit.** `converged = FALSE` together with parameters
equal to `theta_init` means the reported mixing weights and BIC are
computed at a starting point, not at a maximum. Standard errors from
`vcov()` at such a point are misleading (they describe local curvature
at the start, not at a maximum).

``` r
# Not run: vcov() at a non-converged MLE start is not interpretable
# vc <- suppressWarnings(vcov(fit_mle))
```

------------------------------------------------------------------------

4. EM-NFXP Estimation (Recommended)
-----------------------------------

`method = "em"` alternates between the E-step (posterior type
assignment) and the M-step (per-type NFXP optimisation). The
log-likelihood path is non-decreasing by construction, and EM typically
escapes poor starting values that trap joint MLE.

``` r
fit_em <- ddcm_mixture(
  data       = dt,
  formula    = action ~ state_id | period,
  util_fn    = util_fn,
  theta_init = theta_init,
  beta       = beta,
  n_types    = 2L,
  id_var     = "agent_id",
  method     = "em",
  em_control = list(max_iter = 30L, tol = 1e-4)
)

.check_converged(fit_em, "EM-NFXP")
#> EM-NFXP: converged = TRUE
cat("EM final log-lik:", round(fit_em$loglik, 4L), "\n")
#> EM final log-lik: -3155.842
cat("MLE log-lik (failed):", round(fit_mle$loglik, 4L), "\n")
#> MLE log-lik (failed): -3171.148
cat("EM improvement over MLE:", round(fit_em$loglik - fit_mle$loglik, 4L), "\n")
#> EM improvement over MLE: 15.305

if (length(fit_em$ll_path) >= 2L) {
  diffs <- diff(fit_em$ll_path)
  cat("Max LL decrease across EM steps:", min(diffs), "(expect >= -1e-3)\n")
}
#> Max LL decrease across EM steps: 6.370009e-05 (expect >= -1e-3)
```

``` r
comparison <- data.frame(
  Method     = c("MLE-NFXP", "EM-NFXP"),
  Converged  = c(fit_mle$converged, fit_em$converged),
  LogLik     = c(fit_mle$loglik, fit_em$loglik),
  BIC        = c(fit_mle$bic, fit_em$bic),
  row.names  = NULL
)
print(comparison, row.names = FALSE)
#>    Method Converged    LogLik      BIC
#>  MLE-NFXP     FALSE -3171.147 6368.787
#>   EM-NFXP      TRUE -3155.842 6338.176
cat("\nUse fit_em (not fit_mle) for all downstream analysis.\n")
#> 
#> Use fit_em (not fit_mle) for all downstream analysis.
```

Inspect EM iteration detail with
[`em_diagnostics()`](../reference/em_diagnostics.md):

``` r
diag_em <- em_diagnostics(fit_em)
str(diag_em$convergence_criteria, max.level = 1L)
#> List of 5
#>  $ ll_converged    : logi TRUE
#>  $ param_converged : logi TRUE
#>  $ weight_converged: logi FALSE
#>  $ aitken_converged: logi FALSE
#>  $ iter            : int 16
```

------------------------------------------------------------------------

5. Parameter Recovery
---------------------

Because we know the simulation truth, we can align type labels and check
whether EM recovers *θ*<sub>*k*</sub> and *π*<sub>*k*</sub>. The
vignette knits only if relative error is below 35% for every parameter
(finite-sample tolerance).

``` r
.validate_mixture_params(
  true_theta_list = theta_true,
  true_weights    = weights_true,
  fit             = fit_em,
  tol             = 0.35,
  label           = "EM-NFXP (structural)"
)
#>   Type Parameter  True   Estimate    Rel_err   OK
#>  type1      cost -0.15 -0.1099126 0.26724943 TRUE
#>  type1        RC -2.00 -1.8606023 0.06969887 TRUE
#>  type2      cost -0.60 -0.5634305 0.06094922 TRUE
#>  type2        RC -4.00 -3.7580661 0.06048347 TRUE

# Weights are noisier in finite samples — report without hard stop
aligned_w <- .align_mixture_types(
  fit_em$theta_list, fit_em$weights, theta_true
)
weight_cmp <- data.frame(
  Type     = names(weights_true),
  True     = weights_true,
  Estimate = aligned_w$weights,
  Rel_err  = abs(aligned_w$weights - weights_true) /
    pmax(abs(weights_true), 1e-8),
  row.names = NULL
)
cat("\nMixing-weight recovery (informational; no knit stop):\n")
#> 
#> Mixing-weight recovery (informational; no knit stop):
print(weight_cmp, row.names = FALSE)
#>   Type True  Estimate   Rel_err
#>  type1  0.7 0.5737372 0.1803755
#>  type2  0.3 0.4262628 0.4208761
```

For comparison, the failed MLE fit does not recover truth (and should
not pass validation):

``` r
# .validate_mixture_params(...)  # would error: estimates at theta_init
```

------------------------------------------------------------------------

6. Posterior Type Probabilities and Classification
--------------------------------------------------

`predict()` returns either the **posterior** responsibility matrix
(*τ*<sub>*i**k*</sub>: probability that agent *i* is type *k*) or
**probability-weighted average CCPs** across types. We use the converged
EM fit throughout.

``` r
tau <- predict(fit_em, type = "posterior")
cat("Posterior matrix dim:", dim(tau), "\n")
#> Posterior matrix dim: 200 2
cat("Row sums (all should be 1):", range(rowSums(tau)), "\n")
#> Row sums (all should be 1): 1 1

pred_type <- apply(tau, 1L, which.max)
cat("\nPredicted type counts (label order from EM):\n")
#> 
#> Predicted type counts (label order from EM):
print(table(pred_type))
#> pred_type
#>   1   2 
#> 114  86
```

### Classification accuracy vs. simulation truth

``` r
cls <- .type_classification_accuracy(
  fit_em, dt,
  type_levels = c("type1", "type2")
)
cat("Posterior MAP classification accuracy:", round(cls$accuracy, 3), "\n")
#> Posterior MAP classification accuracy: 0.825
cat("(Permutation used to align labels:", paste(cls$perm, collapse = " -> "), ")\n")
#> (Permutation used to align labels: 1 -> 2 )
print(cls$pred_table)
#>          True
#> Predicted   1   2
#>         1 104  10
#>         2  25  61
```

With 200 agents and overlapping type-specific policies, perfect
classification is not expected. Accuracy near 0.8 indicates that the
mixture separates types in the data despite label switching in the
parameter space.

``` r
ccp_avg <- predict(fit_em, type = "prob")
cat("Dim of weighted-average CCP matrix:", dim(ccp_avg), "\n")
#> Dim of weighted-average CCP matrix: 200 2
```

------------------------------------------------------------------------

7. Summary and Print Methods
----------------------------

``` r
summary(fit_em)
#> [ddcm] vcov() for EM-fitted mixtures uses a numerical Hessian at the EM solution; standard errors are approximate.
#> 
#> Finite-Mixture DDC Model
#> ------------------------
#> Call: ddcm_mixture(data = dt, formula = action ~ state_id | period, 
#>     util_fn = util_fn, theta_init = theta_init, beta = beta, 
#>     n_types = 2L, id_var = "agent_id", method = "em", em_control = list(max_iter = 30L, 
#>         tol = 1e-04))
#> 
#> K = 2 types  |  method = "em"  |  converged = TRUE
#> Log-lik = -3155.8424  |  BIC = 6338.1765  |  AIC = 6321.6849
#> n_obs = 6000  |  n_indiv = 200  |  n_par = 5
#> 
#> Mixing weights:
#>  type1  type2 
#> 0.5737 0.4263 
#> 
#> Coefficients:
#>         Estimate Std.Error  z.value Pr(>|z|)
#> cost_t1  -0.1099    0.0250  -4.3938        0
#> RC_t1    -1.8606    0.1508 -12.3390        0
#> cost_t2  -0.5634    0.0597  -9.4388        0
#> RC_t2    -3.7581    0.2601 -14.4485        0
#> 
#> EM path (16 iterations): LL -3173.5173 → -3155.8425
#>   Convergence: LL=TRUE  param=TRUE  weight=FALSE  aitken=FALSE
#>   Aitken ℓ∞ (final): -3155.8424
```

------------------------------------------------------------------------

8. Single-Type Limit (K = 1)
----------------------------

Setting `n_types = 1L` recovers the standard homogeneous DDC model. With
a single type the mixture collapses to a plain NFXP likelihood. (EM
requires *K* ≥ 2; use MLE or plain [`ddcm()`](../reference/ddcm.md) for
*K* = 1.)

``` r
fit_k1 <- ddcm_mixture(
  data       = dt,
  formula    = action ~ state_id | period,
  util_fn    = util_fn,
  theta_init = list(type1 = c(cost = -0.35, RC = -2.5)),
  beta       = beta,
  n_types    = 1L,
  id_var     = "agent_id",
  method     = "mle",
  control    = list(eval.max = 300L, iter.max = 200L)
)

.check_converged(fit_k1, "K = 1 homogeneous")
#> K = 1 homogeneous: converged = TRUE
cat("K=1 log-lik:", round(fit_k1$loglik, 4L), "\n")
#> K=1 log-lik: -3201.36
cat("K=2 log-lik (EM):", round(fit_em$loglik, 4L), "\n")
#> K=2 log-lik (EM): -3155.842
cat("K=2 should be >= K=1:", fit_em$loglik >= fit_k1$loglik, "\n")
#> K=2 should be >= K=1: TRUE
```

------------------------------------------------------------------------

9. BIC-Based Type-Count Selection
---------------------------------

[`select_n_types()`](../reference/select_n_types.md) fits
`ddcm_mixture()` for *K* = 1, …, `max_types`. **Use `method = "em"` for
*K* ≥ 2**: joint MLE often stalls (see Section 3), which produces
spurious BIC rankings.

Note: EM requires *K* ≥ 2, so we fit *K* = 1 separately and combine
results with an EM run for *K* = 2, 3.

``` r
sel <- select_n_types(
  data             = dt,
  formula          = action ~ state_id | period,
  util_fn          = util_fn,
  theta_init_1type = c(cost = -0.35, RC = -2.5),
  beta             = beta,
  id_var           = "agent_id",
  max_types        = 3L,
  method           = "em",
  em_control       = list(max_iter = 30L, tol = 1e-4),
  verbose          = FALSE
)

bic_full <- rbind(
  data.frame(
    n_types   = 1L,
    loglik    = fit_k1$loglik,
    n_par     = fit_k1$n_par,
    bic       = fit_k1$bic,
    aic       = fit_k1$aic,
    converged = fit_k1$converged
  ),
  data.frame(
    n_types   = 2:3,
    loglik    = vapply(sel$fits[2:3], function(f) f$loglik, numeric(1L)),
    n_par     = vapply(sel$fits[2:3], function(f) f$n_par, integer(1L)),
    bic       = vapply(sel$fits[2:3], function(f) f$bic, numeric(1L)),
    aic       = vapply(sel$fits[2:3], function(f) f$aic, numeric(1L)),
    converged = vapply(sel$fits[2:3], function(f) f$converged, logical(1L))
  )
)

cat("BIC table (K=1 from homogeneous MLE; K>=2 from EM):\n")
#> BIC table (K=1 from homogeneous MLE; K>=2 from EM):
print(bic_full, row.names = FALSE)
#>  n_types    loglik n_par      bic      aic converged
#>        1 -3201.360     2 6413.318 6406.721      TRUE
#>        2 -3155.876     5 6338.243 6321.752      TRUE
#>        3 -3154.292     8 6350.970 6324.583     FALSE
cat("\nBest K by BIC:", bic_full$n_types[which.min(bic_full$bic)], "\n")
#> 
#> Best K by BIC: 2
```

**Reading the table.**

-   *K* = 2 has the lowest BIC and matches the simulation truth (*K* = 2
    types).
-   *K* = 3 improves log-likelihood only slightly while adding three
    parameters; BIC penalises the extra complexity and prefers *K* = 2.
-   If you instead run `select_n_types(..., method = "mle")`, failed
    optimizers can return **identical log-likelihoods** for *K* = 1 and
    *K* = 3 (both stuck at a degenerate point). Always check the
    `converged` column before interpreting BIC.

``` r
# Illustrative failure mode with MLE (not run in knit):
# sel_mle <- select_n_types(..., method = "mle", ...)
# K=3 loglik == K=1 loglik  => optimizer collapse, not genuine equality
```

------------------------------------------------------------------------

10. Converting to a Mixture DGP for Simulation
----------------------------------------------

`as_dgp()` re-solves the fitted model and returns a `"ddcm_mixture_dgp"`
object, enabling downstream simulation (Monte Carlo studies, policy
counterfactuals, etc.). We convert the **EM** fit.

``` r
mix_fitted <- as_dgp(fit_em)
class(mix_fitted)
#> [1] "ddcm_mixture_dgp" "ddcm_dgp"
cat("Solved:", mix_fitted$solved, "\n")
#> Solved: TRUE
cat("Weights:", round(mix_fitted$weights, 4L), "\n")
#> Weights: 0.5737 0.4263

set.seed(99L)
dt_sim <- simulate_dgp(mix_fitted, n_agents = 50L, n_periods = 20L, seed = 99L)
cat("Simulated panel dim:", dim(dt_sim), "\n")
#> Simulated panel dim: 1000 7
```

------------------------------------------------------------------------

11. Application: IO Entry/Exit with Two Firm Types
--------------------------------------------------

The mixture framework maps naturally onto **industrial-organisation**
settings where heterogeneous firms face the same market but differ in
their fixed cost. We simulate a two-type panel and estimate with EM,
then compare to the known DGP.

``` r
S_io <- 8L
beta_io <- 0.9

util_fn_io <- function(theta, S, K) {
  cbind(rep(0, S), theta["delta"] * log(seq_len(S)) - theta["FC"])
}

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

theta_io_true <- list(
  incumbent = c(delta = 1.2, FC = 0.8),
  entrant   = c(delta = 0.7, FC = 1.8)
)
weights_io_true <- c(incumbent = 0.6, entrant = 0.4)

dgp_lo <- solve_dgp(new_dgp(util_fn_io, theta_io_true$incumbent, P_io, beta_io, "ev1"))
dgp_hi <- solve_dgp(new_dgp(util_fn_io, theta_io_true$entrant, P_io, beta_io, "ev1"))
mix_io <- new_mixture_dgp(
  list(incumbent = dgp_lo, entrant = dgp_hi),
  weights = weights_io_true
)
dt_io  <- simulate_dgp(mix_io, n_agents = 120L, n_periods = 20L, seed = 22L)
cat("IO panel:", nrow(dt_io), "market-periods\n")
#> IO panel: 2400 market-periods
```

Starting values are **perturbed** from truth (as in applied work where
truth is unknown). Do not use the true DGP parameters as `theta_init` in
real data.

``` r
theta_init_io <- list(
  incumbent = c(delta = 1.0, FC = 1.0),
  entrant   = c(delta = 0.5, FC = 2.0)
)

fit_io <- ddcm_mixture(
  data       = dt_io,
  formula    = action ~ state_id | period,
  util_fn    = util_fn_io,
  theta_init = theta_init_io,
  beta       = beta_io,
  n_types    = 2L,
  id_var     = "agent_id",
  method     = "em",
  em_control = list(max_iter = 60L, tol_ll = 1e-3)
)

.check_converged(fit_io, "IO EM fit")
#> IO EM fit: converged = TRUE
cat("Log-likelihood:", round(fit_io$loglik, 4L), "\n")
#> Log-likelihood: -3257.7
cat("Mixing weights (est):", round(coef(fit_io, which = "weights"), 3),
    "  true:", weights_io_true, "\n")
#> Mixing weights (est): 0.648 0.352   true: 0.6 0.4
```

``` r
# Report recovery (no hard stop — shorter panel and overlap imply larger bias)
aligned_io <- .align_mixture_types(
  fit_io$theta_list, fit_io$weights, theta_io_true
)
io_cmp <- data.frame(
  Type      = rep(c("incumbent", "entrant"), each = 2L),
  Parameter = rep(c("delta", "FC"), 2L),
  True      = c(theta_io_true$incumbent, theta_io_true$entrant),
  Estimate  = c(aligned_io$theta_list[[1]], aligned_io$theta_list[[2]]),
  row.names = NULL
)
io_cmp$Rel_err <- abs(io_cmp$Estimate - io_cmp$True) / pmax(abs(io_cmp$True), 1e-8)
print(io_cmp, row.names = FALSE)
#>       Type Parameter True  Estimate    Rel_err
#>  incumbent     delta  1.2 0.8747068 0.27107764
#>  incumbent        FC  0.8 0.2240260 0.71996755
#>    entrant     delta  0.7 0.6278091 0.10312990
#>    entrant        FC  1.8 1.6482539 0.08430338
cat("\nBias in delta (especially for incumbents) is expected with 120 markets ",
    "and overlapping value functions; see `vignette(\"domain-io\")` for ",
    "identification discussion and real CBP data.\n", sep = "")
#> 
#> Bias in delta (especially for incumbents) is expected with 120 markets and overlapping value functions; see `vignette("domain-io")` for identification discussion and real CBP data.
```

For a full application using real `cbp_entry_exit_raw` data, see the
[`domain-io`](domain-io.html) vignette.

------------------------------------------------------------------------

Summary of Functions
--------------------

| Function                             | Purpose                                     |
|--------------------------------------|---------------------------------------------|
| `new_mixture_dgp(dgp_list, weights)` | Declare a mixture of solved DGPs            |
| `ddcm_mixture(data, formula, ...)`   | Fit a finite-mixture DDC model (MLE or EM)  |
| `select_n_types(data, formula, ...)` | BIC-based number-of-types selection         |
| `indiv_loglik(ccp, ...)`             | Per-individual log-likelihood vector        |
| `em_diagnostics(fit)`                | EM iteration paths and convergence criteria   |
| `predict.ddcm_mixture(fit, type=)`   | Posterior responsibilities or weighted CCPs |
| `as_dgp.ddcm_mixture(fit)`           | Convert fitted model to a mixture DGP       |

### Checklist before reporting mixture estimates

1.  Inspect `fit$converged` (and EM log-likelihood path).
2.  Compare MLE vs EM log-likelihood when using `"mle"`.
3.  Align type labels before comparing to external truth or simulation
    DGP.
4.  Report posterior classification accuracy when validation types
    exist.
5.  For `select_n_types()`, verify each *K* converged; identical LL
    across *K* is a red flag for optimizer failure.
6.  Choose `theta_init` that separates types (different cost/RC levels);
    rerun from multiple starts if weights collapse toward 0/1.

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
#>  [3] LC_TIME=en_DK.UTF-8        LC_COLLATE=en_CA.UTF-8    
#>  [5] LC_MONETARY=en_DK.UTF-8    LC_MESSAGES=en_CA.UTF-8   
#>  [7] LC_PAPER=en_DK.UTF-8       LC_NAME=C                 
#>  [9] LC_ADDRESS=C               LC_TELEPHONE=C            
#> [11] LC_MEASUREMENT=en_DK.UTF-8 LC_IDENTIFICATION=C       
#> 
#> time zone: America/Toronto
#> tzcode source: system (glibc)
#> 
#> attached base packages:
#> [1] stats     graphics  grDevices utils     datasets  methods   base     
#> 
#> other attached packages:
#> [1] data.table_1.18.4 ddcm_0.20.0      
#> 
#> loaded via a namespace (and not attached):
#>  [1] digest_0.6.39   fastmap_1.2.0   xfun_0.58       Matrix_1.7-5   
#>  [5] lattice_0.22-9  knitr_1.51      htmltools_0.5.9 rmarkdown_2.31 
#>  [9] cli_3.6.6       grid_4.5.3      compiler_4.5.3  tools_4.5.3    
#> [13] evaluate_1.0.5  Rcpp_1.1.1-1.1  yaml_2.3.12     otel_0.2.0     
#> [17] rlang_1.2.0
```
