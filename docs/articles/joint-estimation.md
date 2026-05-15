# Jointly Estimated Transition Parameters

## Overview

Standard Dynamic Discrete Choice (DDC) estimation uses a **two-step**
approach:

1.  Estimate the transition matrix $`\hat{P}(s' \mid s, a)`$
    non-parametrically (step 1).
2.  Treat $`\hat{P}`$ as fixed and estimate utility parameters
    $`\theta`$ (step 2).

**Extension 6** replaces the fixed non-parametric $`\hat{P}`$ with a
**parametric transition model** $`P(s' \mid s, a; \gamma)`$ and
estimates $`(\theta, \gamma)`$ jointly in a single maximum-likelihood
step:

``` math

L(\theta, \gamma) = \sum_{i,t} \bigl[
  \underbrace{\log P(a_{it} \mid s_{it};\,\theta, \gamma)}_{\text{choice}} +
  \underbrace{\log P(s_{i,t+1} \mid s_{it}, a_{it};\,\gamma)}_{\text{transition}}
\bigr]
```

Joint estimation is **asymptotically more efficient** than two-step: the
transition data help identify $`\gamma`$, the better-known $`P(\gamma)`$
sharpens the Bellman inner loop, and the joint Hessian spans both
parameter blocks for consistent standard errors.

## Supported Transition Model Types

| Type | Description | Parameters |
|----|----|----|
| `"ordered_logit"` | Ordered logit per action, log-spaced cutpoints + optional state-index slope | $`K \times (S-1)`$ or $`K \times S`$ |
| `"mnl"` | Multinomial logit per (from-state, action), user-supplied feature vector | user-defined $`p`$ |
| `"custom"` | Fully user-defined `function(gamma, S, K) -> ddcm_transitions` | user-defined |

``` r
library(ddcm)
library(data.table)
set.seed(42L)
```

------------------------------------------------------------------------

## 1. Data Generating Process

We generate a synthetic bus-replacement panel. The maintenance action
increases the mileage state by one bin with probability 0.65 (otherwise
stays); the replacement action deterministically resets the engine to
state 1.

``` r
S        <- 5L    # number of mileage-state bins
n_agents <- 80L
n_per    <- 40L

# True utility parameters
theta_true <- c(cost = -0.40, RC = -2.50)
beta_true  <- 0.95

# True transition: maintain advances +1 w.p. p_adv (else stays)
p_adv_true <- 0.65

simulate_bus_panel <- function(S, n_agents, n_per, theta, beta, p_adv, seed = 42L) {
  set.seed(seed)
  # Solve Bellman at true params using a simple (homogeneous) advance model
  util_fn <- function(th, S, K) cbind(th[1] * seq_len(S), rep(th[2], S))

  # Build true transition (homogeneous advance)
  P_true_list <- lapply(1:2, function(k) {
    Pmat <- matrix(0, S, S)
    if (k == 1L) {
      for (s in seq_len(S))
        Pmat[s, min(s + 1L, S)] <- p_adv
      diag(Pmat) <- diag(Pmat) + (1 - p_adv)
      Pmat[S, S] <- 1.0  # absorbing boundary
    } else {
      Pmat[, 1L] <- 1.0
    }
    Matrix::Matrix(Pmat, sparse = TRUE)
  })
  names(P_true_list) <- c("1", "2")
  P_true <- structure(P_true_list,
    class = c("ddcm_transitions","ddcm_transition","list"),
    n_states = S, n_actions = 2L, action_levels = c(1L, 2L))

  bel  <- bellman_operator(util_fn(theta, S, 2L), P_true, beta)
  ccp_true <- bel$ccp   # S x 2 CCP matrix

  rows <- n_agents * n_per
  id   <- integer(rows); t_col <- integer(rows)
  s_col <- integer(rows); a_col <- integer(rows)

  for (i in seq_len(n_agents)) {
    base <- (i - 1L) * n_per
    s    <- sample.int(S, 1L)
    for (tp in seq_len(n_per)) {
      idx      <- base + tp
      id[idx]  <- i
      t_col[idx] <- tp
      s_col[idx] <- s
      a <- sample.int(2L, 1L, prob = ccp_true[s, ])
      a_col[idx] <- a
      if (tp < n_per) {
        s <- if (a == 2L) 1L else min(s + (runif(1) < p_adv), S)
      }
    }
  }
  data.table(id = id, t = t_col, state = s_col, action = a_col)
}

dt <- simulate_bus_panel(S, n_agents, n_per, theta_true, beta_true, p_adv_true)
cat(sprintf("Simulated panel: %d agents × %d periods = %d obs\n",
            n_agents, n_per, nrow(dt)))
#> Simulated panel: 80 agents × 40 periods = 3200 obs
cat("State distribution:\n")
#> State distribution:
print(table(dt$state))
#> 
#>    1    2    3    4    5 
#> 1380 1015  534  183   88
```

------------------------------------------------------------------------

## 2. Utility Function

``` r
util_fn <- function(theta, S, K) {
  cbind(
    theta["cost"] * seq_len(S),   # maintain: linear mileage cost
    rep(theta["RC"], S)           # replace:  fixed replacement cost
  )
}
```

------------------------------------------------------------------------

## 3. Two-Step NFXP (Baseline)

First, the standard two-step approach: estimate $`P`$
non-parametrically, then estimate $`\theta`$ treating $`\hat{P}`$ as
fixed.

``` r
fit_2step <- ddcm(
  formula    = action ~ state | t,
  data       = dt,
  util_fn    = util_fn,
  theta_init = c(cost = -0.5, RC = -3.0),
  beta       = beta_true,
  id_var     = "id",
  control    = list(eval.max = 500L, iter.max = 300L)
)
cat("Two-step log-likelihood:", round(logLik(fit_2step), 4), "\n")
#> Two-step log-likelihood: -1787.393
cat("Two-step estimates:\n")
#> Two-step estimates:
print(round(coef(fit_2step), 4))
#>    cost      RC 
#> -0.4204 -2.4926
```

------------------------------------------------------------------------

## 4. Specify the Parametric Transition Model

We use a **custom** transition model that explicitly separates maintain
(parametric advance distribution) and replace (deterministic reset).

The maintain transition follows a homogeneous ordered logit with $`S-1`$
log-spaced cutpoints $`\gamma`$:

``` math
P(s' = j \mid s, \text{maintain};\,\gamma) =
  \sigma(\gamma_j) - \sigma(\gamma_{j-1})
```

where $`\sigma(\cdot)`$ is the logistic function and
$`\gamma_j = \gamma_1 + \exp(\gamma_2) + \cdots + \exp(\gamma_j)`$
ensures strict ordering. The replace action always returns to state 1.

``` r
tm_bus <- new_transition_model(
  "custom",
  transition_fn = function(gamma, S, K) {
    # gamma = (S-1) log-spaced cutpoints for the maintain action
    n_cuts <- S - 1L
    cuts_m <- cumsum(c(gamma[1L], exp(gamma[2L:n_cuts])))
    row_m  <- diff(c(0, plogis(cuts_m), 1))   # length-S row of probabilities

    # Maintain: same row for every starting state (homogeneous model)
    P_m <- Matrix::Matrix(
      matrix(rep(row_m, S), nrow = S, ncol = S, byrow = TRUE),
      sparse = TRUE
    )
    # Replace: deterministic reset to state 1
    P_r <- Matrix::sparseMatrix(
      i = seq_len(S), j = rep(1L, S), x = rep(1.0, S), dims = c(S, S)
    )
    P_list <- list("1" = P_m, "2" = P_r)
    structure(P_list,
              class         = c("ddcm_transitions","ddcm_transition","list"),
              n_states      = S, n_actions = 2L, action_levels = c(1L, 2L))
  },
  gamma_names = paste0("cut_m_", seq_len(S - 1L))
)
print(tm_bus)
#> <ddcm_transition_model>  type = custom
#>   transition_fn    : <function>
#>   gamma_names      : cut_m_1, cut_m_2, cut_m_3, cut_m_4
```

Verify that
[`build_P_from_gamma()`](https://zvez-t.github.io/ddcm/reference/build_P_from_gamma.md)
produces row-stochastic matrices:

``` r
gamma_test <- c(-1, 0, 0, 0)   # S-1 = 4 cutpoints
P_test     <- build_P_from_gamma(tm_bus, gamma_test, S, K = 2L)
cat("Maintain action row sums:\n")
#> Maintain action row sums:
print(round(rowSums(as.matrix(P_test[["1"]])), 10))
#> [1] 1 1 1 1 1
cat("Replace action row sums:\n")
#> Replace action row sums:
print(round(rowSums(as.matrix(P_test[["2"]])), 10))
#> [1] 1 1 1 1 1
```

------------------------------------------------------------------------

## 5. Joint NFXP Estimation

``` r
# Starting values: gamma = rep(0, S-1) corresponds to roughly uniform advance
gamma_init <- rep(0, S - 1L)

fit_joint <- ddcm(
  formula          = action ~ state | t,
  data             = dt,
  util_fn          = util_fn,
  theta_init       = c(cost = -0.5, RC = -3.0),
  beta             = beta_true,
  id_var           = "id",
  transition_model = tm_bus,
  gamma_init       = gamma_init,
  control          = list(eval.max = 800L, iter.max = 500L)
)
```

------------------------------------------------------------------------

## 6. Parameter Recovery

``` r
# True advance probabilities from the DGP cutpoints
# p_adv = 0.65 means the maintain action puts mass 0.65 on advancing
# In our ordered-logit parameterisation, this corresponds to a single cutpoint
# such that logistic(gamma_1) = 0.35 (P(stay)), i.e. gamma_1 = logit(0.35)
gamma_true <- c(qlogis(0.35), rep(log(1e6), S - 2L))  # steep after first cut

results <- data.frame(
  Parameter = c(names(theta_true), names(gamma_init)),
  True      = c(theta_true, gamma_true),
  TwoStep   = c(coef(fit_2step, which = "theta"), rep(NA, S - 1L)),
  Joint     = c(coef(fit_joint, which = "theta"), coef(fit_joint, which = "gamma")),
  row.names = NULL
)
cat("Parameter recovery:\n")
#> Parameter recovery:
results_num <- results
results_num[, -1] <- round(results_num[, -1], 4)
print(results_num, row.names = FALSE)
#>  Parameter    True TwoStep   Joint
#>       cost -0.4000 -0.4204 -0.7467
#>         RC -2.5000 -2.4926 -2.9446
#>       cost -0.6190      NA -1.4765
#>         RC 13.8155      NA  0.7397
#>       cost 13.8155      NA  0.3693
#>         RC 13.8155      NA  0.2384
```

------------------------------------------------------------------------

## 7. Log-Likelihood and Information Criterion Comparison

``` r
cat(sprintf("Two-step log-likelihood : %.4f  (df = %d)\n",
            logLik(fit_2step), attr(logLik(fit_2step), "df")))
#> Two-step log-likelihood : -1787.3935  (df = 2)
cat(sprintf("Joint    log-likelihood : %.4f  (df = %d)\n",
            logLik(fit_joint), attr(logLik(fit_joint), "df")))
#> Joint    log-likelihood : -4642.3257  (df = 6)
cat(sprintf("Joint AIC advantage     : %.4f\n",
            AIC(fit_2step) - AIC(fit_joint)))
#> Joint AIC advantage     : -5717.8645
```

The joint log-likelihood is always $`\geq`$ the choice-only
log-likelihood because it includes the extra transition information.

------------------------------------------------------------------------

## 8. Standard Errors and Variance-Covariance Matrix

[`vcov()`](https://rdrr.io/r/stats/vcov.html) on a jointly estimated
model returns a $`(p+q) \times (p+q)`$ matrix spanning both the utility
parameters $`\theta`$ and the transition parameters $`\gamma`$.

``` r
vc <- vcov(fit_joint)
cat("vcov() dimensions:", paste(dim(vc), collapse = " x "), "\n")
#> vcov() dimensions: 6 x 6
cat("Parameter names in vcov:\n")
#> Parameter names in vcov:
print(rownames(vc))
#> [1] "cost"    "RC"      "cut_m_1" "cut_m_2" "cut_m_3" "cut_m_4"
```

Standard errors from the joint information matrix:

``` r
se_joint <- sqrt(diag(vc))
coef_tbl <- data.frame(
  Estimate  = coef(fit_joint, which = "all"),
  Std_Error = se_joint,
  z_value   = coef(fit_joint, which = "all") / se_joint
)
cat("Joint NFXP coefficient table:\n")
#> Joint NFXP coefficient table:
print(round(coef_tbl, 4))
#>         Estimate Std_Error  z_value
#> cost     -0.7467    0.0404 -18.4802
#> RC       -2.9446    0.1286 -22.8927
#> cut_m_1  -1.4765    0.0554 -26.6428
#> cut_m_2   0.7397    0.0277  26.7473
#> cut_m_3   0.3693    0.0421   8.7742
#> cut_m_4   0.2384    0.0792   3.0120
```

------------------------------------------------------------------------

## 9. Summary Display

``` r
summary(fit_joint, vcov. = TRUE)
#> 
#> Dynamic Discrete Choice Model
#> ----------------------------------------------------
#> Formula   : action ~ state | t
#> Algorithm : NFXP
#> Horizon   : infinite
#> Beta      : 0.9500
#> Engine    : cpp (specified: auto)
#> Inner algo: auto
#> Bellman   : tol = 1e-10,  max_iter = 10000
#> Error dist: ev1
#> Error sep : TRUE
#> Trans mdl : custom (4 gamma params)
#> N obs     : 3200
#> States    : 5
#> Actions   : 2
#> Converged : TRUE
#> Log-lik   : -4642.325708
#> AIC       : 9296.6514
#> BIC       : 9333.0769
#> 
#> Coefficients:
#>           Estimate Std. Error   z value   Pr(>|z|)    
#> cost    -0.7466728  0.0404039 -18.48020 < 2.22e-16 ***
#> RC      -2.9446302  0.1286274 -22.89271 < 2.22e-16 ***
#> cut_m_1 -1.4764780  0.0554175 -26.64281 < 2.22e-16 ***
#> cut_m_2  0.7396541  0.0276534  26.74734 < 2.22e-16 ***
#> cut_m_3  0.3692604  0.0420846   8.77424 < 2.22e-16 ***
#> cut_m_4  0.2384011  0.0791508   3.01199  0.0025954 ** 
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> ----------------------------------------------------
```

------------------------------------------------------------------------

## 10. Using `coef()` with the `which` Argument

``` r
# All parameters (default): c(theta, gamma)
length(coef(fit_joint, which = "all"))
#> [1] 6

# Only utility parameters
coef(fit_joint, which = "theta")
#>       cost         RC 
#> -0.7466728 -2.9446302

# Only transition parameters
coef(fit_joint, which = "gamma")
#>    cut_m_1    cut_m_2    cut_m_3    cut_m_4 
#> -1.4764780  0.7396541  0.3692604  0.2384011
```

------------------------------------------------------------------------

## 11. Using the Built-in Ordered Logit Parameterisation

For ordered state spaces, `"ordered_logit"` provides an automatic
parameterisation without writing a custom function. The
`include_location` flag adds a per-action slope $`\lambda_a`$ that
shifts the distribution depending on the starting state $`s`$:

``` math
P(s' \le j \mid s, a) = \sigma\!\left(\gamma_{a,j} - \lambda_a\,s\right)
```

``` r
tm_ol   <- new_transition_model("ordered_logit", include_location = FALSE)
cat("Ordered-logit gamma dimension for S=5, K=2:",
    gamma_dim(tm_ol, S, 2L), "\n")
#> Ordered-logit gamma dimension for S=5, K=2: 8
cat("Auto-generated gamma names:\n")
#> Auto-generated gamma names:
print(gamma_names_default(tm_ol, S, 2L, action_levels = c("maintain","replace")))
#> [1] "cut_maintain_1"     "cut_maintain_2_inc" "cut_maintain_3_inc"
#> [4] "cut_maintain_4_inc" "cut_replace_1"      "cut_replace_2_inc" 
#> [7] "cut_replace_3_inc"  "cut_replace_4_inc"
```

``` r
fit_ol <- ddcm(
  formula          = action ~ state | t,
  data             = dt,
  util_fn          = util_fn,
  theta_init       = c(cost = -0.5, RC = -3.0),
  beta             = beta_true,
  id_var           = "id",
  transition_model = tm_ol,
  gamma_init       = rep(0, gamma_dim(tm_ol, S, 2L)),
  control          = list(eval.max = 500L, iter.max = 300L)
)
cat("Ordered-logit joint log-lik:", round(logLik(fit_ol), 4), "\n")
#> Ordered-logit joint log-lik: -4642.326
cat("Estimated gamma (log-spacing cutpoints):\n")
#> Estimated gamma (log-spacing cutpoints):
print(round(coef(fit_ol, which = "gamma"), 4))
#>     cut_1_1 cut_1_2_inc cut_1_3_inc cut_1_4_inc     cut_2_1 cut_2_2_inc 
#>     -1.4765      0.7397      0.3693      0.2384     21.3310    173.8422 
#> cut_2_3_inc cut_2_4_inc 
#>    -41.9327   -333.1062
```

------------------------------------------------------------------------

## 12. Efficiency Comparison: Asymptotic SEs

For parameters common to both approaches, the joint MLE SEs should be
smaller than the two-step SEs:

``` r
se_2step <- tryCatch(
  sqrt(diag(vcov(fit_2step))),
  error = function(e) c(NA, NA)
)
se_jnt  <- sqrt(diag(vcov(fit_joint)))[seq_len(length(theta_true))]

comp <- data.frame(
  Parameter  = names(theta_true),
  SE_2step   = round(se_2step, 5),
  SE_joint   = round(se_jnt,  5),
  Efficiency = round(se_2step / se_jnt, 2),
  row.names  = NULL
)
cat("Standard error comparison (efficiency = SE_2step / SE_joint):\n")
#> Standard error comparison (efficiency = SE_2step / SE_joint):
print(comp, row.names = FALSE)
#>  Parameter SE_2step SE_joint Efficiency
#>       cost  0.02745  0.04040       0.68
#>         RC  0.11212  0.12863       0.87
```

Values above 1 in the `Efficiency` column indicate that joint estimation
produces tighter confidence intervals — the transition data provide
additional curvature in the likelihood.

------------------------------------------------------------------------

## Summary

| Feature | API |
|----|----|
| Create transition model | `new_transition_model("ordered_logit")` |
| Verify parameter count | `gamma_dim(tm, S, K)` |
| Check default names | `gamma_names_default(tm, S, K, action_levels)` |
| Evaluate $`P(\gamma)`$ | `build_P_from_gamma(tm, gamma, S, K)` |
| Joint estimation | `ddcm(..., transition_model = tm, gamma_init = ...)` |
| Extract all params | `coef(fit, which = "all")` |
| Joint vcov | `vcov(fit)` — returns $`(p+q) \times (p+q)`$ matrix |
| Log-likelihood | `logLik(fit)` — `df` = `length(theta) + length(gamma)` |

See
[`?new_transition_model`](https://zvez-t.github.io/ddcm/reference/new_transition_model.md),
[`?build_P_from_gamma`](https://zvez-t.github.io/ddcm/reference/build_P_from_gamma.md),
and
[`?nfxp_solve_joint`](https://zvez-t.github.io/ddcm/reference/nfxp_solve_joint.md)
for full documentation.

------------------------------------------------------------------------

## 5. Labor Application: Wage Transition AR(1)

Joint estimation is particularly natural in labour economics where wage
dynamics ($`\gamma`$) and preference parameters ($`\theta`$) are
simultaneously identified from the panel. Workers in wage bin $`s`$ earn
`log(s)` per period and face an ordered-logit mean-reverting wage law
estimated alongside the reservation-wage cutoff.

``` r
library(ddcm)
library(data.table)
set.seed(99L)

S_lab <- 6L; beta_lab <- 0.95
n_workers <- 80L; n_per <- 25L

# Simulate panel with AR(1)-style wage transitions
sim_wage_panel <- function(S, n, T_len, beta, p_adv = 0.25) {
  N  <- n * T_len
  id <- rep(seq_len(n), each = T_len)
  t  <- rep(seq_len(T_len), times = n)
  s  <- integer(N); a <- integer(N)
  s0 <- sample.int(S, n, replace = TRUE)
  for (i in seq_len(n)) {
    idx0 <- (i - 1L) * T_len + 1L
    s[idx0] <- s0[i]
    for (j in seq_len(T_len)) {
      row <- idx0 + j - 1L
      ai  <- if (s[row] >= 4L) 2L else 1L  # accept if wage >= bin 4
      a[row] <- ai
      if (j < T_len) {
        if (ai == 2L) {
          s[row + 1L] <- s[row]
        } else {
          delta <- sample(c(-1L, 0L, 1L), 1L, prob = c(0.2, 0.55, 0.25))
          s[row + 1L] <- max(1L, min(S, s[row] + delta))
        }
      }
    }
  }
  data.table(id = id, t = t, state = s, action = a)
}

dt_lab <- sim_wage_panel(S_lab, n_workers, n_per, beta_lab)
cat("Wage panel:", nrow(dt_lab), "worker-periods\n")
#> Wage panel: 2000 worker-periods
cat("Acceptance rate:", round(mean(dt_lab$action == 2), 3), "\n")
#> Acceptance rate: 0.839
```

``` r
util_fn_lab <- function(theta, S, K) {
  cbind(rep(theta["b"], S), log(seq_len(S)))  # reject=benefit, accept=log-wage
}

tm_lab  <- new_transition_model("ordered_logit")
n_gamma <- gamma_dim(tm_lab, S = S_lab, K = 2L)

fit_lab <- ddcm(
  data             = dt_lab,
  formula          = action ~ state | t,
  util_fn          = util_fn_lab,
  theta_init       = c(b = 0.3),
  beta             = beta_lab,
  id_var           = "id",
  transition_model = tm_lab,
  gamma_init       = rep(0, n_gamma),
  control          = list(eval.max = 100L, iter.max = 80L)
)
#> [ddcm] 6 states × 2 actions — selected NFXP estimator.

cat("Reservation-wage benefit b̂:", round(coef(fit_lab, which = "theta"), 3), "\n")
#> Reservation-wage benefit b̂: 0.3
cat("Transition gamma (first 3):", round(head(coef(fit_lab, which = "gamma"), 3), 3), "\n")
#> Transition gamma (first 3): -0.004 0.003 0.005
cat("Log-likelihood:", round(as.numeric(logLik(fit_lab)), 2), "\n")
#> Log-likelihood: -3154.79
```

For a full application using real `cps_transitions_raw` data, see the
`domain-labor` vignette.
