# Beyond Logit: Probit and GEV Error Distributions

## Introduction

The standard DDC literature (Rust 1987, Hotz & Miller 1993) assumes that
private-information shocks follow the **Type I Extreme Value (logit)**
distribution. The logit assumption is attractive because it yields an
analytic **Emax** function (the social surplus / log-sum formula) and
closed-form conditional choice probabilities (CCPs).

However, the logit distribution imposes **Independence of Irrelevant
Alternatives (IIA)**, which may be implausible in applications with many
alternatives or strong substitution patterns. The `ddcm` package (v ≥
0.8.0) lifts this restriction through the `error_dist` argument,
supporting:

| `error_dist`      | Distribution                    | Emax formula         |
|-------------------|---------------------------------|----------------------|
| `"ev1"` (default) | Type I Extreme Value (logit)    | Analytic log-sum-exp |
| `"normal"`        | i.i.d. Normal (probit)          | Monte Carlo          |
| `"gev"`           | Generalised Extreme Value (GEV) | Analytic closed-form |
| `"custom"`        | User-supplied functions         | User-defined         |

This vignette demonstrates each distribution on a small synthetic
bus-engine replacement problem and shows how the choice of error
distribution affects identification and fit.

``` r
library(ddcm)
library(data.table)
```

------------------------------------------------------------------------

## A mini bus-replacement problem

We generate a small synthetic dataset with **5 mileage states** and **2
actions** (maintain = 1, replace = 2).

``` r
set.seed(2025)
S <- 5L; n_bus <- 60L; n_t <- 25L
n  <- n_bus * n_t

id    <- rep(seq_len(n_bus), each = n_t)
t_var <- rep(seq_len(n_t), times = n_bus)
state <- integer(n)
choice <- integer(n)

s <- sample.int(S, n_bus, replace = TRUE)
for (tt in seq_len(n_t)) {
  idx         <- (tt - 1L) * n_bus + seq_len(n_bus)
  state[idx]  <- s
  ch          <- ifelse(runif(n_bus) < pmin(s / S, 0.85), 2L, 1L)
  choice[idx] <- ch
  s           <- ifelse(ch == 2L, 1L, pmin(s + 1L, S))
}

dt <- data.table(bus_id = id, t = t_var, mileage_bin = state, choice = choice)
head(dt)
#>    bus_id     t mileage_bin choice
#>     <int> <int>       <int>  <int>
#> 1:      1     1           5      2
#> 2:      1     2           4      2
#> 3:      1     3           4      1
#> 4:      1     4           2      1
#> 5:      1     5           1      1
#> 6:      1     6           3      1
```

The utility function has two parameters: a mileage running cost `cost`
(\< 0) and a replacement cost `RC` (\< 0).

``` r
util_fn <- function(theta, S, K) {
  cbind(
    theta[1] * seq_len(S),          # maintain: linear mileage cost
    rep(theta[1] + theta[2], S)     # replace: running cost + RC
  )
}
```

------------------------------------------------------------------------

## Default: Type I Extreme Value (logit)

The standard [`ddcm()`](https://zvez-t.github.io/ddcm/reference/ddcm.md)
call uses `error_dist = "ev1"` (the default). All computations are
analytic and can run on the compiled C++ path.

``` r
fit_ev1 <- ddcm(
  formula    = choice ~ mileage_bin | t,
  data       = dt,
  util_fn    = util_fn,
  theta_init = c(cost = -0.05, RC = -1.0),
  beta       = 0.9,
  id_var     = "bus_id",
  algorithm  = "nfxp",
  control    = list(eval.max = 300L, iter.max = 200L)
)
print(fit_ev1)
#> <ddcm> Dynamic Discrete Choice Model
#>   Formula   : choice ~ mileage_bin | t
#>   Algorithm : NFXP
#>   Horizon   : infinite
#>   Beta      : 0.9000
#>   Engine    : cpp (specified: auto)
#>   Inner algo: auto
#>   Error dist: ev1
#>   Error sep : TRUE
#>   States    : 5
#>   N obs     : 1500
#>   Converged : TRUE
#>   Log-lik   : -885.8152
#>   Parameters:
#>     cost                  -0.906215
#>     RC                    -1.346564
```

------------------------------------------------------------------------

## Probit (Normal errors)

Switch to `error_dist = "normal"` to use i.i.d. Normal
private-information shocks (the **probit** DDC model). The Emax function
is estimated via **Monte Carlo simulation** with antithetic variates.

``` r
fit_norm <- ddcm(
  formula    = choice ~ mileage_bin | t,
  data       = dt,
  util_fn    = util_fn,
  theta_init = c(cost = -0.05, RC = -1.0),
  beta       = 0.9,
  id_var     = "bus_id",
  algorithm  = "nfxp",
  error_dist = "normal",
  control    = list(eval.max = 300L, iter.max = 200L)
)
print(fit_norm)
#> <ddcm> Dynamic Discrete Choice Model
#>   Formula   : choice ~ mileage_bin | t
#>   Algorithm : NFXP
#>   Horizon   : infinite
#>   Beta      : 0.9000
#>   Engine    : cpp (specified: auto)
#>   Inner algo: auto
#>   Error dist: normal
#>   Error sep : TRUE
#>   States    : 5
#>   N obs     : 1500
#>   Converged : TRUE
#>   Log-lik   : -1092.6988
#>   Parameters:
#>     cost                  -0.050000
#>     RC                    -1.000000
```

Note that `error_dist` is stored in the fitted object:

``` r
fit_norm$error_dist
#> [1] "normal"
```

### Controlling MC precision

Use
[`make_error_dist()`](https://zvez-t.github.io/ddcm/reference/make_error_dist.md)
to set the number of Monte Carlo draws `R` and the noise standard
deviation `sigma`:

``` r
ed_norm <- make_error_dist("normal", sigma = 1.0, R = 1000L, seed = 99L)
print(ed_norm)
#> <ddcm_error_dist>
#>   Type  : normal
#>   Sigma : 1.0000
#>   R     : 1000
#>   Seed  : 99
```

Passing `ed_norm` to
[`ddcm()`](https://zvez-t.github.io/ddcm/reference/ddcm.md) gives
identical behaviour but with 1 000 draws and a different seed.

------------------------------------------------------------------------

## Generalised Extreme Value (GEV / nested logit)

The GEV family is parameterised by a nest-correlation `lambda ∈ (0, 1]`.
At `lambda = 1` it recovers the standard logit; smaller `lambda`
increases within-nest correlation and relaxes IIA.

The **Emax** formula for a single-nest GEV is:

``` math
\text{Emax}(s) = \lambda \log \sum_{a=1}^K \exp\!\left(\frac{v(s,a)}{\lambda}\right) + \gamma
```

where $`\gamma \approx 0.5772`$ is the Euler–Mascheroni constant.

``` r
ed_gev <- make_error_dist("gev", lambda = 0.7)
print(ed_gev)
#> <ddcm_error_dist>
#>   Type  : gev
#>   Lambda: 0.7000

fit_gev <- ddcm(
  formula    = choice ~ mileage_bin | t,
  data       = dt,
  util_fn    = util_fn,
  theta_init = c(cost = -0.05, RC = -1.0),
  beta       = 0.9,
  id_var     = "bus_id",
  algorithm  = "nfxp",
  error_dist = ed_gev,
  control    = list(eval.max = 300L, iter.max = 200L)
)
print(fit_gev)
#> <ddcm> Dynamic Discrete Choice Model
#>   Formula   : choice ~ mileage_bin | t
#>   Algorithm : NFXP
#>   Horizon   : infinite
#>   Beta      : 0.9000
#>   Engine    : cpp (specified: auto)
#>   Inner algo: auto
#>   Error dist: gev
#>   Error sep : TRUE
#>   States    : 5
#>   N obs     : 1500
#>   Converged : TRUE
#>   Log-lik   : -885.8152
#>   Parameters:
#>     cost                  -0.634352
#>     RC                    -0.942598
```

#### Verifying lambda = 1 recovers logit

``` r
ed_gev1 <- make_error_dist("gev", lambda = 1.0)
v_test   <- matrix(c(0.5, -0.3, 1.2, 0.8), nrow = 2)

ev1_emax <- emax_fn(v_test, "ev1")
gev1_emax <- emax_fn(v_test, ed_gev1)
all.equal(ev1_emax, gev1_emax)
#> [1] TRUE
```

------------------------------------------------------------------------

## Custom error distribution

Advanced users can supply any pair of functions for Emax and CCPs via
`make_error_dist("custom", ...)`. For illustration, here is a **Gumbel
scale mixture** that widens the tails relative to EV1:

``` r
# Double-EV1: sigma = 1.5 scale factor applied before log-sum-exp
scale_emax <- function(v, sigma = 1.5, ...) {
  v_scaled <- v / sigma
  rm  <- apply(v_scaled, 1L, max)
  sigma * (log(rowSums(exp(v_scaled - rm))) + rm) + 0.5772156649015329
}
scale_ccp <- function(v, sigma = 1.5, ...) {
  v_scaled <- v / sigma
  rm  <- apply(v_scaled, 1L, max)
  ev  <- exp(v_scaled - rm)
  ev / rowSums(ev)
}

ed_custom <- make_error_dist("custom",
                              emax_fn = scale_emax,
                              ccp_fn  = scale_ccp)
print(ed_custom)
#> <ddcm_error_dist>
#>   Type  : custom
```

``` r
fit_custom <- ddcm(
  formula    = choice ~ mileage_bin | t,
  data       = dt,
  util_fn    = util_fn,
  theta_init = c(cost = -0.05, RC = -1.0),
  beta       = 0.9,
  id_var     = "bus_id",
  algorithm  = "nfxp",
  error_dist = ed_custom,
  control    = list(eval.max = 300L, iter.max = 200L)
)
coef(fit_custom)
#>      cost        RC 
#> -1.359323 -2.019850
```

------------------------------------------------------------------------

## Comparing estimates across error distributions

``` r
results <- data.frame(
  model   = c("EV1 (logit)", "Normal (probit)", "GEV λ=0.7", "Custom (σ=1.5)"),
  cost    = c(coef(fit_ev1)["cost"], coef(fit_norm)["cost"],
              coef(fit_gev)["cost"],  coef(fit_custom)["cost"]),
  RC      = c(coef(fit_ev1)["RC"],   coef(fit_norm)["RC"],
              coef(fit_gev)["RC"],    coef(fit_custom)["RC"]),
  loglik  = c(fit_ev1$loglik, fit_norm$loglik, fit_gev$loglik, fit_custom$loglik)
)
results
#>             model       cost         RC     loglik
#> 1     EV1 (logit) -0.9062147 -1.3465641  -885.8152
#> 2 Normal (probit) -0.0500000 -1.0000000 -1092.6988
#> 3       GEV λ=0.7 -0.6343518 -0.9425975  -885.8152
#> 4  Custom (σ=1.5) -1.3593232 -2.0198497  -885.8152
```

The point estimates differ across distributions because each implies a
different **error scale normalisation**. Researchers should either fix
the scale (e.g. `sigma = 1` for normal, `lambda = 1` for GEV) or impose
an identifying restriction if comparing parameter magnitudes across
specifications.

------------------------------------------------------------------------

## CCP estimator — EV1 only

The Hotz-Miller CCP / NPL estimator inverts the logit formula to back
out the value function non-parametrically. This inversion is
**EV1-specific**; `ddcm` raises an informative error for other
distributions:

``` r
ddcm(
  formula    = choice ~ mileage_bin | t,
  data       = dt,
  util_fn    = util_fn,
  theta_init = c(cost = -0.05, RC = -1.0),
  beta       = 0.9,
  id_var     = "bus_id",
  algorithm  = "ccp",
  error_dist = "normal"
)
#> Error:
#> ! The CCP estimator (Hotz-Miller / NPL) requires Type I EV (logit)
```

------------------------------------------------------------------------

## Summary

The `error_dist` argument gives full control over the
private-information shock distribution with a single change at the
[`ddcm()`](https://zvez-t.github.io/ddcm/reference/ddcm.md) level. All
solver paths (NFXP infinite- and finite-horizon) thread the distribution
through every Bellman iteration automatically.

| Concern | Recommendation |
|----|----|
| Fastest estimation | Keep `error_dist = "ev1"` (C++ path) |
| Relaxing IIA with K = 2 | `make_error_dist("gev", lambda = 0.7)` |
| Probit for comparability | `make_error_dist("normal", R = 1000L)` |
| Fully custom shocks | `make_error_dist("custom", emax_fn = ..., ccp_fn = ...)` |

For the theoretical foundations see: - Rust, J. (1987). *Optimal
replacement of GMC bus engines*. Econometrica. - McFadden, D. (1978).
*Modelling the choice of residential location*. Transport Decision
Making. - Geweke, J. & Keane, M. (2001). *Computationally intensive
methods for integration in econometrics*. Handbook of Econometrics.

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
#>  [1] vctrs_0.7.3       cli_3.6.6         knitr_1.51        rlang_1.2.0      
#>  [5] xfun_0.57         otel_0.2.0        textshaping_1.0.5 jsonlite_2.0.0   
#>  [9] glue_1.8.1        htmltools_0.5.9   ragg_1.5.2        sass_0.4.10      
#> [13] rmarkdown_2.31    grid_4.5.3        evaluate_1.0.5    jquerylib_0.1.4  
#> [17] fastmap_1.2.0     yaml_2.3.12       lifecycle_1.0.5   compiler_4.5.3   
#> [21] fs_2.1.0          htmlwidgets_1.6.4 Rcpp_1.1.1-1.1    rstudioapi_0.18.0
#> [25] lattice_0.22-9    systemfonts_1.3.2 digest_0.6.39     R6_2.6.1         
#> [29] pillar_1.11.1     Matrix_1.7-5      bslib_0.10.0      tools_4.5.3      
#> [33] pkgdown_2.2.0     cachem_1.1.0      desc_1.4.3
```
