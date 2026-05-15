# Bayesian Estimation of Dynamic Discrete Choice Models

## Introduction

The `ddcm` package provides Bayesian estimation of dynamic discrete
choice (DDC) models via the
[`ddcm_bayes()`](https://zvez-t.github.io/ddcm/reference/ddcm_bayes.md)
function (Extension 8). Two methods are available:

| Method            | Algorithm                          | Dependencies         |
|-------------------|------------------------------------|----------------------|
| `"ijc"` (default) | Imai, Jain & Ching (2009) Gibbs/MH | none                 |
| `"hmc"`           | Hamiltonian Monte Carlo via Stan   | `rstan`, `RcppEigen` |

------------------------------------------------------------------------

The **IJC method** updates the value function $`V`$ by one Bellman step
per iteration and draws $`\theta`$ via random-walk Metropolis-Hastings.
The joint chain $`(\theta^{(m)}, V^{(m)})`$ is ergodic with invariant
distribution $`p(\theta, V \mid \text{data})`$. It works with any
`util_fn` specification and requires no optional packages.

The **HMC method** embeds the Bellman fixed point inside each Stan
leapfrog step via 500 Bellman iterations in Stan’s
`transformed parameters` block. It produces better-mixing chains at
higher per-step cost and requires a formula-based `util_fn` and the
`rstan` package.

## The Bus Engine Replacement Problem

We use the canonical Rust (1987) bus engine replacement problem to
illustrate Bayesian estimation. A bus manager observes the accumulated
mileage of each engine and decides whether to replace it.

The per-period utility is:

``` math
u(s, a; \theta) = \begin{cases}
-\theta_1 \cdot s & \text{if } a = 0 \text{ (maintain)} \\
-\theta_2         & \text{if } a = 1 \text{ (replace)}
\end{cases}
```

where $`\theta_1 > 0`$ is the maintenance cost per mileage unit and
$`\theta_2 > 0`$ is the replacement cost.

### Preparing the data

``` r
# Simulate a small bus panel for illustration
set.seed(42)
n_bus <- 20L; n_t <- 15L; S <- 4L

state_sim <- decision_sim <- integer(n_bus * n_t)
s <- sample.int(S, n_bus, replace = TRUE)
for (tt in seq_len(n_t)) {
  idx              <- (tt - 1L) * n_bus + seq_len(n_bus)
  state_sim[idx]  <- s
  p_rep            <- pmin(s / S, 0.90)
  ch               <- ifelse(runif(n_bus) < p_rep, 2L, 1L)
  decision_sim[idx] <- ch
  s                <- ifelse(ch == 2L, 1L, pmin(s + 1L, S))
}

bus_dt <- data.table::data.table(
  bus_id   = rep(seq_len(n_bus), each = n_t),
  t        = rep(seq_len(n_t), times = n_bus),
  state_id = state_sim,
  decision = decision_sim
)
head(bus_dt)
#>    bus_id     t state_id decision
#>     <int> <int>    <int>    <int>
#> 1:      1     1        1        1
#> 2:      1     2        1        2
#> 3:      1     3        1        1
#> 4:      1     4        1        1
#> 5:      1     5        2        2
#> 6:      1     6        4        2
```

### Estimating transitions

``` r
P_est <- estimate_transitions(
  dt         = bus_dt,
  state_var  = "state_id",
  action_var = "decision",
  n_states   = S
)
```

### Utility function

``` r
util_bus <- function(theta, S, K) {
  u <- matrix(0.0, nrow = S, ncol = K)
  u[, 1L] <- -theta[1L] * seq_len(S)      # maintenance cost
  u[, 2L] <- -theta[2L]                    # replacement cost
  u
}
```

## Specifying priors with `make_prior()`

[`make_prior()`](https://zvez-t.github.io/ddcm/reference/make_prior.md)
constructs a prior distribution for a single named parameter. Supported
distributions are `"normal"`, `"student_t"`, `"cauchy"`, and
`"uniform"`.

``` r
prior_cost <- make_prior("cost", "normal", mean = 0, sd = 5)
prior_RC   <- make_prior("RC",   "normal", mean = -9, sd = 3)

print(prior_cost)
#> <ddcm_prior> cost ~ normal(mean = 0, sd = 5)
print(prior_RC)
#> <ddcm_prior> RC ~ normal(mean = -9, sd = 3)
```

Parameters without an explicit prior receive a weakly-informative
$`\mathcal{N}(0, 10)`$ default.

## Bayesian estimation via IJC

[`ddcm_bayes()`](https://zvez-t.github.io/ddcm/reference/ddcm_bayes.md)
first runs a warm-start NFXP solve to initialise the sampler, then draws
from the posterior.

``` r
fit_bayes <- ddcm_bayes(
  dt         = bus_dt,
  P          = P_est,
  util_fn    = util_bus,
  beta       = 0.9,
  method     = "ijc",
  prior      = list(prior_cost, prior_RC),
  theta_init = c(cost = 0.05, RC = 5),
  action_var = "decision",
  n_iter     = 300L,
  n_warmup   = 100L,
  n_chains   = 1L,
  seed       = 42L
)
#> [ddcm_bayes] Running warm-start NFXP to initialise sampler ...
#> [ddcm_bayes] Running IJC sampler: 1 chains x 100 warmup + 300 draws ...
```

### Examining the posterior

``` r
print(fit_bayes)
#> <ddcm_bayes> Bayesian Dynamic Discrete Choice Model
#>   Method    : IJC
#>   Chains    : 1  |  Warmup : 100  |  Draws per chain : 300
#>   Total draws: 300
#>   Accept rates: 17.0%
#>   MLE log-lik : -180.1692  (warm-start NFXP reference)
#>   Posterior (median, 90% HDI):
#>     cost                  median=   1.11454  [   0.83853,    1.43592]  (MLE:  1.17058)
#>     RC                    median=   1.99423  [   1.47088,    2.47949]  (MLE:  2.05400)
```

``` r
summary(fit_bayes)
#> <ddcm_bayes summary>  method = ijc  |  chains = 1  |  draws/chain = 300
#>   MLE log-lik (reference): -180.1692
#> 
#> Posterior summary:
#>        Mean     SD   2.5%    25%    50%    75%  97.5%    MLE
#> cost 1.1489 0.1793 0.7925 1.0043 1.1145 1.3348 1.4478 1.1706
#> RC   2.0200 0.3024 1.4709 1.7963 1.9942 2.3378 2.5669 2.0540
```

[`summary()`](https://rdrr.io/r/base/summary.html) reports the posterior
mean, standard deviation, requested quantiles, an R̂-like convergence
diagnostic (for `method = "ijc"`), and the MLE reference value from the
warm-start solve.

### Trace plots

``` r
plot(fit_bayes, type = "trace")
```

![Trace plots for all parameters
(IJC)](bayesian_files/figure-html/ijc-trace-1.png)

Trace plots for all parameters (IJC)

### Posterior density plots

``` r
plot(fit_bayes, type = "density")
```

![Posterior densities with MLE reference
lines](bayesian_files/figure-html/ijc-density-1.png)

Posterior densities with MLE reference lines

### Extracting posterior summaries

``` r
# Posterior mean
coef(fit_bayes)
#>     cost       RC 
#> 1.148901 2.020041

# Posterior covariance
vcov(fit_bayes)
#>            cost         RC
#> cost 0.03214003 0.05041148
#> RC   0.05041148 0.09142908
```

## Comparing to the MLE

[`as.ddcm()`](https://zvez-t.github.io/ddcm/reference/as.ddcm.md)
converts the Bayesian fit to a standard `"ddcm"` object by solving the
Bellman equation at the posterior mean. All downstream methods
([`predict()`](https://rdrr.io/r/stats/predict.html),
[`simulate()`](https://rdrr.io/r/stats/simulate.html),
[`coef()`](https://rdrr.io/r/stats/coef.html), etc.) then work
unchanged.

``` r
fit_point <- as.ddcm(fit_bayes)
fit_point
#> <ddcm_nfxp>
#>   Converged   : TRUE
#>   Log-lik     : -180.169176
#>   Parameters  : cost = 1.1489,  RC = 2.0200
#>   Bellman iter: 4  (tol = 7.11e-15)
```

The posterior mean is a regularised point estimate: it will differ from
the MLE when priors are informative or the sample is small.

## Using informative priors

Informative priors encode economic restrictions. For instance, a
$`t_3(0, 2)`$ prior on the replacement cost allows substantial
uncertainty while down-weighting extreme values.

``` r
prior_list <- list(
  make_prior("cost", "student_t", df = 3, location = 0,   scale = 2),
  make_prior("RC",   "student_t", df = 3, location = -9,  scale = 3)
)

fit_inf <- ddcm_bayes(
  dt         = bus_dt,
  P          = P_est,
  util_fn    = util_bus,
  beta       = 0.9,
  prior      = prior_list,
  theta_init = c(cost = 0.05, RC = 5),
  action_var = "decision",
  n_iter     = 300L,
  n_warmup   = 100L,
  n_chains   = 1L,
  seed       = 100L
)
#> [ddcm_bayes] Running warm-start NFXP to initialise sampler ...
#> [ddcm_bayes] Running IJC sampler: 1 chains x 100 warmup + 300 draws ...
summary(fit_inf)
#> <ddcm_bayes summary>  method = ijc  |  chains = 1  |  draws/chain = 300
#>   MLE log-lik (reference): -180.1692
#> 
#> Posterior summary:
#>        Mean     SD   2.5%    25%    50%    75%  97.5%    MLE
#> cost 1.1917 0.1832 0.8292 1.0915 1.2148 1.3126 1.4904 1.1706
#> RC   2.1385 0.3130 1.5001 1.9625 2.2733 2.3695 2.6725 2.0540
```

## HMC via Stan (`method = "hmc"`)

The HMC method requires the `rstan` and `RcppEigen` packages (available
on CRAN) and a formula-based utility specification. Unlike IJC, the
value function is *exactly converged* at every leapfrog step, giving
better-mixing chains.

The utility must be expressed as a **named list of per-action formulas**
— one formula per action level, evaluated against the state features.
The predictor available here is `state_id` (the discretised mileage
bin); an intercept term (`~ 1`) produces a column named `intercept`
after cleaning:

``` r
# Per-action formulas: action "1" (maintain) is linear in state_id,
# action "2" (replace) has a constant utility.
util_formula <- list("1" = ~ state_id, "2" = ~ 1)

fit_hmc <- ddcm_bayes(
  dt           = bus_dt,
  P            = P_est,
  util_fn      = util_formula,
  beta         = 0.9,
  method       = "hmc",
  prior        = list(
    make_prior("state_id",  "normal", mean = 0,  sd = 5),
    make_prior("intercept", "normal", mean = -9, sd = 3)
  ),
  theta_init   = c(state_id = -0.05, intercept = -5),
  action_var   = "decision",
  n_iter       = 100L,
  n_warmup     = 100L,
  n_chains     = 1L,
  seed         = 42L,
  stan_control = list(adapt_delta = 0.9, refresh = 0L)
)
#> [ddcm_bayes] Running warm-start NFXP to initialise sampler ...
#> [ddcm_bayes] Running HMC sampler (rstan): 1 chains x 100 warmup + 100 draws ...
#> Warning: The largest R-hat is 1.42, indicating chains have not mixed.
#> Running the chains for more iterations may help. See
#> https://mc-stan.org/misc/warnings.html#r-hat
#> Warning: Bulk Effective Samples Size (ESS) is too low, indicating posterior means and medians may be unreliable.
#> Running the chains for more iterations may help. See
#> https://mc-stan.org/misc/warnings.html#bulk-ess
#> Warning: Tail Effective Samples Size (ESS) is too low, indicating posterior variances and tail quantiles may be unreliable.
#> Running the chains for more iterations may help. See
#> https://mc-stan.org/misc/warnings.html#tail-ess
```

``` r
summary(fit_hmc)
#> <ddcm_bayes summary>  method = hmc  |  chains = 1  |  draws/chain = 100
#>   MLE log-lik (reference): -204.5480
#> 
#> Posterior summary:
#>             Mean     SD     2.5%      25%     50%     75%   97.5%     MLE
#> state_id  -0.168 0.0636  -0.2861  -0.2065 -0.1605 -0.1241 -0.0593 -0.1601
#> intercept -7.543 4.0580 -17.1285 -10.2344 -7.7171 -5.5707  0.2028 -5.0000
```

The raw `rstan` fit is available via `fit_hmc$fit_stan` for convergence
diagnostics (e.g. `rstan::traceplot(fit_hmc$fit_stan, pars = "theta")`).

## Session info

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
    #> [1] ddcm_0.19.0
    #> 
    #> loaded via a namespace (and not attached):
    #>  [1] tensorA_0.36.2.1      sass_0.4.10           generics_0.1.4       
    #>  [4] stringi_1.8.7         lattice_0.22-9        RcppEigen_0.3.4.0.2  
    #>  [7] digest_0.6.39         magrittr_2.0.5        evaluate_1.0.5       
    #> [10] grid_4.5.3            RColorBrewer_1.1-3    fastmap_1.2.0        
    #> [13] plyr_1.8.9            jsonlite_2.0.0        Matrix_1.7-5         
    #> [16] pkgbuild_1.4.8        backports_1.5.1       gridExtra_2.3        
    #> [19] QuickJSR_1.9.2        scales_1.4.0          codetools_0.2-19     
    #> [22] textshaping_1.0.5     jquerylib_0.1.4       abind_1.4-8          
    #> [25] cli_3.6.6             rlang_1.2.0           withr_3.0.2          
    #> [28] cachem_1.1.0          yaml_2.3.12           otel_0.2.0           
    #> [31] StanHeaders_2.32.10   parallel_4.5.3        inline_0.3.21        
    #> [34] rstan_2.32.7          tools_4.5.3           reshape2_1.4.5       
    #> [37] checkmate_2.3.4       dplyr_1.2.1           ggplot2_4.0.3        
    #> [40] vctrs_0.7.3           posterior_1.7.0       R6_2.6.1             
    #> [43] matrixStats_1.5.0     stats4_4.5.3          lifecycle_1.0.5      
    #> [46] stringr_1.6.0         fs_2.1.0              htmlwidgets_1.6.4    
    #> [49] ragg_1.5.2            pkgconfig_2.0.3       desc_1.4.3           
    #> [52] RcppParallel_5.1.11-2 pkgdown_2.2.0         pillar_1.11.1        
    #> [55] bslib_0.10.0          gtable_0.3.6          loo_2.9.0            
    #> [58] data.table_1.18.4     glue_1.8.1            Rcpp_1.1.1-1.1       
    #> [61] systemfonts_1.3.2     xfun_0.57             tibble_3.3.1         
    #> [64] tidyselect_1.2.1      rstudioapi_0.18.0     knitr_1.51           
    #> [67] farver_2.1.2          bayesplot_1.15.0      htmltools_0.5.9      
    #> [70] BH_1.90.0-1           labeling_0.4.3        rmarkdown_2.31       
    #> [73] compiler_4.5.3        S7_0.2.2              distributional_0.7.0
