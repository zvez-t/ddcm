# Likelihood-free Bayesian DDC with neural posterior estimation

## Overview

This vignette demonstrates **Simulation-Based Inference (SBI)** — also
called Neural Posterior Estimation (NPE) — applied to a structural
dynamic discrete choice (DDC) model via
[`ddcm_sbi()`](https://zvez-t.github.io/ddcm/reference/ddcm_sbi.md).

------------------------------------------------------------------------

## The DDC model

An agent in state $`s_t \in \{1,\ldots,S\}`$ at period $`t`$ solves the
infinite-horizon discounted problem

``` math

V(s) = \max_{a \in \{1,\ldots,K\}} \left[
  u(s, a;\,\theta) + \varepsilon_{ta}
  + \beta \sum_{s'} P(s' \mid s, a)\, V(s')
\right],
```

where $`u(s,a;\theta)`$ is the deterministic flow utility parameterised
by $`\theta\in\Theta`$,
$`\varepsilon_{ta}\overset{iid}{\sim}\text{EV}(0,1)`$ are idiosyncratic
shocks, $`\beta\in[0,1)`$ is the discount factor, and
$`P(\cdot\mid s,a)`$ is the controlled transition kernel. Integrating
out $`\varepsilon`$ yields the **Bellman equation for the expected value
function**

``` math

EV(s) = \log\!\sum_{a=1}^{K} \exp\!\bigl[u(s,a;\theta) + \beta\,(P_a\,EV)(s)\bigr],
```

which
[`solve_dgp()`](https://zvez-t.github.io/ddcm/reference/solve_dgp.md)
solves with a Rust-style value function iteration inside the package.

Given a random sample of $`N`$ agent-period observations
$`(s_{it}, a_{it})`$, the **log-likelihood** is

``` math

\ell(\theta) = \sum_{i,t} \log\,\sigma\!\bigl[u(s_{it},a_{it};\theta)
  + \beta\,(P_{a_{it}}\,EV)(s_{it}) - EV(s_{it})\bigr],
```

where $`\sigma`$ is the logistic function. Maximum-likelihood estimation
(via [`ddcm()`](https://zvez-t.github.io/ddcm/reference/ddcm.md))
requires solving the Bellman equation at every function evaluation,
which is feasible for a single dataset but slow when inference must be
repeated — e.g. across bootstrap draws or many panel waves.

------------------------------------------------------------------------

## SBI: the idea

Simulation-Based Inference replaces the likelihood with a **neural
approximation of the posterior**. The goal is to learn a parametric
density $`q_\phi(\theta \mid T(\mathbf{x}))`$ that approximates
$`p(\theta \mid T(\mathbf{x}))`$, where $`T(\mathbf{x})`$ is a
fixed-length **summary statistic** of the data $`\mathbf{x}`$.

**Offline training phase** (expensive, done once):

1.  Draw $`R`$ parameter vectors $`\theta^{(r)} \sim p(\theta)`$ from
    the prior.
2.  For each $`\theta^{(r)}`$, solve the Bellman equation, simulate a
    synthetic panel, and compute $`T^{(r)} = T(\mathbf{x}^{(r)})`$.
3.  Train the network $`q_\phi`$ by maximising the Monte Carlo ELBO:
    ``` math

    \hat{\phi} = \arg\max_\phi \frac{1}{R}\sum_{r=1}^R \log q_\phi\!\bigl(\theta^{(r)} \mid T^{(r)}\bigr).
    ```

**Online evaluation phase** (milliseconds, arbitrarily many datasets):

Given an observed dataset $`\mathbf{x}_\text{obs}`$, compute
$`T(\mathbf{x}_\text{obs})`$ and evaluate
$`q_{\hat\phi}(\theta \mid T(\mathbf{x}_\text{obs}))`$ with a single
forward pass.

------------------------------------------------------------------------

## Summary statistics $`T(\mathbf{x})`$

[`compute_summary_stats()`](https://zvez-t.github.io/ddcm/reference/compute_summary_stats.md)
constructs a fixed-length vector of sufficient-like statistics. For a
panel with $`K`$ actions and $`S`$ states it computes:

| Block | Length | Description |
|----|----|----|
| Action frequencies | $`K`$ | $`\hat p(a=k)`$ for each action $`k`$ |
| State occupancies | $`S`$ | $`\hat p(s=j)`$ for each state $`j`$ |
| Mean action index by state | $`K`$ | $`\mathbb{E}[a \mid s=j]`$ averaged over states, one per action |
| Variance of action index by state | $`K`$ | $`\text{Var}(a \mid s=j)`$ |
| Mean state | $`1`$ | $`\mathbb{E}[s_t]`$ |
| Variance of state | $`1`$ | $`\text{Var}(s_t)`$ |

The full vector has dimension $`3K + S + 2`$. Custom statistics can be
supplied via the `summary_stats_fn` argument of
[`ddcm_sbi()`](https://zvez-t.github.io/ddcm/reference/ddcm_sbi.md).

------------------------------------------------------------------------

## Network architectures

[`ddcm_sbi()`](https://zvez-t.github.io/ddcm/reference/ddcm_sbi.md)
supports two choices via `flow_spec$type`:

### Conditional diagonal Gaussian (`type = "gaussian"`)

A multi-layer perceptron (MLP) encoder maps the summary statistics to a
hidden representation $`h = \text{Enc}_\phi(T)`$, from which two linear
heads predict the mean $`\mu_\phi(T) \in \mathbb{R}^p`$ and
log-standard-deviation $`\log\sigma_\phi(T) \in \mathbb{R}^p`$:

\$\$ q\_\phi(\theta \mid T) =
\mathcal{N}\\\Bigl(\mu\_\phi(T),\\\operatorname{diag}\\\bigl\[\sigma\_\phi(T)^2\bigr\]\Bigr).
\$\$

The log-density used during training is

``` math

\log q_\phi(\theta \mid T) =
  -\tfrac{1}{2}\bigl\|\tfrac{\theta - \mu_\phi(T)}{\sigma_\phi(T)}\bigr\|^2
  - \mathbf{1}^\top\log\sigma_\phi(T)
  - \tfrac{p}{2}\log(2\pi).
```

This is **fast** and works well for unimodal, roughly symmetric
posteriors.

### Affine coupling flow (`type = "coupling"`)

A RealNVP-style normalising flow with $`L`$ alternating-mask affine
coupling layers. A context network $`\text{Ctx}_\phi(T) = h`$ is shared
across all layers. At each layer $`\ell`$, the parameter vector is split
into two halves $`(\theta_A, \theta_B)`$; one half is passed through a
small MLP (conditioned on $`h`$) that outputs scale $`s`$ and
translation $`t`$, while the other half is transformed:

``` math

\theta_B' = \theta_B \cdot e^{s(\theta_A, h)} + t(\theta_A, h),
\qquad
\log\!\left|\det\tfrac{\partial \theta_B'}{\partial \theta_B}\right|
= \mathbf{1}^\top s(\theta_A, h).
```

Masks alternate between layers so that all dimensions are eventually
transformed. The **change-of-variables formula** gives the log-density:

``` math

\log q_\phi(\theta \mid T)
= \log p_Z(f^{-1}(\theta))
+ \sum_{\ell=1}^L \mathbf{1}^\top s_\ell,
```

where $`p_Z = \mathcal{N}(0, I_p)`$ is the base distribution and
$`f^{-1}`$ is the inverse (encoding) pass through the $`L`$ layers.

This architecture is **more expressive** than the diagonal Gaussian and
handles multimodal, skewed, or correlated posteriors — at the cost of
somewhat higher training time.

------------------------------------------------------------------------

### When to use SBI instead of MCMC

| Criterion | MCMC ([`ddcm_bayes()`](https://zvez-t.github.io/ddcm/reference/ddcm_bayes.md)) | SBI ([`ddcm_sbi()`](https://zvez-t.github.io/ddcm/reference/ddcm_sbi.md)) |
|----|----|----|
| Inference cost per new dataset | High (Bellman solve at every leapfrog step) | Near-zero (one forward pass) |
| Up-front cost | Low | Moderate (train once offline) |
| Likelihood intractable | Not supported | Supported |
| Posterior shape | Exact | Approximate |
| Best use case | Single dataset, tractable likelihood | Many datasets, amortised inference |

SBI shines when you need to evaluate the posterior for **many datasets
in sequence** (e.g. bootstrapped standard errors, panel waves, Monte
Carlo power studies) or when the model has **non-separable / correlated
errors** that make the likelihood intractable.

------------------------------------------------------------------------

## Setup

``` r
library(ddcm)
library(Matrix)
```

------------------------------------------------------------------------

## Step 1 — Define the structural DGP

We replicate the bus-replacement problem from the `bus-replacement`
vignette with 8 mileage states and two actions: maintain (action 1) and
replace (action 2).

``` r
S <- 8L

# Maintain: stay 0.3, advance 0.7; absorbing at S
# Replace: always reset to state 1
P_m <- sparseMatrix(
  i    = c(seq_len(S - 1L), seq_len(S - 1L), S),
  j    = c(seq_len(S - 1L), 2L:S,            S),
  x    = c(rep(0.3, S - 1L), rep(0.7, S - 1L), 1.0),
  dims = c(S, S)
)
P_r <- sparseMatrix(i = seq_len(S), j = rep(1L, S), x = rep(1.0, S), dims = c(S, S))

# Flow utility: linear mileage cost + replacement cost (constant)
util_bus <- function(theta, S, K) {
  cbind(theta["cost"] * seq_len(S),
        rep(theta["RC"], S))
}

# True DGP
dgp <- new_dgp(
  util_fn     = util_bus,
  theta       = c(cost = -0.08, RC = -9.0),
  transitions = list(maintain = P_m, replace = P_r),
  beta        = 0.9
)

dgp <- solve_dgp(dgp)
cat("DGP solved:", dgp$converged, "| Iterations:", dgp$iter, "\n")
#> DGP solved: TRUE | Iterations: 4
```

------------------------------------------------------------------------

## Step 2 — Specify a prior and train the posterior

We place weakly-informative normal priors on both parameters and train a
conditional Gaussian posterior network. We use a small simulation budget
(`n_simulations = 300`) for a quick demo; in practice 1 000–5 000
simulations give well-calibrated credible intervals.

``` r
prior <- list(
  make_prior("cost", "normal", mean =  0.0, sd = 0.5),
  make_prior("RC",   "normal", mean = -9.0, sd = 3.0)
)

fit <- ddcm_sbi(
  dgp           = dgp,
  prior         = prior,
  n_simulations = 300L,
  n_agents      = 150L,
  n_periods     = 60L,
  burn_in       = 30L,
  flow_spec     = list(
    type     = "gaussian",
    h_dim    = 64L,
    n_hidden = 2L,
    n_epochs = 150L
  ),
  seed    = 42L,
  verbose = FALSE
)

print(fit)
#> <ddcm_sbi> Neural Posterior Estimator (SBI)
#>   Flow type     : gaussian
#>   Parameters    : cost, RC
#>   Simulations   : 300  (n_agents = NA, n_periods varies)
#>   States / acts : 8 / 2
#>   Training NLL  : 0.6224
#>   Use sbi_predict() to draw posterior samples.
```

------------------------------------------------------------------------

## Step 3 — Simulate an observed dataset

``` r
set.seed(123L)
obs <- simulate_dgp(dgp, n_agents = 200L, n_periods = 60L, burn_in = 50L,
                    seed = 123L)
cat("Observed dataset: ", nrow(obs), "agent-period rows\n")
#> Observed dataset:  12000 agent-period rows
```

------------------------------------------------------------------------

## Step 4 — Draw posterior samples

``` r
system.time({
  draws <- sbi_predict(fit, obs, n_samples = 2000L, seed = 99L)
})
#>    user  system elapsed 
#>   0.004   0.000   0.003

print(draws)
#> <ddcm_sbi_samples>  2000 draws  |  2 parameters
#> Posterior summary:
#>         Mean     SD   5%.5% 50%.50% 95%.95%
#> cost  0.0425 0.0601 -0.0570  0.0444  0.1387
#> RC   -5.0362 1.8666 -8.0771 -5.0542 -1.9488
```

The `print` method shows the posterior mean, standard deviation, and
5th, 50th (median), and 95th percentiles.

``` r
cat("Posterior means:\n")
#> Posterior means:
print(round(colMeans(draws), 4L))
#>    cost      RC 
#>  0.0425 -5.0362
cat("\nTrue parameter values:\n")
#> 
#> True parameter values:
print(dgp$theta)
#>  cost    RC 
#> -0.08 -9.00
```

------------------------------------------------------------------------

## Step 5 — Posterior summary

``` r
pm <- colMeans(draws)
ci <- apply(draws, 2L, stats::quantile, probs = c(0.05, 0.95))

results <- data.frame(
  Parameter = names(pm),
  True      = unname(dgp$theta[names(pm)]),
  `Post.mean` = round(pm, 4L),
  `5%`      = round(ci[1L, ], 4L),
  `95%`     = round(ci[2L, ], 4L),
  check.names = FALSE
)
knitr::kable(results, caption = "SBI posterior vs true values")
```

|      | Parameter |  True | Post.mean |      5% |     95% |
|:-----|:----------|------:|----------:|--------:|--------:|
| cost | cost      | -0.08 |    0.0425 | -0.0570 |  0.1387 |
| RC   | RC        | -9.00 |   -5.0362 | -8.0771 | -1.9488 |

SBI posterior vs true values

------------------------------------------------------------------------

## Step 6 — Amortised inference (many datasets)

A key advantage of SBI is **amortised inference**: once the network is
trained, evaluating the posterior for a new dataset costs only a forward
pass ( microseconds to milliseconds). The following loop estimates the
posterior five times for different dataset realisations from the same
DGP:

``` r
n_reps  <- 5L
rep_results <- lapply(seq_len(n_reps), function(r) {
  sim_r  <- simulate_dgp(dgp, n_agents = 100L, n_periods = 40L,
                          burn_in = 20L, seed = 200L + r)
  draws_r <- sbi_predict(fit, sim_r, n_samples = 500L, seed = 200L + r)
  colMeans(draws_r)
})

all_means <- do.call(rbind, rep_results)
cat("Posterior means across", n_reps, "dataset realisations:\n")
#> Posterior means across 5 dataset realisations:
print(round(all_means, 4L))
#>         cost       RC
#> [1,] -0.0945 -10.2873
#> [2,] -0.0970 -10.0529
#> [3,] -0.0934 -10.1015
#> [4,] -0.0803  -9.8689
#> [5,]  0.0545  -3.8691
cat("\nColumn-wise mean of posterior means:\n")
#> 
#> Column-wise mean of posterior means:
print(round(colMeans(all_means), 4L))
#>    cost      RC 
#> -0.0621 -8.8359
```

The column-wise average of posterior means across replications should
converge to the true parameter values.

------------------------------------------------------------------------

## Step 7 — Using the coupling flow

For posteriors that are potentially multimodal or highly skewed, the
`type = "coupling"` (RealNVP-style affine coupling) flow is more
expressive:

``` r
fit_c <- ddcm_sbi(
  dgp           = dgp,
  prior         = prior,
  n_simulations = 300L,
  n_agents      = 150L,
  n_periods     = 60L,
  burn_in       = 30L,
  flow_spec     = list(
    type     = "coupling",
    h_dim    = 64L,
    n_hidden = 2L,
    n_flows  = 4L,
    n_epochs = 150L
  ),
  seed    = 43L
)

draws_c <- sbi_predict(fit_c, obs, n_samples = 2000L, seed = 100L)
cat("Coupling flow posterior means:\n")
#> Coupling flow posterior means:
print(round(colMeans(draws_c), 4L))
#>    cost      RC 
#>  0.0210 -5.5913
```

------------------------------------------------------------------------

## Posterior plot

``` r
plot(fit, obs, n_samples = 2000L, true_theta = dgp$theta, seed = 101L)
```

![](sbi_files/figure-html/plot-1.png)

The dashed vertical blue lines are posterior medians; the solid red
lines (where shown) mark the true parameter values.

------------------------------------------------------------------------

## Summary

- [`ddcm_sbi()`](https://zvez-t.github.io/ddcm/reference/ddcm_sbi.md)
  trains a neural posterior estimator offline using a user-specified
  prior and the package’s own
  [`simulate_dgp()`](https://zvez-t.github.io/ddcm/reference/simulate_dgp.md)
  /
  [`solve_dgp()`](https://zvez-t.github.io/ddcm/reference/solve_dgp.md)
  machinery.
- [`sbi_predict()`](https://zvez-t.github.io/ddcm/reference/sbi_predict.md)
  evaluates the posterior at any new dataset in milliseconds.
- Two flow types are available: `"gaussian"` (fast, unimodal) and
  `"coupling"` (more expressive, handles skewed or multimodal
  posteriors).
- Summary statistics are computed automatically by
  [`compute_summary_stats()`](https://zvez-t.github.io/ddcm/reference/compute_summary_stats.md);
  users can supply custom statistics via the `summary_stats_fn`
  argument.
- For exact Bayesian inference when the likelihood is tractable, see
  [`vignette("bayesian", package = "ddcm")`](https://zvez-t.github.io/ddcm/articles/bayesian.md).
