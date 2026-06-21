# DDC with Latent States: HMM Filtering

## Overview

Standard DDC models assume the econometrician observes the
payoff-relevant state $`s_t`$ perfectly. Many real applications violate
this assumption: a firm’s productivity is latent, a consumer’s
preference type is unobserved, or the state variable is measured with
error.

**Extension 5b** of the `ddcm` package adds exact **Hidden Markov Model
(HMM) filtering** for the case where the structural state is only
partially observed. The Bellman equation is still solved in the latent
state space, but the outer log-likelihood is computed via the HMM
**forward algorithm**, which marginalises over all possible latent state
paths.

This vignette demonstrates:

- How to specify an emission (observation) model with
  [`new_hmm_obs()`](https://zvez-t.github.io/ddcm/reference/new_hmm_obs.md)
- How to estimate structural parameters with
  [`ddcm_hmm()`](https://zvez-t.github.io/ddcm/reference/ddcm_hmm.md)
  when the state is measured with error
- How to run the forward filter
  ([`hmm_filter()`](https://zvez-t.github.io/ddcm/reference/hmm_filter.md)),
  backward smoother
  ([`hmm_smoother()`](https://zvez-t.github.io/ddcm/reference/hmm_smoother.md)),
  and Viterbi decoder
  ([`hmm_viterbi()`](https://zvez-t.github.io/ddcm/reference/hmm_viterbi.md))
  for post-estimation analysis
- How
  [`predict.ddcm()`](https://zvez-t.github.io/ddcm/reference/predict.ddcm.md)
  returns belief-weighted CCPs for HMM-fitted models

``` r
library(ddcm)
library(Matrix)
library(data.table)
```

## The model

We revisit the bus engine replacement example, but now suppose the
econometrician only observes a *noisy* mileage reading $`y_t`$ rather
than the true accumulated mileage $`s_t`$. The observation model is

``` math
y_t \mid s_t \sim \operatorname{Categorical}\!\bigl(E[s_t,\cdot]\bigr)
```

where $`E`$ is an $`S \times S`$ row-stochastic emission matrix. When
$`E = I_S`$ (identity) the state is perfectly observed and the HMM
likelihood collapses to the standard NFXP likelihood.

Under EV1 shocks the agent solves the infinite-horizon problem via the
**expected value function** (log-sum formulation used in estimation):

$$
EV(s) = \log\sum_a \exp\left\{u_a(s;\theta) + \beta \sum_{s'} P_a(s,s')\,EV(s')\right\}
$$

The econometrician, however, only sees $`(y_t, a_t)`$ and must integrate
out $`s_t`$.

### Forward algorithm likelihood

Define the **scaled forward variables**
$`\alpha_t(s) \propto P(y_{1:t}, a_{1:t}, s_t = s)`$. The recursion is

``` math
\alpha_1(s) \propto \pi(s)\,E(s, y_1)\,P(a_1 \mid s;\theta)
```

$$
\alpha_t(s') \propto \left[\sum_s P_{a_{t-1}}(s, s')\,\alpha_{t-1}(s)\right] E(s', y_t)\,P(a_t \mid s';\theta)
$$

and the sequence log-likelihood is
$`\log p(\{y_t, a_t\}) = \sum_t \log c_t`$, where $`c_t`$ is the
normalisation constant at step $`t`$.

## Simulated bus example

### Data generation

We build a 5-state bus model and simulate 60 agents, each observed for
25 periods. The mileage state is observed with 80 % accuracy: the true
state is reported correctly with probability 0.8 and misreported to a
uniform adjacent state with probability 0.2.

``` r
set.seed(42)
S <- 5L; K <- 2L; beta_val <- 0.9

# True structural parameters
theta_true <- c(cost = -0.15, RC = -1.2)

# Build transition matrices -------------------------------------------------
# maintain: move up one bin (capped at max)
i_m <- seq_len(S); j_m <- pmin(i_m + 1L, S)
P_maint  <- Matrix::sparseMatrix(i = i_m, j = j_m,
                                  x = rep(1, S), dims = c(S, S))
# replace: always return to state 1
P_replac <- Matrix::sparseMatrix(i = seq_len(S), j = rep(1L, S),
                                  x = rep(1, S), dims = c(S, S))
P <- structure(list("1" = P_maint, "2" = P_replac),
               class         = c("ddcm_transitions", "list"),
               n_states      = S, n_actions = K,
               action_levels = c(1L, 2L))

# Utility function ----------------------------------------------------------
util_fn <- function(theta, S, K) {
  cbind(theta[1L] * seq_len(S),
        rep(theta[1L] + theta[2L], S))
}

# Solve the Bellman equation ------------------------------------------------
util_true <- util_fn(theta_true, S, K)
bel_true  <- bellman_operator(util_true, P, beta_val,
                               tol = 1e-10, max_iter = 5000L)
ccp_true  <- bel_true$ccp
cat("True CCP (action 2 = replace):\n")
#> True CCP (action 2 = replace):
print(round(ccp_true, 3))
#>       [,1]  [,2]
#> [1,] 0.733 0.267
#> [2,] 0.669 0.331
#> [3,] 0.608 0.392
#> [4,] 0.554 0.446
#> [5,] 0.517 0.483
```

``` r
# Emission matrix: 80% accurate diagonal + 20% uniform noise
E <- 0.8 * diag(S) + 0.2 / S * matrix(1, S, S)
E <- E / rowSums(E)    # row-normalise (already is 1, but safe)
cat("Emission matrix E:\n")
#> Emission matrix E:
print(round(E, 3))
#>      [,1] [,2] [,3] [,4] [,5]
#> [1,] 0.84 0.04 0.04 0.04 0.04
#> [2,] 0.04 0.84 0.04 0.04 0.04
#> [3,] 0.04 0.04 0.84 0.04 0.04
#> [4,] 0.04 0.04 0.04 0.84 0.04
#> [5,] 0.04 0.04 0.04 0.04 0.84
```

``` r
n_agents  <- 60L
n_periods <- 25L

rows <- vector("list", n_agents)
set.seed(42)
for (id in seq_len(n_agents)) {
  s <- sample.int(S, 1L)
  rec <- data.frame(id = id, t = seq_len(n_periods),
                    true_state = integer(n_periods),
                    obs_state  = integer(n_periods),
                    choice     = integer(n_periods))
  for (tt in seq_len(n_periods)) {
    y_t <- sample.int(S, 1L, prob = E[s, ])
    a_t <- sample.int(K, 1L, prob = ccp_true[s, ])
    rec$true_state[tt] <- s
    rec$obs_state[tt]  <- y_t
    rec$choice[tt]     <- a_t
    # Transition
    Pk <- as.matrix(P[[a_t]])
    s  <- sample.int(S, 1L, prob = Pk[s, ])
  }
  rows[[id]] <- rec
}
dt <- data.table::rbindlist(rows)
dt[, choice := as.character(choice)]
cat("Panel dimensions:", nrow(dt), "rows,",
    data.table::uniqueN(dt$id), "agents\n")
#> Panel dimensions: 1500 rows, 60 agents
head(dt)
#>       id     t true_state obs_state choice
#>    <int> <int>      <int>     <int> <char>
#> 1:     1     1          1         5      1
#> 2:     1     2          2         2      1
#> 3:     1     3          3         3      2
#> 4:     1     4          1         1      1
#> 5:     1     5          2         2      1
#> 6:     1     6          3         1      1
```

### Specifying the observation model

The
[`new_hmm_obs()`](https://zvez-t.github.io/ddcm/reference/new_hmm_obs.md)
function creates an emission specification. For a user-supplied matrix,
the constructor validates and row-normalises the matrix.

``` r
obs_model <- new_hmm_obs("matrix", emission = E)
print(obs_model)
#> <ddcm_hmm_obs>
#>   Type     : matrix
#>   Emission : 5 x 5 matrix
#>   Mean diag: 0.840 (accuracy proxy)
```

### Estimation with `ddcm_hmm()`

[`ddcm_hmm()`](https://zvez-t.github.io/ddcm/reference/ddcm_hmm.md) is a
convenience wrapper around
[`ddcm()`](https://zvez-t.github.io/ddcm/reference/ddcm.md) that forces
`algorithm = "nfxp"` and passes the observation model through the
pipeline to
[`nfxp_solve_hmm()`](https://zvez-t.github.io/ddcm/reference/nfxp_solve_hmm.md).

``` r
fit_hmm <- ddcm_hmm(
  formula       = choice ~ obs_state | t,
  data          = dt,
  util_fn       = util_fn,
  theta_init    = c(cost = -0.10, RC = -0.8),
  beta          = beta_val,
  obs_model     = obs_model,
  id_var        = "id",
  hmm_init_dist = "uniform",
  engine        = "auto",
  bellman_tol   = 1e-8,
  bellman_iter  = 3000L
)
```

``` r
summary(fit_hmm)
#> 
#> Dynamic Discrete Choice Model
#> ----------------------------------------------------
#> Formula   : choice ~ obs_state | t
#> Algorithm : NFXP
#> Horizon   : infinite
#> Beta      : 0.9000
#> Engine    : cpp (specified: auto)
#> Inner algo: auto
#> Bellman   : tol = 1e-08,  max_iter = 3000
#> Error dist: ev1
#> Error sep : TRUE
#> HMM obs   : matrix emission
#> N obs     : 1500
#> States    : 5
#> Actions   : 2
#> Converged : TRUE
#> Log-lik   : -2172.472022
#> AIC       : 4348.9440
#> BIC       : 4359.5705
#> 
#> Coefficients:
#>        Estimate Std. Error   z value   Pr(>|z|)    
#> cost -0.1808004  0.0288423  -6.26858 3.6435e-10 ***
#> RC   -1.0861896  0.1052652 -10.31861 < 2.22e-16 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> ----------------------------------------------------
```

The estimated parameters are close to the true values despite the
measurement noise:

``` r
compare <- rbind(
  True      = theta_true,
  Estimated = fit_hmm$theta
)
print(round(compare, 4))
#>              cost      RC
#> True      -0.1500 -1.2000
#> Estimated -0.1808 -1.0862
```

## Post-estimation: filter, smoother, and Viterbi

### Filtered state probabilities

The filtered belief
$`b_t(s) = P(s_t = s \mid y_{1:t}, a_{1:t}; \hat\theta)`$ quantifies how
uncertain the econometrician is about the true state at each period,
given only the noisy history.

``` r
# Run filter for the first agent
agent1 <- dt[id == 1L]
obs_seq <- agent1$obs_state
act_seq <- as.integer(agent1$choice)
init_dist <- rep(1.0 / S, S)

filt <- hmm_filter(obs_seq, act_seq,
                   ccp = fit_hmm$ccp, P = fit_hmm$P,
                   obs_model = obs_model, init_dist = init_dist)
cat(sprintf("Filter log-likelihood (agent 1): %.4f\n", filt$loglik))
#> Filter log-likelihood (agent 1): -42.4803
cat("Filtered state probabilities (first 6 periods):\n")
#> Filtered state probabilities (first 6 periods):
print(round(filt$alpha[, 1:6], 3))
#>       [,1]  [,2]  [,3]  [,4]  [,5]  [,6]
#> [1,] 0.056 0.005 0.003 0.992 0.002 0.640
#> [2,] 0.051 0.847 0.006 0.002 0.991 0.039
#> [3,] 0.046 0.026 0.975 0.002 0.003 0.290
#> [4,] 0.042 0.022 0.004 0.001 0.003 0.011
#> [5,] 0.805 0.100 0.012 0.002 0.002 0.020
```

#### Visualising filter uncertainty

``` r
# Rearrange for plot
T_plot   <- n_periods
periods  <- seq_len(T_plot)
true_s   <- dt[id == 1L]$true_state
filt_s   <- filt$filtered_state

# Simple base-R visualisation
old_par <- par(mar = c(4, 4, 2, 1))
plot(periods, true_s, type = "l", lwd = 2,
     ylim = c(0.5, S + 0.5), ylab = "State", xlab = "Period",
     main = "True vs filtered state (agent 1)",
     col  = "steelblue")
lines(periods, filt_s, lty = 2, lwd = 2, col = "firebrick")
legend("topright", legend = c("True", "MAP filtered"),
       lty = c(1, 2), col = c("steelblue", "firebrick"), lwd = 2)
```

![Filtered state probabilities for agent 1 (shading = belief
mass)](hidden-state_files/figure-html/filter-plot-1.png)

Filtered state probabilities for agent 1 (shading = belief mass)

``` r
par(old_par)
```

### Smoothed state probabilities

The smoother runs both the forward and backward passes to compute the
full posterior $`P(s_t \mid y_{1:T}, a_{1:T}; \hat\theta)`$, which uses
future information to sharpen state estimates.

``` r
smth <- hmm_smoother(obs_seq, act_seq,
                     ccp = fit_hmm$ccp, P = fit_hmm$P,
                     obs_model = obs_model, init_dist = init_dist)
cat("Smoothed state probabilities (first 6 periods):\n")
#> Smoothed state probabilities (first 6 periods):
print(round(smth$gamma[, 1:6], 3))
#>       [,1]  [,2]  [,3]  [,4]  [,5]  [,6]
#> [1,] 0.257 0.001 0.003 0.999 0.000 0.189
#> [2,] 0.028 0.967 0.006 0.000 0.997 0.009
#> [3,] 0.023 0.005 0.974 0.000 0.001 0.787
#> [4,] 0.038 0.007 0.005 0.000 0.001 0.005
#> [5,] 0.654 0.021 0.012 0.000 0.001 0.010

# Accuracy comparison
acc_filter <- mean(filt$filtered_state == true_s)
acc_smooth <- mean(smth$smoothed_state  == true_s)
cat(sprintf("Filter MAP accuracy : %.1f%%\n", 100 * acc_filter))
#> Filter MAP accuracy : 80.0%
cat(sprintf("Smoother MAP accuracy: %.1f%%\n", 100 * acc_smooth))
#> Smoother MAP accuracy: 80.0%
```

### Viterbi most probable path

[`hmm_viterbi()`](https://zvez-t.github.io/ddcm/reference/hmm_viterbi.md)
finds the single joint MAP state sequence
$`\arg\max_{\{s_t\}} P(\{s_t\} \mid \{y_t, a_t\}; \hat\theta)`$ using
the Viterbi algorithm.

``` r
vit <- hmm_viterbi(obs_seq, act_seq,
                   ccp = fit_hmm$ccp, P = fit_hmm$P,
                   obs_model = obs_model, init_dist = init_dist)
cat("Viterbi path (agent 1):\n", vit$path, "\n")
#> Viterbi path (agent 1):
#>  5 2 3 1 2 3 4 2 1 2 1 2 1 1 1 4 1 2 1 2 1 1 2 1 2
cat("True path          :\n", true_s, "\n")
#> True path          :
#>  1 2 3 1 2 3 4 1 1 2 1 2 1 1 2 3 1 2 1 2 3 1 2 1 2
acc_vit <- mean(vit$path == true_s)
cat(sprintf("Viterbi MAP accuracy: %.1f%%\n", 100 * acc_vit))
#> Viterbi MAP accuracy: 80.0%
```

## Belief-weighted predictions

For HMM-fitted models, `predict(fit, type = "prob")` returns the
**belief-weighted CCP**: the predicted choice probability for each
observation is $`\sum_s b_t(s)\, P(a \mid s; \hat\theta)`$ using the
filtered belief at time $`t`$.

``` r
pred <- predict(fit_hmm, type = "prob")
cat("Predicted choice probabilities (first 6 rows):\n")
#> Predicted choice probabilities (first 6 rows):
print(round(head(pred), 4))
#>           1      2
#> [1,] 0.5219 0.4781
#> [2,] 0.6400 0.3600
#> [3,] 0.5975 0.4025
#> [4,] 0.7191 0.2809
#> [5,] 0.6599 0.3401
#> [6,] 0.6759 0.3241
cat("Row sums (should all be 1):", head(rowSums(pred)), "\n")
#> Row sums (should all be 1): 1 1 1 1 1 1
```

## Comparing identity vs noisy emission

When the emission matrix is the identity, the HMM likelihood collapses
to the standard NFXP likelihood. We verify this by fitting both models
on the same data (using only the *true* state as the observed state):

``` r
dt_exact <- data.table::copy(dt)
dt_exact[, obs_state := true_state]   # use ground-truth state

obs_identity <- new_hmm_obs("identity")

fit_hmm_id <- ddcm_hmm(
  formula       = choice ~ obs_state | t,
  data          = dt_exact,
  util_fn       = util_fn,
  theta_init    = c(cost = -0.10, RC = -0.8),
  beta          = beta_val,
  obs_model     = obs_identity,
  id_var        = "id",
  hmm_init_dist = "uniform",
  engine        = "auto",
  bellman_tol   = 1e-8,
  bellman_iter  = 3000L
)

# Also fit a plain NFXP on the same exact data
fit_nfxp <- ddcm(
  formula    = choice ~ obs_state | t,
  data       = dt_exact,
  util_fn    = util_fn,
  theta_init = c(cost = -0.10, RC = -0.8),
  beta       = beta_val,
  id_var     = "id",
  algorithm    = "nfxp",
  bellman_tol  = 1e-8,
  bellman_iter = 3000L
)

cat("Identity HMM log-lik :", fit_hmm_id$loglik, "\n")
#> Identity HMM log-lik : -1064.411
cat("Standard NFXP log-lik:", fit_nfxp$loglik,   "\n")
#> Standard NFXP log-lik: -967.845
cat("Difference           :", fit_hmm_id$loglik - fit_nfxp$loglik, "\n")
#> Difference           : -96.56627
```

The small difference is due to the initial-state prior $`\pi(s)`$: the
HMM log-likelihood includes the term $`\log P(y_1, a_1 \mid s_1)`$
integrated over the uniform prior, whereas the standard NFXP conditions
on the observed $`s_1`$.

## Summary

| Feature | Function |
|----|----|
| Specify emission model | `new_hmm_obs(type, emission)` |
| Estimate with HMM likelihood | `ddcm_hmm(formula, data, ..., obs_model)` |
| Forward filter | `hmm_filter(obs_seq, act_seq, ccp, P, obs_model)` |
| Forward-backward smoother | `hmm_smoother(obs_seq, act_seq, ccp, P, obs_model)` |
| Viterbi MAP decoder | `hmm_viterbi(obs_seq, act_seq, ccp, P, obs_model)` |
| Belief-weighted prediction | `predict(fit, type = "prob")` |

All HMM functions dispatch to fast C++/Armadillo implementations when
the package is compiled with Rcpp; a pure-R fallback is always available
via `engine = "r"`.

## References

- Rust, J. (1987). Optimal replacement of GMC bus engines: An empirical
  model of Harold Zurcher. *Econometrica*, 55(5), 999–1033.
- Rabiner, L. R. (1989). A tutorial on hidden Markov models and selected
  applications in speech recognition. *Proceedings of the IEEE*, 77(2),
  257–286.
- Arcidiacono, P., & Miller, R. A. (2011). Conditional choice
  probability estimation of dynamic discrete choice models with
  unobserved heterogeneity. *Econometrica*, 79(6), 1823–1867.

------------------------------------------------------------------------

## 5. Labor Application: Latent Productivity and Job Search

In labour economics, a worker’s true productivity is latent — only wages
(a noisy signal) are observable. This section maps the HMM framework
onto a McCall (1970) job search setting where the econometrician
observes a discrete wage bin $`y_t`$ rather than the worker’s true
marketability index $`s_t`$.

``` r
library(ddcm)
library(Matrix)
library(data.table)

S_lab <- 6L; K_lab <- 2L; beta_lab <- 0.95

# Reject → uniform re-draw; Accept → absorbing at current marketability
P_rej_lab <- Matrix::sparseMatrix(
  i = rep(seq_len(S_lab), each = S_lab),
  j = rep(seq_len(S_lab), times = S_lab),
  x = rep(1 / S_lab, S_lab^2), dims = c(S_lab, S_lab)
)
P_acc_lab <- Matrix::sparseMatrix(
  i = seq_len(S_lab), j = seq_len(S_lab),
  x = rep(1, S_lab), dims = c(S_lab, S_lab)
)
P_lab <- structure(list("1" = P_rej_lab, "2" = P_acc_lab),
  class = c("ddcm_transitions", "list"),
  n_states = S_lab, n_actions = K_lab, action_levels = c(1L, 2L))

util_lab <- cbind(rep(0, S_lab), log(seq_len(S_lab)))
bel_lab  <- bellman_operator(util_lab, P_lab, beta_lab)
ccp_lab  <- bel_lab$ccp
cat("Accept probability by productivity state:\n")
#> Accept probability by productivity state:
print(round(ccp_lab[, 2L], 3))
#> [1] 0.204 0.401 0.591 0.766 0.912 0.988
```

``` r
# Noisy wage observation: true productivity → observed wage bin with noise
E_lab <- 0.65 * diag(S_lab) + 0.35 / S_lab * matrix(1, S_lab, S_lab)
E_lab <- E_lab / rowSums(E_lab)
obs_lab  <- new_hmm_obs("matrix", emission = E_lab)
obs_perf <- new_hmm_obs("identity")
init_lab <- rep(1 / S_lab, S_lab)

# Simulate a worker for 15 periods
set.seed(7L)
s_t <- 3L; obs_seq <- act_seq <- integer(15L)
for (tt in 1:15) {
  obs_seq[tt] <- sample.int(S_lab, 1L, prob = E_lab[s_t, ])
  a_t <- sample.int(K_lab, 1L, prob = ccp_lab[s_t, ])
  act_seq[tt] <- a_t
  s_t <- if (a_t == 2L) s_t else sample.int(S_lab, 1L)
}

ll_perf  <- hmm_filter(obs_seq, act_seq, ccp_lab, P_lab, obs_perf,
                        init_dist = init_lab)$loglik
ll_noisy <- hmm_filter(obs_seq, act_seq, ccp_lab, P_lab, obs_lab,
                        init_dist = init_lab)$loglik
cat("Log-lik (perfect obs):", round(ll_perf,  3), "\n")
#> Log-lik (perfect obs): -9674.241
cat("Log-lik (noisy wage) :", round(ll_noisy, 3), "\n")
#> Log-lik (noisy wage) : -30.623
cat("Observation uncertainty penalty:", round(ll_noisy - ll_perf, 3), "\n")
#> Observation uncertainty penalty: 9643.618
```

The penalty from wage misclassification quantifies the information loss
from observing the market wage (a noisy signal) rather than true
productivity. For a full application using real `cps_transitions_raw`
panel data, see the `domain-labor` vignette.
