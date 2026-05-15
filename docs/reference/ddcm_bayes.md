# Bayesian estimation of a dynamic discrete choice model

Draws from the posterior distribution \\p(\theta \mid \text{data})
\propto p(\text{data} \mid \theta)\\p(\theta)\\ using one of two
methods:

- \`"ijc"\` (default):

  The Gibbs / Metropolis-Hastings algorithm of Imai, Jain & Ching (2009,
  \*Econometrica\*). At each MCMC step, the value function \\V\\ is
  advanced by \*\*one\*\* Bellman iteration (not iterated to
  convergence), then \\\theta\\ is drawn via random-walk MH treating the
  current \\V\\ as fixed. The joint chain \\(\theta^{(m)}, V^{(m)})\\ is
  ergodic with invariant distribution \\p(\theta, V \mid \text{data})\\.
  Requires no optional dependencies and works with any \`util_fn\`
  specification.

- \`"hmc"\`:

  Hamiltonian Monte Carlo via Stan (rstan). The Bellman fixed point is
  embedded inside each Stan leapfrog step via 500 Bellman iterations in
  the \`transformed parameters\` block. Better mixing than IJC but more
  expensive per step. Requires a formula-based \`util_fn\` and rstan.

## Usage

``` r
ddcm_bayes(
  dt,
  P,
  util_fn,
  beta,
  method = "ijc",
  prior = NULL,
  theta_init = NULL,
  n_iter = 10000L,
  n_warmup = 1000L,
  n_chains = 4L,
  lower = -Inf,
  upper = Inf,
  state_var = "state_id",
  action_var,
  horizon = Inf,
  opts = bellman_opts(),
  proposal_sd = 0.1,
  seed = 42L,
  stan_control = list()
)
```

## Arguments

- dt:

  A \`data.frame\` or \`data.table\` with state and action columns.

- P:

  A \`"ddcm_transitions"\` object from \[estimate_transitions()\].

- util_fn:

  Utility function \`(theta, S, K) -\> matrix(S, K)\`, or a formula /
  list-of-formulas (required for \`method = "hmc"\`).

- beta:

  Numeric scalar in \\\[0,1)\\. Discount factor.

- method:

  Character. \`"ijc"\` (default) or \`"hmc"\`.

- prior:

  A list of \[make_prior()\] objects. Parameters not listed receive a
  weakly-informative \`Normal(0, 10)\` prior. \`NULL\` uses the default
  prior for all parameters.

- theta_init:

  Named numeric vector of starting values. \`NULL\` runs
  \[nfxp_solve()\] with sensible defaults to obtain a warm start.

- n_iter:

  Number of post-warmup MCMC draws per chain. Default \`10000L\`.

- n_warmup:

  Number of warmup draws per chain (discarded). Default \`1000L\`.

- n_chains:

  Number of independent chains. Default \`4L\`.

- lower, upper:

  Numeric bounds for \\\theta\\; used by the MH proposal (IJC only).

- state_var:

  Character scalar. State index column. Default \`"state_id"\`.

- action_var:

  Character scalar. Observed choice column.

- horizon:

  \`Inf\` (default) for infinite-horizon models; a positive integer for
  finite-horizon (IJC only).

- opts:

  A \[bellman_opts()\] object. Controls engine, error distribution, and
  algorithm for the IJC Bellman step.

- proposal_sd:

  Starting random-walk proposal standard deviation for \`method =
  "ijc"\`. Adapted during warmup. Default \`0.1\`.

- seed:

  Integer random seed. Default \`42L\`.

- stan_control:

  Named list forwarded to \`rstan::sampling()\` for \`method = "hmc"\`.
  Common keys: \`adapt_delta\` (default 0.8), \`max_treedepth\` (default
  10), \`refresh\` (default 0).

## Value

An S3 object of class \`"ddcm_bayes"\` with elements:

- \`draws_theta\`:

  Matrix of posterior draws, rows = draws, cols = params.

- \`prior\`:

  The resolved list of \[make_prior()\] objects.

- \`method\`:

  \`"ijc"\` or \`"hmc"\`.

- \`theta_mle\`:

  MLE estimate from the warm-start NFXP solve.

- \`loglik_mle\`:

  Log-likelihood at the MLE.

- \`accept_rates\`:

  Per-chain MH acceptance rates (IJC) or NUTS acceptance statistics
  (HMC).

- \`n_chains\`, \`n_iter\`, \`n_warmup\`:

  Sampling configuration.

- \`util_fn\`, \`P\`, \`beta\`, \`opts\`:

  Inputs for \[as.ddcm.ddcm_bayes()\].

- \`fit_stan\`:

  Raw \`rstan\` fit object (HMC only).

## References

Imai, S., Jain, N., & Ching, A. (2009). Bayesian estimation of dynamic
discrete choice models. \*Econometrica\*, 77(6), 1865–1899.

## See also

\[make_prior()\], \[as.ddcm.ddcm_bayes()\], \[ddcm()\], \[nfxp_solve()\]

## Examples

``` r
if (FALSE) { # \dontrun{
fit_bayes <- ddcm_bayes(
  dt       = bus_dt,
  P        = P_est,
  util_fn  = util_bus,
  beta     = 0.9,
  method   = "ijc",
  prior    = list(make_prior("cost", "normal", mean = 0, sd = 5),
                  make_prior("RC",   "normal", mean = -9, sd = 3)),
  theta_init = c(cost = -0.08, RC = -9.0),
  action_var = "decision",
  n_iter   = 5000L
)
summary(fit_bayes)
as.ddcm(fit_bayes)
} # }
```
