# Train a neural posterior estimator for a DDC model

Trains an amortised approximate posterior \\q\_\phi(\theta \mid
T(\mathbf{x}))\\ via Simulation-Based Inference (SBI / SNPE). The
network is trained offline on \`n_simulations\` (theta, data) pairs
sampled from the prior and the structural forward model. At inference
time, posterior draws for any observed dataset can be obtained in
milliseconds via \[sbi_predict()\].

## Usage

``` r
ddcm_sbi(
  dgp,
  prior,
  n_simulations = 500L,
  n_agents = 200L,
  n_periods = 60L,
  burn_in = 50L,
  summary_stats_fn = NULL,
  flow_spec = list(),
  action_var = "action",
  state_var = "state_id",
  seed = NULL,
  verbose = FALSE
)
```

## Arguments

- dgp:

  A \*\*solved\*\* \`"ddcm_dgp"\` object (from \[solve_dgp()\]). Used as
  the template for the forward simulation.

- prior:

  A list of \[make_prior()\] objects, one per structural parameter. Must
  cover every name in \`names(dgp\$theta)\`.

- n_simulations:

  Positive integer. Simulated (theta, data) pairs. Default \`500L\`.
  More simulations produce better-calibrated posteriors at higher
  computational cost.

- n_agents:

  Positive integer. Agents per forward simulation. Default \`200L\`.

- n_periods:

  Positive integer. Periods per agent per simulation. Default \`60L\`.

- burn_in:

  Non-negative integer. Burn-in periods. Default \`50L\`.

- summary_stats_fn:

  Optional custom summary-statistics function; see
  \[compute_summary_stats()\]. Defaults to \[compute_summary_stats()\].

- flow_spec:

  Named list controlling the neural network architecture and training.
  Recognised fields:

  \`type\`

  :   \`"gaussian"\` (default) or \`"coupling"\`.

  \`h_dim\`

  :   Hidden-layer width. Default \`64L\`.

  \`n_hidden\`

  :   Number of hidden layers. Default \`2L\`.

  \`n_flows\`

  :   Coupling layers (\`"coupling"\` only). Default \`4L\`.

  \`n_epochs\`

  :   Training epochs. Default \`100L\`.

  \`lr\`

  :   Adam learning rate. Default \`1e-3\`.

  \`batch_size\`

  :   Mini-batch size. Default \`64L\`.

- action_var:

  Character scalar. Action column name. Default \`"action"\`.

- state_var:

  Character scalar. State column name. Default \`"state_id"\`.

- seed:

  Optional integer seed.

- verbose:

  Logical. Print progress. Default \`FALSE\`.

## Value

An object of class \`"ddcm_sbi"\`. Use \[sbi_predict()\] to draw
posterior samples for an observed dataset; use \[coef.ddcm_sbi()\] for
the posterior mean; \[summary.ddcm_sbi()\] for a credible-interval
table.

## Dependencies

Requires the \`torch\` package (listed under \`Suggests\`) and a usable
Lantern runtime. Install the package with \`install.packages("torch")\`,
then run \`torch::install_torch()\` to install the additional runtime
dependencies.

## See also

\[sbi_predict()\], \[sbi_simulate()\], \[compute_summary_stats()\],
\[ddcm_bayes()\] for exact MCMC inference

## Examples

``` r
# \donttest{
if (requireNamespace("torch", quietly = TRUE) &&
    isTRUE(tryCatch({ torch::torch_tensor(1); TRUE }, error = function(e) FALSE))) {
  library(ddcm)

  # 1. Define a bus-replacement DGP
  S <- 8L
  P_m <- Matrix::sparseMatrix(
    i    = c(seq_len(S - 1L), seq_len(S - 1L), S),
    j    = c(seq_len(S - 1L), 2L:S,            S),
    x    = c(rep(0.3, S - 1L), rep(0.7, S - 1L), 1.0),
    dims = c(S, S)
  )
  P_r <- Matrix::sparseMatrix(i = seq_len(S), j = rep(1L, S), x = rep(1.0, S), dims = c(S, S))
  bus_util <- function(theta, S, K) {
    cbind(theta["cost"] * seq_len(S), rep(theta["RC"], S))
  }
  dgp <- new_dgp(bus_util,
                 theta       = c(cost = -0.08, RC = -9.0),
                 transitions = list(maintain = P_m, replace = P_r),
                 beta        = 0.9)
  dgp <- solve_dgp(dgp)

  # 2. Specify a prior and train the posterior
  prior <- list(
    make_prior("cost", "normal",  mean = 0, sd = 0.5),
    make_prior("RC",   "normal",  mean = -9, sd = 3)
  )
  fit <- ddcm_sbi(dgp, prior, n_simulations = 200L,
                  n_agents = 50L, n_periods = 30L,
                  flow_spec = list(n_epochs = 50L), seed = 42L)

  # 3. Simulate an observed dataset and draw posterior samples
  obs <- simulate_dgp(dgp, n_agents = 100, n_periods = 40, seed = 99L)
  draws <- sbi_predict(fit, obs, n_samples = 500L)
  colMeans(draws)   # posterior means ≈ c(cost = -0.08, RC = -9.0)
}
#>       cost         RC 
#> -0.1125511 -9.7006303 
# }
```
