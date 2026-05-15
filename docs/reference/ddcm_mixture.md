# Estimate a finite-mixture DDC model

Fits a discrete finite-mixture of structural DDC models. Each of the
\\K\\ unobserved types has its own per-period utility parameters
\\\theta_k\\ and (optionally) transition parameters \\\gamma_k\\. Some
parameters may be declared as \*\*shared\*\* across types via the
\`shared\` argument.

Two estimation approaches are available via \`method\`:

- \`"mle"\`:

  Full maximum-likelihood via \`nlminb\` over the flat parameter vector
  \\(\theta_1,\ldots,\theta_K, \pi_1,\ldots,\pi\_{K-1})\\. Recovers the
  global optimum when starting values are well chosen.

- \`"em"\`:

  EM-NFXP: alternates between E-step (posterior type weights via
  \[em_iterate()\]) and M-step (per-type \`nlminb\` with weighted
  Bellman solves). Guaranteed log-likelihood ascent; cheaper per
  iteration than MLE.

## Usage

``` r
ddcm_mixture(
  data,
  formula,
  util_fn,
  theta_init,
  beta,
  n_types = 2L,
  id_var = NULL,
  P = NULL,
  gamma_init = NULL,
  transition_model = NULL,
  shared = list(),
  method = c("mle", "em"),
  lower = -Inf,
  upper = Inf,
  lower_gamma = -Inf,
  upper_gamma = Inf,
  control = list(),
  em_control = list(),
  bellman_tol = 1e-10,
  bellman_iter = 10000L,
  inner_algo = c("auto", "vfi", "howard", "aitken", "steffensen", "squarem", "anderson",
    "epsilon", "newton_mpi", "sor", "randomized", "multigrid", "concave_monotone"),
  engine = c("auto", "cpp", "r"),
  m = 5L,
  k_eval = 20L,
  omega = 1.5,
  frac = 0.3,
  seed = 42L,
  n_coarse = NULL,
  coarse_tol = NULL,
  error_dist = "ev1",
  ccp_threshold = 500L
)
```

## Arguments

- data:

  A \`data.frame\` or \`data.table\` of panel observations with columns
  for the state variable, observed action, and (if available) a time
  variable and unit identifier.

- formula:

  A formula of the form \`choice ~ state_var \| time_var\`. Parsed with
  the same convention as \[ddcm()\].

- util_fn:

  Utility function closure \`function(theta, S, K) -\> matrix(S, K)\`.

- theta_init:

  List of K numeric vectors of starting utility parameter values. All
  vectors must have the same length and (if named) the same names.

- beta:

  Discount factor in \[0, 1).

- n_types:

  Positive integer. Number of latent types K.

- id_var:

  Character. Name of the panel unit identifier column. Required when
  \`data\` contains multiple agents.

- P:

  Optional \`ddcm_transitions\` object. When \`NULL\` (default),
  non-parametric transitions are estimated from \`data\` using
  \[estimate_transitions()\].

- gamma_init:

  Optional list of K numeric vectors of starting transition parameter
  values. Required when \`transition_model\` is non-\`NULL\`.

- transition_model:

  Optional \`"ddcm_transition_model"\` from \[new_transition_model()\].
  When supplied, type-specific transition parameters are jointly
  estimated.

- shared:

  Named list with optional elements \`"theta"\` (character vector of
  utility parameter names that are shared across all types) and
  \`"gamma"\` (analogous for transition parameters). Parameters not
  listed here are estimated separately per type.

- method:

  Character. \`"mle"\` (default) or \`"em"\`.

- lower:

  Numeric vector (or \`-Inf\`). Lower bounds on each type's theta
  parameters (applied identically to all types).

- upper:

  Numeric vector (or \`Inf\`). Upper bounds on theta.

- lower_gamma, upper_gamma:

  Bounds on gamma parameters.

- control:

  Named list of control parameters passed to \`nlminb\` (MLE) or used as
  \`mstep_control\` in the M-step (EM).

- em_control:

  Named list with EM-specific settings:

  \`max_iter\`

  :   Maximum EM iterations. Default \`40L\`.

  \`tol_ll\`

  :   Log-likelihood change tolerance. Default \`1e-5\`.
      Backward-compatible alias: \`tol\`.

  \`tol_param\`

  :   Maximum absolute theta change tolerance (M-step). Default
      \`1e-4\`.

  \`tol_weight\`

  :   Maximum absolute weight change tolerance (E-step). Default
      \`1e-4\`.

  \`tol_aitken\`

  :   Aitken \\\ell\_\infty\\ stopping threshold. \`NULL\` disables
      (default).

  \`verbose\`

  :   Logical; print per-iteration diagnostics via \[message()\].
      Default \`FALSE\`.

  \`min_weight_warn\`

  :   Warn threshold for near-zero type weights. Default \`0.01\`.

  \`mstep_control\`

  :   \`nlminb\` control for M-step.

- bellman_tol:

  Bellman convergence tolerance. Default \`1e-10\`.

- bellman_iter:

  Maximum Bellman iterations. Default \`10000L\`.

- inner_algo:

  Inner-loop algorithm for \[bellman_operator()\].

- engine:

  Compute engine (\`"auto"\`, \`"cpp"\`, or \`"r"\`).

- m, k_eval, omega, frac, seed, n_coarse, coarse_tol:

  Tuning arguments for \[bellman_operator()\].

- error_dist:

  Error distribution. Default \`"ev1"\`.

- ccp_threshold:

  Integer. Passed to \[estimate_transitions()\] when \`P\` is \`NULL\`.

## Value

An S3 object of class \`"ddcm_mixture"\` with elements:

- \`n_types\`:

  Number of types K.

- \`weights\`:

  K mixing probabilities \\\hat\pi\\.

- \`theta_list\`:

  List of K estimated utility parameter vectors.

- \`gamma_list\`:

  List of K estimated transition parameter vectors, or \`NULL\`.

- \`loglik\`:

  Scalar observed-data log-likelihood.

- \`loglik_mat\`:

  n_indiv - K matrix of per-individual type LLs.

- \`posterior\`:

  n_indiv - K matrix of posterior type probabilities.

- \`indiv_ids\`:

  The unique agent identifiers.

- \`bic\`:

  Bayesian Information Criterion.

- \`aic\`:

  Akaike Information Criterion.

- \`n_par\`:

  Total number of free parameters.

- \`n_obs\`:

  Number of observations.

- \`n_indiv\`:

  Number of individuals.

- \`converged\`:

  Logical.

- \`method\`:

  \`"mle"\` or \`"em"\`.

- \`ll_path\`:

  Log-likelihood path (EM only; NULL for MLE).

- \`em_diagnostics\`:

  Named list of EM diagnostic paths (\`theta_path\`, \`weight_path\`,
  \`aitken_path\`, \`convergence_criteria\`). \`NULL\` for MLE fits.

- \`spec\`:

  Parameter-index specification (internal).

- \`call\`:

  The matched call.

## Utility convention

\`util_fn\` must have signature \`function(theta, S, K)\` returning an
S - K matrix. This is the same convention as \[ddcm()\]. All types share
the \*same\* utility function; the types differ only in their parameter
values (and optionally their transition parameters).

## See also

\[em_iterate()\], \[indiv_loglik()\], \[new_mixture_dgp()\],
\[select_n_types()\]

## Examples

``` r
if (FALSE) { # \dontrun{
# Two-type bus-replacement model
fit <- ddcm_mixture(
  data       = dt,
  formula    = choice ~ state_id | t,
  util_fn    = util_fn,
  theta_init = list(
    type1 = c(cost = -0.05, RC = -7.0),
    type2 = c(cost = -0.15, RC = -11.0)
  ),
  beta    = 0.9,
  n_types = 2L,
  id_var  = "id"
)
summary(fit)
predict(fit)   # posterior type probabilities
} # }
```
