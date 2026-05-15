# Estimate a dynamic discrete choice model

High-level entry point that parses a formula, optionally discretises
continuous state variables, builds the state space, estimates the
transition matrix, selects an algorithm (NFXP or CCP), solves the model,
and returns a fitted \`"ddcm"\` object ready for \`summary()\`,
\`predict()\`, and \`simulate()\`.

## Usage

``` r
ddcm(
  formula,
  data,
  util_fn,
  theta_init,
  beta,
  id_var = NULL,
  algorithm = "auto",
  horizon = "infinite",
  breaks = NULL,
  min_obs = 0L,
  ccp_threshold = 500L,
  npl_iter = 1L,
  lower = -Inf,
  upper = Inf,
  control = list(),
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
  V_init = NULL,
  mpec_tol = 1e-06,
  mpec_iter = 2000L,
  constraint_tol = 1e-06,
  grad_h = 1e-06,
  moments_fn = NULL,
  n_sim_smm = 200L,
  weight_matrix = NULL,
  smm_seed = 42L,
  error_dist = "ev1",
  error_sep = TRUE,
  n_sim_draws = 500L,
  shock_process = NULL,
  obs_model = NULL,
  hmm_init_dist = "uniform",
  transition_model = NULL,
  gamma_init = NULL,
  lower_gamma = -Inf,
  upper_gamma = Inf,
  approx_vf = NULL
)
```

## Arguments

- formula:

  A formula of the form \`choice ~ sv1 + sv2 \| time_var\`.  
  The \*\*left-hand side\*\* names the observed discrete choice column.
  The \*\*right-hand side\*\* (before \`\|\`) lists the state variables
  that define the Markov state space. After \`\|\`, a required time
  variable enables panel-structured transition estimation.

- data:

  A \`data.frame\` or \`data.table\` of panel observations.

- util_fn:

  Per-period flow utility specification. Three styles are accepted:

  Function

  :   A closure \`function(theta, S, K)\` that returns an \\S \times K\\
      numeric matrix. This is the existing interface and is always
      accepted.

  Formula

  :   A single \`formula\` object, e.g. \`~ 0 + miles_bin:maintain +
      replace\`, applied to an expanded state-action table (S × K rows)
      that includes state features and one 0/1 indicator column per
      action. Column names of the resulting \[stats::model.matrix()\]
      become parameter names; \`(Intercept)\` is automatically renamed
      to \`intercept\`. \`theta_init\` must be named.

  Named list of formulas

  :   A named list with one formula per action, e.g. \`list(maintain = ~
      0 + miles_bin, replace = ~ 1)\`, each applied to the S-row
      state-feature table. Names must match the action levels in
      \`data\`. \`theta_init\` must be named.

  All three styles are converted internally to the standard function
  signature before estimation. See \[make_util_fn()\] for full details.

- theta_init:

  Numeric vector of starting parameter values passed to the outer
  optimiser.

- beta:

  Discount factor; must satisfy \`0 \<= beta \< 1\`.

- id_var:

  Character. Name of the agent/unit identifier column in \`data\`. Used
  to prevent cross-unit transition bleed when estimating the transition
  matrix. Can be \`NULL\` for single-unit time-series data.

- algorithm:

  Character. One of \`"auto"\` (default), \`"nfxp"\`, \`"ccp"\`,
  \`"mpec"\` (Mathematical Programming with Equilibrium Constraints, Su
  & Judd 2012), \`"smm"\` (Simulated Method of Moments, McFadden 1989),
  \`"gmm"\` (Generalised Method of Moments via ergodic CCP
  distribution), or \`"msl"\` (Maximum Simulated Likelihood for
  non-separable / correlated errors). When \`"auto"\`, the state-space
  cardinality is compared against \`ccp_threshold\` to select the faster
  algorithm automatically; \`"mpec"\`, \`"smm"\`, \`"gmm"\`, and
  \`"msl"\` are never selected automatically — specify them explicitly.

- horizon:

  Either \`"infinite"\` (default, stationary infinite horizon) or a
  positive integer giving the number of periods for finite-horizon
  backward induction.

- breaks:

  Named list of break specifications passed to \[discretize()\] for
  continuous state variables. Each element can be a positive integer
  (number of quantile bins) or a numeric vector of explicit cut points.
  \`NULL\` (default) skips discretisation entirely.

- min_obs:

  Non-negative integer. States with fewer than \`min_obs\` observations
  are excluded from the state space. Default \`0L\` keeps all states.

- ccp_threshold:

  Integer (default \`500L\`). When \`algorithm = "auto"\`, state spaces
  with more than this many states use the CCP estimator.

- npl_iter:

  Positive integer (default \`1L\`). Number of nested pseudo-likelihood
  iterations. Only used when \`algorithm = "ccp"\`.

- lower, upper:

  Numeric scalar or vector. Lower/upper parameter bounds passed to
  \[stats::nlminb()\]. Default \`±Inf\` (unconstrained).

- control:

  Named list of control options passed to \[stats::nlminb()\].

- bellman_tol:

  Numeric. Convergence tolerance for the Bellman VFI inner loop (NFXP
  only). Default \`1e-10\`.

- bellman_iter:

  Positive integer. Maximum Bellman VFI iterations (NFXP only). Default
  \`10000L\`.

- inner_algo:

  Character. Inner-loop algorithm for the Bellman operator. One of
  \`"auto"\` (heuristic selection by state-space size), \`"vfi"\`,
  \`"howard"\`, \`"aitken"\`, \`"steffensen"\`, \`"squarem"\`,
  \`"anderson"\`, \`"epsilon"\`, \`"newton_mpi"\`, \`"sor"\`,
  \`"randomized"\`, \`"multigrid"\`, or \`"concave_monotone"\`. Ignored
  for CCP. See \[bellman_operator()\] for details and algorithm-specific
  tuning parameters.

- engine:

  Character. Compute engine: \`"auto"\` (default), \`"cpp"\`, or
  \`"r"\`. \`"auto"\` uses the Rcpp/Armadillo C++ kernel when the
  package was compiled with Rcpp and falls back to pure R silently when
  it is not available. \`"r"\` always uses the pure-R reference
  implementation. Passed to \[bellman_operator()\], \[nfxp_solve()\],
  and \[ccp_solve()\].

- m:

  Integer. Anderson-mixing window size. Passed to \[bellman_operator()\]
  when \`inner_algo = "anderson"\`. Default \`5L\`.

- k_eval:

  Integer. Policy-evaluation steps per Newton-MPI sweep. Passed to
  \[bellman_operator()\] when \`inner_algo = "newton_mpi"\`. Default
  \`20L\`.

- omega:

  Numeric. SOR relaxation parameter in (0, 2). Passed to
  \[bellman_operator()\] when \`inner_algo = "sor"\`. Default \`1.5\`.

- frac:

  Numeric. Fraction of states updated per randomized sweep. Passed to
  \[bellman_operator()\] when \`inner_algo = "randomized"\`. Default
  \`0.3\`.

- seed:

  Integer. Random seed for the randomized async sweep. Passed to
  \[bellman_operator()\] when \`inner_algo = "randomized"\`. Default
  \`42L\`.

- n_coarse:

  Integer. Number of coarse state groups for multigrid warm start.
  Passed to \[bellman_operator()\] when \`inner_algo = "multigrid"\`.
  Default \`NULL\` (auto-sized to \`max(2, min(S/5, 20))\`).

- coarse_tol:

  Numeric. Coarse-grid convergence tolerance for multigrid. Passed to
  \[bellman_operator()\] when \`inner_algo = "multigrid"\`. Default
  \`NULL\` (auto-set to \`bellman_tol \* 100\`).

- V_init:

  Optional numeric vector of length S. Initial value function for MPEC
  warm start. Default \`NULL\` (auto-computed from a Bellman solution at
  \`theta_init\`). Ignored for NFXP and CCP.

- mpec_tol:

  Numeric. SLSQP convergence tolerance for MPEC (\`xtol_rel\`). Default
  \`1e-6\`. Ignored for NFXP and CCP.

- mpec_iter:

  Positive integer. Maximum SLSQP iterations for MPEC. Default
  \`2000L\`. Ignored for NFXP and CCP.

- constraint_tol:

  Numeric. Threshold for the final Bellman-constraint satisfaction
  check: \`max\|V - T(V; theta)\| \< constraint_tol\`. Default \`1e-6\`.
  Ignored for NFXP and CCP.

- grad_h:

  Numeric. Forward finite-difference step size used for the
  theta-gradient in MPEC. Default \`1e-6\`. Ignored for NFXP and CCP.

- moments_fn:

  Optional function \`function(dt, P)\` returning a named numeric vector
  of empirical moment conditions. Default \`NULL\` uses joint (state,
  action) frequencies. Only used when \`algorithm\` is \`"smm"\` or
  \`"gmm"\`.

- n_sim_smm:

  Positive integer. Number of agents simulated per SMM objective
  evaluation. Default \`200L\`. Only used when \`algorithm = "smm"\`.

- weight_matrix:

  Optional \\(SK \times SK)\\ positive semi-definite weight matrix for
  SMM/GMM. Default \`NULL\` uses the identity matrix. Use
  \[hac_weight()\] or \[optimal_weight()\] to obtain the efficient
  weight.

- smm_seed:

  Integer. Random seed for SMM forward simulation. Default \`42L\`. Only
  used when \`algorithm = "smm"\`.

- error_dist:

  Character scalar or object from \[make_error_dist()\]. Controls the
  private-information shock distribution throughout Bellman iteration,
  Emax computation, and CCP evaluation. Supported values are \`"ev1"\`
  (default, fully backward-compatible), \`"normal"\`, \`"gev"\`, and
  \`"custom"\`. The CCP estimator requires \`"ev1"\`; non-EV1 Bellman
  paths automatically use the pure-R implementation.

- error_sep:

  Logical. \`TRUE\` (default) assumes additive-separable utility. Set
  \`FALSE\` for non-separable / correlated-error models.

- n_sim_draws:

  Positive integer. Number of Monte Carlo draws used by the
  non-separable / MSL Bellman path. Default \`500L\`.

- shock_process:

  Optional named list describing the latent shock process. See
  \[draw_shocks()\] for the supported fields.

- obs_model:

  Optional \`"ddcm_hmm_obs"\` object from \[new_hmm_obs()\]. When
  non-null, the outer log-likelihood is computed via the HMM forward
  algorithm and the algorithm is restricted to \`"nfxp"\` or \`"auto"\`.
  Default \`NULL\` uses the standard CCP log-likelihood (no HMM).

- hmm_init_dist:

  Initial state distribution for the HMM forward algorithm.
  \`"uniform"\` (default), \`"ergodic"\` (stationary distribution of the
  CCP-mixed Markov chain), or a numeric probability vector of length S.
  Ignored when \`obs_model = NULL\`.

- transition_model:

  Optional \`"ddcm_transition_model"\` object from
  \[new_transition_model()\]. When non-null, the transition matrix
  \\P(s'\mid s,a;\gamma)\\ is parameterised and estimated jointly with
  the utility parameters \\\theta\\. Requires \`gamma_init\`. Only
  supported for infinite-horizon NFXP. Default \`NULL\` uses the
  standard non-parametric \`estimate_transitions()\` approach.

- gamma_init:

  Numeric vector. Starting values for the transition parameters
  \\\gamma\\. Required when \`transition_model\` is non-null.

- lower_gamma, upper_gamma:

  Numeric scalar or vector. Lower/upper bounds on the transition
  parameters \\\gamma\\ passed to \[stats::nlminb()\]. Default \`±Inf\`
  (unconstrained).

- approx_vf:

  Optional named list enabling approximate value-function iteration for
  large state spaces. When non-null, the exact Bellman fixed-point is
  replaced by a function approximator fitted at \`n_grid\` sample points
  per iteration. Supported elements:

  \`method\`

  :   One of \`"linear"\` (multilinear / nearest-neighbour, always
      available), \`"gam"\` (requires \`mgcv\`), \`"gp"\` (requires
      \`DiceKriging\`), or \`"nn"\` (neural network, requires
      \`torch\`).

  \`n_grid\`

  :   Integer. Number of sample states at which the exact Bellman
      operator is evaluated per iteration. Default \`1000L\`.

  \`tol\`

  :   Convergence tolerance on the approximate value function. Default
      \`1e-4\`.

  \`max_iter\`

  :   Maximum number of outer iterations. Default \`200L\`.

  \`formula\`

  :   Optional \`mgcv::gam()\` formula for \`method = "gam"\`. Default
      auto-generates smooth terms from state features.

  \`n_epochs\`

  :   Epochs for \`method = "nn"\`. Default \`200L\`.

  \`hidden\`

  :   Integer vector of hidden-layer sizes for \`method = "nn"\`.
      Default \`c(64L, 64L)\`.

  Only supported for \`algorithm = "nfxp"\` or \`"ccp"\`. Default
  \`NULL\` uses exact Bellman iteration.

## Value

A fitted \`"ddcm"\` object. Use \[summary()\]\[summary.ddcm\],
\[predict()\]\[predict.ddcm\], \[simulate()\]\[simulate.ddcm\],
\[coef()\]\[coef.ddcm\], and \[logLik()\]\[logLik.ddcm\] for
post-estimation analysis.

## See also

\[nfxp_solve()\], \[ccp_solve()\], \[build_state_space()\],
\[estimate_transitions()\]

## Examples

``` r
if (FALSE) { # \dontrun{
# Rust (1987) bus-engine replacement — 10 mileage states, 2 actions.
# Three equivalent ways to specify the same utility function.

# --- Style 1: Function (classic interface) ---
util_fn <- function(theta, S, K) {
  states <- seq_len(S)
  cbind(
    theta[1] * states,          # maintain: linear mileage cost
    theta[1] * 1 + theta[2]     # replace: reset + replacement cost
  )
}
fit_fn <- ddcm(
  formula    = choice ~ miles | t,
  data       = bus_raw,
  util_fn    = util_fn,
  theta_init = c(cost = -0.5, RC = -5.0),
  beta       = 0.9,
  id_var     = "id",
  breaks     = list(miles = 10L)
)

# --- Style 2: Per-action formula list ---
# State feature "miles_bin" (created by breaks = list(miles = 10L)) enters
# each action's formula.  The constant "intercept" (renamed from
# "(Intercept)") captures the net replacement utility theta[1]*1 + theta[2].
fit_list <- ddcm(
  formula    = choice ~ miles | t,
  data       = bus_raw,
  util_fn    = list(
    maintain = ~ 0 + miles_bin,   # theta["miles_bin"] * state_index
    replace  = ~ 1                 # theta["intercept"] (constant)
  ),
  theta_init = c(miles_bin = -0.5, intercept = -5.5),
  beta       = 0.9,
  id_var     = "id",
  breaks     = list(miles = 10L)
)

# --- Style 3: Single formula on the state-action table ---
# Action indicators "maintain" and "replace" are auto-appended to the
# state-action table by make_util_fn().
fit_formula <- ddcm(
  formula    = choice ~ miles | t,
  data       = bus_raw,
  util_fn    = ~ 0 + miles_bin:maintain + replace,
  theta_init = c("miles_bin:maintain" = -0.5, replace = -5.5),
  beta       = 0.9,
  id_var     = "id",
  breaks     = list(miles = 10L)
)

# All three produce the same log-likelihood and CCP predictions:
stopifnot(isTRUE(all.equal(logLik(fit_fn),      logLik(fit_list),    tol = 1e-5)))
stopifnot(isTRUE(all.equal(logLik(fit_fn),      logLik(fit_formula), tol = 1e-5)))
stopifnot(isTRUE(all.equal(predict(fit_fn), predict(fit_list),    tol = 1e-5)))
} # }
```
