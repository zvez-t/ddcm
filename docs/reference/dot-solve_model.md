# Solve the Bellman equation for a given parameter vector

Implements the canonical *util → Bellman → CCP* pipeline shared by all
NFXP-family solvers and their vcov/Hessian re-evaluations. Returns
`NULL` (rather than throwing) on any evaluation error so callers can
safely return a large penalty value.

## Usage

``` r
.solve_model(
  theta,
  util_fn,
  P,
  beta,
  S,
  K,
  opts,
  gamma = NULL,
  transition_model = NULL,
  action_levels = NULL,
  error_sep = TRUE,
  n_sim_draws = 500L,
  shock_process = NULL,
  V_init = NULL
)
```

## Arguments

- theta:

  Numeric parameter vector.

- util_fn:

  Utility closure `function(theta, S, K)`.

- P:

  A `"ddcm_transitions"` object.

- beta:

  Discount factor.

- S, K:

  State and action counts (integers).

- opts:

  A \[bellman_opts()\] object controlling the inner loop.

- gamma:

  Optional numeric vector of transition parameters. Ignored when
  `transition_model` is `NULL`.

- transition_model:

  Optional `"ddcm_transition_model"` from \[new_transition_model()\].

- action_levels:

  Optional character vector of action labels. Required when `gamma` is
  non-`NULL`.

- error_sep:

  Logical. `TRUE` (default) for additive-separable utility; `FALSE`
  activates the non-separable MSL path.

- n_sim_draws:

  Positive integer. Monte-Carlo draws for the MSL path. Ignored when
  `error_sep = TRUE`.

- shock_process:

  Optional shock-process specification for the MSL path.

- V_init:

  Optional numeric vector of length S used to warm-start the Bellman
  solver. \`NULL\` (default) cold-starts from zero.

## Value

A named list with elements `ccp` (S × K CCP matrix), `V` (length-S value
function), `EV` (S × K expected continuation values), `bel` (full
\[bellman_operator()\] output), and `P_used` (the transition object
actually used — after any gamma-based rebuild). Returns `NULL` on any
failure (bad `util_fn`, Bellman non-convergence, or failed
\[build_P_from_gamma()\] call).

## Details

For joint models (`gamma` and `transition_model` are both non-`NULL`),
the transition matrix is first rebuilt via \[build_P_from_gamma()\]
before the Bellman solve.
