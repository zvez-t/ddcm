# Estimate a multi-agent dynamic game model

Top-level estimator for N-player Markov Perfect Equilibrium (MPE)
models. Dispatches to the NPL-game two-step estimator (Aguirregabiria &
Mira, 2007) or the BBL linear regression estimator (Bajari, Benkard &
Levin, 2007) depending on \`algorithm\`.

## Usage

``` r
ddcm_game(
  data,
  game,
  agent_state_vars,
  agent_action_vars,
  theta_init,
  algorithm = "npl_game",
  npl_iter = 5L,
  n_sim = 500L,
  id_var = NULL,
  time_var = NULL,
  lower = -Inf,
  upper = Inf,
  control = list(),
  opts = bellman_opts(),
  parallel = FALSE,
  bbl_seed = 42L
)
```

## Arguments

- data:

  A \`data.frame\` or \`data.table\` with columns for each agent's state
  and action. Must include a \`time_var\` for transition estimation and,
  when \`id_var\` is specified, a panel identifier.

- game:

  A \`ddcm_game_spec\` from \[new_game()\].

- agent_state_vars:

  Named list (one character vector per agent) giving state variable
  column names in \`data\`.

- agent_action_vars:

  Named list (one character scalar per agent) giving action column names
  in \`data\`.

- theta_init:

  Named list (one numeric vector per agent) of starting values for
  parameter optimisation. Names must match \`game\$agent_names\`.

- algorithm:

  Character. \`"npl_game"\` (default) or \`"bbl"\`.

- npl_iter:

  Positive integer. Number of NPL outer iterations. Ignored for
  \`"bbl"\`. Default \`5L\`.

- n_sim:

  Positive integer. Forward-simulation draws used by \`"bbl"\`. Ignored
  for \`"npl_game"\`. Default \`500L\`.

- id_var:

  Character scalar or \`NULL\`. Panel unit identifier.

- time_var:

  Character scalar or \`NULL\`. Time index column.

- lower:

  Numeric vector or named list of per-agent lower bounds. Default
  \`-Inf\`.

- upper:

  Numeric vector or named list of per-agent upper bounds. Default
  \`+Inf\`.

- control:

  Named list of \[stats::nlminb()\] control parameters.

- opts:

  A \[bellman_opts()\] object; passed to the inner Bellman solver inside
  each agent's pseudo-likelihood.

- parallel:

  Logical. When \`TRUE\`, agents are solved in parallel using the
  \`future\` and \`future.apply\` packages (both must be installed).
  Default \`FALSE\`.

- bbl_seed:

  Integer random seed for \`"bbl"\` forward simulation. Default \`42L\`.

## Value

A \`ddcm_game\` S3 object. Key fields:

- \`theta\`:

  Named list of per-agent parameter vectors.

- \`ccps\`:

  Named list of per-agent S × K CCP matrices.

- \`loglik\`:

  Numeric scalar — total pseudo-log-likelihood (NPL only).

- \`converged\`:

  Logical — did the equilibrium CCP iterations converge?

- \`game\`:

  The input \`ddcm_game_spec\`.

- \`algorithm\`:

  Character — \`"npl_game"\` or \`"bbl"\`.

- \`joint_state_space\`:

  The \`ddcm_space\` Cartesian-product state index.

## Estimation algorithms

- \`"npl_game"\` (default):

  Two-step Nested Pseudo-Likelihood for dynamic games. Estimates
  per-agent CCPs non-parametrically from the data, then maximises each
  agent's pseudo-likelihood holding the other agents' CCPs fixed;
  iterates until all agents converge.

- \`"bbl"\`:

  Bajari-Benkard-Levin (2007) forward-simulation estimator. Constructs
  linear moment conditions from forward-simulated payoffs and solves via
  OLS. Computationally cheaper; less efficient.

## See also

\[new_game()\], \[equilibrium_ccps()\], \[check_equilibrium()\]
