# Two-step NPL estimator for dynamic games

Implements the Nested Pseudo-Likelihood (NPL) algorithm of
Aguirregabiria & Mira (2007) for N-player dynamic games.

Algorithm:

1.  Initialise with empirical CCPs from observed choice frequencies.

2.  Outer NPL loop (up to \`npl_iter\` times):

    1.  For each agent (sequentially or in parallel): holding all other
        agents' CCPs fixed, maximise the pseudo-log-likelihood over own
        payoff parameters. Update own CCP to the implied logit best
        response.

    2.  Check convergence on joint (theta, CCP) vector.

## Usage

``` r
npl_game(
  data,
  game,
  agent_ss,
  agent_P,
  agent_state_vars,
  agent_action_vars,
  theta_init,
  npl_iter = 5L,
  lower = list(),
  upper = list(),
  control = list(),
  opts = bellman_opts(),
  parallel = FALSE,
  tol_theta = 1e-06
)
```

## Arguments

- data:

  A \`data.table\` with per-agent state/action columns and optional
  \`id_var\` / \`time_var\` columns.

- game:

  A \`ddcm_game_spec\` from \[new_game()\].

- agent_ss:

  Named list of per-agent \`ddcm_space\` objects.

- agent_P:

  Named list of per-agent \`ddcm_transitions\` objects.

- agent_state_vars:

  Named list of state variable column names per agent.

- agent_action_vars:

  Named list of action column names per agent.

- theta_init:

  Named list of starting parameter vectors per agent.

- npl_iter:

  Max NPL outer iterations. Default \`5L\`.

- lower, upper:

  Named lists of per-agent bounds (or scalar / vector, recycled to all
  agents).

- control:

  \[stats::nlminb()\] control list.

- opts:

  A \[bellman_opts()\] object.

- parallel:

  Logical. Use \`future.apply::future_lapply()\`. Default \`FALSE\`.
  \`future\` and \`future.apply\` must be installed when \`TRUE\`.

- tol_theta:

  Convergence tolerance on parameter vector (sup-norm). Default
  \`1e-6\`.

## Value

A list with fields \`theta\`, \`ccps\`, \`loglik\`, \`converged\`,
\`npl_iter_done\`, \`optimizer_list\`.
