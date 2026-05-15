# Fixed-point MPE CCP iteration

Iterates the mutual best-response mapping until all agents' CCP matrices
converge. At each iteration each agent solves its individual value
function — treating the other agents' CCPs as fixed — and updates its
own CCP to the implied best-response logit CCP.

This function computes equilibrium CCPs given \*known\* payoff
parameters (e.g. at the solution of NPPL or BBL). It is called
internally by \[npl_game()\] and \[check_equilibrium()\].

## Usage

``` r
compute_mpe(
  theta_list,
  game,
  agent_P,
  n_states,
  ccp_init = NULL,
  tol = 1e-08,
  max_iter = 500L
)
```

## Arguments

- theta_list:

  Named list of per-agent parameter vectors.

- game:

  A \`ddcm_game_spec\` from \[new_game()\].

- agent_P:

  Named list of per-agent \`ddcm_transitions\` objects.

- n_states:

  Integer vector (length N) or single integer. Number of states per
  agent.

- ccp_init:

  Optional named list of initial S × K CCP matrices. \`NULL\` (default)
  uses equal-probability initialisation.

- tol:

  Convergence tolerance (sup-norm). Default \`1e-8\`.

- max_iter:

  Maximum iterations. Default \`500L\`.

## Value

A named list with elements:

- \`ccps\`:

  Named list of per-agent S × K CCP matrices.

- \`converged\`:

  Logical.

- \`iter\`:

  Number of iterations performed.

- \`max_dev\`:

  Supremum norm of the final CCP update.
