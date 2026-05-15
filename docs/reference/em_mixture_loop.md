# Run the EM-NFXP loop for finite-mixture estimation

Iterates between:

- E-step:

  Compute posterior type weights \\\tau\_{ik} = \pi_k \exp(\ell\_{ik}) /
  \sum\_{k'} \pi\_{k'} \exp(\ell\_{ik'})\\ via \[em_iterate()\].

- M-step:

  For each type \\k\\, maximise \\Q_k = \sum_i \tau\_{ik}
  \ell\_{ik}(\theta_k, \gamma_k)\\ using \`stats::nlminb()\` with a
  single Bellman inner loop per function evaluation. Then update
  \\\hat\pi_k = \bar\tau\_{\cdot k}\\.

## Usage

``` r
em_mixture_loop(
  theta_init_list,
  gamma_init_list,
  weights_init,
  util_fn,
  P,
  S,
  K,
  beta,
  action_levels,
  transition_model,
  obs_info,
  spec = NULL,
  shared = list(),
  lower_list = NULL,
  upper_list = NULL,
  lower_gamma_list = NULL,
  upper_gamma_list = NULL,
  em_control = list(),
  opts = bellman_opts()
)
```

## Arguments

- theta_init_list:

  List of K numeric vectors of starting utility values.

- gamma_init_list:

  List of K numeric vectors of starting transition values, or \`NULL\`.

- weights_init:

  Numeric vector of K initial mixing probabilities.

- util_fn:

  Utility closure.

- P:

  A \`ddcm_transitions\` object.

- S, K:

  State and action counts.

- beta:

  Discount factor.

- action_levels:

  Character vector of action levels.

- transition_model:

  Optional \`"ddcm_transition_model"\` spec.

- obs_info:

  Output of \[\`.extract_obs_indices()\`\].

- lower_list, upper_list:

  Lists of K bound vectors for theta.

- lower_gamma_list, upper_gamma_list:

  Lists of K bound vectors for gamma.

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

  :   Warn when any type weight drops below this threshold. Default
      \`0.01\`.

  \`drop_empty_types\`

  :   Not yet implemented; reserved for future use. Default \`FALSE\`.

  \`mstep_control\`

  :   \`nlminb\` control list for the M-step.

- opts:

  A \[bellman_opts()\] object bundling all Bellman tuning parameters.
  See \[bellman_opts()\] for full documentation and defaults.

## Value

A list with:

- \`theta_list\`:

  List of K estimated theta vectors.

- \`gamma_list\`:

  List of K estimated gamma vectors (or NULLs).

- \`weights\`:

  K mixing probabilities.

- \`loglik_mat\`:

  n_indiv - K matrix of per-individual type LLs.

- \`posterior\`:

  n_indiv - K posterior type-probability matrix.

- \`loglik\`:

  Scalar observed-data log-likelihood.

- \`ll_path\`:

  Vector of observed-data LL across EM iterations.

- \`iter\`:

  Number of completed EM iterations.

- \`converged\`:

  Logical convergence flag.

- \`theta_path\`:

  List of K matrices (n_iter \\\times\\ p_theta) tracking per-type
  parameter evolution across EM iterations.

- \`weight_path\`:

  n_iter \\\times\\ K matrix of mixing weights.

- \`aitken_path\`:

  Numeric vector of Aitken \\\ell\_\infty\\ estimates; \`NA\` for
  iterations with insufficient history or numerically degenerate
  denominators.

- \`convergence_criteria\`:

  Named list recording which criteria triggered convergence:
  \`ll_converged\`, \`param_converged\`, \`weight_converged\`,
  \`aitken_converged\`, \`iter\`.
