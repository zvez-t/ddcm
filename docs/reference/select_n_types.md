# Select the number of types in a finite-mixture model via BIC

Fits \[ddcm_mixture()\] for \\K = 1, 2, \ldots,\\ \`max_types\` types
and selects the number with the lowest BIC. The fitted models for all K
are returned for inspection.

## Usage

``` r
select_n_types(
  data,
  formula,
  util_fn,
  theta_init_1type,
  beta,
  id_var = NULL,
  P = NULL,
  gamma_init_1type = NULL,
  transition_model = NULL,
  shared = list(),
  lower = -Inf,
  upper = Inf,
  lower_gamma = -Inf,
  upper_gamma = Inf,
  control = list(),
  em_control = list(),
  bellman_tol = 1e-10,
  bellman_iter = 10000L,
  inner_algo = "auto",
  engine = "auto",
  error_dist = "ev1",
  max_types = 4L,
  method = c("mle", "em"),
  perturb_sd = 0.1,
  seed = 42L,
  verbose = TRUE,
  ...
)
```

## Arguments

- data:

  Panel data. Passed to \[ddcm_mixture()\].

- formula:

  Model formula. Passed to \[ddcm_mixture()\].

- util_fn:

  Utility function. Passed to \[ddcm_mixture()\].

- theta_init_1type:

  Numeric vector of starting utility values for a \*\*single type\*\*.
  Replicated (with small Gaussian noise) for each additional type.

- beta:

  Discount factor. Passed to \[ddcm_mixture()\].

- id_var:

  Panel unit identifier column. Default \`NULL\`.

- P:

  Optional \`ddcm_transitions\` object. Default \`NULL\`.

- gamma_init_1type:

  Optional numeric vector of starting transition values for a single
  type, or \`NULL\`.

- transition_model:

  Optional \`"ddcm_transition_model"\`. Default \`NULL\`.

- shared:

  Named list of shared parameter names. Default \`list()\`.

- lower:

  Lower bounds on theta. Default \`-Inf\`.

- upper:

  Upper bounds on theta. Default \`Inf\`.

- lower_gamma:

  Lower bounds on gamma. Default \`-Inf\`.

- upper_gamma:

  Upper bounds on gamma. Default \`Inf\`.

- control:

  \`nlminb\` control list. Default \`list()\`.

- em_control:

  EM control list. Default \`list()\`.

- bellman_tol:

  Bellman convergence tolerance. Default \`1e-10\`.

- bellman_iter:

  Maximum Bellman iterations. Default \`10000L\`.

- inner_algo:

  Inner-loop algorithm. Default \`"auto"\`.

- engine:

  Compute engine. Default \`"auto"\`.

- error_dist:

  Error distribution. Default \`"ev1"\`.

- max_types:

  Maximum number of types to consider. Default \`4L\`.

- method:

  \`"mle"\` or \`"em"\`. Passed to \[ddcm_mixture()\].

- perturb_sd:

  Standard deviation of Gaussian noise added to \`theta_init_1type\`
  when replicating starting values across types. Default \`0.1\`.

- seed:

  Random seed for the perturbation. Default \`42L\`.

- verbose:

  Logical. Print progress. Default \`TRUE\`.

- ...:

  Additional arguments passed to \[ddcm_mixture()\].

## Value

An object of class \`"ddcm_type_selection"\` with elements:

- \`fits\`:

  Named list of \`"ddcm_mixture"\` objects for K = 1 to \`max_types\`.

- \`bic_table\`:

  \`data.frame\` with columns \`n_types\`, \`loglik\`, \`n_par\`,
  \`bic\`, \`aic\`.

- \`best_n_types\`:

  The K minimising BIC.

- \`best_fit\`:

  The best-BIC \`"ddcm_mixture"\` object.

## See also

\[ddcm_mixture()\]
