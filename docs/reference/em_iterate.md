# Fit finite-mixture weights by the EM algorithm

Runs the Expectation-Maximisation (EM) update for a finite mixture with
a fixed matrix of per-observation log-likelihood contributions by latent
type. This is the core building block for latent-type DDC extensions
where the type-specific component likelihood has already been evaluated.

## Usage

``` r
em_iterate(
  loglik_mat,
  weights_init = NULL,
  max_iter = 200L,
  tol = 1e-08,
  min_weight = 1e-08
)
```

## Arguments

- loglik_mat:

  Numeric matrix with \`n_obs\` rows and \`n_types\` columns. Entry
  \`(i, g)\` is the log-likelihood contribution of observation \`i\`
  under latent type \`g\`.

- weights_init:

  Optional numeric vector of initial mixture weights. Default \`NULL\`
  uses the uniform distribution.

- max_iter:

  Positive integer. Maximum EM iterations. Default \`200L\`.

- tol:

  Numeric convergence tolerance on the sup-norm of the weight update.
  Default \`1e-8\`.

- min_weight:

  Numeric floor applied to every weight before re-normalisation. Default
  \`1e-8\`.

## Value

An object of class \`"ddcm_em_types"\` with elements:

\* \`weights\` – fitted mixture weights \* \`posterior\` – \`n_obs x
n_types\` posterior responsibility matrix \* \`loglik\` – observed-data
log-likelihood at the solution \* \`path\` – log-likelihood sequence
across iterations \* \`iter\` – number of EM iterations \* \`converged\`
– logical flag
