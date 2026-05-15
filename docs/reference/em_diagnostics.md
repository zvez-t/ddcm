# Extract EM convergence diagnostics from a fitted finite-mixture DDC model

Returns the iteration-level diagnostic paths stored on a
\`"ddcm_mixture"\` object fitted with \`method = "em"\`. Returns
\`NULL\` invisibly when the object was fitted with MLE.

## Usage

``` r
em_diagnostics(object, ...)

# S3 method for class 'ddcm_mixture'
em_diagnostics(object, ...)
```

## Arguments

- object:

  A \`"ddcm_mixture"\` object.

- ...:

  Ignored.

## Value

A named list with elements:

- \`theta_path\`:

  List of K matrices (n_iter \\\times\\ p_theta) recording per-type
  utility parameter values at each EM iteration.

- \`weight_path\`:

  n_iter \\\times\\ K matrix of mixing weights.

- \`aitken_path\`:

  Numeric vector of Aitken \\\ell\_\infty\\ estimates; \`NA\` for
  iterations with insufficient history.

- \`convergence_criteria\`:

  Named list: \`ll_converged\`, \`param_converged\`,
  \`weight_converged\`, \`aitken_converged\`, \`iter\`.

Returns \`NULL\` invisibly when the object was fitted with \`method =
"mle"\`.

## See also

\[ddcm_mixture()\], \[em_iterate()\]
