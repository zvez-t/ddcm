# Summarise a fitted DDC model

Returns a \`"summary.ddcm"\` object that is auto-printed with a
formatted coefficient table (including standard errors and
z-statistics), model dimensions, AIC, BIC, and convergence status.

## Usage

``` r
# S3 method for class 'ddcm'
summary(object, vcov. = TRUE, ...)
```

## Arguments

- object:

  A \`"ddcm"\` object.

- vcov.:

  Logical. If \`TRUE\` (default) the observed information matrix is
  numerically inverted to produce standard errors, z-values, and
  p-values. Set to \`FALSE\` for a faster summary showing only point
  estimates.

- ...:

  Ignored.

## Value

An object of class \`"summary.ddcm"\`. Key fields: \`\$coef_tbl\`,
\`\$loglik\`, \`\$aic\`, \`\$bic\`, \`\$vcov\`, \`\$n_obs\`,
\`\$n_states\`, \`\$n_actions\`, \`\$converged\`.
