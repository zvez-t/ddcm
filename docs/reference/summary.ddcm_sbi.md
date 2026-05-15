# Summarise a trained SBI model

Summarise a trained SBI model

## Usage

``` r
# S3 method for class 'ddcm_sbi'
summary(
  object,
  dt = NULL,
  n_samples = 2000L,
  probs = c(0.025, 0.25, 0.5, 0.75, 0.975),
  ...
)
```

## Arguments

- object:

  A \`"ddcm_sbi"\` object.

- dt:

  Optional observed dataset. When supplied, posterior samples are drawn
  and a credible-interval table is printed.

- n_samples:

  Positive integer. Posterior draws when \`dt\` is given. Default
  \`2000L\`.

- probs:

  Quantile probabilities for the credible interval table. Default
  \`c(0.025, 0.25, 0.5, 0.75, 0.975)\`.

- ...:

  Ignored.

## Value

Invisibly returns a named list with \`\$tbl\` (data frame of posterior
quantiles) when \`dt\` is supplied; otherwise returns a metadata list.
