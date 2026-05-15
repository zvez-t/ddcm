# Specify a prior distribution for a DDC utility parameter

Constructs a prior specification for one scalar parameter that is
consumed by \[ddcm_bayes()\]. Pass a list of \`make_prior()\` calls as
the \`prior\` argument to set per-parameter priors. Parameters without
an explicit prior receive a weakly-informative \`Normal(0, 10)\`
default.

## Usage

``` r
make_prior(param, dist = "normal", ...)
```

## Arguments

- param:

  Character scalar. Name of the parameter as it appears in
  \`names(theta_init)\`.

- dist:

  Character scalar. One of \`"normal"\`, \`"student_t"\`, \`"cauchy"\`,
  or \`"uniform"\`.

- ...:

  Distribution hyperparameters passed by name:

  \`mean\`, \`sd\`

  :   For \`"normal"\` (defaults: 0, 10).

  \`df\`, \`location\`, \`scale\`

  :   For \`"student_t"\` (defaults: 3, 0, 2.5).

  \`location\`, \`scale\`

  :   For \`"cauchy"\` (defaults: 0, 2.5).

  \`lower\`, \`upper\`

  :   For \`"uniform"\` (defaults: -Inf, Inf).

## Value

A list of class \`"ddcm_prior"\`.

## See also

\[ddcm_bayes()\]

## Examples

``` r
make_prior("cost", "normal", mean = 0, sd = 5)
#> <ddcm_prior> cost ~ normal(mean = 0, sd = 5)
make_prior("RC",   "student_t", df = 3, location = -9, scale = 2)
#> <ddcm_prior> RC ~ student_t(df = 3, location = -9, scale = 2)
```
