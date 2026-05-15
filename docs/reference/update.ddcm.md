# Re-estimate a DDC model with modified arguments

Re-evaluates the original \`ddcm()\` call with any supplied arguments
substituted. Requires that the data object named in the original call is
still available in the calling environment (standard R behaviour,
identical to \[update.lm()\]).

## Usage

``` r
# S3 method for class 'ddcm'
update(object, ..., evaluate = TRUE)
```

## Arguments

- object:

  A \`"ddcm"\` object.

- ...:

  Named arguments to override in the original \`ddcm()\` call. Common
  uses: \`algorithm\`, \`beta\`, \`horizon\`, \`npl_iter\`, \`breaks\`,
  \`control\`.

- evaluate:

  Logical. If \`TRUE\` (default) the updated call is evaluated and the
  new \`"ddcm"\` object returned. If \`FALSE\`, the updated
  (unevaluated) \[call\] is returned invisibly.

## Value

A new \`"ddcm"\` object, or an unevaluated \`call\` if \`evaluate =
FALSE\`.

## Details

By default, the current estimates are used as starting values
(\`theta_init\`) so the optimiser warm-starts from a good point.

## Examples

``` r
if (FALSE) { # \dontrun{
fit_nfxp <- ddcm(choice ~ mileage_bin | t, data = dt, ...)
# Switch algorithm without rebuilding state space data
fit_ccp  <- update(fit_nfxp, algorithm = "ccp")
# Change discount factor
fit_b95  <- update(fit_nfxp, beta = 0.95)
} # }
```
