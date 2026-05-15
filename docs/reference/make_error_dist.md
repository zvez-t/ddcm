# Construct a parameterised error distribution object

Returns a structured list understood by \[emax_fn()\] and \[ccp_fn()\],
plus all solver functions that accept an \`error_dist\` argument. Prefer
this constructor over building the list by hand.

## Usage

``` r
make_error_dist(
  type = c("ev1", "normal", "gev", "custom", "nonsep"),
  sigma = 1,
  R = 500L,
  seed = 42L,
  lambda = 1,
  emax_fn = NULL,
  ccp_fn = NULL,
  process = "iid",
  base_dist = "normal",
  draws = NULL,
  corr = NULL,
  rho = 0,
  type_weights = NULL,
  type_means = NULL,
  type_sds = NULL,
  antithetic = TRUE,
  quasi = FALSE
)
```

## Arguments

- type:

  Character. One of \`"ev1"\` (default), \`"normal"\`, \`"gev"\`,
  \`"custom"\`, or \`"nonsep"\`.

- sigma:

  Numeric. Standard deviation of the normal shock. Used when \`type =
  "normal"\`. Default \`1.0\`.

- R:

  Integer. Monte Carlo draws for the normal estimator. Used when \`type
  = "normal"\`. Default \`500L\`.

- seed:

  Integer. Random seed for Monte Carlo draws. Used when \`type =
  "normal"\`. Default \`42L\`.

- lambda:

  Numeric in (0, 1\]. GEV nest correlation parameter. Used when \`type =
  "gev"\`. \`lambda = 1\` recovers standard logit. Default \`1.0\`.

- emax_fn:

  Function. User-supplied Emax function \`function(v, ...)\`. Required
  when \`type = "custom"\`.

- ccp_fn:

  Function. User-supplied CCP function \`function(v, ...)\`. Required
  when \`type = "custom"\`.

- process:

  Character. Shock process used when \`type = "nonsep"\`. One of
  \`"iid"\`, \`"correlated"\`, \`"ar1"\`, or \`"latent_types"\`.

- base_dist:

  Character. Underlying innovation family for \`type = "nonsep"\`. One
  of \`"normal"\` (default) or \`"ev1"\`.

- draws:

  Optional matrix or array of pre-supplied shock draws used when \`type
  = "nonsep"\`.

- corr:

  Optional action-correlation matrix used when \`type = "nonsep"\` and
  \`process\` is \`"correlated"\` or \`"ar1"\`.

- rho:

  Numeric scalar in (-1, 1). AR(1) persistence parameter used when
  \`type = "nonsep"\` and \`process = "ar1"\`.

- type_weights, type_means, type_sds:

  Mixture parameters used when \`type = "nonsep"\` and \`process =
  "latent_types"\`.

- antithetic, quasi:

  Logical toggles controlling Monte Carlo draw construction for \`type =
  "nonsep"\`.

## Value

A list of class \`"ddcm_error_dist"\` that can be passed directly to the
\`error_dist\` argument of \[ddcm()\], \[nfxp_solve()\],
\[ccp_solve()\], and \[bellman_operator()\].

## Examples

``` r
# Probit with sigma = 0.8 and 1000 MC draws
ed <- make_error_dist("normal", sigma = 0.8, R = 1000L)

# GEV with correlation lambda = 0.7 (nested logit)
ed_gev <- make_error_dist("gev", lambda = 0.7)

# Custom: supply both functions
my_emax <- function(v, ...) rowSums(v * exp(v) / rowSums(exp(v)))  # not real
my_ccp  <- function(v, ...) {
  e <- exp(v); e / rowSums(e)
}
ed_custom <- make_error_dist("custom", emax_fn = my_emax, ccp_fn = my_ccp)
```
