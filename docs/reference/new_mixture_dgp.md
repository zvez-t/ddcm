# Declare a finite-mixture structural DGP

Creates a \`"ddcm_mixture_dgp"\` object - a convex combination of
\`"ddcm_dgp"\` components. When passed to \[simulate_dgp()\], each agent
is independently drawn to a type from the mixing distribution, then
simulated under that type's structural DGP.

## Usage

``` r
new_mixture_dgp(dgp_list, weights)
```

## Arguments

- dgp_list:

  A named list of \`"ddcm_dgp"\` objects (each created with
  \[new_dgp()\]). All DGPs must have the same state-space and
  action-space dimensions.

- weights:

  Numeric vector of length \`length(dgp_list)\`. Mixing probabilities;
  need not sum to 1 (they are normalised internally). Each element must
  be strictly positive.

## Value

An object of class \`c("ddcm_mixture_dgp", "ddcm_dgp")\` that can be
passed to \[simulate_dgp()\] and \[solve_dgp()\].

## See also

\[new_dgp()\], \[simulate_dgp()\], \[ddcm_mixture()\]

## Examples

``` r
if (FALSE) { # \dontrun{
dgp1 <- new_dgp(util_fn = util_fn,
                theta = c(cost = -0.08, RC = -7.0),
                transitions = P_list, beta = 0.9)
dgp2 <- new_dgp(util_fn = util_fn,
                theta = c(cost = -0.20, RC = -12.0),
                transitions = P_list, beta = 0.9)
mix_dgp <- new_mixture_dgp(
  dgp_list = list(type1 = dgp1, type2 = dgp2),
  weights  = c(0.70, 0.30)
)
syn <- simulate_dgp(mix_dgp, n_agents = 300, n_periods = 60)
} # }
```
