# Validate and normalise a shock-process specification

Accepts either \`NULL\` (meaning iid current-period shocks), or a named
list describing how latent shocks should be generated.

## Usage

``` r
check_shock_process(shock_process, n_actions = NULL)
```

## Arguments

- shock_process:

  Named list or \`NULL\`.

- n_actions:

  Optional integer. When supplied, dimension checks are applied to any
  covariance/correlation or type-mean objects.

## Value

A normalised list.

## Details

Supported process types are: \* \`"iid"\` – independent draws per period
and action \* \`"correlated"\` – correlated multivariate normal draws
across actions \* \`"ar1"\` – serially correlated Normal innovations
with AR(1) persistence \* \`"latent_types"\` – finite mixture of
persistent latent types
