# Validate a `ddcm_hmm_obs` observation model

Validate a `ddcm_hmm_obs` observation model

## Usage

``` r
check_hmm_obs(obs_model, S = NULL)
```

## Arguments

- obs_model:

  Object to validate; must be a \`"ddcm_hmm_obs"\` list.

- S:

  Optional integer. Structural state-space size. If supplied, matrix
  dimensions are checked against \`S\`.

## Value

Invisibly returns \`obs_model\`.
