# Extract per-agent parameters from a fitted game model

Extract per-agent parameters from a fitted game model

## Usage

``` r
# S3 method for class 'ddcm_game'
coef(object, agent = NULL, ...)
```

## Arguments

- object:

  A \`"ddcm_game"\` object.

- agent:

  Character scalar. When supplied, returns only that agent's parameter
  vector. Default \`NULL\` returns the full named list.

- ...:

  Ignored.

## Value

A named list of parameter vectors (or a single vector when \`agent\` is
specified).
