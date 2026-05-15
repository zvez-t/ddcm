# Route a game algorithm string through check_algorithm

Helper called by ddcm_game() to validate the \`algorithm\` argument.
Returns the validated string or throws a ddcm_error.

## Usage

``` r
ddcm_dispatch_game(algorithm)
```

## Arguments

- algorithm:

  Character scalar: \`"npl_game"\` or \`"bbl"\`.
