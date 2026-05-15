# Validate a game specification object

Called internally by \[ddcm_game()\] before estimation. Users can also
call it manually to verify a game spec prior to running potentially slow
optimisations.

## Usage

``` r
check_game(game)
```

## Arguments

- game:

  A \`"ddcm_game_spec"\` object from \[new_game()\].

## Value

Invisibly returns \`game\` if valid; throws a \`ddcm_error\` otherwise.
