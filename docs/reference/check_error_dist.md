# Validate the `error_dist` argument

Accepts either a plain character string (\`"ev1"\`, \`"normal"\`,
\`"gev"\`, or \`"custom"\`) or a structured list produced by
\[make_error_dist()\]. Throws an informative \`"ddcm_error"\` for
anything else.

## Usage

``` r
check_error_dist(error_dist)
```

## Arguments

- error_dist:

  A character scalar or a \`"ddcm_error_dist"\` list.

## Value

Invisibly returns the validated \`error_dist\`.
