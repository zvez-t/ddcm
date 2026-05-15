# Convert a fitted object to a \`"ddcm"\` model

Generic function for converting fitted model objects to a standard
\`"ddcm"\` object so that downstream methods such as \`predict()\`,
\`simulate()\`, \`coef()\`, and \`vcov()\` can be applied.

## Usage

``` r
as.ddcm(x, ...)
```

## Arguments

- x:

  A fitted model object.

- ...:

  Additional arguments passed to methods.

## Value

A \`"ddcm"\` object.
