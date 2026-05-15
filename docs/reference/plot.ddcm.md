# Diagnostic plots for a fitted DDC model

Diagnostic plots for a fitted DDC model

## Usage

``` r
# S3 method for class 'ddcm'
plot(
  x,
  type = c("value", "policy", "transitions"),
  action = 1L,
  period = 1L,
  ...
)
```

## Arguments

- x:

  A \`"ddcm"\` object.

- type:

  Character. One of \`"value"\`, \`"policy"\`, \`"transitions"\`.

- action:

  Integer. Which action's transition matrix to show when \`type =
  "transitions"\`. Default \`1L\`.

- period:

  Integer. Which period to plot for finite-horizon models (ignored for
  infinite-horizon). Default \`1L\`.

- ...:

  Additional graphical parameters forwarded to the base-graphics
  function.

## Value

Invisibly returns \`x\`.
