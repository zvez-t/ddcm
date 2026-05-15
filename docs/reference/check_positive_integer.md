# Assert that \`x\` is a single positive integer

Assert that \`x\` is a single positive integer

## Usage

``` r
check_positive_integer(x, name = deparse(substitute(x)))
```

## Arguments

- x:

  The value to check.

- name:

  The argument name to include in the error message.

## Value

Invisibly returns \`as.integer(x)\`.
