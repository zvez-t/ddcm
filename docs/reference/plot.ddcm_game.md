# Plot per-agent CCP matrices as heatmaps

Produces one base-graphics image per agent showing the S × K CCP matrix
as a colour-coded heat map. Higher probabilities are darker.

## Usage

``` r
# S3 method for class 'ddcm_game'
plot(x, ...)
```

## Arguments

- x:

  A \`"ddcm_game"\` object.

- ...:

  Additional arguments passed to \[graphics::image()\].

## Value

Invisibly returns \`x\`.
