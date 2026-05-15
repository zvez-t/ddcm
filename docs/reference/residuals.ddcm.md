# Generalised residuals from a fitted DDC model

Returns the difference between observed choice indicators and predicted
conditional choice probabilities.

## Usage

``` r
# S3 method for class 'ddcm'
residuals(object, type = c("response", "pearson"), ...)
```

## Arguments

- object:

  A \`"ddcm"\` object.

- type:

  Character. \`"response"\` (default) returns the raw matrix
  \\1\[a\_{it}=k\] - \hat{P}(k \mid s\_{it};\hat\theta)\\. \`"pearson"\`
  standardises each cell by \\\sqrt{\hat{P}(1-\hat{P})}\\.

- ...:

  Ignored.

## Value

An \\n \times K\\ numeric matrix. Column names are the original action
labels.
