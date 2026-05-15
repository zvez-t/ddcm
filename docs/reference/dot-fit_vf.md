# Fit or re-fit a value-function approximator

Given \`n_pts\` sample points \`(s_j, V_j)\` updates the approximator so
that \[predict_vf()\] returns fitted values at arbitrary states.

## Usage

``` r
.fit_vf(approx, pts_idx, V_pts)
```

## Arguments

- approx:

  A \`"ddcm_vf_approx"\` object from \[make_vf_approximator()\].

- pts_idx:

  Integer vector of row indices into \`approx\$state_features\`
  identifying the sample points (length M).

- V_pts:

  Numeric vector of length M giving the Bellman-operator targets at
  those sample points.

## Value

The updated \`"ddcm_vf_approx"\` object with a fitted model stored in
\`approx\$fitted\`.
