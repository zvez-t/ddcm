# Validate an approximate value-function specification

Validate an approximate value-function specification

## Usage

``` r
check_approx_vf(spec)
```

## Arguments

- spec:

  A list produced by the user or by the default constructor inside
  \`ddcm()\`. Must contain at least the \`method\` element. All other
  elements receive defaults when absent.

  Recognised fields:

  \`method\`

  :   One of \`"linear"\`, \`"gam"\`, \`"gp"\`, \`"nn"\`.

  \`n_grid\`

  :   Number of grid points M to sample per iteration.

  \`tol\`

  :   Sup-norm convergence threshold. Default \`1e-4\`.

  \`max_iter\`

  :   Maximum iterations. Default \`200L\`.

  \`sampling\`

  :   Grid-point sampling strategy. One of: \`"uniform"\` (default) —
      simple random sample; \`"stratified"\` — one point per equal
      stratum of the state index, guaranteeing coverage of the full
      state-space range; \`"lhs"\` — Latin hypercube sample, better
      space-filling for smooth value functions; \`"adaptive"\` —
      resample proportionally to the per-state residual \`\|V_new -
      V_old\|\` after the first iteration, concentrating evaluation
      where the approximation is changing fastest.

  \`formula\`

  :   (\`"gam"\` only) Custom \`mgcv::gam\` formula.

  \`n_epochs\`,\`hidden\`,\`lr\`,\`batch_size\`

  :   (\`"nn"\` only) Network training hyper-parameters.

## Value

Invisibly returns the validated (and filled-with-defaults) list.
