# Conditional choice probabilities under normal errors — Monte Carlo

For each state s and action a estimates \\P(a \mid s) \approx
\frac{1}{R}\sum\_{r=1}^{R} \mathbf{1}\\\bigl\[a = \arg\max_k v(s,k) +
\varepsilon_k^{(r)}\bigr\]\\ with \\\varepsilon^{(r)} \sim
\mathcal{N}(0,\sigma^2 I_K)\\. Antithetic variates are used to reduce
Monte Carlo variance.

## Usage

``` r
ccp_normal_cpp(v, R = 500L, sigma = 1, seed = 42L)
```

## Arguments

- v:

  Numeric matrix, S × K. Choice-specific values.

- R:

  Number of Monte Carlo draws. Default \`500\`.

- sigma:

  Standard deviation of the normal shock. Default \`1.0\`.

- seed:

  Integer random seed. Default \`42\`.

## Value

Numeric matrix, S × K, row-stochastic (rows sum to 1).
