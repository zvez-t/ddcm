# Select grid or sample points for the approximator

Returns a set of state indices (rows of the state-space table) at which
the Bellman operator will be evaluated exactly. When \`n_grid \>=
n_states\` all states are selected (degenerates to exact VFI with an
approximation step).

## Usage

``` r
.sample_grid_points(
  n_states,
  n_grid,
  seed = 42L,
  strategy = "uniform",
  prev_errors = NULL
)
```

## Arguments

- n_states:

  Integer. Total number of states.

- n_grid:

  Integer. Maximum number of sample points.

- seed:

  Integer. Random seed for reproducibility.

## Value

Integer vector of row indices into the state-space table.
