# Set the number of OpenMP threads used by ddcm C++ parallel regions

Calls \`omp_set_num_threads(n)\` when the package was compiled with
OpenMP support. On platforms without OpenMP (e.g. some macOS CRAN
builders) the call is a no-op and the function returns \`1L\` invisibly.

## Usage

``` r
omp_set_threads(n)
```

## Arguments

- n:

  Positive integer. Number of threads.

## Value

Invisibly returns the number of threads that will be used (\`n\` when
OpenMP is available, \`1L\` otherwise).

## Details

Users should call \[ddcm_parallel_plan()\] rather than this function
directly.
