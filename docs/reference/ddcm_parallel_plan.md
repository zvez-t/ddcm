# Configure parallel execution for ddcm

Sets the number of worker threads used by \`ddcm\` at two levels:

## Usage

``` r
ddcm_parallel_plan(workers = 1L, r_plan = TRUE)
```

## Arguments

- workers:

  Positive integer. Number of parallel workers. \`1L\` restores
  single-threaded execution (CRAN-safe default). The value is silently
  capped at \`detectCores() - 1\` to keep at least one core free for the
  OS and other processes.

- r_plan:

  Logical. If \`TRUE\` (default) and \`workers \> 1L\`, call
  \`future::plan("multisession", workers = workers)\` so that
  \`future_lapply()\` calls use forked/async processes. Set to \`FALSE\`
  to manage the \`future\` plan yourself (e.g. when using a cluster or
  when \`future::plan()\` has already been set).

## Value

Invisibly returns a named integer vector \`c(omp_threads = \<n\>,
r_workers = \<n\>)\` reporting the active settings after the call.

## Details

- C++ / OpenMP:

  Controls row-parallel Bellman operators (\`emax_ev1_inplace\`,
  \`softmax_rows_inplace\`, \`policy_utility\`, \`policy_eval_step\`),
  the Monte Carlo Emax functions (\`emax_mc_cpp\`, \`emax_normal_cpp\`,
  \`ccp_normal_cpp\`), and the HMM panel log-likelihood
  (\`hmm_panel_loglik_cpp\`).

- R / future.apply:

  Controls type loops in the finite-mixture EM (\`ddcm_mixture()\`),
  iteration loops in \`monte_carlo_study()\`, simulation budget in
  \`sbi_simulate()\`, and agent loops in \`npl_game()\`.

The default everywhere is \`workers = 1L\` (single-threaded), which is
fully CRAN-compatible and reproducible on all platforms.

## Thread safety

C++ parallel regions use \`#pragma omp parallel for\` with \`#ifdef
\_OPENMP\` guards; on platforms without OpenMP the regions execute
serially and the function returns \`1L\` invisibly. R-level parallelism
uses \`future.apply::future_lapply()\` with \`future::multisession\` (or
whatever plan the user has already configured via \`future::plan()\`).

## See also

\[omp_set_threads()\], \[omp_get_threads()\]

## Examples

``` r
if (FALSE) { # \dontrun{
# Use 4 cores for both C++ and R loops
ddcm_parallel_plan(workers = 4L)

# Restore single-threaded default
ddcm_parallel_plan(workers = 1L)

# Set C++ threads only (manage future plan separately)
ddcm_parallel_plan(workers = 4L, r_plan = FALSE)
} # }
```
