# Contributing to ddcm

Thank you for taking the time to contribute!

## Reporting bugs

Use the **Bug report** issue template. The most helpful thing you can
provide is a minimal reproducible example
([`reprex::reprex()`](https://reprex.tidyverse.org/reference/reprex.html)
output is ideal) that triggers the problem, along with the estimator,
engine, and error distribution you were using.

## Requesting features

Use the **Feature request** template. For new estimators or solvers,
please include a reference (paper or textbook) and a sketch of the
proposed interface.

## Pull requests

1.  **Fork** the repository and create a branch from `main`.

2.  Make your changes, following the existing code style (see `.lintr`
    for the enforced rules).

3.  Add or update **tests** in `tests/testthat/`. All new exported
    behaviour must be covered.

4.  Run the full check locally:

    ``` r
    devtools::check()
    ```

    The PR will be blocked until CI passes with 0 errors, 0 warnings, 0
    notes.

5.  Update `NEWS.md` under the current development version heading.

6.  Open the PR against `main` and fill in the pull request template.

## Code style

`lintr` enforces the style rules declared in `.lintr`. You can run it
locally:

``` r
lintr::lint_package()
```

The most important conventions: - snake_case for all R identifiers. -
2-space indentation; no tabs. - Lines ≤ 100 characters. - Document every
exported function with roxygen2 (`@param`, `@return`, `@examples`).

## Adding a new solver

Follow the step-by-step guide in `vignettes/adding-a-solver.Rmd`. It
walks through every file that needs to be touched (`R/solver_*.R`,
`R/dispatch.R`, `man/`, `NEWS.md`, tests, and vignettes).

## Development setup

``` r
# Install development dependencies
remotes::install_deps(dependencies = TRUE)

# Compile Rcpp code
devtools::load_all()

# Run tests
devtools::test()

# Build pkgdown site locally
pkgdown::build_site()
```
