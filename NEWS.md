# ddc 0.1.0 (development)

* Initial package skeleton.
* Added input validation helpers: `stop_ddcm()`, `check_formula()`,
  `check_data()`, `check_discount()`, `check_horizon()`,
  `check_positive_integer()`, and `check_algorithm()`.
* Declared `utils::globalVariables()` for all `data.table` column names used
  across state-space, transition, and solver modules.
* Added `discretize()`: bins continuous state variables onto a finite grid
  using quantile-based or explicit cutpoints.
* Added `build_state_space()`: enumerates unique state combinations and
  assigns stable 1-indexed `state_id` keys; supports sparse-state filtering
  via `min_obs`.
* Added `impute_panel()`: fills integer-time gaps in unbalanced panels by
  linear interpolation of numeric columns.
* Added `estimate_transitions()`: estimates empirical `P(s' | s, a)` from
  panel data and returns a named list of sparse `dgCMatrix` objects (one per
  action level), with a `print.ddcm_transitions` S3 method.
* Added `ddc()`: high-level entry point with formula interface
  (`choice ~ sv1 + sv2 | time`).  Orchestrates discretisation, state-space
  construction, transition estimation, algorithm dispatch, and solving.
  Returns a unified `"ddc"` S3 object.
* Added `ddc_dispatch()`: auto-selects NFXP (small state spaces) or CCP
  (large state spaces) based on a configurable `ccp_threshold`.
* Added `ddc_solve_finite()`: finite-horizon DDC via backward induction +
  MLE outer loop using `nlminb`.
* Added S3 methods for `"ddc"` objects: `print`, `summary`, `coef`,
  `logLik`, `predict`, and `simulate`.
  - `predict.ddc()` returns per-observation choice probabilities or value
    functions; supports out-of-sample `newdata`.
  - `simulate.ddc()` forward-simulates agent trajectories under the
    estimated policy and returns a `data.table`.
