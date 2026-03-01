# ddc 0.1.0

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
