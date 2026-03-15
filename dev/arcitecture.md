ddcm/
├── DESCRIPTION               # Package metadata and dependencies.
├── NAMESPACE                 # Exports, S3 registrations, useDynLib, importFrom(Rcpp).
├── NEWS.md                   # Version history and changelog.
├── configure                 # Build-time opt-out: --configure-args="--without-rcpp"
│                             #   writes a no-source Makevars for pure-R installs.
├── src/
│   ├── Makevars              # Compiler flags: -DARMA_USE_LAPACK/BLAS.
│   │                         #   Overwritten by configure at install time.
│   ├── bellman.cpp           # All 12 C++ inner-loop Bellman solvers:
│   │                         #   vfi_iterate_cpp()              — standard contraction
│   │                         #   howard_iterate_cpp()           — policy iteration
│   │                         #   aitken_iterate_cpp()           — Aitken Δ² extrapolation
│   │                         #   steffensen_iterate_cpp()       — Steffensen residual extrap.
│   │                         #   squarem_iterate_cpp()          — SQUAREM (Varadhan & Roland 2008)
│   │                         #   anderson_iterate_cpp()         — Anderson mixing (m-step window)
│   │                         #   epsilon_iterate_cpp()          — Wynn ε / Shanks transform
│   │                         #   newton_mpi_iterate_cpp()       — Modified Policy Iteration
│   │                         #   sor_iterate_cpp()              — Successive over-relaxation
│   │                         #   randomized_iterate_cpp()       — Randomised async partial sweeps
│   │                         #   multigrid_iterate_cpp()        — Two-level coarse-to-fine
│   │                         #   concave_monotone_iterate_cpp() — Monotone-policy argmax bounding
│   │                         #   bellman_prebuilt_cpp()         — prebuilt SpMat cache VFI
│   │                         #   howard_prebuilt_cpp()          — prebuilt SpMat cache Howard PI
│   │                         #   pack_transitions_cpp()         — XPtr cache builder
│   ├── loglik.cpp            # C++ vectorised log-likelihood: row-wise LSE normaliser,
│   │                         #   sums v(s,a) - LSE[s] across observations.
│   │                         #   Exports: ddcm_loglik_cpp().
│   ├── emax.cpp              # Standalone Emax functions for generalised error distributions.
│   │                         #   Exports: emax_ev1_cpp(), emax_normal_cpp() (placeholder).
│   └── RcppExports.cpp       # Auto-generated Rcpp symbol registration — do not edit.
├── R/
│   ├── ddcm.R                # Main entry point: ddcm(), new_ddcm(), parse_ddcm_formula().
│   │                         #   Exposes engine = "auto"|"cpp"|"r" and
│   │                         #   inner_algo = "auto"|"vfi"|"howard"|... (12 values) to callers.
│   ├── dispatch.R            # Algorithm selection: ddcm_dispatch(), ddcm_solve_infinite(),
│   │                         #   ddcm_solve_finite() — threads engine and inner_algo through;
│   │                         #   all 12 inner_algo values validated here.
│   ├── solver_nfxp.R         # Nested Fixed Point: nlminb outer loop; uses bellman_operator()
│   │                         #   and ddcm_loglik_cpp() / pure-R loglik depending on engine.
│   ├── solver_ccp.R          # Conditional Choice Probabilities / NPL: Hotz-Miller inversion,
│   │                         #   pseudo-likelihood; C++ loglik on cpp path.
│   ├── solver_bellman.R      # Core Bellman utilities:
│   │                         #
│   │                         #   .ddcm_rcpp_loaded()           — probes native symbol at runtime.
│   │                         #   .resolve_engine()             — maps "auto"/"cpp"/"r" → concrete.
│   │                         #
│   │                         #   bellman_operator()            — dispatcher: selects one of the
│   │                         #                                   12 inner-loop algorithms; handles
│   │                         #                                   "auto" heuristic (S≤50→howard,
│   │                         #                                   S≤500→squarem, S>500→anderson);
│   │                         #                                   passes algo-specific params via
│   │                         #                                   explicit formals + do.call().
│   │                         #
│   │                         #   Pure-R implementations (12 functions):
│   │                         #     bellman_iterate_r_ref()     — reference VFI (testing only)
│   │                         #     .bellman_howard_r()         — Howard PI (greedy CCP + solve)
│   │                         #     bellman_aitken_r()          — Aitken Δ² w/ test-step guard
│   │                         #     bellman_steffensen_r()      — Steffensen w/ test-step guard
│   │                         #     bellman_squarem_r()         — SQUAREM w/ monotone safeguard
│   │                         #     bellman_anderson_r()        — Anderson mixing (m-window QP)
│   │                         #     bellman_epsilon_r()         — Wynn epsilon
│   │                         #     bellman_newton_mpi_r()      — Modified Policy Iteration
│   │                         #     bellman_sor_r()             — SOR Gauss-Seidel
│   │                         #     bellman_randomized_r()      — Randomised async sweeps
│   │                         #     bellman_multigrid_r()       — Two-level multigrid warm start
│   │                         #     bellman_concave_monotone_r()— Monotone argmax bounding
│   │                         #
│   │                         #   bellman_finite()              — finite-horizon backward induction.
│   │                         #   emax_logsum()                 — pure-R log-sum-exp + Euler const.
│   │                         #   compute_ev()                  — S×K expected continuation values.
│   ├── state_space.R         # build_state_space() → "ddcm_space"; discretize(); impute_panel().
│   ├── transitions.R         # estimate_transitions() → sparse dgCMatrix list ("ddcm_transitions").
│   ├── methods.R             # S3 methods for "ddcm": print, summary (with SEs/AIC/BIC), coef,
│   │                         #   logLik, predict, simulate, vcov, nobs, residuals, plot, update.
│   │                         # S3 methods for "ddcm_sim": print, summary, plot.
│   ├── domain.R              # Domain generics: value_function(), policy_function(), update().
│   ├── utils.R               # Input validation: stop_ddcm(), check_formula(), check_data(),
│   │                         #   check_discount(), check_horizon(), check_positive_integer(),
│   │                         #   check_algorithm(), check_util_fn().
│   ├── utility.R             # Utility specification module:
│   │                         #   check_util_spec()       — classifies spec as "function",
│   │                         #                             "formula", or "list".
│   │                         #   make_util_fn()          — converts any spec to a standard
│   │                         #                             function(theta, S, K) → S×K matrix.
│   │                         #   .make_state_action_df() — S×K expanded state-action table.
│   │                         #   .clean_model_colnames() — renames (Intercept) → intercept.
│   │                         #   .check_util_colnames()  — validates theta names against
│   │                         #                             design-matrix columns.
│   ├── globals.R             # utils::globalVariables() to silence data.table CMD check warnings.
│   ├── RcppExports.R         # Auto-generated R wrappers for all C++ functions — do not edit.
│   └── zzz.R                 # @useDynLib / @importFrom Rcpp tags (survive devtools::document()).
│                             # .onAttach(): prints engine-status message (interactive only).
├── tests/
│   ├── testthat.R            # Test suite initialisation.
│   └── testthat/
│       ├── test-ddc.R          # Integration tests for ddcm() — NFXP, CCP, finite/infinite
│       │                       #   horizon, all S3 and domain methods.
│       ├── test-bellman.R      # Unit tests for Bellman operator and VFI convergence.
│       ├── test-bellman-accel.R# Unit tests for all 10 acceleration algorithms in pure-R:
│       │                       #   convergence to the VFI fixed point (2-state and 20-state),
│       │                       #   V_init agnosticism, max_iter warnings, engine=cpp parity.
│       ├── test-rcpp.R         # C++ acceleration tests: engine detection, numerical equivalence
│       │                       #   (C++ vs pure-R, sup-norm < 1e-8), API parity, graceful
│       │                       #   fallback, Howard PI correctness, NFXP/CCP engine integration.
│       ├── test-rcpp-accel.R   # C++ equivalence for all 10 acceleration solvers:
│       │                       #   each algo in engine="cpp" matches engine="r" (sup-norm < 1e-8).
│       ├── test-speed-bench.R  # Speed-regression guard: C++ must be faster than pure-R on a
│       │                       #   100-state grid for the reference VFI path.
│       ├── test-state-space.R  # Unit tests for build_state_space(), discretize(), impute_panel().
│       ├── test-transitions.R  # Unit tests for estimate_transitions() and sparse matrix output.
│       ├── test-solvers.R      # Accuracy tests validating NFXP/CCP against known benchmarks.
│       ├── test-utils.R        # Unit tests for all input validation helpers.
│       └── test-utility.R      # Unit tests for all three utility specification styles:
│                               #   check_util_spec() classification, make_util_fn()
│                               #   numerical equivalence across all three styles,
│                               #   error cases, gradient correctness, end-to-end ddcm().
│                               # Total: 703 tests, FAIL 0 | WARN 0 | SKIP 0.
├── vignettes/
│   ├── bus-replacement.Rmd   # Full Rust (1987) replication: data prep, utility specification
│   │                         #   (all three styles: function, formula list, single formula),
│   │                         #   NFXP, CCP, finite-horizon, computation engine section,
│   │                         #   and post-estimation analysis.
│   └── bellman-solvers.Rmd   # Mathematical reference for all 12 inner-loop solvers:
│                             #   Bellman fixed-point theory, per-algorithm derivations,
│                             #   convergence proofs, paper citations, selection guide
│                             #   (decision tree + summary table), and parameter reference.
├── dev/
│   ├── arcitecture.md          # This file — package layout and layer descriptions.
│   ├── extensions.md           # Extension roadmap (Extension 1 ✅ done; inner-loop
│   │                           #   accelerators ✅ done as part of Ext 1;
│   │                           #   Extension 2 ✅ done).
│   ├── benchmark.R             # Comprehensive benchmark: 24 algorithm configurations
│   │                           #   (12 inner_algo × 2 engines), 9 sections including
│   │                           #   equivalence guard, inner-loop timing, NFXP MLE,
│   │                           #   CCP, finite-horizon, scaling, convergence quality,
│   │                           #   leaderboard, and C++ speedup matrix.
│   ├── check_algos.R           # Lightweight equivalence-only check: tests 10 specific
│   │                           #   configs against VFI-R reference (69 lines).
│   ├── ddc_domains_datasets.csv# Reference dataset index.
│   ├── ddc_estimators_reference.txt # Exhaustive taxonomy of DDC inner/outer-loop methods.
│   ├── cicd-and-release.md     # CI/CD and release process documentation.
│   └── cicd-and-release.html   # Rendered version of the above.
└── data/
    └── bus_raw.rda           # Harold Zurcher bus engine replacement dataset (Rust, 1987).

---

## Layer Overview

```
┌────────────────────────────────────────────────────────────────────────┐
│  User API                                                              │
│  ddcm()  ·  nfxp_solve()  ·  ccp_solve()  ·  ddcm_solve_{in,fi}nite() │
└───────────────────────────────┬────────────────────────────────────────┘
                                │ inner_algo, engine
┌───────────────────────────────▼────────────────────────────────────────┐
│  bellman_operator()  — dispatch hub                                    │
│  "auto" heuristic: S≤50→howard · 50<S≤500→squarem · S>500→anderson    │
└──────┬─────────────────────────────────────────────────────────────────┘
       │
       ├─── engine = "cpp" ──►  *_iterate_cpp()  (src/bellman.cpp)
       │                        Armadillo sparse mat-vec · tight inner loop
       │
       └─── engine = "r"   ──►  bellman_*_r()  (R/solver_bellman.R)
                                Reference implementations · testing · fallback
```

### Inner-loop algorithm registry

| `inner_algo`        | C++ export                       | R function                   | Algo-specific params        |
|---------------------|----------------------------------|------------------------------|-----------------------------|
| `"vfi"`             | `vfi_iterate_cpp`                | `bellman_iterate_r_ref`      | —                           |
| `"howard"`          | `howard_iterate_cpp`             | `.bellman_howard_r`          | `k_eval`                    |
| `"aitken"`          | `aitken_iterate_cpp`             | `bellman_aitken_r`           | —                           |
| `"steffensen"`      | `steffensen_iterate_cpp`         | `bellman_steffensen_r`       | —                           |
| `"squarem"`         | `squarem_iterate_cpp`            | `bellman_squarem_r`          | —                           |
| `"anderson"`        | `anderson_iterate_cpp`           | `bellman_anderson_r`         | `m`                         |
| `"epsilon"`         | `epsilon_iterate_cpp`            | `bellman_epsilon_r`          | —                           |
| `"newton_mpi"`      | `newton_mpi_iterate_cpp`         | `bellman_newton_mpi_r`       | `k_eval`                    |
| `"sor"`             | `sor_iterate_cpp`                | `bellman_sor_r`              | `omega`                     |
| `"randomized"`      | `randomized_iterate_cpp`         | `bellman_randomized_r`       | `frac`, `seed`              |
| `"multigrid"`       | `multigrid_iterate_cpp`          | `bellman_multigrid_r`        | `n_coarse`, `coarse_tol`    |
| `"concave_monotone"`| `concave_monotone_iterate_cpp`   | `bellman_concave_monotone_r` | —                           |

### Key design invariants

1. **API parity.** Every `inner_algo` works identically with `engine = "cpp"`
   and `engine = "r"`.  The C++ and R paths must produce the same fixed point
   to within sup-norm `1e-8` (enforced by `test-rcpp-accel.R`).

2. **No partial-matching.** `bellman_operator()` uses explicit formals for all
   7 algo-specific params (`m`, `k_eval`, `omega`, `frac`, `seed`,
   `n_coarse`, `coarse_tol`) and passes them via `do.call()` to avoid R's
   partial-argument-matching silently routing `m` to `max_iter`.

3. **Monotone safeguards.** Aitken, Steffensen, SQUAREM, and epsilon all
   include a SQUAREM-style test-step guard: the extrapolated iterate is
   accepted only if `‖T(V̂) − V̂‖ ≤ ‖V² − V¹‖`; otherwise the plain
   second iterate `V²` is used.  This prevents divergence during NFXP
   outer-loop calls at off-optimum parameter values.

4. **`check_algorithm()` validation.** All entry points call
   `check_algorithm(inner_algo)` which accepts exactly these 12 strings
   (including `"auto"`) and throws a descriptive error otherwise.
