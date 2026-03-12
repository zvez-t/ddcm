ddcm/
├── DESCRIPTION               # Package metadata and dependencies.
├── NAMESPACE                 # Exports, S3 registrations, useDynLib, importFrom(Rcpp).
├── NEWS.md                   # Version history and changelog.
├── configure                 # Build-time opt-out: --configure-args="--without-rcpp"
│                             #   writes a no-source Makevars for pure-R installs.
├── src/
│   ├── Makevars              # Compiler flags: OpenMP, -DARMA_USE_LAPACK/BLAS.
│   │                         #   Overwritten by configure at install time.
│   ├── bellman.cpp           # C++ Bellman VFI: sparse P_a %*% V (arma::sp_mat),
│   │                         #   row-wise log-sum-exp (emax), softmax CCP, convergence loop.
│   │                         #   Exports: bellman_iterate_cpp().
│   ├── loglik.cpp            # C++ vectorised log-likelihood: row-wise LSE normaliser,
│   │                         #   sums v(s,a) - LSE[s] across observations.
│   │                         #   Exports: ddcm_loglik_cpp().
│   ├── emax.cpp              # Standalone Emax functions for Extension 4 (generalised errors).
│   │                         #   Exports: emax_ev1_cpp(), emax_normal_cpp() (placeholder).
│   └── RcppExports.cpp       # Auto-generated Rcpp symbol registration — do not edit.
├── R/
│   ├── ddcm.R                # Main entry point: ddcm(), new_ddcm(), parse_ddcm_formula().
│   │                         #   Exposes engine = "auto"|"cpp"|"r" and
│   │                         #   inner_algo = "vfi"|"howard" to callers.
│   ├── dispatch.R            # Algorithm selection: ddcm_dispatch(), ddcm_solve_infinite(),
│   │                         #   ddcm_solve_finite() — threads engine and inner_algo through.
│   ├── solver_nfxp.R         # Nested Fixed Point: nlminb outer loop; uses bellman_operator()
│   │                         #   and ddcm_loglik_cpp() / pure-R loglik depending on engine.
│   ├── solver_ccp.R          # Conditional Choice Probabilities / NPL: Hotz-Miller inversion,
│   │                         #   pseudo-likelihood; C++ loglik on cpp path.
│   ├── solver_bellman.R      # Core Bellman utilities:
│   │                         #   .ddcm_rcpp_loaded()  — probes native symbol at runtime.
│   │                         #   .resolve_engine()    — maps "auto"/"cpp"/"r" to concrete choice.
│   │                         #   bellman_operator()   — infinite-horizon VFI or Howard's PI;
│   │                         #                          dispatches to bellman_iterate_cpp() or
│   │                         #                          pure-R loop.
│   │                         #   bellman_finite()     — finite-horizon backward induction;
│   │                         #                          engine-aware single-step calls.
│   │                         #   .bellman_howard_r()  — Howard's policy-function iteration
│   │                         #                          (greedy CCP + sparse linear solve).
│   │                         #   bellman_iterate_r_ref() — explicit pure-R VFI for testing.
│   │                         #   emax_logsum()        — pure-R log-sum-exp + Euler-Mascheroni.
│   │                         #   compute_ev()         — S×K expected continuation values.
│   ├── state_space.R         # build_state_space() → "ddcm_space"; discretize(); impute_panel().
│   ├── transitions.R         # estimate_transitions() → sparse dgCMatrix list ("ddcm_transitions").
│   ├── methods.R             # S3 methods for "ddcm": print, summary (with SEs/AIC/BIC), coef,
│   │                         #   logLik, predict, simulate, vcov, nobs, residuals, plot, update.
│   │                         # S3 methods for "ddcm_sim": print, summary, plot.
│   ├── domain.R              # Domain generics: value_function(), policy_function(), update().
│   ├── utils.R               # Input validation: stop_ddcm(), check_formula(), check_data(),
│   │                         #   check_discount(), check_horizon(), check_positive_integer(),
│   │                         #   check_algorithm().
│   ├── globals.R             # utils::globalVariables() to silence data.table CMD check warnings.
│   ├── RcppExports.R         # Auto-generated R wrappers for C++ functions — do not edit.
│   └── zzz.R                 # @useDynLib / @importFrom Rcpp tags (survive devtools::document()).
│                             # .onAttach(): prints engine-status message (interactive only).
├── tests/
│   ├── testthat.R            # Test suite initialisation.
│   └── testthat/
│       ├── test-ddc.R        # Integration tests for ddcm() — NFXP, CCP, finite/infinite horizon,
│       │                     #   all S3 and domain methods.
│       ├── test-bellman.R    # Unit tests for Bellman operator and value iteration.
│       ├── test-rcpp.R       # C++ acceleration tests: engine detection, numerical equivalence
│       │                     #   (C++ vs pure-R, sup-norm < 1e-8), API parity, graceful fallback,
│       │                     #   Howard's PI correctness, NFXP/CCP engine integration (35 tests).
│       ├── test-state-space.R# Unit tests for build_state_space(), discretize(), impute_panel().
│       ├── test-transitions.R# Unit tests for estimate_transitions() and sparse matrix output.
│       ├── test-solvers.R    # Accuracy tests validating NFXP/CCP against known benchmarks.
│       └── test-utils.R      # Unit tests for all input validation helpers.
│                             # Total: 361 tests.
├── vignettes/
│   └── bus-replacement.Rmd   # Full Rust (1987) replication: data prep, utility specification,
│                             #   NFXP, CCP, finite-horizon, computation engine section,
│                             #   and post-estimation analysis.
├── dev/
│   ├── arcitecture.md        # This file — package layout and layer descriptions.
│   ├── extensions.md         # Extension roadmap (Extension 1 ✅ done).
│   ├── benchmark_cpp_vs_r.R  # Micro-benchmarks: C++ vs R for bellman/emax/loglik primitives.
│   └── benchmark_full_ddc.R  # End-to-end DDC benchmarks across estimators, S sizes, engines.
└── data/
    └── bus_raw.rda           # Harold Zurcher bus engine replacement dataset (Rust, 1987).
