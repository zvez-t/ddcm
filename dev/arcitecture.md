ddcm/
├── DESCRIPTION               # Package metadata and dependencies.
├── NAMESPACE                 # Auto-generated exports and S3 method registrations.
├── NEWS.md                   # Version history and changelog.
├── R/
│   ├── ddcm.R                # Main user-facing function ddcm(), new_ddcm(), parse_ddcm_formula().
│   ├── dispatch.R            # Algorithm selection: ddcm_dispatch(), ddcm_solve_infinite(),
│   │                         #   ddcm_solve_finite() (backward induction + MLE via nlminb).
│   ├── solver_nfxp.R         # Pure R implementation of the Nested Fixed Point algorithm.
│   ├── solver_ccp.R          # Pure R implementation of Conditional Choice Probabilities / NPL.
│   ├── solver_bellman.R      # Bellman operator and finite/infinite iteration utilities.
│   ├── state_space.R         # build_state_space() → "ddcm_space"; discretize(); impute_panel().
│   ├── transitions.R         # estimate_transitions() → sparse dgCMatrix list ("ddcm_transition").
│   ├── methods.R             # S3 methods for "ddcm": print, summary (with SEs/AIC/BIC), coef,
│   │                         #   logLik, predict, simulate, vcov, nobs, residuals, plot, update.
│   │                         # S3 methods for "ddcm_sim": print, summary, plot.
│   ├── domain.R              # Domain generics: value_function(), policy_function(), update().
│   ├── utils.R               # Input validation: stop_ddcm(), check_formula(), check_data(),
│   │                         #   check_discount(), check_horizon(), check_positive_integer(),
│   │                         #   check_algorithm().
│   └── globals.R             # utils::globalVariables() to silence data.table CMD check warnings.
├── tests/
│   ├── testthat.R            # Test suite initialization.
│   └── testthat/
│       ├── test-ddc.R        # Integration tests for ddcm() — NFXP, CCP, finite/infinite horizon,
│       │                     #   all S3 and domain methods (326 tests total).
│       ├── test-bellman.R    # Unit tests for Bellman operator and value iteration.
│       ├── test-state-space.R# Unit tests for build_state_space(), discretize(), impute_panel().
│       ├── test-transitions.R# Unit tests for estimate_transitions() and sparse matrix output.
│       ├── test-solvers.R    # Accuracy tests validating NFXP/CCP outputs against known benchmarks.
│       └── test-utils.R      # Unit tests for all input validation helpers.
├── vignettes/
│   └── bus-replacement.Rmd   # Full Rust (1987) replication: data prep, utility specification,
│                             #   NFXP, CCP, finite-horizon, and post-estimation analysis.
└── data/
    └── bus_raw.rda           # Harold Zurcher bus engine replacement dataset (Rust, 1987).
