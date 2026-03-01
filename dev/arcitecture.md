ddc/
├── DESCRIPTION               # Package metadata and dependencies.
├── NAMESPACE                 # Auto-generated exports and S3 method registrations.
├── NEWS.md                   # Version history and changelog.
├── R/
│   ├── ddc.R                 # Main user-facing function and S3 constructor.
│   ├── state_space.R         # data.table logic for discretizing and building the state space.
│   ├── transitions.R         # Functions to estimate or format transition matrices.
│   ├── dispatch.R            # The smart routing logic for algorithm selection.
│   ├── solver_nfxp.R         # Pure R implementation of the Nested Fixed Point algorithm.
│   ├── solver_ccp.R          # Pure R implementation of Conditional Choice Probabilities.
│   ├── solver_mpec.R         # Pure R implementation of MPEC constraints setup.
│   ├── methods.R             # S3 methods: summary(), predict(), simulate(), plot().
│   ├── utils.R               # Input validation and helper functions.
│   ├── globals.R             # utils::globalVariables() to silence data.table CMD check warnings.
│   └── RcppExports.R         # Auto-generated R bindings for C++ functions.
├── src/
│   ├── bellman.cpp           # Rcpp/RcppArmadillo implementation of the inner Bellman loop.
│   ├── RcppExports.cpp       # Auto-generated C++ exports.
│   └── Makevars              # Compiler flags for linking RcppArmadillo.
├── tests/
│   ├── testthat.R            # Test suite initialization.
│   └── testthat/
│       ├── test-api.R        # Unit tests for formula parsing and argument validation.
│       ├── test-states.R     # Unit tests for data.table continuous/discrete binning.
│       └── test-solvers.R    # Accuracy tests validating NFXP/CCP outputs against known benchmarks.
├── vignettes/
│   ├── getting-started.Rmd   # Primary tutorial using a simple infinite horizon example.
│   └── simulation.Rmd        # Guide on running counterfactuals and policy simulations.
└── data/
  │── rust_bus.rda          # Public dataset (Harold Zurcher) included for tests and vignettes.
  └── pantent.rda           # Patent Renewal Data (Pakes, 1986)
