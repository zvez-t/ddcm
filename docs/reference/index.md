# Package index

## All functions

- [`approx_bellman_iterate()`](https://zvez-t.github.io/ddcm/reference/approx_bellman_iterate.md)
  : Approximate Bellman iteration using a function approximator

- [`as.ddcm()`](https://zvez-t.github.io/ddcm/reference/as.ddcm.md) :
  Convert a fitted object to a \`"ddcm"\` model

- [`as.ddcm(`*`<ddcm_bayes>`*`)`](https://zvez-t.github.io/ddcm/reference/as.ddcm.ddcm_bayes.md)
  : Convert a Bayesian DDC fit to a point-estimate \`"ddcm"\` object

- [`as_dgp()`](https://zvez-t.github.io/ddcm/reference/as_dgp.md) :
  Convert an object to a structural DGP specification

- [`as_dgp(`*`<ddcm_mixture>`*`)`](https://zvez-t.github.io/ddcm/reference/as_dgp.ddcm_mixture.md)
  : Convert a fitted finite-mixture DDC model to a mixture DGP

- [`bellman_finite()`](https://zvez-t.github.io/ddcm/reference/bellman_finite.md)
  : Finite-horizon DDC solver via backward induction

- [`bellman_operator()`](https://zvez-t.github.io/ddcm/reference/bellman_operator.md)
  : Bellman operator for the infinite-horizon DDC model

- [`bellman_opts()`](https://zvez-t.github.io/ddcm/reference/bellman_opts.md)
  : Create a Bellman solver options object

- [`build_P_from_gamma()`](https://zvez-t.github.io/ddcm/reference/build_P_from_gamma.md)
  : Evaluate the parametric transition matrix at gamma

- [`build_joint_state_space()`](https://zvez-t.github.io/ddcm/reference/build_joint_state_space.md)
  : Build a Cartesian-product joint state space for N agents

- [`build_state_space()`](https://zvez-t.github.io/ddcm/reference/build_state_space.md)
  : Build a discrete state space index

- [`bus_raw`](https://zvez-t.github.io/ddcm/reference/bus_raw.md) :
  Rust (1987) Bus Replacement Data

- [`cbp_entry_exit_raw`](https://zvez-t.github.io/ddcm/reference/cbp_entry_exit_raw.md)
  : County Business Patterns Entry/Exit Panel (NAICS 722, Midwest
  2015–2021)

- [`ccp_fn()`](https://zvez-t.github.io/ddcm/reference/ccp_fn.md) :
  Conditional choice probabilities — dispatches on error distribution

- [`ccp_solve()`](https://zvez-t.github.io/ddcm/reference/ccp_solve.md)
  : Estimate a DDC model via the CCP / NPL algorithm

- [`check_equilibrium()`](https://zvez-t.github.io/ddcm/reference/check_equilibrium.md)
  : Verify best-response conditions at an estimated MPE

- [`check_game()`](https://zvez-t.github.io/ddcm/reference/check_game.md)
  : Validate a game specification object

- [`check_transition_model()`](https://zvez-t.github.io/ddcm/reference/check_transition_model.md)
  : Validate a parametric transition model specification

- [`coef(`*`<ddcm>`*`)`](https://zvez-t.github.io/ddcm/reference/coef.ddcm.md)
  : Extract coefficients from a fitted DDC model

- [`coef(`*`<ddcm_bayes>`*`)`](https://zvez-t.github.io/ddcm/reference/coef.ddcm_bayes.md)
  : Extract posterior mean parameter estimates

- [`coef(`*`<ddcm_game>`*`)`](https://zvez-t.github.io/ddcm/reference/coef.ddcm_game.md)
  : Extract per-agent parameters from a fitted game model

- [`coef(`*`<ddcm_mixture>`*`)`](https://zvez-t.github.io/ddcm/reference/coef.ddcm_mixture.md)
  : Extract coefficients from a finite-mixture DDC model

- [`coef(`*`<ddcm_sbi>`*`)`](https://zvez-t.github.io/ddcm/reference/coef.ddcm_sbi.md)
  : Extract the posterior mean from a trained SBI model

- [`compute_moments()`](https://zvez-t.github.io/ddcm/reference/compute_moments.md)
  : Compute empirical moment conditions for SMM/GMM estimation

- [`compute_mpe()`](https://zvez-t.github.io/ddcm/reference/compute_mpe.md)
  : Fixed-point MPE CCP iteration

- [`compute_summary_stats()`](https://zvez-t.github.io/ddcm/reference/compute_summary_stats.md)
  : Compute summary statistics from a panel dataset

- [`cps_transitions_raw`](https://zvez-t.github.io/ddcm/reference/cps_transitions_raw.md)
  : CPS Basic Monthly 2022 Employment Transition Panel

- [`ddcm()`](https://zvez-t.github.io/ddcm/reference/ddcm.md) : Estimate
  a dynamic discrete choice model

- [`ddcm_bayes()`](https://zvez-t.github.io/ddcm/reference/ddcm_bayes.md)
  : Bayesian estimation of a dynamic discrete choice model

- [`ddcm_game()`](https://zvez-t.github.io/ddcm/reference/ddcm_game.md)
  : Estimate a multi-agent dynamic game model

- [`ddcm_hmm()`](https://zvez-t.github.io/ddcm/reference/ddcm_hmm.md) :
  Estimate a DDC model with partially observed states via HMM filtering

- [`ddcm_mixture()`](https://zvez-t.github.io/ddcm/reference/ddcm_mixture.md)
  : Estimate a finite-mixture DDC model

- [`ddcm_parallel_plan()`](https://zvez-t.github.io/ddcm/reference/ddcm_parallel_plan.md)
  : Configure parallel execution for ddcm

- [`ddcm_sbi()`](https://zvez-t.github.io/ddcm/reference/ddcm_sbi.md) :
  Train a neural posterior estimator for a DDC model

- [`discretize()`](https://zvez-t.github.io/ddcm/reference/discretize.md)
  : Bin continuous state variables onto a finite grid

- [`draw_shocks()`](https://zvez-t.github.io/ddcm/reference/draw_shocks.md)
  : Draw latent shocks for non-separable and correlated-error models

- [`em_diagnostics()`](https://zvez-t.github.io/ddcm/reference/em_diagnostics.md)
  : Extract EM convergence diagnostics from a fitted finite-mixture DDC
  model

- [`em_iterate()`](https://zvez-t.github.io/ddcm/reference/em_iterate.md)
  : Fit finite-mixture weights by the EM algorithm

- [`emax_fn()`](https://zvez-t.github.io/ddcm/reference/emax_fn.md) :
  Emax (social surplus) — dispatches on error distribution

- [`equilibrium_ccps()`](https://zvez-t.github.io/ddcm/reference/equilibrium_ccps.md)
  : Extract per-agent CCP matrices from a fitted game model

- [`estimate_transitions()`](https://zvez-t.github.io/ddcm/reference/estimate_transitions.md)
  : Estimate empirical transition matrices from panel data

- [`fdic_banks_raw`](https://zvez-t.github.io/ddcm/reference/fdic_banks_raw.md)
  : FDIC Call Reports Community Bank Liquidity Panel (2016 Q1–2022 Q4)

- [`gamma_dim()`](https://zvez-t.github.io/ddcm/reference/gamma_dim.md)
  : Number of parameters in a parametric transition model

- [`gamma_names_default()`](https://zvez-t.github.io/ddcm/reference/gamma_names_default.md)
  : Default parameter names for a parametric transition model

- [`gmm_solve()`](https://zvez-t.github.io/ddcm/reference/gmm_solve.md)
  : Estimate a DDC model via Generalised Method of Moments (GMM)

- [`hac_weight()`](https://zvez-t.github.io/ddcm/reference/hac_weight.md)
  : Newey-West HAC weight matrix for SMM/GMM

- [`hmda_refi_raw`](https://zvez-t.github.io/ddcm/reference/hmda_refi_raw.md)
  : HMDA 2020 Illinois Rate/Term Refinance Originations

- [`hmm_filter()`](https://zvez-t.github.io/ddcm/reference/hmm_filter.md)
  : HMM forward filter for a single agent sequence

- [`hmm_smoother()`](https://zvez-t.github.io/ddcm/reference/hmm_smoother.md)
  : HMM forward-backward smoother for a single agent sequence

- [`hmm_viterbi()`](https://zvez-t.github.io/ddcm/reference/hmm_viterbi.md)
  : Viterbi MAP state-sequence decoding for a single agent sequence

- [`impute_panel()`](https://zvez-t.github.io/ddcm/reference/impute_panel.md)
  : Impute missing time periods in an unbalanced panel

- [`indiv_loglik()`](https://zvez-t.github.io/ddcm/reference/indiv_loglik.md)
  : Vectorised per-individual log-likelihood contribution

- [`is_bellman_opts()`](https://zvez-t.github.io/ddcm/reference/is_bellman_opts.md)
  :

  Test whether an object is a `bellman_opts` configuration

- [`logLik(`*`<ddcm>`*`)`](https://zvez-t.github.io/ddcm/reference/logLik.ddcm.md)
  : Extract the log-likelihood from a fitted DDC model

- [`logLik(`*`<ddcm_game>`*`)`](https://zvez-t.github.io/ddcm/reference/logLik.ddcm_game.md)
  : Log-likelihood of a fitted game model

- [`logLik(`*`<ddcm_mixture>`*`)`](https://zvez-t.github.io/ddcm/reference/logLik.ddcm_mixture.md)
  : Extract the log-likelihood from a finite-mixture DDC model

- [`make_error_dist()`](https://zvez-t.github.io/ddcm/reference/make_error_dist.md)
  : Construct a parameterised error distribution object

- [`make_prior()`](https://zvez-t.github.io/ddcm/reference/make_prior.md)
  : Specify a prior distribution for a DDC utility parameter

- [`make_util_fn()`](https://zvez-t.github.io/ddcm/reference/make_util_fn.md)
  : Convert a utility specification to a standard function closure

- [`monte_carlo_study()`](https://zvez-t.github.io/ddcm/reference/monte_carlo_study.md)
  : Run a repeated generate-and-estimate Monte Carlo study

- [`mpec_solve()`](https://zvez-t.github.io/ddcm/reference/mpec_solve.md)
  : Estimate a DDC model via MPEC (Su & Judd 2012)

- [`new_dgp()`](https://zvez-t.github.io/ddcm/reference/new_dgp.md) :
  Declare a structural DGP for synthetic data generation

- [`new_game()`](https://zvez-t.github.io/ddcm/reference/new_game.md) :
  Specify a multi-agent dynamic game

- [`new_hmm_obs()`](https://zvez-t.github.io/ddcm/reference/new_hmm_obs.md)
  : Specify an observation / emission distribution for HMM filtering

- [`new_mixture_dgp()`](https://zvez-t.github.io/ddcm/reference/new_mixture_dgp.md)
  : Declare a finite-mixture structural DGP

- [`new_transition_model()`](https://zvez-t.github.io/ddcm/reference/new_transition_model.md)
  : Create a parametric transition model specification

- [`nfxp_solve()`](https://zvez-t.github.io/ddcm/reference/nfxp_solve.md)
  : Estimate a DDC model via the Nested Fixed Point algorithm

- [`nfxp_solve_joint()`](https://zvez-t.github.io/ddcm/reference/nfxp_solve_joint.md)
  : Estimate a DDC model via NFXP with jointly estimated transition
  parameters

- [`nobs(`*`<ddcm>`*`)`](https://zvez-t.github.io/ddcm/reference/nobs.ddcm.md)
  : Number of observations used in estimation

- [`nobs(`*`<ddcm_mixture>`*`)`](https://zvez-t.github.io/ddcm/reference/nobs.ddcm_mixture.md)
  : Number of observations in a finite-mixture DDC model

- [`optimal_weight()`](https://zvez-t.github.io/ddcm/reference/optimal_weight.md)
  : Update weight matrix using the efficient two-step GMM formula

- [`perturb_dgp()`](https://zvez-t.github.io/ddcm/reference/perturb_dgp.md)
  : Inject controlled assumption violations into a DGP

- [`plot(`*`<ddcm>`*`)`](https://zvez-t.github.io/ddcm/reference/plot.ddcm.md)
  : Diagnostic plots for a fitted DDC model

- [`plot(`*`<ddcm_bayes>`*`)`](https://zvez-t.github.io/ddcm/reference/plot.ddcm_bayes.md)
  : Trace plots and posterior density plots for a Bayesian DDC fit

- [`plot(`*`<ddcm_game>`*`)`](https://zvez-t.github.io/ddcm/reference/plot.ddcm_game.md)
  : Plot per-agent CCP matrices as heatmaps

- [`plot(`*`<ddcm_mc_study>`*`)`](https://zvez-t.github.io/ddcm/reference/plot.ddcm_mc_study.md)
  : Plot Monte Carlo study results

- [`plot(`*`<ddcm_sbi>`*`)`](https://zvez-t.github.io/ddcm/reference/plot.ddcm_sbi.md)
  : Plot posterior marginals from a trained SBI model

- [`plot(`*`<ddcm_sim>`*`)`](https://zvez-t.github.io/ddcm/reference/plot.ddcm_sim.md)
  : Plot a \`ddcm_sim\` simulation result

- [`policy_function()`](https://zvez-t.github.io/ddcm/reference/policy_function.md)
  : Extract the policy function from a fitted DDC model

- [`predict(`*`<ddcm>`*`)`](https://zvez-t.github.io/ddcm/reference/predict.ddcm.md)
  : Predict choice probabilities or state values from a fitted DDC model

- [`predict(`*`<ddcm_mixture>`*`)`](https://zvez-t.github.io/ddcm/reference/predict.ddcm_mixture.md)
  : Predict from a finite-mixture DDC model

- [`predict_vf()`](https://zvez-t.github.io/ddcm/reference/predict_vf.md)
  : Evaluate a fitted value-function approximator at all states

- [`print(`*`<ddcm>`*`)`](https://zvez-t.github.io/ddcm/reference/print.ddcm.md)
  : Print a fitted DDC model

- [`print(`*`<ddcm_bayes>`*`)`](https://zvez-t.github.io/ddcm/reference/print.ddcm_bayes.md)
  : Print a Bayesian DDC fit

- [`print(`*`<ddcm_dgp>`*`)`](https://zvez-t.github.io/ddcm/reference/print.ddcm_dgp.md)
  : Print a structural DGP specification

- [`print(`*`<ddcm_dgp_sim>`*`)`](https://zvez-t.github.io/ddcm/reference/print.ddcm_dgp_sim.md)
  : Print a DGP simulation result

- [`print(`*`<ddcm_game>`*`)`](https://zvez-t.github.io/ddcm/reference/print.ddcm_game.md)
  : Print a fitted dynamic game model

- [`print(`*`<ddcm_game_spec>`*`)`](https://zvez-t.github.io/ddcm/reference/print.ddcm_game_spec.md)
  : Print a game specification

- [`print(`*`<ddcm_mc_study>`*`)`](https://zvez-t.github.io/ddcm/reference/print.ddcm_mc_study.md)
  : Print a Monte Carlo study result

- [`print(`*`<ddcm_mixture>`*`)`](https://zvez-t.github.io/ddcm/reference/print.ddcm_mixture.md)
  : Print a finite-mixture DDC model

- [`print(`*`<ddcm_sbi>`*`)`](https://zvez-t.github.io/ddcm/reference/print.ddcm_sbi.md)
  : Print a trained SBI model

- [`print(`*`<ddcm_sbi_samples>`*`)`](https://zvez-t.github.io/ddcm/reference/print.ddcm_sbi_samples.md)
  : Print posterior draw matrix

- [`print(`*`<ddcm_sbi_simdata>`*`)`](https://zvez-t.github.io/ddcm/reference/print.ddcm_sbi_simdata.md)
  : Print an SBI simulation dataset

- [`print(`*`<ddcm_sim>`*`)`](https://zvez-t.github.io/ddcm/reference/print.ddcm_sim.md)
  : Print a \`ddcm_sim\` simulation result

- [`print(`*`<ddcm_space>`*`)`](https://zvez-t.github.io/ddcm/reference/print.ddcm_space.md)
  : Print a discretised state space

- [`print(`*`<ddcm_transition_model>`*`)`](https://zvez-t.github.io/ddcm/reference/print.ddcm_transition_model.md)
  : Print a parametric transition model specification

- [`recs_energy_raw`](https://zvez-t.github.io/ddcm/reference/recs_energy_raw.md)
  : EIA RECS 2020 Residential Heating Equipment Microdata

- [`residuals(`*`<ddcm>`*`)`](https://zvez-t.github.io/ddcm/reference/residuals.ddcm.md)
  : Generalised residuals from a fitted DDC model

- [`sbi_predict()`](https://zvez-t.github.io/ddcm/reference/sbi_predict.md)
  : Draw posterior samples from a trained SBI model

- [`sbi_simulate()`](https://zvez-t.github.io/ddcm/reference/sbi_simulate.md)
  : Simulate (theta, summary-statistic) training pairs for SBI

- [`select_n_types()`](https://zvez-t.github.io/ddcm/reference/select_n_types.md)
  : Select the number of types in a finite-mixture model via BIC

- [`simulate(`*`<ddcm>`*`)`](https://zvez-t.github.io/ddcm/reference/simulate.ddcm.md)
  : Forward-simulate agent trajectories from a fitted DDC model

- [`simulate_dgp()`](https://zvez-t.github.io/ddcm/reference/simulate_dgp.md)
  : Generate synthetic panel data from a structural DGP

- [`simulate_path_nonsep()`](https://zvez-t.github.io/ddcm/reference/simulate_path_nonsep.md)
  : Simulate panel paths under draw-specific non-separable utilities

- [`smm_solve()`](https://zvez-t.github.io/ddcm/reference/smm_solve.md)
  : Estimate a DDC model via Simulated Method of Moments (SMM)

- [`solve_dgp()`](https://zvez-t.github.io/ddcm/reference/solve_dgp.md)
  : Solve the Bellman equation for a structural DGP

- [`summary(`*`<ddcm>`*`)`](https://zvez-t.github.io/ddcm/reference/summary.ddcm.md)
  : Summarise a fitted DDC model

- [`summary(`*`<ddcm_bayes>`*`)`](https://zvez-t.github.io/ddcm/reference/summary.ddcm_bayes.md)
  : Summarise a Bayesian DDC fit

- [`summary(`*`<ddcm_ccp>`*`)`](https://zvez-t.github.io/ddcm/reference/summary.ddcm_ccp.md)
  : Summarise a CCP / NPL fitted model

- [`summary(`*`<ddcm_dgp>`*`)`](https://zvez-t.github.io/ddcm/reference/summary.ddcm_dgp.md)
  : Summarise a structural DGP specification

- [`summary(`*`<ddcm_game>`*`)`](https://zvez-t.github.io/ddcm/reference/summary.ddcm_game.md)
  : Summarise a fitted dynamic game model

- [`summary(`*`<ddcm_mc_study>`*`)`](https://zvez-t.github.io/ddcm/reference/summary.ddcm_mc_study.md)
  : Summarise a Monte Carlo study result

- [`summary(`*`<ddcm_mixture>`*`)`](https://zvez-t.github.io/ddcm/reference/summary.ddcm_mixture.md)
  : Summarise a finite-mixture DDC model

- [`summary(`*`<ddcm_sbi>`*`)`](https://zvez-t.github.io/ddcm/reference/summary.ddcm_sbi.md)
  : Summarise a trained SBI model

- [`summary(`*`<ddcm_sim>`*`)`](https://zvez-t.github.io/ddcm/reference/summary.ddcm_sim.md)
  : Summarise a \`ddcm_sim\` simulation result

- [`update(`*`<ddcm>`*`)`](https://zvez-t.github.io/ddcm/reference/update.ddcm.md)
  : Re-estimate a DDC model with modified arguments

- [`value_function()`](https://zvez-t.github.io/ddcm/reference/value_function.md)
  : Extract the value function from a fitted DDC model

- [`vcov(`*`<ddcm>`*`)`](https://zvez-t.github.io/ddcm/reference/vcov.ddcm.md)
  : Variance-covariance matrix of estimated parameters

- [`vcov(`*`<ddcm_bayes>`*`)`](https://zvez-t.github.io/ddcm/reference/vcov.ddcm_bayes.md)
  : Posterior covariance matrix of parameters

- [`vcov(`*`<ddcm_ccp>`*`)`](https://zvez-t.github.io/ddcm/reference/vcov.ddcm_ccp.md)
  : Variance-covariance matrix for a CCP / NPL estimator

- [`vcov(`*`<ddcm_mixture>`*`)`](https://zvez-t.github.io/ddcm/reference/vcov.ddcm_mixture.md)
  : Variance-covariance matrix for a finite-mixture DDC model

- [`vcov(`*`<ddcm_sbi>`*`)`](https://zvez-t.github.io/ddcm/reference/vcov.ddcm_sbi.md)
  : Posterior covariance matrix from a trained SBI model
