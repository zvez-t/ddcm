# Silence R CMD CHECK notes for data.table non-standard evaluation.
# Any column name used with `:=`, `.SD`, `by=`, `J()`, etc. in the package
# must appear here.
#' @import data.table
utils::globalVariables(c(
  # ── data.table internals ────────────────────────────────────────────────────
  ".",
  ".N",
  ".I",
  ".SD",
  ".GRP",
  ".BY",
  ".EACHI",
  ":=",
  "..cols",
  "..state_cols",
  "..action_col",

  # ── state_space.R columns ───────────────────────────────────────────────────
  ".new_state_id.",  # temporary compact-index column used inside build_state_space()
  "i.state_id",      # data.table suffix produced when dt has a state_id column during join
  "state_id",        # integer key assigned to each unique state cell
  "action",          # discrete action label / index
  "action_id",       # integer key for actions
  "bin_idx",         # temporary binning index for continuous variables
  "n_obs",           # cell observation count (used to filter sparse states)
  "id",
  # ── transitions.R columns ───────────────────────────────────────────────────
  "from_state",      # origin state_id in transition counts
  "to_state",        # destination state_id
  "time_diff",       # lead(time) - time; used to filter non-adjacent rows
  "count",           # raw transition frequency
  "prob",            # estimated transition probability P(s'|s,a)

  # ── solvers columns (value function / CCP output) ───────────────────────────
  "value",           # V(s) — value function
  "ev",              # E[V(s')] — expected continuation value
  "ccp",             # conditional choice probability p(a|s)
  "ccplag",          # lagged CCP (used in CCP iterations)
  "choice",          # observed discrete choice in data
  "emax",            # E-max = log-sum-exp of choice-specific values

  # ── solver_ccp.R bare symbols (data.table NSE) ───────────────────────────────
  "s",               # state index column in the local CCP count table
  "a",               # action index column in the local CCP count table
  "N",               # .N alias used in by-reference count tables

  # ── methods.R / ddcm_sim NSE columns ────────────────────────────────────────
  "predict",         # Predict choice probabilities or state values from a fitted DDC model
  "period",          # simulation period column in ddcm_sim tables
  "prop",            # proportion column computed in summary.ddcm_sim
  "mean_state",      # mean state column computed in plot.ddcm_sim / summary.ddcm_sim

  # ── dgp.R / monte_carlo_study columns ────────────────────────────────────────
  "agent_id",        # agent identifier in simulate_dgp() output
  "obs_state_id",    # observed (possibly perturbed) state in simulate_dgp()
  "obs_action",      # observed (possibly perturbed) action in simulate_dgp()
  "estimator",       # estimator name column in mc study results
  "param",           # parameter name column in mc study results
  "true_value",      # true parameter value column in mc study results
  "estimate",        # point estimate column in mc study results
  "bias",            # bias column in mc study results
  "loglik",          # log-likelihood column in mc study results
  "converged",       # convergence flag column in mc study results

  # -- mixture.R internal columns -----------------------------------------
  ".tmp_id__",       # temporary single-unit id column in .extract_obs_indices()
  ".group__",        # contiguous individual index column
  ".to_state__",     # lead state column in .extract_obs_indices()
  ".tdiff__",        # time-diff column in .extract_obs_indices()
  ".ddcm_idx__",     # HAC lag helper: current moment index
  ".ddcm_lag_idx__", # HAC lag helper: lagged moment index
  ".ddcm_lag_time__",# HAC lag helper: lagged time value
  "type",            # latent type label column in simulate_mixture_dgp output

  # ── sbi.R — torch nn_module initialize bodies use `self` (R6-style) ────────
  "self"             # provided by torch::nn_module at runtime
))
