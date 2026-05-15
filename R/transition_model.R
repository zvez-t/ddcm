# Parametric transition model specification for jointly estimated transitions.
#
# The transition matrix P(s'|s,a;gamma) can be estimated jointly with the
# utility parameters theta inside a single NFXP likelihood:
#
#   L(theta, gamma) = sum_{i,t} [log P(a_it | s_it; theta, gamma)
#                               + log P(s_{i,t+1} | s_it, a_it; gamma)]
#
# Three model types are provided:
#
#   "ordered_logit" -- ordered-logit model for each action's transition row.
#                      Parameters: (S-1) log-spaced cutpoints per action plus
#                      an optional per-action state-index location slope.
#                      Good for ordered state spaces (e.g. mileage bins).
#
#   "mnl"           -- multinomial logit per (from_state, action): next-state
#                      probabilities proportional to exp(features * gamma).
#                      User provides features_fn(s_from, s_to, a, S, K).
#
#   "custom"        -- fully user-defined: supply transition_fn(gamma, S, K)
#                      that returns a valid ddcm_transitions object.
#
# Main user-facing functions:
#   new_transition_model()       -- construct a spec object
#   check_transition_model()     -- validate
#   build_P_from_gamma()         -- evaluate P(s'|s,a;gamma)
#   gamma_dim()                  -- expected parameter count
#   gamma_names_default()        -- auto-generate parameter names
#
# Internal helpers:
#   precompute_mnl_features()    -- materialise feature tensor for mnl
#   .extract_trans_pairs()       -- extract consecutive (s,a,s') from panel
#   .trans_loglik_vec()          -- fast transition log-likelihood evaluation
#   .orl_build_P_mat()           -- ordered-logit row computation


# ── Constructor ───────────────────────────────────────────────────────────────

#' Create a parametric transition model specification
#'
#' Constructs a `"ddcm_transition_model"` object that specifies how the
#' transition matrix \eqn{P(s' \mid s, a; \gamma)} depends on a parameter
#' vector \eqn{\gamma}.  Pass the result to [ddcm()] via the
#' `transition_model` argument to enable jointly estimated transitions.
#'
#' @param type Character scalar. One of:
#'   \describe{
#'     \item{`"ordered_logit"`}{Ordered-logit model for each action's
#'       transition row.  For action \eqn{a} and starting state \eqn{s}:
#'       \deqn{P(s' \le j \mid s, a) = \sigma(\gamma_{a,j} - \lambda_a\,s)}
#'       where \eqn{\sigma} is the logistic function, \eqn{\gamma_{a,1} <
#'       \ldots < \gamma_{a,S-1}} are action-specific cutpoints, and
#'       \eqn{\lambda_a} is an optional per-action state-index slope.
#'       Cutpoints are parameterised in log-spacing form: the first raw
#'       parameter is the first cutpoint (unrestricted); subsequent raw
#'       parameters are *log-increments* whose exponentials enforce strict
#'       ordering.  Suitable for ordered state spaces such as mileage bins.}
#'     \item{`"mnl"`}{Multinomial logit per (from-state, action): next-state
#'       probabilities proportional to \eqn{\exp(x_{s,s',a} \cdot \gamma)}
#'       where \eqn{x_{s,s',a}} is a user-supplied feature vector.  The
#'       weight vector \eqn{\gamma} is shared across all (from-state, action)
#'       pairs.}
#'     \item{`"custom"`}{Fully user-defined: supply a `transition_fn(gamma,
#'       S, K)` function that returns a valid [`ddcm_transitions`] object.}
#'   }
#' @param include_location Logical. **`"ordered_logit"` only.** If `TRUE`
#'   (default) include a per-action state-index slope \eqn{\lambda_a}, making
#'   the transition distribution state-dependent.  If `FALSE`, each action's
#'   transition row is identical for all starting states (homogeneous model).
#' @param features_fn **`"mnl"` only.** A function
#'   `function(s_from, s_to, a, S, K)` returning a numeric feature vector of
#'   fixed length `n_features` for the transition `(s_from, a, s_to)`.  The
#'   feature vectors are pre-computed before optimisation starts.
#' @param n_features **`"mnl"` only.** Integer giving the length of the vector
#'   returned by `features_fn`.  If `NULL` (default) it is auto-detected from
#'   a trial call to `features_fn`.
#' @param candidate_fn **`"mnl"` only.** Optional function
#'   `function(s_from, a, S, K)` returning the admissible next-state indices
#'   for that `(from_state, action)` pair.  When supplied, [build_P_from_gamma()]
#'   normalises only over that candidate set and returns sparse triplet
#'   transition matrices without materialising dense `S x S` rows.
#' @param transition_fn **`"custom"` only.** A function
#'   `function(gamma, S, K)` that returns a [`ddcm_transitions`] object.  It
#'   is called once per outer-loop iteration during estimation.
#' @param gamma_names **`"custom"` only.** Optional character vector of
#'   parameter names for `gamma`.  When `NULL`, parameters are named
#'   `"gamma_1"`, `"gamma_2"`, \ldots automatically.
#'
#' @return An S3 object of class `"ddcm_transition_model"`.
#'
#' @seealso [build_P_from_gamma()], [gamma_dim()], [gamma_names_default()],
#'   [ddcm()]
#'
#' @examples
#' # Ordered logit (state-dependent mileage transitions)
#' tm_ol <- new_transition_model("ordered_logit", include_location = TRUE)
#' gamma_dim(tm_ol, S = 5L, K = 2L)
#'
#' # MNL with distance-based features (stationary advance distribution)
#' tm_mnl <- new_transition_model(
#'   "mnl",
#'   features_fn = function(s_from, s_to, a, S, K) {
#'     delta <- s_to - s_from
#'     c(as.numeric(delta == 0), as.numeric(delta == 1), as.numeric(delta > 1))
#'   },
#'   n_features = 3L
#' )
#' gamma_names_default(tm_mnl, S = 5L, K = 2L)
#'
#' @export
new_transition_model <- function(type,
                                  include_location = TRUE,
                                  features_fn      = NULL,
                                  n_features       = NULL,
                                  candidate_fn     = NULL,
                                  transition_fn    = NULL,
                                  gamma_names      = NULL) {
  type <- match.arg(type, c("ordered_logit", "mnl", "custom"))

  if (type == "ordered_logit") {
    return(
      structure(
        list(type             = "ordered_logit",
             include_location = isTRUE(include_location)),
        class = "ddcm_transition_model"
      )
    )
  }

  if (type == "mnl") {
    if (!is.function(features_fn)) {
      stop_ddcm(
        '`features_fn` must be a function(s_from, s_to, a, S, K) -> numeric ',
        'vector when type = "mnl".'
      )
    }
    return(
      structure(
        list(type        = "mnl",
             features_fn = features_fn,
             candidate_fn = candidate_fn,
             n_features  = if (!is.null(n_features)) as.integer(n_features)
                           else NULL),
        class = "ddcm_transition_model"
      )
    )
  }

  # custom
  if (!is.function(transition_fn)) {
    stop_ddcm(
      '`transition_fn` must be a function(gamma, S, K) -> ddcm_transitions ',
      'when type = "custom".'
    )
  }
  if (!is.null(gamma_names) && !is.character(gamma_names)) {
    stop_ddcm("`gamma_names` must be a character vector or NULL.")
  }
  structure(
    list(type          = "custom",
         transition_fn = transition_fn,
         gamma_names   = gamma_names),
    class = "ddcm_transition_model"
  )
}


# ── Validator ─────────────────────────────────────────────────────────────────

#' Validate a parametric transition model specification
#'
#' @param tm Object to validate.  Must be a `"ddcm_transition_model"` created
#'   by [new_transition_model()].
#' @return Invisibly returns `tm` if valid; throws an error otherwise.
#' @export
check_transition_model <- function(tm) {
  if (!inherits(tm, "ddcm_transition_model")) {
    stop_ddcm(
      "`transition_model` must be a \"ddcm_transition_model\" object from ",
      "new_transition_model()."
    )
  }
  if (!tm$type %in% c("ordered_logit", "mnl", "custom")) {
    stop_ddcm("Unknown transition model type: '", tm$type, "'.")
  }
  if (tm$type == "mnl" && !is.function(tm$features_fn)) {
    stop_ddcm("Corrupted mnl transition model: features_fn is missing.")
  }
  if (tm$type == "mnl" && !is.null(tm$candidate_fn) && !is.function(tm$candidate_fn)) {
    stop_ddcm("Corrupted mnl transition model: candidate_fn must be a function or NULL.")
  }
  if (tm$type == "custom" && !is.function(tm$transition_fn)) {
    stop_ddcm("Corrupted custom transition model: transition_fn is missing.")
  }
  invisible(tm)
}


# ── Parameter dimension helpers ───────────────────────────────────────────────

#' Number of parameters in a parametric transition model
#'
#' Returns the total number of \eqn{\gamma} parameters given the state-space
#' dimensions `S` and `K`.  For `"custom"` models this is `NA` since the
#' dimension is not determined by the type alone.
#'
#' @param tm A `"ddcm_transition_model"` object.
#' @param S  Integer. Number of states.
#' @param K  Integer. Number of actions.
#'
#' @return Integer scalar, or `NA_integer_` for `"custom"` models.
#' @export
gamma_dim <- function(tm, S, K) {
  check_transition_model(tm)
  S <- as.integer(S); K <- as.integer(K)
  if (tm$type == "ordered_logit") {
    params_per_action <- S - 1L + as.integer(tm$include_location)
    return(K * params_per_action)
  }
  if (tm$type == "mnl") {
    if (!is.null(tm$n_features)) return(as.integer(tm$n_features))
    return(NA_integer_)   # determine at solve time
  }
  NA_integer_   # custom: user knows
}


#' Default parameter names for a parametric transition model
#'
#' Auto-generates a character vector of parameter names for \eqn{\gamma}.
#' For `"custom"` models the names stored in the object are returned, or
#' `"gamma_1"`, `"gamma_2"`, \ldots are used as a fallback.
#'
#' @param tm            A `"ddcm_transition_model"` object.
#' @param S             Integer. Number of states.
#' @param K             Integer. Number of actions.
#' @param action_levels Character vector of length `K`.  Action labels.
#'
#' @return Character vector.
#' @export
gamma_names_default <- function(tm, S, K, action_levels = seq_len(K)) {
  check_transition_model(tm)
  S <- as.integer(S); K <- as.integer(K)
  al <- as.character(action_levels)

  if (tm$type == "ordered_logit") {
    n_cuts <- S - 1L
    params_per_action <- n_cuts + as.integer(tm$include_location)
    nms <- character(K * params_per_action)
    for (a in seq_len(K)) {
      base <- (a - 1L) * params_per_action
      nms[base + 1L] <- paste0("cut_", al[a], "_1")
      if (n_cuts > 1L) {
        for (j in 2L:n_cuts) {
          nms[base + j] <- paste0("cut_", al[a], "_", j, "_inc")
        }
      }
      if (tm$include_location) {
        nms[base + n_cuts + 1L] <- paste0("loc_", al[a])
      }
    }
    return(nms)
  }

  if (tm$type == "mnl") {
    p <- if (!is.null(tm$n_features)) tm$n_features else
           tryCatch(length(tm$features_fn(1L, 1L, 1L, S, K)), error = function(e) 0L)
    return(paste0("mnl_feat_", seq_len(p)))
  }

  # custom: use stored names or generic fallback
  if (!is.null(tm$gamma_names)) return(tm$gamma_names)
  NULL    # caller falls back to names(gamma_init) if present
}


# ── MNL feature precomputation ────────────────────────────────────────────────

#' Pre-compute the MNL feature tensor for a given state space
#'
#' Materialises the \eqn{(K \times S \times S \times p)} feature tensor and
#' stores it in a copy of `tm` as `tm$feature_tensor`.  Subsequent calls to
#' [build_P_from_gamma()] then use the pre-built tensor instead of calling
#' `features_fn` on every iteration, yielding a substantial speed-up in the
#' optimisation inner loop.
#'
#' @param tm A `"ddcm_transition_model"` object with `type = "mnl"`.
#' @param S  Integer. Number of states.
#' @param K  Integer. Number of actions.
#'
#' @return A copy of `tm` with `tm$feature_tensor` set (or `tm` unchanged if
#'   not an `"mnl"` model).
#' @noRd
precompute_mnl_features <- function(tm, S, K) {
  if (tm$type != "mnl") return(tm)

  # Determine n_features from a trial call
  if (is.null(tm$n_features)) {
    trial_sp <- if (is.null(tm$candidate_fn)) 1L else .mnl_candidate_states(tm, 1L, 1L, S, K)[1L]
    trial <- tryCatch(
      tm$features_fn(1L, trial_sp, 1L, S, K),
      error = function(e) stop_ddcm(
        "mnl features_fn() threw an error on a trial call: ",
        conditionMessage(e)
      )
    )
    tm$n_features <- length(trial)
  }

  p <- tm$n_features
  if (!is.null(tm$candidate_fn)) {
    candidate_sets <- vector("list", K)
    n_pairs <- 0L
    for (a in seq_len(K)) {
      candidate_sets[[a]] <- vector("list", S)
      for (s in seq_len(S)) {
        cand <- .mnl_candidate_states(tm, s, a, S, K)
        candidate_sets[[a]][[s]] <- cand
        n_pairs <- n_pairs + length(cand)
      }
    }

    bytes <- as.numeric(n_pairs) * as.numeric(p) * 8.0
    limit_mb <- getOption("ddcm.max_mnl_feature_tensor_mb", 256)
    limit_bytes <- limit_mb * 1024^2
    tm$candidate_sets <- candidate_sets
    if (is.finite(bytes) && bytes > limit_bytes) {
      warning(
        "[ddcm] Skipping precomputed sparse MNL feature rows: estimated size is ",
        round(bytes / 1024^2, 1), " MiB (limit: ", limit_mb, " MiB). ",
        "build_P_from_gamma() will evaluate candidate-set features row-wise instead."
      )
      tm$feature_rows <- NULL
      return(tm)
    }

    feature_rows <- vector("list", K)
    for (a in seq_len(K)) {
      feature_rows[[a]] <- vector("list", S)
      for (s in seq_len(S)) {
        cand <- candidate_sets[[a]][[s]]
        X_sa <- t(vapply(
          cand,
          function(sp) tm$features_fn(s, sp, a, S, K),
          numeric(p)
        ))
        feature_rows[[a]][[s]] <- X_sa
      }
    }
    tm$feature_rows <- feature_rows
    return(tm)
  }

  bytes <- as.numeric(K) * as.numeric(S) * as.numeric(S) * as.numeric(p) * 8.0
  limit_mb <- getOption("ddcm.max_mnl_feature_tensor_mb", 256)
  limit_bytes <- limit_mb * 1024^2
  if (is.finite(bytes) && bytes > limit_bytes) {
    warning(
      "[ddcm] Skipping dense MNL transition feature tensor: estimated size is ",
      round(bytes / 1024^2, 1), " MiB (limit: ", limit_mb, " MiB). ",
      "build_P_from_gamma() will evaluate features row-wise instead. ",
      "Raise options(ddcm.max_mnl_feature_tensor_mb = ...) if this allocation ",
      "is intentional."
    )
    tm$feature_tensor <- NULL
    return(tm)
  }

  # Feature tensor: K x S x S x p (action, from, to, feature)
  feat <- array(0.0, dim = c(K, S, S, p))
  for (a in seq_len(K)) {
    for (s in seq_len(S)) {
      for (sp in seq_len(S)) {
        feat[a, s, sp, ] <- tm$features_fn(s, sp, a, S, K)
      }
    }
  }
  tm$feature_tensor <- feat
  tm
}


# ── Build P from gamma ────────────────────────────────────────────────────────

#' Evaluate the parametric transition matrix at gamma
#'
#' Given a parameter vector \eqn{\gamma} and a [new_transition_model()]
#' specification, constructs and returns the corresponding `ddcm_transitions`
#' object (a named list of \eqn{S \times S} row-stochastic sparse matrices).
#'
#' @param tm            A `"ddcm_transition_model"` object.
#' @param gamma         Numeric vector of transition parameters.
#' @param S             Integer. Number of states.
#' @param K             Integer. Number of actions.
#' @param action_levels Character vector of action labels.  Used as list names
#'   on the returned object.  Default `1:K`.
#'
#' @return A `ddcm_transitions` object.
#' @importFrom stats plogis
#' @export
build_P_from_gamma <- function(tm, gamma, S, K,
                                action_levels = seq_len(K)) {
  check_transition_model(tm)
  S  <- as.integer(S);  K  <- as.integer(K)
  al <- as.character(action_levels)

  if (tm$type == "ordered_logit") {
    return(.orl_build_P(gamma, S, K, tm$include_location, al))
  }

  if (tm$type == "mnl") {
    return(.mnl_build_P(tm, gamma, S, K, al))
  }

  # custom
  P <- tryCatch(
    tm$transition_fn(gamma, S, K),
    error = function(e) stop_ddcm(
      "Custom transition_fn() threw an error: ", conditionMessage(e)
    )
  )
  if (!inherits(P, "ddcm_transitions")) {
    stop_ddcm(
      "Custom transition_fn() must return a ddcm_transitions object ",
      "from estimate_transitions() or with the same structure."
    )
  }
  P
}


# ── Internal: ordered-logit P builder ────────────────────────────────────────

#' @noRd
.orl_build_P <- function(gamma, S, K, include_location, action_levels) {
  n_cuts            <- S - 1L
  params_per_action <- n_cuts + as.integer(include_location)

  P_list <- vector("list", K)
  names(P_list) <- as.character(action_levels)

  for (a in seq_len(K)) {
    base_idx <- (a - 1L) * params_per_action
    raw      <- gamma[base_idx + seq_len(params_per_action)]

    # Ordered cutpoints via log-spacing (raw[1] free, rest are log-increments)
    if (n_cuts == 1L) {
      cuts <- raw[1L]
    } else {
      cuts <- cumsum(c(raw[1L], exp(raw[2L:n_cuts])))
    }

    lambda <- if (include_location) raw[params_per_action] else 0.0

    # Build S × S probability matrix
    Pmat <- matrix(0.0, S, S)
    for (s in seq_len(S)) {
      eta       <- lambda * s
      cdf       <- c(0.0, plogis(cuts - eta), 1.0)
      Pmat[s, ] <- diff(cdf)
    }

    P_list[[a]] <- Matrix::Matrix(Pmat, sparse = TRUE)
  }

  structure(
    P_list,
    class         = c("ddcm_transitions", "ddcm_transition", "list"),
    n_states      = S,
    n_actions     = K,
    action_levels = action_levels
  )
}


# ── Internal: MNL P builder ───────────────────────────────────────────────────

#' @noRd
.mnl_build_P <- function(tm, gamma, S, K, action_levels) {
  feat <- tm$feature_tensor    # may be NULL if not precomputed
  feature_rows <- tm$feature_rows
  candidate_sets <- tm$candidate_sets

  P_list  <- vector("list", K)
  names(P_list) <- as.character(action_levels)

  if (!is.null(candidate_sets) || !is.null(tm$candidate_fn)) {
    for (a in seq_len(K)) {
      i_idx <- integer(0L)
      j_idx <- integer(0L)
      x_val <- numeric(0L)
      for (s in seq_len(S)) {
        cand <- if (!is.null(candidate_sets)) {
          candidate_sets[[a]][[s]]
        } else {
          .mnl_candidate_states(tm, s, a, S, K)
        }

        X_sa <- if (!is.null(feature_rows) && !is.null(feature_rows[[a]][[s]])) {
          feature_rows[[a]][[s]]
        } else {
          t(vapply(
            cand,
            function(sp) tm$features_fn(s, sp, a, S, K),
            numeric(tm$n_features)
          ))
        }

        lp <- as.numeric(X_sa %*% gamma)
        lp <- lp - max(lp)
        p <- exp(lp)
        probs <- p / sum(p)

        i_idx <- c(i_idx, rep.int(s, length(cand)))
        j_idx <- c(j_idx, cand)
        x_val <- c(x_val, probs)
      }
      P_list[[a]] <- Matrix::sparseMatrix(i = i_idx, j = j_idx, x = x_val,
                                          dims = c(S, S))
    }

    return(structure(
      P_list,
      class         = c("ddcm_transitions", "ddcm_transition", "list"),
      n_states      = S,
      n_actions     = K,
      action_levels = action_levels
    ))
  }

  for (a in seq_len(K)) {
    Pmat <- matrix(0.0, S, S)
    for (s in seq_len(S)) {
      if (!is.null(feat)) {
        # feat[a, s, , ] is (S x p) — pre-computed feature matrix for (a, s)
        X_sa <- feat[a, s, , , drop = FALSE]
        dim(X_sa) <- c(S, tm$n_features)
        lp <- as.numeric(X_sa %*% gamma)
      } else {
        lp <- vapply(seq_len(S),
                     function(sp) sum(tm$features_fn(s, sp, a, S, K) * gamma),
                     numeric(1L))
      }
      # Numerically stable softmax
      lp <- lp - max(lp)
      p  <- exp(lp)
      Pmat[s, ] <- p / sum(p)
    }
    P_list[[a]] <- Matrix::Matrix(Pmat, sparse = TRUE)
  }

  structure(
    P_list,
    class         = c("ddcm_transitions", "ddcm_transition", "list"),
    n_states      = S,
    n_actions     = K,
    action_levels = action_levels
  )
}


# ── Internal: MNL candidate-set validator ────────────────────────────────────

#' @noRd
.mnl_candidate_states <- function(tm, s_from, a, S, K) {
  cand <- tryCatch(
    tm$candidate_fn(s_from, a, S, K),
    error = function(e) stop_ddcm(
      "mnl candidate_fn() threw an error: ", conditionMessage(e)
    )
  )
  if (!is.numeric(cand) || length(cand) < 1L || any(!is.finite(cand))) {
    stop_ddcm("mnl candidate_fn() must return a non-empty numeric vector of state indices.")
  }
  cand <- unique(as.integer(cand))
  if (any(cand < 1L | cand > S)) {
    stop_ddcm("mnl candidate_fn() returned indices outside 1:S.")
  }
  cand
}


# ── Internal: extract transition triples ──────────────────────────────────────

#' Extract consecutive (from_state, action_id, to_state) triples from panel
#'
#' Replicates the consecutive-observation logic in [estimate_transitions()] to
#' produce the (s_t, a_t, s_t1) triples needed for the transition
#' log-likelihood component of the joint NFXP objective.
#'
#' @param dt           data.table with state / action / optional id / time.
#' @param state_var    Name of the integer state-index column.
#' @param action_var   Name of the action column.
#' @param action_levels Action levels vector (for mapping to 1..K integers).
#' @param id_var       Panel unit identifier, or `NULL`.
#' @param time_var     Integer time column, or `NULL`.
#'
#' @return A list with elements `from` (integer), `action_id` (integer),
#'   `to` (integer) — all of the same length N' ≤ N.
#' @noRd
.extract_trans_pairs <- function(dt, state_var, action_var,
                                  action_levels, id_var, time_var) {
  dt2 <- data.table::copy(dt)

  # Temporal sort
  sort_cols <- c(id_var, time_var)   # NULLs dropped by c()
  if (length(sort_cols) > 0L) data.table::setorderv(dt2, sort_cols)

  # Lead next-state — group by panel unit if id_var is provided
  by_cols <- if (!is.null(id_var)) id_var else character(0L)
  dt2[, to_state := data.table::shift(get(state_var), n = 1L, type = "lead"),
      by = by_cols]

  # Guard: only consecutive time periods
  if (!is.null(time_var)) {
    dt2[, time_diff :=
          data.table::shift(get(time_var), n = 1L, type = "lead") -
          get(time_var),
        by = by_cols]
    dt2 <- dt2[time_diff == 1L]
    dt2[, time_diff := NULL]
  }

  dt2 <- dt2[!is.na(to_state)]

  if (nrow(dt2) == 0L) {
    return(list(from = integer(0L), action_id = integer(0L),
                to   = integer(0L)))
  }

  list(
    from      = as.integer(dt2[[state_var]]),
    action_id = match(dt2[[action_var]], action_levels),
    to        = as.integer(dt2[["to_state"]])
  )
}


# ── Internal: transition log-likelihood ───────────────────────────────────────

#' Transition log-likelihood given (from, action, to) triples
#'
#' Computes \eqn{\sum_i \log P(s'_i \mid s_i, a_i;\hat\gamma)} for a
#' pre-materialised list of dense transition matrices.
#'
#' @param P_dense    A list of K S×S dense numeric matrices (row-stochastic).
#' @param from       Integer vector: starting state indices.
#' @param action_id  Integer vector: action indices (1..K).
#' @param to         Integer vector: next-state indices.
#'
#' @return Scalar log-likelihood.
#' @noRd
.trans_loglik_vec <- function(P_dense, from, action_id, to) {
  n   <- length(from)
  if (n == 0L) return(0.0)
  K   <- length(P_dense)
  ll  <- 0.0
  for (k in seq_len(K)) {
    idx <- which(action_id == k)
    if (length(idx) == 0L) next
    Pk  <- P_dense[[k]]
    probs <- Pk[cbind(from[idx], to[idx])]
    ll <- ll + sum(.safe_log(probs))
  }
  ll
}


# ── S3 print ──────────────────────────────────────────────────────────────────

#' Print a parametric transition model specification
#'
#' @param x   A `"ddcm_transition_model"` object.
#' @param ... Ignored.
#' @return Invisibly returns `x`.
#' @export
print.ddcm_transition_model <- function(x, ...) {
  cat(sprintf("<ddcm_transition_model>  type = %s\n", x$type))
  if (x$type == "ordered_logit") {
    cat(sprintf("  include_location : %s\n", x$include_location))
    cat("  Parameters       : (S-1) log-spaced cutpoints per action",
        if (x$include_location) " + per-action location slope" else "",
        "\n", sep = "")
    cat("  gamma_dim(tm,S,K): K * (S - 1",
        if (x$include_location) " + 1" else "", ")\n", sep = "")
  } else if (x$type == "mnl") {
    p <- x$n_features
    cat(sprintf("  n_features       : %s\n",
                if (!is.null(p)) as.character(p) else "(determined at solve time)"))
    cat("  features_fn      : <function>\n")
  } else {
    cat("  transition_fn    : <function>\n")
    if (!is.null(x$gamma_names))
      cat(sprintf("  gamma_names      : %s\n",
                  paste(x$gamma_names, collapse = ", ")))
  }
  invisible(x)
}
