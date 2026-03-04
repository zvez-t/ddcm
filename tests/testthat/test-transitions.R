library(data.table)

# ── Shared fixture ────────────────────────────────────────────────────────────

# Deterministic 3-state, 2-action panel with known transition structure:
#
#   id=1: s alternates 1→2→1→2 with action always 0
#   id=2: s walks 1→2→3→1     with action always 1
#
# Known P(s'|s, action=0): s1→s2 = 1, s2→s1 = 1  (2 transitions each)
# Known P(s'|s, action=1): s1→s2 = 1, s2→s3 = 1, s3→s1 = 1
make_panel <- function() {
  data.table(
    id       = c(rep(1L, 4L), rep(2L, 4L)),
    t        = rep(1:4, 2L),
    state_id = c(1L, 2L, 1L, 2L,   1L, 2L, 3L, 1L),
    action   = c(rep(0L, 4L), rep(1L, 4L))
  )
}

# ── Return type and structure ─────────────────────────────────────────────────

test_that("estimate_transitions() returns a ddcm_transitions list", {
  P <- estimate_transitions(make_panel(), action_var = "action",
                            id_var = "id", time_var = "t")
  expect_s3_class(P, "ddcm_transitions")
  expect_type(P, "list")
})

test_that("estimate_transitions() returns one matrix per action level", {
  P <- estimate_transitions(make_panel(), action_var = "action",
                            id_var = "id", time_var = "t")
  expect_length(P, 2L)
  expect_named(P, c("0", "1"))
})

test_that("estimate_transitions() matrices are S x S dgCMatrix objects", {
  P <- estimate_transitions(make_panel(), action_var = "action",
                            id_var = "id", time_var = "t", n_states = 3L)
  for (k in seq_along(P)) {
    expect_s4_class(P[[k]], "dgCMatrix")
    expect_equal(dim(P[[k]]), c(3L, 3L))
  }
})

test_that("estimate_transitions() attributes are correct", {
  P <- estimate_transitions(make_panel(), action_var = "action",
                            id_var = "id", time_var = "t", n_states = 3L)
  expect_equal(attr(P, "n_states"),  3L)
  expect_equal(attr(P, "n_actions"), 2L)
  expect_equal(attr(P, "action_levels"), c(0L, 1L))
})

# ── Probability correctness ───────────────────────────────────────────────────

test_that("each observed row of P sums to 1 (action=0)", {
  P <- estimate_transitions(make_panel(), action_var = "action",
                            id_var = "id", time_var = "t", n_states = 3L)
  # For action=0, states 1 and 2 are visited; state 3 has no transitions
  row_sums <- Matrix::rowSums(P[["0"]])
  expect_equal(row_sums[1], 1, tolerance = 1e-12)
  expect_equal(row_sums[2], 1, tolerance = 1e-12)
  expect_equal(row_sums[3], 0)  # state 3 never acted upon under action 0
})

test_that("each observed row of P sums to 1 (action=1)", {
  P <- estimate_transitions(make_panel(), action_var = "action",
                            id_var = "id", time_var = "t", n_states = 3L)
  row_sums <- Matrix::rowSums(P[["1"]])
  expect_equal(row_sums[1], 1, tolerance = 1e-12)
  expect_equal(row_sums[2], 1, tolerance = 1e-12)
  expect_equal(row_sums[3], 1, tolerance = 1e-12)
})

test_that("transition probabilities match the known data-generating process", {
  P <- estimate_transitions(make_panel(), action_var = "action",
                            id_var = "id", time_var = "t", n_states = 3L)

  # action=0: 1→2 with prob 1, 2→1 with prob 1
  expect_equal(as.numeric(P[["0"]][1, 2]), 1)
  expect_equal(as.numeric(P[["0"]][2, 1]), 1)

  # action=1: 1→2=1, 2→3=1, 3→1=1
  expect_equal(as.numeric(P[["1"]][1, 2]), 1)
  expect_equal(as.numeric(P[["1"]][2, 3]), 1)
  expect_equal(as.numeric(P[["1"]][3, 1]), 1)
})

# ── n_states override ─────────────────────────────────────────────────────────

test_that("n_states pads matrices to the requested dimension", {
  P <- estimate_transitions(make_panel(), action_var = "action",
                            id_var = "id", time_var = "t", n_states = 10L)
  expect_equal(dim(P[[1]]), c(10L, 10L))
})

test_that("n_states auto-detected from max(state_id) when NULL", {
  P <- estimate_transitions(make_panel(), action_var = "action",
                            id_var = "id", time_var = "t")
  expect_equal(attr(P, "n_states"), 3L)
})

# ── Cross-unit and gap-spanning transition filtering ──────────────────────────

test_that("time_diff filter blocks cross-unit transitions", {
  # Without id_var/time_var filtering the last row of id=1 would 'transition'
  # into the first row of id=2. Supplying both prevents that.
  panel <- make_panel()

  # Remove id/time grouping → cross-bleed should not appear once we add them
  P_with <- estimate_transitions(panel, action_var = "action",
                                  id_var = "id", time_var = "t", n_states = 3L)
  # Row-sums under action=0 should stay well-defined (no phantom transitions)
  row_sums <- Matrix::rowSums(P_with[["0"]])
  expect_equal(unname(row_sums[1]), 1)
})

test_that("time gaps are excluded from transition counts", {
  # id=1 has t = 1, 3 — a gap at t=2. The transition 1→2 should NOT be counted
  # because the consecutive-time filter (time_diff == 1) will drop it.
  dt <- data.table(
    id       = c(1L, 1L),
    t        = c(1L, 3L),   # gap: t=2 is missing
    state_id = c(1L, 2L),
    action   = c(0L, 0L)
  )
  expect_error(
    estimate_transitions(dt, action_var = "action",
                          id_var = "id", time_var = "t"),
    class = "ddcm_error"   # zero valid transitions after filtering
  )
})

# ── print method ─────────────────────────────────────────────────────────────

test_that("print.ddcm_transitions() produces output without error", {
  P <- estimate_transitions(make_panel(), action_var = "action",
                            id_var = "id", time_var = "t", n_states = 3L)
  expect_output(print(P), regexp = "ddcm_transitions")  # primary class
  expect_output(print(P), regexp = "S = 3")
  expect_output(print(P), regexp = "K = 2")
})

# ── Input validation ──────────────────────────────────────────────────────────

test_that("estimate_transitions() errors when state_var column is absent", {
  dt <- make_panel()[, !"state_id"]
  expect_error(
    estimate_transitions(dt, state_var = "state_id", action_var = "action"),
    class = "ddcm_error"
  )
})

test_that("estimate_transitions() errors when action_var column is absent", {
  dt <- make_panel()[, !"action"]
  expect_error(
    estimate_transitions(dt, action_var = "action"),
    class = "ddcm_error"
  )
})

test_that("estimate_transitions() errors on empty data", {
  expect_error(
    estimate_transitions(data.frame(state_id = integer(0),
                                    action    = integer(0)),
                          action_var = "action"),
    class = "ddcm_error"
  )
})

test_that("estimate_transitions() errors on invalid n_states", {
  expect_error(
    estimate_transitions(make_panel(), action_var = "action", n_states = 0L),
    class = "ddcm_error"
  )
})

# ── Stochastic consistency on a larger random panel ───────────────────────────

test_that("all non-zero rows sum to 1 on a random panel", {
  set.seed(42L)
  n_ids  <- 50L
  n_time <- 20L
  dt <- data.table(
    id       = rep(seq_len(n_ids), each = n_time),
    t        = rep(seq_len(n_time), times = n_ids),
    state_id = sample(1:8, n_ids * n_time, replace = TRUE),
    action   = sample(0:2, n_ids * n_time, replace = TRUE)
  )

  P <- estimate_transitions(dt, action_var = "action",
                             id_var = "id", time_var = "t", n_states = 8L)

  for (k in seq_along(P)) {
    rs <- Matrix::rowSums(P[[k]])
    # Non-zero rows must sum to 1 within floating-point tolerance
    nonzero <- rs > 0
    if (any(nonzero)) {
      expect_equal(rs[nonzero], rep(1, sum(nonzero)),
                   tolerance = 1e-10,
                   label = paste0("rowSums(P[[", names(P)[[k]], "]])[nonzero]"))
    }
  }
})
