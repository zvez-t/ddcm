library(data.table)

# ── Shared fixtures ───────────────────────────────────────────────────────────

make_continuous_dt <- function() {
  data.table(
    x = c(0, 25, 50, 75, 100),
    y = c(10, 20, 30, 40, 50)
  )
}

make_state_dt <- function() {
  data.table(
    x_bin = c(1L, 1L, 2L, 2L, 3L, 3L),
    y_bin = c(1L, 2L, 1L, 2L, 1L, 2L)
  )
}

# ── discretize() ─────────────────────────────────────────────────────────────

test_that("discretize() adds _bin columns via quantile breaks", {
  dt  <- make_continuous_dt()
  out <- discretize(dt, cols = "x", breaks = list(x = 4L))

  expect_true("x_bin" %in% names(out))
  expect_type(out$x_bin, "integer")
  # All values must be assigned to some bin (uniform data → no NAs)
  expect_false(anyNA(out$x_bin))
  # Bin codes are in 1..4
  expect_true(all(out$x_bin %in% 1:4))
})

test_that("discretize() accepts explicit numeric breakpoints", {
  dt  <- make_continuous_dt()
  out <- discretize(dt, cols = "x", breaks = list(x = c(0, 50, 100)))

  expect_true("x_bin" %in% names(out))
  # Two bins expected: (0,50] and (50,100]
  expect_equal(sort(unique(out$x_bin)), c(1L, 2L))
})

test_that("discretize() handles multiple columns simultaneously", {
  dt  <- make_continuous_dt()
  out <- discretize(dt, cols = c("x", "y"),
                    breaks = list(x = 2L, y = 2L))
  expect_true(all(c("x_bin", "y_bin") %in% names(out)))
})

test_that("discretize() does not modify the original data.table", {
  dt  <- make_continuous_dt()
  ref <- copy(dt)
  discretize(dt, cols = "x", breaks = list(x = 3L))
  # Original must be unchanged (discretize() works on a copy via check_data)
  expect_equal(names(dt), names(ref))
})

test_that("discretize() errors when a column is missing from breaks", {
  dt <- make_continuous_dt()
  expect_error(
    discretize(dt, cols = "x", breaks = list()),
    class = "ddcm_error"
  )
})

test_that("discretize() errors on non-numeric column", {
  dt <- data.table(label = c("a", "b", "c"))
  expect_error(
    discretize(dt, cols = "label", breaks = list(label = 3L)),
    class = "ddcm_error"
  )
})

test_that("discretize() errors when n_bins < 2", {
  dt <- make_continuous_dt()
  expect_error(
    discretize(dt, cols = "x", breaks = list(x = 1L)),
    class = "ddcm_error"
  )
})

test_that("discretize() errors on a single unique value (cannot form bins)", {
  dt <- data.table(x = rep(5, 10))
  expect_error(
    discretize(dt, cols = "x", breaks = list(x = 3L)),
    class = "ddcm_error"
  )
})

# ── build_state_space() ───────────────────────────────────────────────────────

test_that("build_state_space() returns the correct list structure", {
  ss <- build_state_space(make_state_dt(), state_vars = c("x_bin", "y_bin"))
  expect_named(ss, c("states", "data", "n_states"))
})

test_that("build_state_space() finds all unique states", {
  ss <- build_state_space(make_state_dt(), state_vars = c("x_bin", "y_bin"))
  expect_equal(ss$n_states, 6L)   # 3 x-bins × 2 y-bins
  expect_equal(nrow(ss$states), 6L)
})

test_that("build_state_space() state_id is contiguous from 1 to n_states", {
  ss <- build_state_space(make_state_dt(), state_vars = c("x_bin", "y_bin"))
  expect_equal(sort(ss$states$state_id), seq_len(ss$n_states))
})

test_that("build_state_space() state_ids are lexicographically ordered", {
  ss <- build_state_space(make_state_dt(), state_vars = c("x_bin", "y_bin"))
  # Lexicographic order: (1,1), (1,2), (2,1), (2,2), (3,1), (3,2)
  expect_equal(ss$states$x_bin, c(1L, 1L, 2L, 2L, 3L, 3L))
  expect_equal(ss$states$y_bin, c(1L, 2L, 1L, 2L, 1L, 2L))
  expect_equal(ss$states$state_id, 1:6)
})

test_that("build_state_space() merges state_id back into every data row", {
  ss <- build_state_space(make_state_dt(), state_vars = c("x_bin", "y_bin"))
  expect_equal(nrow(ss$data), nrow(make_state_dt()))
  expect_true("state_id" %in% names(ss$data))
  expect_false(anyNA(ss$data$state_id))
})

test_that("build_state_space() min_obs drops sparse states and sets NA", {
  # x_bin=3,y_bin=2 has only 1 observation; min_obs=2 should exclude it
  dt <- data.table(
    x_bin = c(1L, 1L, 2L, 2L, 3L),
    y_bin = c(1L, 1L, 1L, 1L, 2L)
  )
  expect_message(
    ss <- build_state_space(dt, state_vars = c("x_bin", "y_bin"), min_obs = 2L),
    regexp = "dropping"
  )
  # Sparse state row should have state_id = NA in the merged data
  sparse_rows <- ss$data[x_bin == 3L & y_bin == 2L]
  expect_true(all(is.na(sparse_rows$state_id)))
  # n_states reflects only retained states
  expect_equal(ss$n_states, 2L)   # (1,1) and (2,1) have >= 2 obs
})

test_that("build_state_space() errors on missing state_vars columns", {
  expect_error(
    build_state_space(make_state_dt(), state_vars = c("x_bin", "missing")),
    class = "ddcm_error"
  )
})

test_that("build_state_space() errors on invalid min_obs", {
  dt <- make_state_dt()
  expect_error(build_state_space(dt, "x_bin", min_obs = -1L), class = "ddcm_error")
  expect_error(build_state_space(dt, "x_bin", min_obs = 1.5), class = "ddcm_error")
})

test_that("build_state_space() works with a single state variable", {
  dt <- data.table(s = c(1L, 1L, 2L, 3L, 3L, 3L))
  ss <- build_state_space(dt, state_vars = "s")
  expect_equal(ss$n_states, 3L)
})

# ── impute_panel() ────────────────────────────────────────────────────────────

test_that("impute_panel() inserts missing rows for a simple gap", {
  dt  <- data.table(id = c(1, 1, 1), t = c(1L, 3L, 5L), x = c(10, 30, 50))
  expect_message(
    out <- impute_panel(dt, id_var = "id", time_var = "t"),
    regexp = "inserted"
  )
  expect_equal(nrow(out), 5L)   # t = 1,2,3,4,5 for id = 1
})

test_that("impute_panel() linearly interpolates numeric columns", {
  dt  <- data.table(id = 1L, t = c(1L, 3L), x = c(10, 30))
  suppressMessages(out <- impute_panel(dt, id_var = "id", time_var = "t"))
  mid <- out[t == 2L, x]
  expect_equal(mid, 20)
})

test_that("impute_panel() leaves a balanced panel unchanged", {
  dt  <- data.table(id = rep(1:2, each = 3), t = rep(1:3, 2), x = 1:6)
  out <- impute_panel(dt, id_var = "id", time_var = "t")
  expect_equal(nrow(out), nrow(dt))
  # Values must be unchanged
  setkey(out, id, t)
  setkey(dt,  id, t)
  expect_equal(out$x, dt$x)
})

test_that("impute_panel() handles multiple panel units independently", {
  dt <- data.table(
    id = c(1L, 1L, 2L, 2L),
    t  = c(1L, 3L, 1L, 4L),
    x  = c(0,  20,  0, 30)
  )
  suppressMessages(out <- impute_panel(dt, id_var = "id", time_var = "t"))
  # id=1 should have t=1,2,3; id=2 should have t=1,2,3,4
  expect_equal(nrow(out[id == 1L]), 3L)
  expect_equal(nrow(out[id == 2L]), 4L)
})

test_that("impute_panel() leaves non-numeric columns as NA in inserted rows", {
  dt <- data.table(id = 1L, t = c(1L, 3L), x = c(5, 15), label = c("a", "c"))
  suppressMessages(out <- impute_panel(dt, id_var = "id", time_var = "t"))
  expect_true(is.na(out[t == 2L, label]))
})

test_that("impute_panel() errors on non-integer time variable", {
  dt <- data.table(id = 1L, t = c(1.5, 2.5), x = c(1, 2))
  expect_error(
    impute_panel(dt, id_var = "id", time_var = "t"),
    class = "ddcm_error"
  )
})

test_that("impute_panel() errors when time_var column is non-numeric", {
  dt <- data.table(id = 1L, t = c("a", "b"), x = 1:2)
  expect_error(
    impute_panel(dt, id_var = "id", time_var = "t"),
    class = "ddcm_error"
  )
})

test_that("impute_panel() errors on missing required columns", {
  dt <- data.table(id = 1:3, x = 1:3)
  expect_error(
    impute_panel(dt, id_var = "id", time_var = "t"),
    class = "ddcm_error"
  )
})


# ── build_joint_state_space() ────────────────────────────────────────────────

test_that("joint state space is Cartesian product of per-agent spaces", {
  dt1 <- data.table(x_bin = 1:3)
  dt2 <- data.table(y_bin = 1:4)
  ss1 <- build_state_space(dt1, state_vars = "x_bin")
  ss2 <- build_state_space(dt2, state_vars = "y_bin")

  jss <- build_joint_state_space(list(a1 = ss1, a2 = ss2))

  expect_equal(jss$n_states, ss1$n_states * ss2$n_states)
  expect_s3_class(jss, "ddcm_space")
  expect_true(all(c("a1_state_id", "a2_state_id", "state_id") %in%
                    names(jss$states)))
})

test_that("joint state space with N=1 has same count as single-agent space", {
  dt <- data.table(x_bin = 1:6)
  ss <- build_state_space(dt, state_vars = "x_bin")
  jss <- build_joint_state_space(list(solo = ss))
  expect_equal(jss$n_states, ss$n_states)
})

test_that("joint state space with three agents has product dimensions", {
  dt  <- data.table(b = 1:2)
  ss2 <- build_state_space(dt, state_vars = "b")
  jss <- build_joint_state_space(list(a = ss2, b = ss2, c = ss2))
  expect_equal(jss$n_states, 2L * 2L * 2L)
})

test_that("build_joint_state_space errors on empty list", {
  expect_error(build_joint_state_space(list()), class = "ddcm_error")
})

test_that("build_joint_state_space errors on unnamed list", {
  dt <- data.table(x = 1:3)
  ss <- build_state_space(dt, state_vars = "x")
  expect_error(build_joint_state_space(list(ss, ss)), class = "ddcm_error")
})
