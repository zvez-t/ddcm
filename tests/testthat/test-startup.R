library(ddcm)

test_that(".onAttach() is silent in non-interactive sessions", {
  on_attach <- ddcm:::.onAttach
  environment(on_attach) <- list2env(
    list(
      interactive = function() FALSE,
      packageStartupMessage = function(...) {
        stop("packageStartupMessage should not be called")
      }
    ),
    parent = environment(on_attach)
  )

  expect_invisible(
    on_attach("dummy-lib", "ddcm")
  )
})

test_that(".onAttach() reports active C++ engine when available", {
  startup_msg <- NULL
  on_attach <- ddcm:::.onAttach
  environment(on_attach) <- list2env(
    list(
      interactive = function() TRUE,
      .ddcm_rcpp_loaded = function() TRUE,
      packageStartupMessage = function(...) {
        startup_msg <<- paste(..., collapse = "")
        invisible(NULL)
      }
    ),
    parent = environment(on_attach)
  )

  on_attach("dummy-lib", "ddcm")

  expect_match(startup_msg, "C++ engine active", fixed = TRUE)
  expect_match(startup_msg, 'engine = "r"')
})

test_that(".onAttach() reports pure-R mode when C++ is unavailable", {
  startup_msg <- NULL
  on_attach <- ddcm:::.onAttach
  environment(on_attach) <- list2env(
    list(
      interactive = function() TRUE,
      .ddcm_rcpp_loaded = function() FALSE,
      packageStartupMessage = function(...) {
        startup_msg <<- paste(..., collapse = "")
        invisible(NULL)
      }
    ),
    parent = environment(on_attach)
  )

  on_attach("dummy-lib", "ddcm")

  expect_match(startup_msg, "Running in pure-R mode")
  expect_match(startup_msg, "without-rcpp")
})
