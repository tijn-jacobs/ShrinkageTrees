# Preliminary fit that centres and scales a censored outcome.
# censored_info() uses survival::survreg() and falls back on
# .censored_normal_fit(), which maximises the same likelihood in base R.

# Events, right-censored rows and interval-censored rows, as bounds
mixed_bounds <- function(n = 800L) {
  log_t <- rnorm(n, 1, 1.2)
  type  <- sample(c("event", "right", "interval"), n, replace = TRUE)
  lo <- ifelse(type == "interval", floor(log_t),
               ifelse(type == "right", log_t - rexp(n), log_t))
  hi <- ifelse(type == "interval", floor(log_t) + 1,
               ifelse(type == "right", Inf, log_t))
  list(lo = lo, hi = hi, status = as.integer(type == "event"))
}

test_that("the base R fit has the closed form when every row is an event", {
  set.seed(1)
  y    <- rnorm(500, 2, 1.5)
  info <- .censored_normal_fit(y, y)
  expect_equal(info$mu, mean(y), tolerance = 1e-4)
  expect_equal(info$sd, sqrt(mean((y - mean(y))^2)), tolerance = 1e-4)
})

test_that("the base R fit agrees with survreg", {
  skip_if_not_installed("survival")
  set.seed(1)

  d    <- mixed_bounds()
  info <- .censored_normal_fit(d$lo, d$hi)
  ref  <- survival::survreg(
    survival::Surv(d$lo, ifelse(is.finite(d$hi), d$hi, NA),
                   type = "interval2") ~ 1,
    dist = "gaussian")
  expect_equal(info$mu, as.numeric(ref$coefficients[1]), tolerance = 1e-3)
  expect_equal(info$sd, as.numeric(ref$scale), tolerance = 1e-3)
})

test_that("censored_info falls back when survreg fails or does not converge", {
  skip_if_not_installed("survival")
  skip_if_not_installed("testthat", "3.1.7")
  set.seed(2)

  d     <- mixed_bounds()
  y     <- d$lo
  right <- censored_info(y, d$status)
  inter <- censored_info(y, d$status, left_time = d$lo, right_time = d$hi)

  failures <- list(
    function(...) stop("no fit"),
    function(...) warning("Ran out of iterations and did not converge")
  )
  for (failure in failures) {
    local_mocked_bindings(survreg = failure, .package = "survival")
    expect_no_warning(right_fb <- censored_info(y, d$status))
    expect_no_warning(
      inter_fb <- censored_info(y, d$status,
                                left_time = d$lo, right_time = d$hi)
    )
    expect_equal(right_fb, right, tolerance = 1e-3)
    expect_equal(inter_fb, inter, tolerance = 1e-3)
  }
})

test_that("data without events or finite intervals give finite values", {
  info <- .censored_normal_fit(c(1, 2, 3), rep(Inf, 3))
  expect_true(is.finite(info$mu) && is.finite(info$sd) && info$sd > 0)
})
