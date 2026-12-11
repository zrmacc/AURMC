test_that("Test interpolation.", {
  
  # Case 1.
  data <- data.frame(
    idx = c(1, 1, 2, 2),
    status = c(1, 0, 1, 2),
    time = c(0, 1, 0, 1),
    value = c(0, 1, 0, -1)
  )
  
  grid <- c(0, 0.5, 1.0)
  obs <- Interpolate(
    data = data,
    grid = grid
  )
  
  exp <- data.frame(
    idx = c(rep(1, 3), rep(2, 3)),
    status = c(1, 1, 0, 1, 1, 2),
    time = rep(grid, 2),
    value = c(grid, -1 * grid)
  )
  expect_equal(obs, exp)
  
  # Case 2.
  data <- data.frame(
    idx = c(1, 1),
    status = c(1, 2),
    time = c(0, 1),
    value = c(0, 1)
  )
  
  grid <- c(0, 1, 2)
  obs <- Interpolate(
    data = data,
    grid = grid,
    rm_na = FALSE
  )
  
  exp <- data.frame(
    idx = c(1, 1, 1),
    status = c(1, 2, 2),
    time = c(0, 1, 2),
    value = c(0, 1, NA)
  )
  expect_equal(obs, exp)
  
})

test_that("Interpolate preserves character identifiers and orders records.", {
  data <- data.frame(
    idx = c("b", "a", "b", "a"),
    status = c(2, 0, 1, 1),
    time = c(1, 1, 0, 0),
    value = c(-1, 1, 0, 0)
  )
  out <- Interpolate(data, grid = c(0, 0.5, 1))
  expect_type(out$idx, "character")
  expect_setequal(unique(out$idx), c("a", "b"))
  expect_equal(out$value[out$idx == "a"], c(0, 0.5, 1))
  expect_equal(out$value[out$idx == "b"], c(0, -0.5, -1))
})

test_that("Interpolate keeps the recorded death when its outcome is missing", {
  data <- data.frame(
    idx = c(1, 1, 1, 2, 2), status = c(1, 1, 2, 1, 0),
    time = c(0, 1, 2, 0, 2.5), value = c(2, 4, NA, 3, 3)
  )
  out <- Interpolate(data, grid = c(0, 0.5, 1, 1.5, 2.5))
  subject <- out[out$idx == 1, ]

  # Keep the measured value at time 1, even with the adjacent missing value.
  # Keep the off-grid death at time 2 and drop rows after it.
  expect_equal(subject$time, c(0, 0.5, 1, 2))
  expect_equal(subject$status, c(1, 1, 1, 2))
  expect_equal(subject$value, c(2, 3, 4, NA))
  expect_equal(AURMC(out, tau = 2.5, censor_after_last = FALSE)$auc, 7.75)
})

test_that("Interpolate keeps baseline and censoring rows even with missing values", {
  data <- data.frame(idx = 1, status = c(1, 0), time = c(0, 1), value = NA_real_)
  out <- Interpolate(data, grid = c(0, 0.5, 1.5))

  expect_equal(out, data)
  expect_equal(AURMC(out, tau = 1, censor_after_last = FALSE)$auc, 0)
})
