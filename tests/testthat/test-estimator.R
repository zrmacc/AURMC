test_that("Test estimator.", {
  
  df <- data.frame(
    idx = c(1, 1, 2, 2, 2, 3, 3, 3, 3),
    status = c(1, 0, 1, 1, 0, 1, 1, 1, 0),
    time = c(0, 0.5, 0, 1, 1.5, 0, 1, 2, 2.5),
    value = c(1, NA, 1, 1, NA, 1, 1, 1, NA)
  )
  expect_error(InputCheck(df), NA)
  
  # Observed.
  obs <- EstimatorR(
    idx = df$idx,
    status = df$status,
    time = df$time,
    value = df$value,
    return_auc = FALSE
  )
  
  # Expected.
  n_times <- length(unique(df$time))
  expect_equal(obs$exp, rep(1, n_times))
  
  # Observed.
  obs <- EstimatorR(
    idx = df$idx,
    status = df$status,
    time = df$time,
    value = df$value,
    return_auc = TRUE,
    trunc_time = 1.25
  )
  
  # Expected.
  expect_equal(obs, 1.25)
  
})


test_that("Test integration method.", {
  
  df <- data.frame(
    idx = c(1, 1, 1, 1, 1, 1),
    time = c(0, 1, 2, 3, 4, 5),
    status = c(1, 1, 1, 1, 1, 0),
    value = c(5, 4, 3, 2, 1, 0)
  )
  
  # Left sum.
  obs <- AURMC(df, int_method = "left")
  exp <- 5 + 4 + 3 + 2 + 1
  expect_equal(obs$auc[1], exp)
  
  # Right sum.
  obs <- AURMC(df, int_method = "right")
  exp <- 4 + 3 + 2 + 1 + 0
  expect_equal(obs$auc[1], exp)
  
  # Trapezoidal sum.
  obs <- AURMC(df, int_method = "trapezoid")
  exp <- 0.5 * (5 + 2 * 4 + 2 * 3 + 2 * 2 + 2 * 1 + 0)
  expect_equal(obs$auc[1], exp)
  
})

test_that("The plotting grid excludes outcomes after an off-grid censoring time", {
  data <- data.frame(
    idx = rep(1:3, each = 2), arm = rep(c(0, 0, 1), each = 2),
    time = c(0, 0.75, 0, 2, 0, 2), status = rep(c(1, 0), 3),
    value = rep(c(10, 1, 5), each = 2)
  )
  requested <- c(0, 1, 2)
  with_endpoint <- c(0, 0.75, 1, 2)
  plot <- PlotTwoSample(data, tau = 2, eval_pts = 3, x_breaks = requested, show_nar = FALSE)
  plot_with_endpoint <- PlotTwoSample(
    data, tau = 2, eval_pts = 3, x_breaks = with_endpoint, show_nar = FALSE
  )
  reference <- subset(plot$layers[[1L]]$data, arm == "Ctrl")
  reference_with_endpoint <- subset(plot_with_endpoint$layers[[1L]]$data, arm == "Ctrl")

  expect_equal(reference$time, requested)
  expect_equal(reference$nar, c(2, 1, 1))
  expect_equal(reference$exp, c(5.5, 1, 1))
  expect_equal(reference_with_endpoint$exp, c(5.5, 5.5, 1, 1))
  expect_equal(reference$exp, reference_with_endpoint$exp[reference_with_endpoint$time %in% requested])
})
