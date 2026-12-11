test_that("Calculation of mu.", {
  
  withr::local_seed(101)
  data <- AURMC::GenData(
    censoring_rate = 0.50,
    death_rate = 0.25,
    n = 10, 
    tau = 5
  )
  
  est <- EstimatorR(
    idx = data$idx,
    status = data$status,
    time = data$time,
    trunc_time = 1.0,
    value = data$value
  )
  
  for (int_method in c("left", "right", "trapezoid")) {
    obs <- CalcMuR(
      d = est$d,
      surv = est$surv,
      unique_times = est$time,
      y = est$y,
      int_method = int_method
    )
    exp <- CalcMu(
      d = est$d,
      surv = est$surv,
      unique_times = est$time,
      y = est$y,
      int_method = int_method
    )
    expect_equal(c(obs), exp)
  }
  
})

test_that("Influence tail excludes the contemporaneous hazard jump.", {
  unique_times <- c(0, 1, 2)
  d <- surv <- y <- rep(1, 3)

  expected <- list(
    left = c(1, 0, 0),
    right = c(2, 1, 0),
    trapezoid = c(1.5, 0.5, 0)
  )

  for (int_method in names(expected)) {
    expect_equal(
      as.numeric(CalcMuR(d, surv, unique_times, y, int_method)),
      expected[[int_method]]
    )
    expect_equal(
      CalcMu(d, surv, unique_times, y, int_method),
      expected[[int_method]]
    )
  }
})


# -----------------------------------------------------------------------------


test_that("Calculation of martingales.", {
  
  # Function to calculate Kaplan-Meier curve.
  GetKM <- function(data) {
    KaplanMeierR(
      eval_times = sort(unique(data$time)),
      idx = data$idx,
      status = data$status,
      time = data$time
    )
  }
  
  # Case 1: no deaths.
  data <- data.frame(
    idx = c(1, 1, 2, 2),
    time = c(0, 1, 0, 2),
    status = c(1, 0, 1, 0)
  )
  km <- GetKM(data)
  
  # Observed.
  obs <- CalcMartingaleR(
    haz = km$haz,
    idx = data$idx,
    time = data$time,
    status = data$status,
    unique_times = c(0, 1, 2)
  )
  
  # Expected.
  exp <- array(0, dim = c(2, 3))
  expect_equal(obs, exp)
  
  # Case 2.
  data <- data.frame(
    idx = c(1, 1, 2, 2),
    time = c(0, 1, 0, 2),
    status = c(1, 2, 1, 0)
  )
  km <- GetKM(data)
  
  # Observed.
  obs <- CalcMartingaleR(
    haz = km$haz,
    idx = data$idx,
    time = data$time,
    status = data$status,
    unique_times = c(0, 1, 2)
  )
  
  # Expected.
  exp <- array(0, dim = c(2, 3))
  exp[1, 2] <- 1.0 - 0.5
  exp[2, 2] <- 0.0 - 0.5
  expect_equal(obs, exp)
  
  # Case 3.
  data <- data.frame(
    idx = c(1, 1, 2, 2, 3, 3),
    time = c(0, 1, 0, 2, 0, 3),
    status = c(1, 0, 1, 2, 1, 0)
  )
  km <- GetKM(data)
  
  # Observed.
  obs <- CalcMartingaleR(
    haz = km$haz,
    idx = data$idx,
    time = data$time,
    status = data$status,
    unique_times = c(0, 1, 2, 3)
  )
  
  # Expected.
  exp <- array(0, dim = c(3, 4))
  exp[1, 3] <- 0.0 - 0.0
  exp[2, 3] <- 1.0 - 0.5
  exp[3, 3] <- 0.0 - 0.5
  expect_equal(obs, exp)  
  
})

test_that("A censoring record tied with a measurement is not treated as death.", {
  data <- data.frame(
    idx = c(1, 1, 1, 2, 2),
    time = c(0, 1, 1, 0, 2),
    status = c(1, 0, 1, 1, 0)
  )
  km <- KaplanMeierR(
    eval_times = c(0, 1, 2),
    idx = data$idx,
    status = data$status,
    time = data$time
  )
  observed <- CalcMartingaleR(
    haz = km$haz,
    idx = data$idx,
    status = data$status,
    time = data$time,
    unique_times = c(0, 1, 2)
  )
  expect_equal(observed, matrix(0, nrow = 2, ncol = 3))
})


# -----------------------------------------------------------------------------


test_that("Calculation of influence function respects integration method.", {
  
  data <- data.frame(
    idx = c(1, 1, 2, 2, 3, 3, 4, 4),
    time = c(0, 1, 0, 2, 0, 3, 0, 4),
    status = c(1, 2, 1, 2, 1, 2, 1, 2),
    value = c(1, 1, 1, 1, 1, 1, 1, 1)
  )
  
  # Expected for I1.
  est <- EstimatorR(
    idx = data$idx,
    status = data$status,
    time = data$time, 
    value = data$value,
    trunc_time = 3
  )
  
  # Calculate Kaplan-Meier.
  km <- KaplanMeierR(
    eval_times = est$time,
    idx = data$idx,
    status = data$status,
    time = data$time
  )
  
  # Calculate martingales.
  dm <- CalcMartingaleR(
    haz = km$haz,
    idx = data$idx,
    status = data$status,
    time = data$time,
    unique_times = est$time
  )
  
  value_mat <- ValueMatrixR(
    eval_times = est$time,
    idx = data$idx,
    time = data$time,
    value = data$value
  )
  risk_mat <- AtRiskMatrixR(
    eval_times = est$time,
    idx = data$idx,
    time = data$time
  )
  for (int_method in c("left", "right", "trapezoid")) {
    influence <- InfluenceR(
      idx = data$idx,
      status = data$status,
      time = data$time,
      trunc_time = 3,
      value = data$value,
      int_method = int_method
    )

    mu <- CalcMuR(
      d = est$d,
      surv = est$surv,
      unique_times = est$time,
      y = est$y,
      int_method = int_method
    )
    expect_equal(influence$i1, CalcI1(dm, as.numeric(mu), est$y))
    expect_equal(
      influence$i2,
      CalcI2(est$d, est$surv, est$time, value_mat, est$y, int_method)
    )
    expect_equal(
      influence$i3,
      CalcI3(est$d, risk_mat, est$surv, est$time, est$y, int_method)
    )
  }
  
})

test_that("Corrected influence agrees with finite differences of the weighted estimator", {
  # At time 1 there are two deaths and one censoring. Later follow-up gives
  # both hazard jumps a nonzero tail for the longer truncation times.
  data <- data.frame(
    idx = rep(1:6, c(2, 3, 2, 3, 3, 3)),
    time = c(0, 1, 0, 0.4, 1, 0, 1, 0, 0.7, 2.15, 0, 1.5, 3, 0, 1, 2.5),
    status = c(1, 2, 1, 1, 2, 1, 0, 1, 1, 2, 1, 1, 0, 1, 1, 0),
    value = c(3, 4, 2, 3, 5, 4, NA, 1, 4, 6, 2, 2.5, NA, 5, 4, 3)
  )
  end <- data[data$status != 1, ]
  n <- nrow(end)
  uniform <- rep(1 / n, n)
  epsilon <- 1e-5

  for (tau in c(1, 1.2, 2.4, 3)) {
    grid <- sort(unique(c(data$time[data$time <= tau], tau)))
    at_risk <- outer(end$time, grid, ">=")
    deaths <- outer(end$time, grid, "==") & end$status == 2
    carried <- matrix(0, n, length(grid))
    for (i in seq_len(n)) {
      observed <- data[data$idx == i & !is.na(data$value), ]
      for (j in which(at_risk[i, ])) {
        carried[i, j] <- tail(observed$value[observed$time <= grid[j]], 1L)
      }
    }

    for (method in c("left", "right", "trapezoid")) {
      # Evaluate the weighted estimator directly on a fixed grid.
      weighted_area <- function(weight) {
        risk <- drop(weight %*% at_risk)
        hazard <- drop(weight %*% deaths) / risk
        surv <- c(1, cumprod(1 - hazard)[-length(grid)])
        curve <- surv * drop(weight %*% carried) / risk
        left <- head(curve, -1L)
        right <- tail(curve, -1L)
        heights <- switch(method, left = left, right = right, trapezoid = (left + right) / 2)
        return(sum(diff(grid) * heights))
      }
      derivative <- vapply(seq_len(n), function(i) {
        direction <- -uniform
        direction[i] <- direction[i] + 1
        upper <- weighted_area(uniform + epsilon * direction)
        lower <- weighted_area(uniform - epsilon * direction)
        return((upper - lower) / (2 * epsilon))
      }, numeric(1))

      args <- c(as.list(data), list(trunc_time = tau, int_method = method, km_correction = TRUE))
      fit <- do.call(AURMCFitR, args)
      dense <- do.call(InfluenceR, args)
      expect_equal(fit$auc, weighted_area(uniform), tolerance = 1e-12)
      expect_equal(as.numeric(fit$psi), derivative, tolerance = 1e-7)
      expect_equal(dense$psi, derivative, tolerance = 1e-7)
      expect_equal(as.numeric(fit$psi), dense$psi, tolerance = 1e-12)
    }
  }
})

test_that("An absorbing jump at the final grid point has no later survival contribution", {
  data <- data.frame(
    idx = rep(1:3, each = 2), time = rep(0:1, 3),
    status = rep(c(1, 2), 3), value = 1:6
  )
  default <- AURMC(data, perturbations = 31L)
  corrected <- AURMC(data, perturbations = 31L, km_correction = TRUE)
  dense <- with(data, InfluenceR(idx, status, time, 1, value, km_correction = TRUE))

  expect_identical(corrected, default)
  expect_equal(dense$i1, rep(0, 3L))
  expect_true(all(is.finite(dense$psi)))
})
