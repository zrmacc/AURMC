# Main AURMC() tests (smoke, structure, bootstrap)

test_that("AURMC returns expected structure.", {
  df <- data.frame(
    idx = c(1, 1, 2, 2, 2),
    time = c(0, 1, 0, 1, 2),
    status = c(1, 0, 1, 1, 0),
    value = c(1, 1, 1, 1, 1)
  )
  out <- AURMC(df)
  expect_s3_class(out, "data.frame")
  expect_named(out, c("method", "tau", "auc", "se", "lower", "upper", "p"))
  expect_equal(out$method, "asymptotic")
  expect_equal(nrow(out), 1L)
  expect_true(is.numeric(out$auc) && length(out$auc) == 1L)
  expect_true(out$lower <= out$auc && out$auc <= out$upper)
})

test_that("AURMC with perturbations returns two rows.", {
  df <- data.frame(
    idx = c(1, 1, 2, 2, 2),
    time = c(0, 1, 0, 1, 2),
    status = c(1, 0, 1, 1, 0),
    value = c(1, 1, 1, 1, 1)
  )
  out <- AURMC(df, perturbations = 50L, random_state = 1L)
  expect_equal(nrow(out), 2L)
  expect_equal(out$method, c("asymptotic", "bootstrap"))
  expect_true(all(is.finite(out$auc)))
  expect_true(all(is.finite(out$se)))
})

test_that("AURMC respects tau.", {
  df <- data.frame(
    idx = c(1, 1, 1, 1),
    time = c(0, 1, 2, 3),
    status = c(1, 1, 1, 0),
    value = c(1, 1, 1, 1)
  )
  out_full <- AURMC(df, tau = 3)
  out_trunc <- AURMC(df, tau = 1.5)
  expect_equal(out_full$tau, 3)
  expect_equal(out_trunc$tau, 1.5)
  expect_true(out_trunc$auc < out_full$auc)
})

test_that("AURMC with custom column names.", {
  df <- data.frame(
    id = c(1, 1, 2, 2),
    t = c(0, 1, 0, 2),
    s = c(1, 0, 1, 0),
    v = c(1, 1, 1, 1)
  )
  out <- AURMC(df, idx_name = "id", time_name = "t", status_name = "s", value_name = "v")
  expect_equal(nrow(out), 1L)
  expect_true(is.finite(out$auc))
})

test_that("AURMC supports character identifiers and unordered records.", {
  sorted <- data.frame(
    idx = c(1, 1, 2, 2, 2),
    time = c(0, 1, 0, 1, 2),
    status = c(1, 0, 1, 1, 0),
    value = c(1, 1, 2, 2, 2)
  )
  unordered <- sorted[c(5, 2, 3, 1, 4), ]
  unordered$idx <- c("beta", "alpha", "beta", "alpha", "beta")

  expect_equal(
    AURMC(unordered, tau = 1),
    AURMC(sorted, tau = 1),
    tolerance = 1e-12
  )
})

test_that("AURMC validates the truncation time and degenerate null.", {
  df <- data.frame(
    idx = c(1, 1, 2, 2),
    time = c(0, 1, 0, 1),
    status = c(1, 0, 1, 0),
    value = 0
  )
  expect_error(AURMC(df, tau = 2), "no greater than the maximum follow-up")
  out <- AURMC(df, tau = 1)
  expect_equal(out$auc, 0)
  expect_equal(out$se, 0)
  expect_equal(out$p, 1)
  out_boot <- AURMC(df, tau = 1, perturbations = 20, random_state = 1)
  expect_equal(out_boot$p, c(1, 1))
})

test_that("The interval-based fit agrees with the dense estimators and perturbations.", {
  data <- data.frame(
    idx = c(rep("a", 5), rep("b", 4), rep("c", 3)),
    time = c(0, 1, 1, 2, 2, 0, 2, 2, 2, 0, 1, 1),
    status = c(1, 1, 1, 1, 1, 1, 1, 0, 1, 1, 1, 2),
    value = c(1, 8, NA, 3, 7, -2, 2, 4, 1, NA, 4, -1)
  )
  prepared <- PrepareEstimatorInput(CensorAfterLast(data))
  rows <- with(prepared, list(idx = idx, status = status, time = time, value = value))

  for (rule in c("left", "right", "trapezoid")) {
    for (tau in c(0.1, 1, 1.25, 2, max(prepared$time))) {
      args <- c(rows, list(int_method = rule, trunc_time = tau))
      expect_auc <- do.call(EstimatorR, c(args, list(return_auc = TRUE)))
      expect_psi <- do.call(InfluenceR, args)$psi
      fit <- do.call(AURMCFitR, args)
      expect_equal(fit$auc, expect_auc, tolerance = 1e-12)
      expect_equal(as.numeric(fit$psi), expect_psi, tolerance = 1e-12)

      result <- AURMC(data, int_method = rule, tau = tau, perturbations = 31L, random_state = 44L)
      result_seed <- .Random.seed
      set.seed(44L)
      expect_deltas <- do.call(PerturbationR, c(args, list(perturbations = 31L)))
      expect_identical(.Random.seed, result_seed)
      expect_equal(result$auc, rep(expect_auc, 2), tolerance = 1e-12)
      expect_equal(result$se[2L], stats::sd(expect_deltas), tolerance = 1e-12)
    }
  }
})

test_that("A degenerate multiplier test retains the original tail counts at roundoff scale.", {
  withr::local_seed(1L)
  n <- sample(c(4L, 8L, 12L, 16L), 1L)
  magnitude <- stats::runif(1L, 0.5, 100)
  data <- do.call(rbind, lapply(seq_len(n), function(id) {
    time <- c(0, stats::runif(13L), 0.5, 1)
    data.frame(idx = id, time = time, value = ifelse(time < 0.5, magnitude, -magnitude),
               status = c(rep(1L, 15L), 0L))
  }))
  prepared <- PrepareEstimatorInput(data)
  args <- with(prepared, list(idx = idx, status = status, time = time, value = value,
                             trunc_time = 1, int_method = "left"))
  old_area <- do.call(EstimatorR, c(args, list(return_auc = TRUE)))
  set.seed(0)
  jitter <- old_area + do.call(PerturbationR, c(args, list(perturbations = 99L)))
  old_p <- min(1, 2 * (1 + min(sum(jitter <= 0), sum(jitter >= 0))) / 100)
  fit <- AURMC(data, int_method = "left", perturbations = 99L)
  expect_identical(fit$auc[2L], old_area)
  expect_identical(fit$p[2L], old_p)
})

test_that("The opt-in Kaplan-Meier correction changes inference at tied deaths", {
  data <- data.frame(
    idx = rep(1:4, each = 2L), time = c(0, 1, 0, 1, 0, 2, 0, 2),
    status = c(1, 2, 1, 2, 1, 0, 1, 0), value = 1
  )
  default <- AURMC(data, perturbations = 99L)
  corrected <- AURMC(data, perturbations = 99L, km_correction = TRUE)

  # The trapezoidal area is 2 - (fraction dying at 1) / 2.
  expect_identical(default, AURMC(data, perturbations = 99L, km_correction = FALSE))
  expect_equal(corrected$auc, c(1.75, 1.75))
  expect_identical(corrected$auc, default$auc)
  expect_equal(default$se[1L], 0.0625)
  expect_equal(corrected$se[1L], 0.125)
  expect_equal(corrected$se[2L], 2 * default$se[2L])
  expect_error(AURMC(data, km_correction = NA), "must be TRUE or FALSE")
})
