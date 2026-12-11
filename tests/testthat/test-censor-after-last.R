test_that("Test censor after last.", {
  
  # Case 1.
  df <- data.frame(
    idx = c(1, 1),
    status = c(1, 0),
    time = c(0, 1),
    value = c(1, 1)
  )
  
  # Observed.
  obs <- CensorAfterLast(df)
  expect_equal(obs, df)
  
  # Case 2.
  df <- data.frame(
    idx = c(1, 1),
    status = c(1, 2),
    time = c(0, 1),
    value = c(1, 1)
  )
  
  # Observed.
  obs <- CensorAfterLast(df)
  expect_equal(obs, df)
  
  # Case 3.
  df <- data.frame(
    idx = c(1, 1),
    status = c(1, 1),
    time = c(0, 1),
    value = c(1, 1)
  )
  
  # Observed.
  obs <- CensorAfterLast(df)
  exp <- rbind(df, c(1, 0, 1 + 1e-4, 1))
  expect_equal(obs, exp)

})

test_that("Automatic censoring preserves tie order and copies the first latest row.", {
  df <- data.frame(
    idx = factor(c("a", "b", "a", "b", "a"), levels = c("unused", "b", "a")),
    status = c(1, 0, 1, 1, 1),
    time = c(2, 1, 0, 0, 2),
    value = c(4, 2, 1, 2, 7),
    label = c("first", "end", "baseline", "baseline", "second")
  )
  out <- CensorAfterLast(df)
  expect_identical(as.character(out$idx), c("b", "b", rep("a", 4L)))
  expect_identical(out$time, c(0, 1, 0, 2, 2, 2.0001))
  expect_identical(out$status, c(1, 0, 1, 1, 1, 0))
  expect_identical(out$value, c(2, 2, 1, 4, 7, 4))
  expect_identical(out$label, c("baseline", "end", "baseline", "first", "second", "first"))
})
