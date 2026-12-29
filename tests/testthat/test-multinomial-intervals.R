test_that("When visits differ by a small time or a state, then histories stay distinct", {
  # Given
  gd <- data.frame(id = rep(c(8, 2, 4, 1), each = 2),
                   time = c(0, 1, 0, 1 + 1e-14, 0, 1, 0, 1),
                   state = c(1, 2, 1, 2, 1, 3, 1, 2))

  # When
  plan <- multinomial_intervals(gd, unique(gd$id), c(1, 1 + 1e-14), 3)

  # Then
  expect_identical(plan$index, c(1L, 4L, 3L, 2L))
  expect_identical(plan$rows[, "right"], c(1L, 1L, 1L, 2L))
  expect_identical(plan$rows[, "b"], c(2L, 2L, 3L, 2L))
})

test_that("When all histories are unique, then each represents itself", {
  # Given
  gd <- data.frame(id = c(7, 5, 7, 5), time = c(0, 0, 2, 3), state = c(1, 1, 2, 2))

  # When
  plan <- multinomial_intervals(gd, unique(gd$id), 1:3, 2)

  # Then
  expect_identical(plan$rows[, "subject"], 1:2)
  expect_identical(plan$rows[, "right"], 2:3)
})

test_that("When histories repeat under permuted IDs, then one update counts every copy", {
  # Given
  tmat <- mstate::transMat(list(2, c()))
  gd <- data.frame(id = rep(c(9, 4, 7, 3), each = 3), time = rep(0:2, 4),
                   state = c(1, 2, 2, 1, 1, 2, 1, 2, 2, 1, 1, 1))

  # When
  fit <- npmsm(gd, tmat, maxit = 1, checkMLE = TRUE)
  gd$id <- rep(1:4, each = 3)
  relabelled <- npmsm(gd, tmat, maxit = 1, checkMLE = TRUE)

  # Then
  expect_identical(fit$A$Haz$Haz, c(0.5, 1))
  expect_identical(as.numeric(fit$Dmk), c(2, 1))
  expect_identical(as.numeric(fit$Ygk[1, ]), c(4, 2))
  expect_identical(fit$ll_history, relabelled$ll_history)
  expect_identical(fit$A, relabelled$A)
  expect_identical(fit$reduced_gradient, relabelled$reduced_gradient)
})

test_that("When different histories share intervals, then every EM prefix matches the R loop", {
  # Given
  gd <- data.frame(id = rep(c(9, 4, 7, 3, 5), each = 3),
                   time = c(0, 2, 4, 0, 2, 3, 0, 1, 4, 0, 2, 4, 0, 2, 4),
                   state = c(1, 2, 3, 1, 2, 2, 1, 1, 3, 1, 1, 2, 1, 2, 3))
  tmat <- mstate::trans.illdeath()
  fits <- function(matprod){
    old <- options(matprod = matprod)
    on.exit(options(old))
    lapply(1:4, function(i) npmsm(gd, tmat, maxit = i, remove_redundant = FALSE))
  }

  # When
  cached <- fits("default")
  reference <- fits("blas")

  # Then
  expect_identical(cached, reference)
})

test_that("When interval endpoints coincide, then products retain distinct endpoint states", {
  # Given
  rows <- cbind(1:3, 0L, 2L, 1L, c(1L, 2L, 2L))

  # When
  step <- multinomial_iteration_cpp(c(0.25, 0.75), rows, c(2L, 1L, 3L),
                                    1L, 2L, 3L, 2L, 2L, 0, TRUE)

  # Then
  expect_identical(step$prob, c(0.625, 0.375, 0.625))
  expect_identical(step$d[1,,1], c(0, 0))
  expect_identical(step$d[2,,1], c(0.4, 0.6))
  expect_identical(step$Y[2,,1], c(1, 0.6))
  expect_identical(step$Y[2,,], step$Y[3,,])
  expect_identical(step$d[2,,], step$d[3,,])
})

test_that("When an observed jump is impossible, then the R loop handles diagnostics", {
  # Given
  rows <- matrix(c(1L, 0L, 2L, 1L, 2L), nrow = 1)

  # When
  step <- multinomial_iteration_cpp(c(0, 0), rows, 1L, 1L, 2L, 2L, 2L, 2L, 0, TRUE)

  # Then
  expect_null(step)
})

test_that("When visit times are unordered, then interval reuse is disabled", {
  # Given
  gd <- data.frame(id = 1, time = c(0, 2, 1), state = c(1, 1, 2))

  # When
  plan <- multinomial_intervals(gd, 1, 1:2, 2)

  # Then
  expect_null(plan)
})
