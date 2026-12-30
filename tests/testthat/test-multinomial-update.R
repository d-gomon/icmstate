test_that("When an entry equals the cutoff, then the update retains it and the final pass stays raw", {
  # Given
  rows <- cbind(1:3, 0L, 2L, 1L, c(1L, 2L, 2L))
  update <- function(cutoff, final = FALSE){
    multinomial_iteration_cpp(c(0.25, 0.75), rows, 1:3, 1L, 2L, 3L, 2L, 2L, cutoff, final)
  }

  # When
  at <- update(0.4)
  above <- update(0.4 + .Machine$double.eps)
  last <- update(0.9, TRUE)

  # Then
  expect_identical(at$d[2,,1], c(0.4, 0.6))
  expect_identical(above$d[2,,1], c(0, 0.6))
  expect_identical(at$hazard, cumsum(c(0.8 / 3, 1.2 / 2.2)))
  expect_identical(last$d, at$d)
  expect_identical(last$Y, at$Y)
  expect_null(last$hazard)
})

test_that("When multiple bins violate the constraint, then raw sums count the state once", {
  # Given
  rows <- cbind(1:4, c(0L, 0L, 2L, 2L), c(2L, 2L, 4L, 4L), 1L, 2L)
  hazards <- c(rep(c(0.8, 0.85, 1.65, 1.70), 2), 0.2, 0.5, 0.7, 1)
  update <- function(final){
    multinomial_iteration_cpp(hazards, rows, 1:4,
                              c(1L, 1L, 2L), c(2L, 3L, 3L), 4L, 3L, 4L, 1.1, final)
  }

  # When
  raw <- update(TRUE)
  fit <- update(FALSE)

  # Then
  expected <- apply(raw$d[,,1:2], 2, sum) - apply(raw$Y[,,1], 2, sum)
  expect_true(sum(expected > 0) >= 2)
  expect_identical(fit$mu[1,], pmax(expected, 0))
  expect_identical(fit$mu, raw$mu)
  expect_identical(fit$violations, sum(rowSums(raw$mu > 0) > 0))
  expect_true(all(fit$d == 0))
  expect_identical(fit$hazard, numeric(12))
})

test_that("When small outgoing jumps share a row, then the diagonal matches R row sums", {
  # Given
  jumps <- c(0.5, 2^-54, 2^-54)
  rows <- cbind(1:2, 0L, 1L, 1L, 1L)

  # When
  step <- multinomial_iteration_cpp(rep(jumps, each = 2), rows, 1:2, rep(1L, 3),
                                    2:4, 2L, 4L, 2L, 0, FALSE)

  # Then
  expect_identical(step$prob, rep(1 - rowSums(matrix(jumps, nrow = 1)), 2))
  expect_identical(step$hazard, numeric(6))
})

test_that("When transitions are numbered out of row order, then all stopping rules match R", {
  # Given
  tmat <- mstate::trans.illdeath()
  tmat[1, 2] <- 3
  tmat[2, 3] <- 1
  gd <- data.frame(id = rep(1:5, each = 3), time = c(0,1,3, 0,2,4, 0,1,3, 0,1,4, 0,1,3),
                   state = c(1,2,3, 1,1,3, 1,2,2, 1,1,2, 1,2,3))
  fits <- function(mode){
    old <- options(matprod = mode)
    on.exit(options(old))
    lapply(c("haz", "prob", "lik"), function(criterion){
      npmsm(gd, tmat, maxit = 5, conv_crit = criterion, remove_redundant = FALSE)
    })
  }

  # When
  native <- fits("default")
  reference <- fits("blas")

  # Then
  expect_identical(native, reference)
})
