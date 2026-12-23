# The symmetric eigen-decomposition behind krls(): threaded reduction to
# tridiagonal form, LAPACK for the tridiagonal problem, threaded
# back-transformation.

eig_check <- function(K, tol = 1e-10) {
  n <- nrow(K)
  e <- roadrunner:::krls_eig_cpp(K)
  vals <- as.numeric(e$values)
  V <- e$vectors
  ref <- eigen(K, symmetric = TRUE, only.values = TRUE)$values
  sc <- max(abs(ref), 1e-300)
  expect_false(is.unsorted(rev(vals)))
  expect_lt(max(abs(vals - ref)) / sc, tol)
  expect_lt(max(abs(K %*% V - V %*% diag(vals, n))) / sc, tol)
  expect_lt(max(abs(crossprod(V) - diag(n))), tol)
  expect_identical(roadrunner:::krls_eig_cpp(K, 1L), e)
  expect_identical(roadrunner:::krls_eig_cpp(K, 3L), e)
}

test_that("krls_eig_cpp gives the eigen-decomposition, for every thread count", {
  set.seed(3)
  for (n in c(1L, 2L, 3L, 5L, 33L, 65L, 257L)) {
    x <- matrix(rnorm(n * 4), n)
    eig_check(exp(-as.matrix(dist(x))^2 / 4))
  }
  x <- matrix(rnorm(300 * 3), 300)
  eig_check(tcrossprod(x))            # rank 3
  eig_check(diag(60))                 # every eigenvalue equal
  eig_check(matrix(0, 40, 40))
  eig_check(diag(c(5, 1, 1, 1, 3)))
  m <- matrix(rnorm(90 * 90), 90)
  eig_check((m + t(m)) / 2)           # indefinite
})

test_that("the large-problem route (1,000 rows and more) gives the same quality", {
  skip_on_cran()
  set.seed(4)
  n <- 1040L
  x <- matrix(rnorm(n * 4), n)
  eig_check(exp(-as.matrix(dist(x))^2 / 4))
  eig_check(matrix(1, n, n) + diag(1e-8, n), tol = 1e-9)  # n - 1 clustered eigenvalues
})

test_that("krls_vdvt_cpp is V diag(w) V', symmetric, for every thread count", {
  set.seed(5)
  V <- matrix(rnorm(70 * 23), 70)
  w <- runif(23)
  C <- roadrunner:::krls_vdvt_cpp(V, w)
  expect_equal(C, V %*% (w * t(V)), tolerance = 1e-12)
  expect_true(isSymmetric(C))
  expect_identical(roadrunner:::krls_vdvt_cpp(V, w, 1L), C)
  expect_identical(roadrunner:::krls_vdvt_cpp(V, w, 3L), C)
  expect_error(roadrunner:::krls_vdvt_cpp(V, w[-1]), "one entry per column")
})

test_that("krls_eigvals_cpp gives the eigenvalues of krls_eig_cpp", {
  set.seed(6)
  for (n in c(1L, 2L, 40L, 130L)) {
    x <- matrix(rnorm(n * 3), n)
    K <- exp(-as.matrix(dist(x))^2 / 3)
    v <- roadrunner:::krls_eigvals_cpp(K)
    expect_equal(v, as.numeric(roadrunner:::krls_eig_cpp(K)$values), tolerance = 1e-10)
    expect_identical(roadrunner:::krls_eigvals_cpp(K, 1L), v)
  }
})

test_that("the logistic solver's hat diagonal agrees with base R", {
  set.seed(7)
  n <- 61L
  # the diagonal of K (K W K + lambda I)^-1 K, by the package's Cholesky kernels
  x <- matrix(rnorm(n * 2), n)
  K <- exp(-as.matrix(dist(x))^2 / 2)
  y <- rbinom(n, 1, 0.5)
  f <- roadrunner:::krls_irls_logistic_cpp(K, y, lambda = 0.5)
  W <- as.numeric(f$W)
  H <- K %*% solve(K %*% (W * K) + 0.5 * diag(n), K)
  expect_equal(as.numeric(f$H_diag), unname(diag(H)), tolerance = 1e-9)
  g <- roadrunner:::krls_logistic_grid_cpp(K, y, 0.5, nthreads = 2L)[[1L]]
  expect_identical(g$coeffs, f$coeffs)
  expect_identical(g$H_diag, f$H_diag)
  # Rows that carry almost no weight have leverages near zero, which are
  # computed by a second formula.
  ysep <- as.numeric(x[, 1] + 0.3 * x[, 2] > 0)
  f2 <- suppressWarnings(roadrunner:::krls_irls_logistic_cpp(K, ysep, lambda = 2e-3))
  W2 <- as.numeric(f2$W)
  H2 <- unname(diag(K %*% solve(K %*% (W2 * K) + 2e-3 * diag(n), K)))
  expect_gt(sum(W2 * H2 < 1e-4), 3L)
  expect_gt(sum(W2 * H2 > 1e-2), 3L)
  expect_equal(as.numeric(f2$H_diag), H2, tolerance = 1e-6)
})

test_that("the dense kernels give the same bits for every instruction set and thread count", {
  on.exit(roadrunner:::krls_simd_level_cpp(-1L))
  best <- roadrunner:::krls_simd_level_cpp(-1L)
  set.seed(8)
  # sizes on both sides of the tile and block sizes of the kernels
  for (n in c(1L, 7L, 25L, 48L, 49L, 50L, 97L, 193L, 260L)) {
    x <- matrix(rnorm(n * 3), n)
    K <- exp(-as.matrix(dist(x))^2 / 3)
    y <- rbinom(n, 1, 0.5)
    w <- runif(n)
    all_of_it <- function(nt) {
      list(roadrunner:::krls_eig_cpp(K, nt),
           roadrunner:::krls_eigvals_cpp(K, nt),
           roadrunner:::krls_vdvt_cpp(K, w, nt),
           # the large penalty takes the second formula for the leverages
           roadrunner:::krls_logistic_grid_cpp(K, y, c(1e-3, 0.5, 1e5), nthreads = nt))
    }
    ref <- all_of_it(1L)
    for (level in 0:best) {
      expect_identical(roadrunner:::krls_simd_level_cpp(level), level)
      expect_identical(all_of_it(1L), ref)
      expect_identical(all_of_it(4L), ref)
    }
    f <- ref[[4L]][[3L]]
    H <- K %*% solve(K %*% (as.numeric(f$W) * K) + 1e5 * diag(n), K)
    expect_equal(as.numeric(f$H_diag), unname(diag(H)), tolerance = 1e-9)
  }
})

test_that("the threaded tridiagonal solver keeps the vectors orthogonal", {
  skip_on_cran()
  set.seed(9)
  n <- 1200L
  gauss <- function(p) exp(-as.matrix(dist(matrix(rnorm(n * p), n)))^2 / p)
  eig_check(gauss(10))                             # a spectrum cut into many ranges
  eig_check(gauss(1))                              # most eigenvalues at rounding level
  eig_check(tcrossprod(matrix(rnorm(n * 5), n)))   # rank 5
  eig_check(diag(rep(1:3, n / 3)))                 # splits, three distinct eigenvalues
  x <- round(matrix(runif(2 * n), n), 1)
  eig_check(exp(-as.matrix(dist(x))^2))            # duplicated rows
})
