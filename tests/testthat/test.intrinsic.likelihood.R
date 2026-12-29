# The likelihood, mean correction and predictions of the intrinsic models,
# compared with dense calculations.

intrinsic_test_setup <- function(n.obs = 60) {
  set.seed(1)
  x <- seq(from = 0, to = 10, length.out = 41)
  loc <- runif(n.obs, 0, 10)
  list(x = x, n = length(x), loc = loc, N = n.obs, sigma_e = 0.6,
       Ai = as.matrix(rSPDE.A1d(x, loc)))
}

intrinsic_test_op <- function(s, alpha, beta, tau = 0.5, kappa = 1.5, ...) {
  intrinsic.matern.operators(kappa = kappa, tau = tau, alpha = alpha,
                             beta = beta, loc_mesh = s$x, d = 1, ...)
}

# Covariances of u(s) - u(s0) for each block, where s0 is the node `index`
pinned_covariances <- function(op, index = 1) {
  n <- op$n
  lapply(seq_len(op$m), function(i) {
    ind <- (i - 1) * n + seq_len(n)
    V <- matrix(0, n, n)
    if (op$beta >= 1) {
      V[-index, -index] <- solve(as.matrix(op$Q[ind, ind])[-index, -index])
    } else {
      V <- solve(as.matrix(op$Q[ind, ind]))
      V <- V - outer(V[, index], rep(1, n)) - outer(rep(1, n), V[index, ]) +
        V[index, index]
    }
    unname(V)
  })
}

# Covariance of the sum of the blocks. For all models but the proper one, it is
# the covariance of u(s) - u(s0).
dense_cov <- function(op, proper = FALSE, index = 1) {
  if (!proper) return(Reduce(`+`, pinned_covariances(op, index)))
  n <- op$n
  Reduce(`+`, lapply(seq_len(op$m), function(i) {
    ind <- (i - 1) * n + seq_len(n)
    solve(as.matrix(op$Q[ind, ind]))
  }))
}

# Log-density of the contrasts, see Definition 2.1 in arXiv:2512.23395.
contrast_density <- function(y, S) {
  N <- length(y)
  C <- t(qr.Q(qr(matrix(1, N, 1)), complete = TRUE)[, -1])
  L <- chol(C %*% S %*% t(C))
  z <- backsolve(L, C %*% y, transpose = TRUE)
  -sum(log(diag(L))) - sum(z^2) / 2 - (N - 1) / 2 * log(2 * pi)
}

# Log of the exponent measure density of the Husler-Reiss distribution with the
# variogram of an observation vector with covariance S. This is (22) in the 
# article, where the reference m is one of the observations.
hr_density <- function(y, S, m = 1) {
  G <- diag(S) + S[m, m] - 2 * S[, m]
  -y[m] - 0.5 * log(length(y)) + contrast_density(y + G / 2, S)
}

# Exact log-likelihood of one replicate, given the covariance V at the nodes
dense_loglike_cov <- function(V, y, Ai, sigma_e, mean_correction, proper) {
  S <- Ai %*% V %*% t(Ai) + sigma_e^2 * diag(length(y))
  if (mean_correction) {
    hr_density(y, S)
  } else if (proper) {
    L <- chol(S)
    -sum(log(diag(L))) - sum(backsolve(L, y, transpose = TRUE)^2) / 2 -
      length(y) / 2 * log(2 * pi)
  } else {
    contrast_density(y, S)
  }
}

dense_loglike <- function(op, y, Ai, sigma_e, mean_correction = TRUE) {
  proper <- op$beta == 0 && !mean_correction
  dense_loglike_cov(dense_cov(op, proper), y, Ai, sigma_e, mean_correction, 
                    proper)
}

# integer and non-integer powers, giving m = 1, 3 and 9 blocks
intrinsic_test_pars <- list(
  c(1, 1), c(2, 1), c(1.3, 1), c(1, 1.25), c(1.3, 1.5), c(0, 1), c(0, 1.3),
  c(2, 0), c(1.3, 0), c(1, 0.5), c(1.3, 0.5)
)

test_that("selected_inv_diag gives the diagonal of the inverse", {
  set.seed(1)
  for (n in c(1, 2, 60)) {
    B <- Matrix::rsparsematrix(n, n, density = 0.05)
    Q <- Matrix::crossprod(B) + Matrix::Diagonal(n, runif(n, 0.5, 2))
    expect_equal(rSPDE:::selected_inv_diag(Q), unname(diag(solve(as.matrix(Q)))),
                 tolerance = 1e-10)
  }
  # supernodal factorization
  Q <- Matrix::forceSymmetric(as(Matrix::crossprod(matrix(rnorm(150^2), 150)) + 
                                   diag(150), "CsparseMatrix"))
  expect_equal(rSPDE:::selected_inv_diag(Q), unname(diag(solve(as.matrix(Q)))), 
               tolerance = 1e-8)
  # a given pattern, and the log-determinant
  op <- intrinsic_test_op(intrinsic_test_setup(), 1.3, 0.5)
  Q1 <- op$Q[1:op$n, 1:op$n]
  M <- as(abs(sign(Q1)), "generalMatrix")
  inv <- rSPDE:::selected_inv(Q1, M)
  expect_equal(as.matrix(inv$V), as.matrix(M) * solve(as.matrix(Q1)), 
               tolerance = 1e-8, ignore_attr = TRUE)
  expect_equal(2 * inv$ld, as.numeric(determinant(as.matrix(Q1))$modulus))
  diag(Q)[100] <- -1
  expect_error(suppressWarnings(rSPDE:::selected_inv_diag(Q)))
  # not positive definite: an error and not a silent zero
  Q <- Matrix::Diagonal(5, c(1, 1, -1, 1, 1))
  expect_error(suppressWarnings(rSPDE:::selected_inv_diag(as(Q, "CsparseMatrix"))))
})

test_that("the mean correction agrees with dense calculations", {
  s <- intrinsic_test_setup()
  for (p in intrinsic_test_pars) {
    for (index in c(1, 7)) {
      op <- intrinsic_test_op(s, p[1], p[2])
      vars <- sapply(pinned_covariances(op, index), diag)
      expect_true(max(vars) > 1e-3)
      expect_equal(op$mean_correction(full = TRUE, index = index),
                   -as.vector(vars) / 2, tolerance = 1e-6)
      expect_equal(op$mean_correction(index = index), -rowSums(vars) / 2,
                   tolerance = 1e-6)
    }
  }
  op <- intrinsic_test_op(s, 1.3, 1)
  op.list <- intrinsic_test_op(s, 1.3, 1, return_block_list = TRUE)
  expect_equal(op.list$mean_correction(full = TRUE),
               op$mean_correction(full = TRUE))
})

test_that("the intrinsic likelihood agrees with dense calculations", {
  s <- intrinsic_test_setup()
  nr <- 2
  y <- rnorm(s$N * nr)
  repl <- rep(1:nr, each = s$N)
  for (p in intrinsic_test_pars) {
    op <- intrinsic_test_op(s, p[1], p[2])
    A <- make_A(op, s$loc)
    for (mc in c(TRUE, FALSE)) {
      expect_silent(
        ll <- rSPDE:::aux2_lme_intrinsic.loglike(
          op, y, matrix(0, 0, 0), repl, list("1" = A, "2" = A), s$sigma_e,
          NULL, mc)
      )
      exact <- sum(sapply(1:nr, function(r) {
        dense_loglike(op, y[repl == r], s$Ai, s$sigma_e, mc)
      }))
      expect_equal(ll, exact, tolerance = 1e-6,
                   info = paste("alpha", p[1], "beta", p[2], "mc", mc))
    }
  }
})

test_that("likelihoods are comparable between different alpha and beta", {
  s <- intrinsic_test_setup()
  y <- rnorm(s$N)
  # Covariance on the contrasts for the exact powers, from the eigenvalues of
  # the operator, which does not involve the rational approximation.
  op <- update(intrinsic_test_op(s, 1, 1))
  ci <- sqrt(Matrix::diag(op$Ci))
  e <- eigen(ci * t(ci * as.matrix(op$G)), symmetric = TRUE)
  lambda <- e$values[-s$n]
  E <- ci * e$vectors[, -s$n]
  exact <- function(alpha, beta, mc) {
    V <- E %*% (lambda^-beta * (1.5^2 + lambda)^-alpha / 0.5^2 * t(E))
    dense_loglike_cov(V, y, s$Ai, s$sigma_e, mc, FALSE)
  }
  for (mc in c(TRUE, FALSE)) {
    for (p in list(c(1, 0), c(1, 0.5), c(1, 0.99), c(1, 1), c(1, 1.01), 
                   c(1, 1.5), c(1, 2), c(2, 0.7), c(2, 1), c(1.6, 1))) {
      if (p[2] == 0 && !mc) next
      op <- update(intrinsic_test_op(s, p[1], p[2], m_alpha = 6, m_beta = 6))
      ll <- rSPDE:::aux2_lme_intrinsic.loglike(
        op, y, matrix(0, 0, 0), rep(1, s$N), list("1" = make_A(op, s$loc)),
        s$sigma_e, NULL, mc)
      expect_lt(abs(ll - exact(p[1], p[2], mc)), 0.02)
    }
  }
})

test_that("intrinsic models can be fitted to replicates with missing values", {
  s <- intrinsic_test_setup()
  op <- update(intrinsic_test_op(s, 1, 1))
  y <- as.vector(make_A(op, s$loc) %*% simulate(op, nsim = 2)) + 
    rnorm(2 * s$N, sd = 0.1)
  y[c(3, 80:100)] <- NA
  fit <- suppressWarnings(rspde_lme(
    y ~ -1, data = data.frame(y = y, x = rep(s$loc, 2)), loc = "x", model = op,
    repl = rep(1:2, each = s$N), mean_correction = TRUE, parallel = FALSE,
    model_options = list(fix_alpha = 1, fix_beta = 1, fix_kappa = 1.5)
  ))
  expect_true(is.finite(fit$loglik) && abs(fit$loglik) < 1e10)
})

test_that("replicates observed at different locations are handled", {
  s <- intrinsic_test_setup()
  # the first and third replicates share locations, the second differs
  use <- list(1:60, 1:35, 1:60)
  op <- intrinsic_test_op(s, 1.3, 1)
  A_list <- lapply(use, function(i) make_A(op, s$loc[i]))
  names(A_list) <- 1:3
  repl <- rep(1:3, lengths(use))
  y <- rnorm(length(repl))
  ll <- rSPDE:::aux2_lme_intrinsic.loglike(op, y, matrix(0, 0, 0), repl, A_list,
                                           s$sigma_e, NULL, TRUE)
  exact <- sum(sapply(1:3, function(r) {
    dense_loglike(op, y[repl == r], s$Ai[use[[r]], ], s$sigma_e)
  }))
  expect_equal(ll, exact, tolerance = 1e-6)
})

test_that("replicates without observations do not contribute", {
  s <- intrinsic_test_setup()
  y <- rnorm(s$N)
  for (p in list(c(1.3, 1), c(1.3, 0.5))) {
    op <- intrinsic_test_op(s, p[1], p[2])
    A <- make_A(op, s$loc)
    ll <- function(y, r, L) rSPDE:::aux2_lme_intrinsic.loglike(
      op, y, matrix(0, 0, 0), r, L, s$sigma_e, NULL, TRUE)
    expect_equal(
      ll(c(y, NA, NA), c(rep(1, s$N), 2, 2), 
         list("1" = A, "2" = A[0, , drop = FALSE])),
      ll(y, rep(1, s$N), list("1" = A)))
  }
})

test_that("predictions use the same mean as the likelihood", {
  s <- intrinsic_test_setup()
  loc.pred <- c(0.5, 3.3, 8.1)
  Ap <- as.matrix(rSPDE.A1d(s$x, loc.pred))
  y <- rnorm(s$N)
  # Proposition 5.4 in arXiv:2512.23395, for new observations with noise
  krig <- function(op) {
    B <- rbind(s$Ai, Ap)
    d <- nrow(B)
    H <- diag(d) - 1 / d
    Sc <- H %*% (B %*% dense_cov(op) %*% t(B) + s$sigma_e^2 * diag(d)) %*% H
    Theta <- solve(Sc + 1 / d) - 1 / d # Moore-Penrose inverse
    v <- Theta %*% diag(Sc) / 2 + 1 / d
    O <- seq_len(s$N)
    list(mean = as.vector(-solve(Theta[-O, -O], Theta[-O, O] %*% y + v[-O])),
         variance = diag(solve(Theta[-O, -O])) - s$sigma_e^2)
  }
  for (p in list(c(1.3, 0), c(1.3, 0.5), c(2, 0), c(1.3, 1))) {
    op <- intrinsic_test_op(s, p[1], p[2])
    pred <- predict(op, A = make_A(op, s$loc), Aprd = make_A(op, loc.pred),
                    Y = y, sigma.e = s$sigma_e, mean_correction = TRUE,
                    compute.variances = TRUE)
    expect_equal(pred$mean, krig(op)$mean, tolerance = 1e-6)
    expect_equal(as.numeric(pred$variance), krig(op)$variance, tolerance = 1e-6)
  }

  for (p in list(c(1.3, 0.5), c(1.3, 1), c(1, 1))) {
    # update() gives the operator that is used in rspde_lme
    op <- update(intrinsic_test_op(s, p[1], p[2]))
    fit <- rspde_lme(
      y ~ -1, data = data.frame(y = y, x = s$loc), loc = "x", model = op,
      mean_correction = TRUE, parallel = FALSE,
      model_options = list(fix_alpha = p[1], fix_beta = p[2], fix_kappa = 1.5,
                           fix_tau = 0.5, fix_sigma_e = s$sigma_e)
    )
    expect_equal(as.numeric(logLik(fit)),
                 dense_loglike(op, y, s$Ai, s$sigma_e), tolerance = 1e-6)
    pred <- predict(fit, newdata = data.frame(x = loc.pred), loc = "x",
                    compute_variances = TRUE)
    expect_equal(pred$mean, krig(op)$mean, tolerance = 1e-6)
    expect_equal(pred$variance, krig(op)$variance, tolerance = 1e-6)
  }

  # the reference node and precomputed quantities do not matter
  op <- intrinsic_test_op(s, 1.3, 0.5)
  pred <- lapply(c(1, 20), function(i) {
    predict(op, A = make_A(op, s$loc), Aprd = make_A(op, loc.pred), Y = y, 
            sigma.e = s$sigma_e, mean_correction = TRUE, ind_mean = i)$mean
  })
  expect_equal(pred[[1]], pred[[2]], tolerance = 1e-6)
  pre <- predict(fit, newdata = data.frame(x = s$loc[1]), loc = "x",
                 advanced_options = list(precompute_data = TRUE))
  for (x.new in list(s$loc[1], loc.pred)) {
    nd <- data.frame(x = x.new)
    expect_equal(
      predict(fit, newdata = nd, loc = "x", advanced_options = list(
        precompute_data = pre$precomputed_data))$mean,
      predict(fit, newdata = nd, loc = "x")$mean, tolerance = 1e-8)
  }
  # posterior samples have the same mean
  X <- predict(op, A = make_A(op, s$loc), Aprd = make_A(op, loc.pred), Y = y, 
               sigma.e = s$sigma_e, mean_correction = TRUE, only_latent = TRUE,
               posterior_samples = TRUE, n_samples = 20000)
  expect_lt(max(abs(rowMeans(as.matrix(X)) - krig(op)$mean)), 0.03)

  expect_error(
    predict(op, A = make_A(op, s$loc), Aprd = make_A(op, loc.pred), Y = y,
            sigma.e = rep(s$sigma_e, s$N), mean_correction = TRUE),
    "single value"
  )
})

test_that("predictions agree with dense formulas for all models", {
  s <- intrinsic_test_setup()
  loc.pred <- c(0.5, 3.3, 3.4, 8.1)
  Ap <- as.matrix(rSPDE.A1d(s$x, loc.pred))
  y <- rnorm(s$N)
  # kriging with a flat prior for the constant, unless the model is proper
  krig <- function(op, noise, Ai = s$Ai, y. = y) {
    proper <- op$beta == 0
    V <- dense_cov(op, proper) + if (proper) 0 else 1e4
    S <- solve(Ai %*% V %*% t(Ai) + diag(noise, length(y.)))
    K <- Ap %*% V %*% t(Ai) %*% S
    list(mean = as.vector(K %*% y.), 
         cov = Ap %*% V %*% t(Ap) - K %*% Ai %*% V %*% t(Ap))
  }
  noise <- runif(s$N, 0.2, 0.6)
  for (p in intrinsic_test_pars) {
    op <- intrinsic_test_op(s, p[1], p[2], kappa = if (p[1] == 0) 0 else 1.5)
    A <- make_A(op, s$loc)
    Aprd <- make_A(op, loc.pred)
    for (sd in list(s$sigma_e, noise)) {
      k <- krig(op, sd^2)
      pred <- predict(op, A = A, Aprd = Aprd, Y = y, sigma.e = sd, 
                      compute.variances = TRUE)
      expect_equal(pred$mean, k$mean, tolerance = 1e-3)
      expect_equal(pred$variance, diag(k$cov), tolerance = 1e-3)
    }
  }
  # joint distribution of the samples, for a model with singular blocks
  op <- intrinsic_test_op(s, 1.3, 1.25)
  X <- predict(op, A = make_A(op, s$loc), Aprd = make_A(op, loc.pred), Y = y, 
               sigma.e = s$sigma_e, posterior_samples = TRUE, only_latent = TRUE,
               n_samples = 50000)
  k <- krig(op, s$sigma_e^2)
  expect_lt(max(abs(rowMeans(X) - k$mean)), 0.02)
  expect_lt(max(abs(cov(t(X)) - k$cov)), 0.02 * max(diag(k$cov)) + 0.005)

  # replicates with the same and different locations
  ind <- list(1:60, 1:60, 1:40, 1:60)
  df <- do.call(rbind, lapply(1:4, function(r) data.frame(
    x = s$loc[ind[[r]]], rep = r, y = rnorm(length(ind[[r]])))))
  op <- update(op)
  fit <- rspde_lme(
    y ~ -1, data = df, loc = "x", repl = "rep", model = op, parallel = FALSE,
    model_options = list(fix_alpha = 1.3, fix_beta = 1.25, fix_kappa = 1.5,
                         fix_tau = 0.5, fix_sigma_e = s$sigma_e))
  pred <- predict(fit, newdata = data.frame(x = loc.pred), loc = "x",
                  compute_variances = TRUE, posterior_samples = TRUE, 
                  n_samples = 20, return_as_list = TRUE)
  for (r in 1:4) {
    k <- krig(op, s$sigma_e^2, s$Ai[ind[[r]], ], df$y[df$rep == r])
    expect_equal(pred$mean[[r]], k$mean, tolerance = 1e-3)
    expect_equal(pred$variance[[r]], diag(k$cov), tolerance = 1e-3)
    expect_equal(dim(pred$samples[[r]]), c(4, 20))
  }
})

# Covariance of contrasts for the exact powers of the discretized operator
spectral_cov <- function(op, f) {
  ci <- 1 / sqrt(Matrix::diag(op$C))
  e <- eigen(as.matrix(ci * Matrix::t(ci * op$G)), symmetric = TRUE)
  ind <- seq_len(op$n - 1)
  V <- ci * e$vectors[, ind]
  D <- diag(op$n) - 1 / op$n
  D %*% (V %*% (f(e$values[ind]) * t(V))) %*% D
}
irregular_mesh <- function() c(seq(0, 2, by = 0.05), seq(2.3, 10, by = 0.35))

test_that("the blocks agree with the rational approximation on irregular meshes", {
  x <- irregular_mesh()
  D <- diag(length(x)) - 1 / length(x)
  for (type in c("mesh", "brasil")) {
    for (p in list(c(1.3, 1), c(1, 0.5), c(1.3, 0.5), c(0.4, 0.5), c(0.6, 1.4), 
                   c(1.6, 1.7), c(0.7, 0))) {
      op <- intrinsic.matern.operators(
        kappa = 1.5, tau = 0.5, alpha = p[1], beta = p[2], loc_mesh = x, d = 1,
        m_alpha = 2, m_beta = 3, type_rational_approximation = type)
      l_max <- intrinsic_lambda_max(op$C, op$G)
      g <- function(l, a, m, l_min, X, negative) {
        if (a %% 1 == 0) return(l^-a)
        cf <- intrinsic_rational_coefficients(a %% 1, m, type, X, negative)
        y <- l / l_min
        l_min^-a * y^-floor(a) * 
          (cf$k + colSums(cf$r / outer(-cf$p, y, "+")))
      }
      f <- function(l) {
        out <- g(l + 1.5^2, p[1], 2, 1.5^2, 1 + l_max / 1.5^2, FALSE) / 0.5^2
        if (p[2] > 0) {
          out <- out * g(l, p[2], 3, op$scaling, l_max / op$scaling, TRUE)
        }
        out
      }
      S <- D %*% dense_cov(op, p[2] < 1) %*% D
      expect_equal(S, spectral_cov(op, f), tolerance = 1e-4, 
                   ignore_attr = TRUE)
    }
  }
})

test_that("the default coefficients are accurate for all powers", {
  l <- exp(seq(0, log(1e4), length.out = 1000))
  for (negative in c(TRUE, FALSE)) {
    for (s in c(1e-5, 0.1, 0.5, 0.9, 0.99999)) {
      err <- sapply(1:4, function(m) {
        cf <- intrinsic_rational_coefficients(s, m, "mesh", 1e4, negative)
        expect_true(all(cf$r > 0) && cf$k > 0)
        expect_true(all(cf$p < if (negative) 0 else 1))
        max(abs(l^s * (cf$k + colSums(cf$r / outer(-cf$p, l, "+"))) - 1))
      })
      expect_true(all(diff(err) < 1e-6))
      expect_lt(err[4], 0.01)
    }
  }
  # the compiled and R versions of the solver give the same result
  cf <- intrinsic_rational_coefficients(0.4, 3, "mesh", 1e4, TRUE)
  rm(list = ls(intrinsic_cache), envir = intrinsic_cache)
  op <- options(rSPDE.wl2.use.cpp = FALSE)
  on.exit(options(op))
  expect_equal(intrinsic_rational_coefficients(0.4, 3, "mesh", 1e4, TRUE), cf, 
               tolerance = 1e-5)
})

test_that("the likelihood is close to that of the exact powers", {
  x <- irregular_mesh()
  set.seed(1)
  loc <- runif(50, 0, 10)
  y <- rnorm(50)
  Ai <- as.matrix(rSPDE.A1d(x, loc))
  D <- qr.Q(qr(cbind(1, diag(50))))[, 2:50] # contrasts
  lik <- function(alpha, beta, exact) {
    op <- intrinsic.matern.operators(
      kappa = 1.5, tau = 0.5, alpha = alpha, beta = beta, loc_mesh = x, d = 1,
      m_alpha = 3, m_beta = 4)
    if (!exact) {
      return(aux2_lme_intrinsic.loglike(
        op, y, matrix(0, 0, 0), rep(1, 50), list("1" = make_A(op, loc)), 0.3, 
        NULL, FALSE))
    }
    S <- spectral_cov(op, function(l) l^-beta * (1.5^2 + l)^-alpha / 0.5^2)
    R <- chol(t(D) %*% (Ai %*% S %*% t(Ai) + 0.3^2 * diag(50)) %*% D)
    -sum(log(diag(R))) - 49 / 2 * log(2 * pi) -
      sum(backsolve(R, t(D) %*% y, transpose = TRUE)^2) / 2
  }
  for (alpha in c(0.4, 1, 1.3)) {
    # including both sides of one, where the form of the model changes
    for (beta in c(0.3, 0.8, 0.999, 1 - 1e-6, 1, 1 + 1e-6, 1.001, 1.4)) {
      expect_equal(lik(alpha, beta, FALSE), lik(alpha, beta, TRUE), 
                   tolerance = 0.02 / 50)
    }
  }
})

test_that("the exact likelihood does not depend on the reference", {
  s <- intrinsic_test_setup()
  y <- rnorm(s$N)
  for (p in list(c(1, 1), c(1.3, 0.5))) {
    op <- intrinsic_test_op(s, p[1], p[2])
    S <- s$Ai %*% dense_cov(op) %*% t(s$Ai) + s$sigma_e^2 * diag(s$N)
    expect_equal(hr_density(y, S, 1), hr_density(y, S, 17))
  }
})

test_that("covariates constant within replicates are not allowed", {
  s <- intrinsic_test_setup()
  op <- intrinsic_test_op(s, 1, 1)
  r <- rep(1:2, each = s$N)
  d <- data.frame(y = rnorm(2 * s$N), x = rep(s$loc, 2), z = rnorm(2 * s$N),
                  w = 2 + (r == 2), y0 = 0)
  fit <- function(f, mc = TRUE) {
    suppressWarnings(rspde_lme(
      f, data = d, loc = "x", model = op, repl = r, mean_correction = mc,
      parallel = FALSE, optim_controls = list(maxit = 2),
      model_options = list(fix_alpha = 1, fix_beta = 1, fix_kappa = 1.5, 
                           fix_tau = 0.5)))
  }
  expect_error(fit(y ~ 1), "intercept")
  expect_error(fit(y ~ z), "intercept")
  expect_error(fit(y ~ w - 1), "intercept")
  expect_error(fit(y ~ factor(w) - 1), "intercept")
  expect_error(fit(y ~ z - 1), NA)
  expect_error(fit(y ~ 1, mc = FALSE), NA)
})

test_that("the optimizer never sees non-finite values or an unsupported alpha", {
  s <- intrinsic_test_setup()
  op <- intrinsic_test_op(s, 1, 1)
  A_list <- list("1" = make_A(op, s$loc))
  # sigma_e = 0 gives a non-finite likelihood
  ll <- suppressWarnings(rSPDE:::aux_lme_intrinsic.loglike(
    op, rnorm(s$N), matrix(0, 0, 0), rep(1, s$N), A_list, 0, NULL, FALSE))
  expect_equal(ll, -10^100)

  expect_warning(op10 <- intrinsic_test_op(s, 10.4, 1), "largest supported")
  expect_equal(op10$alpha, 10)

  start <- c(alpha = 1)
  args <- function(alpha) {
    rSPDE:::extract_model_update_args(
      model = op, theta = log(alpha), estimate_params = c(alpha = TRUE),
      model_options = list(), start_values = start, n_coeff_nonfixed = 1,
      smoothness_upper_bound = 10)
  }
  expect_null(args(10.4)$early_return) # handled by the likelihood
  expect_null(args(9.9)$early_return)
})

test_that("alpha is limited to values where the likelihood is accurate", {
  s <- intrinsic_test_setup()
  op <- intrinsic_test_op(s, 1.3, 1)
  # the eigenvalues of the discretized Laplacian
  r <- rSPDE:::intrinsic_eigen_range(op$C, op$G, op$d)
  ci <- 1/sqrt(Matrix::rowSums(op$C))
  l <- eigen(as.matrix(ci * Matrix::t(ci * op$G)), symmetric = TRUE)$values
  expect_equal(r[2], l[1], tolerance = 0.1)
  expect_lt(abs(log(r[1] / l[length(l) - 1])), log(2))

  # smaller limit for finer meshes, smaller kappa and larger beta
  lim <- rSPDE:::intrinsic_alpha_limit
  expect_equal(lim(c(0.00285, 31), 7, 1), 10)
  expect_equal(lim(c(0.048, 435), 1, 1), 4)
  expect_lt(lim(c(0.048, 435), 1, 1), lim(c(0.048, 435), 5, 1))
  expect_lt(lim(c(0.048, 435), 5, 2), lim(c(0.048, 435), 5, 1))
  expect_gte(lim(c(0.048, 1e8), 0, 3), 0)

  # a fixed alpha above the limit gives a warning
  set.seed(1)
  df <- data.frame(x = s$loc, z = rnorm(s$N))
  op <- intrinsic.matern.operators(kappa = 0.02, tau = 1, alpha = 9, beta = 2,
                                   loc_mesh = s$x, d = 1)
  expect_warning(
    rspde_lme(z ~ -1, loc = "x", data = df, model = op, model_options = list(
      fix_alpha = 9, fix_beta = 2, fix_kappa = 0.02, fix_tau = 1)), 
    "numerically inaccurate")

  # an estimated alpha is limited, also for optimizers that use gradients
  op <- intrinsic_test_op(s, 1.3, 1)
  local_mocked_bindings(intrinsic_alpha_limit = function(...) 2, 
                        .package = "rSPDE")
  df$z <- sin(s$loc) + 0.01 * rnorm(s$N)
  l <- lapply(c("L-BFGS-B", "Nelder-Mead"), function(method) {
    warn <- character(0)
    fit <- withCallingHandlers(
      rspde_lme(z ~ -1, loc = "x", data = df, model = op, optim_method = method,
                model_options = list(fix_beta = 1, fix_kappa = 1.5)),
      warning = function(w) {
        warn <<- c(warn, conditionMessage(w))
        invokeRestart("muffleWarning")
      })
    expect_true(any(grepl("at the limit", warn)))
    fit
  })
  expect_equal(l[[1]]$loglik, l[[2]]$loglik, tolerance = 1e-3)
  for (fit in l) {
    expect_equal(fit$coeff$random_effects[["alpha"]], 2, tolerance = 0.01)
  }
})
