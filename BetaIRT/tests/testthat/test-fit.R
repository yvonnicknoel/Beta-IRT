set.seed(1)
p <- 5; N <- 150
M0 <- BAUM$new(N = N, p = p, delta = seq(-2, 2, length = p), eta = runif(p, .5, 2),
               tau = runif(p, -3, -.5), gamma = runif(p, 1.5, 5), v = runif(p, .5, 1.5),
               omega = runif(p, .3, 1.5), phi = runif(p, 3, 8))
X <- M0$x

test_that("boundary probabilities sum to one", {
  B <- BetaIRT:::.bndProbs("twosided", seq(-6, 6, by = .5), 0.8, 5, 2)
  expect_equal(B$P0 + B$P1 + B$Pmid, rep(1, 25), tolerance = 1e-10)
})

test_that("brm() fits and returns a coherent object", {
  f <- brm(X, em.tmax = 8, verbose = FALSE)
  expect_s3_class(f, "betairt")
  expect_equal(f$model, "BRM")
  expect_true(is.finite(as.numeric(logLik(f))))
  expect_equal(dim(coef(f)), c(p, 14))
  expect_true(all(coef(f)[, "gamma"] == 0))
  expect_equal(nobs(f), N)
  expect_equal(nrow(scores(f)), N)
  expect_equal(nrow(item_fit(f)), p)
  P <- predict(f, theta = c(-1, 0, 1))
  expect_equal(dim(P$mu), c(3, p))
  expect_true(all(P$mu >= 0 & P$mu <= 1))
})

test_that("bum() and baum() honour their constraints", {
  fb <- bum(X, em.tmax = 5, verbose = FALSE)
  expect_true(all(coef(fb)[, "gamma"] == 2)); expect_true(all(coef(fb)[, "v"] == 1))
  fa <- baum(X, em.tmax = 5, verbose = FALSE)
  expect_true(any(coef(fa)[, "gamma"] != 2))
  expect_equal(fa$k, 7)
})

test_that("AIC/BIC from logLik agree with the engine", {
  f <- brm(X, em.tmax = 5, verbose = FALSE)
  expect_equal(AIC(f), f$fit$Aic(), tolerance = 1e-8)
  expect_equal(BIC(f), f$fit$Bic(), tolerance = 1e-8)
})

test_that("missing responses are tolerated", {
  Xna <- X; Xna[sample(length(X), 30)] <- NA
  f <- brm(Xna, em.tmax = 5, verbose = FALSE)
  expect_false(any(is.na(item_fit(f)$OUTFIT)))
})

# --- GBRM (asymmetric scale ratio; BetaIRT >= 0.3.0) -------------------------

test_that("rho is pinned at 0 for every non-GBRM model", {
  for (mod in c("BRM", "BUM", "BAUM")) {
    f <- betairt(X, model = mod, em.tmax = 5, verbose = FALSE)
    expect_true(all(coef(f)[, "rho"] == 0), info = mod)
    expect_true(all(coef(f)[, "scale.ratio"] == 1), info = mod)
  }
})

test_that("the GBRM interior density reduces to the Beta at rho = 0", {
  x <- seq(0.01, 0.99, by = 0.01)
  expect_equal(BetaIRT:::.gbetaLogDens(x, 2.3, 1.7, 0),
               dbeta(x, 2.3, 1.7, log = TRUE), tolerance = 1e-12)
})

test_that("the GBRM density integrates to one", {
  for (pp in list(c(2, 3, 0.7), c(0.8, 1.4, -1.1), c(5, 2, 1.3))) {
    I <- stats::integrate(function(z)
           exp(BetaIRT:::.gbetaLogDens(z, pp[1], pp[2], pp[3])), 0, 1,
           rel.tol = 1e-10)$value
    expect_equal(I, 1, tolerance = 1e-6)
  }
})

test_that("brm(scale.ratio = TRUE) recovers a non-zero rho and beats the BRM", {
  set.seed(42)
  N2 <- 800; p2 <- 4
  d2 <- seq(-1, 1, length.out = p2); t2 <- rep(0.5, p2); r2 <- c(-1, 1, -1, 1)
  th <- rnorm(N2); X2 <- matrix(NA_real_, N2, p2)
  for (j in 1:p2) {
    m <- exp((th - d2[j])/2 + t2[j]); n <- exp(-(th - d2[j])/2 + t2[j])
    tt <- rbeta(N2, m, n); X2[, j] <- tt / (tt + exp(r2[j]) * (1 - tt))
  }
  colnames(X2) <- paste0("I", 1:p2)
  g <- brm(X2, scale.ratio = TRUE, priors = "none", K = 41, em.tmax = 60, verbose = FALSE)
  b <- brm(X2,                   priors = "none", K = 41, em.tmax = 60, verbose = FALSE)
  expect_gt(stats::cor(coef(g)[, "rho"], r2), 0.9)
  expect_gt(as.numeric(logLik(g)), as.numeric(logLik(b)))
  expect_equal(g$k, 5); expect_equal(b$k, 4)
})

test_that("use.priors = FALSE drops the prior from objective and gradient", {
  M <- BAUM$new(data = X)
  M$use.priors <- TRUE;  M$K <- 21
  pr <- M$.__enclos_env__$private
  M$delta <- rep(0, p); M$eta <- rep(1, p); M$tau <- rep(-1, p)
  M$alpha <- rep(1, p); M$beta <- rep(1, p); M$gamma <- rep(2, p); M$v <- rep(1, p)
  M$omega <- rep(1, p); M$phi <- rep(2, p); M$rho <- rep(0, p); M$theta <- rnorm(nrow(X))
  pr$setPrior("gaussian", K = 21)
  pv <- pr$parVec(1)
  with_prior <- pr$itemNLL(pv, 1, use.posterior = FALSE)
  M$use.priors <- FALSE
  without    <- pr$itemNLL(pv, 1, use.posterior = FALSE)
  expect_false(isTRUE(all.equal(with_prior, without)))
})

# --- constant (theta-independent) boundary inflation ------------------------

test_that("constant inflation gives well-formed, theta-free masses", {
  B <- BetaIRT:::.bndProbs("constant", seq(-6, 6, by = 0.5), NA, NA, NA, -2, -1)
  expect_equal(B$P0 + B$P1 + B$Pmid, rep(1, 25), tolerance = 1e-12)
  expect_equal(length(unique(round(B$P0, 12))), 1L)   # constant in theta
  expect_equal(B$P0[1], exp(-2)/(1 + exp(-2) + exp(-1)), tolerance = 1e-12)
  expect_equal(B$P1[1], exp(-1)/(1 + exp(-2) + exp(-1)), tolerance = 1e-12)
})

test_that("the analytic gradient is right under constant inflation", {
  set.seed(7)
  N2 <- 400; p2 <- 4
  d2 <- seq(-1, 1, length.out = p2); t2 <- rep(0.4, p2); r2 <- c(0, -0.8, 0.8, -0.4)
  th <- rnorm(N2); X2 <- matrix(NA_real_, N2, p2)
  for (j in 1:p2) {
    m <- exp((th - d2[j])/2 + t2[j]); n <- exp(-(th - d2[j])/2 + t2[j])
    tt <- rbeta(N2, m, n); X2[, j] <- tt/(tt + exp(r2[j])*(1 - tt))
  }
  u <- matrix(runif(N2*p2), N2, p2)       # inject genuine 0/1 mass
  X2[u < 0.06] <- 0; X2[u > 0.94] <- 1
  colnames(X2) <- paste0("I", 1:p2)
  f <- brm(X2, scale.ratio = TRUE, boundary = "constant", priors = "none",
           K = 21, em.tmax = 10, verbose = FALSE)
  M <- f$fit; pr <- M$.__enclos_env__$private
  free <- setdiff(pr$pnames, pr$fixed)
  expect_true(all(c("g0", "g1", "rho") %in% free))
  for (up in c(TRUE, FALSE)) {
    worst <- 0
    for (it in 1:p2) {
      # perturb away from the optimum, where the gradient is ~0 and the check
      # would be vacuous
      pv <- pr$parVec(it)
      pv["delta"] <- pv["delta"] + 0.3; pv["tau"] <- pv["tau"] - 0.2
      pv["rho"] <- pv["rho"] + 0.25
      pv["g0"] <- pv["g0"] + 0.4; pv["g1"] <- pv["g1"] - 0.3
      ga <- pr$itemGradient(pv, it, use.posterior = up)
      gn <- vapply(free, function(nm) {
        h <- 1e-6; pp <- pm <- pv; pp[nm] <- pp[nm] + h; pm[nm] <- pm[nm] - h
        (pr$itemNLL(pp, it, use.posterior = up) -
         pr$itemNLL(pm, it, use.posterior = up)) / (2*h)
      }, numeric(1))
      expect_gt(max(abs(gn)), 1e-6)       # the check must not be vacuous
      worst <- max(worst, max(abs(ga[free] - gn)))
    }
    expect_lt(worst, 1e-3)
  }
})

test_that("constant inflation recovers the boundary masses", {
  set.seed(21)
  N2 <- 2000; p2 <- 5
  M0 <- BAUM$new(N = N2, p = p2, boundary = "constant",
                 delta = seq(-1, 1, length.out = p2), tau = rep(0.5, p2),
                 alpha = rep(1, p2), beta = rep(1, p2), gamma = rep(0, p2),
                 v = rep(0.5, p2), eta = rep(0, p2), rho = rep(0, p2),
                 g0 = rep(-2.5, p2), g1 = rep(-1.5, p2))
  X2 <- M0$x
  p0_true <- mean(X2 == 0); p1_true <- mean(X2 == 1)
  f <- brm(X2, boundary = "constant", priors = "none", K = 41,
           em.tmax = 60, verbose = FALSE)
  s <- summary(f, se = FALSE)
  expect_true(all(c("PI0", "PI1") %in% colnames(s)))
  expect_equal(mean(s[, "PI0"]), p0_true, tolerance = 0.02)
  expect_equal(mean(s[, "PI1"]), p1_true, tolerance = 0.02)
})

# --- multi-group fit and DIF tests ------------------------------------------

.simg <- function(P, delta, tau, rho, mu = 0, sd = 1) {
  th <- rnorm(P, mu, sd)
  sapply(seq_along(delta), function(j) {
    m <- exp((th - delta[j])/2 + tau[j]); n <- exp(-(th - delta[j])/2 + tau[j])
    tt <- rbeta(P, m, n); pmin(pmax(tt/(tt + exp(rho[j])*(1 - tt)), 1e-9), 1 - 1e-9) })
}

test_that("a multi-group fit recovers the latent mean and SD of the second group", {
  set.seed(31); I2 <- 6; d2 <- seq(-1, 1, length.out = I2); t2 <- rep(0.5, I2)
  X2 <- rbind(.simg(600, d2, t2, rep(0, I2)), .simg(600, d2, t2, rep(0, I2), 0.5, 1.3))
  colnames(X2) <- paste0("I", 1:I2); g <- rep(c("a", "b"), each = 600)
  f <- betairt(X2, model = "BRM", group = g, priors = "none", boundary = "none",
               K = 41, verbose = FALSE)
  # sampling SD of the estimated mean is about 0.07 at this size
  expect_lt(abs(f$fit$group.mu[2] - 0.5), 0.25)
  expect_lt(abs(f$fit$group.sigma[2] - 1.3), 0.2)
  expect_equal(f$fit$.__enclos_env__$private$nfree()$total, 2 * I2 + 2)
})

test_that("releasing a parameter splits the item and counts parameters correctly", {
  set.seed(32); I2 <- 5; d2 <- seq(-1, 1, length.out = I2); t2 <- rep(0.5, I2)
  X2 <- rbind(.simg(300, d2, t2, rep(0, I2)), .simg(300, d2, t2, rep(0, I2)))
  colnames(X2) <- paste0("I", 1:I2); g <- rep(c("a", "b"), each = 300)
  f <- betairt(X2, model = "BRM", group = g, group.free = list(I2 = "delta"),
               priors = "none", boundary = "none", K = 41, verbose = FALSE)
  M <- f$fit
  expect_true(all(c("I2@a", "I2@b") %in% colnames(M$x)))
  r <- match(c("I2@a", "I2@b"), colnames(M$x))
  expect_equal(M$tau[r[1]], M$tau[r[2]])                 # tau stays tied
  expect_equal(M$.__enclos_env__$private$nfree()$total, 2 * I2 + 1 + 2)
})

test_that("dif_test separates location DIF from scale-ratio DIF", {
  set.seed(33); I2 <- 6; d2 <- seq(-1, 1, length.out = I2); t2 <- rep(0.5, I2)
  r2 <- rep(0, I2); r2[3] <- -1
  X2 <- rbind(.simg(800, d2, t2, rep(0, I2)), .simg(800, d2, t2, r2))
  colnames(X2) <- paste0("I", 1:I2); g <- rep(c("a", "b"), each = 800)
  a <- list(priors = "none", boundary = "none", K = 41)
  tB <- do.call(dif_test, c(list(X2, g, items = "I3", parameters = "delta", model = "BRM"), a))
  tG <- do.call(dif_test, c(list(X2, g, items = "I3", parameters = "delta", given = "rho",
                                 model = "GBRM"), a))
  tR <- do.call(dif_test, c(list(X2, g, items = "I3", parameters = "rho", model = "GBRM"), a))
  expect_lt(tB$p, 1e-6)      # the BRM reports a location difference that is not there
  expect_gt(tG$p, 0.01)      # the GBRM does not, once the scale ratio may differ
  expect_lt(tR$p, 1e-6)      # and locates the difference in the scale ratio
})

test_that("the latent SD can be estimated, and not together with item slopes", {
  set.seed(41); I2 <- 6; d2 <- seq(-1, 1, length.out = I2)
  X2 <- .simg(900, d2, rep(0.5, I2), rep(0, I2), 0, 0.6); colnames(X2) <- paste0("I", 1:I2)
  f <- betairt(X2, model = "BRM", priors = "none", boundary = "none", K = 61,
               latent.sd = "free", verbose = FALSE)
  expect_lt(abs(f$fit$group.sigma[1] - 0.6), 0.1)
  expect_equal(f$fit$.__enclos_env__$private$nfree()$total, 2 * I2 + 1)
  expect_error(betairt(X2, model = "BRM", latent.sd = "free", stage = 3, verbose = FALSE),
               "not jointly identified")
})


# --- ties between items, and the wording test ------------------------------

test_that("tying a parameter across two items constrains it and counts it once", {
  set.seed(51); I2 <- 6; d2 <- seq(-1, 1, length.out = I2)
  X2 <- .simg(600, d2, rep(0.5, I2), rep(c(-0.5, 0.5), 3)); colnames(X2) <- paste0("I", 1:I2)
  f <- betairt(X2, model = "GBRM", priors = "none", boundary = "none", K = 41, verbose = FALSE,
               tie = list(list(items = c("I1", "I2"), shared = "rho")))
  expect_equal(f$fit$rho[1], f$fit$rho[2])
  expect_false(isTRUE(all.equal(f$fit$delta[1], f$fit$delta[2])))
  expect_equal(f$fit$.__enclos_env__$private$nfree()$total, 3 * I2 - 1)
})

test_that("wording_test detects a form effect on the scale ratio and not elsewhere", {
  set.seed(52); N2 <- 1200; I2 <- 6; d2 <- seq(-1, 1, length.out = I2); t2 <- rep(0.5, I2)
  form <- matrix(sample(c("pos", "neg"), N2 * I2, replace = TRUE), N2, I2)
  th <- rnorm(N2); X2 <- matrix(NA_real_, N2, I2)
  for (j in 1:I2) {
    rho <- ifelse(form[, j] == "neg" & j == 3, -1, 0)      # form effect on item 3 only
    m <- exp((th - d2[j])/2 + t2[j]); n <- exp(-(th - d2[j])/2 + t2[j])
    tt <- rbeta(N2, m, n); X2[, j] <- pmin(pmax(tt/(tt + exp(rho)*(1 - tt)), 1e-9), 1 - 1e-9)
  }
  colnames(X2) <- paste0("I", 1:I2)
  r <- wording_test(X2, form, items = c("I3", "I5"), parameters = "rho", model = "GBRM",
                    priors = "none", boundary = "none", K = 41)
  expect_lt(r$p[r$item == "I3"], 1e-4)
  expect_gt(r$p[r$item == "I5"], 0.01)
  expect_lt(abs((r$rho.neg - r$rho.pos)[r$item == "I3"] - (-1)), 0.4)
})

test_that("the closed-form scale-ratio information matches a Monte Carlo evaluation", {
  # Libby-Novick scores (u = 1 - (1 - lambda) w):
  #   s_m = rho + psi(m+n) - psi(m) + log w - log u
  #   s_n =       psi(m+n) - psi(n) + log(1-w) - log u
  #   s_rho = m - (m+n) lambda w / u
  # and, since lambda w / u = T ~ Beta(m, n) exactly, the expected products are
  #   E[s_rho^2] = mn/(m+n+1),  E[s_m s_rho] = -n/(m+n),  E[s_n s_rho] = m/(m+n),
  # which is what ExpectedInfo() uses for the rho row.  Checked here against
  # simulation, independently of the engine.
  set.seed(11)
  for (cfg in list(c(m = 1.7, n = 0.6, rho = 0.8), c(m = 0.5, n = 2.5, rho = -1.2),
                   c(m = 3.0, n = 3.0, rho = 0.3))) {
    m <- cfg["m"]; n <- cfg["n"]; rho <- cfg["rho"]; lam <- exp(rho)
    R <- 4e5
    tt <- rbeta(R, m, n); w <- tt / (tt + lam * (1 - tt)); u <- 1 - (1 - lam) * w
    s_m <- rho + digamma(m + n) - digamma(m) + log(w) - log(u)
    s_n <- digamma(m + n) - digamma(n) + log(1 - w) - log(u)
    s_r <- m - (m + n) * lam * w / u
    expect_lt(abs(mean(s_m)), 0.01); expect_lt(abs(mean(s_n)), 0.01)
    expect_lt(abs(mean(s_r)), 0.01)                    # scores have mean zero
    expect_lt(abs(mean(s_r^2)   - m*n/(m+n+1)) / (m*n/(m+n+1)), 0.02)
    expect_lt(abs(mean(s_m*s_r) + n/(m+n)),  0.02)
    expect_lt(abs(mean(s_n*s_r) - m/(m+n)),  0.02)
  }
  # Through the BRM chain rule (dm/ddelta = -m/2, dn/ddelta = n/2, dm/dtau = m,
  # dn/dtau = n) the rho row of the engine's information is I[delta,rho] =
  # sum mn/(m+n) and I[tau,rho] = 0 at every theta.
  set.seed(12)
  N <- 300; th <- rnorm(N); X <- matrix(NA_real_, N, 3); colnames(X) <- paste0("I", 1:3)
  for (j in 1:3) { m <- exp(th/2); n <- exp(-th/2); tt <- rbeta(N, m, n)
                   X[, j] <- tt / (tt + exp(0.5) * (1 - tt)) }
  f <- brm(X, scale.ratio = TRUE, priors = "none", boundary = "none", K = 21,
           em.tmax = 5, verbose = FALSE)
  M <- f$fit; pr <- M$.__enclos_env__$private
  I1 <- pr$ExpectedInfo(1); pv <- pr$parVec(1)
  mn <- pr$computeMN(M$theta - pv["delta"], pv)
  expect_equal(unname(I1["rho", "rho"]), sum(mn$m * mn$n / (mn$m + mn$n + 1)), tolerance = 1e-8)
  expect_equal(unname(I1["delta", "rho"]), sum(mn$m * mn$n / (mn$m + mn$n)), tolerance = 1e-8)
  expect_lt(abs(I1["tau", "rho"]), 1e-8)
})

# --- The scale ratio belongs to the cumulative model ---------------------------

test_that("the scale ratio is estimated in the cumulative model only", {
  M <- BAUM$new(data = X)
  M$Estimate(stage = 2, em.tmax = 5, verbose = FALSE, display = FALSE)
  expect_true(all(M$rho == 0))
  expect_true(all(coef(bum(X, rho0 = 1, em.tmax = 5, verbose = FALSE))[, "rho"] == 0))
  expect_true(all(coef(baum(X, fix.extra = NULL, em.tmax = 5, verbose = FALSE))[, "rho"] == 0))
  expect_error(baum(X, scale.ratio = TRUE), "brm")
  expect_error(BAUM$new(N = 10, p = 3, rho = rep(1, 3)), "cumulative")
})


# --- person scores under a scale ratio, and warm starts (2026-10-09) ---------

test_that("the ML person scores honour the scale ratio", {
  set.seed(61); I2 <- 6; d2 <- seq(-1, 1, length.out = I2)
  X2 <- .simg(600, d2, rep(-0.5, I2), rep(c(-1, 1), 3)); colnames(X2) <- paste0("I", 1:I2)
  f <- brm(X2, scale.ratio = TRUE, priors = "none", boundary = "none", K = 41, verbose = FALSE)
  sc <- scores(f)
  expect_gt(stats::cor(sc$theta, sc$eap), 0.97)      # was 0.85 and a mean of -0.9 before
  expect_lt(abs(mean(sc$theta)), 0.15)
  # the ML scores are a stationary point of the Libby-Novick log-likelihood
  M <- f$fit; pr <- M$.__enclos_env__$private
  ll <- function(th, i) sum(sapply(1:I2, function(j) {
    pv <- pr$parVec(j); mn <- pr$computeMN(th - pv["delta"], pv)
    BetaIRT:::.gbetaLogDens(M$x[i, j], mn$m, mn$n, pv["rho"]) }))
  i <- which.max(abs(sc$theta))[1]
  h <- 1e-3; g <- (ll(sc$theta[i] + h, i) - ll(sc$theta[i] - h, i)) / (2 * h)
  expect_lt(abs(g), 0.05)
})

test_that("a fit started from the fit it nests does not end below it", {
  set.seed(62); I2 <- 6; d2 <- seq(-1, 1, length.out = I2); t2 <- rep(0.5, I2)
  X2 <- rbind(.simg(300, d2, t2, rep(0, I2)), .simg(300, d2, t2, rep(0, I2), 0.5))
  colnames(X2) <- paste0("I", 1:I2); g <- rep(c("a", "b"), each = 300)
  a <- list(model = "GBRM", priors = "none", boundary = "none", K = 41, verbose = FALSE)
  base <- do.call(betairt, c(list(X2, group = g), a))
  rel  <- do.call(betairt, c(list(X2, group = g, start = base,
                                  group.free = stats::setNames(rep(list("delta"), I2), colnames(X2))), a))
  expect_gte(as.numeric(logLik(rel)), as.numeric(logLik(base)) - 1e-6)
  expect_equal(rel$fit$.__enclos_env__$private$nfree()$total, 3 * I2 + I2 + 2)
  # dif_test starts each released fit from its base: no negative LR
  tt <- do.call(dif_test, c(list(X2, g, parameters = "delta"), a))
  expect_true(all(tt$LR >= -1e-6))
})


test_that("predict() applies the scale ratio to the expected curve and its quantiles", {
  set.seed(71); I2 <- 4; d2 <- seq(-1, 1, length.out = I2)
  X2 <- .simg(400, d2, rep(0.3, I2), c(-1.5, 0, 1, 2.5)); colnames(X2) <- paste0("I", 1:I2)
  f <- brm(X2, scale.ratio = TRUE, priors = "none", boundary = "none", K = 41, verbose = FALSE)
  M <- f$fit; pr <- M$.__enclos_env__$private; tt <- c(-1, 0.5, 2); P <- predict(f, theta = tt)
  for (j in 1:I2) {
    pv <- pr$parVec(j); mn <- pr$computeMN(tt - pv["delta"], pv); r <- pv["rho"]
    EW <- mapply(function(m, n) integrate(function(t) t / (t + exp(r) * (1 - t)) * dbeta(t, m, n), 0, 1)$value, mn$m, mn$n)
    expect_equal(unname(P$mu[, j]), unname(EW), tolerance = 1e-6)
    q5 <- mapply(function(m, n) { q <- qbeta(0.05, m, n); q / (q + exp(r) * (1 - q)) }, mn$m, mn$n)
    expect_equal(unname(P$q5[, j]), unname(q5), tolerance = 1e-10)
  }
  # the fitted means agree with the predicted curve at the person scores
  Fm <- M$Fitted()$mu; Pm <- predict(f, theta = M$theta)$mu
  expect_equal(unname(Fm[1:20, ]), unname(Pm[1:20, ]), tolerance = 1e-8)
})
