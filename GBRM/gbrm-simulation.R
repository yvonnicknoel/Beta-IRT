# gbrm-simulation.R
# Recovery simulation of Sections 5.1-5.4: BRM and GBRM fitted by marginal
# maximum likelihood to data generated under the GBRM (1440 data sets:
# 4 sample sizes x 3 test lengths x 3 regimes of rho x 2 regimes of tau x 20).
#
# Usage:  GBRM_CORES=48 Rscript gbrm-simulation.R     13 min on 48 cores
#         GBRM_REPS=1 ... for a quick trial (20 replications by default)
#
# Results go to output/. The results used in the paper are in results/, from
# which gbrm-paper.R reads them; copy the new files there to use them instead.

suppressMessages({ library(BetaIRT); library(parallel) })

MC_CORES <- as.integer(Sys.getenv("GBRM_CORES", "8"))
K_NODES  <- 81L
R_REPS   <- as.integer(Sys.getenv("GBRM_REPS", "20"))
PROGRESS <- Sys.getenv("GBRM_PROGRESS_LOG", "output/simulation.progress")

plog <- function(msg)
  cat(sprintf("[%s pid=%d] %s\n", format(Sys.time(), "%H:%M:%S"), Sys.getpid(), msg),
      file = PROGRESS, append = TRUE)

# ---- true item parameters ---------------------------------------------------
gen_true <- function(I, rho_regime, tau_regime, seed) {
  set.seed(seed)
  delta <- (seq_len(I) - (I + 1)/2) * 3 / (I - 1)      # evenly spaced in [-1.5, 1.5]
  tau_mean <- if (tau_regime == "diffuse") 0 else 1
  tau <- rnorm(I, mean = tau_mean, sd = 0.3)
  if (rho_regime == "null") {
    rho <- rep(0, I)
  } else if (rho_regime == "mild") {
    rho <- runif(I, -0.5, 0.5)
  } else if (rho_regime == "strong") {
    n3 <- I %/% 3; rem <- I - 3 * n3
    rho <- c(rep(-log(3), n3 + (rem > 0)), rep(0, n3 + (rem > 1)), rep(log(3), n3))
    if (length(rho) > I) rho <- rho[1:I]
    if (length(rho) < I) rho <- c(rho, rep(0, I - length(rho)))
  } else stop("unknown rho_regime")
  list(delta = delta, tau = tau, rho = rho)
}

build_tasks <- function(Ps, Is, rho_regimes, tau_regimes, R) {
  tasks <- list(); k <- 0L
  for (P in Ps) for (I in Is) for (er in rho_regimes) for (xr in tau_regimes) {
    truth <- gen_true(I, er, xr,
                      seed = 1000L + 7L * I + 11L * which(rho_regimes == er) +
                                             13L * which(tau_regimes == xr))
    for (r in seq_len(R)) {
      k <- k + 1L
      tasks[[k]] <- list(P = P, I = I, rho_regime = er, tau_regime = xr, rep = r,
                         truth = truth,
                         seed = 100000L + r * 1000L + I * 11L +
                                which(rho_regimes == er) * 31L +
                                which(tau_regimes == xr) * 41L + P)
    }
  }
  tasks
}

# ---- one replication --------------------------------------------------------
gen_data <- function(P, truth, seed) {
  set.seed(seed)
  I <- length(truth$delta)
  theta <- rnorm(P)
  X <- matrix(NA_real_, P, I)
  for (j in seq_len(I)) {
    m <- exp( (theta - truth$delta[j])/2 + truth$tau[j])
    n <- exp(-(theta - truth$delta[j])/2 + truth$tau[j])
    tt <- rbeta(P, m, n)
    X[, j] <- tt / (tt + exp(truth$rho[j]) * (1 - tt))
  }
  X <- pmin(pmax(X, 1e-12), 1 - 1e-12)      # keep every response interior
  colnames(X) <- paste0("I", seq_len(I))
  list(X = X, theta = theta)
}

run_task <- function(t) {
  t0 <- Sys.time()
  out <- tryCatch({
    d <- gen_data(t$P, t$truth, t$seed)
    fitG <- brm(d$X, scale.ratio = TRUE, priors = "none", boundary = "none",
                K = K_NODES, em.tmax = 300, verbose = FALSE)
    fitB <- brm(d$X,                   priors = "none", boundary = "none",
                K = K_NODES, em.tmax = 300, verbose = FALSE)
    G <- fitG$fit; B <- fitB$fit
    list(delta_g = G$delta, tau_g = G$tau, rho_g = G$rho,
         delta_b = B$delta, tau_b = B$tau,
         logL_g = G$marginalLogLik, logL_b = B$marginalLogLik,
         lr = 2 * (G$marginalLogLik - B$marginalLogLik),
         theta_true = d$theta,
         eap_g = G$eap_theta, eap_b = B$eap_theta)
  }, error = function(e) list(error = conditionMessage(e)))
  dt <- as.numeric(Sys.time() - t0, units = "secs")
  plog(sprintf("P=%d I=%d %s/%s rep=%d  %.1fs  %s", t$P, t$I, t$rho_regime,
               t$tau_regime, t$rep, dt,
               if (is.null(out$error)) "ok" else paste("ERR:", out$error)))
  c(list(P = t$P, I = t$I, rho_regime = t$rho_regime, tau_regime = t$tau_regime,
         rep = t$rep, truth = t$truth, secs = dt), out)
}

# ---- tidy per-item table ----------------------------------------------------
to_long <- function(results) {
  ok <- vapply(results, function(r) is.null(r$error), logical(1))
  do.call(rbind, lapply(results[ok], function(r) data.frame(
    P = r$P, I = r$I, rho_regime = r$rho_regime, tau_regime = r$tau_regime,
    rep = r$rep, item = seq_along(r$truth$delta),
    true_delta = r$truth$delta, true_tau = r$truth$tau, true_rho = r$truth$rho,
    delta_g = r$delta_g, delta_b = r$delta_b,
    tau_g = r$tau_g, tau_b = r$tau_b, rho_g = r$rho_g,
    stringsAsFactors = FALSE)))
}

# ---- one row per replication ------------------------------------------------
to_replications <- function(results) {
  ok <- vapply(results, function(r) is.null(r$error), logical(1))
  rms <- function(x) sqrt(mean(x^2))
  do.call(rbind, lapply(results[ok], function(r) data.frame(
    P = r$P, I = r$I, rho_regime = r$rho_regime, tau_regime = r$tau_regime,
    rep = r$rep, lr = r$lr,
    cor_gbrm = cor(r$eap_g, r$theta_true), cor_brm = cor(r$eap_b, r$theta_true),
    rmse_gbrm = rms(r$eap_g - r$theta_true), rmse_brm = rms(r$eap_b - r$theta_true),
    cor_models = cor(r$eap_g, r$eap_b), stringsAsFactors = FALSE)))
}

main <- function() {
  dir.create("output", showWarnings = FALSE)
  tasks <- build_tasks(Ps = c(200L, 500L, 1000L, 2000L), Is = c(10L, 20L, 30L),
                       rho_regimes = c("null", "mild", "strong"),
                       tau_regimes = c("diffuse", "concentrated"), R = R_REPS)
  cat(sprintf("Total tasks: %d on %d cores. Progress: %s\n",
              length(tasks), MC_CORES, PROGRESS))
  cat(sprintf("[%s] starting %d tasks\n", format(Sys.time(), "%H:%M:%S"),
              length(tasks)), file = PROGRESS, append = FALSE)
  t0 <- Sys.time()
  results <- mclapply(tasks, run_task, mc.cores = MC_CORES, mc.preschedule = FALSE)
  el <- as.numeric(Sys.time() - t0, units = "mins")
  nerr <- sum(vapply(results, function(r) !is.null(r$error), logical(1)))
  cat(sprintf("Elapsed: %.1f min.  Errors: %d of %d\n", el, nerr, length(results)))
  plog(sprintf("all %d tasks done in %.1f min (%d errors)", length(tasks), el, nerr))
  saveRDS(to_long(results), "output/simulation-items.rds")
  saveRDS(to_replications(results), "output/simulation-replications.rds")
  cat("Wrote output/simulation-items.rds and output/simulation-replications.rds\n")
}

if (!interactive() && sys.nframe() == 0L) main()
