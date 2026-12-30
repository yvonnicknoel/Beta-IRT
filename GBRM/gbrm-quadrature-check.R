# gbrm-quadrature-check.R
# Numerical checks of Section 4, on twenty demanding data sets (I = 30 items,
# strong scale heterogeneity):
#   (a) quadrature: refit with K = 81, 161 and 321 nodes on [-6, 6];
#   (b) starting values: K = 81 started from rho = -0.7, 0 and +0.7.
#
# Usage:  GBRM_CORES=20 Rscript gbrm-quadrature-check.R     a few minutes
source("gbrm-simulation.R")           # for gen_data() and build_tasks()
PROG <- "output/quadrature-check.progress"; dir.create("output", showWarnings = FALSE)
tasks <- build_tasks(c(500L, 2000L), 30L, "strong", c("diffuse", "concentrated"), 5L)
cat(sprintf("[%s] %d tasks\n", format(Sys.time(), "%H:%M:%S"), length(tasks)), file = PROG)
one <- function(t) {
  d <- gen_data(t$P, t$truth, t$seed)
  fit <- function(K, rho0 = NULL) {
    f <- brm(d$X, scale.ratio = TRUE, priors = "none", boundary = "none", K = K,
             em.tmax = 400, verbose = FALSE, rho0 = rho0)$fit
    list(logL = f$marginalLogLik, rho = f$rho, delta = f$delta, tau = f$tau)
  }
  r <- list(K81 = fit(81), K161 = fit(161), K321 = fit(321),
            neg = fit(81, -0.7), pos = fit(81, 0.7))
  cat(sprintf("[%s] P=%d %s rep=%d done\n", format(Sys.time(), "%H:%M:%S"), t$P,
              t$tau_regime, t$rep), file = PROG, append = TRUE)
  c(list(P = t$P, tau_regime = t$tau_regime, rep = t$rep, truth = t$truth), r)
}
res <- mclapply(tasks, function(t) tryCatch(one(t), error = function(e)
  list(error = conditionMessage(e))), mc.cores = min(20L, as.integer(Sys.getenv("GBRM_CORES", "8"))), mc.preschedule = FALSE)
ok <- res[vapply(res, function(r) is.null(r$error), logical(1))]
cat(sprintf("%d of %d tasks ok\n", length(ok), length(res)))
tab <- do.call(rbind, lapply(ok, function(r) data.frame(
  P = r$P, tau = r$tau_regime, rep = r$rep,
  L81_minus_L321  = r$K81$logL  - r$K321$logL,
  L161_minus_L321 = r$K161$logL - r$K321$logL,
  max_drho_81_321   = max(abs(r$K81$rho - r$K321$rho)),
  max_ddelta_81_321 = max(abs(r$K81$delta - r$K321$delta)),
  max_dtau_81_321   = max(abs(r$K81$tau - r$K321$tau)),
  Lneg_minus_L0 = r$neg$logL - r$K81$logL, Lpos_minus_L0 = r$pos$logL - r$K81$logL,
  max_drho_starts = max(abs(r$neg$rho - r$K81$rho), abs(r$pos$rho - r$K81$rho)))))
print(format(tab, digits = 3), row.names = FALSE)
