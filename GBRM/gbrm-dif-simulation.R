# gbrm-dif-simulation.R
# Simulation of Section 5.5: does assuming equal scales (BRM) lead to wrong
# conclusions in a differential item functioning (DIF) analysis?
#
# Two groups of n respondents each, I = 12 items, reference theta ~ N(0,1),
# focal theta ~ N(0.3, 1). Items 4 and 9 are the studied items:
#   null     : no difference between groups;
#   scale    : the scale-ratio parameter differs (focal rho lower by 1 on item 4,
#              higher by 1 on item 9), locations equal;
#   location : the location differs (focal delta -0.75 on item 4, +0.75 on item
#              9, the shift in the mean curve that a unit of rho produces),
#              scale ratios equal.
# Items 2 and 7 are tested as well, as invariant controls. All other items
# anchor. Likelihood-ratio tests for each tested item:
#   BRM : delta
#   GBRM: delta ; rho ; delta given rho free ; rho given delta free ; both (2 df)
#
# Usage:  GBRM_CORES=48 Rscript gbrm-dif-simulation.R     2.5 h on 48 cores
#         GBRM_REPS=1 ... for a quick trial (100 replications by default)
#
# Results go to output/. The results used in the paper are in results/.

suppressMessages({ library(BetaIRT); library(parallel) })
MC <- as.integer(Sys.getenv("GBRM_CORES", "8")); R <- as.integer(Sys.getenv("GBRM_REPS", "100"))
PROG <- "output/dif-simulation.progress"
I <- 12; delta <- (seq_len(I) - (I + 1)/2) * 3/(I - 1); tau <- rep(0.5, I)
rho_ref <- rep(c(-0.5, 0, 0.5), length.out = I)
TEST <- c(4L, 9L, 2L, 7L); DIFI <- c(4L, 9L)
gen <- function(n, delta, tau, rho, mu) { th <- rnorm(n, mu, 1)
  sapply(seq_along(delta), function(j) { m <- exp((th - delta[j])/2 + tau[j]); k <- exp(-(th - delta[j])/2 + tau[j])
    tt <- rbeta(n, m, k); pmin(pmax(tt/(tt + exp(rho[j])*(1 - tt)), 1e-12), 1 - 1e-12) }) }
one <- function(task) {
  t0 <- Sys.time(); set.seed(task$seed); n <- task$n
  dF <- delta; rF <- rho_ref
  if (task$scen == "scale")    rF[DIFI] <- rF[DIFI] + c(-1, 1)
  if (task$scen == "location") dF[DIFI] <- dF[DIFI] + c(-0.75, 0.75)
  X <- rbind(gen(n, delta, tau, rho_ref, 0), gen(n, dF, tau, rF, 0.3)); colnames(X) <- paste0("I", 1:I)
  g <- rep(c("ref", "foc"), each = n); g <- factor(g, levels = c("ref", "foc"))
  ll <- function(model, free) betairt(X, model = model, group = g, group.free = free, priors = "none",
          boundary = "none", K = 81, em.tmax = 300, verbose = FALSE)$fit$marginalLogLik
  out <- tryCatch({
    B0 <- ll("BRM", NULL); G0 <- ll("GBRM", NULL)
    do.call(rbind, lapply(TEST, function(j) { nm <- paste0("I", j); fr <- function(p) setNames(list(p), nm)
      Bd <- ll("BRM", fr("delta")); Gd <- ll("GBRM", fr("delta")); Gr <- ll("GBRM", fr("rho")); Gb <- ll("GBRM", fr(c("delta", "rho")))
      data.frame(item = j, B_delta = 2*(Bd - B0), G_delta = 2*(Gd - G0), G_rho = 2*(Gr - G0),
                 G_delta_given_rho = 2*(Gb - Gr), G_rho_given_delta = 2*(Gb - Gd), G_both = 2*(Gb - G0)) }))
  }, error = function(e) NULL)
  cat(sprintf("[%s] %s n=%d rep=%d %.0fs %s\n", format(Sys.time(), "%H:%M:%S"), task$scen, n, task$rep,
              as.numeric(Sys.time() - t0, units = "secs"), if (is.null(out)) "ERR" else "ok"), file = PROG, append = TRUE)
  if (is.null(out)) return(NULL)
  cbind(scen = task$scen, n = n, rep = task$rep, out)
}
main <- function() {
  dir.create("output", showWarnings = FALSE)
  tasks <- list()
  for (s in c("null", "scale", "location")) for (n in c(250L, 500L, 1000L)) for (r in seq_len(R))
    tasks[[length(tasks) + 1L]] <- list(scen = s, n = n, rep = r, seed = 7000L + 13L*r + n + 100000L*match(s, c("null","scale","location")))
  cat(sprintf("%d tasks on %d cores\n", length(tasks), MC)); cat(sprintf("[%s] start\n", format(Sys.time(), "%H:%M:%S")), file = PROG)
  t0 <- Sys.time(); res <- mclapply(tasks, one, mc.cores = MC, mc.preschedule = FALSE)
  d <- do.call(rbind, res); saveRDS(d, "output/dif-simulation.rds")
  cat(sprintf("Elapsed %.1f min; %d of %d replications returned\n", as.numeric(Sys.time() - t0, units = "mins"),
              length(unique(paste(d$scen, d$n, d$rep))), length(tasks)))
}
if (!interactive() && sys.nframe() == 0L) main()
