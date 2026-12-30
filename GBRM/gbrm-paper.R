# gbrm-paper.R
#
# Reproduces the figures, tables and numbers of
#   Y. Noel, A Generalized Beta Response Model for Continuous Item Responses
#   with Heterogeneous Acceptance and Refusal Scales (Psychometrika).
#
# Usage:  Rscript gbrm-paper.R        (from this directory; 3 minutes on 4 cores)
#
# Figures and the supplementary tables are written to output/, everything else
# is printed. The simulations of Section 5 are long: their results are read from
# results/. To run them again, see gbrm-simulation.R and gbrm-dif-simulation.R.
# The data of Section 6 (Kuhlmann, Dantlgraber & Reips, 2017) are downloaded from
# https://osf.io/gvqjs/ on first use.

# ---- 0. Package ---------------------------------------------------------------
# The paper was produced with version 0.3.1 of BetaIRT. A later version may give
# slightly different numbers. To install the exact version:
#   install.packages("remotes")
#   remotes::install_github("yvonnicknoel/Beta-IRT", subdir = "BetaIRT", ref = "v0.3.1")
if (!requireNamespace("BetaIRT", quietly = TRUE))
  stop("BetaIRT is not installed: see the lines above this test")
library(BetaIRT)
if (packageVersion("BetaIRT") != "0.3.1")
  warning("The paper used BetaIRT 0.3.1; this is version ", packageVersion("BetaIRT"),
          immediate. = TRUE)

# Number of processes for the fits of Section 6 (no effect on the results)
CORES <- if (.Platform$OS.type == "windows") 1L else
  as.integer(Sys.getenv("GBRM_CORES", max(1L, min(4L, parallel::detectCores() - 1L, na.rm = TRUE))))
dir.create("output", showWarnings = FALSE)
title_ <- function(...) cat("\n\n==== ", ..., " ====\n\n", sep = "")
rms <- function(x) sqrt(mean(x^2))


# ---- 1. Moments of the generalized Beta distribution (Section 2, Appendix A) --
# Gauss hypergeometric function 2F1(a, b; c; z), z < 1: power series, after a
# Pfaff transformation when z <= -1.
hyp2F1 <- function(a, b, c, z, tol = 1e-15, kmax = 1e5) {
  if (z >= 1) stop("z must be < 1")
  if (abs(z) < .Machine$double.eps) return(1)
  fac <- 1
  if (z <= -1) { fac <- (1 - z)^(-a); b <- c - b; z <- z / (z - 1) }
  term <- s <- 1
  for (k in seq_len(kmax)) {
    term <- term * z * (a + k - 1) * (b + k - 1) / ((c + k - 1) * k)
    s_new <- s + term
    if (abs(s_new - s) < tol * max(1, abs(s_new))) return(fac * s_new)
    s <- s_new
  }
  stop("the series did not converge")
}
# Mean and variance of W ~ GBeta(alpha, beta, rho)
gbeta_mean <- function(alpha, beta, rho)
  alpha / (alpha + beta) * hyp2F1(1, beta, alpha + beta + 1, 1 - exp(rho))
gbeta_var <- function(alpha, beta, rho)
  alpha * (alpha + 1) / ((alpha + beta) * (alpha + beta + 1)) *
    hyp2F1(2, beta, alpha + beta + 2, 1 - exp(rho)) - gbeta_mean(alpha, beta, rho)^2
# The same for an item, as functions of t = theta - delta
item_mean <- function(t, rho, tau) gbeta_mean(exp(t/2 + tau), exp(-t/2 + tau), rho)
item_var  <- function(t, rho, tau) gbeta_var(exp(t/2 + tau), exp(-t/2 + tau), rho)


# ---- 2. Figure 1: mean-variance geometry (Section 2.2) ------------------------
total  <- 4                                              # alpha + beta
alphas <- seq(0.4, total - 0.4, length.out = 60)
rhos   <- seq(-1.5, 1.5, length.out = 41)
E_grid <- outer(alphas, rhos, Vectorize(function(a, r) gbeta_mean(a, total - a, r)))
V_grid <- outer(alphas, rhos, Vectorize(function(a, r) gbeta_var(a, total - a, r)))

pdf("output/figure-1.pdf", width = 9.5, height = 5)
par(mfrow = c(1, 2), mar = c(4, 4, 2.6, 0.8), cex = 0.92, mgp = c(2.4, 0.7, 0))
nr <- nrow(V_grid); nc <- ncol(V_grid)
facet <- (V_grid[-1, -1] + V_grid[-1, -nc] + V_grid[-nr, -1] + V_grid[-nr, -nc]) / 4
pm <- persp(alphas / total, rhos, V_grid, theta = -40, phi = 38,
            xlab = "alpha/(alpha+beta)", ylab = "rho", zlab = "Var[W]",
            col = colorRampPalette(c("#3b528b", "#21918c", "#fde725"))(60)[cut(facet, 60)],
            border = NA, ticktype = "detailed", shade = 0.25,
            main = "Mean-variance surface (alpha+beta = 4)")
j0 <- which.min(abs(rhos)); mid <- length(alphas) %/% 2
lines(trans3d(alphas / total, rhos[j0], V_grid[, j0], pm), col = "firebrick", lwd = 2.2)
text(trans3d(alphas[mid] / total, rhos[j0], V_grid[mid, j0] + 0.012, pm),
     "Beta curve  (rho = 0)", col = "firebrick", cex = 0.85, pos = 3)

plot(NULL, xlim = c(0, 1.08), ylim = c(0, 0.08), xlab = expression(E[W]),
     ylab = expression(Var[W]), main = "(E, Var) loci across rho values")
shown <- c(-1.5, -1, -0.5, 0, 0.5, 1, 1.5)
cols <- colorRampPalette(c("#3b528b", "grey60", "#fde725"))(length(shown))
for (k in seq_along(shown)) {
  j <- which.min(abs(rhos - shown[k])); beta_curve <- shown[k] == 0
  col <- if (beta_curve) "firebrick" else cols[k]
  lines(E_grid[, j], V_grid[, j], col = col, lwd = if (beta_curve) 2.5 else 1.4,
        lty = if (beta_curve) 1 else 2)
  text(E_grid[nr, j], V_grid[nr, j], sprintf("%+.1f", shown[k]), col = col, cex = 0.78, pos = 4)
}
legend("topright", c("Beta curve  (rho = 0)", "GBRM at other rho"), col = c("firebrick", "grey50"),
       lwd = c(2.5, 1.4), lty = c(1, 2), bty = "n", cex = 0.9)
invisible(dev.off())


# ---- 3. Figure 2: expected response curves (Section 3.2) ----------------------
t_grid <- seq(-6, 6, length.out = 401)
ratios <- c(0.3, 1, 3)                                   # e^rho

pdf("output/figure-2.pdf", width = 9, height = 6)
par(mfrow = c(2, 3), mar = c(3.6, 4, 2.2, 0.8), oma = c(1.4, 0, 1.6, 0), cex = 0.85,
    mgp = c(2.3, 0.6, 0))
for (tau in c(0, 1)) for (ratio in ratios) {
  rho   <- log(ratio)
  gbrm  <- vapply(t_grid, item_mean, numeric(1), rho = rho, tau = tau)
  shift <- if (ratio == 1) 0 else
    uniroot(function(t) item_mean(t, rho, tau) - 0.5, c(-8, 8))$root
  plot(t_grid, gbrm, type = "n", xlim = range(t_grid), ylim = c(0, 1),
       xlab = expression(theta[p] - delta[i]),
       ylab = expression(E*group("[", list(W[pi], "|", theta[p]), "]")),
       main = bquote(e^rho == .(ratio) * "," ~~ tau == .(tau) * "," ~~ "shift" ==
                       .(sprintf("%+.2f", shift))))
  polygon(c(t_grid, rev(t_grid)), c(plogis(t_grid), rev(gbrm)),
          col = adjustcolor("steelblue", 0.18), border = NA)
  abline(h = c(0, 0.5, 1), v = 0, col = "grey85", lty = 3)
  lines(t_grid, plogis(t_grid), col = "grey45", lty = 2, lwd = 1.4)
  if (ratio != 1) lines(t_grid, plogis(t_grid - shift), col = "grey15", lty = 3, lwd = 1.4)
  lines(t_grid, gbrm, col = "steelblue", lwd = 2.4)
  if (ratio == 3 && tau == 0)
    legend("topleft", c("GBRM", "BRM (logistic, unshifted)", "logistic at GBRM midpoint"),
           col = c("steelblue", "grey45", "grey15"), lty = 1:3, lwd = c(2.4, 1.4, 1.4),
           bty = "n", cex = 0.7, inset = c(0.02, 0.02))
}
mtext("GBRM expected response curves: the scale ratio e^rho varies across columns; tau (item dispersion) across rows",
      side = 3, outer = TRUE, cex = 0.95, font = 2)
mtext("Solid blue = GBRM. Dashed grey = unshifted logistic. Dotted dark = logistic at GBRM midpoint (shows residual non-shift deformation).",
      side = 1, outer = TRUE, cex = 0.72, line = 0.4)
invisible(dev.off())


# ---- 4. Figure 3: conditional variance (Section 3.3) --------------------------
cols <- c("firebrick", "black", "steelblue"); lwds <- c(2.2, 1.6, 2.2)
labels <- c(expression(e^rho == 0.3), expression(e^rho == 1), expression(e^rho == 3))
ylab <- expression(Var*group("[", list(W[pi], "|", theta[p]), "]"))

pdf("output/figure-3.pdf", width = 9, height = 6)
par(mfrow = c(2, 2), mar = c(4, 4.2, 2.4, 0.8), oma = c(0, 0, 1.6, 0), cex = 0.85,
    mgp = c(2.5, 0.7, 0))
for (tau in c(0, 1)) {
  v <- sapply(log(ratios), function(r) sapply(t_grid, item_var,  rho = r, tau = tau))
  m <- sapply(log(ratios), function(r) sapply(t_grid, item_mean, rho = r, tau = tau))
  ymax <- max(v)
  plot(NA, xlim = range(t_grid), ylim = c(0, 1.05 * ymax),
       xlab = expression(theta[p] - delta[i]), ylab = ylab,
       main = bquote("Var[W | " * theta * "] vs " * theta[p] - delta[i] * "      (" * tau == .(tau) * ")"))
  abline(h = seq(0, ymax, length.out = 6), col = "grey90", lty = 3); abline(v = 0, col = "grey85", lty = 3)
  for (k in 1:3) lines(t_grid, v[, k], col = cols[k], lwd = lwds[k])
  legend("topright", legend = labels, col = cols, lty = 1, lwd = lwds, bty = "n", cex = 0.85)
  plot(NA, xlim = c(0, 1), ylim = c(0, 1.05 * ymax),
       xlab = expression(E*group("[", list(W[pi], "|", theta[p]), "]")), ylab = ylab,
       main = bquote("Var[W | " * theta * "] vs E[W | " * theta * "]" * "      (" * tau == .(tau) * ")"))
  abline(h = seq(0, ymax, length.out = 6), col = "grey90", lty = 3); abline(v = 0.5, col = "grey85", lty = 3)
  for (k in 1:3) lines(m[, k], v[, k], col = cols[k], lwd = lwds[k])
  legend("topright", legend = labels, col = cols, lty = 1, lwd = lwds, bty = "n", cex = 0.85)
}
mtext("GBRM conditional variance: where the scale ratio shows", side = 3, outer = TRUE, cex = 0.95, font = 2)
invisible(dev.off())


# ---- 5. Figure 4: item information function (Section 3.4) ---------------------
# Closed form, as a function of t = theta - delta. It does not depend on rho.
iif <- function(t, tau) {
  a <- exp(t/2 + tau); b <- exp(-t/2 + tau)
  (a^2 * trigamma(a) + b^2 * trigamma(b) - (a - b)^2 * trigamma(a + b)) / 4
}
taus <- c(-0.5, 0, 0.5, 1, 1.5); t4 <- seq(-4, 4, length.out = 201)
cols <- colorRampPalette(c("#1b9e77", "#d95f02", "#7570b3"))(length(taus))
pdf("output/figure-4.pdf", width = 8, height = 4.6)
par(mar = c(4.2, 4.3, 2.4, 0.8), cex = 0.95, mgp = c(2.5, 0.7, 0))
plot(NA, xlim = range(t4), ylim = c(0, 1.05 * max(iif(0, taus))), xlab = expression(theta[p] - delta[i]),
     ylab = expression(I[i](theta[p])), main = "Item Information Function of the GBRM")
abline(h = 0, v = 0, col = "grey85", lty = 3)
for (k in seq_along(taus)) lines(t4, iif(t4, taus[k]), col = cols[k], lwd = 2)
legend("topright", legend = lapply(taus, function(x) bquote(tau == .(x))), col = cols, lty = 1, lwd = 2,
       bty = "n", cex = 0.85)
invisible(dev.off())


# ---- 6. Recovery simulation (Sections 5.1-5.4) --------------------------------
# results/simulation-items.rds: true values and estimates, one row per item and
#   replication (suffixes _g: GBRM, _b: BRM);
# results/simulation-replications.rds: likelihood ratio, and correlation and RMSE
#   of the EAP person estimates, one row per replication.
d <- readRDS("results/simulation-items.rds")
s <- readRDS("results/simulation-replications.rds")
regimes <- c("null", "mild", "strong")
d$rho_regime <- factor(d$rho_regime, regimes); s$rho_regime <- factor(s$rho_regime, regimes)
d$tau_regime <- factor(d$tau_regime, c("diffuse", "concentrated"))
d$e_delta_g <- d$delta_g - d$true_delta; d$e_delta_b <- d$delta_b - d$true_delta
d$e_tau_g   <- d$tau_g - d$true_tau;     d$e_tau_b   <- d$tau_b - d$true_tau
d$e_rho_g   <- d$rho_g - d$true_rho

title_("5.2 Bias / RMSE of the item parameters, P = 2000, I = 20")
errors <- c("e_delta_g", "e_delta_b", "e_tau_g", "e_tau_b", "e_rho_g")
bias_rmse <- function(x) sprintf("%+.3f/%.3f", mean(x), rms(x))
print(aggregate(d[d$P == 2000 & d$I == 20, errors], d[d$P == 2000 & d$I == 20, "rho_regime", drop = FALSE], bias_rmse))
by_cell <- function(x, ..., f = rms, digits = 3) print(round(tapply(x, list(...), f), digits))
x <- d[d$I == 20, ]
cat("\nRMSE of delta, I = 20, by P and regime: BRM, then GBRM\n")
by_cell(x$e_delta_b, x$P, x$rho_regime); by_cell(x$e_delta_g, x$P, x$rho_regime)
x <- d[d$rho_regime == "strong", ]
cat("\nBias of tau under the BRM, strong regime, by tau regime and I; as % inflation of exp(tau)\n")
by_cell(x$e_tau_b, x$tau_regime, x$I, f = mean)
by_cell(x$e_tau_b, x$tau_regime, x$I, f = function(e) 100 * (exp(mean(e)) - 1), digits = 1)
cat(sprintf("overall: %+.3f (%.1f%%)\n", mean(x$e_tau_b), 100 * (exp(mean(x$e_tau_b)) - 1)))
cat("\nRMSE of rho by P and regime, and by P and I\n")
by_cell(d$e_rho_g, d$P, d$rho_regime); by_cell(d$e_rho_g, d$P, d$I)
x <- d[d$P == 2000, ]; cat("\nRMSE of rho at P = 2000, by I and tau regime\n"); by_cell(x$e_rho_g, x$I, x$tau_regime)
x <- d[d$rho_regime != "null", ]
cat(sprintf("\nslope of the BRM error in delta on the true rho (mild and strong): %.3f\n",
            coef(lm(e_delta_b ~ true_rho, x))[2]))

title_("5.2 Price of the extra parameter: null regime (rho = 0)")
x <- d[d$rho_regime == "null", ]
print(do.call(rbind, lapply(split(x, x$P), function(z) data.frame(P = z$P[1],
  RMSE_delta_GBRM = round(rms(z$e_delta_g), 2), RMSE_delta_BRM = round(rms(z$e_delta_b), 2),
  RMSE_rho = round(rms(z$e_rho_g), 2), cor_errors = round(cor(z$e_delta_g, z$e_rho_g), 2)))), row.names = FALSE)

title_("5.3 Person parameters (EAP)")
cat("Correlation with the true values, by I\n")
print(round(aggregate(cbind(cor_gbrm, cor_brm) ~ I, s, mean), 3), row.names = FALSE)
cell <- aggregate(cbind(rmse_gbrm, rmse_brm) ~ P + I + rho_regime + tau_regime, s, mean)
cat(sprintf("largest difference in RMSE between the two models over the 72 cells: %.3f\n",
            max(abs(cell$rmse_gbrm - cell$rmse_brm))))
cat(sprintf("smallest correlation between the estimates of the two models: %.4f\n", min(s$cor_models)))

title_("5.4 Model selection (BIC penalty: log P)")
s$LRT <- s$lr > qchisq(.95, s$I); s$AIC <- s$lr > 2 * s$I; s$BIC <- s$lr > s$I * log(s$P)
cat("Type I error rates in the null regime, by I and tau regime\n")
x <- s[s$rho_regime == "null", ]
print(aggregate(cbind(LRT, AIC, BIC) ~ I + tau_regime, x, function(z) round(mean(z), 2)), row.names = FALSE)
cat(sprintf("overall: LRT %.3f, AIC %.3f, BIC %.3f\n", mean(x$LRT), mean(x$AIC), mean(x$BIC)))
cat("\nFalse-negative rates by P and regime\n")
x <- s[s$rho_regime != "null", ]
print(aggregate(cbind(LRT, AIC, BIC) ~ P + rho_regime, x, function(z) round(1 - mean(z), 2)), row.names = FALSE)
for (r in c("mild", "strong")) { z <- x[x$rho_regime == r, ]
  cat(sprintf("\n%s: false negatives LRT %.1f%%, AIC %.1f%%, BIC %.1f%%; BIC by I and P:\n", r,
              100 * mean(!z$LRT), 100 * mean(!z$AIC), 100 * mean(!z$BIC)))
  by_cell(!z$BIC, z$I, z$P, f = mean, digits = 2) }

title_("5.6 Item locations when the LRT misses mild heterogeneity (P = 200)")
local({
  x <- merge(d[d$rho_regime == "mild" & d$P == 200, ],
             s[s$rho_regime == "mild" & s$P == 200, c("I", "tau_regime", "rep", "LRT")])
  x <- x[!x$LRT, ]
  cat(sprintf("RMSE of delta where equal scales are not rejected: BRM %.2f, GBRM %.2f\n",
              rms(x$e_delta_b), rms(x$e_delta_g)))
})

# Figure 5: offset of the BRM item locations
strong <- d[d$rho_regime == "strong", ]; strong$offset <- strong$delta_b - strong$delta_g
levels_ <- sort(unique(strong$true_rho))
offset_lab <- expression(hat(delta)[i]^BRM - hat(delta)[i]^GBRM)
pdf("output/figure-5.pdf", width = 9, height = 4.4)
par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2.4, 0.8), oma = c(0, 0, 1.4, 0), cex = 0.9, mgp = c(2.4, 0.7, 0))
cols <- c("200" = "#1b9e77", "500" = "#7570b3", "1000" = "#d95f02", "2000" = "#e7298a")
plot(NULL, xlim = c(-1.4, 1.4), ylim = quantile(strong$offset, c(0.001, 0.999)),
     xlab = expression(true ~ rho[i]), ylab = offset_lab, main = "Per-item BRM bias on item difficulty")
abline(h = 0, v = 0, col = "grey75", lty = 3)
set.seed(1)                                              # horizontal jitter only
for (P in names(cols)) { z <- strong[strong$P == P, ]
  points(jitter(z$true_rho, factor = 0.4), z$offset, col = adjustcolor(cols[P], 0.35), pch = 16, cex = 0.45) }
means <- tapply(strong$offset, strong$true_rho, mean)
lines(levels_, means, lwd = 2.2); points(levels_, means, pch = 19, cex = 1.4)
legend("topleft", c(paste("P =", names(cols)), "mean per group"), col = c(cols, "black"),
       pch = c(16, 16, 16, 16, 19), lwd = c(NA, NA, NA, NA, 2.2), lty = c(NA, NA, NA, NA, 1), bty = "n", cex = 0.78)
boxplot(offset ~ true_rho, data = strong, outline = FALSE, names = sprintf("%+.2f", levels_),
        xlab = expression(true ~ rho[i]), ylab = offset_lab, col = adjustcolor("steelblue", 0.25),
        border = "steelblue", lwd = 1.6, main = "Distribution of per-item BRM bias")
abline(h = 0, col = "grey75", lty = 3)
mtext(sprintf("BRM-vs-GBRM item-difficulty offset under strong scale heterogeneity (pooled across I, P, tau-regime; n = %s item-replications)",
              format(nrow(strong), big.mark = ",")), side = 3, outer = TRUE, cex = 0.85, font = 2)
invisible(dev.off())

# Supplementary tables (Appendix C), as LaTeX
supp_table <- function(symbol, name, model, error) {
  entry <- function(P, I, r, t) { e <- d[[error]][d$P == P & d$I == I & d$rho_regime == r & d$tau_regime == t]
    sprintf("$%+.3f$/$%.3f$", mean(e), rms(e)) }
  L <- c("\\begin{table}[!htbp]", "\\centering",
    sprintf(paste0("\\caption{Bias / RMSE of $%s$ under %s, full grid. Entries are signed bias (across items and ",
                   "replications) and root mean squared error. The $\\rho$-regime / $\\tau$-regime header gives the ",
                   "data generating condition.}"), symbol, model),
    sprintf("\\label{tab:supp-%s-%s}", name, tolower(model)), "\\small", "\\setlength{\\tabcolsep}{3pt}",
    "\\begin{tabular}{rr|cc|cc|cc}", "\\hline",
    " & & \\multicolumn{2}{c|}{$\\rho$=null} & \\multicolumn{2}{c|}{$\\rho$=mild} & \\multicolumn{2}{c}{$\\rho$=strong} \\\\",
    "$I$ & $P$ & diff & conc & diff & conc & diff & conc \\\\", "\\hline")
  for (I in c(10, 20, 30)) {
    for (P in c(200, 500, 1000, 2000))
      L <- c(L, paste(paste(c(I, P, sapply(regimes, function(r) c(entry(P, I, r, "diffuse"), entry(P, I, r, "concentrated")))),
                            collapse = " & "), "\\\\"))
    if (I < 30) L <- c(L, "\\hline")
  }
  c(L, "\\hline", "\\end{tabular}", "\\end{table}")
}
writeLines(c(supp_table("\\delta_{i}", "deltai", "GBRM", "e_delta_g"), supp_table("\\delta_{i}", "deltai", "BRM", "e_delta_b"),
             supp_table("\\tau_{i}", "taui", "GBRM", "e_tau_g"), supp_table("\\tau_{i}", "taui", "BRM", "e_tau_b"),
             supp_table("\\rho_{i}", "rhoi", "GBRM", "e_rho_g")), "output/supplementary-tables.tex")


# ---- 7. Simulation of differential item functioning (Section 5.5) -------------
# Likelihood ratios for the studied items (4, 9) and two invariant controls.
title_("5.5 DIF simulation: rejection rates at the 5% level")
x <- readRDS("results/dif-simulation.rds")
x$items <- ifelse(x$item %in% c(4, 9), "studied", "control")
x$scen <- factor(x$scen, c("null", "scale", "location"))
c1 <- qchisq(.95, 1); c2 <- qchisq(.95, 2)
print(do.call(rbind, lapply(split(x, list(x$n, x$scen, x$items)), function(z) data.frame(
  items = z$items[1], scenario = z$scen[1], n = z$n[1], BRM_delta = mean(z$B_delta > c1),
  GBRM_delta = mean(z$G_delta > c1), GBRM_rho = mean(z$G_rho > c1), GBRM_both = mean(z$G_both > c2),
  delta_given_rho = mean(z$G_delta_given_rho > c1), rho_given_delta = mean(z$G_rho_given_delta > c1)))),
  row.names = FALSE, digits = 2)
cat("\nStudied items detected by the joint test: attribution by the conditional tests, and by AIC\n")
z <- x[x$items == "studied" & x$scen != "null" & x$G_both > c2, ]
r <- z$G_rho_given_delta > c1; l <- z$G_delta_given_rho > c1
z$scale_ratio <- r & !l; z$location <- l & !r; z$both <- r & l; z$undecided <- !r & !l
z$AIC_scale_ratio <- z$G_rho > z$G_delta; z$scen <- droplevels(z$scen)
print(aggregate(cbind(scale_ratio, location, both, undecided, AIC_scale_ratio) ~ n + scen, z,
                function(v) round(mean(v), 2)), row.names = FALSE)


# ---- 8. Data of the application (Section 6.1) ---------------------------------
sav <- "data/vas_likert_internet_data.sav"
if (!file.exists(sav)) {
  dir.create("data", showWarnings = FALSE)
  download.file("https://osf.io/download/vr3wh/", sav, mode = "wb")
}
if (tools::md5sum(sav) != "423b5a27ec3ea5efe647cb1e2d337080")
  warning(sav, " is not the file used in the paper (or the download failed)", immediate. = TRUE)
raw <- suppressWarnings(foreign::read.spss(sav, to.data.frame = TRUE, use.value.labels = FALSE))
# VAS scores run from 1 to 101; items marked R are reverse-coded
scores_of <- function(items) (sapply(raw[items], as.numeric) - 1) / 100
cons <- paste0("VA_Gew_", c("01", "02", "03R", "04", "05", "06R", "07", "08", "09R", "10", "11R", "12"))
labs <- sub("VA_Gew_", "", cons)
W_all <- scores_of(cons); colnames(W_all) <- paste0("G", labs)
answered <- rowSums(!is.na(W_all)) > 0
W <- W_all[answered, ]; I <- ncol(W)
title_("6.1 Conscientiousness data")
cat(sprintf("P = %d, I = %d; missing cells %.1f%%; responses at 0: %.2f%%, at 1: %.2f%%\n", nrow(W), I,
            100 * mean(is.na(W)), 100 * mean(W == 0, na.rm = TRUE), 100 * mean(W == 1, na.rm = TRUE)))


# ---- 9. Model comparison (Section 6.2) ----------------------------------------
# Marginal maximum likelihood, latent standard deviation estimated. The models
# without inflation move exact 0 and 1 responses inside the interval (clip), so
# compare BRM with GBRM and I-BRM with I-GBRM only.
fit_one <- function(W, scale.ratio, boundary, ...)
  brm(W, scale.ratio = scale.ratio, boundary = boundary, priors = "none", K = 81, em.tmax = 600,
      verbose = FALSE, latent.sd = "free", ...)
models <- list(BRM = list(FALSE, "none"), GBRM = list(TRUE, "none"),
               IBRM = list(FALSE, "constant"), IGBRM = list(TRUE, "constant"))
fits <- parallel::mclapply(models, function(m) fit_one(W, m[[1]], m[[2]], clip = 1e-3), mc.cores = min(CORES, 4L))
M <- lapply(fits, `[[`, "fit")                           # the estimation objects
title_("6.2 Model comparison")
print(data.frame(logLik = sapply(fits, logLik), k = sapply(fits, function(f) attr(logLik(f), "df")),
                 sigma = sapply(M, function(m) m$group.sigma[1]), AIC = sapply(fits, AIC), BIC = sapply(fits, BIC)),
      digits = 7)
lr_test <- function(a, b, df) { lr <- 2 * (a - b)
  sprintf("LR = %.2f on %d df, p = %.2g", lr, df, pchisq(lr, df, lower.tail = FALSE)) }
cat("\nrho = 0, without inflation:", lr_test(logLik(fits$GBRM), logLik(fits$BRM), I),
    "\nrho = 0, with inflation:   ", lr_test(logLik(fits$IGBRM), logLik(fits$IBRM), I), "\n")


# ---- 10. Item estimates (Sections 6.3 and 6.4), Figure 6 ----------------------
m <- M$IGBRM; rho <- m$rho
denom <- 1 + exp(m$g0) + exp(m$g1)                       # multinomial logit of the boundary masses
pi0 <- round(exp(m$g0) / denom, 3); pi1 <- round(exp(m$g1) / denom, 3)
title_("6.3 I-GBRM item estimates")
print(data.frame(item = labs, delta = m$delta, tau = m$tau, rho = rho, se_rho = m$SE()[, "rho"], ratio = exp(rho),
                 pi0 = pi0, pi1 = pi1, observed_0 = colMeans(W == 0, na.rm = TRUE),
                 observed_1 = colMeans(W == 1, na.rm = TRUE)), row.names = FALSE, digits = 3)
f6 <- lm(rho ~ pi1)
cat(sprintf("\nrho: mean %.2f, from %.2f to %.2f; on the ceiling mass: slope %.2f, r = %.2f\n",
            mean(rho), min(rho), max(rho), coef(f6)[2], cor(pi1, rho)))
pdf("output/figure-6.pdf", width = 7.5, height = 5.2)
par(mar = c(4.4, 4.4, 2.4, 0.8), cex = 0.95, mgp = c(2.5, 0.7, 0))
plot(pi1, rho, xlim = c(0, max(pi1) * 1.1), ylim = range(rho) + c(-0.2, 0.2), pch = 19, col = "steelblue", cex = 1.3,
     xlab = expression(hat(pi)["1,i"]~~"(ceiling probability)"), ylab = expression(hat(rho)[i]~~"(scale-ratio parameter)"),
     main = "Ceiling mass and scale-ratio parameter across items")
abline(h = 0, col = "grey75", lty = 3); abline(f6, col = "firebrick", lty = 2, lwd = 1.4)
text(pi1, rho, labs, pos = 3, cex = 0.8, offset = 0.5, col = "grey25")
legend("bottomleft", sprintf("OLS slope: %+.2f  (r = %+.2f)", coef(f6)[2], cor(pi1, rho)), bty = "n", cex = 0.85,
       text.col = "firebrick")
invisible(dev.off())

title_("6.4 Scale ratio on the three VAS scales")
scales <- list(Conscientiousness = cons,
               `Excitement Seeking` = paste0("VA_Erl_", c("01", "02R", "03", "04R", "05", "06", "07", "08")),
               Narcissism = sprintf("VA_Nar_%02d", 1:6))
three <- parallel::mclapply(scales, function(v) {
  X <- scores_of(v); X <- X[rowSums(!is.na(X)) > 0, ]
  g <- fit_one(X, TRUE, "constant"); b <- fit_one(X, FALSE, "constant")
  list(lr = lr_test(logLik(g), logLik(b), length(v)),
       items = data.frame(item = v, rho = g$fit$rho, se = g$fit$SE()[, "rho"], p0 = colMeans(X == 0, na.rm = TRUE),
                          p1 = colMeans(X == 1, na.rm = TRUE)))
}, mc.cores = min(CORES, 3L))
for (n in names(three)) { cat("\n", n, ": rho = 0, ", three[[n]]$lr, "\n", sep = "")
  print(three[[n]]$items, row.names = FALSE, digits = 2) }
x <- do.call(rbind, lapply(three, `[[`, "items"))
cat(sprintf("\ncorrelation of rho with the difference in boundary proportions (1 minus 0), %d items: %.2f\n",
            nrow(x), cor(x$rho, x$p1 - x$p0)))

title_("6.4 Equality of the scale ratios across groups")
sex <- as.numeric(raw$Geschlecht); age <- as.numeric(raw$Alter)
groups <- list(gender = ifelse(sex == 1, "women", ifelse(sex == 2, "men", NA)), age = ifelse(age <= 25, "young", "older"))
jobs <- expand.grid(group = names(groups), free = c(FALSE, TRUE), stringsAsFactors = FALSE)
res <- parallel::mclapply(seq_len(nrow(jobs)), function(k) {
  g <- groups[[jobs$group[k]]]; keep <- answered & !is.na(g)
  free <- c("g0", "g1", if (jobs$free[k]) "rho")
  betairt(W_all[keep, ], model = "GBRM", boundary = "constant", priors = "none", K = 81, em.tmax = 400, verbose = FALSE,
          latent.sd = "free", group = factor(g[keep]),
          group.free = setNames(rep(list(free), I), colnames(W_all)))$fit
}, mc.cores = min(CORES, 4L))
for (g in names(groups)) {
  m0 <- res[[which(jobs$group == g & !jobs$free)]]; m1 <- res[[which(jobs$group == g & jobs$free)]]
  r <- matrix(m1$rho, ncol = 2, byrow = TRUE)
  cat(sprintf("%-6s: %s; correlation of the two profiles %.2f; latent mean of the second group %.2f, SDs %.2f and %.2f\n",
              g, lr_test(m1$marginalLogLik, m0$marginalLogLik, I), cor(r[, 1], r[, 2]), m0$group.mu[2],
              m0$group.sigma[1], m0$group.sigma[2]))
}


# ---- 11. Consequence for the item locations (Section 6.5), Figure 7 -----------
dg <- M$IGBRM$delta; db <- M$IBRM$delta; off <- db - dg
f7 <- lm(off ~ rho)
title_("6.5 Offset of the I-BRM item locations")
cat(sprintf("offset on rho: intercept %+.2f, slope %+.2f, r = %+.2f; largest offset %+.2f (item %s)\n", coef(f7)[1],
            coef(f7)[2], cor(rho, off), off[which.max(abs(off))], labs[which.max(abs(off))]))
cat(sprintf("mean difference in tau, I-BRM minus I-GBRM: %+.3f\n", mean(M$IBRM$tau - M$IGBRM$tau)))
pdf("output/figure-7.pdf", width = 9.4, height = 4.8)
par(mfrow = c(1, 2), mar = c(4.2, 4.3, 2.4, 0.8), cex = 0.95, mgp = c(2.5, 0.7, 0))
lim <- range(c(db, dg)) + c(0, 0.25)
plot(dg, db, xlim = lim, ylim = lim, xlab = expression(hat(delta)[i]~~"(I-GBRM)"), ylab = expression(hat(delta)[i]~~"(I-BRM)"),
     main = "Item locations: I-BRM vs I-GBRM", pch = 19, col = "steelblue", cex = 1.2)
abline(0, 1, col = "grey50", lty = 2); text(dg, db, labs, pos = 4, cex = 0.78, offset = 0.4, col = "grey25")
plot(rho, off, xlim = range(rho) + c(-0.15, 0.15), xlab = expression(hat(rho)[i]~~"(scale-ratio parameter, I-GBRM)"),
     ylab = expression(hat(delta)[i]^"I-BRM" - hat(delta)[i]^"I-GBRM"), main = "Location offset vs scale-ratio parameter",
     pch = 19, col = "steelblue", cex = 1.2)
abline(h = 0, v = 0, col = "grey75", lty = 3); abline(f7, col = "firebrick", lty = 2, lwd = 1.4)
text(rho, off, labs, pos = 4, cex = 0.78, offset = 0.4, col = "grey25")
legend("topleft", sprintf("OLS:  intercept %+.2f,  slope %+.2f,  r = %+.2f", coef(f7)[1], coef(f7)[2], cor(rho, off)),
       bty = "n", cex = 0.85, text.col = "firebrick")
invisible(dev.off())


# ---- 12. Differences between age groups (Section 6.6) -------------------------
# Likelihood-ratio tests item by item, the other items anchoring; the boundary
# masses of the tested item are free in both groups.
keep <- answered & !is.na(age)
grp <- factor(groups$age[keep], levels = c("young", "older")); masses <- c("g0", "g1")
dif <- function(parameters, model = "GBRM", items = colnames(W_all))
  dif_test(W_all[keep, ], grp, items = items, parameters = parameters, given = masses, model = model,
           boundary = "constant", priors = "none", K = 81, em.tmax = 400, latent.sd = "free", mc.cores = CORES)
title_("6.6 Age groups: items flagged by each test (Holm, 12 items)")
cat("n =", paste(levels(grp), table(grp), collapse = ", "), "\n")
single <- list(`I-BRM: delta` = dif("delta", "BRM"), `I-GBRM: delta` = dif("delta"),
               `I-GBRM: tau` = dif("tau"), `I-GBRM: rho` = dif("rho"))
for (n in names(single))
  cat(sprintf("%-14s %s\n", n, paste(single[[n]]$item[p.adjust(single[[n]]$p, "holm") < .05], collapse = " ")))
cat("\nEstimates of rho by group, items 06R and 07\n")
x <- single[["I-GBRM: rho"]]; print(x[x$item %in% c("G06R", "G07"), c("item", "rho.young", "rho.older")], row.names = FALSE, digits = 2)

title_("6.6 Items 06R and 07: AIC against the invariant item")
sets <- list(delta = "delta", rho = "rho", `delta + tau` = c("delta", "tau"), `rho + tau` = c("rho", "tau"),
             `delta + rho` = c("delta", "rho"), `delta + tau + rho` = c("delta", "tau", "rho"))
LR <- t(sapply(sets, function(p) dif(p, items = c("G06R", "G07"))$LR)); colnames(LR) <- c("06R", "07")
print(round(2 * lengths(sets) - LR, 1))
cat("\nConditional likelihood ratios (1 df)\n")
print(round(rbind(`delta given rho` = LR["delta + rho", ] - LR["rho", ],
                  `rho given delta` = LR["delta + rho", ] - LR["delta", ]), 1))


# ---- 13. Person estimates (Section 6.7), Figure 8 -----------------------------
eap_i <- M$IGBRM$eap_theta; eap_b <- M$BRM$eap_theta
title_("6.7 EAP person estimates")
cat(sprintf("I-GBRM: mean %+.3f, SD %.3f; correlation with the BRM %.2f\n", mean(eap_i), sd(eap_i), cor(eap_b, eap_i)))
pdf("output/figure-8.pdf", width = 9, height = 4.6)
par(mfrow = c(1, 2), mar = c(4.2, 4.3, 2.4, 0.8), cex = 0.95, mgp = c(2.5, 0.7, 0))
hist(eap_i, breaks = 30, col = "steelblue", border = "white", xlab = expression(hat(theta)[p]^EAP~~"(I-GBRM)"),
     main = "Distribution of EAP person estimates")
abline(v = 0, col = "grey60", lty = 3); abline(v = mean(eap_i), col = "firebrick", lty = 2, lwd = 1.4)
legend("topright", c(sprintf("mean = %+.3f", mean(eap_i)), sprintf("sd   = %.3f", sd(eap_i))), bty = "n", cex = 0.85)
plot(eap_b, eap_i, xlab = expression(hat(theta)^EAP~~"(BRM)"), ylab = expression(hat(theta)^EAP~~"(I-GBRM)"),
     main = sprintf("BRM vs I-GBRM estimates (r = %.2f)", cor(eap_b, eap_i)), pch = 16,
     col = adjustcolor("steelblue", 0.35), cex = 0.6)
abline(0, 1, col = "grey50", lty = 2, lwd = 1.2)
invisible(dev.off())

cat("\n"); print(sessionInfo())
