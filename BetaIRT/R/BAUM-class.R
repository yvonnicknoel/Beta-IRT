#===========================================================================
# BAUM -- Beta Asymmetric Unfolding Model for continuous bounded responses.
#
# Self-contained R6 implementation accompanying the article.  Each response is
# X ~ Beta(m, n) on [0,1], with
#     m(D) = w * exp(alpha*D + gamma*eta)          (acceptance; lambda=gamma*eta)
#     n(D) = w * (1 + exp(beta*D))^(gamma/beta)     (inhibition)
#     w(D) = exp(-v*D + tau)                         (variance weighting)
#     D    = theta - delta
# and a two-sided zero-and-one-inflated (ZOIB) boundary submodel for the exact
# 0/1 responses.  Item parameters: delta, eta, tau, alpha, beta, gamma, v,
# omega, phi (with alpha=beta=1 in the reported analyses).
#
# BOUNDARY SUBMODEL (self$boundary)
#   "twosided"  The boundary model of the paper: four ordered thresholds
#               t = (-kappa, -omega, +omega, +kappa) around D = 0, with
#               kappa = omega + phi.  With s_k = plogis(t_k - D):
#                   P(X=0)   = s1 + (1 - s4)
#                   P(X=1)   = s3 - s2
#                   P(0<X<1) = (s2 - s1) + (s4 - s3)
#               ANALYTIC item gradient (itemGradient).
#   "none"      No boundary submodel: exact 0/1 are replaced by clip / 1-clip
#               (default 1e-08) and the likelihood is a plain Beta.  Used by the
#               plain-Beta comparators in the model-comparison ladder.  NB the
#               likelihood is then NOT AIC/BIC-comparable with the boundary
#               models, since clipping moves the datum; the numerical gradient
#               (.numGrad12) is used.
#
# NOTES
#  1. gamma is passed explicitly into the boundary (no hidden global state).
#  2. itemGradient() is the analytic gradient for "twosided"; "none" uses the
#     numerical gradient (.numGrad12).
#  3. Predict()/Fitted() are analytic for "twosided" and "none".
#  4. Missing data: NA responses are allowed.  The constructor records the
#     observed-cell mask in private$obs and fills NAs with 0.5 (a neutral
#     placeholder); every likelihood, gradient, fit-statistic and plotting path
#     restricts to observed cells via that mask, so NAs never enter a result.
#     The DGP (Simulate) stores the truth in $true.par, not in $delta/$theta.
#===========================================================================

# Boundary probabilities.  "twosided": four ordered thresholds
# (-kappa, -omega, +omega, +kappa) around D=0, kappa = omega + phi.  "none":
# boundary component disabled (all mass interior), used by the plain-Beta
# comparators, whose data are pre-clipped so no exact 0/1 remain.
.bndProbs <- function(model, D, omega, phi, gam, g0 = 0, g1 = 0) {
  if (model == "constant") {
    # theta-independent zero/one inflation (Molenaar, Curi & Bazan 2022; the
    # I-GBRM of the Generalized Beta Response Model paper): the three response
    # categories {0, interior, 1} follow a multinomial logit with no predictor,
    #   pi_0 = e^g0 / (1 + e^g0 + e^g1),  pi_1 = e^g1 / (1 + e^g0 + e^g1),
    # so the masses are constant in theta.  Contrast "twosided", whose masses
    # are driven by the person-item distance through four ordered thresholds.
    mx <- pmax(g0, g1, 0)
    ld <- mx + log(exp(-mx) + exp(g0 - mx) + exp(g1 - mx))
    one <- if (is.matrix(D)) array(1, dim(D)) else rep(1, length(D))
    return(list(P0 = one * exp(g0 - ld), P1 = one * exp(g1 - ld),
                Pmid = one * exp(-ld)))
  }
  if (model == "none") {
    one <- if (is.matrix(D)) array(1, dim(D)) else rep(1, length(D))
    return(list(P0 = one * 1e-300, P1 = one * 1e-300, Pmid = one))
  }
  kappa <- omega + phi
  s1 <- plogis(-kappa - D);  s2 <- plogis(-omega - D)
  s3 <- plogis( omega - D);  s4 <- plogis( kappa - D)
  list(P0 = pmax(s1 + 1 - s4, 1e-300), P1 = pmax(s3 - s2, 1e-300),
       Pmid = pmax((s2 - s1) + (s4 - s3), 1e-300))
}

# Gauss hypergeometric 2F1(a,b;c;z) for c > b > 0, z < 1: power series, with the
# Pfaff transformation for z <= -1 where the direct series diverges.  Vectorised
# over b, c and z.  Used only for the GBRM conditional moments (Predict/Fitted);
# the likelihood itself is elementary and never calls this.
.hyp2F1 <- function(a, b, cc, z, tol = 1e-12, kmax = 2000L) {
  n <- max(length(a), length(b), length(cc), length(z))
  a <- rep_len(a, n); b <- rep_len(b, n); cc <- rep_len(cc, n); z <- rep_len(z, n)
  pf <- is.finite(z) & z <= -1
  aa <- a; bb <- b; zz <- z; fac <- rep_len(1, n)
  if (any(pf)) {
    zz[pf] <- z[pf] / (z[pf] - 1); bb[pf] <- cc[pf] - b[pf]
    fac[pf] <- (1 - z[pf])^(-a[pf])
  }
  Tk <- rep_len(1, n); s <- rep_len(1, n)
  for (k in seq_len(kmax)) {
    Tk <- Tk * zz * (aa + k - 1) * (bb + k - 1) / ((cc + k - 1) * k)
    s_new <- s + Tk
    done <- all(abs(s_new - s) < tol * pmax(1, abs(s_new)), na.rm = TRUE)
    s <- s_new
    if (done) break
  }
  out <- fac * s
  out[!is.finite(out)] <- NA_real_
  out
}

# GBRM (Libby-Novick) interior log-density.  rho is the log scale-ratio:
# lambda = exp(rho), and rho = 0 gives the Beta exactly.
#   log f = m rho - lbeta(m,n) + (m-1) log x + (n-1) log(1-x) - (m+n) log u,
#   u = 1 - (1 - lambda) x.
.gbetaLogDens <- function(x, m, n, rho) {
  if (rho == 0) return(dbeta(x, m, n, log = TRUE))
  u <- 1 - (1 - exp(rho)) * x
  m * rho - lbeta(m, n) + (m - 1) * log(x) + (n - 1) * log1p(-x) - (m + n) * log(u)
}

.PN12 <- c("delta","eta","tau","alpha","beta","gamma","v","omega","phi","rho","g0","g1")
# Forward-difference gradient.  optim(gr=NULL) is NOT usable here: L-BFGS-B
# errors on any coordinate pinned by lower==upper, and the tryCatch around optim
# swallows the error and returns the parameters UNCHANGED -- a frozen fit that
# looks converged (this produced ell=-19221 with gamma stuck at 2.00).
# `free` names the coordinates to difference.  The default .PN9 is the original
# nine-parameter block, swept exactly as before -- including coordinates pinned
# by lower == upper, because L-BFGS-B's projected-gradient convergence test uses
# those entries, so dropping them changes the fit.  The GBRM/inflation
# parameters are appended by the caller only when they are free: probing rho at
# +1e-5 would otherwise switch the interior density from the Beta branch to the
# Libby-Novick form and perturb a coordinate that cannot move.  Keeping the
# default at .PN9 is what makes pre-0.3.0 fits reproduce bit for bit.
.PN9 <- .PN12[1:9]
.numGrad12 <- function(params, fn, item, use.posterior, free = .PN9) {
  params <- as.numeric(params); names(params) <- .PN12
  g <- setNames(numeric(length(.PN12)), .PN12)
  if (!length(free)) return(g)
  f0 <- fn(params, item, use.posterior)
  for (nm in free) {
    h <- 1e-5 * max(1, abs(params[[nm]]))
    pp <- params; pp[[nm]] <- pp[[nm]] + h
    g[[nm]] <- (fn(pp, item, use.posterior) - f0) / h
  }
  g[!is.finite(g)] <- 0
  g
}

# Classical BAUM with eta reparameterization - Two-sided threshold ZOIB boundary handling
#
# X ~ Beta(m, n) with:
#   m(D) = w * exp(alpha*D + gamma*eta)            - acceptance (lambda = gamma*eta)
#   n(D) = w * (1 + exp(beta*D))^(gamma/beta)      - inhibition
#   w(D) = exp(-v*D + tau)
#   D = theta - delta
#
# c6: Two-sided threshold ZOIB boundary model (GUM-like structure).
#     Unlike c5 (which uses L = logit(mu) as a single unimodal predictor),
#     c6 places four ordered thresholds symmetrically around D = 0:
#
#       tau_1 = -(omega + phi)     tau_2 = -omega
#       tau_3 =  omega             tau_4 =  omega + phi
#
#     where omega > 0 is the "peak half-width" (P(X=1) zone) and
#     phi > 0 is the "boundary margin" (interior-to-disagreement transition).
#     kappa = omega + phi is the total half-width.
#
#     The boundary probabilities follow a GUM-like 5-region structure on D:
#
#       Region 1: D << 0        -> X = 0  (disagree from below)
#       Region 2: D near -omega -> 0 < X < 1  (interior, approaching)
#       Region 3: D near 0      -> X = 1  (peak agreement)
#       Region 4: D near +omega -> 0 < X < 1  (interior, receding)
#       Region 5: D >> 0        -> X = 0  (disagree from above)
#
#     With cumulative logistic thresholds s_k = plogis(tau_k - D):
#
#       P(X = 0)     = s1 + (1 - s4)
#       P(X = 1)     = s3 - s2
#       P(0 < X < 1) = (s2 - s1) + (s4 - s3)
#       k(x|theta)   = P(0<X<1) * f(x|m,n)  for interior
#
#     Key advantage over c5: The ZOIB score for theta has OPPOSITE SIGNS
#     on each side of the item, providing directional information for
#     boundary observations.  This resolves the identification problem
#     where extreme-right persons were pulled left by symmetric P(X=0).
#
#     Only delta, omega, phi receive ZOIB gradient contributions.
#     Shape parameters (eta, tau, alpha, beta, gamma, v) are ZOIB-decoupled:
#     boundary observations contribute nothing to their gradients.
#
# Estimated parameters: delta, eta, tau, alpha, beta, gamma, v, omega, phi
# Stage 1: fix alpha=1, beta=1, gamma=2, v=1 -> estimate (delta, eta, tau, omega, phi)
# Stage 2: free gamma, v  -> 7 params
# Stage 3 (optional): free alpha, beta -> 9 params




#' The BAUM estimation engine (R6 class)
#'
#' R6 class implementing the Beta Asymmetric Unfolding Model and its nested
#' special cases (BRM, BUM). Most users should call [betairt()], [brm()],
#' [bum()] or [baum()], which construct and fit this object and return it
#' inside a `"betairt"` wrapper with S3 methods. The class is exported for
#' direct use: `M <- BAUM$new(data = X); M$Estimate(stage = 2)`; then
#' `M$Summary()`, `M$Predict(theta)`, `M$Fitted()`, `M$Plot()`, `M$Aic()`,
#' `M$Bic()`, `M$SE()`, `M$SEtheta()`. With `data = NULL` the constructor
#' simulates responses from the model (`N`, `p`, and true item parameters
#' passed through `...`), which is how the parameter-recovery study is run.
#'
#' @docType class
#' @format An [R6::R6Class] generator object.
#' @references
#' Noel, Y. (in press). A Generalized Beta Response Model for Continuous Item
#' Responses with Heterogeneous Acceptance and Refusal Scales. *Psychometrika*.
#'
#' Noel, Y. (2014). A beta unfolding model for continuous bounded responses.
#' *Psychometrika, 79*(4), 647--674. \doi{10.1007/s11336-013-9361-1}
#'
#' Noel, Y., & Dauvier, B. (2007). A beta item response model for continuous
#' bounded responses. *Applied Psychological Measurement, 31*, 47--73.
#' \doi{10.1177/0146621605287691}
#' @export
BAUM = R6::R6Class("BAUM",
  public = list(

    N = NULL, p = NULL, x = NULL,

    # Item parameters (vectors of length p)
    delta = NULL, eta = NULL, tau = NULL,
    alpha = NULL, beta = NULL, gamma = NULL, v = NULL,
    omega = NULL, phi = NULL, rho = NULL, g0 = NULL, g1 = NULL,

    # Boundary submodel; see the registry at the top of this file.
    boundary = "twosided",

    # Replacement used when boundary = "none" (BUM.R convention).
    clip = 1e-08,
    # Lower box bound on the boundary threshold omega (all three optimisers).
    # 0.1 is the value of every reported fit; S668-OMEGABOUND.R lowers it.
    omega.lb = 0.1,
    # Speed settings (results identical up to floating-point path effects):
    #   mstep.maxit  L-BFGS-B iterations per item and EM cycle (generalised EM
    #                if small); mc.cores > 1 updates the items in parallel
    #                (forked processes, not available on Windows);
    #   accelerate   SQUAREM extrapolation of the EM map (Varadhan & Roland, 2008).
    mstep.maxit = 20, mc.cores = 1, accelerate = FALSE,
    # Progress display: "inplace" (default) rewrites one line per cycle,
    # "lines" prints one line per cycle (consoles that drop the carriage
    # return, and log files), "auto" uses "inplace" only on an interactive
    # terminal outside Emacs/RStudio.  Non-interactive sessions (Rscript, logs)
    # get "lines" unless "inplace" is set explicitly on the object.
    progress = "inplace",

    # NB: v is NOT constrained relative to alpha.  Because w = exp(-v*D + tau)
    # multiplies BOTH m and n, it cancels from the mean E[X] = m/(m+n) (see the
    # identifiability appendix): v shapes the conditional variance only, and
    # v > alpha is a legitimate regime -- the classical BUM is exactly v = alpha,
    # and items with v > 1 occur in applications.

    # Person parameters
    K = 81, theta = NULL, eap_theta = NULL, theta.k = NULL, pi.k = NULL,

    # Priors
    # Weakly-informative (diffuse) priors, as recommended and reported in the
    # paper.  Deliberately wide so they regularize without pulling estimates
    # toward the centre; in particular the log-normal on gamma has sdlog = 2 so
    # it does NOT shrink the asymmetry (a tight sdlog = 0.3 was shown to do so).
    prior.delta  = list(mean = 0, sd = 5),
    prior.eta    = list(mean = 1, sd = 3),
    prior.tau    = list(mean = -1.5, sd = 3),
    prior.alpha  = list(mean = 1, sd = 1),   # only used when alpha/beta freed (Stage 3)
    prior.beta   = list(mean = 1, sd = 1),
    prior.gamma  = list(meanlog = log(2), sdlog = 2.0),
    prior.v      = list(mean = 1, sd = 2),
    prior.omega  = list(mean = 0.5, sd = 5),
    prior.phi    = list(mean = 5, sd = 20),
    prior.rho    = list(mean = 0, sd = 3),
    prior.g0     = list(mean = -3, sd = 5),
    prior.g1     = list(mean = -3, sd = 5),

    #' @field use.priors logical; when FALSE the item priors are dropped from the
    #'   objective and its gradient, so estimation is marginal maximum likelihood
    #'   rather than marginal MAP.  The latent-trait distribution is unaffected.
    use.priors = TRUE,

    # Boundary-detection tolerance: a response counts as a boundary (0 or 1)
    # response iff x <= eps or x >= 1 - eps.  Default 0 = only EXACT 0/1 are
    # boundary responses (the setting used throughout the paper).  A positive
    # eps reclassifies near-boundary interior draws as boundary responses and
    # removes them from the continuous likelihood -- set it deliberately, if
    # ever.  boundary = "none" forces eps = -1 (nothing is a boundary response).
    eps = 0,
    marginalLogLik = NULL, jointLogLik = NULL,
    # Number of estimated latent-distribution hyperparameters, counted in
    # AIC/BIC alongside the free item parameters.  NULL = auto: 0 for the fixed
    # Gaussian latent metric (default; theta ~ N(0,1) is fixed for identification,
    # so the individual theta_i are integrated out, not counted), K-1 for an
    # empirically-estimated latent distribution.  Set explicitly for models that
    # estimate the latent density -- e.g. two subject-level random effects: the
    # variances + covariance + any mixture weights/component locations.
    latent.npar = NULL,
    true.par = NULL, mfrow = c(3, 3),

    direction = NULL,

    # Multi-group estimation.  `group` holds an integer code (1..G) per person;
    # group 1 is the reference, with theta ~ N(0, 1), and the other groups have
    # theta ~ N(group.mu[g], group.sigma[g]^2), estimated.  `ties` lists the sets
    # of columns that are one item observed in different groups, together with
    # the parameters they share (see betairt(group = , group.free = )).
    group = NULL, group.mu = NULL, group.sigma = NULL, ties = NULL,
    # free.sigma: also estimate the latent SD of the reference group (its mean
    # stays at 0).  With the unit slope of the BRM family on theta - delta the
    # latent variance is identified, so sigma = 1 is a restriction, not a
    # convention; this option relaxes it.
    free.sigma = FALSE,

    # ---- per-item response orientation (opt-in extension) -------------------
    # orientation[j] = +1 item enters the likelihood as worded
    #                  -1 item enters reflected (x -> 1 - x)
    # NULL (the default) means all +1 and reproduces the published model exactly.
    # Orientations are NOT changed inside EM -- doing so invalidates the E-step
    # posterior and destroys monotonicity. They are chosen by
    # $OrientationSearch(), which hill-climbs the MARGINAL likelihood.
    orientation = NULL,
    # marginal log-likelihood gained by reflecting each item, at the fitted
    # solution. Near zero => the data do not determine that item's shape.
    orientation.gap = NULL,

    initialize = function(N = 300, p = 15, data = NULL,
                          direction = NULL, boundary = NULL, ...) {
      self$direction = direction
      # boundary is settable at construction so that simulated data (data = NULL)
      # are generated under the requested model ("twosided" default, or "none"
      # for pure Beta).  Estimation can still switch it afterwards.
      if (!is.null(boundary)) self$boundary = boundary
      if (!is.null(data)) {
        self$x = as.matrix(data); self$N = nrow(self$x); self$p = ncol(self$x)
      } else {
        private$Simulate(N, p, ...)
      }
      private$obs = !is.na(self$x)
      self$x[is.na(self$x)] = 0.5
      stopifnot(min(self$x, na.rm=TRUE) >= 0, max(self$x, na.rm=TRUE) <= 1)
      if (any(!private$obs)) cat(sprintf("  %d missing responses (%.1f%%)\n",
          sum(!private$obs), 100 * sum(!private$obs) / (self$N * self$p)))
    },

    # fix.extra: character vector of item parameters to hold fixed in ALL stages
    #            (e.g. c("phi") to fix the boundary steepness at its stage-1 value,
    #             or c("v") to hold v at 1 -- a reduced model).
    # auto.v   : if TRUE, v is NOT estimated but auto-computed each M-step from
    #            v = (alpha + beta)(gamma + 2)/8  (BAUM28/32; a principled variance link).
    # start    : warm start, a list as built by .start_from() (item parameter
    #            matrix `items` with one row per item name, optional `theta`,
    #            `group.mu`, `group.sigma`).  Replaces the CA/JML start: the
    #            stage-1 EM begins at these values, so a fit nesting the start
    #            cannot end below it.  Columns named "item@group" fall back on
    #            the row of "item" when no row carries the full name.
    Estimate = function(stage = 2, jml.niter = 2, em.tol = 0.01, em.tmax = 300,
                        prior = "gaussian", ml.theta = TRUE,
                        display = TRUE, verbose = TRUE, K = 81,
                        fix.extra = NULL, auto.v = FALSE,
                        gamma0 = 2, eta0 = NULL, bipolar = FALSE,
                        omega0 = NULL, phi0 = NULL, unit.alpha = FALSE,
                        v0 = NULL, rho0 = NULL, start = NULL, ...) {

      # boundary = "none": replace exact 0/1 by clip / 1-clip and disable
      # boundary detection, so the likelihood reduces to a plain Beta.  NB this
      # MOVES the data, so the resulting logLik is not on the same measure as a
      # boundary model's and the two must NOT be compared by AIC/BIC.
      if (self$boundary == "none") {
        n0 <- sum(self$x == 0, na.rm = TRUE); n1 <- sum(self$x == 1, na.rm = TRUE)
        self$x[self$x == 0] <- self$clip
        self$x[self$x == 1] <- 1 - self$clip
        self$eps <- -1          # nothing can now satisfy x <= eps or x >= 1-eps
        if (verbose) cat(sprintf("  boundary='none': replaced %d zeros by %g and %d ones by %g\n",
                                 n0, self$clip, n1, 1 - self$clip))
      }
      # The scale ratio belongs to the cumulative model (gamma = eta = 0, both
      # held); it is held at rho = 0 in every other model.
      cumulative = !bipolar && all(c("gamma", "eta") %in% fix.extra) &&
        all(gamma0 == 0) && !is.null(eta0) && all(eta0 == 0)
      if (!cumulative) { fix.extra = union(fix.extra, "rho"); rho0 = NULL }
      self$K = K; private$prior.type = prior
      private$do.ml.theta = ml.theta
      private$autov = auto.v
      if (auto.v) fix.extra = union(fix.extra, "v")   # v held out of optim, set by formula
      # bipolar cumulative BRM competitor: gamma=0 (no peak), eta=0, but FREE signed alpha,
      # so items load monotonically on either pole (dominance / two-force alternative to unfolding).
      private$signed.alpha = bipolar
      if (bipolar) { gamma0 = 0; if (is.null(eta0)) eta0 = 0 }

      # Stage 1. gamma0/eta0 let nested special cases be fitted by fixing gamma
      # (and, for the cumulative BRM at gamma=0, eta): BUM = gamma0=2; BRM = gamma0=0, eta0=0.
      if (verbose) cat("Stage 1: symmetric start (delta, eta, tau, omega, phi)\n")
      self$alpha = rep(1, self$p)
      self$beta  = rep(1, self$p)
      self$gamma = if (length(gamma0) == self$p) gamma0 else rep(gamma0[1], self$p)
      # v0 lets a published special case pin the variance slope at its own
      # value (BRM: v = -1/2; classical BUM: v = -1) instead of the generic 1.
      self$v     = rep(if (is.null(v0)) 1 else v0, self$p)
      if (!is.null(eta0)) self$eta = rep(eta0, self$p)
      # GBRM scale ratio: start at rho = 0 (rho = 0) and free it at stage 2
      self$rho   = rep(if (is.null(rho0)) 0 else rho0, self$p)
      if (is.null(self$g0)) self$g0 = rep(-3, self$p)
      if (is.null(self$g1)) self$g1 = rep(-3, self$p)
      # hold whichever boundary parameters this boundary model does not use
      if (self$boundary != "constant") fix.extra = union(fix.extra, c("g0","g1"))
      if (self$boundary == "constant") fix.extra = union(fix.extra, c("omega","phi"))
      # shared (across-item) boundary parameters: set here and hold fixed via fix.extra
      if (!is.null(omega0)) self$omega = rep(omega0, self$p)
      if (!is.null(phi0))   self$phi   = rep(phi0,   self$p)
      if (!is.null(start)) {
        it = start$items
        full = colnames(self$x); base = sub("@.*$", "", full)
        row = match(full, rownames(it)); row[is.na(row)] = match(base, rownames(it))[is.na(row)]
        if (anyNA(row)) stop("start: no starting values for item(s) ",
                             paste(full[is.na(row)], collapse = ", "))
        for (nm in intersect(private$pnames, colnames(it))) self[[nm]] = unname(it[row, nm])
        if (!is.null(start$theta) && length(start$theta) == self$N) self$theta = start$theta
        if (!is.null(start$group.mu) && length(start$group.mu) == length(self$group.mu)) {
          self$group.mu = start$group.mu; self$group.sigma = start$group.sigma
        }
        if (!cumulative) self$rho = rep(0, self$p)
        private$start.config = TRUE
        jml.niter = 0
        if (verbose) cat("  Warm start from the supplied fit (CA/JML start skipped)\n")
      }
      base1 = if (bipolar) c("alpha","beta","gamma","eta","v","rho")
              else c("alpha","beta","gamma","v","rho")
      fixed1 = union(base1, fix.extra)
      if (jml.niter > 0) private$JML(fixed = fixed1,
                                       niter = jml.niter, verbose = verbose, display = display)
      private$EM(fixed = fixed1, prior = prior, tol = em.tol, tmax = em.tmax,
                 verbose = verbose, display = display, K = K, auto.v = auto.v)

      if (stage < 2) { private$wrapUp(verbose); return(invisible(self)) }

      # Bipolar: initialise signed alpha from the stage-1 theta (sign of the item-theta
      # correlation), so items that decrease with theta start at alpha < 0.
      if (bipolar) {
        self$alpha = sapply(1:self$p, function(j) {
          oj = private$obs[, j]; s = suppressWarnings(cor(private$itemX(j)[oj], self$theta[oj]))
          if (is.na(s) || s == 0) 1 else sign(s) })
      }
      # unit.alpha: keep |alpha| = 1 (sign only), matching the BAUM's alpha=beta=1
      # convention, so the comparison isolates SHAPE rather than discrimination.
      if (bipolar && unit.alpha) fix.extra = union(fix.extra, "alpha")

      # Stage 2
      if (verbose) cat(sprintf("Stage 2: free %s\n",
                               if (bipolar) "signed alpha (bipolar BRM)"
                               else if (auto.v) "gamma (v=auto)" else "gamma, v"))
      base2 = if (bipolar) c("beta","gamma","eta") else c("alpha","beta")
      private$EM(fixed = union(base2, fix.extra), prior = prior, tol = em.tol, tmax = em.tmax,
                 verbose = verbose, display = display, K = K, auto.v = auto.v)

      if (stage < 3) { private$wrapUp(verbose); return(invisible(self)) }

      # Stage 3
      if (verbose) cat("Stage 3: free alpha, beta\n")
      private$EM(fixed = fix.extra, prior = prior, tol = em.tol, tmax = em.tmax,
                 verbose = verbose, display = display, K = K, auto.v = auto.v)

      private$wrapUp(verbose)
      invisible(self)
    },

    Predict = function(tt = NULL) {
      # Expected response curves.  Implemented for boundary = "twosided"
      # (full ZOIB) and "none" (plain Beta); boundary probabilities come from
      # .bndProbs(), so the two cases share one code path.
      if (!(self$boundary %in% c("twosided", "none", "constant")))
        stop("Predict()/Fitted() support boundary = 'twosided' or 'none' only; ",
             "got '", self$boundary, "'")
      if (is.null(tt)) tt = seq(min(self$theta), max(self$theta), length = 100)
      Nt = length(tt); mu = q5 = q95 = M = N = matrix(0, Nt, self$p)
      for (j in 1:self$p) {
        D = tt - self$delta[j]
        params = private$parVec(j)
        mn = private$computeMN(D, params)
        M[,j] = mn$m; N[,j] = mn$n

        B = .bndProbs(self$boundary, D, params['omega'], params['phi'], params['gamma'],
                      params['g0'], params['g1'])
        P0 = B$P0; P1 = B$P1; Pmid = B$Pmid

        # Interior mean: Beta, or Libby-Novick when the item has a scale ratio
        # (E[W] = m/S 2F1(1, n; S+1; 1 - e^rho), as in Fitted()).
        rho_j = params['rho']; S = mn$m + mn$n
        mu_beta = if (rho_j == 0) mn$m / S
                  else (mn$m / S) * .hyp2F1(1, mn$n, S + 1, 1 - exp(rho_j))
        mu[,j] = Pmid * mu_beta + P1

        # Prediction quantiles of the FULL three-part mixture, consistent with
        # mu: F(x) = P0 + Pmid * F_int(x) on (0,1), with masses P0 at 0 and
        # P1 at 1.  Reduces to qbeta() when boundary = "none" (P0 = P1 = 0).
        # Under a scale ratio the interior quantile is the Beta quantile pushed
        # through the monotone sampler map t -> t / (t + e^rho (1 - t)).
        qmix = function(a) {
          q = qbeta(pmin(pmax((a - P0) / Pmid, 0), 1), mn$m, mn$n)
          if (rho_j != 0) q = q / (q + exp(rho_j) * (1 - q))
          q[a <= P0] = 0; q[a >= P0 + Pmid] = 1; q
        }
        q5[,j]  = qmix(0.05)
        q95[,j] = qmix(0.95)
      }
      colnames(mu) = colnames(M) = colnames(N) = colnames(self$x)
      list(theta = tt, mu = mu, q5 = q5, q95 = q95, m = M, n = N)
    },

    Fitted = function() {
      # Conditional mean and variance of the FULL model at the fitted person
      # locations.  boundary = "none" gives the plain-Beta moments (Pmid = 1);
      # "twosided" adds the boundary masses.  Shared code path via .bndProbs().
      if (!(self$boundary %in% c("twosided", "none", "constant")))
        stop("Predict()/Fitted() support boundary = 'twosided' or 'none' only; ",
             "got '", self$boundary, "'")
      mu = sigma2 = matrix(NA, self$N, self$p)
      for (j in 1:self$p) {
        D = self$theta - self$delta[j]
        params = private$parVec(j)
        mn = private$computeMN(D, params)
        m = mn$m; n = mn$n; S = m + n

        B = .bndProbs(self$boundary, D, params['omega'], params['phi'], params['gamma'],
                      params['g0'], params['g1'])
        P1 = B$P1; Pmid = B$Pmid

        rho_j = params['rho']
        if (rho_j == 0) {
          mu_beta  = m / S
          mu2_beta = m * (m + 1) / (S * (S + 1))
        } else {
          # E[W^k] = ((m)_k / (S)_k) 2F1(k, n; S+k; 1 - lambda)   (Libby-Novick)
          z <- 1 - exp(rho_j)
          mu_beta  <- (m / S) * .hyp2F1(1, n, S + 1, z)
          mu2_beta <- (m * (m + 1) / (S * (S + 1))) * .hyp2F1(2, n, S + 2, z)
        }

        EX  = Pmid * mu_beta + P1
        EX2 = Pmid * mu2_beta + P1

        mu[, j] = EX
        sigma2[, j] = pmax(EX2 - EX^2, 1e-10)
      }
      list(mu = mu, sigma2 = sigma2)
    },

    Information = function(tt = NULL) {
      if (is.null(tt)) tt = seq(min(self$theta), max(self$theta), length = 100)
      Nt = length(tt)
      I = matrix(0, Nt, self$p)
      for (j in 1:self$p) {
        params = private$parVec(j)
        a = params['alpha']; b = params['beta']; g = params['gamma']; vv = params['v']
        D  = tt - params['delta']
        mn = private$computeMN(D, params)
        m = mn$m; n = mn$n; sigma = mn$e / mn$S

        P = trigamma(m + n) - trigamma(m)
        Q = trigamma(m + n) - trigamma(n)
        R = trigamma(m + n)

        dm.theta = m * (a - vv)
        dn.theta = n * (g * sigma - vv)

        I[, j] = -P * dm.theta^2 - Q * dn.theta^2 - 2 * R * dm.theta * dn.theta
      }
      colnames(I) = colnames(self$x)
      I
    },

    # Analytic standard errors via expected Fisher information
    # I = I_beta(Pmid-weighted) + I_zoib(delta/omega/phi block)
    SE = function() {
      ase = private$ASE()
      fixed = private$detectFixed()
      se = matrix(NA, self$p, length(private$pnames),
                  dimnames = list(colnames(self$x), private$pnames))
      free = setdiff(private$pnames, fixed)
      se[, free] = ase
      se
    },

    # Erreurs-types des scores individuels, a partir de l'information observee
    # (sans prior), coherentes avec l'etape finale d'estimation ML de theta.
    SEtheta = function() {
      info = private$thetaObsInfo()
      ifelse(info > 0, 1 / sqrt(info), NA_real_)
    },

    Summary = function(delta.order = TRUE, se = FALSE) {
      k = 1:self$p; if (delta.order) k = order(self$delta)
      fit = data.frame(DELTA = round(self$delta[k], 3), ETA = round(self$eta[k], 3),
                       LAMBDA = round(self$gamma[k] * self$eta[k], 3),
                       TAU = round(self$tau[k], 3), ALPHA = round(self$alpha[k], 3),
                       BETA = round(self$beta[k], 3), GAMMA = round(self$gamma[k], 3),
                       V = round(self$v[k], 3),
                       OMEGA = round(self$omega[k], 3), PHI = round(self$phi[k], 3),
                       KAPPA = round(self$omega[k] + self$phi[k], 3),
                       RHO = round(if (is.null(self$rho)) rep(0, self$p) else self$rho[k], 3),
                       row.names = colnames(self$x)[k])
      if (self$boundary == "constant") {
        bb = .bndProbs("constant", rep(0, self$p), NA, NA, NA,
                       self$g0[k], self$g1[k])
        fit$PI0 = round(bb$P0, 3); fit$PI1 = round(bb$P1, 3)
      }
      f = self$Fitted(); eij = self$x - f$mu; s2 = f$sigma2
      eij[!private$obs] = NA; s2[!private$obs] = NA   # exclude missing responses
      fit$OUTFIT = round(colMeans(eij^2 / s2, na.rm = TRUE)[k], 3)
      fit$INFIT  = round(colSums(eij^2, na.rm = TRUE)[k] / colSums(s2, na.rm = TRUE)[k], 3)

      p0 = p1 = numeric(self$p)
      for (j in 1:self$p) {
        oj = private$obs[, j]
        p0[j] = mean(private$itemX(j)[oj] <= self$eps)
        p1[j] = mean(private$itemX(j)[oj] >= 1 - self$eps)
      }
      fit$P0 = round(p0[k], 3)
      fit$P1 = round(p1[k], 3)

      cat("\nITEM PARAMETERS AND FIT STATISTICS\n\n")
      print(fit)

      if (se) {
        cat("\nSTANDARD ERRORS (expected information)\n\n")
        se.mat = self$SE()
        se.df = as.data.frame(round(se.mat[k, , drop = FALSE], 3))
        print(se.df)
      }

      if (!is.null(self$marginalLogLik)) {
        nf = private$nfree()
        cat(sprintf("\nMarginal logLik = %.2f   k = %d (item %d + latent %d)   AIC = %.2f   BIC = %.2f\n",
            self$marginalLogLik, nf$total, nf$item, nf$latent, self$Aic(), self$Bic()))
      }
      invisible(fit)
    },

    # --- Information criteria on the MARGINAL likelihood -------------------
    # AIC = 2k - 2*logL_marginal,  BIC = k*log(N) - 2*logL_marginal, with N the
    # number of persons.  k counts the free ITEM parameters (from detectFixed())
    # plus the estimated latent-distribution hyperparameters (see $latent.npar);
    # the integrated-out theta_i are NOT counted.  The marginal likelihood is the
    # likelihood of the OBSERVED data, so these are the criteria valid for model
    # selection (the joint likelihood with per-person theta counted is the
    # Neyman-Scott incidental-parameters case and is not used here).  `latent`
    # overrides the latent-hyperparameter count for this call.
    Aic = function(latent = NULL) {
      if (is.null(self$marginalLogLik)) stop("no fit yet; run $Estimate() first")
      2 * private$nfree(latent)$total - 2 * self$marginalLogLik
    },

    Bic = function(latent = NULL) {
      if (is.null(self$marginalLogLik)) stop("no fit yet; run $Estimate() first")
      private$nfree(latent)$total * log(self$N) - 2 * self$marginalLogLik
    },

    # ------------------------------------------------------------------
    # OrientationSearch(): decide, per item, whether the response function is
    # single-peaked as worded or as its reflection.
    #
    # Run AFTER Estimate(). For each item in turn the orientation is flipped,
    # that item's parameters are refitted, and the FULL marginal log-likelihood
    # is recomputed; the flip is kept only if the marginal likelihood improves.
    # Because acceptance is decided on the marginal likelihood itself, the
    # search is monotone by construction -- unlike changing orientations inside
    # the M-step, which invalidates the E-step posterior and oscillates.
    #
    # $orientation.gap[j] holds the marginal-likelihood gain from reflecting
    # item j at the final solution: large negative = firmly as worded, large
    # positive = firmly reflected, near zero = the data do not decide.
    # ------------------------------------------------------------------
    OrientationSearch = function(max.sweeps = 5, tol = 1e-6, verbose = TRUE) {
      if (is.null(private$posterior))
        stop("run Estimate() before OrientationSearch()")
      if (is.null(self$orientation)) self$orientation = rep(1L, self$p)
      self$orientation.gap = rep(NA_real_, self$p)

      lb = c(delta=-8, eta=-10, tau=-5, alpha=0.05, beta=0.05, gamma=0.05, v=-5, omega=self$omega.lb, phi=0.1, rho=-4, g0=-12, g1=-12)
      ub = c(delta=8,  eta=10,  tau=5,  alpha=5,    beta=5,    gamma=10,   v=5,  omega=10,  phi=10, rho=4, g0=6, g1=6)
      fixed = private$detectFixed()
      refit = function(item) {
        params = private$parVec(item)
        lb.i = lb; ub.i = ub
        if (!is.null(fixed)) for (fn in fixed) { lb.i[fn] = params[fn]; ub.i[fn] = params[fn] }
        r = tryCatch(optim(params, private$itemNLL,
              if (self$boundary %in% c("twosided", "constant")) private$itemGradient
              else function(pp, item, use.posterior)
                     .numGrad12(pp, private$itemNLL, item, use.posterior,
                                free = c(.PN9, setdiff(c("rho","g0","g1"), private$fixed))),
              method = "L-BFGS-B", lower = lb.i, upper = ub.i,
              control = list(maxit = 20), item = item, use.posterior = TRUE),
            error = function(e) list(par = params))
        if (!is.null(r$par) && length(r$par) == length(private$pnames)) private$setItemPar(item, r$par)
      }

      base = private$marginalLL()
      if (verbose) cat(sprintf("  orientation search: start MLL %.3f\n", base))
      for (sweep in 1:max.sweeps) {
        nflip = 0
        for (j in 1:self$p) {
          keep.or = self$orientation[j]; keep.par = private$parVec(j)
          self$orientation[j] = -keep.or
          refit(j)
          cand = private$marginalLL()
          self$orientation.gap[j] = cand - base
          if (is.finite(cand) && cand > base + tol) {
            base = cand; nflip = nflip + 1
            if (verbose) cat(sprintf("    item %d -> %s (MLL %.3f)\n", j,
                             if (self$orientation[j] < 0) "reflected" else "as worded", base))
          } else {
            self$orientation[j] = keep.or; private$setItemPar(j, keep.par)
          }
        }
        if (verbose) cat(sprintf("  sweep %d: %d flip(s), MLL %.3f\n", sweep, nflip, base))
        if (nflip == 0) break
      }
      self$marginalLogLik = base
      invisible(base)
    },

    Plot = function(type = "erf", items = NULL, delta.order = TRUE, mfrow = NULL,
                    plot.ci = TRUE, plot.data = TRUE, theta.range = NULL,
                    thresholds = TRUE, common.ylim = FALSE,
                    density.scale = c("relative", "sqrt", "log", "absolute"), ...) {
      density.scale = match.arg(density.scale)
      if (type == "erf") {
        model = self$Predict()
        if (is.null(items)) items = 1:self$p
        k = items; if (delta.order) { k = order(self$delta[items]); items = items[k] }
        if (!is.null(mfrow)) par(mfrow = mfrow, oma = c(0, 3, 0, 0))
        else par(mfrow = self$mfrow, oma = c(0, 3, 0, 0))
        ncol = par("mfrow")[2]
        idx = 0
        for (i in items) {
          idx = idx + 1
          first.col = ((idx - 1) %% ncol) == 0
          par(mar = c(4, 1.5, 3, 0.5))
          plot(self$theta, self$x[,i], type = "n", xlab = expression(hat(theta)),
               ylab = "", yaxt = if (first.col) "s" else "n",
               main = colnames(self$x)[i], ylim = c(0,1))
          if (plot.ci) polygon(c(model$theta, rev(model$theta)),
                               c(model$q5[,i], rev(model$q95[,i])), col = grey(0.9), border = NA)
          if (plot.data) { oj = private$obs[, i]   # observed responses only
            points(self$theta[oj], self$x[oj, i], pch = 19, cex = 0.4, col = grey(0.3, 0.4)) }
          lines(model$theta, model$mu[,i], lwd = 3, col = "#4285f4")
        }
        mtext(expression(x[ij]), side = 2, outer = TRUE, line = 1, cex = 0.8)
      } else if (type == "boundary") {
        # Show P(X=0), P(interior), P(X=1) as function of theta
        if (is.null(items)) items = 1:self$p
        k = items; if (delta.order) { k = order(self$delta[items]); items = items[k] }
        if (!is.null(mfrow)) par(mfrow = mfrow, oma = c(0, 3, 0, 0))
        else par(mfrow = self$mfrow, oma = c(0, 3, 0, 0))
        ncol = par("mfrow")[2]
        # theta.range: NULL = the range of the person scores; "full" = wide
        # enough to show both flanks of every selected item; or c(lo, hi).
        rng = if (is.null(theta.range)) range(self$theta)
              else if (identical(theta.range, "full"))
                range(c(self$delta[items] - self$omega[items] - self$phi[items] - 3,
                        self$delta[items] + self$omega[items] + self$phi[items] + 3, self$theta))
              else theta.range
        tt = seq(rng[1], rng[2], length = 300)
        idx = 0
        for (i in items) {
          idx = idx + 1
          first.col = ((idx - 1) %% ncol) == 0
          par(mar = c(4, 1.5, 3, 0.5))
          D = tt - self$delta[i]
          kappa = self$omega[i] + self$phi[i]
          s1 = plogis(-kappa - D); s2 = plogis(-self$omega[i] - D)
          s3 = plogis(self$omega[i] - D); s4 = plogis(kappa - D)
          P0 = s1 + 1 - s4; P1 = s3 - s2; Pmid = (s2 - s1) + (s4 - s3)
          plot(tt, Pmid, type = "l", lwd = 2, col = "#4285f4", ylim = c(0, 1),
               xlab = expression(hat(theta)), ylab = "",
               yaxt = if (first.col) "s" else "n",
               main = colnames(self$x)[i])
          if (thresholds) {   # the four thresholds: delta -/+ omega (inner), delta -/+ kappa (outer)
            abline(v = self$delta[i] + c(-1, 1) * self$omega[i], lty = 3, col = "grey40")
            abline(v = self$delta[i] + c(-1, 1) * kappa, lty = 2, col = "grey40")
          }
          lines(tt, P0, lwd = 2, col = "red")
          lines(tt, P1, lwd = 2, col = "darkgreen")
          if (idx == 1) legend("topright",
                               legend = c("P(0 < X < 1)", "P(X = 0)", "P(X = 1)",
                                          expression(delta %+-% omega), expression(delta %+-% kappa)),
                               col = c("#4285f4", "red", "darkgreen", "grey40", "grey40"),
                               lwd = c(2, 2, 2, 1, 1), lty = c(1, 1, 1, 3, 2), bty = "n", cex = 0.7)
        }
        mtext("Boundary probabilities", side = 2, outer = TRUE, line = 1, cex = 0.8)
      } else if (type == "item.information") {
        if (is.null(items)) items = 1:self$p
        k = items; if (delta.order) { k = order(self$delta[items]); items = items[k] }
        par(mfrow = if (!is.null(mfrow)) mfrow else self$mfrow)
        tt = seq(min(self$theta), max(self$theta), length = 200)
        I = self$Information(tt)
        # Peak information differs by orders of magnitude across items (it grows
        # with the inhibition slope), so each panel gets its own scale unless
        # common.ylim = TRUE.
        for (i in items) {
          par(mar = c(4, 4.5, 3, 1))
          plot(tt, I[, i], main = colnames(self$x)[i], xlab = expression(theta),
               ylab = "Information", type = "l", lwd = 2, col = "#4285f4",
               ylim = if (isTRUE(common.ylim)) c(0, max(I[, items])) else c(0, max(I[, i])))
        }
      } else if (type == "test.information") {
        tt = seq(min(self$theta), max(self$theta), length = 200)
        I = rowSums(self$Information(tt))
        par(mar = c(4, 4.5, 3, 1))
        plot(tt, I, main = "Test information function", ylim = c(0, max(I)),
             xlab = expression(theta), ylab = "Fisher information",
             type = "l", lwd = 3, col = "#4285f4")
      } else if (type == "filled.contour") {
        tt = seq(min(self$theta), max(self$theta), length = 100)
        model = self$Predict(tt)
        if (is.null(items)) items = 1
        # interior grid only: at exactly 0 or 1 the Beta density is infinite
        # whenever a shape parameter is below 1, which would swamp the scale
        y = seq(0.005, 0.995, length = 100)
        i = items[1]
        zz = matrix(0, length(tt), length(y))
        for (s in seq_along(tt))
          zz[s, ] = exp(.gbetaLogDens(y, model$m[s, i], model$n[s, i],
                                      if (is.null(model$rho)) 0 else model$rho[i]))
        zz[!is.finite(zz)] = NA
        zz[is.na(zz)] = max(zz, na.rm = TRUE)
        # density.scale: "relative" divides each theta slice by its maximum, so
        # the colour shows where the conditional distribution puts its mass at
        # every theta; "sqrt" and "log" compress the absolute density; "absolute"
        # is the raw density, dominated by the spikes of J- and U-shaped slices.
        zz = switch(density.scale,
                    relative = zz / pmax(apply(zz, 1, max), 1e-300),
                    sqrt = sqrt(zz), log = log1p(zz), absolute = zz)
        key.title = switch(density.scale, relative = "relative\ndensity",
                           sqrt = "sqrt\ndensity", log = "log(1 +\ndensity)", absolute = "density")
        rgb.palette = colorRampPalette(c("white", "blue", "black"), space = "rgb")
        oj = private$obs[, i]   # observed responses only
        expected = model$mu[, i]
        filled.contour(tt, y, zz, nlevels = 20, color.palette = rgb.palette,
          main = colnames(self$x)[i], key.title = title(main = key.title, cex.main = 0.8),
          xlab = expression(hat(theta)[i]), ylab = expression(x[ij]),
          plot.axes = {
            points(self$theta[oj], self$x[oj, i], col = "grey50", pch = 19, cex = 0.5)
            lines(model$theta, expected, lwd = 3, col = "grey30")
            axis(1); axis(2)
          })
      } else if (type == "exponents") {
        tt = seq(min(self$theta), max(self$theta), length = 200)
        model = self$Predict(tt)
        if (is.null(items)) items = 1:self$p
        k = items; if (delta.order) { k = order(self$delta[items]); items = items[k] }
        if (!is.null(mfrow)) par(mfrow = mfrow, oma = c(0, 3, 0, 0))
        else par(mfrow = self$mfrow, oma = c(0, 3, 0, 0))
        ncol = par("mfrow")[2]
        idx = 0
        for (i in items) {
          idx = idx + 1
          first.col = ((idx - 1) %% ncol) == 0
          par(mar = c(4, 1.5, 3, 0.5))
          ylim = c(0, min(10, max(c(model$m[, i], model$n[, i]))))
          plot(tt, model$n[, i], main = colnames(self$x)[i],
               xlab = expression(hat(theta)), ylab = "",
               yaxt = if (first.col) "s" else "n",
               type = "l", lwd = 2, ylim = ylim, col = "red")
          lines(tt, model$m[, i], col = "blue", lwd = 2)
          abline(h = 1, lty = 2)
          if (idx == 1) legend("topright", legend = c("m", "n"),
                               col = c("blue", "red"), lwd = 2, bty = "n", cex = 0.8)
        }
        mtext("Exponents", side = 2, outer = TRUE, line = 1, cex = 0.8)
      } else if (type == "convergence") {
        par(mfrow = c(1, 1), mar = c(4.5, 4.5, 3, 1))
        if (!is.null(private$logLik)) {
          ll = private$logLik
          plot(ll, xlab = "EM cycle (all stages)", ylab = "Marginal log-likelihood",
               main = "Convergence", type = "l", lwd = 2)
          # stage boundaries: the jump at each one is the gain from releasing the
          # parameters that the previous stage held fixed
          br = private$stage.breaks[private$stage.breaks > 0]
          if (length(br)) abline(v = br + 0.5, lty = 2, col = "grey40")
          starts = c(1, br + 1); ends = c(br, length(ll))
          for (s in seq_along(starts))
            text(mean(c(starts[s], ends[s])), min(ll) + 0.08 * diff(range(ll)),
                 sprintf("Stage %d", s), col = "grey30", cex = 0.85)
        }
      }
    },

    clone_from = function(obj) {
      self$x = obj$x; self$N = obj$N; self$p = obj$p
      self$delta = obj$delta; self$eta = obj$eta; self$tau = obj$tau
      self$alpha = obj$alpha; self$beta = obj$beta
      self$gamma = obj$gamma; self$v = obj$v
      self$omega = obj$omega; self$phi = obj$phi
      self$theta = obj$theta; self$eap_theta = obj$eap_theta
      self$K = obj$K; self$theta.k = obj$theta.k; self$pi.k = obj$pi.k
      self$eps = obj$eps
      self$marginalLogLik = obj$marginalLogLik; self$jointLogLik = obj$jointLogLik
      self$true.par = obj$true.par; self$mfrow = obj$mfrow
      self$direction = obj$direction
      self$prior.delta = obj$prior.delta; self$prior.eta = obj$prior.eta
      self$prior.tau = obj$prior.tau; self$prior.alpha = obj$prior.alpha
      self$prior.beta = obj$prior.beta; self$prior.gamma = obj$prior.gamma
      self$prior.v = obj$prior.v
      self$prior.omega = obj$prior.omega; self$prior.phi = obj$prior.phi
      private$obs = !is.na(obj$x)
      self$x[is.na(self$x)] = 0.5
      private$start.config = TRUE
      private$converged = TRUE
      invisible(self)
    }
  ),

  private = list(
    start.config = FALSE, method = NULL, logLik = NULL,
    small = 1e-08, posterior = NULL, obs = NULL,
    converged = FALSE, theta.lim = c(-6, 6), fixed = NULL,
    prior.type = "gaussian", do.ml.theta = TRUE, autov = FALSE, signed.alpha = FALSE,
    pnames = .PN12,
    # Per-item sufficient statistics of the E-step posterior (see suffStats):
    # cache invalidated whenever the posterior is recomputed (post.version).
    post.version = 0L, suff.cache = list(), stage.breaks = integer(0),

    # One progress line.  In-place rewriting is used only on an interactive
    # terminal that honours "\r" (not Emacs/ESS, not RStudio, not a redirected
    # log); otherwise every cycle gets its own line.
    inplace = function() {
      if (identical(self$progress, "lines")) return(FALSE)
      if (identical(self$progress, "inplace")) return(interactive() || isTRUE(private$force.inplace))
      interactive() && isatty(stdout()) &&
        !nzchar(Sys.getenv("INSIDE_EMACS")) && !nzchar(Sys.getenv("EMACS")) &&
        !nzchar(Sys.getenv("RSTUDIO"))
    },
    last.width = 0L, force.inplace = FALSE,
    progressLine = function(msg) {
      if (private$inplace()) {
        # keep within the console width (a wrapped line defeats the carriage
        # return) and pad to the previous message so that it is fully erased
        w = max(getOption("width", 80L) - 1L, 20L)
        msg = substr(msg, 1L, w)
        pad = max(private$last.width - nchar(msg), 0L)
        cat("\r", msg, strrep(" ", pad), sep = "")
        private$last.width = nchar(msg)
      } else cat(msg, "\n", sep = "")
      flush.console()
    },
    # end of a sequence of in-place lines: start a fresh line before a message
    progressEnd = function() { if (private$inplace()) cat("\n"); private$last.width = 0L },

    # Node-wise quantities shared by itemNLL and itemGradient at the same
    # (item, params): optim calls fn then gr at the same point, so the second
    # call is served from this one-entry cache.
    core.key = NULL, core.val = NULL,
    itemCore = function(params, item) {
      key = c(item, params)
      if (!is.null(private$core.key) && identical(private$core.key, key)) return(private$core.val)
      D  = self$theta.k - params['delta']
      mn = private$computeMN(D, params)
      if (self$boundary == "twosided") {
        om = params['omega']; kappa = om + params['phi']
        s1 = plogis(-kappa - D); s2 = plogis(-om - D)
        s3 = plogis( om - D);    s4 = plogis(kappa - D)
        P0 = pmax(s1 + 1 - s4, 1e-300); P1 = pmax(s3 - s2, 1e-300)
        Pmid = pmax((s2 - s1) + (s4 - s3), 1e-300)
        f1 = s1*(1-s1); f2 = s2*(1-s2); f3 = s3*(1-s3); f4 = s4*(1-s4)
      } else if (self$boundary == "constant") {
        # theta-free inflation: the masses are identical at every node and the
        # threshold derivatives f1..f4 vanish, so delta/omega/phi receive no
        # boundary score; g0/g1 get multinomial-logit scores (see itemGradient).
        B = .bndProbs("constant", self$theta.k, NA, NA, NA,
                      params['g0'], params['g1'])
        P0 = B$P0; P1 = B$P1; Pmid = B$Pmid
        f1 = f2 = f3 = f4 = numeric(self$K)
      } else {
        one = rep(1, self$K); zero = numeric(self$K)
        P0 = P1 = one * 1e-300; Pmid = one; f1 = f2 = f3 = f4 = zero
      }
      val = list(D = D, mn = mn, P0 = P0, P1 = P1, Pmid = Pmid,
                 f1 = f1, f2 = f2, f3 = f3, f4 = f4,
                 lb = lgamma(mn$m) + lgamma(mn$n) - lgamma(mn$m + mn$n),
                 dg = digamma(mn$m + mn$n), dgm = digamma(mn$m), dgn = digamma(mn$n))
      private$core.key = key; private$core.val = val
      val
    },

    # Sufficient statistics of item j on the latent grid.  For a node k the
    # shape parameters and boundary masses depend on theta.k[k] only, so the
    # expected complete-data log-likelihood of item j reduces to K-vector sums:
    #   sum_k [ n0_k log P0_k + n1_k log P1_k
    #           + nint_k (log Pmid_k - lbeta(m_k, n_k)) + (m_k-1) S1_k + (n_k-1) S2_k ]
    # with n0, n1, nint the posterior weights of the 0, 1 and interior
    # responses at node k and S1 = sum_i W_ik log x_i, S2 = sum_i W_ik log(1-x_i)
    # over interior responses.  Computed once per item per E-step.
    suffStats = function(item) {
      key = paste(private$post.version,
                  if (is.null(self$orientation)) 1 else self$orientation[item])
      st = if (length(private$suff.cache) >= item) private$suff.cache[[item]] else NULL
      if (!is.null(st) && identical(st$key, key)) return(st)
      W = private$posterior; oi = private$obs[, item]; x = private$itemX(item)
      left_v  = oi & (x <= self$eps)
      right_v = oi & (x >= 1 - self$eps)
      int_v   = oi & !left_v & !right_v
      cs = function(sel) if (any(sel)) colSums(W[sel, , drop = FALSE]) else numeric(self$K)
      Wi = W[int_v, , drop = FALSE]
      st = list(key = key,
                n0 = cs(left_v), n1 = cs(right_v), nint = cs(int_v),
                S1 = as.numeric(crossprod(Wi, log(x[int_v]))),
                S2 = as.numeric(crossprod(Wi, log(1 - x[int_v]))),
                int_idx = which(int_v), xint = x[int_v])
      if (length(private$suff.cache) < self$p) private$suff.cache = vector("list", self$p)
      private$suff.cache[[item]] = st
      st
    },

    # N x K matrix of prior weights when persons belong to groups with their own
    # latent distribution; NULL for a single group.  Group g uses the reference
    # weights tilted by the density ratio N(mu_g, sigma_g) / N(0, 1), so that
    # mu = 0, sigma = 1 reproduces the single-group weights exactly.
    priorMatrix = function() {
      if (is.null(self$group)) return(NULL)
      Wg = sapply(seq_along(self$group.mu), function(g) {
        w = self$pi.k * dnorm(self$theta.k, self$group.mu[g], self$group.sigma[g]) /
            dnorm(self$theta.k)
        w / sum(w)
      })
      t(Wg[, self$group, drop = FALSE])
    },

    # EM update of the latent mean and SD of the non-reference groups from the
    # current posterior.
    updateGroupPrior = function() {
      th = self$theta.k
      for (g in seq_along(self$group.mu)[-1]) {
        w = colSums(private$posterior[self$group == g, , drop = FALSE]); w = w / sum(w)
        m = sum(w * th)
        self$group.mu[g] = m
        self$group.sigma[g] = max(sqrt(sum(w * (th - m)^2)), 0.05)
      }
      if (isTRUE(self$free.sigma)) {
        w = colSums(private$posterior[self$group == 1L, , drop = FALSE]); w = w / sum(w)
        self$group.sigma[1] = max(sqrt(sum(w * th^2)), 0.05)
      }
    },

    # Posterior-weighted sums that the GBRM interior density needs in addition
    # to S1/S2.  Unlike S1/S2 these depend on rho, so they cannot be cached with
    # the other sufficient statistics and are recomputed whenever rho moves:
    #   C_k = sum_i W_ik log u_i,    Q_k = sum_i W_ik lambda x_i / u_i,
    # with u_i = 1 - (1 - lambda) x_i over the interior responses of the item.
    # At rho = 0 this gives C = 0 and Q = sum_i W_ik x_i, so the Beta case is
    # recovered exactly.
    asymStats = function(st, rho) {
      K = self$K
      if (!length(st$int_idx)) return(list(C = numeric(K), Q = numeric(K)))
      lam = exp(rho); x = st$xint
      u = 1 - (1 - lam) * x
      W = private$posterior[st$int_idx, , drop = FALSE]
      list(C = if (rho == 0) numeric(K) else as.numeric(crossprod(W, log(u))),
           Q = as.numeric(crossprod(W, lam * x / u)))
    },

    setItemPar = function(j, par) {
      par = as.numeric(par)
      self$delta[j]=par[1]; self$eta[j]=par[2];   self$tau[j]=par[3]
      self$alpha[j]=par[4]; self$beta[j]=par[5];  self$gamma[j]=par[6]
      self$v[j]=par[7];     self$omega[j]=par[8]; self$phi[j]=par[9]
      self$rho[j]=par[10]; self$g0[j]=par[11]; self$g1[j]=par[12]
      invisible(NULL)
    },

    parVec = function(j) {
      p = c(delta = self$delta[j], eta = self$eta[j], tau = self$tau[j],
            alpha = self$alpha[j], beta = self$beta[j],
            gamma = self$gamma[j], v = self$v[j],
            omega = self$omega[j], phi = self$phi[j],
            rho = if (is.null(self$rho)) 0 else self$rho[j],
            g0 = if (is.null(self$g0)) 0 else self$g0[j],
            g1 = if (is.null(self$g1)) 0 else self$g1[j])
      if (is.null(p) || length(p) != length(private$pnames))
        stop(sprintf("parVec: NULL field for item %d", j))
      p
    },

    # Item response vector in its fitted orientation (see $orientation).
    # Reflection on [0,1] is volume preserving, so likelihoods computed under
    # the two orientations are on the same measure and directly comparable.
    itemX = function(item) {
      xi = self$x[, item]
      if (!is.null(self$orientation) && self$orientation[item] < 0) 1 - xi else xi
    },

    computeMN = function(D, params) {
      params = as.numeric(params)
      names(params) = private$pnames
      if (isTRUE(private$autov))
        params['v'] = (params['alpha'] + params['beta']) * (params['gamma'] + 2) / 8
      a = params['alpha']; b = params['beta']; g = params['gamma']; vv = params['v']
      lam = g * params['eta']
      e  = exp(b * D)
      S  = 1 + e
      w  = exp(-vv * D + params['tau'])
      m  = w * exp(a * D + lam)
      n  = w * pmax(S, 1e-300)^(g / b)
      m = pmax(m, 1e-300); n = pmax(n, 1e-300)
      list(m = m, n = n, e = e, S = S)
    },

    # Two-sided ZOIB log-likelihood
    # Uses D directly as predictor with symmetric thresholds around D=0.
    zoibLogLik = function(x, m, n, D, omega, phi, gam = 2, rho = 0, g0 = 0, g1 = 0) {
      B = .bndProbs(self$boundary, D, omega, phi, gam, g0, g1)
      P0 = B$P0; P1 = B$P1; Pmid = B$Pmid

      ll = numeric(length(x))
      left     = (x <= self$eps)
      right    = (x >= 1 - self$eps)
      interior = !left & !right

      if (any(left))     ll[left]     = log(P0[left])
      if (any(interior)) ll[interior] = log(Pmid[interior]) +
                       .gbetaLogDens(x[interior], m[interior], n[interior], rho)
      if (any(right))    ll[right]    = log(P1[right])
      ll
    },

    # --- NLL for one item ---
    itemNLL = function(params, item, use.posterior = FALSE) {
      oi = private$obs[, item]
      om = params['omega']; ph = params['phi']

      if (use.posterior) {
        # Reduced form on the K-node grid (sufficient statistics; see suffStats)
        st = private$suffStats(item); cv = private$itemCore(params, item); mn = cv$mn
        LLk = st$n0 * log(cv$P0) + st$n1 * log(cv$P1) +
              st$nint * (log(cv$Pmid) - cv$lb) + (mn$m - 1) * st$S1 + (mn$n - 1) * st$S2
        if (params['rho'] != 0) {
          az = private$asymStats(st, params['rho'])
          LLk = LLk + st$nint * mn$m * params['rho'] - (mn$m + mn$n) * az$C
        }
        bad = !is.finite(LLk)
        if (any(bad)) LLk[bad] = -700 * (st$n0 + st$n1 + st$nint)[bad]
        nll = -sum(LLk)
      } else {
        D = self$theta - params['delta']
        mn = private$computeMN(D, params)
        ll = private$zoibLogLik(private$itemX(item), mn$m, mn$n, D, om, ph,
                                params['gamma'], params['rho'],
                                params['g0'], params['g1'])
        ll[!is.finite(ll)] = -700
        ll[!oi] = 0
        nll = -sum(ll)
      }

      # MAP priors.  With use.priors = FALSE these terms are dropped and the
      # objective is the plain marginal likelihood (see the field documentation).
      if (!isTRUE(self$use.priors)) return(nll)
      nll = nll - dnorm(params['delta'],  self$prior.delta$mean,  self$prior.delta$sd,  log=TRUE)
      nll = nll - dnorm(params['eta'], self$prior.eta$mean, self$prior.eta$sd, log=TRUE)
      nll = nll - dnorm(params['tau'],    self$prior.tau$mean,    self$prior.tau$sd,    log=TRUE)
      if (!("alpha" %in% private$fixed))
        nll = nll - dnorm(params['alpha'], self$prior.alpha$mean, self$prior.alpha$sd, log=TRUE)
      if (!("beta" %in% private$fixed))
        nll = nll - dnorm(params['beta'], self$prior.beta$mean, self$prior.beta$sd, log=TRUE)
      if (!("gamma" %in% private$fixed))
        nll = nll - dlnorm(params['gamma'], self$prior.gamma$meanlog, self$prior.gamma$sdlog, log=TRUE)
      if (!("v" %in% private$fixed))
        nll = nll - dnorm(params['v'], self$prior.v$mean, self$prior.v$sd, log=TRUE)
      nll = nll - dnorm(params['omega'], self$prior.omega$mean, self$prior.omega$sd, log=TRUE)
      nll = nll - dnorm(params['phi'],   self$prior.phi$mean,   self$prior.phi$sd,   log=TRUE)
      if (!("rho" %in% private$fixed))
        nll = nll - dnorm(params['rho'], self$prior.rho$mean, self$prior.rho$sd, log=TRUE)
      if (!("g0" %in% private$fixed)) {
        nll = nll - dnorm(params['g0'], self$prior.g0$mean, self$prior.g0$sd, log=TRUE)
        nll = nll - dnorm(params['g1'], self$prior.g1$mean, self$prior.g1$sd, log=TRUE)
      }
      nll
    },

    # --- Analytic gradient (9-parameter) ---
    #
    # Two-sided ZOIB: boundary probabilities depend on D, omega, phi only.
    # Only delta, omega, phi receive ZOIB gradient contributions.
    # Shape parameters (eta, tau, alpha, beta, gamma, v) get beta score only
    # (boundary obs contribute nothing to their gradient).
    #
    # ZOIB score for delta (d log P / d delta = -d log P / dD):
    #   x=0:  (f1 - f4) / P0
    #   x=1:  (f3 - f2) / P1
    #   int:  -(f1-f4+f3-f2) / Pmid
    #
    # ZOIB score for omega:
    #   x=0:  (-f1 - f4) / P0
    #   x=1:  (f2 + f3) / P1
    #   int:  (f1+f4-f3-f2) / Pmid
    #
    # ZOIB score for phi:
    #   x=0:  (-f1 - f4) / P0
    #   x=1:  0
    #   int:  (f1 + f4) / Pmid
    #
    itemGradient = function(params, item, use.posterior = FALSE) {
      params = as.numeric(params)
      names(params) = private$pnames
      if (isTRUE(private$autov))
        params['v'] = (params['alpha'] + params['beta']) * (params['gamma'] + 2) / 8
      a = params['alpha']; b = params['beta']; g = params['gamma']; eta = params['eta']
      om = params['omega']; ph = params['phi']
      oi = private$obs[, item]

      if (use.posterior) {
        # Reduced form on the K-node grid (sufficient statistics; see suffStats)
        st = private$suffStats(item); cv = private$itemCore(params, item)
        D = cv$D; mn = cv$mn
        eOverS = mn$e / mn$S
        lnS = log(pmax(mn$S, 1e-300))
        P0 = cv$P0; P1 = cv$P1; Pmid = cv$Pmid
        f1 = cv$f1; f2 = cv$f2; f3 = cv$f3; f4 = cv$f4

        # Posterior-weighted ZOIB scores, summed over persons at each node
        zoib_delta = st$n0 * (f1 - f4) / P0 + st$n1 * (f3 - f2) / P1 -
                     st$nint * (f1 - f4 + f3 - f2) / Pmid
        zoib_omega = st$n0 * (-f1 - f4) / P0 + st$n1 * (f2 + f3) / P1 +
                     st$nint * (f1 + f4 - f3 - f2) / Pmid
        zoib_phi   = st$n0 * (-f1 - f4) / P0 + st$nint * (f1 + f4) / Pmid

        # Posterior-weighted Beta scores at each node (interior responses only):
        # sum_i W_ik A_ik = nint_k [digamma(m+n) - digamma(m)]_k + S1_k, likewise B.
        Abar = st$nint * (cv$dg - cv$dgm) + st$S1
        Bbar = st$nint * (cv$dg - cv$dgn) + st$S2

        # GBRM scale ratio.  The interior log-density gains  m rho - (m+n) log u,
        # so  d/dm  gains (rho - log u),  d/dn  gains (-log u),  and rho has its
        # own score  m - (m+n) lambda x / u.  All three vanish at rho = 0.
        rho_p = params['rho']; g.rho = 0
        if (rho_p != 0 || !("rho" %in% private$fixed)) {
          az = private$asymStats(st, rho_p)
          Abar = Abar + st$nint * rho_p - az$C
          Bbar = Bbar - az$C
          g.rho = -sum(st$nint * mn$m - (mn$m + mn$n) * az$Q)
        }

        g.delta  = -sum(zoib_delta + Abar * mn$m * (params['v'] - a) + Bbar * mn$n * (params['v'] - g * eOverS))
        g.eta    = -sum(Abar * mn$m * g)
        g.tau    = -sum(Abar * mn$m + Bbar * mn$n)
        g.alpha  = -sum(Abar * mn$m * D)
        g.v      =  sum(D * (Abar * mn$m + Bbar * mn$n))
        g.beta   = -sum(Bbar * mn$n * (g/b) * (D * eOverS - lnS / b))
        g.gamma  = -sum(Abar * mn$m * eta + Bbar * mn$n * lnS / b)
        g.omega  = -sum(zoib_omega)
        g.phi    = -sum(zoib_phi)
        if (self$boundary == "constant") {
          # multinomial logit, no predictor: d/dg0 log P0 = 1 - pi0 and
          # d/dg0 log P1 = d/dg0 log Pmid = -pi0 (symmetrically for g1).
          N0 = sum(st$n0); N1 = sum(st$n1); Nt = N0 + N1 + sum(st$nint)
          g.g0 = -(N0 - Nt * cv$P0[1]); g.g1 = -(N1 - Nt * cv$P1[1])
        }

      } else {
        D = self$theta - params['delta']
        mn = private$computeMN(D, params)
        x = private$itemX(item)

        eOverS = mn$e / mn$S
        lnS = log(pmax(mn$S, 1e-300))

        # Boundary quantities from the ACTIVE boundary model.  The threshold
        # derivatives f1..f4 are non-zero only for "twosided": under "constant"
        # the masses do not depend on D, and under "none" there is no boundary
        # component at all, so delta/omega/phi take no boundary score.
        Bf   = .bndProbs(self$boundary, D, om, ph, g, params['g0'], params['g1'])
        P0   = Bf$P0; P1 = Bf$P1; Pmid = Bf$Pmid
        if (self$boundary == "twosided") {
          kappa = om + ph
          s1 = plogis(-kappa - D); s2 = plogis(-om - D)
          s3 = plogis(om - D);     s4 = plogis(kappa - D)
          f1 = s1*(1-s1); f2 = s2*(1-s2); f3 = s3*(1-s3); f4 = s4*(1-s4)
        } else {
          f1 = f2 = f3 = f4 = numeric(length(D))
        }

        left_v  = oi & (x <= self$eps)
        right_v = oi & (x >= 1 - self$eps)
        int_v   = oi & !left_v & !right_v

        zoib_delta = numeric(self$N)
        zoib_delta[left_v]  = (f1[left_v] - f4[left_v]) / P0[left_v]
        zoib_delta[right_v] = (f3[right_v] - f2[right_v]) / P1[right_v]
        zoib_delta[int_v]   = -(f1[int_v] - f4[int_v] + f3[int_v] - f2[int_v]) / Pmid[int_v]

        zoib_omega = numeric(self$N)
        zoib_omega[left_v]  = (-f1[left_v] - f4[left_v]) / P0[left_v]
        zoib_omega[right_v] = (f2[right_v] + f3[right_v]) / P1[right_v]
        zoib_omega[int_v]   = (f1[int_v] + f4[int_v] - f3[int_v] - f2[int_v]) / Pmid[int_v]

        zoib_phi = numeric(self$N)
        zoib_phi[left_v]  = (-f1[left_v] - f4[left_v]) / P0[left_v]
        zoib_phi[int_v]   = (f1[int_v] + f4[int_v]) / Pmid[int_v]

        A = B = numeric(self$N)
        if (any(int_v)) {
          A[int_v] = digamma(mn$m[int_v] + mn$n[int_v]) - digamma(mn$m[int_v]) + log(x[int_v])
          B[int_v] = digamma(mn$m[int_v] + mn$n[int_v]) - digamma(mn$n[int_v]) + log(1 - x[int_v])
        }

        # GBRM scale ratio (see the reduced branch above for the derivation)
        rho_p = params['rho']; g.rho = 0
        if (any(int_v) && (rho_p != 0 || !("rho" %in% private$fixed))) {
          lam = exp(rho_p); xi = x[int_v]
          u = 1 - (1 - lam) * xi; lu = log(u)
          A[int_v] = A[int_v] + rho_p - lu
          B[int_v] = B[int_v] - lu
          g.rho = -sum(mn$m[int_v] - (mn$m[int_v] + mn$n[int_v]) * lam * xi / u)
        }

        g.delta  = -sum(zoib_delta + A * mn$m * (params['v'] - a) + B * mn$n * (params['v'] - g * eOverS))
        g.eta    = -sum(A * mn$m * g)
        g.tau    = -sum(A * mn$m + B * mn$n)
        g.alpha  = -sum(A * mn$m * D)
        g.v      =  sum(D * (A * mn$m + B * mn$n))
        g.beta   = -sum(B * mn$n * (g/b) * (D * eOverS - lnS / b))
        g.gamma  = -sum(A * mn$m * eta + B * mn$n * lnS / b)
        g.omega  = -sum(zoib_omega)
        g.phi    = -sum(zoib_phi)
        if (self$boundary == "constant") {
          N0 = sum(left_v); N1 = sum(right_v); Nt = sum(oi)
          g.g0 = -(N0 - Nt * P0[1]); g.g1 = -(N1 - Nt * P1[1])
        }
      }

      grad = c(delta = g.delta, eta = g.eta, tau = g.tau,
               alpha = g.alpha, beta = g.beta, gamma = g.gamma, v = g.v,
               omega = g.omega, phi = g.phi, rho = g.rho,
               g0 = if (exists("g.g0", inherits = FALSE)) g.g0 else 0,
               g1 = if (exists("g.g1", inherits = FALSE)) g.g1 else 0)

      # Prior gradient (skipped with use.priors = FALSE, matching itemNLL)
      if (isTRUE(self$use.priors)) {
      grad['delta']  = grad['delta']  + (params['delta']  - self$prior.delta$mean)  / self$prior.delta$sd^2
      grad['eta']    = grad['eta']    + (params['eta']    - self$prior.eta$mean)    / self$prior.eta$sd^2
      grad['tau']    = grad['tau']    + (params['tau']    - self$prior.tau$mean)    / self$prior.tau$sd^2
      if (!("alpha" %in% private$fixed))
        grad['alpha'] = grad['alpha'] + (params['alpha'] - self$prior.alpha$mean) / self$prior.alpha$sd^2
      if (!("beta" %in% private$fixed))
        grad['beta'] = grad['beta'] + (params['beta'] - self$prior.beta$mean) / self$prior.beta$sd^2
      if (!("gamma" %in% private$fixed)) {
        ml = self$prior.gamma$meanlog; sl = self$prior.gamma$sdlog
        grad['gamma'] = grad['gamma'] + (sl^2 + log(params['gamma']) - ml) / (sl^2 * params['gamma'])
      }
      if (!("v" %in% private$fixed))
        grad['v'] = grad['v'] + (params['v'] - self$prior.v$mean) / self$prior.v$sd^2
      grad['omega'] = grad['omega'] + (params['omega'] - self$prior.omega$mean) / self$prior.omega$sd^2
      grad['phi']   = grad['phi']   + (params['phi']   - self$prior.phi$mean)   / self$prior.phi$sd^2
      if (!("rho" %in% private$fixed))
        grad['rho'] = grad['rho'] + (params['rho'] - self$prior.rho$mean) / self$prior.rho$sd^2
      if (!("g0" %in% private$fixed)) {
        grad['g0'] = grad['g0'] + (params['g0'] - self$prior.g0$mean) / self$prior.g0$sd^2
        grad['g1'] = grad['g1'] + (params['g1'] - self$prior.g1$mean) / self$prior.g1$sd^2
      }
      }

      # auto-v chain rule: v = (alpha+beta)(gamma+2)/8, so the total derivatives
      # w.r.t. gamma and alpha pick up grad['v'] * dv/d(.) before v's own slot is zeroed.
      if (isTRUE(private$autov)) {
        grad['gamma'] = grad['gamma'] + grad['v'] * (params['alpha'] + params['beta']) / 8
        grad['alpha'] = grad['alpha'] + grad['v'] * (params['gamma'] + 2) / 8
      }

      if (!is.null(private$fixed))
        for (fn in private$fixed) grad[fn] = 0

      grad
    },

    # --- JML ---
    JML = function(fixed = NULL, niter = 2, verbose = TRUE, display = TRUE, ...) {
      private$method = "JML"; private$fixed = fixed
      if (!private$start.config) private$CA(verbose = verbose)
      paramsTable = cbind(delta=self$delta, eta=self$eta, tau=self$tau,
                          alpha=self$alpha, beta=self$beta, gamma=self$gamma, v=self$v,
                          omega=self$omega, phi=self$phi, rho=self$rho,
                          g0=self$g0, g1=self$g1)
      lb = c(delta=-8, eta=-10, tau=-5, alpha=if (isTRUE(private$signed.alpha)) -5 else 0.1, beta=0.1, gamma=0.01, v=0.01, omega=self$omega.lb, phi=0.1, rho=-4, g0=-12, g1=-12)
      ub = c(delta=8,  eta=10,  tau=5,  alpha=5,   beta=5,   gamma=10,   v=5,    omega=10,  phi=10, rho=4, g0=6, g1=6)

      for (iter in 1:niter) {
        for (item in 1:self$p) {
          if (verbose && private$inplace()) private$progressLine(sprintf('  JML cycle %d/%d | item %2d/%d', iter, niter, item, self$p))
          params = as.numeric(paramsTable[item, ]); names(params) = private$pnames
          lb.i = lb; ub.i = ub
          if (!is.null(fixed)) for (fn in fixed) { lb.i[fn] = params[fn]; ub.i[fn] = params[fn] }
          newpar = tryCatch(
            optim(params, private$itemNLL,
                  if (self$boundary %in% c("twosided", "constant")) private$itemGradient
                  else function(pp, item, use.posterior)
                         .numGrad12(pp, private$itemNLL, item, use.posterior,
                                    free = c(.PN9, setdiff(c("rho","g0","g1"), private$fixed))),
                  method = "L-BFGS-B", lower = lb.i, upper = ub.i,
                  control = list(maxit = 10), item = item, use.posterior = FALSE),
            error = function(e) list(par = params))
          if (!is.null(newpar$par) && length(newpar$par) == length(private$pnames))
            paramsTable[item, ] = as.numeric(newpar$par)
        }
        self$delta = paramsTable[,"delta"]; self$eta = paramsTable[,"eta"]
        self$tau = paramsTable[,"tau"]; self$alpha = paramsTable[,"alpha"]
        self$beta = paramsTable[,"beta"]; self$gamma = paramsTable[,"gamma"]
        self$v = paramsTable[,"v"]; self$omega = paramsTable[,"omega"]
        self$phi = paramsTable[,"phi"]

        if (verbose) private$progressLine(sprintf('  JML cycle %d/%d | person scores', iter, niter))
        private$JML.theta()
        if (!("delta" %in% fixed)) {
          m = mean(self$theta); self$theta = self$theta - m
          self$delta = self$delta - m; paramsTable[,"delta"] = self$delta
        }
      }
    },

    # --- Newton-Raphson theta update (MAP with N(0,1) prior) ---
    # ZOIB score for theta uses D directly: opposite signs on each side.
    JML.theta = function(tol = 1e-4, itmax = 30) {
      for (k in 1:itmax) {
        deriv1 = numeric(self$N)
        deriv2 = numeric(self$N)
        for (j in 1:self$p) {
          D = self$theta - self$delta[j]
          params = private$parVec(j)
          mn = private$computeMN(D, params)
          a = params['alpha']; b = params['beta']; g = params['gamma']; vv = params['v']
          om = params['omega']; ph = params['phi']

          oj = private$obs[, j]; x = self$x[, j]
          eOverS = mn$e / mn$S

          kappa = om + ph
          s1 = plogis(-kappa - D); s2 = plogis(-om - D)
          s3 = plogis(om - D);     s4 = plogis(kappa - D)
          P0   = pmax(s1 + 1 - s4, 1e-300)
          P1   = pmax(s3 - s2, 1e-300)
          Pmid = pmax((s2 - s1) + (s4 - s3), 1e-300)

          f1 = s1*(1-s1); f2 = s2*(1-s2); f3 = s3*(1-s3); f4 = s4*(1-s4)

          left_v  = oj & (x <= self$eps)
          right_v = oj & (x >= 1 - self$eps)
          int_v   = oj & !left_v & !right_v

          # ZOIB score for theta = d(log P)/dD.  Kept under every boundary model
          # on purpose: JML.theta only supplies the EM start (see the note on
          # the Hessian below), and ML.theta / thetaObsInfo drop the term
          # where the likelihood has none.
          zoib_score = numeric(self$N)
          zoib_score[left_v]  = (-f1[left_v] + f4[left_v]) / P0[left_v]
          zoib_score[right_v] = (-f3[right_v] + f2[right_v]) / P1[right_v]
          zoib_score[int_v]   = (f1[int_v] - f4[int_v] + f3[int_v] - f2[int_v]) / Pmid[int_v]

          # Beta score for interior
          A = B = numeric(self$N)
          if (any(int_v)) {
            A[int_v] = digamma(mn$m[int_v] + mn$n[int_v]) - digamma(mn$m[int_v]) + log(x[int_v])
            B[int_v] = digamma(mn$m[int_v] + mn$n[int_v]) - digamma(mn$n[int_v]) + log(1 - x[int_v])
          }
          # Scale ratio (GBRM): the interior log-density gains
          # m rho - (m+n) log u, u = 1 - (1 - e^rho) x, which does not depend on
          # theta except through m and n, so d/dm gains (rho - log u) and d/dn
          # gains (-log u); the curvature terms below are unchanged.
          rho_p = params['rho']
          if (rho_p != 0 && any(int_v)) {
            lu = log(1 - (1 - exp(rho_p)) * x[int_v])
            A[int_v] = A[int_v] + rho_p - lu
            B[int_v] = B[int_v] - lu
          }

          dm = mn$m * (a - vv)
          dn = mn$n * (g * eOverS - vv)

          deriv1 = deriv1 + zoib_score + A * dm + B * dn

          # Hessian: Beta expected info + ZOIB OPG for boundary obs
          tri.mn = trigamma(mn$m + mn$n)
          beta_hess = dm^2 * (tri.mn - trigamma(mn$m)) +
                      dn^2 * (tri.mn - trigamma(mn$n)) +
                      2 * dm * dn * tri.mn
          # La courbure Beta ne concerne que les reponses interieures observees:
          # les reponses aux bornes sont portees par zoib_hess, et les donnees
          # manquantes ne doivent rien apporter du tout.
          # NB: the interior mask (beta_hess[!int_v] = 0, applied in ML.theta and
          # thetaObsInfo) is deliberately NOT applied here.  JML.theta only supplies
          # the starting values handed to EM; masking it moves the EM start and lands
          # on a neighbouring optimum (ell 309.6 instead of the reported 312.4 on the
          # SCS data).

          zoib_hess = numeric(self$N)
          zoib_hess[left_v]  = -zoib_score[left_v]^2
          zoib_hess[right_v] = -zoib_score[right_v]^2

          deriv2 = deriv2 + beta_hess + zoib_hess
        }
        deriv1 = deriv1 - self$theta  # MAP prior N(0,1)
        deriv2 = deriv2 - 1
        deriv2 = pmin(deriv2, -1e-6)
        step = -deriv1 / deriv2
        step = pmax(pmin(step, 1.0), -1.0)
        self$theta = pmax(pmin(self$theta + step, 6), -6)
        if (max(abs(step)) < tol) break
      }
    },

    # Information observee pour theta, en une passe et sans prior: c'est
    # -d2 logL / dtheta2 evaluee aux estimations courantes. Seules les reponses
    # interieures observees contribuent a la courbure Beta; les reponses aux
    # bornes passent par le terme ZOIB.
    thetaObsInfo = function() {
      deriv2 = numeric(self$N)
      for (j in 1:self$p) {
        D = self$theta - self$delta[j]
        params = private$parVec(j)
        mn = private$computeMN(D, params)
        a = params['alpha']; g = params['gamma']; vv = params['v']
        om = params['omega']; ph = params['phi']
        oj = private$obs[, j]; x = self$x[, j]
        eOverS = mn$e / mn$S

        kappa = om + ph
        s1 = plogis(-kappa - D); s2 = plogis(-om - D)
        s3 = plogis(om - D);     s4 = plogis(kappa - D)
        P0   = pmax(s1 + 1 - s4, 1e-300)
        P1   = pmax(s3 - s2, 1e-300)
        Pmid = pmax((s2 - s1) + (s4 - s3), 1e-300)
        f1 = s1*(1-s1); f2 = s2*(1-s2); f3 = s3*(1-s3); f4 = s4*(1-s4)

        left_v  = oj & (x <= self$eps)
        right_v = oj & (x >= 1 - self$eps)
        int_v   = oj & !left_v & !right_v

        zoib_score = numeric(self$N)
        zoib_score[left_v]  = (-f1[left_v] + f4[left_v]) / P0[left_v]
        zoib_score[right_v] = (-f3[right_v] + f2[right_v]) / P1[right_v]
        zoib_score[int_v]   = (f1[int_v] - f4[int_v] + f3[int_v] - f2[int_v]) / Pmid[int_v]
        # The boundary term is part of the likelihood only under the two-sided
        # model; under "none" there is no boundary component, and under
        # "constant" the boundary masses do not depend on theta, so neither
        # contributes to the person score or curvature.
        if (self$boundary != "twosided") zoib_score[] = 0

        dm = mn$m * (a - vv)
        dn = mn$n * (g * eOverS - vv)
        tri.mn = trigamma(mn$m + mn$n)
        beta_hess = dm^2 * (tri.mn - trigamma(mn$m)) +
                    dn^2 * (tri.mn - trigamma(mn$n)) +
                    2 * dm * dn * tri.mn
        beta_hess[!int_v] = 0

        zoib_hess = numeric(self$N)
        zoib_hess[left_v]  = -zoib_score[left_v]^2
        zoib_hess[right_v] = -zoib_score[right_v]^2

        deriv2 = deriv2 + beta_hess + zoib_hess
      }
      -deriv2
    },

    # --- Final ML theta estimation (no prior) ---
    ML.theta = function(tol = 1e-4, itmax = 50) {
      for (k in 1:itmax) {
        deriv1 = numeric(self$N)
        deriv2 = numeric(self$N)
        for (j in 1:self$p) {
          D = self$theta - self$delta[j]
          params = private$parVec(j)
          mn = private$computeMN(D, params)
          a = params['alpha']; b = params['beta']; g = params['gamma']; vv = params['v']
          om = params['omega']; ph = params['phi']

          oj = private$obs[, j]; x = self$x[, j]
          eOverS = mn$e / mn$S

          kappa = om + ph
          s1 = plogis(-kappa - D); s2 = plogis(-om - D)
          s3 = plogis(om - D);     s4 = plogis(kappa - D)
          P0   = pmax(s1 + 1 - s4, 1e-300)
          P1   = pmax(s3 - s2, 1e-300)
          Pmid = pmax((s2 - s1) + (s4 - s3), 1e-300)

          f1 = s1*(1-s1); f2 = s2*(1-s2); f3 = s3*(1-s3); f4 = s4*(1-s4)

          left_v  = oj & (x <= self$eps)
          right_v = oj & (x >= 1 - self$eps)
          int_v   = oj & !left_v & !right_v

          zoib_score = numeric(self$N)
          zoib_score[left_v]  = (-f1[left_v] + f4[left_v]) / P0[left_v]
          zoib_score[right_v] = (-f3[right_v] + f2[right_v]) / P1[right_v]
          zoib_score[int_v]   = (f1[int_v] - f4[int_v] + f3[int_v] - f2[int_v]) / Pmid[int_v]
          # The boundary term is part of the likelihood only under the two-sided
          # model; under "none" there is no boundary component, and under
          # "constant" the boundary masses do not depend on theta, so neither
          # contributes to the person score or curvature.
          if (self$boundary != "twosided") zoib_score[] = 0

          A = B = numeric(self$N)
          if (any(int_v)) {
            A[int_v] = digamma(mn$m[int_v] + mn$n[int_v]) - digamma(mn$m[int_v]) + log(x[int_v])
            B[int_v] = digamma(mn$m[int_v] + mn$n[int_v]) - digamma(mn$n[int_v]) + log(1 - x[int_v])
          }
          # Scale ratio (GBRM): the interior log-density gains
          # m rho - (m+n) log u, u = 1 - (1 - e^rho) x, which does not depend on
          # theta except through m and n, so d/dm gains (rho - log u) and d/dn
          # gains (-log u); the curvature terms below are unchanged.
          rho_p = params['rho']
          if (rho_p != 0 && any(int_v)) {
            lu = log(1 - (1 - exp(rho_p)) * x[int_v])
            A[int_v] = A[int_v] + rho_p - lu
            B[int_v] = B[int_v] - lu
          }

          dm = mn$m * (a - vv)
          dn = mn$n * (g * eOverS - vv)

          deriv1 = deriv1 + zoib_score + A * dm + B * dn

          tri.mn = trigamma(mn$m + mn$n)
          beta_hess = dm^2 * (tri.mn - trigamma(mn$m)) +
                      dn^2 * (tri.mn - trigamma(mn$n)) +
                      2 * dm * dn * tri.mn
          # La courbure Beta ne concerne que les reponses interieures observees:
          # les reponses aux bornes sont portees par zoib_hess, et les donnees
          # manquantes ne doivent rien apporter du tout.
          beta_hess[!int_v] = 0

          zoib_hess = numeric(self$N)
          zoib_hess[left_v]  = -zoib_score[left_v]^2
          zoib_hess[right_v] = -zoib_score[right_v]^2

          deriv2 = deriv2 + beta_hess + zoib_hess
        }
        deriv2 = pmin(deriv2, -1e-6)
        step = -deriv1 / deriv2
        step = pmax(pmin(step, 1.0), -1.0)
        self$theta = pmax(pmin(self$theta + step, 6), -6)
        if (max(abs(step)) < tol) break
      }
    },

    # --- EM ---
    Lijk = function(log = FALSE) {
      # Log-likelihood of every response at every grid node.  For item j the
      # shape parameters and boundary masses are K-vectors (they depend on the
      # node only), so the Beta log-density factorises as
      #   (m_k - 1) log x_i + (n_k - 1) log(1 - x_i) - lbeta(m_k, n_k):
      # two rank-one products per item, with the special functions evaluated
      # on the K nodes only.
      P = array(0, c(self$N, self$p, self$K))
      for (j in 1:self$p) {
        params = private$parVec(j)
        D  = self$theta.k - params['delta']
        mn = private$computeMN(D, params)
        B  = .bndProbs(self$boundary, D, params['omega'], params['phi'], params['gamma'],
                      params['g0'], params['g1'])
        oj = private$obs[, j]; x = private$itemX(j)
        left  = oj & (x <= self$eps); right = oj & (x >= 1 - self$eps)
        int   = oj & !left & !right
        LL = matrix(0, self$N, self$K)
        if (any(int)) {
          lb = lgamma(mn$m) + lgamma(mn$n) - lgamma(mn$m + mn$n)
          LL[int, ] = outer(log(x[int]), mn$m - 1) + outer(log(1 - x[int]), mn$n - 1) +
                      matrix(log(B$Pmid) - lb + mn$m * params['rho'],
                             sum(int), self$K, byrow = TRUE)
          if (params['rho'] != 0)   # GBRM: - (m+n) log(1 - (1-lambda) x)
            LL[int, ] = LL[int, ] -
              outer(log1p(-(1 - exp(params['rho'])) * x[int]), mn$m + mn$n)
        }
        if (any(left))  LL[left, ]  = matrix(log(B$P0), sum(left),  self$K, byrow = TRUE)
        if (any(right)) LL[right, ] = matrix(log(B$P1), sum(right), self$K, byrow = TRUE)
        P[, j, ] = LL
      }
      P[!is.finite(P)] = -700
      if (!log) P = exp(P)
      P
    },

    # Sum over items of the node-wise log-likelihoods: the N x K matrix the
    # E-step needs, accumulated item by item (no N x p x K array).
    logLikGrid = function() {
      LLsum = matrix(0, self$N, self$K)
      for (j in 1:self$p) {
        params = private$parVec(j)
        D  = self$theta.k - params['delta']
        mn = private$computeMN(D, params)
        B  = .bndProbs(self$boundary, D, params['omega'], params['phi'], params['gamma'],
                      params['g0'], params['g1'])
        oj = private$obs[, j]; x = private$itemX(j)
        left  = oj & (x <= self$eps); right = oj & (x >= 1 - self$eps)
        int   = oj & !left & !right
        LL = matrix(0, self$N, self$K)
        if (any(int)) {
          lb = lgamma(mn$m) + lgamma(mn$n) - lgamma(mn$m + mn$n)
          LL[int, ] = outer(log(x[int]), mn$m - 1) + outer(log(1 - x[int]), mn$n - 1) +
                      rep(log(B$Pmid) - lb + mn$m * params['rho'], each = sum(int))
          if (params['rho'] != 0)   # GBRM: - (m+n) log(1 - (1-lambda) x)
            LL[int, ] = LL[int, ] -
              outer(log1p(-(1 - exp(params['rho'])) * x[int]), mn$m + mn$n)
        }
        if (any(left))  LL[left, ]  = rep(log(B$P0), each = sum(left))
        if (any(right)) LL[right, ] = rep(log(B$P1), each = sum(right))
        LL[!is.finite(LL)] = -700
        LLsum = LLsum + LL
      }
      LLsum
    },

    # Marginal log-likelihood at the current parameters, orientations and prior.
    # This is the objective $OrientationSearch() hill-climbs; acceptance is
    # decided on THIS quantity, never on the M-step's conditional objective.
    marginalLL = function() {
      P.ijk = private$Lijk(log = TRUE)
      log.lik = tensor::tensor(P.ijk, rep(1, self$p), 2, 1)
      log.max = apply(log.lik, 1, max)
      PM = private$priorMatrix()
      post = if (is.null(PM)) exp(log.lik - log.max) %*% diag(self$pi.k)
             else exp(log.lik - log.max) * PM
      sum(log.max + log(pmax(rowSums(post), 1e-300)))
    },

    setPrior = function(type = "gaussian", mu = 0, sigma = 1, theta.lim = c(-6, 6), K = 81) {
      if (type == "gaussian") {
        brks = seq(theta.lim[1], theta.lim[2], length = K+1)
        self$pi.k = diff(pnorm(brks, mu, sigma)); self$pi.k = self$pi.k / sum(self$pi.k)
        mids = (brks[1:K] + brks[2:(K+1)]) / 2
        m = sum(mids * self$pi.k); mids = mids - m
        s = sqrt(sum(mids^2 * self$pi.k))
        self$theta.k = mids / s * sigma + mu
      } else {
        self$theta.k = seq(private$theta.lim[1], private$theta.lim[2], length = self$K)
        breaks = c(-50, (self$theta.k[-self$K] + self$theta.k[-1]) / 2, 50)
        self$pi.k = hist(pmax(pmin(self$theta, 49), -49), breaks = breaks, plot = FALSE)$counts
        self$pi.k = pmax(self$pi.k, 1e-6); self$pi.k = self$pi.k / sum(self$pi.k)
      }
    },

    EM = function(fixed = NULL, prior = "gaussian", tol = 0.01, tmax = 300,
                  verbose = TRUE, display = TRUE, K = 81, auto.v = FALSE, ...) {
      private$method = "EM"; private$fixed = fixed; self$K = K
      # cycle index at which this EM run starts (the stage boundaries, for the
      # convergence plot: the log-likelihood jumps when constraints are released)
      private$stage.breaks = c(private$stage.breaks, length(private$logLik))
      if (!private$start.config) private$CA(verbose = verbose)

      paramsTable = cbind(delta=self$delta, eta=self$eta, tau=self$tau,
                          alpha=self$alpha, beta=self$beta, gamma=self$gamma, v=self$v,
                          omega=self$omega, phi=self$phi, rho=self$rho,
                          g0=self$g0, g1=self$g1)
      private$setPrior(prior, K = K); ones = rep(1, self$p)

      lb = c(delta=-8, eta=-10, tau=-5, alpha=if (isTRUE(private$signed.alpha)) -5 else 0.1, beta=0.1, gamma=0.01, v=0.01, omega=self$omega.lb, phi=0.1, rho=-4, g0=-12, g1=-12)
      ub = c(delta=8,  eta=10,  tau=5,  alpha=5,   beta=5,   gamma=10,   v=5,    omega=10,  phi=10, rho=4, g0=6, g1=6)

      control = list(maxit = self$mstep.maxit); prev.mll = -Inf
      # One item update (M-step) given the current posterior; returns the new
      # 9-vector or the old one if optim fails.
      updateItem = function(item, params) {
        lb.i = lb; ub.i = ub
        if (!is.null(fixed)) for (fn in fixed) { lb.i[fn] = params[fn]; ub.i[fn] = params[fn] }
        newpar = tryCatch(
          optim(params, private$itemNLL,
                if (self$boundary %in% c("twosided", "constant")) private$itemGradient
                else function(pp, item, use.posterior)
                       .numGrad12(pp, private$itemNLL, item, use.posterior,
                                  free = c(.PN9, setdiff(c("rho","g0","g1"), private$fixed))),
                method = "L-BFGS-B", lower = lb.i, upper = ub.i,
                control = control, item = item, use.posterior = TRUE),
          error = function(e) list(par = params))
        if (!is.null(newpar$par) && length(newpar$par) == length(private$pnames)) as.numeric(newpar$par) else as.numeric(params)
      }
      # Joint update of the columns of one item observed in several groups.
      # Parameters named in tie$shared take a single value across the columns;
      # the others are free per column.  Objective and gradient are the sums of
      # the per-column ones (analytic gradient for every boundary model).
      updateTied = function(tie, pars) {
        cols = tie$cols; nc = length(cols)
        free = setdiff(private$pnames, fixed)
        sh = intersect(tie$shared, free); sp = setdiff(free, sh)
        P0 = lapply(cols, function(cc) pars[[cc]])
        build = function(x) lapply(seq_len(nc), function(i) {
          q = P0[[i]]
          if (length(sh)) q[sh] = x[seq_along(sh)]
          if (length(sp)) q[sp] = x[length(sh) + (i - 1) * length(sp) + seq_along(sp)]
          q })
        x0 = c(P0[[1]][sh], unlist(lapply(P0, function(q) q[sp])))
        lo = c(lb[sh], rep(lb[sp], nc)); hi = c(ub[sh], rep(ub[sp], nc))
        fn = function(x) { Q = build(x)
          sum(vapply(seq_len(nc), function(i) private$itemNLL(Q[[i]], cols[i], TRUE), numeric(1))) }
        gr = function(x) { Q = build(x)
          G = lapply(seq_len(nc), function(i) private$itemGradient(Q[[i]], cols[i], TRUE))
          c(if (length(sh)) Reduce(`+`, lapply(G, function(g) g[sh])),
            unlist(lapply(G, function(g) g[sp]))) }
        r = tryCatch(optim(unname(x0), fn, gr, method = "L-BFGS-B", lower = unname(lo),
                           upper = unname(hi), control = control),
                     error = function(e) { warning("tied M-step failed: ", conditionMessage(e)); NULL })
        lapply(if (is.null(r)) P0 else build(r$par), as.numeric)
      }
      mstep = function(paramsTable) {
        pars = lapply(1:self$p, function(item) { v = as.numeric(paramsTable[item, ]); names(v) = private$pnames; v })
        tied = if (is.null(self$ties)) integer(0) else unlist(lapply(self$ties, `[[`, "cols"))
        single = setdiff(1:self$p, tied)
        cores = min(self$mc.cores, self$p)
        new = vector("list", self$p)
        new[single] = if (cores > 1 && .Platform$OS.type != "windows")
                parallel::mclapply(single, function(item) updateItem(item, pars[[item]]), mc.cores = cores)
              else lapply(single, function(item) updateItem(item, pars[[item]]))
        for (tie in self$ties) {
          out = updateTied(tie, pars)
          for (i in seq_along(tie$cols)) new[[tie$cols[i]]] = out[[i]]
        }
        for (item in 1:self$p) paramsTable[item, ] = new[[item]]
        paramsTable
      }

      # E-step at the current item parameters: posterior over the grid (side
      # effect) and the marginal log-likelihood (returned).
      setPars = function(pt) {
        self$delta = pt[,"delta"]; self$eta = pt[,"eta"]; self$tau = pt[,"tau"]
        self$alpha = pt[,"alpha"]; self$beta = pt[,"beta"]; self$gamma = pt[,"gamma"]
        self$v = pt[,"v"]; self$omega = pt[,"omega"]; self$phi = pt[,"phi"]
        if ("rho" %in% colnames(pt)) self$rho = pt[,"rho"]
        if ("g0" %in% colnames(pt)) { self$g0 = pt[,"g0"]; self$g1 = pt[,"g1"] }
      }
      estep = function() {
        log.lik = private$logLikGrid()
        log.max = apply(log.lik, 1, max)
        PM = private$priorMatrix()
        private$posterior = if (is.null(PM)) exp(log.lik - log.max) %*% diag(self$pi.k)
                            else exp(log.lik - log.max) * PM
        row.sums = rowSums(private$posterior)
        mll = sum(log.max + log(pmax(row.sums, 1e-300)))
        private$posterior = private$posterior / row.sums
        private$post.version = private$post.version + 1L
        if (!is.null(PM)) private$updateGroupPrior()
        if (prior == "empirical") self$pi.k = pmax(colMeans(private$posterior), 1e-6)
        private$logLik = c(private$logLik, mll)
        mll
      }
      # auto-v: recompute v = (alpha+beta)(gamma+2)/8 after each M-step, so the
      # analytic gradient (which treats v as fixed within the step) stays valid and
      # the converged fit satisfies the constraint exactly.
      postM = function(pt) {
        if (auto.v) pt[,"v"] = (pt[,"alpha"] + pt[,"beta"]) * (pt[,"gamma"] + 2) / 8
        pt
      }
      LB = matrix(lb, self$p, length(private$pnames), byrow = TRUE)
      UB = matrix(ub, self$p, length(private$pnames), byrow = TRUE)
      t.start = Sys.time(); prev.table = paramsTable

      for (iter in 1:tmax) {
        if (display && !is.null(self$true.par)) self$Plot(type = "erf")

        if (!isTRUE(self$accelerate)) {
          mll = estep()
          paramsTable = postM(mstep(paramsTable)); setPars(paramsTable)
        } else {
          # SQUAREM (Varadhan & Roland, 2008), scheme S3, with a monotonicity
          # safeguard on the marginal log-likelihood: two EM cycles give p1, p2;
          # extrapolate to pe; keep F(pe) if it does not decrease the objective,
          # otherwise fall back to p2.
          p0 = paramsTable
          mll0 = estep(); p1 = postM(mstep(p0)); setPars(p1)
          mll1 = estep(); p2 = postM(mstep(p1)); setPars(p2)
          r = p1 - p0; vv = (p2 - p1) - r
          a = -sqrt(sum(r^2)) / sqrt(sum(vv^2))
          if (!is.finite(a) || a > -1) a = -1
          pe = pmin(pmax(p0 - 2 * a * r + a^2 * vv, LB), UB)
          mll2 = estep()                       # objective at p2 (posterior at p2)
          setPars(pe); mlle = estep()          # objective at the extrapolated point
          if (is.finite(mlle) && mlle >= mll2) {
            paramsTable = postM(mstep(pe)); setPars(paramsTable); mll = mlle
          } else {
            paramsTable = p2; setPars(p2); mll = estep()
          }
        }

        self$theta = as.vector(private$posterior %*% self$theta.k)

        mll.change = mll - prev.mll
        max.change = max(abs(paramsTable - prev.table)); prev.table = paramsTable
        if (verbose) {
          # one line, rewritten in place at each cycle (as in mirt)
          private$progressLine(sprintf("  EM %3d | logLik %10.3f | change %+9.4f | max|dpar| %7.5f | %5.1fs",
                      iter, mll, if (is.finite(prev.mll)) mll.change else NA_real_, max.change,
                      as.numeric(difftime(Sys.time(), t.start, units = "secs"))))
        }
        if (iter > 1 && abs(mll.change) < tol) {
          if (verbose) { private$progressEnd(); cat(sprintf("  Converged after %d cycles (|change| < %g).\n", iter, tol)) }
          private$converged = TRUE; break
        }
        prev.mll = mll
      }
      if (!private$converged && verbose)
        { private$progressEnd(); cat(sprintf("  Stopped at the maximum of %d cycles (last change %+.4f).\n", tmax, mll.change)) }
    },

    Simulate = function(N = 300, p = 15, delta = NULL, eta = NULL, tau = NULL,
                        alpha = NULL, beta = NULL, gamma = NULL, v = NULL,
                        omega = NULL, phi = NULL, rho = NULL,
                        g0 = NULL, g1 = NULL,
                        delta.lim = c(-2, 2), eta.lim = c(-1, 1), tau.lim = c(-2, 1)) {
      theta = sort(rnorm(N)); theta = as.vector(scale(theta))
      if (is.null(delta))  delta  = seq(delta.lim[1], delta.lim[2], length = p)
      if (is.null(eta))    eta    = runif(p, eta.lim[1], eta.lim[2])
      if (is.null(tau))    tau    = runif(p, tau.lim[1], tau.lim[2])
      if (is.null(alpha))  alpha  = rep(1, p)
      if (is.null(beta))   beta   = rep(1, p)
      if (is.null(gamma))  gamma  = rep(2, p)
      if (is.null(v))      v      = rep(1, p)
      if (is.null(omega))  omega  = rep(1, p)
      if (is.null(phi))    phi    = rep(2, p)
      if (is.null(rho))    rho    = rep(0, p)
      if (any(rho != 0) && any(gamma != 0, eta != 0))
        stop("`rho` applies to the cumulative model only (gamma = 0, eta = 0)")
      if (is.null(g0))     g0     = rep(-3, p)
      if (is.null(g1))     g1     = rep(-3, p)
      p = length(delta); self$x = matrix(0, N, p)
      for (j in 1:p) {
        params = c(delta[j], eta[j], tau[j], alpha[j], beta[j], gamma[j], v[j],
                   omega[j], phi[j], rho[j], g0[j], g1[j])
        names(params) = private$pnames
        D = theta - delta[j]
        mn = private$computeMN(D, params)
        # Boundary masses from the SAME dispatcher used in estimation, so the DGP
        # matches self$boundary: "twosided" -> ZOIB masses (identical to before),
        # "none" -> P0 = P1 = 0, i.e. a pure Beta with no exact 0/1 responses.
        B = .bndProbs(self$boundary, D, omega[j], phi[j], gamma[j], g0[j], g1[j])
        P0 = B$P0; P1 = B$P1
        for (i in 1:N) {
          u = runif(1)
          if (u < P0[i]) {
            self$x[i, j] = 0
          } else if (u < 1 - P1[i]) {
            tt = rbeta(1, max(mn$m[i], 1e-300), max(mn$n[i], 1e-300))
            # GBRM: push the Beta variate through the scale-ratio map (identity
            # at rho = 0, so the Beta models simulate exactly as before)
            self$x[i, j] = if (rho[j] == 0) tt else {
              lam = exp(rho[j]); tt / (tt + lam * (1 - tt))
            }
          } else {
            self$x[i, j] = 1
          }
        }
      }
      colnames(self$x) = paste0("Item", 1:p)
      self$N = N; self$p = p
      self$true.par = list(theta=theta, delta=delta, eta=eta, tau=tau,
                           alpha=alpha, beta=beta, gamma=gamma, v=v,
                           omega=omega, phi=phi, rho=rho, g0=g0, g1=g1)
      private$logLik = NULL
    },

    CA = function(verbose = TRUE) {
      if (verbose) cat("  Correspondence analysis initialization...\n")

      # corresp() rejects a table with an all-zero row or column, which occurs
      # whenever a respondent uses the minimum on every item (or an item is never
      # endorsed).  Such cases are given a neutral profile for the START ONLY --
      # the likelihood itself handles them normally -- so that a single such
      # respondent cannot abort estimation.  Data without empty margins are
      # untouched, so this does not alter any existing fit.
      Xca = self$x
      bad.r = rowSums(Xca) == 0; bad.c = colSums(Xca) == 0
      if (any(bad.r) || any(bad.c)) {
        if (verbose) cat(sprintf("    %d empty row(s), %d empty column(s): neutral start profile\n",
                                 sum(bad.r), sum(bad.c)))
        if (any(bad.r)) Xca[bad.r, ] = matrix(colMeans(self$x), sum(bad.r), self$p, byrow = TRUE)
        if (any(bad.c)) Xca[, bad.c] = rowMeans(self$x)
        if (any(rowSums(Xca) == 0) || any(colSums(Xca) == 0))
          Xca[Xca == 0] = private$small     # degenerate all-zero matrix
      }
      suppressWarnings({ cc = MASS::corresp(Xca) })
      if (is.null(self$theta)) self$theta = unname(cc$rscore)
      m = mean(self$theta); s = sd(self$theta)
      self$theta = (self$theta - m) / s
      self$theta = pmax(pmin(self$theta, 6), -6)
      if (is.null(self$delta)) {
        self$delta = unname((cc$cscore - m) / s)
        self$delta = pmax(pmin(self$delta, 6), -6)
      }

      if (!is.null(self$true.par)) {
        if (cor(self$theta, self$true.par$theta) < 0) {
          self$theta = -self$theta; self$delta = -self$delta
        }
      } else if (!is.null(self$direction)) {
        if (is.numeric(self$direction)) {
          sel.d = !is.na(self$direction) & seq_along(self$direction) <= self$N
          if (sum(sel.d) > 2 && cor(self$theta[sel.d], self$direction[sel.d]) < 0) {
            if (verbose) cat("  Flipping to align with direction vector...\n")
            self$theta = -self$theta; self$delta = -self$delta
          }
        } else if (isTRUE(self$direction)) {
          if (verbose) cat("  Applying directional constraint (flip)...\n")
          self$theta = -self$theta; self$delta = -self$delta
        }
      }

      if (is.null(self$eta)) self$eta = rep(0, self$p)
      if (is.null(self$rho)) self$rho = rep(0, self$p)
      if (is.null(self$g0)) self$g0 = rep(-3, self$p)
      if (is.null(self$g1)) self$g1 = rep(-3, self$p)
      if (is.null(self$tau))    self$tau    = rep(0, self$p)
      if (is.null(self$alpha))  self$alpha  = rep(1, self$p)
      if (is.null(self$beta))   self$beta   = rep(1, self$p)
      if (is.null(self$gamma))  self$gamma  = rep(2, self$p)
      if (is.null(self$v))      self$v      = rep(1, self$p)

      if (is.null(self$omega)) {
        p0 = p1 = numeric(self$p)
        for (j in 1:self$p) {
          oj = private$obs[, j]
          p0[j] = mean(private$itemX(j)[oj] <= self$eps)
          p1[j] = mean(private$itemX(j)[oj] >= 1 - self$eps)
        }
        # omega from P(X=1) at D=0: 2*plogis(omega)-1 ~ p1
        self$omega = pmax(qlogis(pmax(pmin(p1, 0.4), 0.005) / 2 + 0.5), 0.3)
        # kappa from P(X=0) at D=0: 2*plogis(-kappa) ~ p0
        kappa_est = pmax(-qlogis(pmax(pmin(p0, 0.45), 0.005) / 2), 0.5)
        self$phi = pmax(kappa_est - self$omega, 0.3)
        if (verbose) cat(sprintf("  ZOIB init: boundary proportions %.1f%% left, %.1f%% right\n",
                                  100*mean(p0), 100*mean(p1)))
      }
      private$start.config = TRUE
    },

    jointLogLikelihood = function() {
      ll = 0
      for (j in 1:self$p) {
        oj = private$obs[, j]
        params = private$parVec(j)
        D = self$theta - params['delta']
        mn = private$computeMN(D, params)
        lj = private$zoibLogLik(self$x[, j], mn$m, mn$n, D, params['omega'],
                                params['phi'], params['gamma'], params['rho'],
                                params['g0'], params['g1'])
        ll = ll + sum(lj[oj])
      }
      ll
    },

    detectFixed = function() {
      if (!is.null(private$fixed) && length(private$fixed) > 0) return(private$fixed)
      fixed = character(0)
      if (length(unique(self$alpha)) == 1) fixed = c(fixed, "alpha")
      if (length(unique(self$beta))  == 1) fixed = c(fixed, "beta")
      fixed
    },

    # Free-parameter count for AIC/BIC: free item parameters (per item x p) plus
    # estimated latent-distribution hyperparameters (0 for a fixed Gaussian
    # metric, K-1 for an empirical latent distribution, or self$latent.npar).
    # omega/phi drop out when boundary = "none" (unidentified without a boundary).
    nfree = function(latent = NULL) {
      free = setdiff(private$pnames, private$detectFixed())
      per.item = length(free)
      # count only the boundary parameters the active boundary model uses
      drop = character(0)
      if (self$boundary != "twosided") drop = c(drop, "omega", "phi")
      if (self$boundary != "constant") drop = c(drop, "g0", "g1")
      per.item = per.item - sum(drop %in% free)
      k.item = per.item * self$p
      # a parameter shared by the columns of a tied item is counted once
      counted = setdiff(free, drop)
      for (tie in self$ties)
        k.item = k.item - (length(tie$cols) - 1L) * length(intersect(tie$shared, counted))
      k.lat = if (!is.null(latent)) latent
              else if (!is.null(self$latent.npar)) self$latent.npar
              else if (isTRUE(private$prior.type == "gaussian")) 0L
              else max(self$K - 1L, 0L)
      # mean and SD of the latent trait in each non-reference group
      if (!is.null(self$group)) k.lat = k.lat + 2L * (length(self$group.mu) - 1L) +
                                        as.integer(isTRUE(self$free.sigma))
      list(total = k.item + k.lat, item = k.item, latent = k.lat, per.item = per.item)
    },

    # Full expected Fisher information for one item (10 x 10).
    # Structure: I = I_beta(Pmid-weighted, 7x7) + I_zoib(delta/omega/phi block)
    #            + the GBRM scale-ratio row/column (rho).
    # Shape params are ZOIB-decoupled: cross-terms with omega/phi are zero,
    # and so is rho (the boundary probabilities do not depend on it).
    #
    # GBRM block.  Writing lambda = exp(rho) and u = 1 - (1-lambda) x, the
    # identity  lambda x / u = T  with  T ~ Beta(m, n)  (T is the latent Beta
    # variate of W = T / (T + lambda (1-T))) reduces the three scores to
    #   s_m = psi(m+n) - psi(m) + log T,  s_n = psi(m+n) - psi(n) + log(1-T),
    #   s_rho = m - (m+n) T,
    # whence, using Cov(log T, T) = n/(m+n)^2 and Var(T) = mn/((m+n)^2(m+n+1)),
    #   I_rho,rho = m n / (m+n+1),  I_m,rho = -n/(m+n),  I_n,rho = m/(m+n).
    ExpectedInfo = function(item) {
      params = private$parVec(item)
      a = params['alpha']; b = params['beta']; g = params['gamma']
      eta_p = params['eta']; vv = params['v']
      om = params['omega']; ph = params['phi']

      D  = self$theta - params['delta']
      mn = private$computeMN(D, params)
      m = mn$m; n = mn$n; e = mn$e; S = mn$S
      oi = private$obs[, item]

      sigma = e / S
      lnS   = log(pmax(S, 1e-300))

      # --- Boundary probabilities (from the active boundary model) ---
      Bp   = .bndProbs(self$boundary, D, om, ph, g, params['g0'], params['g1'])
      P0   = Bp$P0; P1 = Bp$P1; Pmid = Bp$Pmid
      if (self$boundary == "twosided") {
        kappa = om + ph
        s1 = plogis(-kappa - D); s2 = plogis(-om - D)
        s3 = plogis(om - D);     s4 = plogis(kappa - D)
        f1 = s1*(1-s1); f2 = s2*(1-s2); f3 = s3*(1-s3); f4 = s4*(1-s4)
      } else {
        f1 = f2 = f3 = f4 = numeric(length(D))
      }

      # --- Beta expected information (Pmid-weighted) for 7 beta params ---
      Pt = trigamma(m + n) - trigamma(m)
      Qt = trigamma(m + n) - trigamma(n)
      Rt = trigamma(m + n)

      Ni = length(D)
      # dm/dxi: delta, eta, tau, alpha, beta_p, gamma, v
      dm = cbind(m * (vv - a),  m * g,  m,  m * D,  rep(0, Ni),  m * eta_p,  -m * D)
      dn = cbind(n * (vv - g * sigma),  rep(0, Ni),  n,  rep(0, Ni),
                 n * (g/b) * (D * sigma - lnS / b),  n * lnS / b,  -n * D)

      # Restrict to observed
      Pt = Pt[oi]; Qt = Qt[oi]; Rt = Rt[oi]
      dm = dm[oi, , drop = FALSE]; dn = dn[oi, , drop = FALSE]
      Pmid_obs = Pmid[oi]

      npars = length(private$pnames)
      I = matrix(0, npars, npars, dimnames = list(private$pnames, private$pnames))
      irho = match("rho", private$pnames)
      m_obs = m[oi]; n_obs = n[oi]; S_obs = m_obs + n_obs

      # Beta block (7x7), weighted by Pmid
      for (r in 1:7) {
        for (cc in r:7) {
          val = sum(Pmid_obs * (-Pt * dm[,r] * dm[,cc]
                                - Qt * dn[,r] * dn[,cc]
                                - Rt * (dm[,r] * dn[,cc] + dn[,r] * dm[,cc])))
          I[r, cc] = val
          I[cc, r] = val
        }
      }

      # GBRM scale-ratio row/column (zero when rho is held at 0 only through the
      # cross-terms; the diagonal is the information the data carry about rho)
      I[irho, irho] = sum(Pmid_obs * m_obs * n_obs / (S_obs + 1))
      ImL = -n_obs / S_obs; InL = m_obs / S_obs
      for (r in 1:7) {
        val = sum(Pmid_obs * (ImL * dm[, r] + InL * dn[, r]))
        I[r, irho] = val; I[irho, r] = val
      }

      # Constant-inflation block: three-category multinomial logit with no
      # predictor, so I = n (diag(pi) - pi pi') on (g0, g1).  It is orthogonal
      # to the shape parameters: given the interior category the g-scores are
      # constant and the shape scores have mean zero.
      if (self$boundary == "constant") {
        ig0 = match("g0", private$pnames); ig1 = match("g1", private$pnames)
        nobs = sum(oi); p0c = P0[1]; p1c = P1[1]
        I[ig0, ig0] = nobs * p0c * (1 - p0c)
        I[ig1, ig1] = nobs * p1c * (1 - p1c)
        I[ig0, ig1] = I[ig1, ig0] = -nobs * p0c * p1c
      }

      # --- ZOIB expected information ---
      # ZOIB scores per observation for delta, omega, phi
      z0d = (f1 - f4) / P0;           z1d = (f3 - f2) / P1;           zmd = -(f1 - f4 + f3 - f2) / Pmid
      z0w = (-f1 - f4) / P0;          z1w = (f2 + f3) / P1;           zmw = (f1 + f4 - f3 - f2) / Pmid
      z0p = (-f1 - f4) / P0;          z1p = rep(0, Ni);               zmp = (f1 + f4) / Pmid

      # Restrict to observed - build 3 x Nobs matrices
      Z0 = rbind(z0d[oi], z0w[oi], z0p[oi])
      Z1 = rbind(z1d[oi], z1w[oi], z1p[oi])
      Zm = rbind(zmd[oi], zmw[oi], zmp[oi])
      P0_obs = P0[oi]; P1_obs = P1[oi]

      # Weighted cross-products: I_zoib = sum_i P0*z0*z0' + P1*z1*z1' + Pmid*zm*zm'
      I_zoib = tcrossprod(Z0 * rep(P0_obs, each = 3)) +
               tcrossprod(Z1 * rep(P1_obs, each = 3)) +
               tcrossprod(Zm * rep(Pmid_obs, each = 3))

      # Place into full matrix: delta=1, omega=8, phi=9
      zoib_idx = c(1L, 8L, 9L)
      I[zoib_idx, zoib_idx] = I[zoib_idx, zoib_idx] + I_zoib

      fixed = private$detectFixed()
      free = setdiff(private$pnames, fixed)
      I[free, free, drop = FALSE]
    },

    Vcov = function() {
      fixed = private$detectFixed()
      free = setdiff(private$pnames, fixed)
      k = length(free)
      vcov = array(0, dim = c(self$p, k, k),
                   dimnames = list(colnames(self$x), free, free))
      for (j in 1:self$p) {
        Ij = private$ExpectedInfo(j)
        vcov[j, , ] = tryCatch(solve(Ij),
                               error = function(e) diag(NA_real_, k))
      }
      vcov
    },

    ASE = function() {
      vcov = private$Vcov()
      fixed = private$detectFixed()
      free = setdiff(private$pnames, fixed)
      ase = matrix(0, self$p, length(free),
                   dimnames = list(colnames(self$x), free))
      for (j in 1:self$p) {
        d = diag(vcov[j, , ])
        ase[j, ] = ifelse(d > 0, sqrt(d), NA_real_)
      }
      ase
    },

    wrapUp = function(verbose = TRUE) {
      self$marginalLogLik = tail(private$logLik, 1)

      self$eap_theta = self$theta
      if (private$do.ml.theta) {
        if (verbose) cat("  Final ML theta estimation...\n")
        private$ML.theta()
      }

      self$jointLogLik = private$jointLogLikelihood()
      if (verbose) {
        cat(sprintf("\nMarginal log-likelihood: %.2f\n", self$marginalLogLik))
        cat(sprintf("Joint log-likelihood:    %.2f\n", self$jointLogLik))
      }
    }
  )
)
