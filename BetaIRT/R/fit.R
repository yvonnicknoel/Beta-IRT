#' Fit a Beta item response model
#'
#' `betairt()` fits one member of the Beta response family to a matrix of
#' responses in \eqn{[0,1]} by marginal MAP-EM, using the R6 engine [BAUM].
#' [brm()], [bum()] and [baum()] are convenience wrappers fixing the
#' corresponding shape constraints.
#'
#' @param data numeric matrix or data frame, persons in rows and items in
#'   columns, responses in \eqn{[0,1]} (exact 0 and 1 allowed; `NA` allowed).
#' @param model character; which member of the family:
#'   \describe{
#'     \item{`"BAUM"`}{full asymmetric unfolding model, \eqn{\gamma_j} and
#'       \eqn{v_j} free per item (7 item parameters).}
#'     \item{`"BUM"`}{symmetric unfolding, \eqn{\gamma = 2}, \eqn{v = 1}
#'       (the classical Beta Unfolding Model; 5).}
#'     \item{`"BUMv"`}{symmetric unfolding with free variance slope (6).}
#'     \item{`"BRM"`}{cumulative Beta Response Model, \eqn{\gamma = 0},
#'       \eqn{\eta = 0}, \eqn{v = 1/2} (4).}
#'     \item{`"BRMv"`}{cumulative with free variance slope (5).}
#'     \item{`"cumulative"`}{monotone with adjustable upper asymptote,
#'       \eqn{\gamma = 1} (6).}
#'     \item{`"bipolar"`}{cumulative BRM in which each item may load on either
#'       pole of the trait (signed \eqn{\alpha \in \{-1, +1\}}; 5).}
#'   }
#' @param boundary which boundary (zero-and-one-inflation) component to use:
#'   \describe{
#'     \item{`"twosided"`}{(default) four ordered thresholds around the
#'       person--item distance, so the boundary masses vary with \eqn{\theta};
#'       the component of the BAUM paper, suited to single-peaked items where
#'       extreme responses arise on both sides of the peak.}
#'     \item{`"constant"`}{\eqn{\theta}-independent inflation: the three
#'       categories \eqn{\{0, \mathrm{interior}, 1\}} follow a multinomial
#'       logit with intercepts \eqn{(g_0, g_1)} per item and no predictor, so
#'       \eqn{\pi_{0}} and \eqn{\pi_{1}} are constant in \eqn{\theta}.
#'       This is the inflation of Molenaar, Curi and Bazan (2022), and the
#'       I-BRM / I-GBRM of the Generalized Beta Response Model paper.}
#'     \item{`"none"`}{plain Beta likelihood; exact 0/1 responses are clipped
#'       inward by `clip`.}
#'   }
#'   Log-likelihoods are comparable across `"twosided"` and `"constant"` (both
#'   model the exact 0/1 responses) but **not** against `"none"`, which moves
#'   the data by clipping.
#' @param direction optional numeric or factor vector (length `nrow(data)`)
#'   giving an external criterion (e.g. a stage of change) used only to orient
#'   the starting values: the latent trait is chosen to correlate positively
#'   with it.
#' @param priors optional named list overriding the default weakly-informative
#'   priors, e.g. `list(gamma = list(meanlog = log(2), sdlog = 0.3))`. Names
#'   among `delta, eta, tau, v, gamma, omega, phi`.
#' @param K number of nodes of the discretised-normal latent grid on
#'   \eqn{[-6, 6]}.
#' @param ml.theta logical; refine the person scores by prior-free maximum
#'   likelihood after EM (the reported person scores).
#' @param clip replacement for exact 0/1 when `boundary = "none"`.
#' @param omega.lb lower box bound on the boundary threshold \eqn{\omega}.
#' @param verbose logical; print a progress display per EM cycle
#'   (log-likelihood, its change, largest parameter change, elapsed time).
#' @param progress how the progress display is written: `"inplace"` (default)
#'   rewrites a single line at each cycle, which every terminal and most R
#'   consoles honour (the test: `cat("abcdef\rXY\n")` prints `XYcdef`);
#'   `"lines"` prints one line per cycle, for consoles that drop the carriage
#'   return and for log files; `"auto"` picks `"inplace"` only on an
#'   interactive terminal outside Emacs and RStudio. The default is taken from
#'   `getOption("BetaIRT.progress")`, so `options(BetaIRT.progress = "lines")`
#'   in a session or in `.Rprofile` changes it once and for all. Non-interactive
#'   runs (`Rscript`) always use `"lines"` unless `"inplace"` is requested
#'   explicitly through the argument.
#' @param tie optional list of equality constraints between items, each
#'   element a list with `items` (two or more column names) and `shared` (the
#'   parameters those items have in common), e.g.
#'   `list(list(items = c("I3", "I5"), shared = "rho"))` makes items 3 and 5
#'   share their scale ratio. Shared parameters are estimated jointly and
#'   counted once. Used to test, by likelihood ratio, whether two items have
#'   the same value of a parameter; see [wording_test()] for the case of one
#'   item presented in two wordings.
#' @param latent.sd `"fixed"` (default): the latent trait has standard
#'   deviation 1 in the reference group. `"free"`: that standard deviation is
#'   estimated (mean 0). In the BRM family the slope on \eqn{\theta-\delta}
#'   is fixed, so the latent variance is identified and fixing it at 1 is a
#'   testable restriction (one degree of freedom). A free latent SD is the
#'   same model as a common slope on a standardised trait, with locations
#'   rescaled. It cannot be combined with estimated item slopes (`stage = 3`),
#'   which require the latent SD to be fixed.
#' @param group optional vector or factor (length `nrow(data)`) defining groups
#'   of respondents for a multi-group fit. The first level is the reference
#'   group, with \eqn{\theta \sim N(0,1)}; the mean and standard deviation of
#'   the latent trait are estimated in every other group. Item parameters are
#'   equal across groups unless released by `group.free`.
#' @param group.free optional named list releasing parameters across groups,
#'   e.g. `list(I3 = c("delta", "tau"), I7 = "rho")`: names are item (column)
#'   names, values the parameters allowed to differ between groups for that
#'   item. Such an item appears in the output once per group, as
#'   `"item@level"`. Standard errors of parameters kept equal across the groups
#'   of a released item use one group's information only and are therefore
#'   conservative; compare models by likelihood ratio (see [dif_test()]).
#' @param start optional `"betairt"` object (or its `$fit`) whose estimates
#'   start the new fit in place of the correspondence-analysis / JML start:
#'   item parameters are copied by item name (an item split into
#'   `item@group` columns takes the values of `item`, or of its own column
#'   when the start fit has it), with the person scores and the group latent
#'   parameters when their dimensions agree. A fit that nests the start fit
#'   then cannot end below it, which is what nested comparisons need; see
#'   [dif_test()], which uses it.
#' @param ... further arguments passed to `BAUM$Estimate()` (e.g. `em.tol`,
#'   `em.tmax`, `jml.niter`).
#' @return An object of class `"betairt"`: a list with elements `fit` (the
#'   fitted [BAUM] R6 object), `model`, `boundary`, `k` (number of free item
#'   parameters per item) and `call`.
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
#' @seealso [summary.betairt()], [coef.betairt()], [predict.betairt()],
#'   [scores()], [item_fit()], [BAUM].
#' @examples
#' \donttest{
#' data(mood)
#' f <- brm(mood[, 1:6], em.tmax = 30, verbose = FALSE)
#' f
#' coef(f)
#' }
#' @export
betairt <- function(data, model = c("BAUM", "BUM", "BUMv", "BRM", "BRMv",
                                    "GBRM", "GBRMv",
                                    "cumulative", "bipolar"),
                    boundary = c("twosided", "none", "constant"), direction = NULL,
                    priors = NULL, K = 81, ml.theta = TRUE, clip = 1e-8,
                    omega.lb = 0.1, verbose = TRUE,
                    progress = getOption("BetaIRT.progress", "inplace"),
                    group = NULL, group.free = NULL, tie = NULL,
                    latent.sd = c("fixed", "free"), start = NULL, ...) {
  model <- match.arg(model); boundary <- match.arg(boundary)
  if ("scale.ratio" %in% names(list(...))) stop("`scale.ratio` is an argument of brm() only")
  X <- as.matrix(data); storage.mode(X) <- "double"
  if (any(X < 0 | X > 1, na.rm = TRUE)) stop("responses must lie in [0, 1]")
  if (is.null(colnames(X))) colnames(X) <- paste0("I", seq_len(ncol(X)))
  if (!is.null(direction)) direction <- as.numeric(direction)
  spec <- .model_spec(model)
  mg <- .group_setup(X, group, group.free)
  X <- mg$X
  M <- BAUM$new(data = X, direction = direction, boundary = boundary)
  latent.sd <- match.arg(latent.sd)
  if (!is.null(mg$group)) {
    M$group <- mg$group
    M$group.mu <- rep(0, mg$G); M$group.sigma <- rep(1, mg$G)
  }
  M$ties <- c(mg$ties, .tie_setup(X, tie))
  if (length(M$ties) == 0) M$ties <- NULL
  if (latent.sd == "free") {
    # Exactly one of the two carries the scale of the trait: a free latent SD
    # with fixed slopes, or free item slopes with the latent SD fixed at 1.
    if (!is.null(list(...)$stage) && list(...)$stage >= 3)
      stop("latent.sd = \"free\" cannot be combined with estimated item slopes (stage = 3): ",
           "the latent SD and the slopes are not jointly identified")
    if (is.null(mg$group)) { M$group <- rep(1L, nrow(X)); M$group.mu <- 0; M$group.sigma <- 1 }
    M$free.sigma <- TRUE
  }
  M$eps <- 0; M$clip <- clip; M$omega.lb <- omega.lb
  M$progress <- match.arg(progress, c("inplace", "lines", "auto"))
  # an explicit "inplace" in the call is honoured even in a non-interactive run
  if (!missing(progress) && identical(M$progress, "inplace"))
    M$.__enclos_env__$private$force.inplace <- TRUE
  if (identical(priors, "none")) {
    # marginal maximum likelihood: drop the item priors from the objective
    M$use.priors <- FALSE
    priors <- NULL
  }
  if (!is.null(priors)) {
    ok <- c("delta", "eta", "tau", "v", "gamma", "omega", "phi", "alpha", "beta",
            "rho", "g0", "g1")
    bad <- setdiff(names(priors), ok)
    if (length(bad)) stop("unknown prior name(s): ", paste(bad, collapse = ", "))
    for (nm in names(priors)) M[[paste0("prior.", nm)]] <- priors[[nm]]
  }
  args <- list(stage = 2, verbose = verbose, display = FALSE, K = K,
               ml.theta = ml.theta, gamma0 = spec$gamma0, eta0 = spec$eta0,
               v0 = spec$v0, rho0 = spec$rho0, fix.extra = spec$fix,
               start = .start_from(start))
  # arguments given in ... (e.g. rho0, em.tmax) override the model defaults
  dots <- list(...)
  args <- c(args[setdiff(names(args), names(dots))], dots)
  if (isTRUE(spec$bipolar)) { args$bipolar <- TRUE; args$unit.alpha <- TRUE }
  do.call(M$Estimate, args)
  structure(list(fit = M, model = model, boundary = boundary, k = spec$nfree,
                 group.levels = mg$levels, call = match.call()), class = "betairt")
}

# Starting values from a previous fit, for `betairt(start = )`: a matrix of
# item parameters with one row per column of the start fit (named by the
# column), plus person scores and group latent parameters.
.start_from <- function(start) {
  if (is.null(start)) return(NULL)
  M <- if (inherits(start, "betairt")) start$fit else start
  if (!inherits(M, "BAUM")) stop("`start` must be a \"betairt\" object or a BAUM object")
  it <- sapply(.PN12, function(nm) { v <- M[[nm]]; if (is.null(v)) rep(0, M$p) else v })
  it <- matrix(it, nrow = M$p, dimnames = list(colnames(M$x), .PN12))
  list(items = it, theta = M$eap_theta, group.mu = M$group.mu, group.sigma = M$group.sigma)
}

.model_spec <- function(model) {
  switch(model,
    BRM        = list(gamma0 = 0, eta0 = 0,    v0 = 0.5,  fix = c("gamma", "eta", "v", "rho"), nfree = 4),
    BRMv       = list(gamma0 = 0, eta0 = 0,    v0 = NULL, fix = c("gamma", "eta", "rho"),      nfree = 5),
    GBRM       = list(gamma0 = 0, eta0 = 0,    v0 = 0.5,  fix = c("gamma", "eta", "v"),        nfree = 5),
    GBRMv      = list(gamma0 = 0, eta0 = 0,    v0 = NULL, fix = c("gamma", "eta"),             nfree = 6),
    BUM        = list(gamma0 = 2, eta0 = NULL, v0 = 1,    fix = c("gamma", "v", "rho"),        nfree = 5),
    BUMv       = list(gamma0 = 2, eta0 = NULL, v0 = NULL, fix = c("gamma", "rho"),             nfree = 6),
    cumulative = list(gamma0 = 1, eta0 = NULL, v0 = NULL, fix = c("gamma", "rho"),             nfree = 6),
    BAUM       = list(gamma0 = 2, eta0 = NULL, v0 = NULL, fix = "rho",                         nfree = 7),
    bipolar    = list(gamma0 = 0, eta0 = 0,    v0 = NULL, fix = c("gamma", "eta", "rho"),      nfree = 5,
                      bipolar = TRUE),
    stop("unknown model"))
}

#' @rdname betairt
#' @param variance.slope logical; for [brm()] and [bum()], free the variance
#'   slope \eqn{v} (models `"BRMv"` / `"BUMv"`) instead of fixing it at the
#'   published value.
#' @param scale.ratio logical; for [brm()], free the ratio of the acceptance
#'   and refusal scales, giving the Generalized Beta Response Model (GBRM).
#'   The conditional response distribution becomes Libby--Novick rather than
#'   Beta, with the item-level scale-ratio parameter \eqn{\rho_j}: the
#'   refusal scale is \eqn{e^{\rho_j}} times the acceptance
#'   scale (heterogeneity of the two scales); \eqn{\rho_j = 0} recovers the
#'   BRM exactly, so the two are nested and comparable by a likelihood-ratio
#'   test on \eqn{p} degrees of freedom. The expected response curve stays
#'   close to logistic: this is not an asymmetry of the response function,
#'   which in this package is the business of the BAUM's \eqn{\gamma} and
#'   \eqn{\eta}.
#' @export
brm <- function(data, variance.slope = FALSE, scale.ratio = FALSE, ...)
  betairt(data, model = if (scale.ratio) { if (variance.slope) "GBRMv" else "GBRM" }
                        else           { if (variance.slope) "BRMv"  else "BRM"  }, ...)

#' @rdname betairt
#' @export
bum <- function(data, variance.slope = FALSE, ...)
  betairt(data, model = if (variance.slope) "BUMv" else "BUM", ...)

#' @rdname betairt
#' @export
baum <- function(data, ...)
  betairt(data, model = "BAUM", ...)

#' Re-bind the current class methods to a fitted object restored from disk
#'
#' R6 objects saved with `saveRDS()` carry the method definitions of the
#' package version that created them. `refresh_methods()` re-binds the methods
#' of the installed [BAUM] class to such an object, so that fits saved under
#' an earlier version use the current `Predict()`, `Plot()`, etc.
#'
#' @param object a `"betairt"` object or a bare [BAUM] R6 object.
#' @return the object, rebuilt with the installed class (a new object; the
#'   saved one is not modified).
#' @export
refresh_methods <- function(object) {
  M <- if (inherits(object, "betairt")) object$fit else object
  if (!inherits(M, "BAUM")) stop("not a BAUM object")
  # Build a fresh object of the installed class and copy the saved state into
  # it (public fields, then the private fields both versions know), so that
  # methods added since the object was saved are available too.
  New <- BAUM$new(data = M$x, direction = M$direction, boundary = M$boundary)
  for (nm in ls(M)) if (!is.function(M[[nm]]) && !is.null(M[[nm]])) New[[nm]] <- M[[nm]]
  po <- M$.__enclos_env__$private; pn <- New$.__enclos_env__$private
  for (nm in intersect(ls(po), ls(pn))) if (!is.function(po[[nm]])) pn[[nm]] <- po[[nm]]
  if (inherits(object, "betairt")) { object$fit <- New; object } else New
}


# Multi-group set-up.  Items listed in `group.free` are split into one column per
# group (NA outside the group), tied on the parameters that stay equal; all
# other items keep a single column, i.e. are invariant.
.group_setup <- function(X, group, group.free) {
  if (is.null(group)) {
    if (!is.null(group.free)) stop("`group.free` needs `group`")
    return(list(X = X, group = NULL, ties = NULL, G = 1L, levels = NULL))
  }
  if (length(group) != nrow(X)) stop("`group` must have one value per row of `data`")
  if (anyNA(group)) stop("`group` contains missing values")
  gf <- factor(group); lev <- levels(gf); G <- length(lev); gi <- as.integer(gf)
  if (G < 2) stop("`group` must have at least two levels")
  ties <- NULL
  if (!is.null(group.free)) {
    bad <- setdiff(names(group.free), colnames(X))
    if (length(bad)) stop("unknown item(s) in `group.free`: ", paste(bad, collapse = ", "))
    okp <- .PN12
    for (nm in names(group.free)) {
      badp <- setdiff(group.free[[nm]], okp)
      if (length(badp)) stop("unknown parameter(s) for ", nm, ": ", paste(badp, collapse = ", "))
    }
    cols <- list(); ties <- list()
    for (j in seq_len(ncol(X))) {
      nm <- colnames(X)[j]
      if (nm %in% names(group.free)) {
        blk <- sapply(seq_len(G), function(g) ifelse(gi == g, X[, j], NA_real_))
        colnames(blk) <- paste0(nm, "@", lev)
        first <- sum(vapply(cols, ncol, 1L)) + 1L
        ties[[length(ties) + 1L]] <- list(cols = first + seq_len(G) - 1L,
                                          shared = setdiff(okp, group.free[[nm]]), item = nm)
        cols[[length(cols) + 1L]] <- blk
      } else cols[[length(cols) + 1L]] <- X[, j, drop = FALSE]
    }
    X <- do.call(cbind, cols)
  }
  list(X = X, group = gi, ties = ties, G = G, levels = lev)
}


# Equality constraints between items given by the user, as engine ties.
.tie_setup <- function(X, tie) {
  if (is.null(tie)) return(NULL)
  if (!is.list(tie) || !all(vapply(tie, is.list, TRUE))) stop("`tie` must be a list of lists")
  used <- integer(0)
  out <- lapply(tie, function(tt) {
    if (is.null(tt$items) || is.null(tt$shared)) stop("each element of `tie` needs `items` and `shared`")
    cols <- match(tt$items, colnames(X))
    if (anyNA(cols)) stop("unknown item(s) in `tie`: ", paste(tt$items[is.na(cols)], collapse = ", "))
    if (length(cols) < 2) stop("a tie needs at least two items")
    bad <- setdiff(tt$shared, .PN12)
    if (length(bad)) stop("unknown parameter(s) in `tie`: ", paste(bad, collapse = ", "))
    if (any(cols %in% used)) stop("an item cannot belong to two ties")
    used <<- c(used, cols)
    list(cols = cols, shared = tt$shared, item = paste(tt$items, collapse = "="))
  })
  out
}
