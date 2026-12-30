#' Likelihood-ratio tests of differential item functioning
#'
#' For each item in turn, compares a multi-group model in which the parameters
#' named in `parameters` are equal across groups with one in which they differ
#' for that item only. All other items are invariant in both models and anchor
#' the scale; every group has its own latent mean and standard deviation.
#'
#' @param data,group as in [betairt()].
#' @param items character vector of item names to test (default: all).
#' @param parameters parameters whose equality across groups is tested, e.g.
#'   `"delta"` (location), `c("delta", "tau")`, or `"rho"` (the scale ratio of
#'   the GBRM).
#' @param given parameters of the tested item that are allowed to differ across
#'   groups in \emph{both} models. `parameters = "delta", given = "rho"` tests
#'   a difference in location while allowing the scale ratio to differ.
#' @param mc.cores number of items tested in parallel.
#' @param ... further arguments passed to [betairt()] (`model`, `boundary`,
#'   `priors`, `K`, ...).
#' @return A data frame with one row per item: likelihood ratio, degrees of
#'   freedom, p-value, and the group-specific estimates of the tested
#'   parameters under the larger model. The log-likelihood of the fully
#'   invariant model is attached as attribute `"logLik0"`.
#' @references
#' Noel, Y. (in press). A Generalized Beta Response Model for Continuous Item
#' Responses with Heterogeneous Acceptance and Refusal Scales. *Psychometrika*.
#' @export
dif_test <- function(data, group, items = colnames(data), parameters = "delta",
                     given = NULL, mc.cores = 1, ...) {
  X <- as.matrix(data)
  if (is.null(colnames(X))) colnames(X) <- paste0("I", seq_len(ncol(X)))
  G <- nlevels(factor(group)); lev <- levels(factor(group))
  dots <- list(...)
  if (is.null(dots$verbose)) dots$verbose <- FALSE
  fitll <- function(free, start = NULL)
    do.call(betairt, c(list(X, group = group, group.free = free, start = start), dots))$fit
  base <- fitll(NULL)
  # each released fit starts from the fit it nests, so that its likelihood
  # cannot end below it (the CA start on split columns, two thirds missing,
  # could leave it there)
  one <- function(it) {
    M0 <- if (is.null(given)) base else fitll(stats::setNames(list(given), it), start = base)
    M1 <- fitll(stats::setNames(list(c(given, parameters)), it), start = M0)
    lr <- 2 * (M1$marginalLogLik - M0$marginalLogLik)
    df <- length(parameters) * (G - 1L)
    rows <- match(paste0(it, "@", lev), colnames(M1$x))
    est <- unlist(lapply(parameters, function(pn)
      stats::setNames(M1[[pn]][rows], paste0(pn, ".", lev))))
    data.frame(item = it, LR = lr, df = df,
               p = stats::pchisq(max(lr, 0), df, lower.tail = FALSE), t(est),
               check.names = FALSE, stringsAsFactors = FALSE)
  }
  res <- if (mc.cores > 1 && .Platform$OS.type != "windows")
           parallel::mclapply(items, one, mc.cores = mc.cores) else lapply(items, one)
  out <- do.call(rbind, res); rownames(out) <- NULL
  if (any(out$LR < -1e-6))
    warning("negative likelihood-ratio statistic for item(s) ",
            paste(out$item[out$LR < -1e-6], collapse = ", "),
            ": the released fit stopped below the fit it nests; tighten `em.tol`")
  attr(out, "logLik0") <- base$marginalLogLik
  attr(out, "group.mu") <- stats::setNames(base$group.mu, lev)
  attr(out, "group.sigma") <- stats::setNames(base$group.sigma, lev)
  out
}


#' Likelihood-ratio tests of a wording effect, one item presented in two forms
#'
#' For an instrument in which each item was presented to each respondent in
#' one of two forms (for instance a positive or a negative wording, assigned
#' at random and recoded to a common direction), tests for each item whether
#' the parameters named in `parameters` differ between the two forms. The
#' item is split into two columns, one per form, all other parameters of the
#' item being shared; the other items are unaffected and anchor the scale.
#' Under the hypothesis that the two forms are mirror images, the recoded
#' responses have the same scale ratio, so `parameters = "rho"` tests it.
#'
#' @param data responses, as in [betairt()], recoded to a common direction.
#' @param form matrix or data frame of the same dimensions as `data`, giving
#'   the form (two levels) in which each respondent saw each item; or a
#'   vector of length `nrow(data)` if every respondent saw all items in the
#'   same form.
#' @param items,parameters,given,mc.cores,... as in [dif_test()].
#' @return A data frame with one row per item: likelihood ratio, degrees of
#'   freedom, p-value, and the estimates of the tested parameters in each
#'   form.
#' @export
wording_test <- function(data, form, items = colnames(data), parameters = "rho",
                         given = NULL, mc.cores = 1, ...) {
  X <- as.matrix(data)
  if (is.null(colnames(X))) colnames(X) <- paste0("I", seq_len(ncol(X)))
  if (is.null(dim(form))) form <- matrix(form, nrow(X), ncol(X))
  form <- as.matrix(form)
  if (!all(dim(form) == dim(X))) stop("`form` must have the dimensions of `data`")
  lev <- sort(unique(as.vector(form[!is.na(form)])))
  if (length(lev) != 2) stop("`form` must have exactly two levels")
  dots <- list(...); if (is.null(dots$verbose)) dots$verbose <- FALSE
  fit <- function(X2, tie, start = NULL)
    do.call(betairt, c(list(X2, tie = tie, start = start), dots))$fit
  one <- function(it) {
    j <- match(it, colnames(X)); f <- form[, j]
    cols <- sapply(lev, function(l) ifelse(!is.na(f) & f == l, X[, j], NA_real_))
    colnames(cols) <- paste0(it, "@", lev)
    X2 <- cbind(X[, -j, drop = FALSE], cols)
    sh0 <- setdiff(.PN12, given); sh1 <- setdiff(sh0, parameters)
    M0 <- fit(X2, list(list(items = colnames(cols), shared = sh0)))
    M1 <- fit(X2, list(list(items = colnames(cols), shared = sh1)), start = M0)
    lr <- 2 * (M1$marginalLogLik - M0$marginalLogLik); df <- length(parameters)
    rows <- match(colnames(cols), colnames(M1$x))
    est <- unlist(lapply(parameters, function(pn) stats::setNames(M1[[pn]][rows], paste0(pn, ".", lev))))
    data.frame(item = it, LR = lr, df = df, p = stats::pchisq(max(lr, 0), df, lower.tail = FALSE),
               t(est), check.names = FALSE, stringsAsFactors = FALSE)
  }
  res <- if (mc.cores > 1 && .Platform$OS.type != "windows")
           parallel::mclapply(items, one, mc.cores = mc.cores) else lapply(items, one)
  out <- do.call(rbind, res); rownames(out) <- NULL
  out
}
