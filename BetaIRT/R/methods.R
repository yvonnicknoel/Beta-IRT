#' Methods for fitted Beta item response models
#'
#' S3 methods for objects of class `"betairt"` returned by [betairt()],
#' [brm()], [bum()] and [baum()]. They delegate to the underlying R6 engine,
#' which remains accessible as `object$fit`. The plot method is documented
#' separately in [plot.betairt()].
#'
#' @param object,x a `"betairt"` object.
#' @param ... further arguments (passed to the engine's methods where relevant).
#' @name betairt-methods
NULL

.k_total <- function(M) (M$Aic() + 2 * M$marginalLogLik) / 2

#' @rdname betairt-methods
#' @export
print.betairt <- function(x, ...) {
  M <- x$fit
  cat(sprintf("%s fit (%s boundary): %d persons, %d items, %d free parameters per item\n",
              x$model, x$boundary, M$N, M$p, x$k))
  cat(sprintf("Marginal log-likelihood %.2f | AIC %.2f | BIC %.2f\n",
              M$marginalLogLik, M$Aic(), M$Bic()))
  invisible(x)
}

#' @rdname betairt-methods
#' @param se logical; add standard errors (expected information) to the table.
#' @param order.by `"delta"` to order items by location, `"none"` to keep the
#'   data order.
#' @return `summary()` returns (invisibly) the item-parameter table printed by
#'   the engine, a data frame with one row per item.
#' @export
summary.betairt <- function(object, se = TRUE, order.by = c("delta", "none"), ...) {
  order.by <- match.arg(order.by)
  print(object)
  out <- utils::capture.output(tab <- object$fit$Summary(delta.order = order.by == "delta", se = se))
  cat(out, sep = "\n")
  invisible(tab)
}

#' @rdname betairt-methods
#' @return `coef()` returns a matrix of item parameters (one row per item):
#'   `delta`, `eta`, `lambda` (\eqn{= \gamma\eta}, the amplitude), `rho` (the
#'   scale-ratio parameter) and `scale.ratio` (\eqn{= e^{\rho}}, the ratio of
#'   the refusal scale to the acceptance scale; 0 and 1
#'   respectively unless the model frees it), `tau`, `alpha`, `beta`,
#'   `gamma`, `v`, `omega`, `phi`.
#' @export
coef.betairt <- function(object, ...) {
  M <- object$fit
  cbind(delta = M$delta, eta = M$eta, lambda = M$gamma * M$eta,
        rho = if (is.null(M$rho)) rep(0, M$p) else M$rho,
        scale.ratio = exp(if (is.null(M$rho)) rep(0, M$p) else M$rho),
        g0 = if (is.null(M$g0)) rep(NA_real_, M$p) else M$g0,
        g1 = if (is.null(M$g1)) rep(NA_real_, M$p) else M$g1, tau = M$tau,
        alpha = M$alpha, beta = M$beta, gamma = M$gamma, v = M$v,
        omega = M$omega, phi = M$phi) |>
    `rownames<-`(colnames(M$x))
}

#' @rdname betairt-methods
#' @export
logLik.betairt <- function(object, ...) {
  M <- object$fit
  structure(M$marginalLogLik, df = .k_total(M), nobs = M$N, class = "logLik")
}

#' @rdname betairt-methods
#' @export
nobs.betairt <- function(object, ...) object$fit$N

#' @rdname betairt-methods
#' @return `fitted()` returns the matrix of conditional means \eqn{E(X \mid
#'   \hat\theta_i)} under the full model (boundary masses included).
#' @export
fitted.betairt <- function(object, ...) object$fit$Fitted()$mu

#' @rdname betairt-methods
#' @param theta numeric vector of latent values at which to evaluate the
#'   expected response functions; default: a grid over the fitted scores.
#' @return `predict()` returns a list with `theta`, the matrix `mu` of expected
#'   responses (persons in rows, items in columns) and the 5% and 95%
#'   quantiles `q5`, `q95` of the full response distribution.
#' @export
predict.betairt <- function(object, theta = NULL, ...) {
  P <- object$fit$Predict(theta)
  P[c("theta", "mu", "q5", "q95")]
}

#' Plot a fitted Beta item response model
#'
#' Graphical displays of a `"betairt"` fit, delegated to the engine's
#' `Plot()` method. Several panels are drawn on one device; the graphical
#' parameters are restored on exit.
#'
#' @param x a `"betairt"` object.
#' @param type what to draw:
#'   \describe{
#'     \item{`"erf"`}{expected response function of each item against the
#'       person scores, with the 90% prediction band of the full response
#'       distribution (boundary masses included) and the observed responses.}
#'     \item{`"boundary"`}{the three probabilities of the response-type
#'       mixture, \eqn{P(X=0)}, \eqn{P(0<X<1)} and \eqn{P(X=1)}, as functions of
#'       the trait. The boundary model is two-sided: around the item location
#'       \eqn{\delta} lie a central agreement zone \eqn{|\theta-\delta| < \omega},
#'       where responses go to the ceiling and \eqn{P(X=1)} peaks, two interior
#'       zones \eqn{\omega < |\theta-\delta| < \kappa} where responses are
#'       continuous, and two outer zones \eqn{|\theta-\delta| > \kappa} where
#'       responses go to the floor and \eqn{P(X=0)} rises again. The interior
#'       probability is therefore the sum of two humps with a dip at \eqn{\delta}
#'       whose depth is set by \eqn{\omega} (barely visible when \eqn{\hat\omega}
#'       is near its lower bound), and the floor probability returns on the
#'       right of the peak; this return lies beyond the observed trait range
#'       for most items. Dotted and dashed vertical lines mark the inner
#'       (\eqn{\delta \pm \omega}) and outer (\eqn{\delta \pm \kappa}) thresholds;
#'       use `theta.range = "full"` to see both flanks of each item.}
#'     \item{`"exponents"`}{the Beta shape parameters \eqn{m} and \eqn{n} as
#'       functions of the trait (the dashed line marks 1, below which the
#'       density is J- or U-shaped).}
#'     \item{`"item.information"`, `"test.information"`}{Fisher information of
#'       each item, or of the whole instrument, along the trait. Peak item
#'       information differs by orders of magnitude across items (it grows
#'       with the inhibition slope \eqn{\gamma}), so each item panel has its own
#'       vertical scale unless `common.ylim = TRUE`.}
#'     \item{`"filled.contour"`}{for one item (the first of `items`), the
#'       conditional Beta density of the interior responses as a filled contour
#'       over the trait, with the expected response and the observed responses.
#'       By default each trait slice is scaled by its own maximum
#'       (`density.scale = "relative"`), so the colour shows where the
#'       conditional distribution puts its mass at every trait value; the raw
#'       density (`"absolute"`) is dominated by the spikes of J- and U-shaped
#'       slices near the endpoints and leaves the interior white.}
#'     \item{`"convergence"`}{the marginal log-likelihood along the EM cycles
#'       of all stages, with the stage boundaries marked. The curve jumps at
#'       each boundary: Stage 1 converges under the symmetric constraints
#'       (\eqn{\gamma = 2}, \eqn{v = 1}, the BUM), and the first cycle of
#'       Stage 2 releases \eqn{\gamma} and \eqn{v} for every item at once.}
#'   }
#' @param items integer vector of item indices to draw (default: all;
#'   `"filled.contour"` uses the first one only).
#' @param delta.order logical; draw the items in increasing order of their
#'   location \eqn{\hat\delta_j} rather than in the data order.
#' @param mfrow panel layout `c(rows, cols)` passed to [graphics::par()] for
#'   the multi-panel types; default `c(3, 3)` (the engine's `mfrow` field).
#'   With more items than panels, the remaining items go to further pages of
#'   the device.
#' @param plot.ci logical (`"erf"` only); draw the 90% prediction band.
#' @param plot.data logical (`"erf"` only); overlay the observed responses.
#' @param theta.range (`"boundary"` only) the trait range of the x axis: `NULL`
#'   for the range of the person scores (default), `"full"` to extend it so that
#'   both flanks of every selected item are visible, or a numeric `c(lo, hi)`.
#' @param thresholds logical (`"boundary"` only); draw the four thresholds.
#' @param common.ylim logical (`"item.information"` only); use one vertical
#'   scale for all panels (the default gives each item its own).
#' @param density.scale (`"filled.contour"` only) how the conditional density
#'   is mapped to colour: `"relative"` (each trait slice divided by its
#'   maximum; default), `"sqrt"`, `"log"` (\eqn{\log(1 + f)}) or `"absolute"`.
#' @param ... further arguments passed to the engine's `Plot()` method (currently
#'   unused by the plot types above).
#' @return `x`, invisibly. Called for its side effect.
#' @examples
#' \donttest{
#' f <- brm(mood[, 1:6], em.tmax = 30, verbose = FALSE)
#' plot(f)                                   # six response functions, 3 x 3 layout
#' plot(f, mfrow = c(2, 3), plot.ci = FALSE)
#' plot(f, type = "boundary", items = 1:3, mfrow = c(1, 3))
#' plot(f, type = "boundary", items = 1:3, mfrow = c(1, 3), theta.range = "full")
#' plot(f, type = "item.information", mfrow = c(2, 3))
#' plot(f, type = "test.information")
#' plot(f, type = "filled.contour", items = 2)
#' }
#' @export
plot.betairt <- function(x, type = c("erf", "boundary", "exponents", "item.information",
                                     "test.information", "filled.contour", "convergence"),
                         items = NULL, delta.order = TRUE, mfrow = NULL,
                         plot.ci = TRUE, plot.data = TRUE, theta.range = NULL,
                         thresholds = TRUE, common.ylim = FALSE,
                         density.scale = c("relative", "sqrt", "log", "absolute"), ...) {
  density.scale <- match.arg(density.scale)
  type <- match.arg(type)
  op <- graphics::par(no.readonly = TRUE); on.exit(graphics::par(op), add = TRUE)
  x$fit$Plot(type = type, items = items, delta.order = delta.order, mfrow = mfrow,
             plot.ci = plot.ci, plot.data = plot.data, theta.range = theta.range,
             thresholds = thresholds, common.ylim = common.ylim,
             density.scale = density.scale, ...)
  invisible(x)
}

#' Person scores and item fit statistics
#'
#' @param object a `"betairt"` object.
#' @return `scores()` returns a data frame with the maximum-likelihood person
#'   scores `theta`, their standard errors `se` (observed information) and the
#'   EAP scores `eap` obtained during EM.
#' @export
scores <- function(object) {
  M <- object$fit
  data.frame(theta = M$theta, se = M$SEtheta(), eap = M$eap_theta)
}

#' @rdname scores
#' @return `item_fit()` returns a data frame with the unweighted (OUTFIT) and
#'   information-weighted (INFIT) mean-square statistics per item, computed on
#'   observed responses only. Reference bands: INFIT \eqn{[0.7, 1.3]}, OUTFIT
#'   \eqn{[0.5, 1.5]}.
#' @export
item_fit <- function(object) {
  M <- object$fit
  F <- M$Fitted(); obs <- !is.na(M$x)
  e2 <- (M$x - F$mu)^2; e2[!obs] <- NA; s2 <- F$sigma2; s2[!obs] <- NA
  data.frame(item = colnames(M$x),
             OUTFIT = colMeans(e2 / s2, na.rm = TRUE),
             INFIT  = colSums(e2, na.rm = TRUE) / colSums(s2, na.rm = TRUE),
             row.names = NULL)
}
