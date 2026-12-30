#' BetaIRT: Beta item response models for continuous bounded responses
#'
#' Item response models for continuous responses on \eqn{[0,1]}: the
#' cumulative Beta Response Model (BRM) and its generalization to unequal
#' acceptance and refusal scales (GBRM), the symmetric Beta Unfolding Model
#' (BUM) and the Beta Asymmetric Unfolding Model (BAUM), all fitted by the
#' same marginal MAP-EM engine (the R6 class [BAUM]) with a two-sided
#' zero-and-one-inflated boundary component for exact 0/1 responses.
#'
#' @section Functional interface:
#' [betairt()] is the general fitting function; [brm()], [bum()] and
#' [baum()] are its constrained special cases. All return an object of class
#' `"betairt"` wrapping the fitted R6 engine, with S3 methods `print`,
#' `summary`, [coef.betairt()], `logLik`, `AIC`, `BIC`, `fitted`, `predict`,
#' `plot`, [scores()] and [item_fit()].
#'
#' @section Datasets:
#' [mood], [emotion], [scs].
#'
#' @section Model:
#' \deqn{X \mid \theta \sim \mathrm{Beta}(m, n),\quad
#'   m = w\,e^{\alpha D + \gamma\eta},\quad n = w\,(1 + e^{\beta D})^{\gamma/\beta},\quad
#'   w = e^{-vD + \tau},\quad D = \theta - \delta,}
#' with \eqn{\alpha = \beta = 1} in the reported analyses; the response function
#' is monotone for \eqn{\gamma \le 1} and single-peaked for \eqn{\gamma > 1}
#' (BUM at \eqn{\gamma = 2}, BRM at \eqn{\gamma = 0}).
#'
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
#'
#' Noel, Y. (2026). A Beta Asymmetric Unfolding Model for continuous bounded
#' responses. *Psychometrika* (under review).
#'
#' @keywords internal
#' @importFrom R6 R6Class
#' @importFrom tensor tensor
#' @importFrom MASS corresp
#' @importFrom parallel mclapply
#' @import stats graphics grDevices utils
"_PACKAGE"
