#' Mood self-reports (Noel & Dauvier, 2007)
#'
#' Responses of 442 students to 19 mood adjectives on a continuous graphic
#' scale, already rescaled to \eqn{[0,1]}. The data of the original Beta
#' Response Model paper; monotone (cumulative) items.
#'
#' @format A data frame with 442 rows and 19 numeric columns named after the
#'   adjectives (e.g. `Tense.wound.up`, `Frightened`, `Cheerful`).
#' @source Noel, Y., & Dauvier, B. (2007). A beta item response model for
#'   continuous bounded responses. *Applied Psychological Measurement, 31*,
#'   47--73. \doi{10.1177/0146621605287691}
#' @examples
#' \donttest{
#' f <- brm(mood, em.tmax = 30)
#' coef(f)[, c("delta", "tau")]
#' }
"mood"

#' Emotion self-reports before and after a mood induction
#'
#' 326 participants rated 40 emotion adjectives on 0--100 scales twice, before
#' (`*1`) and after (`*2`) a mood induction (`Induction`: Angry, Fear, Happy,
#' Neutral, Sad). Used as a calibration instrument for the BAUM priors. The
#' low-arousal adjectives (`Calm`, `Bored`, `Passive`, `Asleep`) have U-shaped
#' response functions along the valence continuum and must be reflected
#' (\eqn{x \to 1 - x}) before an unfolding analysis.
#'
#' @format A data frame with 326 rows: `Gender`, `Age`, `Induction`, then 40
#'   pre-induction items (`Content1` ... `Aggressive1`) and the same 40
#'   post-induction items (`Content2` ... `Aggressive2`), integers 0--100.
#' @source Noel, Y., & Noel-Fevrier, F. (2026). Emotional valence as a control
#'   variable in a generic valence--arousal--dominance dynamical system.
#'   *Affective Science*. \doi{10.1007/s42761-026-00383-8}
#' @examples
#' pre <- emotion[, grep("1$", names(emotion))] / 100
#' inv <- c("Calm1", "Bored1", "Passive1", "Asleep1")
#' pre[, inv] <- 1 - pre[, inv]
#' \donttest{
#' f <- baum(pre, direction = emotion$Depressed1, em.tmax = 30)
#' }
"emotion"

#' Self-Change Strategies of smokers (SCS, 20 items)
#'
#' 668 nursing students rated how much they use each of 20 self-change
#' strategies (8 cognitive, `COG*`; 12 behavioural, `BEH*`) on a printed
#' graphic scale; 533 also reported their stage of change (`stage`, 1 =
#' Precontemplation ... 5 = Maintenance). The application of the BAUM paper.
#' Responses are normalised to \eqn{[0,1]} by the printed scale length of the
#' respondent's data-collection centre (the forms had been photocopied at
#' slightly different sizes: 102 mm in centre 4, 101 in centres 6 and 8, 100
#' elsewhere), so that exact 1 marks a maximal response on every form; the
#' lengths are stored in `attr(scs, "scale_length")`.
#'
#' @format A data frame with 668 rows: 20 item columns in \eqn{[0,1]} (up to
#'   two `NA` per respondent), `stage` (integer 1--5 or `NA`) and `centre`.
#' @source Noel, Y. (2026). A Beta Asymmetric Unfolding Model for continuous
#'   bounded responses. *Psychometrika* (under review).
#' @examples
#' X <- scs[, 1:20]
#' \donttest{
#' f <- baum(X, direction = scs$stage)   # ~ 40 min at default tolerance
#' summary(f)
#' }
"scs"
