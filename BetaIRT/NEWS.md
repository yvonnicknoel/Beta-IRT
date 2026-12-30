# BetaIRT 0.3.1 (2026-10-28)

Bug fixes to the estimation engine. None of them changes item estimates, log-likelihoods or EAP
person scores of any model; stored fits are reproduced to the last digit.

* `Predict()` (hence `predict()` and the expected-response-curve plots) ignored
  the scale ratio: the interior mean and the 5-95% quantiles were those of the
  Beta, not of the Libby-Novick distribution. The mean now uses
  `m/S * 2F1(1, n; S+1; 1 - exp(rho))` and the quantiles are pushed through the
  sampler map `q / (q + exp(rho) (1 - q))`. `Fitted()` and `item_fit()` were
  already correct.
* `JML.theta()` and `ML.theta()` built the person score without the
  Libby-Novick corrections, so `fit$theta`, `scores()$theta` and `SEtheta()`
  of a model with `rho != 0` maximised the wrong likelihood.
* `ML.theta()` and `thetaObsInfo()` added the two-sided boundary score under
  `boundary = "none"` and `"constant"`, where the likelihood has no such term;
  the ML person scores and their standard errors of every model were off under
  these options.
* `betairt(start = )` warm start from a fitted object (item parameters copied
  by column name, `item@group` falling back on `item`, EAP scores and group
  latent parameters), used by `dif_test()` and `wording_test()` so that a
  released multi-group fit starts from the invariant fit it nests;
  `dif_test()` warns when a likelihood ratio is negative.
* `refresh_methods()` re-binds the methods of a stored R6 fit to the installed
  engine; call it on fits saved by an earlier version before `predict()`,
  `Fitted()`, `item_fit()` or `scores()`.

# BetaIRT 0.3.0 (2026-10-05)

* Generalized Beta Response Model: `brm(data, scale.ratio = TRUE)` frees the
  item scale-ratio parameter `rho` (Libby-Novick conditional distribution,
  `rho = 0` recovering the Beta), with analytic gradient and expected
  information; `priors = "none"` for marginal maximum likelihood.
* `boundary = "constant"`: theta-independent zero/one inflation with item
  intercepts `g0`, `g1`.
* Multi-group estimation (`group`, `group.free`), `dif_test()`, parameter ties
  across items (`tie`), `wording_test()`, and `latent.sd = "free"`.
