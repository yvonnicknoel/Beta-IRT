# BetaIRT

Item response models for continuous bounded responses in R:

- the Beta Response Model (BRM; Noel & Dauvier, 2007), `brm(data)`;
- the Generalized Beta Response Model (GBRM), which frees the ratio of the acceptance and refusal
  scales, `brm(data, scale.ratio = TRUE)`;
- the Beta Unfolding Model (BUM; Noel, 2014), `bum(data)`;
- the Beta Asymmetric Unfolding Model (BAUM), `baum(data)`.

Exact 0 and 1 responses are handled by a boundary component. The package also fits several groups
and tests differential item functioning (`dif_test()`).

## Installation

```r
install.packages("BetaIRT")   # from CRAN

# or from GitHub
install.packages("remotes")
remotes::install_github("yvonnicknoel/Beta-IRT", subdir = "BetaIRT")
```

## Example

```r
library(BetaIRT)
f0 <- brm(mood, priors = "none")                      # BRM
f1 <- brm(mood, priors = "none", scale.ratio = TRUE)  # GBRM
AIC(f0); AIC(f1)
coef(f1)[, c("delta", "tau", "rho")]
plot(f1)
```

`rho` is the scale-ratio parameter of the GBRM, on the log scale: `rho = 0` gives the BRM.
See `vignette("BetaIRT")` for the unfolding models.

The source of the package and the scripts that reproduce the papers using it are at
<https://github.com/yvonnicknoel/Beta-IRT>.

## References

Noel, Y. (in press). A Generalized Beta Response Model for Continuous Item Responses with
Heterogeneous Acceptance and Refusal Scales. *Psychometrika*.

Noel, Y., & Dauvier, B. (2007). A beta item response model for continuous bounded responses.
*Applied Psychological Measurement, 31*, 47-73. <https://doi.org/10.1177/0146621605287691>

Noel, Y. (2014). A beta unfolding model for continuous bounded responses. *Psychometrika, 79*(4),
647-674. <https://doi.org/10.1007/s11336-013-9361-1>
