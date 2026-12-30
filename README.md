# Beta item response models

This repository holds the R package **BetaIRT**, which fits Beta item response models for continuous
bounded responses, and the code that reproduces the results of the papers using it.

To install the package from this repository:

```r
install.packages("remotes")
remotes::install_github("yvonnicknoel/Beta-IRT", subdir = "BetaIRT")
```

or, once it is on CRAN, with `install.packages("BetaIRT")`.

| Folder | Content |
|---|---|
| [`BetaIRT`](BetaIRT) | Source of the R package |
| [`GBRM`](GBRM) | Code of the paper: Noel, Y. (in press). A Generalized Beta Response Model for Continuous Item Responses with Heterogeneous Acceptance and Refusal Scales. *Psychometrika*. |

Contact: Yvonnick Noel, Department of Psychology, Rennes 2 University, yvonnick.noel@univ-rennes2.fr

The code is distributed under the GPL-3 license.
