# A Generalized Beta Response Model: code

`gbrm-paper.R` reproduces the figures, the tables and the numbers of the paper, in the order of the text:

```sh
Rscript gbrm-paper.R
```

It takes about 3 minutes on 4 cores (the default; `GBRM_CORES` changes it). Figures and the supplementary tables are written to `output/`; the rest is
printed.

## Requirements

- R 4.1 or later, and an internet connection on the first run (for the data);
- **BetaIRT 0.3.1**, the version used in the paper. Results may differ slightly with a later one. To install this
  exact version:

```r
install.packages("remotes")
remotes::install_github("yvonnicknoel/Beta-IRT", subdir = "BetaIRT", ref = "v0.3.1")
```

## Files

| File | Content |
|---|---|
| `gbrm-paper.R` | Main script |
| `gbrm-simulation.R` | Recovery simulation of Sections 5.1-5.4 (13 min on 48 cores) |
| `gbrm-dif-simulation.R` | Simulation of differential item functioning, Section 5.5 (2.5 h on 48 cores) |
| `gbrm-quadrature-check.R` | Numerical checks of Section 4 (a few minutes on 20 cores) |
| `results/` | Stored results of the two simulations, read by the main script |

The simulations use fixed seeds. They write to `output/`, so the stored results are never overwritten. The
environment variable `GBRM_CORES` sets the number of processes, and `GBRM_REPS` the number of replications.

In the results, the suffixes `_g` and `_b` (or the prefixes `G_` and `B_`) stand for the GBRM and the BRM,
and `rho` is the scale-ratio parameter, on the log scale.

## Data

The data of Section 6 were collected and made public by Kuhlmann, Dantlgraber and Reips (2017,
<https://doi.org/10.3758/s13428-016-0850-x>). The script downloads them from <https://osf.io/gvqjs/> and
checks that the file is the one used in the paper. They are not redistributed here.
