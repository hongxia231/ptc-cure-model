# Code for "Efficient estimation of the marginal promotion time cure model with estimated correlation structure"

R code accompanying the manuscript submitted to *Scandinavian Journal of Statistics*.
It implements the eigenvector-basis working correlation matrix selected by least angle
regression (LARS) for the marginal promotion time cure model with clustered failure times,
together with the GEE and QIF comparators used in the simulation study and in the
tooth-loss application.

## Contents

| File | Content |
| --- | --- |
| `01-functions.R` | Core functions: baseline (`getlambda`), GEE (`geq`, `vargee`), QIF (`qeq`, `varqif`), and their BIC counterparts (`geq_BIC`, `vargee_BIC`). |
| `02-simulate-n10.R` | One simulation scenario for `n = 10`: generates the clustered cure data and leaves the sample in memory. |
| `03-simulate-n20.R` | The same for `n = 20`. |
| `04-gee-qif.R` | GEE fits with independence, exchangeable and AR(1) working structures, and QIF with an AR(1) structure. |
| `05-lars.R` | The proposed procedure: eigenvector basis, SCAD penalty, LARS selection, ridge correction, and the resulting weighted estimating equation. |
| `06-figure-heatmap.R` | Heat maps of the estimated inverse working correlation matrix (Figure 1 of the paper). |
| `07-application-teeth.R` | Analysis of the tooth-loss data (Section 5): data preparation, cure-rate evidence, the five fits and the entries of Table 9. |

## Requirements

R (tested with 4.4.3) and the following packages:

```r
install.packages(c(
  "MASS", "Matrix", "miscTools", "maxLik", "nleqslv", "numDeriv",
  "foreach", "doParallel", "bootstrap", "boot", "survival", "mvtBinaryEP",
  "qif", "ncvreg", "msgps", "msaenet", "glmnet", "lars",
  "MST", "dplyr", "npcure", "survminer", "ggplot2", "reshape2", "scales"
))
```

## Running the code

The scripts build on one another and are meant to be run in the order of their prefixes,
in a single R session:

```r
source("01-functions.R")
source("02-simulate-n10.R")   # generates `data`; use 03 for n = 20
source("04-gee-qif.R")        # fits, using the `data` just generated
source("05-lars.R")
source("06-figure-heatmap.R") # reads `matrix_inverse_lars_res` from 05-lars.R
```

`04-gee-qif.R` and `05-lars.R` do not generate data themselves: they take the object `data`
returned by `02-simulate-n10.R` (or `03-simulate-n20.R`), so the scripts must be run in the
same session and in this order. `06-figure-heatmap.R` likewise reads
`matrix_inverse_lars_res`, the list of estimated inverse correlation matrices produced by
`05-lars.R`.

The application in `07-application-teeth.R` is self-contained: it loads the `Teeth` data
from the `MST` package and does not need the simulation scripts.

## Simulation configurations

Each of `02-simulate-n10.R` and `03-simulate-n20.R` is a single scenario. The reported
grid is obtained by editing four settings, which sit together just above the call to
`GetSimltData`:

| Setting | Values |
| --- | --- |
| Cure rate / censoring / `nu` | `10%`/`15%`/`0.7`, `40%`/`45%`/`-0.5`, `85%`/`87%`/`-2.5` (the three are given as commented lines, one active at a time) |
| Dependence | `corr1 <- corr2 <- 0` (independent), `0.2`/`0.4` (weak), `0.4`/`0.8` (strong) |
| Number of clusters | `K <- 100` or `K <- 200` |
| Cluster size | `n <- 10` in `02`, `n <- 20` in `03` |

The `200 × 10` tables are therefore reproduced from `02-simulate-n10.R` with `K <- 200`.

## Data

The application uses the `Teeth` records distributed with the R package `MST`, collected
in the Dental Longitudinal Study of the Department of Veterans Affairs. The data are
public and are not redistributed here; install `MST` and run `data("Teeth")`.

## Notes on reproducibility

The simulation scripts are written for interactive use: they print estimates, empirical
variances, sandwich variances, mean squared errors and coverage probabilities to the
console. For an exact replication of the reported tables, set the seed before generating
each replication and store the returned objects, for example

```r
set.seed(2024)
data <- GetSimltData(replication)
saveRDS(list(beta = geebeta_LARS1, se = geeSE_LARS1), "lars-n10-strong.rds")
```

`01-functions.R` defines `getlambda` more than once, in the blocks that build the GEE, QIF
and BIC routines; the definitions are identical, so the order of sourcing does not matter.

## License

MIT; see `LICENSE`.
