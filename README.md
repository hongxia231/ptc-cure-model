# Code for "Efficient estimation of the marginal promotion time cure model with estimated correlation structure"

R code for the simulation study and the tooth-loss application of the paper. The
working correlation structure of the marginal promotion time cure model for
clustered failure times is estimated from an eigenvector basis: the coefficients
of the basis expansion are selected by LARS with a SCAD-type adaptive penalty,
and a BIC criterion chooses the number of basis matrices together with the
penalty level. The resulting matrix is plugged into the GEE, and GEE and QIF
under independence, exchangeable and AR(1) structures serve as comparators.

All comments in the scripts are in English.

## Contents

| File | Content |
| --- | --- |
| `01-functions.R` | Estimating routines: `getlambda` (Lagrange multiplier of the Breslow-type baseline), `geq` and `geq_BIC` (GEE, with an estimated or a supplied working correlation matrix), `vargee` and `vargee_BIC` (sandwich variances), `qeq` and `varqif` (QIF and its sandwich variance). |
| `02-simulation-n10.R` | Data generation for `K = 100` clusters of size `n = 10`, with two dependence blocks (exchangeable 5 + AR(1) 5). |
| `03-simulation-n20.R` | Data generation for `K = 100` clusters of size `n = 20`, with three dependence blocks (exchangeable 5 + exchangeable 10 + AR(1) 5). |
| `04-gee-qif.R` | GEE under independence, exchangeable and AR(1) working structures and QIF under exchangeable and AR(1); reports bias, estimated and empirical variance, coverage and MSE. |
| `05-lars.R` | The proposed procedure: eigenvector basis, SCAD-type adaptive penalty, LARS path, BIC selection, the GEE refit with the selected matrix, and a sensitivity analysis that adds `j * I` to that matrix. |
| `06-figure-heatmap.R` | Heat map of the estimated inverse working correlation matrix averaged over the replications. |
| `07-application-teeth.R` | Tooth-loss application: preparation of the `Teeth` data, the five fits and the estimates with their standard errors. |

## Requirements

R, tested with 4.4.3.

```r
install.packages(c("MASS", "mvtBinaryEP", "lars", "ggplot2", "reshape2", "scales", "MST"))
```

The scripts also call `library()` for the packages that the original working
files loaded (`Matrix`, `miscTools`, `maxLik`, `nleqslv`, `foreign`, `numDeriv`,
`foreach`, `doParallel`, `bootstrap`, `boot`, `survival`, `qif`, `ncvreg`,
`msgps`, `msaenet`, `glmnet`, `dplyr`, `npcure`, `survminer`). Only `MASS`,
`mvtBinaryEP`, `lars`, `ggplot2`, `reshape2`, `scales` and `MST` are needed for
the code to run; the remaining `library()` calls can be deleted without
affecting the results.

## Running the code

The simulation scripts build on one another and are meant to be run in the order
of their prefixes, in one R session:

```r
source("01-functions.R")
source("02-simulation-n10.R")   # generates `data`; use 03-simulation-n20.R for n = 20
source("04-gee-qif.R")          # re-uses `data` and writes `geebeta`, `baseFF`
source("05-lars.R")             # re-uses `data`, `geebeta`, `baseFF`; writes `matrix_inverse_lars_res`
source("06-figure-heatmap.R")   # re-uses `matrix_inverse_lars_res`
```

`04-gee-qif.R` and `05-lars.R` do not generate data: they take the object `data`
produced by `02-simulation-n10.R` or `03-simulation-n20.R`, and `05-lars.R` also
takes the independence fit `geebeta` and the estimated baseline `baseFF` written
by `04-gee-qif.R`. The scripts therefore have to run in the same session and in
this order.

The application runs separately, after the estimating functions:

```r
source("01-functions.R")
source("07-application-teeth.R")
```

`07-application-teeth.R` is otherwise self-contained: it reads the `Teeth` data
from the `MST` package and runs the five fits on its own.

## Simulation configurations

Each of `02-simulation-n10.R` and `03-simulation-n20.R` is a single scenario. The
reported grid is obtained by editing four settings, which sit together just above
the definition of `F_0`:

| Setting | Values |
| --- | --- |
| Cure rate / censoring rate / `nu` | `10%`/`15%`/`0.7`, `40%`/`45%`/`-0.5`, `85%`/`87%`/`-2.5` (three lines, one active at a time) |
| Dependence | `corr1 <- corr2 <- 0` (independent), `0.2`/`0.4` (moderate), `0.4`/`0.8` (strong) |
| Number of clusters | `K <- 100` or `K <- 200` |
| Cluster size | `n <- 10` in `02`, `n <- 20` in `03` |

The `200 x 10` simulation tables are therefore reproduced from `02-simulation-n10.R`
with `K <- 200`.

## Data

The application uses the `Teeth` records distributed with the R package `MST`,
collected in the Dental Longitudinal Study of the Department of Veterans Affairs.
The data are public and are not redistributed here; install `MST` and run
`data("Teeth")`.

## Notes

* The two screening objects named `matrix_inverse_smv` / `matrix_inverse_smv_res`
  of the original working files were never used by any subsequent step and have
  been removed. Nothing else in the executable code was changed: apart from those
  deletions, every script parses to the same statement sequence as the original
  file it comes from.
* In `06-figure-heatmap.R` the averaged inverse correlation matrix is shifted by
  adding 1 to every entry before plotting, as in the version used for the figure;
  comment that line out if the unshifted matrix is wanted.
* `01-functions.R` defines `getlambda` three times, once before each block of
  routines, so that every block can be sourced on its own. The definitions are
  identical.
* The application analyses a single data set, so its result matrices have one row
  and the estimates are stored in row 1 (for example
  `geebeta_AR1[1, ] <- rbind(GE_AR1$beta[1:NN, ])`); the index 1 is intended and
  is not a loop counter.
* `05-lars.R` closes with three plots of the sensitivity analysis. Their axis and
  title labels are the original strings, which are not comments and were left
  untouched.
* The scripts are written for interactive use: they print estimates, variances,
  MSEs and coverage probabilities, and they do not set a seed. For an exact
  replication set the seed before generating the data, for example

  ```r
  set.seed(2024)
  data <- GetSimltData(replication)
  ```

## License

MIT; see `LICENSE`.