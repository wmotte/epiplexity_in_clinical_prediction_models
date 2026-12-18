# Epiplexity for shrinkage and variable selection in clinical prediction models

![Graphical abstract in five panels: the spread of calibration slopes in small samples, the learning curve, the choice of the ridge penalty, the choice of predictor blocks, and calibration against loss for each method](ms/figures/graphical_abstract.png)

This repository holds the R code, data cards and result tables behind the paper ‘Epiplexity for shrinkage and variable selection in clinical prediction models: a simulation and empirical study’ by Willem M. Otte and Sem L. Kampman (UMC Utrecht Brain Center).

## The question

Models based on small numbers of patients will generally predict risks that are too extreme. It is desirable to shrink them towards the average risk, but the degree of shrinkage will again need to be estimated from the same small sample. We have therefore investigated whether the sequence of errors as successive patients are added to the model might be useful both for choosing the degree of shrinkage and for deciding which groups of predictors to keep.

Randomly order the patients, fit a model to some initial number, predict the following number, include them in the data and continue. Add the log-loss for each group of predictions to obtain the total, the prequential code length. Deduct the log-loss when the last model is applied to its training data to obtain our estimate of epiplexity, a quantity introduced by Finzi et al. (2026). The ridge penalty, or set of blocks of predictors, giving the minimum code length is selected. When fitting regression models to convergence, this estimate of epiplexity is the regret of predictive minimum description length, a criterion long used for choosing penalties and selecting predictors.

## What we found

None of our three primary hypotheses was supported.

- Ridge with the penalty chosen by minimum code length gave smaller excess log-loss than heuristic shrinkage, bootstrap shrinkage and Firth’s correction in all 48 core scenarios. Compared with cross-validated ridge, it gave smaller loss for 4, larger loss for 12, and a difference within Monte Carlo error for 32.
- For 3 events per candidate predictor, the median calibration slope was close to 1 (range over scenarios 0.95–1.09), but only 32% of individual models had slopes from 0.9 to 1.1.
- Block selection gave the smallest log-loss of the feasible methods for 1000 or 5000 predictors when there were 500 patients, if the correct number of blocks was supplied. With 100 patients it usually gave the same predicted risk for everyone.
- For 3 of the 6 datasets, there was greater variation in calibration between populations than between methods of analysis.

Thus there should be an adequate number of events, and models should be validated in the population in which they will be used.

## What is in the repository

| Folder | Content |
|---|---|
| `R/`, `man/`, `tests/` | The R functions: code length estimators, comparison methods and validation measures, with help pages and tests |
| `sim/` | Both simulation studies, with summary tables |
| `emp/` | The empirical study of six datasets, with its data cards and summary tables |
| `math/` | Numerical checks of the derivations, and the script for Figure 1 |
| `ms/` | Scripts for the graphical abstract and Figures 2 to 5, with the figures and the numbers behind them |

### Names in the code and in the paper

The code has abbreviated names for convenience. These have been replaced with more informative names in the paper.

| Code | Paper |
|---|---|
| E1 ridge, E1 lasso | E_ridge, E_LASSO |
| E2 | E_shrink |
| E3 | Evidence ridge |
| E5 | E_block |
| Part A | First simulation study (5 to 50 predictors) and the empirical study |
| Part B | Second simulation study (1000 or 5000 predictors) |
| `nwtco` | NWTS |

## Getting started

Download or clone this repository and start R (we used 4.6.1) in its folder. Install the packages once:

```r
renv::restore()
install.packages(c("patchwork", "ggtext"))  # only for the graphical abstract
```

Then load the functions and choose a ridge penalty by code length. The example uses simulated data for 250 patients and 10 predictors. For your own data, replace `d$X` with a numeric matrix of standardised predictors and `d$y` with a vector of 0s and 1s.

```r
devtools::load_all()  # loads all functions in R/

set.seed(1)
d <- sim_logistic(250, rep(0.35, 10), prev = 0.2)

fit <- learner_epi_tune("ridge")(d$X, d$y)
fit               # intercept and ten coefficients
attr(fit, "tau")  # the chosen penalty
```

## Repeating the analyses

All scripts should be run from the top-level directory. The pilot versions run much more quickly than the full runs, which take hours.

```bash
export VECLIB_MAXIMUM_THREADS=1        # macOS: one thread per worker

Rscript sim/run_all.R --demo           # first simulation study, pilot
Rscript sim/run_B.R --demo             # second simulation study, pilot
Rscript emp/run_all.R --demo           # empirical study, 10 samples per setting

Rscript sim/run_all.R --full           # full runs
Rscript sim/run_B.R --full
Rscript emp/run_all.R

Rscript ms/scripts/results_figures.R   # Figures 2 to 5
Rscript ms/scripts/graphical_abstract.R
```

The figure scripts require results from all models in the full simulations. These files contain one line per fitted model, and are too large to include here. Summary tables are in the `sim/results/` and `emp/results/` directories, and some will be overwritten by a new run. It would be prudent to make a separate copy of the repository before doing this.

## Data

We have not included any patients’ data in the repository. Scripts are provided to download the International Stroke Trial, UCI Heart Disease and TrialBench datasets. GUSTO-I is read from the `predtools` package, and the Rotterdam and German breast cancer cohorts and the National Wilms Tumor Study from the `survival` package. Details of source, licence, outcome and predictors for each dataset are given in [`emp/DATA_CARDS.md`](emp/DATA_CARDS.md). You should consult the licence of a dataset before using it.

Contains information from the International Stroke Trial database, which is made available under the ODC Attribution License.

## Contact

Questions and corrections are welcome as a GitHub issue, or by email to Willem M. Otte (w.m.otte@umcutrecht.nl).

## Licence

The code is available under the GNU General Public License, version 3 or later. See [`LICENSE.md`](LICENSE.md).
