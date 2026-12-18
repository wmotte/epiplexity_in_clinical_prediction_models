# epiplexr-package.R
# ------------------------------------------------------------------------------
# Package-level documentation. Epiplexity (Finzi et al. 2026) is the structural
# information a bounded learner extracts from data. For GLMs and Cox models
# fitted to convergence it reduces to predictive-MDL regret; this package
# estimates it prequentially and uses it to tune and assess shrinkage, always
# next to the classical comparators described by Steyerberg (2019, Ch 13).
# ------------------------------------------------------------------------------

#' epiplexr: epiplexity-guided shrinkage and selection for clinical prediction
#'
#' Prequential estimators of epiplexity for logistic and Cox regression, and
#' the classical shrinkage comparators they are judged against.
#'
#' @keywords internal
#' @importFrom rlang .data %||%
"_PACKAGE"
