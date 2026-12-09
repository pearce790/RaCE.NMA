#' Posterior relative treatment effects for non-baseline treatments based on Wang et. al (2022)
#'
#' Posterior samples of the relative treatment effects of 10 front-line immunochemotherapies
#' for follicular lymphoma, relative to the standard-of-care baseline treatment "R-CHOP",
#' from the network meta-analysis of Wang et al. (2022) as analyzed under the RaCE-NMA
#' model in Pearce and Zhou (2026). The baseline treatment itself is not included as a
#' column, since its relative treatment effect is fixed at 0 by construction in the
#' original study; see the package vignettes for how to add it back in as an eleventh,
#' near-zero-variance treatment before further analysis.
#'
#' @format A data frame with 60,000 rows (posterior draws) and 10 columns (treatments,
#'   named by column), in which the (i,j) entry is the relative treatment effect of
#'   treatment j in posterior draw i.
"wang_posterior"
