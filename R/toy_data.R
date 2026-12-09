#' Toy data of simulated posterior relative treatment effects
#'
#' A simulated dataset of relative treatment effects for \eqn{J=4} toy treatments across
#' 10,000 independent posterior draws, used to demonstrate the package on a small example
#' (Simulation Study 2 of Pearce and Zhou (2026)). Draws for treatment \eqn{j} were
#' simulated independently as \eqn{\text{Normal}(\hat\mu_j,\hat{s}_j^2)}, with
#' \eqn{\hat\mu=(-1,0,1,0)} and \eqn{\hat{s}=(0.1,0.1,0.1,1)}; see the "reproducibility"
#' vignette for the exact generating code.
#'
#' @format A data frame with 10,000 rows (posterior draws) and 4 columns (treatments), in
#'   which the (i,j) entry is the simulated relative treatment effect of treatment j in
#'   posterior draw i.
"toy_data"
