#' Deprecated: use \code{raceNMA()} instead
#'
#' \code{mcmc_raceNMA()} has been renamed to \code{\link{raceNMA}}, which has the
#' same arguments and behavior under a more concise name, and which returns an object
#' of class \code{raceNMA} with dedicated \code{print}, \code{summary}, \code{plot} and
#' \code{as.mcmc.list} methods. \code{mcmc_raceNMA()} is retained for backward compatibility,
#' but is deprecated and will be removed in a future release.
#'
#' @inheritParams raceNMA
#'
#' @return See \code{\link{raceNMA}}.
#'
#' @examples
#' \donttest{
#' fit <- suppressWarnings(mcmc_raceNMA(mu_hat=c(0,0,1,1), s=c(.1,.1,.1,.1), seed=1, verbose=FALSE))
#' }
#' @export
mcmc_raceNMA <- function(posterior = NULL, mu_hat = NULL, cov = NULL, s = NULL, mu0 = NULL, sigma0 = NULL, tau = NULL, nu0 = NULL,
                         iter = 4000, nu_iter = 5, chains = 2, burn_prop = 0.5, thin = 1, seed = NULL,
                         cores = 1, verbose = TRUE, direction = c("decreasing","increasing"), names = NULL){
  .Deprecated("raceNMA")
  direction <- match.arg(direction)
  raceNMA(posterior = posterior, mu_hat = mu_hat, cov = cov, s = s, mu0 = mu0, sigma0 = sigma0,
          tau = tau, nu0 = nu0, iter = iter, nu_iter = nu_iter, chains = chains,
          burn_prop = burn_prop, thin = thin, seed = seed, cores = cores, verbose = verbose,
          direction = direction, names = names)
}
