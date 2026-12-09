#' Fit a Bayesian Rank-Clustered Estimation model for Network Meta-Analysis (RaCE-NMA). Recommended for internal use only; use raceNMA instead.
#'
#' This function fits a Bayesian RaCE-NMA model to data from a previous network meta-analysis.
#'
#' @import invgamma
#' @import mvtnorm
#' @import reshape2
#' @importFrom stats dnorm
#' @importFrom stats na.exclude
#' @importFrom stats quantile
#' @importFrom stats rbinom
#' @importFrom stats rnorm
#' @importFrom stats runif
#' @importFrom stats var
#'
#' @param posterior A matrix or data frame of posterior draws of relative intervention effects based on a previous NMA. The (i,j) is the ith draw of the effect of intervention j.
#' @param mu_hat A vector of estimated average relative intervention effects based on a previous NMA. The jth entry is the effect of intervention j. Ignored if \code{posterior} is supplied.
#' @param cov A variance covariance matrix of relative intervention effects based on a previous NMA. The (i,j) entry is the covariane between intervention i and j's effects. Ignored if \code{posterior} is supplied.
#' @param s A vector of the estimated standard deviations of each intervention. The jth entry is the standard deviation of intervention j. Ignored if \code{posterior} is supplied.
#' @param mu0 The hyperparameter mu0 (on the original scale of the inputted effects). If \code{NULL}, set to mean(mu_hat).
#' @param sigma0 The hyperparameter sigma_0. If \code{NULL}, set to sqrt(10*var(mu_hat)) which aims to be minimally informative.
#' @param tau The standard deviation of the Metropolis Hastings proposal distribution. If \code{NULL}, set to \code{0.5*max(abs(diff(sort(mu_hat))))}.
#' @param nu0 A numeric vector for the initialization of worth parameters, mu, in the MCMC algorithm. Default to \code{NULL}, indicating random initialization.
#' @param iter A numeric indicating the total number of outer MCMC iterations (i.e., the number of times the partition is updated in the Gibbs sampler).
#' @param nu_iter A numeric indicating the number of times each worth parameter is drawn per update of the parameter partition. There will be a total of \code{iter}x\code{nu_iter} samples from the posterior.
#' @param direction Either \code{"decreasing"} (the default) or \code{"increasing"}, indicating whether smaller or larger relative treatment effects indicate a more effective treatment. Internally, the model always clusters on a "smaller is better" scale, negating the inputs when \code{direction = "increasing"} and negating the output back to the original scale before returning. This only changes which treatments are inferred to be "better" (i.e., clustered together in earlier ranks); it does not change the units of \code{mu_hat}, \code{nu0}, or the returned draws.
#' @return A list of 4 elements: \code{mu}, a (\code{iter}x\code{nu_iter})x\code{J} matrix of approximate posterior draws of the intervention-specific worth parameters, mu; \code{nu} a (\code{iter}x\code{nu_iter})x\code{J} matrix of the unique parameter values corresponding to the jth partition cluster in posterior draw i, \code{g} a a (\code{iter}x\code{nu_iter})x\code{J} matrix indicating the cluster membership of object j in posterior draw i, and \code{K} a vector of the number of non-empty partition clusters in each posterior draw.
#'
#' @keywords internal
fit_raceNMA <-  function(posterior=NULL, mu_hat=NULL, cov=NULL, s=NULL, mu0=NULL, sigma0=NULL, tau, nu0, iter, nu_iter,
                         direction = c("decreasing","increasing")){
  direction <- match.arg(direction)

  ## Checks to ensure appropriate data provided
  if(!is.null(posterior)){
    corr <- TRUE
    if(!is.null(mu_hat)){
      rm(mu_hat)
      warning("Since `posterior` provided, ignoring mu_hat")
    }
    if(!is.null(s)){
      rm(s)
      warning("Since `posterior` provided, ignoring s")
    }
    if(!is.null(cov)){
      rm(cov)
      warning("Since `posterior` provided, ignoring cov")
    }
    mu_hat <- apply(posterior,2,mean)
    cov <- cov(posterior)
  }else{
    if(is.null(mu_hat)){stop("If posterior samples are not provided, must supply mu_hat")}
    if(!is.null(cov)){
      corr <- TRUE
      if(!is.null(s)){
        rm(s)
        warning("Since `posterior` provided, ignoring s")}
    }else{
      corr <- FALSE
      if(is.null(s)){stop("If posterior samples and cov are not provided, must supply s")}
      if(!is.null(cov)){
        rm(cov)
        warning("Since `posterior` provided, ignoring cov")
      }
    }
  }
  J <- length(mu_hat)
  if(corr){
    if(nrow(cov)!=J){stop("length(mu_hat) must equal nrow(cov)")}
  }else{
    if(length(s)!=J){stop("mu_hat and s must be of the same length")}
  }

  ## The model always clusters on a "smaller is better" scale internally. When
  ## larger values indicate a more effective treatment, negate mu_hat (and any
  ## user-supplied starting partition nu0 and prior mean mu0) here, and negate mu/nu back to the
  ## original scale just before returning. `cov` and `s` are unaffected, since
  ## negating a random vector leaves its (co)variance unchanged.
  if(direction=="increasing"){
    mu_hat <- -mu_hat
    if(!is.null(nu0)){nu0 <- -nu0}
    if(!is.null(mu0)){mu0 <- -mu0}
  }

  if(is.null(mu0)){mu0 <- mean(mu_hat)}
  if(is.null(sigma0)){sigma0 <- sqrt(10*var(mu_hat))}

  ## pre-compute Cholesky factor of `cov` once; reuse it for every MVN density
  if(corr){
    logdmvn <- make_logdmvnorm(cov)
  }

  ## pre-allocate all sample containers to their final size.
  n_samples <- iter * nu_iter
  nu_samples <- matrix(NA_real_, nrow = n_samples, ncol = J)
  g_samples  <- matrix(NA_integer_, nrow = n_samples, ncol = J)
  K_samples  <- integer(n_samples)
  curr <- 1
  if (is.null(tau)){
    tau <- 0.5*max(abs(diff(sort(mu_hat))))
  }
  if (is.null(nu0)) {
    if(corr){
      nu <- rnorm(J,mean=mu_hat,sd=tau)
    }else{
      nu <- rnorm(J,mean=mu_hat,sd=tau)
    }
    g <- 1:J
    K <- J
  }else {
    g <- as.numeric(factor(nu0))
    K <- length(unique(g))
    nu <- as.numeric(levels(factor(nu0)))
  }

  for (it in 1:iter) {
    ## Update partitions, g (and correspondingly, K)
    if(corr){
      g_curr <- sample_partition_correlation(mu_hat=mu_hat, J=J, nu=nu, g=g, K=K, mu0=mu0,
                                             sigma0=sigma0, cov=cov, tau=tau)
      g <- g_curr$g
      nu<- g_curr$nu
      K <- g_curr$K
    }else{
      g_curr <- sample_partition_independence(mu_hat=mu_hat, J=J, nu=nu, g=g, K=K, mu0=mu0,
                                              sigma0=sigma0, s=s, tau=tau)
      g <- g_curr$g
      K <- g_curr$K
    }

    ## Update nu
    nu_curr <- matrix(data = NA, nrow = nu_iter, ncol = K)
    if(corr){
      loglik_curr <- logdmvn(mu_hat, nu[g])
      for(nu_it in 1:nu_iter){
        for(k in 1:K){
          nu_prop <- nu
          nu_prop[k] <- nu[k]+rnorm(1,mean=0,sd=tau)
          loglik_prop <- logdmvn(mu_hat, nu_prop[g])
          logtransition_prob <- (loglik_prop + dnorm(nu_prop[k],mu0,sigma0,log=TRUE)) -
            (loglik_curr + dnorm(nu[k],mu0,sigma0,log=TRUE))
          if(logtransition_prob > log(runif(1))){
            nu[k] <- nu_prop[k]
            loglik_curr <- loglik_prop
          }
        }
        nu_curr[nu_it,] <- nu
      }
    }else{
      for(k in 1:K){
        C_k <- which(g==k)
        precision <- sum(c(1/sigma0^2,1/s[C_k]^2))
        post_mean <- sum(c(mu0/sigma0^2,mu_hat[C_k]/s[C_k]^2))/precision
        post_sd <- sqrt(1/precision)
        nu_curr[,k] <- rnorm(nu_iter,mean=post_mean,sd=post_sd)
      }
      nu <- nu_curr[nu_iter,]
    }

    ## Save results; update counter
    idx <- curr:(curr + nu_iter - 1)
    g_samples[idx, ] <- rep(g, each = nu_iter)
    K_samples[idx] <- K
    nu_samples[idx, 1:K] <- nu_curr
    curr <- curr + nu_iter
  }

  ## Build mu (single vectorised matrix lookup)
  row_idx <- rep(seq_len(n_samples), times = J)
  mu_samples <- matrix(nu_samples[cbind(row_idx, as.vector(g_samples))],
                       nrow = n_samples, ncol = J)

  if(direction=="increasing"){
    mu_samples <- -mu_samples
    nu_samples <- -nu_samples
  }

  return(list(mu = mu_samples,
              nu = nu_samples,
              g = g_samples,
              K = K_samples))
}
