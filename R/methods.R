#' Methods for \code{raceNMA} objects
#'
#' Methods for the output of \code{\link{raceNMA}}. \code{print} gives a compact overview of
#' the fitted model; \code{summary} reports posterior summaries of the relative treatment effects,
#' SUCRA and MNBT values, the posterior distribution of the number of clusters K, and
#' (with at least two chains) potential scale reduction factors; \code{plot} dispatches to the
#' package's plotting functions according to \code{type}; and \code{as.mcmc.list} converts the draws
#' of the relative treatment effects to a \code{coda} \code{mcmc.list} (call it via \code{coda::as.mcmc.list()}).
#'
#' @param x,object An object of class \code{raceNMA}, i.e., the output of \code{\link{raceNMA}}.
#' @param type The type of plot: \code{"trace"} (trace plots of the relative treatment effects,
#'   see \code{\link{traceplot_mu}}), \code{"K"} (trace plot of the number of clusters,
#'   see \code{\link{traceplot_K}}), \code{"cluster"} (posterior rank probabilities,
#'   see \code{\link{clusterplot_ranks}}), \code{"cumulative"} (cumulative rank probabilities,
#'   see \code{\link{cumulativeprobplot_ranks}}), or \code{"forest"} (forest plot,
#'   see \code{\link{forestplot}}).
#' @param names An optional character vector of J treatment names. Defaults to the names stored in
#'   the \code{raceNMA} object, if any.
#' @param level For \code{summary}, the credible level (as a proportion) of the intervals reported for
#'   the relative treatment effects. Defaults to 0.95.
#' @param mnbt_level For \code{summary}, the credible level (as a proportion) of the intervals reported for
#'   the MNBT. Defaults to 0.50.
#' @param digits For \code{print.summary.raceNMA}, the number of significant digits to print.
#' @param ... For \code{plot}, further arguments passed to the underlying plotting function
#'   (e.g., \code{label_ranks} for \code{type = "cluster"}, or \code{level} and
#'   \code{order_by_average} for \code{type = "forest"}); arguments that the chosen plot does
#'   not use are ignored. Unused for the other methods.
#'
#' @return \code{print} returns \code{x} invisibly. \code{summary} returns an object of class
#'   \code{summary.raceNMA}, a list with elements \code{mu} (posterior mean and credible interval of
#'   each relative treatment effect), \code{sucra_mnbt} (see \code{\link{calculate_SUCRA_MNBT}}),
#'   \code{K} (posterior distribution of the number of clusters), \code{rhat} (see
#'   \code{\link{calculate_Rhat}}; \code{NULL} with a single chain), and the credible levels used.
#'   \code{plot} returns a ggplot. \code{as.mcmc.list} returns a \code{coda} \code{mcmc.list}
#'   with one \code{mcmc} object per chain and one variable per treatment.
#'
#' @examples
#' fit <- raceNMA(mu_hat=c(0,0,1,1), s=c(.1,.1,.1,.1), seed=1, verbose=FALSE)
#' fit
#' summary(fit)
#' plot(fit, type="forest")
#' plot(fit, type="cluster", label_ranks=1:4)
#' coda::effectiveSize(coda::as.mcmc.list(fit))
#'
#' @name raceNMA-methods
#' @aliases print.raceNMA summary.raceNMA print.summary.raceNMA plot.raceNMA as.mcmc.list.raceNMA
NULL

#' @rdname raceNMA-methods
#' @export
print.raceNMA <- function(x, ...){
  settings <- attr(x, "settings", exact = TRUE)
  if(is.null(settings)){
    ## e.g., a subset of columns of a raceNMA object that has lost its attributes
    return(NextMethod())
  }
  J <- (ncol(x) - 3) / 3
  n_chains <- length(unique(x$chain))
  cat("RaCE-NMA model fit (class 'raceNMA')\n")
  cat("  Treatments (J):          ", J, "\n", sep = "")
  nms <- attr(x, "treatment_names", exact = TRUE)
  if(!is.null(nms)){cat("  Treatment names:         ", paste(nms, collapse = ", "), "\n", sep = "")}
  cat("  Input:                   ", settings$input, "\n", sep = "")
  cat("  Direction:               ", settings$direction, " (",
      if(identical(settings$direction, "increasing")) "larger" else "smaller",
      " effects are more effective)\n", sep = "")
  cat("  Chains:                  ", n_chains, "\n", sep = "")
  cat("  Retained draws:          ", nrow(x), " in total (about ", round(nrow(x) / n_chains),
      " per chain)\n", sep = "")
  cat("  Posterior mean of K:     ", format(round(mean(x$K), 2), nsmall = 2), "\n", sep = "")
  cat("Use summary() for posterior summaries, plot() for graphics, and as.data.frame() to see the draws.\n")
  invisible(x)
}

#' @rdname raceNMA-methods
#' @export
summary.raceNMA <- function(object, level = 0.95, mnbt_level = 0.50, names = NULL, ...){
  if(is.null(names)){names <- .mcmc_names(object)}
  x <- .check_mcmc(object)
  mu_cols <- grep("^mu[0-9]+$", colnames(x))
  J <- length(mu_cols)
  if(!is.null(names) && length(names) != J){stop("Incorrect length of names argument")}
  trt_names <- if(is.null(names)) paste0("Treatment ", 1:J) else names

  mu_draws <- x[, mu_cols, drop = FALSE]
  mu_table <- data.frame(
    Treatment = trt_names,
    Mean = unname(apply(mu_draws, 2, mean)),
    Lower = unname(apply(mu_draws, 2, quantile, probs = (1 - level) / 2)),
    Upper = unname(apply(mu_draws, 2, quantile, probs = (1 + level) / 2)),
    stringsAsFactors = FALSE
  )

  K_table <- as.data.frame(prop.table(table(K = x$K)), responseName = "Probability")
  K_table$K <- as.integer(as.character(K_table$K))

  n_chains <- length(unique(x$chain))
  rhat <- if(n_chains >= 2) calculate_Rhat(x, names = names) else NULL

  structure(
    list(mu = mu_table,
         sucra_mnbt = calculate_SUCRA_MNBT(mcmc = x, level = mnbt_level, names = names),
         K = K_table, rhat = rhat, level = level, mnbt_level = mnbt_level,
         n_chains = n_chains, n_draws = nrow(x),
         direction = attr(object, "settings", exact = TRUE)$direction),
    class = "summary.raceNMA"
  )
}

#' @rdname raceNMA-methods
#' @export
print.summary.raceNMA <- function(x, digits = 3, ...){
  cat("RaCE-NMA model summary (", x$n_chains, " chain(s), ", x$n_draws, " retained draws)\n\n", sep = "")
  cat("Relative treatment effects: posterior mean and ", x$level * 100, "% CrI\n", sep = "")
  print(x$mu, row.names = FALSE, digits = digits)
  cat("\nSUCRA and MNBT (", x$mnbt_level * 100, "% CrI), ordered by SUCRA\n", sep = "")
  print(x$sucra_mnbt, row.names = FALSE, digits = digits)
  cat("\nPosterior distribution of the number of clusters, K\n")
  print(x$K, row.names = FALSE, digits = digits)
  if(!is.null(x$rhat)){
    cat("\nPotential scale reduction factors (R-hat) for the relative treatment effects\n")
    print(x$rhat$psrf, digits = digits)
  }
  invisible(x)
}

#' @rdname raceNMA-methods
#' @export
plot.raceNMA <- function(x, type = c("trace", "K", "cluster", "cumulative", "forest"),
                         names = NULL, ...){
  type <- match.arg(type)
  switch(type,
         trace = traceplot_mu(x, names = names),
         K = traceplot_K(x),
         cluster = clusterplot_ranks(mcmc = x, names = names, ...),
         cumulative = cumulativeprobplot_ranks(mcmc = x, names = names),
         forest = forestplot(mcmc = x, names = names, ...))
}

#' @rdname raceNMA-methods
#' @export
as.mcmc.list.raceNMA <- function(x, names = NULL, ...){
  if(is.null(names)){names <- .mcmc_names(x)}
  x <- .check_mcmc(x)
  mu_cols <- grep("^mu[0-9]+$", colnames(x))
  J <- length(mu_cols)
  if(!is.null(names) && length(names) != J){stop("Incorrect length of names argument")}
  var_names <- if(is.null(names)) colnames(x)[mu_cols] else names

  start_iter <- min(x$iteration)
  end_iter <- max(x$iteration)
  thin <- if(nrow(x) > 1) diff(x$iteration[1:2]) else 1
  chain_id <- as.numeric(x$chain)
  chains <- lapply(sort(unique(chain_id)), function(ch){
    draws <- as.matrix(x[chain_id == ch, mu_cols, drop = FALSE])
    colnames(draws) <- var_names
    coda::mcmc(draws, start = start_iter, end = end_iter, thin = thin)
  })
  coda::mcmc.list(chains)
}
