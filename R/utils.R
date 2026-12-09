#' Validate that exactly one of `data` or `mcmc` is supplied (internal use only)
#'
#' Several package functions accept results either as raw `data` (from a standard
#' NMA) or as `mcmc` (the output of `raceNMA()`), but not both. Supplying both
#' previously led one argument to silently overwrite the plot or table built from the
#' other; supplying neither led to an uninformative "object not found" error. This
#' helper raises a clear error in either case before any computation begins.
#'
#' @param data The `data` argument as passed by the caller.
#' @param mcmc The `mcmc` argument as passed by the caller.
#' @return Invisibly returns `NULL`. Called only for its side effect of raising an
#'   error when `data`/`mcmc` are jointly misspecified.
#' @noRd
.validate_data_or_mcmc <- function(data, mcmc){
  if(is.null(data) && is.null(mcmc)){
    stop("Must supply exactly one of `data` or `mcmc`, but neither was provided.")
  }
  if(!is.null(data) && !is.null(mcmc)){
    stop("Supply only one of `data` or `mcmc`, not both. ",
         "`data` is for results from a standard NMA; `mcmc` is for output of `raceNMA()`.")
  }
  invisible(NULL)
}

#' Validate and standardize `raceNMA` output supplied to a downstream function (internal use only)
#'
#' Accepts objects of class \code{raceNMA} (or, for backward compatibility, data frames or
#' matrices with the same structure: columns \code{chain}, \code{iteration}, \code{K}, followed
#' by J columns each of \code{mu}, \code{nu} and \code{G}). Returns a plain data frame, or
#' stops with an informative error.
#'
#' @param mcmc The object to check.
#' @noRd
.check_mcmc <- function(mcmc){
  if(is.matrix(mcmc)){mcmc <- as.data.frame(mcmc)}
  ok <- is.data.frame(mcmc) && ncol(mcmc) >= 6 && (ncol(mcmc) - 3) %% 3 == 0 &&
    identical(names(mcmc)[1:3], c("chain", "iteration", "K"))
  if(!ok){
    stop("It seems that you have supplied data instead of raceNMA output. ",
         "`mcmc` must be the output of `raceNMA()`. Please update your input arguments.")
  }
  as.data.frame(mcmc)
}

#' Extract the stored treatment names from `raceNMA` output, or NULL if unavailable (internal use only)
#' @param mcmc A \code{raceNMA} object.
#' @noRd
.mcmc_names <- function(mcmc){
  attr(mcmc, "treatment_names", exact = TRUE)
}
