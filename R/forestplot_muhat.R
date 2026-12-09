#' Deprecated: use \code{forestplot()} instead
#'
#' \code{forestplot_muhat()} has been renamed to \code{\link{forestplot}}, which has the
#' same arguments and behavior under a more concise name. \code{forestplot_muhat()} is
#' kept as a deprecated alias for backward compatibility and will be removed in a future
#' release; please update existing code to call \code{forestplot()} directly.
#'
#' @inheritParams forestplot
#'
#' @return See \code{\link{forestplot}}.
#'
#' @examples
#' data("toy_data")
#' forestplot_muhat(data=toy_data,names=paste0("Treatment ",1:4))
#' @export
forestplot_muhat <- function(data=NULL,mcmc=NULL,names=NULL,level=0.95,order_by_average=TRUE){
  .Deprecated("forestplot")
  forestplot(data=data,mcmc=mcmc,names=names,level=level,order_by_average=order_by_average)
}
