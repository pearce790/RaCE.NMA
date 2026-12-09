#' Create trace plots for the mu parameter in RaCE NMA models
#'
#' This function creates trace plots for the mu parameter in the form of a ggplot.
#'
#' @importFrom magrittr %>%
#' @importFrom dplyr select
#' @import utils
#'
#' @param mcmc MCMC draws from the RaCE NMA model, in the form of the model output of the \code{raceNMA} function.
#' @param names A vector of intervention names (optional). If \code{mcmc} is a \code{raceNMA} object with stored treatment names, these are used by default.
#'
#' @return A ggplot of trace plots for the mu parameter.
#'
#' @examples
#' mcmc <- raceNMA(mu_hat=c(0,0,1,1), s=c(.1,.1,.1,.1), seed=1)
#' traceplot_mu(mcmc,names=paste0("Treatment ",1:4))
#' @export
traceplot_mu <- function(mcmc,names=NULL){
  if(is.null(names)){names <- .mcmc_names(mcmc)}
  mcmc <- .check_mcmc(mcmc)
  J <- (ncol(mcmc)-3)/3
  mu_posterior <- mcmc[,c("chain","iteration",paste0("mu",1:J))]
  if(is.null(names)){
    names(mu_posterior)[3:ncol(mu_posterior)] <- paste0("Treatment ",1:J)
  }else{
    if(length(names)!=length(grep("mu",names(mcmc)))){stop("Incorrect length of names argument")}
    names(mu_posterior)[3:ncol(mu_posterior)] <- names
  }
  mu_posterior <- melt(mu_posterior,id.vars = 1:2)
  g <- ggplot(data=mu_posterior,aes(x=iteration,y=value,color=chain))+
    geom_line()+facet_wrap(~variable,scales = "free_y")+theme_minimal()+
    theme(panel.grid.minor = element_blank(),panel.grid.major.x = element_blank())+
    labs(x="Iteration",y=expression("Posterior of"~mu),color="Chain")
  return(g)
}
