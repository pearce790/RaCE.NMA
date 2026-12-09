library(ggplot2)

fit <- raceNMA(mu_hat=c(0,0,1,1),s=c(.1,.1,.1,.1),names=c("A","B","C","D"),
               seed=1,chains=2,iter=500,verbose=F)

test_that("print.raceNMA gives a compact overview and returns the object invisibly", {
  out <- capture.output(res <- withVisible(print(fit)))
  expect_false(res$visible)
  expect_identical(res$value, fit)
  expect_true(any(grepl("RaCE-NMA model fit", out)))
  expect_true(any(grepl("Treatments \\(J\\):\\s+4", out)))
  expect_true(any(grepl("A, B, C, D", out)))
  expect_true(any(grepl("smaller effects are more effective", out)))
  ## compact: far shorter than printing the draws
  expect_lt(length(out), 15)
})

test_that("print.raceNMA reports the direction", {
  fit_inc <- raceNMA(mu_hat=c(0,1),s=c(.1,.1),seed=1,chains=1,iter=5,verbose=F,direction="increasing")
  out <- capture.output(print(fit_inc))
  expect_true(any(grepl("larger effects are more effective", out)))
})

test_that("print.raceNMA falls back to data frame printing without settings", {
  stripped <- fit
  attr(stripped, "settings") <- NULL
  out <- capture.output(print(stripped))
  expect_false(any(grepl("RaCE-NMA model fit", out)))
})

test_that("summary.raceNMA returns the expected components", {
  s <- summary(fit)
  expect_s3_class(s, "summary.raceNMA")
  expect_equal(s$mu$Treatment, c("A","B","C","D"))
  expect_equal(names(s$mu), c("Treatment","Mean","Lower","Upper"))
  expect_equal(s$mu$Mean, unname(colMeans(as.data.frame(fit)[,paste0("mu",1:4)])))
  expect_true(all(s$mu$Lower <= s$mu$Mean & s$mu$Mean <= s$mu$Upper))
  expect_equal(sum(s$K$Probability), 1)
  expect_equal(s$sucra_mnbt, calculate_SUCRA_MNBT(mcmc=fit, names=c("A","B","C","D")))
  expect_equal(class(s$rhat), "gelman.diag")
  expect_equal(s$n_chains, 2)
})

test_that("summary.raceNMA respects level arguments and names override", {
  s <- summary(fit, level=0.5, mnbt_level=0.8, names=c("w","x","y","z"))
  expect_equal(s$level, 0.5)
  expect_equal(s$mu$Treatment, c("w","x","y","z"))
  expect_true("MNBT (80% CrI)" %in% names(s$sucra_mnbt))
  expect_error(summary(fit, names=c("a","b")), "names")
})

test_that("summary.raceNMA works with a single chain (no R-hat)", {
  fit1 <- raceNMA(mu_hat=c(0,1),s=c(.1,.1),seed=1,chains=1,iter=20,verbose=F)
  s <- summary(fit1)
  expect_null(s$rhat)
  expect_equal(s$mu$Treatment, c("Treatment 1","Treatment 2"))
})

test_that("print.summary.raceNMA prints all sections", {
  out <- capture.output(res <- withVisible(print(summary(fit))))
  expect_false(res$visible)
  expect_true(any(grepl("posterior mean and 95% CrI", out)))
  expect_true(any(grepl("SUCRA and MNBT \\(50% CrI\\)", out)))
  expect_true(any(grepl("number of clusters", out)))
  expect_true(any(grepl("R-hat", out)))
})

test_that("plot.raceNMA dispatches to the corresponding plotting functions", {
  expect_true(is_ggplot(plot(fit)))
  expect_true(is_ggplot(plot(fit, type="trace")))
  expect_true(is_ggplot(plot(fit, type="K")))
  expect_true(is_ggplot(plot(fit, type="cluster")))
  expect_true(is_ggplot(plot(fit, type="cumulative")))
  expect_true(is_ggplot(plot(fit, type="forest")))

  expect_equal(plot(fit, type="K")$labels$y, traceplot_K(fit)$labels$y)
  expect_equal(plot(fit, type="forest", level=0.8)$data, forestplot(mcmc=fit, level=0.8)$data)
  expect_equal(plot(fit, type="cluster", label_ranks=1:4)$data,
               clusterplot_ranks(mcmc=fit, label_ranks=1:4)$data)
  expect_equal(c(get_strip_labels(plot(fit, type="trace"))$facets$variable), c("A","B","C","D"))
  expect_equal(length(plot(fit, type="cluster", label_ranks=1:2)$layers), 2)
  expect_error(plot(fit, type="bogus"))
})

test_that("as.mcmc.list.raceNMA returns one mcmc object per chain", {
  ml <- coda::as.mcmc.list(fit,start=min(fit$iteration),end=max(fit$iteration),thin=1)
  expect_s3_class(ml, "mcmc.list")
  expect_equal(length(ml), 2)
  expect_equal(coda::varnames(ml), c("A","B","C","D"))
  expect_equal(coda::nvar(ml), 4)
  expect_equal(coda::niter(ml), nrow(fit)/2)

  ## values match the draws in the data frame
  chain1 <- as.data.frame(fit)[as.numeric(fit$chain)==1, paste0("mu",1:4)]
  expect_equal(unname(as.matrix(ml[[1]])), unname(as.matrix(chain1)))

  ## consistent with calculate_Rhat
  start_iter <- min(fit$iteration)
  end_iter <- max(fit$iteration)
  thin <- diff(fit$iteration[1:2])
  mcmc_list <- list()
  for(chain_iter in 1:max(as.numeric(fit$chain))){
    tmp <- fit[as.numeric(fit$chain)==chain_iter,c(grep("mu",names(fit)))]
    names(tmp) <- names <- c("A","B","C","D")
    mcmc_list[[chain_iter]] <- as.mcmc(tmp,start=start_iter,end=end_iter,thin=thin)
  }
  mcmc_list <- as.mcmc.list(mcmc_list)
  expect_equal(coda::gelman.diag(mcmc_list,multivariate=F)$psrf, unclass(calculate_Rhat(fit)$psrf))
})

test_that("as.mcmc.list.raceNMA respects thinning, default names, and names override", {
  fit_thin <- raceNMA(mu_hat=c(0,1),s=c(.1,.1),seed=1,chains=2,iter=20,thin=4,verbose=F)
  ml <- coda::as.mcmc.list(fit_thin)
  expect_equal(coda::thin(ml[[1]]), 4)
  expect_equal(coda::varnames(ml), c("mu1","mu2"))
  ml2 <- coda::as.mcmc.list(fit_thin, names=c("p","q"))
  expect_equal(coda::varnames(ml2), c("p","q"))
  expect_error(coda::as.mcmc.list(fit_thin, names="p"), "names")
})
