library(ggplot2)
test_that("correct input warning messages", {
  data("toy_data")
  expect_warning(
    raceNMA(posterior=toy_data, mu_hat=c(0,1),
                 seed=1,chains = 1, iter = 10, verbose = F)
  )
  expect_warning(
    raceNMA(posterior=toy_data, cov=diag(c(.1,.1)),
                 seed=1,chains = 1, iter = 10, verbose = F)
  )
  expect_warning(
    raceNMA(posterior=toy_data, s=c(.1,.1),
                 seed=1,chains = 1, iter = 10, verbose = F)
  )
  expect_warning(
    raceNMA(mu_hat=c(0,1), cov=diag(c(.1,.1)),s=c(.1,.1),
                 seed=1,chains = 1, iter = 10, verbose = F)
  )
})

test_that("errors when incomplete/incongruous inputs given", {
  expect_error(
    raceNMA(mu_hat=c(0,1),s=c(.1),
                 seed=1,chains = 1, iter = 10, verbose = F)
  )
  expect_error(
    raceNMA(mu_hat=c(0,1,2),cov=diag(c(1,1)),
                 seed=1,chains = 1, iter = 10, verbose = F)
  )
})

test_that("clear errors for wrong-length nu0 or thin", {
  data("toy_data")
  # nu0 must match the number of treatments (4 for toy_data), not some other length
  expect_error(
    raceNMA(posterior=toy_data, nu0=1:100,
                 seed=1,chains=1, iter=10, verbose=F),
    "nu0.*length"
  )
  # thin must be a single positive integer, not a vector
  expect_error(
    raceNMA(posterior=toy_data, thin=1:7,
                 seed=1,chains=1, iter=10, verbose=F),
    "thin"
  )
  expect_error(
    raceNMA(posterior=toy_data, thin=0,
                 seed=1,chains=1, iter=10, verbose=F),
    "thin"
  )
})

test_that("correct output format", {
  expect_true({
    res <- raceNMA(mu_hat=c(0,1),s=c(.1,.1),
                        seed=1,chains = 1, iter = 10, verbose = F)
    is.data.frame(res)
  })
  expect_true({
    res <- raceNMA(posterior=toy_data,
                        seed=1,chains = 1, iter = 10, verbose = F)
    is.data.frame(res)
  })
  expect_true({
    res <- raceNMA(posterior=as.matrix(toy_data),
                        seed=1,chains = 1, iter = 10, verbose = F)
    is.data.frame(res)
  })
  expect_all_true({
    res <- raceNMA(posterior=toy_data,seed=1,verbose = F,
                        chains=4, iter=3, nu_iter=4, burn=0.5)
    dim(res)==c(4*3*4/2,3*ncol(toy_data)+3)
  })
})

test_that("output correctness", {
  res <- raceNMA(posterior=toy_data,seed=1,verbose = F,
                      chains=1,iter=50)

  expect_equal({res[1,4]},-0.9847569,tolerance = 1e-6)

  mu_means <- colMeans(res[,paste0("mu",1:4)])
  expected_means <- c(mu1=-0.999430254, mu2=0.007434866,
                      mu3=1.013860323, mu4=-0.128857193)
  expect_equal(mu_means, expected_means, tolerance = 1e-6)

  expect_equal(mean(res$K), 4, tolerance = 1e-6)

  last_row <- unname(unlist(res[nrow(res),paste0("mu",1:4)]))
  expect_equal(last_row, c(-1.01160135,-0.03766098,0.85879089,1.13997159),
               tolerance = 1e-6)
})

test_that("identical outputs across cores", {
  res_1 <- raceNMA(posterior=toy_data,seed=1,verbose = F,
                      chains = 4, iter = 50,cores = 1)
  res_2 <- raceNMA(posterior=toy_data,seed=1,verbose = F,
                        chains = 4, iter = 50,cores = 2)
  expect_true(identical(res_1,res_2))
})

test_that("non-identical outputs across cores when seed unspecified", {
  res_1_noseed <- raceNMA(posterior=toy_data,verbose = F,
                        chains = 4, iter = 50,cores = 1)
  res_2_noseed <- raceNMA(posterior=toy_data,verbose = F,
                        chains = 4, iter = 50,cores = 2)
  expect_false(identical(res_1_noseed,res_2_noseed))
})

test_that("output has class raceNMA, remains a data frame, and stores settings", {
  res <- raceNMA(mu_hat=c(0,1),s=c(.1,.1),seed=1,chains=2,iter=10,verbose=F,thin=2,direction="increasing")
  expect_s3_class(res, "raceNMA")
  expect_s3_class(res, "data.frame")
  expect_true(is.data.frame(res))
  expect_equal(names(res)[1:3], c("chain","iteration","K"))

  settings <- attr(res, "settings")
  expect_equal(settings$J, 2)
  expect_equal(settings$input, "summary statistics")
  expect_equal(settings$direction, "increasing")
  expect_equal(settings$chains, 2)
  expect_equal(settings$iter, 10)
  expect_equal(settings$thin, 2)
  expect_equal(settings$seed, 1)
})

test_that("stored hyperparameters resolve defaults and respect user input", {
  res_default <- raceNMA(mu_hat=c(0,1,3),s=c(.1,.1,.1),seed=1,chains=1,iter=5,verbose=F)
  s <- attr(res_default, "settings")
  expect_equal(s$mu0, mean(c(0,1,3)))
  expect_equal(s$sigma0, sqrt(10*var(c(0,1,3))))
  expect_equal(s$tau, 0.5*max(abs(diff(sort(c(0,1,3))))))

  res_user <- raceNMA(mu_hat=c(0,1,3),s=c(.1,.1,.1),mu0=2,sigma0=7,tau=0.3,
                      seed=1,chains=1,iter=5,verbose=F)
  s <- attr(res_user, "settings")
  expect_equal(c(s$mu0, s$sigma0, s$tau), c(2, 7, 0.3))
})

test_that("treatment names carry through from posterior, mu_hat, or names argument", {
  post <- as.data.frame(toy_data)
  names(post) <- c("A","B","C","D")
  res_post <- raceNMA(posterior=post,seed=1,chains=1,iter=5,verbose=F)
  expect_equal(attr(res_post, "treatment_names"), c("A","B","C","D"))

  res_muhat <- raceNMA(mu_hat=c(a=0,b=1),s=c(.1,.1),seed=1,chains=1,iter=5,verbose=F)
  expect_equal(attr(res_muhat, "treatment_names"), c("a","b"))

  res_arg <- raceNMA(mu_hat=c(0,1),s=c(.1,.1),names=c("x","y"),seed=1,chains=1,iter=5,verbose=F)
  expect_equal(attr(res_arg, "treatment_names"), c("x","y"))

  res_none <- raceNMA(mu_hat=c(0,1),s=c(.1,.1),seed=1,chains=1,iter=5,verbose=F)
  expect_null(attr(res_none, "treatment_names"))

  ## partially-missing names (e.g., c(0, <named vector>)) are ignored rather than stored
  res_partial <- raceNMA(mu_hat=c(0,b=1),s=c(.1,.1),seed=1,chains=1,iter=5,verbose=F)
  expect_null(attr(res_partial, "treatment_names"))

  expect_error(
    raceNMA(mu_hat=c(0,1),s=c(.1,.1),names=c("x","y","z"),seed=1,chains=1,iter=5,verbose=F),
    "names.*length"
  )
})

test_that("stored names are used by default downstream and can be overridden", {
  res <- raceNMA(mu_hat=c(0,1),s=c(.1,.1),names=c("x","y"),seed=1,chains=2,iter=20,verbose=F)
  p <- traceplot_mu(res)
  expect_equal(c(get_strip_labels(p)$facets$variable), c("x","y"))
  q <- traceplot_mu(res, names=c("1","2"))
  expect_equal(c(get_strip_labels(q)$facets$variable), c("1","2"))
  expect_true(all(calculate_SUCRA_MNBT(mcmc=res)$Treatment %in% c("x","y")))
  expect_equal(rownames(calculate_Rhat(res)$psrf), c("x","y"))
})

test_that("downstream functions give a clear error for objects that are not raceNMA output", {
  expect_error(traceplot_mu(toy_data), "raceNMA")
  expect_error(traceplot_K(toy_data), "raceNMA")
  expect_error(calculate_Rhat(toy_data), "raceNMA")
  expect_error(calculate_SUCRA_MNBT(mcmc=toy_data), "raceNMA")
  expect_error(plot.raceNMA(toy_data), "raceNMA")
  expect_error(summary.raceNMA(toy_data), "raceNMA")
})

test_that("legacy data frames with the raceNMA structure are still accepted downstream", {
  res <- raceNMA(mu_hat=c(0,1),s=c(.1,.1),seed=1,chains=2,iter=20,verbose=F)
  legacy <- as.data.frame(res)
  attr(legacy, "settings") <- NULL
  expect_false(inherits(legacy, "raceNMA"))
  expect_s3_class(traceplot_mu(legacy), "ggplot")
  expect_equal(class(calculate_Rhat(legacy)), "gelman.diag")
})

test_that("mcmc_raceNMA is deprecated but returns the same output as raceNMA", {
  expect_warning(
    old <- mcmc_raceNMA(mu_hat=c(0,1),s=c(.1,.1),seed=1,chains=2,iter=20,verbose=F),
    "deprecated"
  )
  new <- raceNMA(mu_hat=c(0,1),s=c(.1,.1),seed=1,chains=2,iter=20,verbose=F)
  expect_identical(old, new)
})
