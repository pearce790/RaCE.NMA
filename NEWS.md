# RaCE.NMA 1.2.1

* New output class `raceNMA`. The new function `raceNMA()` (which replaces `mcmc_raceNMA()`) returns an object of class `raceNMA`, which is still a data frame (so existing code such as `fit$mu1` continues to work), but additionally stores the treatment names (taken from `colnames(posterior)`, `names(mu_hat)` or the new `names` argument), the input type, hyperparameters (with defaults resolved) and sampler settings. `mcmc_raceNMA()` is retained as a deprecated alias.
* New `print()`, `summary()`, `plot()` and `as.mcmc.list()` methods for `raceNMA` objects. `print()` gives a compact overview; `summary()` reports posterior summaries, SUCRA/MNBT, the distribution of K and R-hat; `plot(type = "trace" | "K" | "cluster" | "cumulative" | "forest")` dispatches to the existing plotting functions; `coda::as.mcmc.list()` converts the draws of `mu` for use with `coda`.
* `traceplot_mu()`, `traceplot_K()`, `calculate_Rhat()`, `clusterplot_ranks()`, `cumulativeprobplot_ranks()`, `calculate_SUCRA_MNBT()` and `forestplot()` now verify that `mcmc` has the structure of `raceNMA()` output (giving a clear error otherwise) and use stored treatment names by default.
* Fixed `direction = "increasing"` so that a user-supplied `mu0` is interpreted on the original scale of the inputted effects.
* Corrected the documented return value of `raceNMA()`/`mcmc_raceNMA()` (it is a data frame, and the number of rows is approximately `chains`x(1-`burn_prop`)x`iter`x`nu_iter`/`thin`).
* Renamed `forestplot_muhat()` to `forestplot()` for a more concise name; `forestplot_muhat()` is retained as a deprecated alias.
* `forestplot()` now labels the x-axis with the credible level actually displayed (e.g. "Posterior (95% CrI)"), and "CI"/"CIs" has been replaced with "CrI"/"CrIs" throughout user-facing output and documentation to clarify that these are Bayesian credible intervals, not frequentist confidence intervals (including the `calculate_SUCRA_MNBT()` results table).
* Added a `direction` argument to `mcmc_raceNMA()` and `fit_raceNMA()` (`"decreasing"`, the default, or `"increasing"`), so that the package can be used when larger relative treatment effects indicate a more effective treatment, analogous to `small.values` in `netmeta`. The returned draws remain on the original scale of the input regardless of `direction`.
* `fit_raceNMA()`, `sample_partition_correlation()`, and `sample_partition_independence()` are no longer exported; they were always documented as internal-use-only helpers, and exporting them cluttered the public API. Use `mcmc_raceNMA()` instead.
* `forestplot()`, `clusterplot_ranks()`, `cumulativeprobplot_ranks()`, and `calculate_SUCRA_MNBT()` now raise an immediate, clear error if both or neither of `data`/`mcmc` are supplied, instead of silently using whichever was computed last (if both were supplied) or failing with an obscure "object not found" error (if neither was supplied).
* `mcmc_raceNMA()` now validates `nu0` (must match the number of treatments) and `thin` (must be a single positive integer) upfront, with a clear error message, rather than failing deep inside `seq()` with an obscure error.
* Corrected the documented default for `tau` (was incorrectly documented as `min(|mu_hat_i-mu_hat_j|)`; the code has always used `0.5*max(abs(diff(sort(mu_hat))))`).
* Corrected a stray reference to a non-existent `mcmc_RCMVN()` function in `traceplot_mu()`'s documentation and the package vignette; it should have read `mcmc_raceNMA()`.
* Expanded documentation of `toy_data` and `wang_posterior` to state their class (`data.frame`) unambiguously and describe how each was generated/sourced.

# RaCE.NMA 1.2.0

* Added parallelization to mcmc_raceNMA() function via "cores" argument. Expect slight numerical differences with previous versions.
* Minor modifications to fit_raceNMA() function to improve run time
* Modified vignettes and unit tests correspondingly

# RaCE.NMA 1.1.0

* Added unit tests for all top-level functions.
* Added warnings/messages, as appropriate, for functions allowing either "data" or "mcmc" inputs when incorrect inputs detected

# RaCE.NMA 1.0.3

* Decreasing runtime of an example.

# RaCE.NMA 1.0.2

* Minor fixes to DESCRIPTION file and error messaging in functions.

# RaCE.NMA 1.0.1

* Decreasing runtime.

# RaCE.NMA 1.0.0

* Initial CRAN submission.
