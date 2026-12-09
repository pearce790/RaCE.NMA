# forestplot_muhat() is a deprecated alias for forestplot() (see test-forestplot.R
# for full behavioral coverage). These tests just confirm the alias still works and
# warns.
library(ggplot2)

test_that("forestplot_muhat is deprecated but still delegates to forestplot", {
  expect_warning(p <- forestplot_muhat(data=toy_data), regexp = "deprecated")
  expect_true(is_ggplot(p))
  expect_equal(p, suppressWarnings(forestplot(data=toy_data)))
})
