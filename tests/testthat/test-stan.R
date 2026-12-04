test_that("germ_prior si stampa e ha i campi attesi", {
  p <- germ_prior()
  expect_s3_class(p, "germprior")
  expect_named(p, c("logit_d", "log_e", "log_b", "sigma_d", "sigma_e"))
  expect_output(print(p), "logit")
})

test_that("il motore stan concorda con il motore base (Amaranthus)", {
  skip_on_cran()
  skip_if_not(requireNamespace("rstan", quietly = TRUE) ||
                requireNamespace("cmdstanr", quietly = TRUE), "Stan non disponibile")
  am <- germ_subset(ugolini, Species == "Amaranthus retroflexus")
  f <- suppressWarnings(germ_fit(am, engine = "stan", chains = 2, iter = 1000, seed = 1, cores = 1))
  cf <- coef(f)
  e_ctrl <- cf$estimate[cf$curve == "CTRL" & cf$param == "e"]
  expect_equal(e_ctrl, 3.69, tolerance = 0.05)
  ct <- germ_contrasts(f)
  p_delay <- ct$probability[ct$curve == "100-AWE" & grepl("^e", ct$quantity)]
  expect_gt(p_delay, 0.95)
  q <- germ_quantiles(f, probs = 0.5)
  expect_true(all(q$p_reached < 0.5))     # d < 0.5: T50 quasi mai raggiunto
})
