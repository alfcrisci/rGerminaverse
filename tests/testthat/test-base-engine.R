test_that("il motore base recupera i parametri di una LL.3 simulata", {
  set.seed(1)
  sim <- do.call(rbind, lapply(1:6, function(k) {
    n <- 50; g <- stats::rbinom(1, n, 0.7)
    t <- exp(log(5) + stats::rlogis(g) / 4)
    cnt <- as.numeric(table(cut(t, c(0, 1:20, Inf))))[1:20]
    data.frame(dish = k, day = 1:20, n = cnt, trt = "A", seeds = n)
  }))
  x <- germ_from_daily(sim, "day", "n", "dish", "trt", seeds = "seeds")
  f <- germ_fit(x, engine = "base")
  cf <- coef(f)
  expect_equal(cf$estimate[cf$param == "e"], 5, tolerance = 0.1)
  expect_equal(cf$estimate[cf$param == "d"], 0.7, tolerance = 0.1)
  expect_equal(cf$estimate[cf$param == "b"], 4, tolerance = 0.3)
  expect_true(all(is.finite(cf$se_robust)))
})

test_that("risultati su Amaranthus coincidono con la verifica indipendente", {
  am <- germ_subset(ugolini, Species == "Amaranthus retroflexus")
  f <- germ_fit(am, engine = "base")
  cf <- coef(f)
  ctrl <- cf[cf$curve == "CTRL", ]
  expect_equal(ctrl$estimate[ctrl$param == "d"], 0.375, tolerance = 1e-3)
  expect_equal(ctrl$estimate[ctrl$param == "e"], 3.694, tolerance = 1e-2)
  cmp <- germ_compare(f, B = 19)
  expect_equal(cmp$statistic, 90.7, tolerance = 0.01)
  expect_equal(cmp$df, 9)
  q <- germ_quantiles(f, probs = c(0.1, 0.5))
  expect_true(all(is.na(q$time[q$prob == 0.5])))   # d < 0.5: T50 non esiste
  expect_equal(q$time[q$curve == "CTRL" & q$prob == 0.1], 3.37, tolerance = 0.01)
})

test_that("indici e ANOVA", {
  ind <- germ_indices(ugolini)
  expect_equal(nrow(ind), 126)
  a <- germ_anova(ind, "GRP", curve = "Treatment", strata = "Species")
  expect_equal(nrow(a), 8)
  expect_equal(a$p_value[a$stratum == "Amaranthus retroflexus"], 0.757, tolerance = 0.01)
})

test_that("motori opzionali danno errori chiari se mancano", {
  skip_if(requireNamespace("GerminaR", quietly = TRUE))
  expect_error(germ_indices(ugolini, engine = "GerminaR"), "non e' installato")
})
