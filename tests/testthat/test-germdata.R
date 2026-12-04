test_that("germ_from_daily crea intervalli e riga finale censurata", {
  d <- data.frame(dish = rep(1:2, each = 3), day = rep(1:3, 2),
                  n = c(2, 5, 1, 3, 3, 0), trt = "A")
  x <- germ_from_daily(d, "day", "n", "dish", "trt", seeds = 10)
  expect_s3_class(x, "germdata")
  expect_equal(nrow(x), 8)
  u1 <- x[x$dish == 1, ]
  expect_equal(u1$timeBef, c(0, 1, 2, 3))
  expect_equal(u1$timeAf, c(1, 2, 3, Inf))
  expect_equal(u1$count, c(2, 5, 1, 2))
})

test_that("cumulativo e wide danno lo stesso oggetto", {
  d <- data.frame(dish = rep(1:2, each = 3), day = rep(1:3, 2),
                  n = c(2, 5, 1, 3, 3, 0), trt = "A")
  d$cum <- ave(d$n, d$dish, FUN = cumsum)
  a <- germ_from_daily(d, "day", "n", "dish", "trt", seeds = 10)
  b <- germ_from_cumulative(d, "day", "cum", "dish", "trt", seeds = 10)
  expect_equal(a$count, b$count)
  w <- germ_wide(a)
  c2 <- germ_from_wide(w, count_cols = c("D1", "D2", "D3"), units = "dish",
                       groups = "trt", seeds = "Seeds")
  expect_equal(sort(a$count), sort(c2$count))
})

test_that("germinati > seminati genera avviso ed errore in germ_check", {
  d <- data.frame(dish = 1, day = 1:2, n = c(6, 6), trt = "A")
  expect_warning(x <- germ_from_daily(d, "day", "n", "dish", "trt", seeds = 10))
  expect_true("ERRORE" %in% germ_check(x)$livello)
  expect_error(germ_fit(x, engine = "base"))
})

test_that("ugolini e' coerente", {
  expect_s3_class(ugolini, "germdata")
  expect_equal(length(unique(ugolini$Units)), 126)
  expect_equal(sum(ugolini$count[is.finite(ugolini$timeAf)]), 1046)
  ck <- germ_check(ugolini)
  expect_true(any(grepl("Pisum", ck$dove)))
})

test_that("germ_subset mantiene la classe", {
  p <- germ_subset(ugolini, Species == "Pisum sativum")
  expect_s3_class(p, "germdata")
  expect_equal(nlevels(p$Species), 1)
})
