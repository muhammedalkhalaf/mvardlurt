test_that("a missing value inside the sample stops", {
  set.seed(4)
  x <- cumsum(rnorm(60))
  y <- cumsum(rnorm(60))
  z <- y
  z[30] <- NA
  expect_error(mvardlurt(z, x, boot = FALSE), "row\\(s\\) 30")
  w <- x
  w[31] <- NA
  expect_error(mvardlurt(y, w, boot = FALSE), "row\\(s\\) 31")
  expect_message(a <- mvardlurt(c(NA, y), c(0, x), boot = FALSE, maxlag = 2), "1 row")
  b <- mvardlurt(y, x, boot = FALSE, maxlag = 2)
  expect_equal(a$tstat, b$tstat)
  expect_equal(a$fstat, b$fstat)
})
