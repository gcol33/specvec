test_that("a factor abundance column is read by its values, not its level codes", {
  expect_equal(cover_from_scale(factor(c("10", "50", "100")), "percent"),
               c(0.10, 0.50, 1.00))
  expect_equal(cover_from_scale(factor(c("0.2", "0.9")), "proportion"), c(0.2, 0.9))

  df <- data.frame(plot = c("p1", "p1", "p2", "p2"),
                   species = c("A", "B", "A", "B"),
                   cover = factor(c("40", "10", "60", "5")))
  x <- specvec(df, "plot", "species", abundance = "cover")
  expect_equal(unname(as.matrix(x$COV)), rbind(c(0.40, 0.10), c(0.60, 0.05)))
})

test_that("duplicated pairs are counted and `duplicates = 'error'` holds without abundance", {
  df <- data.frame(plot = c("p1", "p1", "p2", "p2"), species = c("A", "A", "A", "B"))
  expect_identical(specvec(df, "plot", "species")$meta$n_duplicates, 1L)
  expect_error(specvec(df, "plot", "species", duplicates = "error"),
               "1 duplicated plot x species pairs")

  df$cover <- c(10, 20, 30, 40)
  expect_identical(specvec(df, "plot", "species", "cover")$meta$n_duplicates, 1L)
  expect_error(specvec(df, "plot", "species", "cover", duplicates = "error"),
               "1 duplicated plot x species pairs")
})

test_that("a missing cover is imputed under every duplicates rule", {
  df <- data.frame(plot = rep(c("p1", "p2", "p3"), each = 2),
                   species = rep(c("A", "B"), 3),
                   cover = c(NA, 40, 60, 20, 80, 10))
  ref <- as.matrix(specvec(df, "plot", "species", "cover", duplicates = "max")$COV)
  expect_equal(ref["p1", "A"], 0.4)   # median of the observed covers
  for (rule in c("sum", "first"))
    expect_equal(as.matrix(specvec(df, "plot", "species", "cover", duplicates = rule)$COV),
                 ref, info = rule)

  ## `sum` still adds the observed values of a duplicated pair and skips its NA
  dd <- rbind(df, data.frame(plot = c("p2", "p2"), species = c("A", "A"), cover = c(10, NA)))
  expect_equal(as.matrix(specvec(dd, "plot", "species", "cover",
                                 duplicates = "sum")$COV)["p2", "A"], 0.7)
})
