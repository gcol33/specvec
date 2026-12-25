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

test_that("specvec() reads the abundance column on any registered cover scale", {
  register_cover_scale("tenths_test", function(x, mapping = NULL)
    pmin(pmax(suppressWarnings(as.numeric(x)), 0), 10) / 10)
  on.exit(rm("tenths_test", envir = .specvec_scales), add = TRUE)
  df <- data.frame(plot = c("p1", "p1", "p2"), species = c("A", "B", "A"),
                   cover = c(3, 10, 5))
  x <- specvec(df, "plot", "species", abundance = "cover", cover_scale = "tenths_test")
  expect_identical(x$meta$cover_scale, "tenths_test")
  expect_equal(unname(as.matrix(x$COV)), rbind(c(0.3, 1), c(0.5, 0)))

  expect_identical(specvec(df, "plot", "species", "cover")$meta$cover_scale, "percent")
  expect_identical(specvec(df, "plot", "species", "cover",
                           cover_scale = "prop")$meta$cover_scale, "proportion")
  expect_error(specvec(df, "plot", "species", "cover", cover_scale = "domin"),
               "unknown cover scale 'domin'")
  expect_error(cover_from_scale(1, scale = "domin"), "unknown cover scale 'domin'")
  expect_error(specvec(df, "plot", "species", "cover", cover_scale = c("percent", "proportion")),
               "single")
})

test_that("a cover-0 record is present and never stored as a cover", {
  df <- data.frame(plot = c("p1", "p1", "p1", "p2", "p2"),
                   species = c("A", "B", "C", "A", "B"),
                   cover = c(40, 0, 20, 0, 0))
  x <- specvec(df, "plot", "species", abundance = "cover")
  expect_equal(length(x$P@x), 5L)
  expect_equal(sort(x$COV@x), c(0.2, 0.4))
  expect_identical(dim(x$COV), dim(x$P))
  expect_equal(x$meta$n_zero_cover, 3L)
  expect_output(print(x), "3 record\\(s\\) with cover 0, present without cover weight")

  none <- specvec(transform(df, cover = 0), "plot", "species", abundance = "cover")
  expect_equal(length(none$COV@x), 0L)
  expect_equal(specvec(df, "plot", "species")$meta$n_zero_cover, 0L)
})

test_that("zero_cover = 'missing' fills a cover-0 record like an NA", {
  df <- data.frame(plot = c("p1", "p1", "p1", "p2", "p2"),
                   species = c("A", "B", "C", "A", "B"),
                   cover = c(40, 0, 20, 0, 0))
  miss <- transform(df, cover = ifelse(cover == 0, NA, cover))
  for (rule in c("max", "sum", "first", "error")) {
    x <- specvec(df, "plot", "species", abundance = "cover", duplicates = rule,
                 zero_cover = "missing")
    expect_equal(x$COV, specvec(miss, "plot", "species", abundance = "cover",
                                duplicates = rule)$COV)
    expect_equal(as.matrix(x$COV)["p2", c("A", "B")], c(A = 0.3, B = 0.3))
  }
  expect_output(print(x), "filled with the median cover")

  ## a plot recorded without any cover estimate pools to the mean of its species
  V <- rbind(A = c(1, 0), B = c(0, 1), C = c(1, 1))
  emb <- structure(list(V = V, species = rownames(V), method = "pmi", dim = 2L,
                        weighting = "ppmi", factorization = "eigen"),
                   class = "specvec_embedding")
  expect_equal(unname(community_embedding(x, embedding = emb, weights = "cover")$U["p2", ]),
               c(0.5, 0.5))
})
