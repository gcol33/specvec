test_that("presence pooling equals the mean of present species vectors", {
  df <- sim_communities(M = 300L, S = 30L, seed = 3L, abundance = TRUE)
  x <- specvec(df, "plot", "species", abundance = "cover")
  emb <- species_embedding(x, "pmi", dim = 8L, min_occurrence = 2L)

  comm <- community_embedding(x, embedding = emb, weights = "presence")
  ks <- match(emb$species, x$species)
  P <- x$P[, ks, drop = FALSE]
  U_manual <- as.matrix(P %*% emb$V) / pmax(as.numeric(Matrix::rowSums(P)), 1)
  rownames(U_manual) <- x$plots
  expect_equal(comm$U, U_manual, tolerance = 1e-10)
})

test_that("cover pooling differs from presence and pulls toward the dominant species", {
  ## p1 is overwhelmingly species A. With known species vectors the pooling math
  ## is tested directly: cover pooling should sit nearer A than the presence mean.
  df <- data.frame(
    plot = c("p1","p1","p2","p2","p3","p3"),
    species = c("A","B","A","C","B","C"),
    cover = c(99, 1, 50, 50, 50, 50),
    stringsAsFactors = FALSE
  )
  x <- specvec(df, "plot", "species", abundance = "cover")
  V <- rbind(A = c(1, 0), B = c(0, 1), C = c(-1, 0))
  emb <- structure(list(V = V, species = rownames(V), method = "pmi", dim = 2L,
                        weighting = "ppmi", factorization = "eigen"),
                   class = "specvec_embedding")

  cc <- community_embedding(x, embedding = emb, weights = "cover")
  cp <- community_embedding(x, embedding = emb, weights = "presence")
  expect_false(isTRUE(all.equal(cc$U, cp$U)))

  cos <- function(u, v) sum(u * v) / sqrt(sum(u^2) * sum(v^2))
  expect_gt(cos(cc$U["p1", ], V["A", ]), cos(cp$U["p1", ], V["A", ]))
})

test_that("community pooling falls back to presence without cover", {
  df <- sim_communities(M = 200L, S = 20L, seed = 7L, abundance = FALSE)
  x <- specvec(df, "plot", "species")
  expect_message(
    comm <- community_embedding(x, method = "pmi", dim = 6L, min_occurrence = 1L),
    "uses presence"
  )
  expect_identical(comm$pooling, "presence")
})

test_that("community_novelty scores far communities above near ones", {
  set.seed(11)
  R <- matrix(stats::rnorm(120 * 4), 120, 4)
  U <- rbind(R[1, ] + 1e-3, R[1, ] + 50)
  rownames(U) <- c("near", "far")
  obj <- structure(list(U = U), class = "specvec_community")
  nov <- community_novelty(obj, R, k = 5L)
  expect_lt(nov["near"], nov["far"])
  expect_named(nov, c("near", "far"))
})

test_that("community_similarity self-matrix has unit diagonal (cosine)", {
  df <- sim_communities(M = 150L, S = 18L, seed = 9L, abundance = TRUE)
  x <- specvec(df, "plot", "species", abundance = "cover")
  comm <- community_embedding(x, method = "abund_pmi", dim = 6L, min_occurrence = 1L)
  S <- community_similarity(comm)
  expect_equal(dim(S), c(nrow(comm$U), nrow(comm$U)))
  expect_equal(unname(diag(S)), rep(1, nrow(S)), tolerance = 1e-8)
})

test_that("cover pooling is a weighted mean whatever the plot's total cover", {
  V <- rbind(A = c(1, 0), B = c(0, 1))
  emb <- structure(list(V = V, species = rownames(V), method = "pmi", dim = 2L,
                        weighting = "ppmi", factorization = "eigen"),
                   class = "specvec_embedding")
  df <- data.frame(
    plot    = c("solo", "thin", "thin", "full", "full", "dense", "dense"),
    species = c("A",    "A",    "B",    "A",    "B",    "A",     "B"),
    cover   = c(30,     10,     30,     25,     75,     30,      90),
    stringsAsFactors = FALSE
  )
  x <- specvec(df, "plot", "species", abundance = "cover")
  expect_equal(unname(Matrix::rowSums(x$COV)[c("thin", "full", "dense")]), c(0.4, 1, 1.2))
  U <- community_embedding(x, embedding = emb, weights = "cover")$U

  ## a single-species plot lands on its species vector at any cover
  expect_equal(unname(U["solo", ]), c(1, 0))
  ## plots with the same cover shares get the same vector, total 0.4, 1 or 1.2
  expect_equal(unname(U["thin", ]), c(0.25, 0.75))
  expect_equal(U["thin", ], U["full", ])
  expect_equal(U["thin", ], U["dense", ])
})

test_that("a plot with no weight pools to the zero vector", {
  V <- rbind(A = c(1, 0), B = c(0, 1))
  W <- Matrix::sparseMatrix(i = c(1L, 1L), j = c(1L, 2L), x = c(0.2, 0.2), dims = c(2L, 2L))
  expect_equal(.pool_rows(W, V), rbind(c(0.5, 0.5), c(0, 0)))
})

test_that("an embedding fitted on more species than the data holds places the plots", {
  df <- sim_communities(M = 120L, S = 20L, seed = 3L, abundance = TRUE)
  emb <- species_embedding(specvec(df, "plot", "species", "cover"),
                           "abund_pmi", dim = 4L, min_occurrence = 1L)
  sub <- df[df$plot %in% paste0("p", 1:5), ]
  x <- specvec(sub, "plot", "species", "cover")
  absent <- setdiff(emb$species, x$species)
  expect_gt(length(absent), 0L)

  for (w in c("cover", "presence")) {
    U <- community_embedding(x, embedding = emb, weights = w)$U
    M <- as.matrix(if (w == "cover") x$COV else x$P)
    manual <- (M %*% emb$V[colnames(M), ]) / rowSums(M)
    expect_equal(U, manual, info = w)
  }
})

test_that("an embedding sharing no species with the data is refused by name", {
  df <- sim_communities(M = 60L, S = 10L, seed = 3L)
  emb <- species_embedding(specvec(df, "plot", "species"), "pmi", dim = 3L,
                           min_occurrence = 1L)
  other <- specvec(transform(df, species = sub("s", "t", species)), "plot", "species")
  expect_error(suppressMessages(community_embedding(other, embedding = emb)),
               "no species of `embedding` .*s1.* in the data .*t1")
})
