`%||%` <- function(a, b) if (is.null(a)) b else a

## Fix the sign ambiguity of eigen/SVD columns: flip each column so its
## largest-magnitude entry is positive. Deterministic, no RNG, so two fits of
## the same operator give byte-identical matrices. Magnitude-invariant for
## dot products and cosine, so it never changes similarity results.
.sign_orient <- function(M) {
  if (!is.matrix(M) || nrow(M) == 0L || ncol(M) == 0L) return(M)
  for (j in seq_len(ncol(M))) {
    col <- M[, j]
    i <- which.max(abs(col))
    if (length(i) == 1L && is.finite(col[i]) && col[i] < 0) M[, j] <- -col
  }
  M
}

.zeros <- function(nr, dim, species) {
  m <- matrix(0, nr, dim)
  rownames(m) <- species
  m
}

.l2_normalize_rows <- function(M) {
  n <- sqrt(rowSums(M * M))
  n[!is.finite(n) | n == 0] <- 1
  M / n
}

## Cosine similarity between rows of A (and B, or A with itself).
.cosine_sim <- function(A, B = NULL) {
  An <- .l2_normalize_rows(A)
  if (is.null(B)) return(tcrossprod(An))
  tcrossprod(An, .l2_normalize_rows(B))
}

## Pool species vectors into one row per plot: weighted mean of the species
## vectors present in each plot, U[p, ] = sum_s W[p, s] V[s, ] / sum_s W[p, s].
## W is plot x species (cover or presence), V is species x dim. Dividing by the
## plot's own total keeps every plot vector inside the convex hull of its species
## vectors, whatever the total cover. A plot with no weight has no species to
## average and gets the zero vector. The single readout shared by
## community_embedding and the benchmark's presence-mean community definition.
.pool_rows <- function(W, V) {
  total <- as.numeric(Matrix::rowSums(W))
  total[total <= 0] <- 1
  as.matrix(W %*% V) / total
}

## Line up species vectors with the species columns of a specvec_data. Returns the
## rows of V whose species occur in `x` and the matching columns of x$P / x$COV. A
## species without a record in `x` has weight zero in every plot, so leaving it out
## does not change any pooled vector. No shared species at all means the two objects
## name their species differently. `arg` is the argument V came from.
.align_species <- function(V, x, arg) {
  cols <- match(rownames(V), x$species)
  shared <- !is.na(cols)
  if (!any(shared)) {
    some <- function(ids) paste0(paste(utils::head(ids, 5L), collapse = ", "),
                                 if (length(ids) > 5L) ", ..." else "")
    stop(sprintf("no species of `%s` (%s) occur in the data (%s).",
                 arg, some(rownames(V)), some(x$species)), call. = FALSE)
  }
  list(V = V[shared, , drop = FALSE], cols = cols[shared])
}

## Capture the session RNG state, and put a captured state back. A state of NULL
## means the session had not drawn a random number yet.
.rng_state <- function() {
  genv <- globalenv()
  if (exists(".Random.seed", envir = genv, inherits = FALSE))
    get(".Random.seed", envir = genv, inherits = FALSE) else NULL
}
.restore_rng_state <- function(state) {
  genv <- globalenv()
  if (!is.null(state)) {
    assign(".Random.seed", state, envir = genv)
  } else if (exists(".Random.seed", envir = genv, inherits = FALSE)) {
    rm(".Random.seed", envir = genv)
  }
  invisible(NULL)
}

## Distance between two embedding points. Euclidean by default; "cosine" returns
## 1 - cosine similarity, so a smaller value means closer under either metric.
.vec_dist <- function(u, v, metric = c("euclidean", "cosine")) {
  metric <- match.arg(metric)
  if (metric == "cosine") {
    nu <- sqrt(sum(u * u)); nv <- sqrt(sum(v * v))
    if (nu == 0 || nv == 0) return(NA_real_)
    return(1 - sum(u * v) / (nu * nv))
  }
  sqrt(sum((u - v)^2))
}

## Pairwise Euclidean distance between rows of A and rows of B.
.pairwise_euclid <- function(A, B) {
  a2 <- rowSums(A * A); b2 <- rowSums(B * B)
  d2 <- outer(a2, b2, "+") - 2 * tcrossprod(A, B)
  d2[d2 < 0] <- 0
  sqrt(d2)
}

## Coerce a specvec_community or a plain matrix to its plot x dim matrix.
.community_matrix <- function(z, arg = "object") {
  if (inherits(z, "specvec_community")) return(z$U)
  if (is.matrix(z)) return(z)
  stop(sprintf("`%s` must be a specvec_community or a matrix.", arg), call. = FALSE)
}
