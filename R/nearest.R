#' Nearest species
#'
#' Rank the species closest to a focal species in the embedding. The sticky
#' demo function: ask which species an embedding places next to Robinia.
#'
#' @param x A `specvec_embedding`.
#' @param species Focal species id (a row name of the embedding).
#' @param n Number of neighbours to return.
#' @param metric `"cosine"` (default) or `"euclidean"`.
#' @return A tidy data frame ranked nearest-first, with a `species` column and a
#'   `similarity` column (cosine) or `distance` column (euclidean).
#' @export
#' @examples
#' df <- data.frame(plot = rep(paste0("p", 1:8), each = 2),
#'   species = c("A","B","A","B","A","C","B","C","A","B","B","C","A","C","A","B"))
#' emb <- species_embedding(specvec(df, "plot", "species"),
#'                          method = "pmi", dim = 3, min_occurrence = 1)
#' nearest_species(emb, "A", n = 2)
nearest_species <- function(x, species, n = 10L, metric = c("cosine", "euclidean")) {
  if (!inherits(x, "specvec_embedding")) stop("`x` must be a specvec_embedding.", call. = FALSE)
  metric <- match.arg(metric)
  V <- x$V
  i <- .species_row(V, species, "species")
  n <- min(as.integer(n), nrow(V) - 1L)

  if (metric == "cosine") {
    Vn <- .l2_normalize_rows(V)
    score <- as.numeric(Vn %*% Vn[i, ])
    score[i] <- -Inf
    ord <- order(score, decreasing = TRUE)[seq_len(n)]
    data.frame(species = rownames(V)[ord], similarity = score[ord],
               stringsAsFactors = FALSE, row.names = NULL)
  } else {
    d <- sqrt(rowSums((V - matrix(V[i, ], nrow(V), ncol(V), byrow = TRUE))^2))
    d[i] <- Inf
    ord <- order(d, decreasing = FALSE)[seq_len(n)]
    data.frame(species = rownames(V)[ord], distance = d[ord],
               stringsAsFactors = FALSE, row.names = NULL)
  }
}

#' Species similarity
#'
#' Similarity of one species to another, or to all species.
#'
#' @param x A `specvec_embedding`.
#' @param species Focal species id.
#' @param to Optional second species id; if `NULL`, returns the named similarity
#'   (cosine) or distance (euclidean) of `species` to every species.
#' @param metric `"cosine"` (default) or `"euclidean"`.
#' @return A scalar when `to` is supplied, otherwise a named numeric vector.
#' @export
species_similarity <- function(x, species, to = NULL, metric = c("cosine", "euclidean")) {
  if (!inherits(x, "specvec_embedding")) stop("`x` must be a specvec_embedding.", call. = FALSE)
  metric <- match.arg(metric)
  V <- x$V
  i <- .species_row(V, species, "species")

  if (is.null(to)) {
    if (metric == "cosine") {
      Vn <- .l2_normalize_rows(V)
      out <- as.numeric(Vn %*% Vn[i, ])
    } else {
      out <- sqrt(rowSums((V - matrix(V[i, ], nrow(V), ncol(V), byrow = TRUE))^2))
    }
    names(out) <- rownames(V)
    return(out)
  }
  j <- .species_row(V, to, "to")
  if (metric == "cosine") {
    .cosine_sim(V[i, , drop = FALSE], V[j, , drop = FALSE])[1L, 1L]
  } else {
    sqrt(sum((V[i, ] - V[j, ])^2))
  }
}

## Row of the embedding matrix holding one species id.
.species_row <- function(V, species, arg) {
  if (length(species) != 1L || is.na(species))
    stop(sprintf("`%s` must be a single species id.", arg), call. = FALSE)
  i <- match(as.character(species), rownames(V))
  if (is.na(i)) stop(sprintf("species '%s' not in embedding.", species), call. = FALSE)
  i
}
