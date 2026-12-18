# Mean over the full training square, including the diagonal, matching the
# existing train-train convention. No observation-by-observation matrix needed.
.mean_absolute_training_distance <- function(x) {
  x <- sort(as.numeric(x), na.last = TRUE)
  n <- length(x)
  if (n == 0L || any(!is.finite(x))) return(NA_real_)
  x <- x - x[1L]
  2 * sum((2 * seq_len(n) - n - 1) * x) / n^2
}

.mean_categorical_training_distance <- function(Z, delta) {
  frequencies <- colMeans(as.matrix(Z))
  as.numeric(crossprod(frequencies, as.matrix(delta) %*% frequencies))
}

.mean_indicator_training_distance <- function(Z, eta) {
  prototypes <- diag(eta, nrow = length(eta))
  delta <- as.matrix(stats::dist(prototypes, method = "euclidean"))
  .mean_categorical_training_distance(Z, delta)
}

.check_comm_eps <- function(comm_eps) {
  if (!is.null(comm_eps) &&
      (!is.numeric(comm_eps) || !is.null(dim(comm_eps)) ||
       length(comm_eps) != 1L || !is.finite(comm_eps) || comm_eps <= 0)) {
    stop("`comm_eps` must be NULL or a single positive finite number.",
         call. = FALSE)
  }
}

.commensurability_denominator <- function(mean_distance, comm_eps = NULL) {
  if (!is.finite(mean_distance) || mean_distance < 0) {
    stop("Cannot estimate a finite nonnegative training mean distance.",
         call. = FALSE)
  }
  # With a floor the same rule applies to zero and small positive means.
  if (!is.null(comm_eps)) return(max(mean_distance, comm_eps))
  # Without a floor, leave an identically zero training contribution unscaled.
  if (mean_distance == 0) 1 else mean_distance
}
