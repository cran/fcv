library(fcv)

set.seed(2001)
n <- 14L
upper <- upper.tri(matrix(0, n, n))
A <- matrix(0, n, n)
A[upper] <- rbinom(sum(upper), 1, 0.35)
A <- A + t(A)
eps <- 0.12
delta <- 0.02

set.seed(301)
flips <- rbinom(sum(upper), 1, eps)
training <- matrix(0, n, n)
training[upper] <- abs(A[upper] - flips)
training <- training + t(training)
debiased <- (training - eps) / (1 - 2 * eps)
diag(debiased) <- 0
conditional <- function(m) {
  ifelse(training[upper] == 1,
         (1 - eps) * m / (eps + (1 - 2 * eps) * m),
         eps * m / (1 - eps - (1 - 2 * eps) * m))
}

set.seed(301)
sbm <- fcv(A, "sbm", Kmax = 1L, eps = eps, N = 1L, delta = delta)
block <- mean(debiased[upper])
sse_p <- conditional(min(max(block, 0), 1))
dev_p <- conditional(min(max(block, delta), 1 - delta))
expected_sse <- sum((A[upper] - sse_p)^2)
expected_dev <- -sum(dbinom(A[upper], 1, dev_p, log = TRUE))
stopifnot(all(sbm$selected == 1L),
          isTRUE(all.equal(sbm$loss$SSE[1L, 1L], expected_sse)),
          isTRUE(all.equal(sbm$loss$Dev[1L, 1L], expected_dev)))

eig <- eigen(debiased, symmetric = TRUE)
order_abs <- order(abs(eig$values), decreasing = TRUE)
Kmax <- 4L
stopifnot(any(eig$values[order_abs[seq_len(Kmax)]] < 0))
expected <- vapply(seq_len(Kmax), function(k) {
  keep <- order_abs[seq_len(k)]
  U <- eig$vectors[, keep, drop = FALSE]
  fitted <- U %*% diag(eig$values[keep], k) %*% t(U)
  p <- conditional(pmin(pmax(fitted[upper], delta), 1 - delta))
  sum((A[upper] - p)^2)
}, numeric(1))
set.seed(301)
rdpg <- fcv(A, "rdpg", Kmax = Kmax, eps = eps, N = 1L, delta = delta)
stopifnot(isTRUE(all.equal(as.numeric(rdpg$loss$SSE[1L, ]), expected)),
          rdpg$selected[["SSE"]] == which.min(expected))
