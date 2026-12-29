library(fcv)

set.seed(2001)
n <- 14L
A <- matrix(0, n, n)
A[upper.tri(A)] <- rbinom(n * (n - 1) / 2, 1, 0.4)
A <- A + t(A)
set.seed(301)
fit <- fcv(A, "lem", Kmax = 3L, N = 2L, alpha = 2)
stopifnot(all(is.finite(fit$loss$SSE)), all(is.finite(fit$loss$Dev)),
          identical(dim(fit$diagnostics$iter), c(2L, 3L)),
          all(fit$diagnostics$clipped >= 0 & fit$diagnostics$clipped <= 1))

lem_fit <- getFromNamespace("lem_fit", "fcv")
one <- lem_fit(A, 0.05, 2L, 2, matrix(0, n, n))
stopifnot(isSymmetric(one$Theta), max(abs(one$Theta)) <= 2)
