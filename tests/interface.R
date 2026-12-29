library(fcv)

A <- matrix(c(FALSE, TRUE, TRUE, FALSE), 2L, 2L)
for (model in c("sbm", "rdpg", "lem")) {
  set.seed(12)
  fit <- fcv(A, model, Kmax = 1, N = 1)
  criteria <- if (model == "rdpg") "SSE" else c("SSE", "Dev")
  stopifnot(identical(names(fit$selected), criteria),
            is.integer(fit$selected), all(fit$selected == 1L),
            identical(dim(fit$split_selected), c(1L, length(criteria))),
            identical(names(fit$loss), criteria),
            all(vapply(fit$loss, function(x) identical(dim(x), c(1L, 1L)), TRUE)))
}

invalid <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
asymmetric <- A
asymmetric[1, 2] <- FALSE
stopifnot(invalid(fcv(asymmetric, Kmax = 1)),
          invalid(fcv(matrix(NA, 2, 2), Kmax = 1)),
          invalid(fcv(diag(2), Kmax = 1)),
          invalid(fcv(A, Kmax = 2)),
          invalid(fcv(A, Kmax = 1, eps = 0.5)),
          invalid(fcv(A, Kmax = 1, N = 1.5)),
          invalid(fcv(A, "sbm", Kmax = 1, delta = 0)),
          invalid(fcv(A, "lem", Kmax = 1, delta = 0.1)))
