# fcv

`fcv()` uses fission cross-validation to implement model selection in networks, including choosing the number of communities in a stochastic block model (SBM), the rank of the edge probability matrix in a random dot product graph (RDPG), or the rank of the edge log odds matrix in a latent eigenmodel (LEM).

## Example

The network below is drawn from a stochastic block model with three communities of 50 nodes, and `fcv()` selects 3. 

```r
library(fcv)
set.seed(1)
z <- rep(1:3, each = 50)
P <- ifelse(outer(z, z, "=="), 0.5, 0.1)
A <- matrix(0, 150, 150)
A[upper.tri(A)] <- rbinom(150 * 149 / 2, 1, P[upper.tri(P)])
A <- A + t(A)

sbm <- fcv(A, "sbm", Kmax = 6)
sbm$selected
sbm$split_selected
sbm$loss$SSE
```

`selected` gives the final choice under each loss. `split_selected` shows how each fission voted. `loss$SSE` gives the sum of squared errors, with one row per fission and one column per candidate. Each fission votes for the candidate with the lowest loss. The most frequent choice wins, with ties resolved in favor of the smaller candidate.

To install from the source tarball with `RSpectra` available, run `R CMD INSTALL fcv_0.1.0.tar.gz`. See `?fcv` for the specific options.
