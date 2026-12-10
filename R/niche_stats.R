# Niche-scale statistics shared by the engine.

# log approximate Bayes factor (normal approximation, multivariate) vs no effect, Gaussian prior with sd tau on the raw
# effect, averaged over the prior grid (rows of tau1 / tau2).
.labf <- function(f, tau1, tau2 = NULL) {
  one <- function(k) {
    if (is.null(f$v22)) { V <- f$v11; T <- tau1[k, ]^2; b <- f$b[1, ]
      return(0.5 * log(V / (V + T)) + 0.5 * b^2 * (1 / V - 1 / (V + T))) }
    b1 <- f$b[1, ]; b2 <- f$b[2, ]; a <- f$v11; d <- f$v22; c <- f$v12
    dV <- a * d - c^2; a2 <- a + tau1[k, ]^2; d2 <- d + tau2[k, ]^2; dW <- a2 * d2 - c^2
    qV <- (b1^2 * d - 2 * b1 * b2 * c + b2^2 * a) / dV; qW <- (b1^2 * d2 - 2 * b1 * b2 * c + b2^2 * a2) / dW
    0.5 * log(dV / dW) + 0.5 * (qV - qW)
  }
  L <- sapply(seq_len(nrow(tau1)), one); if (is.null(dim(L))) L <- matrix(L, nrow = 1)
  mx <- apply(L, 1, max); mx + log(rowMeans(exp(L - mx)))
}

# Huber regression across genes of a pair's contact coefficients on the touching-sender profile (lambda) and
# the receiver's own profile (mu); lambda >= 0.
.decompose <- function(beta, se, ak, at, huber = 1.345, iters = 50) {
  w0 <- 1 / (se^2 + stats::median(se^2) + EPS)
  Z <- cbind(ak, at)
  fit <- function(wh) {
    ww <- w0 * wh
    co <- as.vector(solve(crossprod(Z * ww, Z), crossprod(Z * ww, beta)))
    if (co[1] < 0) co <- c(0, sum(ww * at * beta) / (sum(ww * at^2) + EPS))
    co
  }
  wh <- rep(1, length(beta)); co <- fit(wh)
  for (it in seq_len(iters)) {
    r <- as.vector(beta - Z %*% co) / (se + EPS)
    s <- 1.4826 * stats::median(abs(r - stats::median(r))) + 1e-8
    u <- abs(r) / s
    wh <- ifelse(u <= huber, 1, huber / u)
    new <- fit(wh)
    if (max(abs(new - co)) < 1e-8) { co <- new; break }
    co <- new
  }
  list(lam = co[1], mu = co[2])
}
