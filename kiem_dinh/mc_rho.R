# Monte Carlo: rho bias, current Jacobian vs Lee-Yu (2010) transformation Jacobian
proj <- paste0(Sys.getenv("G6_ROOT", "."), "/code")
source(file.path(proj, "R/00_utils.R")); source(file.path(proj, "R/02_sdm_panel.R"))
est <- function(d, W, dvar, xv = c("K", "L", "E")) {
  n <- nrow(W); Tn <- nrow(d) / n; dm <- function(v) within2(v, n, Tn)
  ly <- log(d[[dvar]]); LX <- log(as.matrix(d[, xv]))
  WLX <- apply(LX, 2, Wapply, W = W, Tn = Tn)
  y <- dm(ly); Wy <- dm(Wapply(ly, W, Tn)); Z <- cbind(apply(LX, 2, dm), apply(WLX, 2, dm))
  om <- eigen(W, only.values = TRUE)$values; ld <- function(r) sum(log(Mod(1 - r * om)))
  ZZ <- solve(crossprod(Z)); P <- ZZ %*% t(Z); by <- P %*% y; bw <- P %*% Wy
  ey <- y - Z %*% by; ew <- Wy - Z %*% bw
  ssr <- function(r) sum((ey - r * ew)^2)
  cur <- function(r) -n * Tn / 2 * log(ssr(r)) + Tn * ld(r)
  ly2 <- function(r) -(n - 1) * (Tn - 1) / 2 * log(ssr(r)) + (Tn - 1) * (ld(r) - log(1 - r))
  rc <- optimize(cur, c(-0.95, 0.95), maximum = TRUE)$maximum
  rl <- optimize(ly2, c(-0.95, 0.95), maximum = TRUE)$maximum
  c(cur = rc, leeyu = rl)
}
run <- function(n, R) {
  o <- t(sapply(seq_len(R), function(s) {
    sm <- simulate_panel(n = n, Tn = 10, seed = 5000 + s); d <- sm$data; d <- d[order(d$year, d$id), ]
    c(y = est(d, sm$W, "Y"), b = est(d, sm$W, "CO2"))
  }))
  m <- colMeans(o); se <- apply(o, 2, sd) / sqrt(R)
  cat(sprintf("n=%d R=%d | rho_y=0.30: current %.3f (mcse %.3f), Lee-Yu %.3f (%.3f) | rho_b=0.20: current %.3f (%.3f), Lee-Yu %.3f (%.3f)\n",
              n, R, m[1], se[1], m[2], se[2], m[3], se[3], m[4], se[4]))
}
run(40, 300); run(150, 100)
# the actual seed used by main.R
sm <- simulate_panel(n = 40, Tn = 10, seed = 2026); d <- sm$data; d <- d[order(d$year, d$id), ]
cat("seed 2026: Y", round(est(d, sm$W, "Y"), 3), " CO2", round(est(d, sm$W, "CO2"), 3), "\n")
