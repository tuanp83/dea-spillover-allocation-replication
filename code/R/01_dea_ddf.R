# =============================================================================
# 01_dea_ddf.R — Directional distance function DEA with an undesirable output
#   max beta  s.t.  sum_j l_j x_kj <= x_ko
#                   sum_j l_j y_j  >= (1 + beta) y_o
#                   sum_j l_j b_j   = (1 - beta) b_o      (weak disposability)
#                   sum_j l_j = 1 (VRS) ,  l >= 0
# Direction g = (y_o, -b_o). Returns beta (0 = on the frontier).
# Note: equality + VRS is the common Färe et al. approximation; for exact weak
# disposability under VRS see Kuosmanen (2005, AJAE).
# =============================================================================

ddf_dea <- function(X, y, b, Xref = X, yref = y, bref = b, rts = c("vrs", "crs")) {
  rts <- match.arg(rts)
  X <- as.matrix(X); Xref <- as.matrix(Xref)
  sx <- colMeans(Xref); sy <- mean(yref); sb <- mean(bref)
  Xs <- sweep(X, 2, sx, "/");  Xr <- sweep(Xref, 2, sx, "/")
  ys <- y / sy; yr <- yref / sy; bs <- b / sb; br <- bref / sb
  nr <- nrow(Xr); m <- ncol(Xr)
  res <- numeric(nrow(Xs))
  for (o in seq_len(nrow(Xs))) {
    A <- rbind(cbind(t(Xr), 0),
               c(yr, -ys[o]),
               c(br,  bs[o]),
               if (rts == "vrs") c(rep(1, nr), 0))
    dir <- c(rep("<=", m), ">=", "=", if (rts == "vrs") "=")
    rhs <- c(Xs[o, ], ys[o], bs[o], if (rts == "vrs") 1)
    nz <- which(A != 0, arr.ind = TRUE)
    sol <- solve_lp(c(rep(0, nr), 1), cbind(nz, A[nz]), dir, rhs)
    res[o] <- if (sol$ok) sol$obj else NA_real_
  }
  res
}

# DDF inefficiency for every (id, year) against the contemporaneous frontier
ddf_panel <- function(d, cfg) {
  out <- lapply(split(d, d[[cfg$time_var]]), function(s) {
    data.frame(id = s[[cfg$id_var]], year = s[[cfg$time_var]],
               ddf_beta = ddf_dea(s[, cfg$x_vars], s[[cfg$y_var]], s[[cfg$b_var]]))
  })
  do.call(rbind, out)
}
