# Numerical checks of the theorems in ban_thao/khung_ly_thuyet.tex
# T1 reduced LP = full LP (M1-M4) | T2 slope theorem, weighted median | T3 regret and PoSI error bounds
# Requires: highs, Matrix. Beta is a free variable here (the theorems assume it).
root <- Sys.getenv("G6_ROOT", ".")
for (l in Sys.getenv("G6_RLIB", "")) if (nzchar(l)) .libPaths(c(l, .libPaths()))
for (f in list.files(file.path(root, "code/R"), full.names = TRUE, pattern = "\\.R$")) source(f)
options(warn = -1)
cfg <- list(id_var = "id", time_var = "year", x_vars = c("K", "L", "E"), y_var = "Y", b_var = "CO2")
RV <- c(TRUE, FALSE, TRUE)
par_of <- function(f) list(rho = f$rho, beta = f$beta, theta = f$theta)

# Sufficient statistics: column sums c (level units) and output multipliers m
stats <- function(py, pb, W, X, y, b, catchup = FALSE) {
  n <- nrow(W); m <- ncol(X)
  Gy <- solve(diag(n) - py$rho * W); Gb <- solve(diag(n) - pb$rho * W)
  col <- function(G, p, z) sapply(1:m, function(k) {
    A <- if (catchup) G %*% (p$theta[k] * W) else G %*% (p$beta[k] * diag(n) + p$theta[k] * W)
    diag(A) <- 0
    as.vector(crossprod(z, A)) / X[, k]
  })
  list(cy = col(Gy, py, y), cb = col(Gb, pb, b),
       my = if (catchup) as.vector(crossprod(y, Gy)) / y else rep(1, n),
       mb = if (catchup) as.vector(crossprod(b, Gb)) / b else rep(1, n))
}

# Reduced LP. Decision: lambda_r, xh_r, free beta. basis "alloc": spillover on xh; "used": on sum lambda x.
reduced <- function(st, X, y, b, delta = 0.2, fix = NULL, basis = "alloc", agg = "<=") {
  n <- nrow(X); m <- ncol(X); sx <- colMeans(X); sy <- mean(y); sb <- mean(b)
  Xs <- sweep(X, 2, sx, "/"); ys <- y / sy; bs <- b / sb
  blk <- n + m; ib <- n * blk + 1; nv <- ib
  il <- function(r) (r - 1) * blk + 1:n; ix <- function(r, k) (r - 1) * blk + n + k
  lo <- rep(0, nv); up <- rep(Inf, nv); lo[ib] <- -Inf
  cys <- sweep(st$cy, 2, sx, "*") / sy; cbs <- sweep(st$cb, 2, sx, "*") / sb
  Xf <- if (!is.null(fix)) sweep(fix, 2, sx, "/")
  for (r in 1:n) for (k in 1:m) {
    if (!is.null(fix)) lo[ix(r, k)] <- up[ix(r, k)] <- Xf[r, k]
    else if (RV[k]) { lo[ix(r, k)] <- (1 - delta) * Xs[r, k]; up[ix(r, k)] <- (1 + delta) * Xs[r, k] }
    else lo[ix(r, k)] <- up[ix(r, k)] <- Xs[r, k]
  }
  I <- J <- V <- list(); dir <- character(); rhs <- numeric(); row <- 0
  add <- function(j, v, d, r_) { row <<- row + 1; I[[row]] <<- rep(row, length(j)); J[[row]] <<- j; V[[row]] <<- v; dir[row] <<- d; rhs[row] <<- r_ }
  iw <- matrix(0, n, m)
  for (r in 1:n) for (k in 1:m) { add(c(il(r), ix(r, k)), c(Xs[, k], -1), "<=", 0); iw[r, k] <- row }
  for (r in 1:n) add(il(r), rep(1, n), "=", 1)
  if (is.null(fix)) for (k in which(RV)) { add(sapply(1:n, ix, k = k), rep(1, n), agg, sum(Xs[, k])) }
  build <- function(z, mult, cc) {
    j <- ib; v <- numeric(0); j <- integer(0); r0 <- 0
    for (r in 1:n) { j <- c(j, il(r)); v <- c(v, mult[r] * z); r0 <- r0 + mult[r] * z[r] }
    for (k in 1:m) for (s in 1:n) if (abs(cc[s, k]) > 1e-12) {
      if (basis == "alloc") { j <- c(j, ix(s, k)); v <- c(v, cc[s, k]) }
      else { j <- c(j, il(s)); v <- c(v, cc[s, k] * Xs[, k]) }
      r0 <- r0 + cc[s, k] * Xs[s, k]
    }
    list(j = j, v = v, r0 = r0)
  }
  Y <- sum(ys); B <- sum(bs)
  a <- build(ys, st$my, cys); add(c(a$j, ib), c(a$v, -Y), ">=", a$r0)
  iy <- row
  e <- build(bs, st$mb, cbs); add(c(e$j, ib), c(e$v, B), "<=", e$r0); ibr <- row
  A <- Matrix::sparseMatrix(i = unlist(I), j = unlist(J), x = unlist(V), dims = c(row, nv))
  ob <- numeric(nv); ob[ib] <- 1
  s <- highs::highs_solve(L = ob, lower = lo, upper = up, A = A, lhs = ifelse(dir == "<=", -Inf, rhs),
                          rhs = ifelse(dir == ">=", Inf, rhs), maximum = TRUE)
  ok <- identical(s$status_message, "Optimal")
  if (!ok) return(list(ok = FALSE, beta = NA_real_, msg = s$status_message))
  xh <- t(sapply(1:n, function(r) s$primal_solution[ix(r, 1:m)])) * rep(sx, each = n); colnames(xh) <- colnames(X)
  rd <- s$solver_msg$row_dual
  list(ok = TRUE, beta = s$objective_value, xh = xh, lambda = t(sapply(1:n, function(r) s$primal_solution[il(r)])),
       w = if (!is.null(rd)) matrix(rd[iw], n, m) else NULL,
       muy = if (!is.null(rd)) rd[iy] else NA, mub = if (!is.null(rd)) rd[ibr] else NA, sx = sx, sy = sy, sb = sb)
}

sim <- simulate_panel(n = 40, Tn = 10, seed = 2026); d <- sim$data; d <- d[order(d$year, d$id), ]; W <- sim$W
dt <- d[d$year == 2020, ]; X0 <- as.matrix(dt[, cfg$x_vars]); y0 <- dt$Y; b0 <- dt$CO2
py <- par_of(sdm_panel_fe(d, cfg, W, "y")); pb <- par_of(sdm_panel_fe(d, cfg, W, "b"))

cat("[T1] Reduced LP vs full LP, IR off\n")
ex <- parse(file.path(root, "kiem_dinh/diag_theory.R"))
for (e in ex) if (is.call(e) && identical(as.character(e[[2]]), "gen_lp")) eval(e)
for (dl in c(0.05, 0.2)) {
  s1 <- stats(py, pb, W, X0, y0, b0); s3 <- stats(py, pb, W, X0, y0, b0, TRUE)
  f <- c(M1 = gen_lp(X0, y0, b0, py, pb, W, dl, ir = FALSE)$beta,
         M2 = gen_lp(X0, y0, b0, py, pb, W, dl, ir = FALSE, basis = "used")$beta,
         M3 = gen_lp(X0, y0, b0, py, pb, W, dl, ir = FALSE, catchup = TRUE)$beta,
         M4 = gen_lp(X0, y0, b0, py, pb, W, dl, ir = FALSE, basis = "used", catchup = TRUE)$beta)
  r <- c(M1 = reduced(s1, X0, y0, b0, dl)$beta, M2 = reduced(s1, X0, y0, b0, dl, basis = "used")$beta,
         M3 = reduced(s3, X0, y0, b0, dl)$beta, M4 = reduced(s3, X0, y0, b0, dl, basis = "used")$beta)
  cat(sprintf(" delta=%.2f\n", dl)); print(round(rbind(full = f, reduced = r, diff = f - r), 8))
}
cat(" multipliers m^y: mean", round(mean(s3$my), 4), "range", round(range(s3$my), 4), " m^b: mean", round(mean(s3$mb), 4), "\n")

cat("\n[T2] Slope theorem: dv/ddelta at 0+ vs x-weighted dispersion around weighted median\n")
wmed <- function(v, w) { o <- order(v); v[o][which(cumsum(w[o]) >= sum(w) / 2)[1]] }
s1 <- stats(py, pb, W, X0, y0, b0); Z <- list(cy = 0 * s1$cy, cb = 0 * s1$cb, my = s1$my, mb = s1$mb)
for (eps in c(1e-3, 1e-4)) {
  v0 <- reduced(s1, X0, y0, b0, 0)$beta; se <- reduced(s1, X0, y0, b0, eps)
  be <- reduced(Z, X0, y0, b0, eps); v0b <- reduced(Z, X0, y0, b0, 0)$beta
  num <- (se$beta - v0) / eps
  # dual in scaled units -> per scaled unit of input; x in scaled units, so products are unit free
  Xs <- sweep(X0, 2, se$sx, "/")
  cys <- sweep(s1$cy, 2, se$sx, "*") / se$sy; cbs <- sweep(s1$cb, 2, se$sx, "*") / se$sb
  muy <- abs(se$muy); mub <- abs(se$mub); W_ <- abs(se$w)
  psi <- muy * cys - mub * cbs
  D <- 0; pk <- c()
  for (k in which(RV)) {
    av <- W_[, k] + psi[, k]; md <- wmed(av, Xs[, k]); p <- max(0, md); pk <- c(pk, p)
    D <- D + sum(Xs[, k] * abs(av - p))
  }
  dirb <- (be$xh - X0) / (eps * X0)
  Vb <- reduced(s1, X0, y0, b0, fix = be$xh)$beta
  numP <- (se$beta - Vb) / eps
  ak <- W_ + psi
  predP <- 0
  for (j in seq_along(which(RV))) { k <- which(RV)[j]; predP <- predP + sum(Xs[, k] * (abs(ak[, k] - pk[j]) - dirb[, k] * ak[, k])) }
  cat(sprintf(" eps=%.0e: numeric dv/ddelta %.5f | formula %.5f | p(K,E) = %s | muY*Y+muB*B = %.5f\n", eps, num, D, paste(round(pk, 5), collapse = ", "), muy * sum(y0 / se$sy) + mub * sum(b0 / se$sb)))
  cat(sprintf("          numeric dPoSI/ddelta %.5f | lower bound %.5f\n", numP, predP))
  cat("          share of E with av<0:", round(mean(W_[, 3] + psi[, 3] < 0), 3), " sum(Delta E)/sum E at eps:", round(sum(se$xh[, 3] - X0[, 3]) / sum(X0[, 3]) / eps, 4), "\n")
}

cat("\n[T3] Monte Carlo: Theorem bounds |V(x;c-hat)-V(x;c)| <= E, regret <= 2E, |PoSI error| <= 2E\n")
Efun <- function(a, b, X, y, b0_, dl) {
  ey <- dl * sum(abs(a$cy[, RV] - b$cy[, RV]) * X[, RV]) / sum(y)
  eb <- dl * sum(abs(a$cb[, RV] - b$cb[, RV]) * X[, RV]) / sum(b0_)
  max(ey, eb)
}
one <- function(sd_, dl = 0.2) {
  sm <- simulate_panel(n = 40, Tn = 10, seed = sd_); dd <- sm$data; dd <- dd[order(dd$year, dd$id), ]; W_ <- sm$W
  dt_ <- dd[dd$year == 2020, ]; X <- as.matrix(dt_[, cfg$x_vars]); y <- dt_$Y; b <- dt_$CO2
  ph <- par_of(sdm_panel_fe(dd, cfg, W_, "y")); pbh <- par_of(sdm_panel_fe(dd, cfg, W_, "b"))
  tr <- sm$truth
  sh <- stats(ph, pbh, W_, X, y, b)
  st <- stats(list(rho = tr$rho, beta = tr$beta, theta = tr$theta), list(rho = tr$rho_b, beta = tr$beta_b, theta = tr$theta_b), W_, X, y, b)
  z <- list(cy = 0 * sh$cy, cb = 0 * sh$cb, my = sh$my, mb = sh$mb)
  E <- Efun(sh, st, X, y, b, dl)
  ph_ <- reduced(sh, X, y, b, dl); po <- reduced(st, X, y, b, dl); pb_ <- reduced(z, X, y, b, dl)
  V <- function(x, s) reduced(s, X, y, b, fix = x)$beta
  Vsh <- ph_$beta; Vst <- V(ph_$xh, st); Vbh <- V(pb_$xh, sh); Vbt <- V(pb_$xh, st)
  c(E = E, errV_s = abs(Vsh - Vst), errV_b = abs(Vbh - Vbt), regret = po$beta - Vst,
    posi_in = Vsh - Vbh, posi_true = Vst - Vbt, posi_err = abs((Vsh - Vbh) - (Vst - Vbt)),
    posi_lb = Vsh - Vbh - 2 * E)
}
t0 <- Sys.time(); R <- list(); i <- 0
while (i < 200 && difftime(Sys.time(), t0, units = "secs") < 200) { i <- i + 1; R[[i]] <- tryCatch(one(8000 + i), error = function(e) rep(NA_real_, 8)) }
R <- do.call(rbind, R); nf <- sum(!complete.cases(R)); R <- R[complete.cases(R), ]
cat(" reps", nrow(R), "failed", nf, "\n"); print(round(rbind(mean = colMeans(R), max = apply(R, 2, max), min = apply(R, 2, min)), 4))
cat(sprintf(" Violations: errV_s>E %d, errV_b>E %d, regret>2E %d, posi_err>2E %d (tol 1e-7)\n",
            sum(R[, "errV_s"] > R[, "E"] + 1e-7), sum(R[, "errV_b"] > R[, "E"] + 1e-7),
            sum(R[, "regret"] > 2 * R[, "E"] + 1e-7), sum(R[, "posi_err"] > 2 * R[, "E"] + 1e-7)))
cat(sprintf(" Tightness: mean regret/2E %.3f, mean posi_err/2E %.3f; PoSI lower bound positive in %.1f%% of reps\n",
            mean(R[, "regret"] / (2 * R[, "E"])), mean(R[, "posi_err"] / (2 * R[, "E"])), 100 * mean(R[, "posi_lb"] > 0)))

cat("\n[T1b] Why M4 differs at delta = 0.2: lower bounds on the planned levels in the reduced optimum\n")
s3 <- stats(py, pb, W, X0, y0, b0, TRUE); r4 <- reduced(s3, X0, y0, b0, 0.2, basis = "used")
Gy <- solve(diag(40) - py$rho * W); Gb <- solve(diag(40) - pb$rho * W)
gy <- as.vector(r4$lambda %*% y0) / y0 - 1; gb <- as.vector(r4$lambda %*% b0) / b0 - 1
dU <- (r4$lambda %*% X0 - X0) / X0
ey <- Reduce(`+`, lapply(1:3, function(k) { A <- Gy %*% (py$theta[k] * W); diag(A) <- 0; A %*% dU[, k] }))
eb <- Reduce(`+`, lapply(1:3, function(k) { A <- Gb %*% (pb$theta[k] * W); diag(A) <- 0; A %*% dU[, k] }))
Yr <- y0 * (1 + Gy %*% gy + ey); Br <- b0 * (1 + Gb %*% gb + eb)
cat(sprintf(" min Y_r/y_r %.4f, min B_r/b_r %.4f, provinces with B_r < 0: %d, Y_r < 0: %d\n", min(Yr / y0), min(Br / b0), sum(Br < 0), sum(Yr < 0)))

cat("\n[T4] Directional differentiability of v at the point estimate: right plus left derivative along random D\n")
s1 <- stats(py, pb, W, X0, y0, b0); set.seed(11)
for (dl in c(0.05, 0.2)) {
  v0 <- reduced(s1, X0, y0, b0, dl)$beta; out <- c()
  for (i in 1:12) {
    Dy <- matrix(rnorm(120), 40, 3) * s1$cy; Db <- matrix(rnorm(120), 40, 3) * s1$cb; e <- 1e-5
    mk <- function(sg) { z <- s1; z$cy <- s1$cy + sg * e * Dy; z$cb <- s1$cb + sg * e * Db; z }
    out <- rbind(out, c(rt = (reduced(mk(1), X0, y0, b0, dl)$beta - v0) / e, lf = (reduced(mk(-1), X0, y0, b0, dl)$beta - v0) / e))
  }
  cat(sprintf(" delta=%.2f: mean |right| %.5f, mean right+left %.6f, max |right+left| %.6f, share right+left < -1e-5: %.2f (concavity not implied; 0 means differentiable)\n",
              dl, mean(abs(out[, 1])), mean(out[, 1] + out[, 2]), max(abs(out[, 1] + out[, 2])), mean(out[, 1] + out[, 2] < -1e-5)))
}
