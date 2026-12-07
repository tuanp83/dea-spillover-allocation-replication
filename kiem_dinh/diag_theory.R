# Numerical checks for the theoretical framework. Writes nothing to the project.
proj <- paste0(Sys.getenv("G6_ROOT", "."), "/code")
SP <- paste0(Sys.getenv("G6_ROOT", "."), "/kiem_dinh")
.libPaths(c(file.path(SP, "rlib"), .libPaths()))
for (f in list.files(file.path(proj, "R"), full.names = TRUE, pattern = "\\.R$")) source(f)
options(g6.solver = "highs")
cfg <- list(id_var = "id", time_var = "year", x_vars = c("K", "L", "E"), y_var = "Y", b_var = "CO2")
RV <- c(TRUE, FALSE, TRUE)

# General LP: inputs entering spillovers can be allocated (xh) or used (sum lambda x);
# optional SAR catch-up channel through G = (I - rho W)^-1.
gen_lp <- function(X, y, b, par_y, par_b, W, delta = 0.2, ir = TRUE, fix_x = NULL,
                   basis = c("alloc", "used"), catchup = FALSE, spill = TRUE) {
  basis <- match.arg(basis); n <- nrow(X); m <- ncol(X)
  sx <- colMeans(X); sy <- mean(y); sb <- mean(b)
  Xs <- sweep(X, 2, sx, "/"); ys <- y / sy; bs <- b / sb
  blk <- n + m + 2; ib <- n * blk + 1; nv <- ib
  il <- function(r) (r - 1) * blk + 1:n; ix <- function(r, k) (r - 1) * blk + n + k
  iy <- function(r) (r - 1) * blk + n + m + 1; ibd <- function(r) (r - 1) * blk + n + m + 2
  S_y <- impact_mats(par_y$rho, par_y$beta, par_y$theta, W); S_b <- impact_mats(par_b$rho, par_b$beta, par_b$theta, W)
  Gy <- solve(diag(n) - par_y$rho * W); Gb <- solve(diag(n) - par_b$rho * W)
  ri <- ci <- vv <- list(); dir <- character(); rhs <- numeric(); row <- 0
  add <- function(c_, v_, d, r_) { row <<- row + 1; ri[[row]] <<- rep(row, length(c_)); ci[[row]] <<- c_; vv[[row]] <<- v_; dir[row] <<- d; rhs[row] <<- r_ }
  # adds to (cols, vals, const) the term coef * (spill input of s in k, minus observed)
  sp_term <- function(s, k, coef) {
    if (basis == "alloc") list(c = ix(s, k), v = coef, k0 = coef * Xs[s, k])
    else list(c = il(s), v = coef * Xs[, k], k0 = coef * Xs[s, k])
  }
  for (r in 1:n) {
    for (k in 1:m) add(c(il(r), ix(r, k)), c(Xs[, k], -1), "<=", 0)
    for (out in c("y", "b")) {
      z <- if (out == "y") ys else bs; Sl <- if (out == "y") S_y else S_b; G <- if (out == "y") Gy else Gb
      cc <- c(if (out == "y") iy(r) else ibd(r), il(r)); vv_ <- c(1, -z); r0 <- 0
      if (spill) for (k in 1:m) for (s in setdiff(1:n, r)) {
        if (catchup) {                       # theta channel only; own effect handled by catch-up term
          cf <- (G %*% ((if (out == "y") par_y else par_b)$theta[k] * W))[r, s] * z[r] / Xs[s, k]
        } else cf <- Sl[[k]][r, s] * z[r] / Xs[s, k]
        if (abs(cf) < 1e-12) next
        t_ <- sp_term(s, k, cf); cc <- c(cc, t_$c); vv_ <- c(vv_, -t_$v); r0 <- r0 - t_$k0
      }
      if (catchup) for (s in setdiff(1:n, r)) {   # z_r G[r,s] (sum lambda_s z / z_s - 1)
        cf <- G[r, s] * z[r] / z[s]; if (abs(cf) < 1e-12) next
        cc <- c(cc, il(s)); vv_ <- c(vv_, -cf * z); r0 <- r0 - cf * z[s]
      }
      if (catchup) { cf <- (G[r, r] - 1); cc <- c(cc, il(r)); vv_ <- c(vv_, -cf * z); r0 <- r0 - cf * z[r] }
      add(cc, vv_, if (out == "y") "<=" else "=", r0)
    }
    add(il(r), rep(1, n), "=", 1)
    if (ir) add(iy(r), 1, ">=", ys[r])
    for (k in 1:m) {
      if (!is.null(fix_x)) add(ix(r, k), 1, "=", fix_x[r, k] / sx[k])
      else if (RV[k]) { add(ix(r, k), 1, "<=", (1 + delta) * Xs[r, k]); add(ix(r, k), 1, ">=", (1 - delta) * Xs[r, k]) }
      else add(ix(r, k), 1, "=", Xs[r, k])
    }
  }
  if (is.null(fix_x)) for (k in which(RV)) add(sapply(1:n, ix, k = k), rep(1, n), "<=", sum(Xs[, k]))
  add(c(sapply(1:n, iy), ib), c(rep(1, n), -sum(ys)), ">=", sum(ys))
  add(c(sapply(1:n, ibd), ib), c(rep(1, n), sum(bs)), "<=", sum(bs))
  ob <- numeric(nv); ob[ib] <- 1
  s <- solve_lp(ob, cbind(unlist(ri), unlist(ci), unlist(vv)), dir, rhs)
  if (!s$ok) return(list(beta = NA))
  xh <- t(sapply(1:n, function(r) s$x[ix(r, 1:m)])) * rep(sx, each = n); colnames(xh) <- colnames(X)
  L <- t(sapply(1:n, function(r) s$x[il(r)]))
  list(beta = s$obj, xh = xh, lambda = L, used = L %*% X, yh = sapply(1:n, function(r) s$x[iy(r)]) * sy)
}

sim <- simulate_panel(n = 40, Tn = 10, seed = 2026); d <- sim$data; d <- d[order(d$year, d$id), ]; W <- sim$W
dt <- d[d$year == max(d$year), ]; X0 <- as.matrix(dt[, cfg$x_vars]); y0 <- dt$Y; b0 <- dt$CO2
fy <- sdm_panel_fe(d, cfg, W, "y"); fb <- sdm_panel_fe(d, cfg, W, "b")
py <- list(rho = fy$rho, beta = fy$beta, theta = fy$theta); pb <- list(rho = fb$rho, beta = fb$beta, theta = fb$theta)

cat("[A] Model ladder (estimated parameters, IR on)\n")
for (dl in c(0, 0.2)) {
  a <- gen_lp(X0, y0, b0, py, pb, W, dl, spill = FALSE)
  b <- gen_lp(X0, y0, b0, py, pb, W, dl)
  c_ <- gen_lp(X0, y0, b0, py, pb, W, dl, basis = "used")
  e <- gen_lp(X0, y0, b0, py, pb, W, dl, catchup = TRUE)
  f <- gen_lp(X0, y0, b0, py, pb, W, dl, basis = "used", catchup = TRUE)
  cat(sprintf(" delta=%.2f M0 blind %.4f | M1 alloc-spill %.4f | M2 used-spill %.4f | M3 alloc+catchup %.4f | M4 used+catchup %.4f\n",
              dl, a$beta, b$beta, c_$beta, e$beta, f$beta))
}

cat("\n[B] PoSI as an interval: blind plans on the optimal face, evaluated under spillovers (IR off)\n")
Z0 <- zero_spill(40, 3)
s_b0 <- centralized_alloc(X0, y0, b0, Z0, Z0, c("K", "E"), 0.2)
My <- spill_from_par(py, W, y0, X0); Mb <- spill_from_par(pb, W, b0, X0)
s_sp <- centralized_alloc(X0, y0, b0, My, Mb, c("K", "E"), 0.2)
Vs <- centralized_alloc(X0, y0, b0, My, Mb, c("K", "E"), 0.2, FALSE, s_sp$xh)$beta
src <- paste(readLines(file.path(proj, "R/03_allocation.R")), collapse = "\n")
pat <- "  s <- sol$x\n"; stopifnot(grepl(pat, src, fixed = TRUE))
rep_ <- paste0("  dX <- rbind(dense, c(row + 1, ib, 1)); oX <- numeric(nv)\n",
  "  for (r0 in 1:n) for (k0 in which(realloc)) oX[ix(r0, k0)] <- runif(1, -1, 1)\n",
  "  sX <- solve_lp(oX, dX, c(dir, \">=\"), c(rhs, beta1 - tol)); if (sX$ok) sol <- sX\n  s <- sol$x\n")
e <- new.env(parent = globalenv()); eval(parse(text = sub(pat, rep_, src, fixed = TRUE)), e)
set.seed(7); vb <- sapply(1:40, function(i) {
  p <- e$centralized_alloc(X0, y0, b0, Z0, Z0, c("K", "E"), 0.2, tiebreak = FALSE)
  centralized_alloc(X0, y0, b0, My, Mb, c("K", "E"), 0.2, FALSE, p$xh)$beta })
cat(sprintf(" V(spatial) %.4f; V(blind) over 40 random vertices: min %.4f med %.4f max %.4f, NA %d\n PoSI range %.4f to %.4f\n",
            Vs, min(vb, na.rm = TRUE), median(vb, na.rm = TRUE), max(vb, na.rm = TRUE), sum(is.na(vb)),
            Vs - max(vb, na.rm = TRUE), Vs - min(vb, na.rm = TRUE)))

cat("\n[C] Linearisation error: true log-linear response of Y and CO2 to an input plan, truth parameters\n")
tr <- sim$truth; G <- solve(diag(40) - tr$rho * W); Gb <- solve(diag(40) - tr$rho_b * W)
resp <- function(xh) {
  dl <- log(xh / X0)
  ly <- G %*% (dl %*% tr$beta + W %*% dl %*% tr$theta); lb <- Gb %*% (dl %*% tr$beta_b + W %*% dl %*% tr$theta_b)
  S1 <- impact_mats(tr$rho, tr$beta, tr$theta, W); S2 <- impact_mats(tr$rho_b, tr$beta_b, tr$theta_b, W)
  dx <- (xh - X0) / X0
  ly1 <- Reduce(`+`, lapply(1:3, function(k) S1[[k]] %*% dx[, k])); lb1 <- Reduce(`+`, lapply(1:3, function(k) S2[[k]] %*% dx[, k]))
  c(trueY = sum(y0 * exp(ly)) / sum(y0) - 1, linY = sum(y0 * ly1) / sum(y0),
    trueB = sum(b0 * exp(lb)) / sum(b0) - 1, linB = sum(b0 * lb1) / sum(b0))
}
for (dl in c(0.05, 0.1, 0.2, 0.3)) {
  pl <- centralized_alloc(X0, y0, b0, My, Mb, c("K", "E"), dl)
  r <- 100 * resp(pl$xh)
  cat(sprintf(" delta=%.2f  dY true %.2f%% lin %.2f%% | dB true %.2f%% lin %.2f%%\n", dl, r[1], r[2], r[3], r[4]))
}

cat("\n[D] Time-block cross-fit: plan estimated on 2011-2015, evaluated with operator from 2016-2020 (target = last year)\n")
fit_sub <- function(yrs, dep) { s <- d[d$year %in% yrs, ]; sdm_panel_fe(s, cfg, W, dep) }
A <- 2011:2015; B <- 2016:2020
pa <- function(dep, yrs) { f <- fit_sub(yrs, dep); list(rho = f$rho, beta = f$beta, theta = f$theta) }
MyA <- spill_from_par(pa("y", A), W, y0, X0); MbA <- spill_from_par(pa("b", A), W, b0, X0)
MyB <- spill_from_par(pa("y", B), W, y0, X0); MbB <- spill_from_par(pa("b", B), W, b0, X0)
pA <- centralized_alloc(X0, y0, b0, MyA, MbA, c("K", "E"), 0.2)
pB <- centralized_alloc(X0, y0, b0, MyB, MbB, c("K", "E"), 0.2)
ev <- function(p, a, b) centralized_alloc(X0, y0, b0, a, b, c("K", "E"), 0.2, FALSE, p)$beta
cat(sprintf(" in-sample PoSI (A on A): %.4f; cross-fit (A on B): %.4f; (B on A): %.4f; (B on B): %.4f\n",
            ev(pA$xh, MyA, MbA) - ev(s_b0$xh, MyA, MbA), ev(pA$xh, MyB, MbB) - ev(s_b0$xh, MyB, MbB),
            ev(pB$xh, MyA, MbA) - ev(s_b0$xh, MyA, MbA), ev(pB$xh, MyB, MbB) - ev(s_b0$xh, MyB, MbB)))

cat("\n[E] Dimensionality: DEA share on frontier by year\n")
ef <- ddf_panel(d, cfg); print(round(tapply(ef$ddf_beta < 1e-6, ef$year, mean), 3))
