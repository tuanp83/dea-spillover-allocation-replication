# (1) Does the IFE estimator solve the static case of the Li-Miao-Yang adjusted quasi scores?
# (2) Is the rho bias caused by estimating F, or by the smooth loading itself? Oracle F vs estimated F.
if (nzchar(Sys.getenv("G6_RLIB"))) .libPaths(c(Sys.getenv("G6_RLIB"), .libPaths()))
root <- Sys.getenv("G6_ROOT", ".")
for (f in list.files(file.path(root, "code/R"), full.names = TRUE, pattern = "\\.R$")) source(f)
cfg <- list(id_var = "id", time_var = "year", x_vars = c("K", "L", "E"), y_var = "Y", b_var = "CO2")
gen <- function(sd_, n, spill, load, a = 0.3) {
  sm <- if (spill) simulate_panel(n = n, Tn = 10, seed = sd_)
        else simulate_panel(n = n, Tn = 10, seed = sd_, rho = 0, theta = c(K = 0, L = 0, E = 0), rho_b = 0, theta_b = c(K = 0, L = 0, E = 0))
  dd <- sm$data; dd <- dd[order(dd$year, dd$id), ]; t_ <- sm$truth; first <- dd[dd$year == 2011, ]
  set.seed(sd_ + 1e5 + 1)
  l <- switch(load, lat = as.numeric(scale(first$lat)), iid = rnorm(n)); ft <- rnorm(10)
  sh <- rep(l, 10) * rep(ft, each = n) * a
  dd$K <- dd$K * exp(sh); dd$E <- dd$E * exp(sh)
  dd$Y <- dd$Y * exp((t_$beta["K"] + t_$beta["E"]) * sh + sh); dd$CO2 <- dd$CO2 * exp((t_$beta_b["K"] + t_$beta_b["E"]) * sh + sh)
  fc <- ft - mean(ft)
  list(d = dd, W = sm$W, F0 = matrix(fc / sqrt(sum(fc^2)), 10, 1))
}
cat("[1] Adjusted quasi scores of Li, Miao & Yang (2026), static case, at the IFE estimate\n")
g <- gen(9001, 40, TRUE, "lat"); W <- g$W; n <- 40; Tn <- 10; r <- 1L
f <- sdm_panel_fe(g$d, cfg, W, "y", r = r)
dm <- function(v) within2(v, n, Tn); ly <- log(g$d$Y); LX <- log(as.matrix(g$d[, cfg$x_vars])); WLX <- apply(LX, 2, Wapply, W = W, Tn = Tn)
y <- dm(ly); Wy <- dm(Wapply(ly, W, Tn)); Z <- cbind(apply(LX, 2, dm), apply(WLX, 2, dm)); Fm <- f$F
MF <- function(v) { M <- matrix(v, n, Tn); as.vector(M - M %*% Fm %*% t(Fm)) }
e <- MF(y - f$rho * Wy - Z %*% c(f$beta, f$theta)); s2 <- sum(e^2) / ((n - 1) * (Tn - 1 - r))
B <- diag(n) - f$rho * W; tr_ <- sum(diag(W %*% solve(B)))
cat(sprintf(" rho score: e'M_F Wy/s2 = %.5f, trace term (T-1-r)[tr(WB^-1) - 1/(1-rho)] = %.5f, difference %.2e\n",
            sum(e * Wy) / s2, (Tn - 1 - r) * (tr_ - 1 / (1 - f$rho)), sum(e * Wy) / s2 - (Tn - 1 - r) * (tr_ - 1 / (1 - f$rho))))
cat(sprintf(" beta score: max |Z'M_F e/s2| = %.2e;  sigma2 score: e'e/(n-1)(T-1-r) - s2 = %.2e\n", max(abs(crossprod(apply(Z, 2, MF), e) / s2)), sum(e^2) / ((n - 1) * (Tn - 1 - r)) - s2))
E_ <- matrix(y - f$rho * Wy - Z %*% c(f$beta, f$theta), n, Tn); ev <- eigen(crossprod(E_))$vectors[, 1]
cat(sprintf(" factor step: |cor(F, top eigenvector of residuals)| = %.8f\n", abs(sum(ev * Fm))))
cat("\n[2] Oracle F vs estimated F, r = 1, n = 40 unless noted, 400 reps\n")
one <- function(s, n, spill, load) { g <- gen(s, n, spill, load)
  c(est = sdm_panel_fe(g$d, cfg, g$W, "y", r = 1L, hessian = FALSE)$rho, oracle = sdm_panel_fe(g$d, cfg, g$W, "y", r = 1L, F_known = g$F0, hessian = FALSE)$rho,
    fe = sdm_panel_fe(g$d, cfg, g$W, "y", hessian = FALSE)$rho) }
for (sc in list(list(40, FALSE, "lat"), list(40, TRUE, "lat"), list(40, FALSE, "iid"), list(40, TRUE, "iid"), list(63, FALSE, "lat"), list(63, TRUE, "lat"), list(150, FALSE, "lat"), list(150, TRUE, "lat"))) {
  R <- do.call(rbind, parallel::mclapply(9000 + 1:(if (sc[[1]] > 100) 100 else 400), function(s) one(s, sc[[1]], sc[[2]], sc[[3]]), mc.cores = 10))
  cat(sprintf(" n=%d rho=%.1f loading=%s reps %d: estimated F %.3f, oracle F %.3f, FE %.3f (mcse %.3f)\n", sc[[1]], ifelse(sc[[2]], .3, 0), sc[[3]], nrow(R), mean(R[, 1]), mean(R[, 2]), mean(R[, 3]), sd(R[, 1]) / sqrt(nrow(R))))
}
