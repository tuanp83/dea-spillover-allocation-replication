# Monte Carlo of the residual bootstrap for the IFE estimator: bias correction, basic intervals, plans.
# r = max(1, IC_p2), fixed inside the bootstrap. T = 10, delta = 0.2, no IR. No cross-fit: it would need
# a separate bootstrap on each half sample. Usage: G6_RLIB=<lib> Rscript kiem_dinh/mc_boot.R R B cores
if (nzchar(Sys.getenv("G6_RLIB"))) .libPaths(c(Sys.getenv("G6_RLIB"), .libPaths()))
root <- Sys.getenv("G6_ROOT", ".")
for (f in list.files(file.path(root, "code/R"), full.names = TRUE, pattern = "\\.R$")) source(f)
options(g6.solver = "highs", warn = -1)
a <- commandArgs(TRUE); RR <- as.integer(a[1]); BB <- as.integer(a[2]); CORES <- as.integer(a[3])
cfg <- list(id_var = "id", time_var = "year", x_vars = c("K", "L", "E"), y_var = "Y", b_var = "CO2")
RV <- c("K", "E"); par_of <- function(f) list(rho = f$rho, beta = f$beta, theta = f$theta)
gen <- function(sd_, n, spill, factors, a) {
  sm <- if (spill) simulate_panel(n = n, Tn = 10, seed = sd_)
        else simulate_panel(n = n, Tn = 10, seed = sd_, rho = 0, theta = c(K = 0, L = 0, E = 0), rho_b = 0, theta_b = c(K = 0, L = 0, E = 0))
  dd <- sm$data; dd <- dd[order(dd$year, dd$id), ]; t_ <- sm$truth; first <- dd[dd$year == 2011, ]
  for (i in seq_along(factors)) {
    set.seed(sd_ + 1e5 + i)
    l <- switch(factors[i], lat = as.numeric(scale(first$lat)), lon = as.numeric(scale(first$lon)), iid = rnorm(n))
    sh <- rep(l, 10) * rep(rnorm(10), each = n) * a
    dd$K <- dd$K * exp(sh); dd$E <- dd$E * exp(sh)
    dd$Y <- dd$Y * exp((t_$beta["K"] + t_$beta["E"]) * sh + sh); dd$CO2 <- dd$CO2 * exp((t_$beta_b["K"] + t_$beta_b["E"]) * sh + sh)
  }
  list(sm = sm, d = dd, W = sm$W)
}
one <- function(sd_, n, spill, factors, a_) {
  g <- gen(sd_, n, spill, factors, a_); dd <- g$d; W <- g$W; tr <- g$sm$truth
  dt_ <- dd[dd$year == 2020, ]; X <- as.matrix(dt_[, cfg$x_vars]); y <- dt_$Y; b <- dt_$CO2
  M <- function(py, pb) list(y = spill_from_par(py, W, y, X), b = spill_from_par(pb, W, b, X))
  Z_ <- zero_spill(n, 3); Z <- list(y = Z_, b = Z_)
  Mt <- if (spill) M(list(rho = tr$rho, beta = tr$beta, theta = tr$theta), list(rho = tr$rho_b, beta = tr$beta_b, theta = tr$theta_b)) else Z
  P <- function(m) plan_alloc(X, y, b, m$y, m$b, RV, 0.2, FALSE, allow_infeasible = TRUE)$xh
  V <- function(x, m) eval_plan(X, y, b, m$y, m$b, x, FALSE)$beta
  xb <- P(Z); vbt <- V(xb, Mt); vot <- V(P(Mt), Mt)
  ry <- as.integer(max(1, select_factors(dd, cfg, W, "y")[["p2"]])); rb <- as.integer(max(1, select_factors(dd, cfg, W, "b")[["p2"]]))
  fy <- sdm_panel_fe(dd, cfg, W, "y", r = ry); fb <- sdm_panel_fe(dd, cfg, W, "b", r = rb)
  by <- sdm_bootstrap(fy, dd, cfg, "y", BB, sd_); bb <- sdm_bootstrap(fb, dd, cfg, "b", BB, sd_ + 1)
  Mr <- M(par_of(fy), par_of(fb)); Mc <- M(by$par_bc, bb$par_bc); xr <- P(Mr); xc <- P(Mc)
  sey <- fy$coef$se[1]; seb <- fb$coef$se[1]
  c(ry = ry, rb = rb, rho_y = fy$rho, rho_b = fb$rho, bc_y = by$bc[[1]], bc_b = bb$bc[[1]], hess_se_y = sey, boot_se_y = by$se[[1]],
    cov_hess_y = abs(fy$rho - tr$rho) < 1.96 * sey, cov_boot_y = by$lo[[1]] <= tr$rho && tr$rho <= by$hi[[1]],
    cov_boot_b = bb$lo[[1]] <= tr$rho_b && tr$rho_b <= bb$hi[[1]], rej0_boot_y = !(by$lo[[1]] <= 0 && 0 <= by$hi[[1]]), rej0_boot_b = !(bb$lo[[1]] <= 0 && 0 <= bb$hi[[1]]),
    raw_in = V(xr, Mr) - V(xb, Mr), raw_true = V(xr, Mt) - vbt, raw_regret = vot - V(xr, Mt),
    bc_in = V(xc, Mc) - V(xb, Mc), bc_true = V(xc, Mt) - vbt, bc_regret = vot - V(xc, Mt))
}
SC <- list(no_factor_spill = list(40, TRUE, character(), 0), no_factor_null = list(40, FALSE, character(), 0), factor_null = list(40, FALSE, "lat", 0.3),
           factor_spill = list(40, TRUE, "lat", 0.3), two_factor_spill = list(40, TRUE, c("lat", "lon"), 0.3), iid_spill = list(40, TRUE, "iid", 0.3),
           n63_factor_null = list(63, FALSE, "lat", 0.3), n63_factor_spill = list(63, TRUE, "lat", 0.3))
txt <- file.path(root, "kiem_dinh/ket_qua_mc_boot.txt"); raw <- list()
cat("Residual bootstrap Monte Carlo. R =", RR, " B =", BB, " T = 10, delta = 0.2, no IR, seeds 9000+i. r = max(1, IC_p2).\n", file = txt)
for (nm in names(SC)) {
  s <- SC[[nm]]; t0 <- Sys.time(); R_ <- if (s[[1]] == 63) max(50, RR %/% 2) else RR
  L <- parallel::mclapply(seq_len(R_), function(i) tryCatch(one(9000 + i, s[[1]], s[[2]], s[[3]], s[[4]]), error = function(e) conditionMessage(e)), mc.cores = CORES, mc.preschedule = FALSE)
  bad <- !vapply(L, is.numeric, TRUE); errs <- unique(unlist(L[bad])); R <- do.call(rbind, L[!bad])
  raw[[nm]] <- data.frame(scenario = nm, R); write.csv(do.call(rbind, raw), file.path(root, "kiem_dinh/ket_qua_mc_boot_raw.csv"), row.names = FALSE)
  sink(txt, append = TRUE)
  cat(sprintf("\n== %s n=%d spill=%s factors=%d reps %d errors %d secs %.0f\n", nm, s[[1]], s[[2]], length(s[[3]]), nrow(R), sum(bad), as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  if (length(errs)) cat(" errors:", paste(errs, collapse = " | "), "\n")
  print(round(t(rbind(mean = colMeans(R), sd = apply(R, 2, sd), mcse = apply(R, 2, sd) / sqrt(nrow(R)))), 4))
  sink(); cat(nm, "done\n")
}
