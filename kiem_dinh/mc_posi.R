# (1) sufficient-statistic test (2) Monte Carlo of in-sample vs true PoSI. No project writes.
proj <- paste0(Sys.getenv("G6_ROOT", "."), "/code")
SP <- paste0(Sys.getenv("G6_ROOT", "."), "/kiem_dinh")
.libPaths(c(file.path(SP, "rlib"), .libPaths()))
for (f in list.files(file.path(proj, "R"), full.names = TRUE, pattern = "\\.R$")) source(f)
options(g6.solver = "highs", warn = -1)
cfg <- list(id_var = "id", time_var = "year", x_vars = c("K", "L", "E"), y_var = "Y", b_var = "CO2")
RVn <- c("K", "E")
CA <- function(My, Mb, X0, y0, b0, ir = TRUE, fix = NULL, dl = 0.2) centralized_alloc(X0, y0, b0, My, Mb, RVn, dl, ir, fix)
par_of <- function(f) list(rho = f$rho, beta = f$beta, theta = f$theta)

sim <- simulate_panel(n = 40, Tn = 10, seed = 2026); d <- sim$data; d <- d[order(d$year, d$id), ]; W <- sim$W
dt <- d[d$year == 2020, ]; X0 <- as.matrix(dt[, cfg$x_vars]); y0 <- dt$Y; b0 <- dt$CO2
fy <- sdm_panel_fe(d, cfg, W, "y"); fb <- sdm_panel_fe(d, cfg, W, "b")
My <- spill_from_par(par_of(fy), W, y0, X0); Mb <- spill_from_par(par_of(fb), W, b0, X0)

cat("[1] Sufficient statistic: replace each spillover matrix by one with identical column sums, all mass on one recipient row\n")
conc <- function(M, seed) { set.seed(seed); n <- nrow(M); N <- matrix(0, n, n)
  for (s in 1:n) { r <- sample(setdiff(1:n, s), 1); N[r, s] <- sum(M[, s]) }; N }
My2 <- lapply(My, conc, seed = 1); Mb2 <- lapply(Mb, conc, seed = 2)
Z <- zero_spill(40, 3); xb <- CA(Z, Z, X0, y0, b0)$xh
cat(sprintf(" Fixed blind plan, IR off : original %.8f | concentrated %.8f\n", CA(My, Mb, X0, y0, b0, FALSE, xb)$beta, CA(My2, Mb2, X0, y0, b0, FALSE, xb)$beta))
cat(sprintf(" Free plan, IR off        : original %.8f | concentrated %.8f\n", CA(My, Mb, X0, y0, b0, FALSE)$beta, CA(My2, Mb2, X0, y0, b0, FALSE)$beta))
cat(sprintf(" Free plan, IR on         : original %.8f | concentrated %s\n", CA(My, Mb, X0, y0, b0, TRUE)$beta, format(CA(My2, Mb2, X0, y0, b0, TRUE)$beta)))

cat("\n[2] Why is the used-input model NA at delta=0? Check the catch-up equality LP status directly\n")
s_ <- tryCatch({ o <- solve_lp; solve_lp <<- function(...) { r <- o(...); r }; 1 }, error = function(e) 0)

cat("\n[3] Monte Carlo\n")
one <- function(sd_) {
  sm <- simulate_panel(n = 40, Tn = 10, seed = sd_); dd <- sm$data; dd <- dd[order(dd$year, dd$id), ]; W_ <- sm$W
  dt_ <- dd[dd$year == 2020, ]; X <- as.matrix(dt_[, cfg$x_vars]); y <- dt_$Y; b <- dt_$CO2
  fit <- function(yrs, dep) par_of(sdm_panel_fe(dd[dd$year %in% yrs, ], cfg, W_, dep))
  M <- function(py, pb) list(y = spill_from_par(py, W_, y, X), b = spill_from_par(pb, W_, b, X))
  tr <- sm$truth
  Mt <- M(list(rho = tr$rho, beta = tr$beta, theta = tr$theta), list(rho = tr$rho_b, beta = tr$beta_b, theta = tr$theta_b))
  Mf <- M(fit(2011:2020, "y"), fit(2011:2020, "b"))
  MA <- M(fit(2011:2015, "y"), fit(2011:2015, "b")); MB <- M(fit(2016:2020, "y"), fit(2016:2020, "b"))
  Z_ <- zero_spill(40, 3)
  xb <- CA(Z_, Z_, X, y, b)$xh
  xf <- CA(Mf$y, Mf$b, X, y, b)$xh; xA <- CA(MA$y, MA$b, X, y, b)$xh; xB <- CA(MB$y, MB$b, X, y, b)$xh; xo <- CA(Mt$y, Mt$b, X, y, b)$xh
  V <- function(x, m) CA(m$y, m$b, X, y, b, FALSE, x)$beta
  c(in_full = V(xf, Mf) - V(xb, Mf), true_full = V(xf, Mt) - V(xb, Mt), oracle = V(xo, Mt) - V(xb, Mt),
    cf_AB = V(xA, MB) - V(xb, MB), cf_BA = V(xB, MA) - V(xb, MA),
    true_A = V(xA, Mt) - V(xb, Mt), true_B = V(xB, Mt) - V(xb, Mt),
    surp_s = V(xf, Mf) - V(xf, Mt), surp_b = V(xb, Mf) - V(xb, Mt), rho = fit(2011:2020, "y")$rho)
}
t0 <- Sys.time(); R <- list(); i <- 0
while (i < 200 && as.numeric(difftime(Sys.time(), t0, units = "secs")) < 480) { i <- i + 1; r <- tryCatch(one(8000 + i), error = function(e) rep(NA_real_, 10)); R[[i]] <- r }
R <- do.call(rbind, R); colnames(R) <- c("in_full","true_full","oracle","cf_AB","cf_BA","true_A","true_B","surp_s","surp_b","rho")
cat(" reps", nrow(R), " failed", sum(!complete.cases(R)), " secs", round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), "\n")
R <- R[complete.cases(R), ]
print(round(rbind(mean = colMeans(R), mcse = apply(R, 2, sd) / sqrt(nrow(R)), sd = apply(R, 2, sd), share_gt0 = colMeans(R > 0)), 4))
cat(" cor(in_full, true_full) =", round(cor(R[, "in_full"], R[, "true_full"]), 3), "\n")
cat(" cor(mean cross-fit, mean true_A/B) =", round(cor((R[, "cf_AB"] + R[, "cf_BA"]) / 2, (R[, "true_A"] + R[, "true_B"]) / 2), 3), "\n")
