# Is the gap between true PoSI 0.0118 and 0.020 caused by the IR mode or by the blind vertex?
# Same seeds as theory_tests T3 (8000+i), IR off throughout unless stated. Output: ket_qua_mc_vertex.txt
if (nzchar(Sys.getenv("G6_RLIB"))) .libPaths(c(Sys.getenv("G6_RLIB"), .libPaths()))
root <- Sys.getenv("G6_ROOT", ".")
for (f in list.files(file.path(root, "code/R"), full.names = TRUE, pattern = "\\.R$")) source(f)
options(g6.solver = "highs", warn = -1)
cfg <- list(id_var = "id", time_var = "year", x_vars = c("K", "L", "E"), y_var = "Y", b_var = "CO2"); RV <- c("K", "E")
par_of <- function(f) list(rho = f$rho, beta = f$beta, theta = f$theta)
one <- function(sd_) {
  sm <- simulate_panel(n = 40, Tn = 10, seed = sd_); dd <- sm$data; dd <- dd[order(dd$year, dd$id), ]; W_ <- sm$W
  dt_ <- dd[dd$year == 2020, ]; X <- as.matrix(dt_[, cfg$x_vars]); y <- dt_$Y; b <- dt_$CO2; tr <- sm$truth
  S <- function(py, pb) list(y = spill_from_par(py, W_, y, X), b = spill_from_par(pb, W_, b, X))
  Mf <- S(par_of(sdm_panel_fe(dd, cfg, W_, "y")), par_of(sdm_panel_fe(dd, cfg, W_, "b")))
  Mt <- S(list(rho = tr$rho, beta = tr$beta, theta = tr$theta), list(rho = tr$rho_b, beta = tr$beta_b, theta = tr$theta_b))
  Z <- zero_spill(40, 3)
  CA <- function(a, b_, ir, tb) centralized_alloc(X, y, b, a, b_, RV, 0.2, ir, NULL, tiebreak = tb)$xh
  V <- function(x, ir = FALSE) eval_plan(X, y, b, Mt$y, Mt$b, x, ir)$beta
  xs <- CA(Mf$y, Mf$b, FALSE, TRUE); xs_nt <- CA(Mf$y, Mf$b, FALSE, FALSE)
  xb_t <- CA(Z, Z, FALSE, TRUE); xb_n <- CA(Z, Z, FALSE, FALSE)
  xsI <- CA(Mf$y, Mf$b, TRUE, TRUE); xbI <- CA(Z, Z, TRUE, TRUE)
  c(noIR_tiebreak = V(xs) - V(xb_t), noIR_solver_vertex = V(xs_nt) - V(xb_n), noIR_blind_vertex_only = V(xs) - V(xb_n),
    mixed_tiebreak = V(xsI) - V(xbI))
}
R <- do.call(rbind, parallel::mclapply(8000 + 1:200, one, mc.cores = 10, mc.preschedule = FALSE))
print(round(rbind(mean = colMeans(R), mcse = apply(R, 2, sd) / sqrt(nrow(R))), 4)); cat("reps", nrow(R), "\n")
