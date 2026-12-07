# Monte Carlo cho phep thu placebo W (quy trinh dung o ung dung): kich thuoc va luc.
# Moi lan lap: uoc luong SDM (FE hoac hieu ung tuong tac r = max(1, IC_p2)), PoSI trong mau o delta = 0,1,
# so voi NP lan hoan vi W (uoc luong lai voi W hoan vi, lap ke hoach va danh gia duoi mo hinh hoan vi); p = ty le placebo >= quan sat.
# Usage: G6_RLIB=<lib> Rscript kiem_dinh/mc_placebo.R [R] [NP] [cores]
if (nzchar(Sys.getenv("G6_RLIB"))) .libPaths(c(Sys.getenv("G6_RLIB"), .libPaths()))
root <- Sys.getenv("G6_ROOT", ".")
for (f in list.files(file.path(root, "code/R"), full.names = TRUE, pattern = "\\.R$")) source(f)
options(g6.solver = "highs", warn = -1)
a <- commandArgs(TRUE); RR <- as.integer(a[1]); NP <- as.integer(a[2]); CORES <- as.integer(a[3]); DL <- 0.1
cfg <- list(id_var = "id", time_var = "year", x_vars = c("K", "L", "E"), y_var = "Y", b_var = "CO2")
RV <- c("K", "E"); par_of <- function(f) list(rho = f$rho, beta = f$beta, theta = f$theta)
gen <- function(sd_, n, spill, factors, a) {   # giong het mc_factor.R
  sm <- if (spill) simulate_panel(n = n, Tn = 10, seed = sd_)
        else simulate_panel(n = n, Tn = 10, seed = sd_, rho = 0, theta = c(K = 0, L = 0, E = 0), rho_b = 0, theta_b = c(K = 0, L = 0, E = 0))
  dd <- sm$data; dd <- dd[order(dd$year, dd$id), ]; t_ <- sm$truth; first <- dd[dd$year == 2011, ]
  for (i in seq_along(factors)) { set.seed(sd_ + 1e5 + i)
    l <- switch(factors[i], lat = as.numeric(scale(first$lat)), lon = as.numeric(scale(first$lon)), iid = rnorm(n))
    sh <- rep(l, 10) * rep(rnorm(10), each = n) * a
    dd$K <- dd$K * exp(sh); dd$E <- dd$E * exp(sh)
    dd$Y <- dd$Y * exp((t_$beta["K"] + t_$beta["E"]) * sh + sh); dd$CO2 <- dd$CO2 * exp((t_$beta_b["K"] + t_$beta_b["E"]) * sh + sh) }
  list(d = dd, W = sm$W)
}
one <- function(sd_, n, spill, factors, a, est) {
  g <- gen(sd_, n, spill, factors, a); dd <- g$d; W <- g$W
  dt_ <- dd[dd$year == 2020, ]; X <- as.matrix(dt_[, cfg$x_vars]); y <- dt_$Y; b <- dt_$CO2; Z <- zero_spill(n, 3)
  if (est == "FE") { ry <- 0L; rb <- 0L } else { ry <- max(1L, as.integer(select_factors(dd, cfg, W, "y")[["p2"]])); rb <- max(1L, as.integer(select_factors(dd, cfg, W, "b")[["p2"]])) }
  xb <- plan_alloc(X, y, b, Z, Z, RV, DL, allow_infeasible = TRUE)$xh
  posi <- function(Wm) { fy <- sdm_panel_fe(dd, cfg, Wm, "y", r = ry, hessian = FALSE); fb <- sdm_panel_fe(dd, cfg, Wm, "b", r = rb, hessian = FALSE)
    M_ <- list(y = spill_from_par(par_of(fy), Wm, y, X), b = spill_from_par(par_of(fb), Wm, b, X)); xs <- plan_alloc(X, y, b, M_$y, M_$b, RV, DL, allow_infeasible = TRUE)$xh
    eval_plan(X, y, b, M_$y, M_$b, xs)$beta - eval_plan(X, y, b, M_$y, M_$b, xb)$beta }
  obs <- posi(W); set.seed(sd_ + 7e5)
  pl <- vapply(seq_len(NP), function(s) { p <- sample(n); tryCatch(posi(W[p, p]), error = function(e) NA_real_) }, 0)
  c(obs = obs, p = mean(pl >= obs, na.rm = TRUE), fail = sum(is.na(pl)))
}
SC <- list(khong_lan_toa_FE = list(40, FALSE, character(), 0, "FE"), khong_lan_toa_HTT = list(40, FALSE, character(), 0, "HTT"),
           yeu_to_chung_FE = list(40, FALSE, "lat", 0.3, "FE"), yeu_to_chung_HTT = list(40, FALSE, "lat", 0.3, "HTT"),
           lan_toa_HTT = list(40, TRUE, character(), 0, "HTT"), lan_toa_yeu_to_HTT = list(40, TRUE, "lat", 0.3, "HTT"))
txt <- file.path(root, "kiem_dinh/ket_qua_mc_placebo.txt")
cat(sprintf("Monte Carlo phep thu placebo W. n = 40, T = 10, delta = %.2f, khong IR, %d lan hoan vi moi lan lap, seed 9000+i.\n", DL, NP), file = txt)
raw <- list()
for (nm in names(SC)) { s <- SC[[nm]]; t0 <- Sys.time()
  L <- parallel::mclapply(seq_len(RR), function(i) tryCatch(one(9000 + i, s[[1]], s[[2]], s[[3]], s[[4]], s[[5]]), error = function(e) conditionMessage(e)), mc.cores = CORES, mc.preschedule = FALSE)
  bad <- !vapply(L, is.numeric, TRUE); R <- do.call(rbind, L[!bad]); raw[[nm]] <- data.frame(kich_ban = nm, R)
  write.csv(do.call(rbind, raw), file.path(root, "kiem_dinh/ket_qua_mc_placebo_raw.csv"), row.names = FALSE)
  se <- function(q) sqrt(q * (1 - q) / nrow(R))
  cat(sprintf("== %-20s lap %d loi %d | PoSI mau tb %.4f | bac bo 10%%: %.3f (se %.3f) | 5%%: %.3f (se %.3f) | placebo loi tb %.1f | %.0f s\n", nm, nrow(R), sum(bad),
      mean(R[, "obs"]), mean(R[, "p"] <= .10), se(mean(R[, "p"] <= .10)), mean(R[, "p"] <= .05), se(mean(R[, "p"] <= .05)), mean(R[, "fail"]), as.numeric(difftime(Sys.time(), t0, units = "secs"))), file = txt, append = TRUE)
}
