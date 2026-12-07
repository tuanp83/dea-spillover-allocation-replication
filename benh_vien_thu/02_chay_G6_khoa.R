# G6 tren panel khoa x thang BV108 (03/2022-08/2025). Chi ghi vao thu muc nay.
if (nzchar(Sys.getenv("G6_RLIB"))) .libPaths(c(Sys.getenv("G6_RLIB"), .libPaths()))
root <- Sys.getenv("G6_ROOT", ".")
for (f in list.files(file.path(root, "code/R"), full.names = TRUE, pattern = "\\.R$")) source(f)
options(g6.solver = "highs", warn = -1, digits = 4); suppressMessages(library(data.table))
L <- readRDS("panel_khoa_thang.rds"); P <- L$P; kk <- L$khoa; n <- length(kk); Tn <- nrow(P) / n
# W theo co cau benh (ICD3) nam dau: tuong dong cosin, giu 5 lang gieng gan nhat
x <- as.data.table(readRDS(Sys.getenv("G6_CLAIMS", "data/analysis.rds")))[thang >= min(P$thang) & thang < min(P$thang) + 365 & ma_khoa %in% kk, .N, by = .(ma_khoa, icd3)]
M <- as.matrix(dcast(x, ma_khoa ~ icd3, value.var = "N", fill = 0)[match(kk, ma_khoa), -1]); M <- M / sqrt(rowSums(M^2)); C <- M %*% t(M); diag(C) <- 0
knn_sim <- function(C, k) { W <- matrix(0, n, n); for (i in 1:n) W[i, order(-C[i, ])[1:k]] <- C[i, order(-C[i, ])[1:k]]; W }
W_icd <- row_standardize(knn_sim(C, 5))
S <- L$S; iso <- which(rowSums(S) == 0); S2 <- S; S2[iso, ] <- knn_sim(C, 3)[iso, ]; W_bn <- row_standardize(S2)
cat(sprintf("n = %d khoa, T = %d thang; khoa co lap trong W benh nhan chung: %d (noi theo co cau ICD)\n", n, Tn, length(iso)))
cfg <- list(id_var = "id", time_var = "year", x_vars = c("BD", "TV", "CD"), y_var = "Y", b_var = "B"); RV <- c("BD", "TV"); par_of <- function(f) list(rho = f$rho, beta = f$beta, theta = f$theta)
tw <- function(v) { m <- matrix(log(v), n); as.vector(m - rowMeans(m) - rep(colMeans(m), each = n) + mean(m)) }
cat("\nSD trong cua ln:", round(sapply(c("Y", "B", "BD", "TV", "CD"), function(v) sd(tw(P[[v]]))), 3), "\nTuong quan trong:\n"); print(round(cor(sapply(c("Y", "B", "BD", "TV", "CD", "n_dot"), function(v) tw(P[[v]]))), 3))
last <- tail(sort(unique(P$year)), 12); D12 <- as.data.table(P)[year %in% last, .(Y = sum(Y), B = sum(B), BD = sum(BD), TV = sum(TV), CD = sum(CD), XAU = sum(XAU), n_dot = sum(n_dot)), by = id][order(id)]
X <- as.matrix(D12[, .(BD, TV, CD)]); colnames(X) <- cfg$x_vars; y <- D12$Y; b <- D12$B; Z <- zero_spill(n, 3)
for (wn in c("W_bn", "W_icd")) {
  W <- get(wn); cat("\n================", wn, "================\n")
  sf <- function(dep) { s <- select_factors(P, cfg, W, dep, rmax = 4L); max(1L, as.integer(s[["p2"]])) }
  ry <- sf("y"); rb <- sf("b"); cat(" IC chon r: Y", select_factors(P, cfg, W, "y", 4L), "| B", select_factors(P, cfg, W, "b", 4L), "-> r_y", ry, "r_b", rb, "\n")
  f0y <- sdm_panel_fe(P, cfg, W, "y"); f0b <- sdm_panel_fe(P, cfg, W, "b"); fy <- sdm_panel_fe(P, cfg, W, "y", r = ry); fb <- sdm_panel_fe(P, cfg, W, "b", r = rb)
  by <- sdm_bootstrap(fy, P, cfg, "y", 199, 1); bb <- sdm_bootstrap(fb, P, cfg, "b", 199, 2); bt <- function(b_) data.frame(term = names(b_$est), est = b_$est, bc = b_$bc, lo = b_$lo, hi = b_$hi, row.names = NULL)
  cat(sprintf(" FE: rho_y %.3f (se %.3f), rho_b %.3f\n", f0y$rho, f0y$coef$se[1], f0b$rho)); cat(" HTT, Y:\n"); print(bt(by)); cat(" HTT, B (tu tra):\n"); print(bt(bb))
  Mf <- list(y = spill_from_par(par_of(fy), W, y, X), b = spill_from_par(par_of(fb), W, b, X))
  for (dl in c(.05, .1, .2)) { pb <- plan_alloc(X, y, b, Z, Z, RV, dl); ps <- plan_alloc(X, y, b, Mf$y, Mf$b, RV, dl); i <- posi_interval(X, y, b, Mf$y, Mf$b, RV, dl, FALSE, ps$xh, pb$xh, pb$beta, 20, 7)
    cat(sprintf(" delta %.2f: blind %.4f spatial %.4f PoSI %.4f [%.4f, >=%.4f]; dBD tong %.1f%%, dTV tong %.1f%%\n", dl, pb$beta, ps$beta, i[["posi_point"]], i[["posi_lo"]], i[["posi_hi_inner"]], 100 * (sum(ps$xh[, 1]) / sum(X[, 1]) - 1), 100 * (sum(ps$xh[, 2]) / sum(X[, 2]) - 1))) }
  xb <- plan_alloc(X, y, b, Z, Z, RV, .1)$xh; xs <- plan_alloc(X, y, b, Mf$y, Mf$b, RV, .1)$xh; obs <- eval_plan(X, y, b, Mf$y, Mf$b, xs)$beta - eval_plan(X, y, b, Mf$y, Mf$b, xb)$beta
  pl <- do.call(rbind, parallel::mclapply(1:199, function(s) { set.seed(s); p <- sample(n); Wp <- W[p, p]; a <- sdm_panel_fe(P, cfg, Wp, "y", r = ry, hessian = FALSE); a2 <- sdm_panel_fe(P, cfg, Wp, "b", r = rb, hessian = FALSE)
    M_ <- list(y = spill_from_par(par_of(a), Wp, y, X), b = spill_from_par(par_of(a2), Wp, b, X)); x_ <- plan_alloc(X, y, b, M_$y, M_$b, RV, .1)$xh; c(a$rho, a2$rho, eval_plan(X, y, b, M_$y, M_$b, x_)$beta - eval_plan(X, y, b, M_$y, M_$b, xb)$beta) }, mc.cores = 10))
  cat(sprintf(" Placebo W (199): rho_y %.3f p %.3f | rho_b %.3f p %.3f | PoSI %.4f, placebo tb %.4f p95 %.4f, p %.3f\n", fy$rho, mean(abs(pl[, 1]) >= abs(fy$rho)), fb$rho, mean(abs(pl[, 2]) >= abs(fb$rho)), obs, mean(pl[, 3]), quantile(pl[, 3], .95), mean(pl[, 3] >= obs)))
  A_ <- sort(unique(P$year))[1:21]; B_ <- sort(unique(P$year))[22:42]; fit <- function(s, dep, r_) sdm_panel_fe(P[P$year %in% s, ], cfg, W, dep, r = r_, hessian = FALSE)
  MA <- list(y = spill_from_par(par_of(fit(A_, "y", ry)), W, y, X), b = spill_from_par(par_of(fit(A_, "b", rb)), W, b, X)); MB <- list(y = spill_from_par(par_of(fit(B_, "y", ry)), W, y, X), b = spill_from_par(par_of(fit(B_, "b", rb)), W, b, X))
  xA <- plan_alloc(X, y, b, MA$y, MA$b, RV, .1)$xh; xB <- plan_alloc(X, y, b, MB$y, MB$b, RV, .1)$xh; V <- function(x_, m) eval_plan(X, y, b, m$y, m$b, x_)$beta
  cat(sprintf(" Cross-fit (21 thang moi nua): rho_y %.3f / %.3f; rho_b %.3f / %.3f; PoSI A tren B %.4f, B tren A %.4f\n", fit(A_, "y", ry)$rho, fit(B_, "y", ry)$rho, fit(A_, "b", rb)$rho, fit(B_, "b", rb)$rho, V(xA, MB) - V(xb, MB), V(xB, MA) - V(xb, MA)))
}
e0 <- ddf_dea(X, y, b); cat("\nDDF 12 thang cuoi: trung binh", round(mean(e0), 3), "; ty le tren bien", round(mean(e0 < 1e-6), 3), "\n")
cat("Ket cuc lam sang (tu vong, nang hon, chuyen vien) 12 thang cuoi: ty le", round(sum(D12$XAU) / sum(D12$n_dot), 4), "\n")
