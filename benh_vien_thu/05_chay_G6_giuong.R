# G6 voi giuong lam dau vao nang luc. Tham so qua bien moi truong:
#  SDMX: dau vao nang luc trong SDM (BD | GCT | GTK); DEAX: dau vao nang luc trong DEA/phan bo (BD | GCT | GTK)
#  PANEL: file panel (mac dinh panel_khoa_thang_giuong.rds; ban ghep thay the tao bang CW/OUT o 04)
#  TU: thang bat dau (cat panel), WS: danh sach W, NPL: so lan placebo, BOOT: so lan bootstrap, SWAP: hoan doi ghep (vd "K10.2:K10.5,K22.1:K22.2")
if (nzchar(Sys.getenv("G6_RLIB"))) .libPaths(c(Sys.getenv("G6_RLIB"), .libPaths()))
root <- Sys.getenv("G6_ROOT", ".")
for (f in list.files(file.path(root, "code/R"), full.names = TRUE, pattern = "\\.R$")) source(f)
options(g6.solver = "highs", warn = -1, digits = 4); suppressMessages(library(data.table))
SDMX <- Sys.getenv("SDMX", "GCT"); DEAX <- Sys.getenv("DEAX", SDMX); TU <- as.Date(Sys.getenv("TU", "2022-03-01"))
WS <- strsplit(Sys.getenv("WS", "W_bn,W_icd"), ",")[[1]]; NPL <- as.integer(Sys.getenv("NPL", "199")); BOOT <- as.integer(Sys.getenv("BOOT", "199")); SWAP <- Sys.getenv("SWAP", "")
L <- readRDS(Sys.getenv("PANEL", "panel_khoa_thang_giuong.rds"))
P <- L$P; kk <- L$khoa; n <- length(kk)
if (nzchar(SWAP)) for (s in strsplit(SWAP, ",")[[1]]) { ab <- strsplit(s, ":")[[1]]
  for (v in c("ct", "tk")) { ia <- P$ma_khoa == ab[1]; ib <- P$ma_khoa == ab[2]; va <- P[[v]][ia]; P[[v]][ia] <- P[[v]][ib]; P[[v]][ib] <- va } }
P$GCT <- P$ct * P$ngay; P$GTK <- P$tk * P$ngay
P <- P[P$thang >= TU, ]; P$year <- as.integer(factor(P$thang)); Tn <- nrow(P) / n
cat(sprintf("SDMX=%s DEAX=%s TU=%s SWAP=%s | n=%d T=%d\n", SDMX, DEAX, TU, SWAP, n, Tn))
# W giong het 02_chay_G6_khoa.R (nam dau cua panel goc 03/2022)
x <- as.data.table(readRDS(Sys.getenv("G6_CLAIMS", "data/analysis.rds")))[thang >= as.Date("2022-03-01") & thang < as.Date("2022-03-01") + 365 & ma_khoa %in% kk, .N, by = .(ma_khoa, icd3)]
M <- as.matrix(dcast(x, ma_khoa ~ icd3, value.var = "N", fill = 0)[match(kk, ma_khoa), -1]); M <- M / sqrt(rowSums(M^2)); C <- M %*% t(M); diag(C) <- 0
knn_sim <- function(C, k) { W <- matrix(0, n, n); for (i in 1:n) W[i, order(-C[i, ])[1:k]] <- C[i, order(-C[i, ])[1:k]]; W }
W_icd <- row_standardize(knn_sim(C, 5)); S <- L$S; iso <- which(rowSums(S) == 0); S2 <- S; S2[iso, ] <- knn_sim(C, 3)[iso, ]; W_bn <- row_standardize(S2)
xs <- c(SDMX, "TV", "CD"); xd <- c(DEAX, "TV", "CD")
cfg <- list(id_var = "id", time_var = "year", x_vars = xs, y_var = "Y", b_var = "B"); RV <- c(DEAX, "TV"); par_of <- function(f) list(rho = f$rho, beta = f$beta, theta = f$theta)
tw <- function(v) { m <- matrix(log(v), n); as.vector(m - rowMeans(m) - rep(colMeans(m), each = n) + mean(m)) }
cat("SD trong cua ln:", round(sapply(c("Y", "B", xs), function(v) sd(tw(P[[v]]))), 4), "\n")
last <- tail(sort(unique(P$year)), 12); D12 <- as.data.table(P)[year %in% last, lapply(.SD, sum), by = id, .SDcols = unique(c("Y", "B", "BD", "GCT", "GTK", "TV", "CD"))][order(id)]
X <- as.matrix(D12[, ..xd]); colnames(X) <- xd; y <- D12$Y; b <- D12$B; Z <- zero_spill(n, 3)
for (wn in WS) {
  W <- get(wn); cat("\n================", wn, "================\n")
  sf <- function(dep) max(1L, as.integer(select_factors(P, cfg, W, dep, rmax = as.integer(Sys.getenv("RMAX", "4")))[["p2"]]))
  ry <- sf("y"); rb <- sf("b"); cat(" r_y", ry, "r_b", rb, "\n")
  fy <- sdm_panel_fe(P, cfg, W, "y", r = ry); fb <- sdm_panel_fe(P, cfg, W, "b", r = rb)
  if (BOOT > 0) { by <- sdm_bootstrap(fy, P, cfg, "y", BOOT, 1); bb <- sdm_bootstrap(fb, P, cfg, "b", BOOT, 2); bt <- function(b_) data.frame(term = names(b_$est), est = b_$est, lo = b_$lo, hi = b_$hi, row.names = NULL)
    cat(" HTT, Y:\n"); print(bt(by)); cat(" HTT, B:\n"); print(bt(bb)) } else { cat(" Y:", round(c(rho = fy$rho, fy$beta, fy$theta), 3), "\n B:", round(c(rho = fb$rho, fb$beta, fb$theta), 3), "\n") }
  Mf <- list(y = spill_from_par(par_of(fy), W, y, X), b = spill_from_par(par_of(fb), W, b, X))
  for (dl in c(.05, .1, .2)) { pb <- plan_alloc(X, y, b, Z, Z, RV, dl); ps <- plan_alloc(X, y, b, Mf$y, Mf$b, RV, dl); i <- posi_interval(X, y, b, Mf$y, Mf$b, RV, dl, FALSE, ps$xh, pb$xh, pb$beta, 20, 7)
    cat(sprintf(" delta %.2f: blind %.4f spatial %.4f PoSI %.4f [%.4f, >=%.4f]\n", dl, pb$beta, ps$beta, i[["posi_point"]], i[["posi_lo"]], i[["posi_hi_inner"]])) }
  xb <- plan_alloc(X, y, b, Z, Z, RV, .1)$xh; xsp <- plan_alloc(X, y, b, Mf$y, Mf$b, RV, .1)$xh; obs <- eval_plan(X, y, b, Mf$y, Mf$b, xsp)$beta - eval_plan(X, y, b, Mf$y, Mf$b, xb)$beta
  dG <- xsp[, 1] / X[, 1] - 1; cat(sprintf(" Ke hoach spatial (delta 0,1): %d khoa tang %s >1%%, %d khoa giam; trung vi |doi| %.1f%%\n", sum(dG > .01), DEAX, sum(dG < -.01), 100 * median(abs(dG))))
  if (NPL > 0) { pl <- (parallel::mclapply(1:NPL, function(s) tryCatch({ set.seed(s); p <- sample(n); Wp <- W[p, p]; a <- sdm_panel_fe(P, cfg, Wp, "y", r = ry, hessian = FALSE); a2 <- sdm_panel_fe(P, cfg, Wp, "b", r = rb, hessian = FALSE)
      M_ <- list(y = spill_from_par(par_of(a), Wp, y, X), b = spill_from_par(par_of(a2), Wp, b, X)); x_ <- plan_alloc(X, y, b, M_$y, M_$b, RV, .1)$xh; c(a$rho, a2$rho, eval_plan(X, y, b, M_$y, M_$b, x_)$beta - eval_plan(X, y, b, M_$y, M_$b, xb)$beta) }, error = function(e) rep(NA_real_, 3)), mc.cores = 10)); pl <- matrix(as.numeric(unlist(lapply(pl, function(r) if (is.numeric(r) && length(r) == 3) r else rep(NA_real_, 3)))), ncol = 3, byrow = TRUE); nf <- sum(is.na(pl[, 3])); pl <- pl[!is.na(pl[, 3]), , drop = FALSE]; cat(" Placebo loi (bo qua):", nf, "\n")
    cat(sprintf(" Placebo W (%d): rho_y %.3f p %.3f | rho_b %.3f p %.3f | PoSI %.4f, placebo tb %.4f p95 %.4f, p %.3f\n", NPL, fy$rho, mean(abs(pl[, 1]) >= abs(fy$rho)), fb$rho, mean(abs(pl[, 2]) >= abs(fb$rho)), obs, mean(pl[, 3]), quantile(pl[, 3], .95), mean(pl[, 3] >= obs))) } else cat(sprintf(" PoSI (delta 0,1) %.4f\n", obs))
  yrs <- sort(unique(P$year)); h <- floor(length(yrs) / 2); A_ <- yrs[1:h]; B_ <- yrs[(h + 1):length(yrs)]; fit <- function(s, dep, r_) sdm_panel_fe(P[P$year %in% s, ], cfg, W, dep, r = r_, hessian = FALSE)
  cf <- tryCatch({
  fA <- list(y = fit(A_, "y", ry), b = fit(A_, "b", rb)); fB <- list(y = fit(B_, "y", ry), b = fit(B_, "b", rb))
  MA <- list(y = spill_from_par(par_of(fA$y), W, y, X), b = spill_from_par(par_of(fA$b), W, b, X)); MB <- list(y = spill_from_par(par_of(fB$y), W, y, X), b = spill_from_par(par_of(fB$b), W, b, X))
  xA <- plan_alloc(X, y, b, MA$y, MA$b, RV, .1)$xh; xB <- plan_alloc(X, y, b, MB$y, MB$b, RV, .1)$xh; V <- function(x_, m) eval_plan(X, y, b, m$y, m$b, x_)$beta
  cat(sprintf(" Cross-fit (%d/%d thang): rho_y %.3f / %.3f; rho_b %.3f / %.3f; PoSI A tren B %.4f, B tren A %.4f\n", length(A_), length(B_), fA$y$rho, fB$y$rho, fA$b$rho, fB$b$rho, V(xA, MB) - V(xb, MB), V(xB, MA) - V(xb, MA)))
  }, error = function(e) cat(" Cross-fit: KHONG uoc luong duoc (", conditionMessage(e), ")\n"))
}
e0 <- ddf_dea(X, y, b); cat("\nDDF 12 thang cuoi (dau vao", paste(xd, collapse = ","), "): trung binh", round(mean(e0), 3), "; ty le tren bien", round(mean(e0 < 1e-6), 3), "\n")
