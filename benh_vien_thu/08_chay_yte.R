# Phan tich ban huong y te (ke hoach chot truoc: KE_HOACH_YTE_20261207.md). Tham so qua bien moi truong:
#  TAG (ten file ket qua), YV (Y_pre | Y_raw | Y_cur), WN (W_flow | W_flow_t | W_bn0 | W_bn | W_icd),
#  SDMX (BD), DEAX (GCT | BD), RVX (danh sach dau vao phan bo lai, mac dinh = DEAX), DELTA (0.10),
#  LOCK (nhom khoa khoa cung, ngan cach dau phay; mac dinh "Hoi suc"), PEER (1 = tham chieu DEA trong nhom),
#  TU, DEN (cat thang), NPL (so hoan vi), BOOT, RMAX
if (nzchar(Sys.getenv("G6_RLIB"))) .libPaths(c(Sys.getenv("G6_RLIB"), .libPaths()))
root <- Sys.getenv("G6_ROOT", ".")
for (f in list.files(file.path(root, "code/R"), full.names = TRUE, pattern = "\\.R$")) source(f)
options(g6.solver = "highs", warn = -1, digits = 4); suppressMessages(library(data.table))
ev <- function(k, d) Sys.getenv(k, d)
TAG <- ev("TAG", "S0"); YV <- ev("YV", "Y_pre"); WN <- ev("WN", "W_flow"); SDMX <- ev("SDMX", "BD"); DEAX <- ev("DEAX", "GCT")
RV <- strsplit(ev("RVX", DEAX), ",")[[1]]; DL <- as.numeric(ev("DELTA", "0.10")); LOCK <- strsplit(ev("LOCK", "Hoi suc"), ",")[[1]]
PEER <- ev("PEER", "0") == "1"; STAFF <- ev("STAFF", "1") == "1"; TU <- as.Date(ev("TU", "2022-03-01")); DEN <- as.Date(ev("DEN", "2025-08-01"))
NPL <- as.integer(ev("NPL", "199")); BOOT <- as.integer(ev("BOOT", "199")); RMAX <- as.integer(ev("RMAX", "4"))
L <- readRDS(file.path(root, "benh_vien_thu/panel_yte.rds")); kk <- L$khoa; n <- length(kk); nhom <- L$nhom
P <- L$P; P <- P[P$thang >= TU & P$thang <= DEN, ]; P <- P[order(P$thang, P$id), ]; P$year <- as.integer(factor(P$thang)); Tn <- nrow(P) / n; P$Y <- P[[YV]]
W <- L$W[[WN]]
lock <- nhom %in% LOCK; pe <- if (PEER) outer(nhom, nhom, "==") else matrix(TRUE, n, n)
if (STAFF) { z0 <- which(L$khong_nhan_luc); pe[, z0] <- FALSE; pe[cbind(z0, z0)] <- TRUE }   # khoa khong co nhan luc rieng: khong lam tham chieu
options(g6.lock = lock, g6.peer = if (PEER || STAFF) pe else NULL)
out <- file.path(root, sprintf("benh_vien_thu/ket_qua_yte/%s.txt", TAG)); sink(out, split = TRUE)
cat(sprintf("nhan luc trong DEA: %s | ", STAFF)); cat(sprintf("%s | Y=%s W=%s SDM x=%s DEA x=%s phan bo lai=%s delta=%.2f khoa cung=%s (%d khoa) tham chieu trong nhom=%s | %s..%s n=%d T=%d\n",
  TAG, YV, WN, SDMX, DEAX, paste(RV, collapse = ","), DL, paste(LOCK, collapse = ","), sum(lock), PEER, TU, DEN, n, Tn))
xs <- c(SDMX, "TV", "CD"); xd <- if (STAFF) c(DEAX, "BSI", "DDU", "TV", "CD") else c(DEAX, "TV", "CD"); map <- c(DEAX, "TV", "CD")
cfg <- list(id_var = "id", time_var = "year", x_vars = xs, y_var = "Y", b_var = "B"); par_of <- function(f) list(rho = f$rho, beta = f$beta, theta = f$theta)
last <- tail(sort(unique(P$year)), 12); D12 <- as.data.table(P)[year %in% last, lapply(.SD, sum), by = id, .SDcols = unique(c("Y", "Y_raw", "B", "BD", "GCT", "BSI", "DDU", "TV", "CD"))][order(id)]
X <- as.matrix(D12[, ..xd]); colnames(X) <- xd; y <- D12$Y; b <- D12$B; Z <- zero_spill(n, ncol(X))
# lan toa uoc luong theo dau vao SDM (xs) gan vao cot DEA tuong ung (map); nhan luc khong co lan toa
spill_from_par <- function(par, Wm, z, X) { S <- impact_mats(par$rho, par$beta, par$theta, Wm); M <- zero_spill(nrow(X), ncol(X))
  for (j in seq_along(map)) { k <- match(map[j], colnames(X)); Mk <- S[[j]] * outer(z, 1 / X[, k]); diag(Mk) <- 0; M[[k]] <- Mk }; M }
sf <- function(dep) max(1L, as.integer(select_factors(P, cfg, W, dep, rmax = RMAX)[["p2"]]))
ry <- sf("y"); rb <- sf("b"); cat("r_y", ry, "r_b", rb, "\n")
fy <- sdm_panel_fe(P, cfg, W, "y", r = ry); fb <- sdm_panel_fe(P, cfg, W, "b", r = rb)
if (BOOT > 0) { by <- sdm_bootstrap(fy, P, cfg, "y", BOOT, 1); bb <- sdm_bootstrap(fb, P, cfg, "b", BOOT, 2); bt <- function(b_) data.frame(term = names(b_$est), est = b_$est, lo = b_$lo, hi = b_$hi, row.names = NULL)
  cat("HTT, y:\n"); print(bt(by)); cat("HTT, b:\n"); print(bt(bb)) } else cat(" y:", round(c(rho = fy$rho, fy$beta, fy$theta), 3), "\n b:", round(c(rho = fb$rho, fb$beta, fb$theta), 3), "\n")
Mf <- list(y = spill_from_par(par_of(fy), W, y, X), b = spill_from_par(par_of(fb), W, b, X))
# gia tri xa hoi cua giuong: tong cot cua lan toa (dong gop cua khoa s cho cac khoa khac), theo don vi y
psi <- colSums(Mf$y[[1]]) * X[, 1] / sum(y)
for (dl in unique(c(DL, .05, .2))) { pb <- plan_alloc(X, y, b, Z, Z, RV, dl); ps <- plan_alloc(X, y, b, Mf$y, Mf$b, RV, dl); i <- posi_interval(X, y, b, Mf$y, Mf$b, RV, dl, FALSE, ps$xh, pb$xh, pb$beta, 20, 7)
  cat(sprintf("delta %.2f: khong lan toa %.4f co lan toa %.4f PoSI %.4f [%.4f, >=%.4f]\n", dl, pb$beta, ps$beta, i[["posi_point"]], i[["posi_lo"]], i[["posi_hi_inner"]])) }
xb <- plan_alloc(X, y, b, Z, Z, RV, DL)$xh; xsp <- plan_alloc(X, y, b, Mf$y, Mf$b, RV, DL)$xh
vb <- eval_plan(X, y, b, Mf$y, Mf$b, xb)$beta; vs <- eval_plan(X, y, b, Mf$y, Mf$b, xsp)$beta; obs <- vs - vb
v0 <- eval_plan(X, y, b, Z, Z, xb)$beta
cat(sprintf("\nQuy doi (nam ke hoach = 12 thang cuoi, delta %.2f): tong y %.0f (%.0f dot khoi/do), tong b %.1f ty dong\n", DL, sum(y), sum(D12$Y_raw), sum(b) / 1e9))
cat(sprintf(" Ke hoach khong lan toa: beta %.4f ~ +%.0f dot khoi/do/nam va -%.1f ty dong tu tra/nam\n", v0, v0 * sum(D12$Y_raw), v0 * sum(b) / 1e9))
cat(sprintf(" PoSI %.4f ~ %.0f dot khoi/do/nam va %.2f ty dong tu tra/nam\n", obs, obs * sum(D12$Y_raw), obs * sum(b) / 1e9))
g <- data.table(nhom = nhom, x0 = X[, 1], xb = xb[, 1], xs = xsp[, 1], psi = psi)[, .(khoa = .N, giuong_nam = round(sum(x0) / 365), doi_khong_lt_pct = round(100 * (sum(xb) / sum(x0) - 1), 2), doi_co_lt_pct = round(100 * (sum(xs) / sum(x0) - 1), 2),
  giuong_doi_khong_lt = round((sum(xb) - sum(x0)) / 365, 1), giuong_doi_co_lt = round((sum(xs) - sum(x0)) / 365, 1), psi_tb = signif(mean(psi), 3)), by = nhom][order(nhom)]
cat("\nPhan bo theo nhom khoa (", DEAX, "quy ve giuong = tong/365):\n"); print(g)
dG <- xsp[, 1] / X[, 1] - 1; cat(sprintf("Ke hoach co lan toa: %d khoa tang >1%%, %d khoa giam >1%%; tuong quan hang (thay doi giuong co-khong lan toa, psi): %.3f\n", sum(dG > .01), sum(dG < -.01), cor(xsp[, 1] - xb[, 1], psi, method = "spearman")))
# kich ban IR
pbI <- plan_alloc(X, y, b, Z, Z, RV, DL, ir = TRUE, allow_infeasible = TRUE); psI <- plan_alloc(X, y, b, Mf$y, Mf$b, RV, DL, ir = TRUE, allow_infeasible = TRUE)
if (pbI$status == 0 && psI$status == 0) { e1 <- eval_plan(X, y, b, Mf$y, Mf$b, pbI$xh, TRUE)$beta; e2 <- eval_plan(X, y, b, Mf$y, Mf$b, psI$xh, TRUE)$beta
  e3 <- eval_plan(X, y, b, Mf$y, Mf$b, xb, TRUE)$beta
  cat(sprintf("\nIR (khong khoa nao giam dau ra): khong lan toa %.4f, co lan toa %.4f; ke hoach IR khong lan toa danh gia duoi he so uoc luong: %s; PoSI-IR %s; ke hoach khong IR khong lan toa con giu duoc moi khoa: %s\n",
    pbI$beta, psI$beta, ifelse(is.na(e1), "KHONG kha thi", sprintf("%.4f", e1)), ifelse(is.na(e1), "NA", sprintf("%.4f", e2 - e1)), ifelse(is.na(e3), "KHONG", "co"))) } else cat("\nIR: LP lap ke hoach khong kha thi\n")
if (NPL > 0) { pl <- parallel::mclapply(1:NPL, function(s) tryCatch({ set.seed(s); p <- sample(n); Wp <- W[p, p]; a <- sdm_panel_fe(P, cfg, Wp, "y", r = ry, hessian = FALSE); a2 <- sdm_panel_fe(P, cfg, Wp, "b", r = rb, hessian = FALSE)
    M_ <- list(y = spill_from_par(par_of(a), Wp, y, X), b = spill_from_par(par_of(a2), Wp, b, X)); x_ <- plan_alloc(X, y, b, M_$y, M_$b, RV, DL)$xh; c(a$rho, a2$rho, eval_plan(X, y, b, M_$y, M_$b, x_)$beta - eval_plan(X, y, b, M_$y, M_$b, xb)$beta) }, error = function(e) rep(NA_real_, 3)), mc.cores = 10)
  pl <- matrix(as.numeric(unlist(lapply(pl, function(r) if (is.numeric(r) && length(r) == 3) r else rep(NA_real_, 3)))), ncol = 3, byrow = TRUE); nf <- sum(is.na(pl[, 3])); pl <- pl[!is.na(pl[, 3]), , drop = FALSE]
  write.csv(data.frame(posi = pl[, 3]), file.path(root, sprintf("benh_vien_thu/ket_qua_yte/%s_hoan_vi.csv", TAG)), row.names = FALSE)
  cat(sprintf("\nHoan vi W (%d, loi %d): rho_y %.3f p %.3f | rho_b %.3f p %.3f | PoSI %.4f, hoan vi tb %.4f p95 %.4f, p %.3f\n", NPL, nf, fy$rho, mean(abs(pl[, 1]) >= abs(fy$rho)), fb$rho, mean(abs(pl[, 2]) >= abs(fb$rho)), obs, mean(pl[, 3]), quantile(pl[, 3], .95), mean(pl[, 3] >= obs))) }
yrs <- sort(unique(P$year)); h <- floor(length(yrs) / 2); A_ <- yrs[1:h]; B_ <- yrs[(h + 1):length(yrs)]; fit <- function(s, dep, r_) sdm_panel_fe(P[P$year %in% s, ], cfg, W, dep, r = r_, hessian = FALSE)
tryCatch({ fA <- list(y = fit(A_, "y", ry), b = fit(A_, "b", rb)); fB <- list(y = fit(B_, "y", ry), b = fit(B_, "b", rb))
  MA <- list(y = spill_from_par(par_of(fA$y), W, y, X), b = spill_from_par(par_of(fA$b), W, b, X)); MB <- list(y = spill_from_par(par_of(fB$y), W, y, X), b = spill_from_par(par_of(fB$b), W, b, X))
  xA <- plan_alloc(X, y, b, MA$y, MA$b, RV, DL)$xh; xB <- plan_alloc(X, y, b, MB$y, MB$b, RV, DL)$xh; V <- function(x_, m) eval_plan(X, y, b, m$y, m$b, x_)$beta
  cat(sprintf("Kiem tra cheo (%d/%d thang): rho_y %.3f / %.3f; rho_b %.3f / %.3f; PoSI A tren B %.4f, B tren A %.4f\n", length(A_), length(B_), fA$y$rho, fB$y$rho, fA$b$rho, fB$b$rho, V(xA, MB) - V(xb, MB), V(xB, MA) - V(xb, MA)))
}, error = function(e) cat("Kiem tra cheo: khong uoc luong duoc (", conditionMessage(e), ")\n"))
e0 <- ddf_dea(X, y, b); cat(sprintf("\nDDF 12 thang cuoi: trung binh %.3f; ty le tren bien %.3f; theo nhom:\n", mean(e0), mean(e0 < 1e-6))); print(tapply(e0 < 1e-6, nhom, mean))
saveRDS(list(X = X, y = y, b = b, xb = xb, xs = xsp, psi = psi, nhom = nhom, F = L$F, W = W, obs = obs), file.path(root, sprintf("benh_vien_thu/ket_qua_yte/%s.rds", TAG)))
sink()
