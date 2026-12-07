# Du lieu cho hinh bai bao G6: lap lai M0 (SDMX = BD, cung seed voi 05_chay_G6_giuong.R), luu phan phoi hoan vi,
# tong cot lan toa va thay doi ke hoach. Usage: G6_RLIB=<lib> Rscript ban_thao/hinh/du_lieu_hinh.R
if (nzchar(Sys.getenv("G6_RLIB"))) .libPaths(c(Sys.getenv("G6_RLIB"), .libPaths()))
root <- Sys.getenv("G6_ROOT", ".")
for (f in list.files(file.path(root, "code/R"), full.names = TRUE, pattern = "\\.R$")) source(f)
options(g6.solver = "highs", warn = -1); suppressMessages(library(data.table))
bv <- file.path(root, "benh_vien_thu"); L <- readRDS(file.path(bv, "panel_khoa_thang_giuong.rds"))
P <- L$P; kk <- L$khoa; n <- length(kk); P <- P[P$thang >= as.Date("2022-03-01"), ]; P$year <- as.integer(factor(P$thang)); Tn <- nrow(P) / n
x <- as.data.table(readRDS(Sys.getenv("G6_CLAIMS", "data/analysis.rds")))[thang >= as.Date("2022-03-01") & thang < as.Date("2022-03-01") + 365 & ma_khoa %in% kk, .N, by = .(ma_khoa, icd3)]
M <- as.matrix(dcast(x, ma_khoa ~ icd3, value.var = "N", fill = 0)[match(kk, ma_khoa), -1]); M <- M / sqrt(rowSums(M^2)); C <- M %*% t(M); diag(C) <- 0
knn_sim <- function(C, k) { W <- matrix(0, n, n); for (i in 1:n) W[i, order(-C[i, ])[1:k]] <- C[i, order(-C[i, ])[1:k]]; W }
W_icd <- row_standardize(knn_sim(C, 5)); S <- L$S; iso <- which(rowSums(S) == 0); S2 <- S; S2[iso, ] <- knn_sim(C, 3)[iso, ]; W_bn <- row_standardize(S2)
xs <- c("BD", "TV", "CD"); cfg <- list(id_var = "id", time_var = "year", x_vars = xs, y_var = "Y", b_var = "B"); RV <- c("BD", "TV")
par_of <- function(f) list(rho = f$rho, beta = f$beta, theta = f$theta)
last <- tail(sort(unique(P$year)), 12); D12 <- as.data.table(P)[year %in% last, lapply(.SD, sum), by = id, .SDcols = c("Y", "B", xs)][order(id)]
X <- as.matrix(D12[, ..xs]); y <- D12$Y; b <- D12$B; Z <- zero_spill(n, 3)
out <- list()
for (wn in c("W_bn", "W_icd")) {
  W <- get(wn); sf <- function(dep) max(1L, as.integer(select_factors(P, cfg, W, dep, rmax = 4L)[["p2"]])); ry <- sf("y"); rb <- sf("b")
  fy <- sdm_panel_fe(P, cfg, W, "y", r = ry); fb <- sdm_panel_fe(P, cfg, W, "b", r = rb)
  Mf <- list(y = spill_from_par(par_of(fy), W, y, X), b = spill_from_par(par_of(fb), W, b, X))
  xb <- plan_alloc(X, y, b, Z, Z, RV, .1)$xh; xsp <- plan_alloc(X, y, b, Mf$y, Mf$b, RV, .1)$xh
  obs <- eval_plan(X, y, b, Mf$y, Mf$b, xsp)$beta - eval_plan(X, y, b, Mf$y, Mf$b, xb)$beta
  pl <- parallel::mclapply(1:199, function(s) tryCatch({ set.seed(s); p <- sample(n); Wp <- W[p, p]
    a <- sdm_panel_fe(P, cfg, Wp, "y", r = ry, hessian = FALSE); a2 <- sdm_panel_fe(P, cfg, Wp, "b", r = rb, hessian = FALSE)
    M_ <- list(y = spill_from_par(par_of(a), Wp, y, X), b = spill_from_par(par_of(a2), Wp, b, X)); x_ <- plan_alloc(X, y, b, M_$y, M_$b, RV, .1)$xh
    eval_plan(X, y, b, M_$y, M_$b, x_)$beta - eval_plan(X, y, b, M_$y, M_$b, xb)$beta }, error = function(e) NA_real_), mc.cores = 10)
  pl <- unlist(pl)
  cs <- function(Mk) { diag(Mk) <- 0; colSums(Mk) }
  out[[wn]] <- list(obs = obs, pl = pl, p = mean(pl >= obs, na.rm = TRUE), cy = cs(Mf$y[[1]]), cb = cs(Mf$b[[1]]), X = X, Y = sum(y), B = sum(b), xb = xb, xs = xsp, ry = ry, rb = rb)
  cat(sprintf("%s: PoSI %.4f, p %.3f, placebo NA %d\n", wn, obs, out[[wn]]$p, sum(is.na(pl))))
}
saveRDS(out, file.path(root, "ban_thao/hinh/du_lieu_hinh.rds"))
od <- file.path(root, "ban_thao/hinh")
write.csv(rbind(data.frame(W = "W_bn", pl = out$W_bn$pl), data.frame(W = "W_icd", pl = out$W_icd$pl)), file.path(od, "hoan_vi_that.csv"), row.names = FALSE)
write.csv(data.frame(W = c("W_bn", "W_icd"), obs = c(out$W_bn$obs, out$W_icd$obs), p = c(out$W_bn$p, out$W_icd$p)), file.path(od, "quan_sat.csv"), row.names = FALSE)
