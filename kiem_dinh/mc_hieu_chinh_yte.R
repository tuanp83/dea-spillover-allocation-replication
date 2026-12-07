# Monte Carlo hieu chinh theo dac ta chinh ban huong y te (KE_HOACH_YTE_20261207.md): y trong so giai doan truoc,
# W luong nguoi benh co huong, SDM theo BD, DEA co bac si va dieu duong (co dinh), phan bo lai chi giuong chi tieu (GCT), giuong khoa hoi suc co dinh.
# (Ban goc: mc_hieu_chinh_bv.R.)
# DGP: giu X that, W that, phan nhieu (FE + yeu to chung) uoc luong tu du lieu; chi thay he so lan toa.
#   ln z* = (I - rho* W)^-1 [ X b* + W X th* + N + e* ],  N = (I - rho^ W) ln z - X b^ - W X th^ - e^
#   e*: rut lai nguyen cot thang cua e^ (giu tuong quan cheo that giua cac khoa).
# Kich ban: null (rho* = 0, th* = 0), uoc_luong (he so HTT that), gap_doi (th* = 2 th^, rho* giu).
# Moi lan lap chay dung quy trinh ung dung: HTT r = max(1, IC_p2) (rmax 4), delta 0,1, PoSI trong mau,
# kiem tra cheo 21/21 thang, phep thu hoan vi W (NP lan). PoSI that: ke hoach lap duoi he so uoc luong, danh gia duoi he so that.
# Usage: G6_RLIB=<lib> Rscript kiem_dinh/mc_hieu_chinh_yte.R [R] [NP] [cores] [W_flow]
if (nzchar(Sys.getenv("G6_RLIB"))) .libPaths(c(Sys.getenv("G6_RLIB"), .libPaths()))
root <- Sys.getenv("G6_ROOT", ".")
for (f in list.files(file.path(root, "code/R"), full.names = TRUE, pattern = "\\.R$")) source(f)
options(g6.solver = "highs", warn = -1); suppressMessages(library(data.table))
a <- commandArgs(TRUE); RR <- as.integer(a[1]); NP <- as.integer(a[2]); CORES <- as.integer(a[3]); WN <- if (length(a) >= 4) a[4] else "W_flow"
SCEN <- if (length(a) >= 5) strsplit(a[5], ",")[[1]] else c("null", "uoc_luong", "gap_doi")
DL <- 0.1; bv <- file.path(root, "benh_vien_thu")
L <- readRDS(file.path(bv, "panel_yte.rds")); P0 <- L$P; P0 <- P0[order(P0$thang, P0$id), ]; P0$Y <- P0$Y_pre; kk <- L$khoa; n <- length(kk); Tn <- nrow(P0) / n
W <- L$W[[WN]]; pe <- matrix(TRUE, n, n); z0 <- which(L$khong_nhan_luc); pe[, z0] <- FALSE; pe[cbind(z0, z0)] <- TRUE
options(g6.lock = L$nhom %in% "Hoi suc", g6.peer = pe)
# DEA: giuong chi tieu, bac si, dieu duong, thuoc-VTYT, chan doan; lan toa uoc luong (BD, TV, CD) gan vao (GCT, TV, CD), nhan luc khong lan toa
XD <- c("GCT", "BSI", "DDU", "TV", "CD"); map <- c("GCT", "TV", "CD")
spill_from_par <- function(par, Wm, z, X) { S <- impact_mats(par$rho, par$beta, par$theta, Wm); M <- zero_spill(nrow(X), ncol(X))
  for (j in seq_along(map)) { k <- match(map[j], colnames(X)); Mk <- S[[j]] * outer(z, 1 / X[, k]); diag(Mk) <- 0; M[[k]] <- Mk }; M }
cfg <- list(id_var = "id", time_var = "year", x_vars = c("BD", "TV", "CD"), y_var = "Y", b_var = "B"); RV <- "GCT"
par_of <- function(f) list(rho = f$rho, beta = f$beta, theta = f$theta)
rsel <- function(d, dep) max(1L, as.integer(select_factors(d, cfg, W, dep, rmax = as.integer(Sys.getenv("RMAX", "4")))[["p2"]]))
LX <- log(as.matrix(P0[, cfg$x_vars])); WLX <- apply(LX, 2, Wapply, W = W, Tn = Tn)
# He so that va phan nhieu tu du lieu that
cal <- lapply(c(y = "y", b = "b"), function(dep) {
  fit <- sdm_panel_fe(P0, cfg, W, dep, r = rsel(P0, dep), hessian = FALSE); lz <- log(P0[[if (dep == "y") "Y" else "B"]])
  u <- lz - fit$rho * Wapply(lz, W, Tn) - LX %*% fit$beta - WLX %*% fit$theta
  list(par = par_of(fit), N = as.vector(u) - fit$resid, E = matrix(fit$resid, n, Tn)) })
last <- tail(sort(unique(P0$year)), 12); X <- as.matrix(as.data.table(P0)[year %in% last, lapply(.SD, sum), by = id, .SDcols = XD][order(id), -1])
gen <- function(sd_, sc) {
  set.seed(sd_); cols <- sample(Tn, Tn, replace = TRUE); d <- P0
  tru <- lapply(cal, function(cz) { p <- cz$par
    if (sc == "null") { p$rho <- 0; p$theta <- 0 * p$theta } else if (sc == "gap_doi") p$theta <- 2 * p$theta
    rhs <- LX %*% p$beta + WLX %*% p$theta + cz$N + as.vector(cz$E[, cols])
    lz <- as.vector(solve(diag(n) - p$rho * W, matrix(rhs, n, Tn))); list(p = p, z = exp(lz)) })
  d$Y <- tru$y$z; d$B <- tru$b$z; list(d = d, tru = lapply(tru, `[[`, "p"))
}
one <- function(sd_, sc) {
  g <- gen(sd_, sc); d <- g$d
  D12 <- as.data.table(d)[year %in% last, .(Y = sum(Y), B = sum(B)), by = id][order(id)]; y <- D12$Y; b <- D12$B; Z <- zero_spill(n, ncol(X))
  Mof <- function(py, pb, Wm) list(y = spill_from_par(py, Wm, y, X), b = spill_from_par(pb, Wm, b, X))
  Mt <- if (sc == "null") list(y = Z, b = Z) else Mof(g$tru$y, g$tru$b, W)
  xb <- plan_alloc(X, y, b, Z, Z, RV, DL, allow_infeasible = TRUE)$xh
  V <- function(x_, m) eval_plan(X, y, b, m$y, m$b, x_)$beta
  ry <- rsel(d, "y"); rb <- rsel(d, "b")
  fitM <- function(dd, Wm) Mof(par_of(sdm_panel_fe(dd, cfg, Wm, "y", r = ry, hessian = FALSE)), par_of(sdm_panel_fe(dd, cfg, Wm, "b", r = rb, hessian = FALSE)), Wm)
  Mf <- fitM(d, W); xs <- plan_alloc(X, y, b, Mf$y, Mf$b, RV, DL, allow_infeasible = TRUE)$xh
  in_ <- V(xs, Mf) - V(xb, Mf); tru <- V(xs, Mt) - V(xb, Mt)
  yrs <- sort(unique(d$year)); A_ <- yrs[1:21]; B_ <- yrs[22:42]
  cf <- tryCatch({ MA <- fitM(d[d$year %in% A_, ], W); MB <- fitM(d[d$year %in% B_, ], W)
    xA <- plan_alloc(X, y, b, MA$y, MA$b, RV, DL, allow_infeasible = TRUE)$xh; xB <- plan_alloc(X, y, b, MB$y, MB$b, RV, DL, allow_infeasible = TRUE)$xh
    ((V(xA, MB) - V(xb, MB)) + (V(xB, MA) - V(xb, MA))) / 2 }, error = function(e) NA_real_)
  set.seed(sd_ + 7e5)
  pl <- vapply(seq_len(NP), function(s) { p <- sample(n); Wp <- W[p, p]; tryCatch({ m <- fitM(d, Wp); x_ <- plan_alloc(X, y, b, m$y, m$b, RV, DL, allow_infeasible = TRUE)$xh; V(x_, m) - V(xb, m) }, error = function(e) NA_real_) }, 0)
  c(in_ = in_, true = tru, cf = cf, p = mean(pl >= in_, na.rm = TRUE), pl_mean = mean(pl, na.rm = TRUE), fail = sum(is.na(pl)), ry = ry, rb = rb)
}
txt <- file.path(root, sprintf("kiem_dinh/ket_qua_mc_hieu_chinh_yte_%s.txt", WN))
cat(sprintf("Monte Carlo hieu chinh BV: n = %d khoa, T = %d thang, %s, delta %.2f, %d hoan vi, seed 5000+i.\nHe so that (HTT): rho_y %.3f, theta_y %s | rho_b %.3f, theta_b %s\n", n, Tn, WN, DL, NP,
  cal$y$par$rho, paste(round(cal$y$par$theta, 3), collapse = " "), cal$b$par$rho, paste(round(cal$b$par$theta, 3), collapse = " ")), file = txt)
raw <- list()
for (sc in SCEN) { t0 <- Sys.time()
  Lr <- parallel::mclapply(seq_len(RR), function(i) tryCatch(one(5000 + i, sc), error = function(e) conditionMessage(e)), mc.cores = CORES, mc.preschedule = FALSE)
  bad <- !vapply(Lr, is.numeric, TRUE); R <- do.call(rbind, Lr[!bad]); raw[[sc]] <- data.frame(kich_ban = sc, R)
  write.csv(do.call(rbind, raw), file.path(root, sprintf("kiem_dinh/ket_qua_mc_hieu_chinh_yte_%s_raw.csv", WN)), row.names = FALSE)
  m <- function(k) mean(R[, k], na.rm = TRUE); se <- function(q) sqrt(q * (1 - q) / nrow(R))
  cat(sprintf("== %-10s lap %d loi %d | PoSI mau %.4f | that %.4f | cheo %.4f (NA %d) | placebo tb %.4f | bac bo 10%%: %.3f (se %.3f) 5%%: %.3f | r_y tb %.2f r_b tb %.2f | %.0f s\n",
    sc, nrow(R), sum(bad), m("in_"), m("true"), m("cf"), sum(is.na(R[, "cf"])), m("pl_mean"), mean(R[, "p"] <= .1), se(mean(R[, "p"] <= .1)), mean(R[, "p"] <= .05), m("ry"), m("rb"),
    as.numeric(difftime(Sys.time(), t0, units = "secs"))), file = txt, append = TRUE)
  if (any(bad)) cat("   loi:", unique(unlist(Lr[bad]))[1:min(3, sum(bad))], "\n", file = txt, append = TRUE)
}
