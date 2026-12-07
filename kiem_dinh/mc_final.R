# Monte Carlo on the corrected code: Lee-Yu likelihood, free beta, same IR mode for
# planning and evaluation, PoSI interval. Writes ket_qua_mc_raw.csv and ket_qua_mc.txt here.
# Usage: G6_RLIB=<lib with highs> Rscript kiem_dinh/mc_final.R [R] [cores]
if (nzchar(Sys.getenv("G6_RLIB"))) .libPaths(c(Sys.getenv("G6_RLIB"), .libPaths()))
root <- Sys.getenv("G6_ROOT", ".")
for (f in list.files(file.path(root, "code/R"), full.names = TRUE, pattern = "\\.R$")) source(f)
options(g6.solver = "highs", warn = -1)
a <- commandArgs(TRUE); RR <- if (length(a) >= 1) as.integer(a[1]) else 200; CORES <- if (length(a) >= 2) as.integer(a[2]) else 10
cfg <- list(id_var = "id", time_var = "year", x_vars = c("K", "L", "E"), y_var = "Y", b_var = "CO2")
RV <- c("K", "E")
par_of <- function(f) list(rho = f$rho, beta = f$beta, theta = f$theta)

gen <- function(scn, sd_, n) {
  null <- scn %in% c("null", "factor")
  sm <- if (null) simulate_panel(n = n, Tn = 10, seed = sd_, rho = 0, theta = c(K = 0, L = 0, E = 0), rho_b = 0, theta_b = c(K = 0, L = 0, E = 0))
        else simulate_panel(n = n, Tn = 10, seed = sd_)
  dd <- sm$data; dd <- dd[order(dd$year, dd$id), ]; W0 <- sm$W
  if (scn == "factor") {            # spatially smooth loading x common shock, moves inputs and outcomes, no true spillover
    first <- dd[dd$year == 2011, ]; l <- as.numeric(scale(first$lat))
    set.seed(sd_ + 1e5); ft <- rnorm(10); a <- 0.3
    sh <- rep(l, 10) * rep(ft, each = n) * a
    dd$K <- dd$K * exp(sh); dd$E <- dd$E * exp(sh)
    t_ <- sm$truth
    dd$Y <- dd$Y * exp((t_$beta["K"] + t_$beta["E"]) * sh + sh)
    dd$CO2 <- dd$CO2 * exp((t_$beta_b["K"] + t_$beta_b["E"]) * sh + sh)
  }
  We <- W0
  if (scn == "wrongW") { set.seed(sd_ + 2e5); p <- sample(n); We <- W0[p, p] }   # W unrelated to geography
  if (scn == "k2W") { first <- dd[dd$year == 2011, ]; We <- W_knn(first$lon, first$lat, k = 2) }   # wrong neighbourhood size
  list(sm = sm, d = dd, Wt = W0, We = We, null = null)
}

one <- function(scn, sd_, n, dl, interval) {
  g <- gen(scn, sd_, n); dd <- g$d
  dt_ <- dd[dd$year == 2020, ]; X <- as.matrix(dt_[, cfg$x_vars]); y <- dt_$Y; b <- dt_$CO2
  fit <- function(yrs, dep) sdm_panel_fe(dd[dd$year %in% yrs, ], cfg, g$We, dep)
  M <- function(py, pb, W_) list(y = spill_from_par(py, W_, y, X), b = spill_from_par(pb, W_, b, X))
  tr <- g$sm$truth; Z_ <- zero_spill(n, 3)
  Mt <- if (g$null) list(y = Z_, b = Z_) else M(list(rho = tr$rho, beta = tr$beta, theta = tr$theta), list(rho = tr$rho_b, beta = tr$beta_b, theta = tr$theta_b), g$Wt)
  fy <- fit(2011:2020, "y"); fb <- fit(2011:2020, "b")
  Mf <- M(par_of(fy), par_of(fb), g$We)
  yA <- 2011:2015; yB <- 2016:2020
  MA <- M(par_of(fit(yA, "y")), par_of(fit(yA, "b")), g$We); MB <- M(par_of(fit(yB, "y")), par_of(fit(yB, "b")), g$We)
  P <- function(m, ir) plan_alloc(X, y, b, m$y, m$b, RV, dl, ir, allow_infeasible = TRUE)
  V <- function(x, m, ir) if (is.null(x)) NA_real_ else eval_plan(X, y, b, m$y, m$b, x, ir)$beta
  Z <- list(y = Z_, b = Z_)
  stats <- function(pl_ir, ev_ir, pre) {
    xb <- P(Z, pl_ir)$xh; xf <- P(Mf, pl_ir)$xh; xA <- P(MA, pl_ir)$xh; xB <- P(MB, pl_ir)$xh
    vbf <- V(xb, Mf, ev_ir); vbt <- V(xb, Mt, ev_ir); vbA <- V(xb, MA, ev_ir); vbB <- V(xb, MB, ev_ir)
    vft <- V(xf, Mt, ev_ir)
    xo <- P(Mt, ev_ir)$xh
    r <- c(in_ = V(xf, Mf, ev_ir) - vbf, true = vft - vbt,
           cf = (V(xA, MB, ev_ir) - vbB + V(xB, MA, ev_ir) - vbA) / 2,
           regret = V(xo, Mt, ev_ir) - vft, b_inf_est = is.na(vbf), b_inf_true = is.na(vbt), s_inf_true = is.na(vft))
    setNames(r, paste0(pre, names(r)))
  }
  pv <- function(f, t) f$coef$p[f$coef$term == t]
  se_r <- fy$coef$se[fy$coef$term == "rho"]
  out <- c(rho_y = fy$rho, rho_b = fb$rho, rho_sig = pv(fy, "rho") < 0.05, WK_sig = pv(fy, "W_K") < 0.05,
           rho_cover = abs(fy$rho - tr$rho) < 1.96 * se_r,
           stats(FALSE, FALSE, "noIR."), stats(TRUE, TRUE, "IR."), stats(TRUE, FALSE, "mix."))
  if (interval) {
    pb_ <- P(Z, FALSE); xf <- P(Mf, FALSE)$xh
    ie <- posi_interval(X, y, b, Mf$y, Mf$b, RV, dl, FALSE, xf, pb_$xh, pb_$beta, 10, sd_)
    it <- posi_interval(X, y, b, Mt$y, Mt$b, RV, dl, FALSE, xf, pb_$xh, pb_$beta, 10, sd_)
    out <- c(out, int_est_point = ie[["posi_point"]], int_est_lo = ie[["posi_lo"]], int_est_hi = ie[["posi_hi_inner"]],
             int_true_point = it[["posi_point"]], int_true_lo = it[["posi_lo"]], int_true_hi = it[["posi_hi_inner"]])
  }
  out
}

SC <- list(correct = list("correct", 40, 0.2, TRUE, RR), null = list("null", 40, 0.2, FALSE, RR),
           factor = list("factor", 40, 0.2, FALSE, RR), wrongW = list("wrongW", 40, 0.2, FALSE, RR),
           k2W = list("k2W", 40, 0.2, FALSE, RR), correct_d10 = list("correct", 40, 0.1, TRUE, RR),
           correct_n63 = list("correct", 63, 0.2, FALSE, max(50, RR %/% 2)))
txt <- file.path(root, "kiem_dinh/ket_qua_mc.txt"); raw <- list()
cat("Corrected-code Monte Carlo. Solver highs; T = 10; seeds 9000+i. PoSI columns by mode.\n", file = txt)
for (nm in names(SC)) {
  s <- SC[[nm]]; t0 <- Sys.time()
  L <- parallel::mclapply(seq_len(s[[5]]), function(i) tryCatch(one(s[[1]], 9000 + i, s[[2]], s[[3]], s[[4]]), error = function(e) conditionMessage(e)),
                          mc.cores = CORES, mc.preschedule = FALSE)
  bad <- !vapply(L, is.numeric, logical(1))
  errs <- unique(unlist(L[bad]))
  R <- do.call(rbind, L[!bad])
  raw[[nm]] <- data.frame(scenario = nm, rep = which(!bad), R, check.names = FALSE)
  sm <- rbind(mean = colMeans(R, na.rm = TRUE), mcse = apply(R, 2, sd, na.rm = TRUE) / sqrt(colSums(!is.na(R))),
              share_gt0 = colMeans(R > 0, na.rm = TRUE), n_defined = colSums(!is.na(R)))
  sink(txt, append = TRUE)
  cat(sprintf("\n== %s  n=%d delta=%.2f  reps %d  errors %d  secs %.0f\n", nm, s[[2]], s[[3]], nrow(R), sum(bad), as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  if (length(errs)) cat(" error messages:", paste(errs, collapse = " | "), "\n")
  print(round(t(sm), 4))
  sink()
  cols <- unique(unlist(lapply(raw, names)))   # the interval columns exist only in some scenarios
  write.csv(do.call(rbind, lapply(raw, function(x) { x[setdiff(cols, names(x))] <- NA; x[cols] })), file.path(root, "kiem_dinh/ket_qua_mc_raw.csv"), row.names = FALSE)
  cat(nm, "done\n")
}
