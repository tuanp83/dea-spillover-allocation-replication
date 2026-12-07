# Monte Carlo for common factors. SDM with two-way FE (r = 0) against interactive effects.
# No IR at planning or evaluation; blind vertex = least disruptive.
# Usage: G6_RLIB=<lib> Rscript kiem_dinh/mc_factor.R select|full [R] [cores]
if (nzchar(Sys.getenv("G6_RLIB"))) .libPaths(c(Sys.getenv("G6_RLIB"), .libPaths()))
root <- Sys.getenv("G6_ROOT", ".")
for (f in list.files(file.path(root, "code/R"), full.names = TRUE, pattern = "\\.R$")) source(f)
options(g6.solver = "highs", warn = -1)
a <- commandArgs(TRUE); MODE <- a[1]; RR <- as.integer(a[2]); CORES <- as.integer(a[3]); RULE <- if (length(a) >= 4) a[4] else "p3"
cfg <- list(id_var = "id", time_var = "year", x_vars = c("K", "L", "E"), y_var = "Y", b_var = "CO2")
RV <- c("K", "E"); par_of <- function(f) list(rho = f$rho, beta = f$beta, theta = f$theta)

# spill: true spillovers present. factors: list of loadings ("lat", "lon", "iid"). a: shock scale
gen <- function(sd_, n, spill, factors, a) {
  sm <- if (spill) simulate_panel(n = n, Tn = 10, seed = sd_)
        else simulate_panel(n = n, Tn = 10, seed = sd_, rho = 0, theta = c(K = 0, L = 0, E = 0), rho_b = 0, theta_b = c(K = 0, L = 0, E = 0))
  dd <- sm$data; dd <- dd[order(dd$year, dd$id), ]; t_ <- sm$truth
  first <- dd[dd$year == 2011, ]
  for (i in seq_along(factors)) {
    set.seed(sd_ + 1e5 + i)
    l <- switch(factors[i], lat = as.numeric(scale(first$lat)), lon = as.numeric(scale(first$lon)), iid = rnorm(n))
    sh <- rep(l, 10) * rep(rnorm(10), each = n) * a
    dd$K <- dd$K * exp(sh); dd$E <- dd$E * exp(sh)
    dd$Y <- dd$Y * exp((t_$beta["K"] + t_$beta["E"]) * sh + sh)
    dd$CO2 <- dd$CO2 * exp((t_$beta_b["K"] + t_$beta_b["E"]) * sh + sh)
  }
  list(sm = sm, d = dd, W = sm$W)
}

select_one <- function(sd_, n, spill, factors, a) {
  g <- gen(sd_, n, spill, factors, a)
  c(y = select_factors(g$d, cfg, g$W, "y"), b = select_factors(g$d, cfg, g$W, "b"))
}

one <- function(sd_, n, spill, factors, a, dl = 0.2) {
  g <- gen(sd_, n, spill, factors, a); dd <- g$d; W <- g$W
  dt_ <- dd[dd$year == 2020, ]; X <- as.matrix(dt_[, cfg$x_vars]); y <- dt_$Y; b <- dt_$CO2
  M <- function(py, pb) list(y = spill_from_par(py, W, y, X), b = spill_from_par(pb, W, b, X))
  tr <- g$sm$truth; Z_ <- zero_spill(n, 3); Z <- list(y = Z_, b = Z_)
  Mt <- if (spill) M(list(rho = tr$rho, beta = tr$beta, theta = tr$theta), list(rho = tr$rho_b, beta = tr$beta_b, theta = tr$theta_b)) else Z
  P <- function(m) plan_alloc(X, y, b, m$y, m$b, RV, dl, FALSE, allow_infeasible = TRUE)$xh
  V <- function(x, m) eval_plan(X, y, b, m$y, m$b, x, FALSE)$beta
  xb <- P(Z); vbt <- V(xb, Mt); vot <- V(P(Mt), Mt)
  ry <- select_factors(dd, cfg, W, "y")[[RULE]]; rb <- select_factors(dd, cfg, W, "b")[[RULE]]
  est <- function(ry_, rb_, pre) {
    fit <- function(yrs, dep, r_) sdm_panel_fe(dd[dd$year %in% yrs, ], cfg, W, dep, r = r_)
    h <- function(r_) r_     # half samples keep r; T = 5 leaves T-1-r = 2 periods at r = 2
    fy <- fit(2011:2020, "y", ry_); fb <- fit(2011:2020, "b", rb_)
    Mf <- M(par_of(fy), par_of(fb))
    MA <- M(par_of(fit(2011:2015, "y", h(ry_))), par_of(fit(2011:2015, "b", h(rb_))))
    MB <- M(par_of(fit(2016:2020, "y", h(ry_))), par_of(fit(2016:2020, "b", h(rb_))))
    xf <- P(Mf); xA <- P(MA); xB <- P(MB); vft <- V(xf, Mt)
    pv <- function(f, t_) f$coef$p[f$coef$term == t_]; se <- fy$coef$se[fy$coef$term == "rho"]
    r <- c(rho_y = fy$rho, rho_b = fb$rho, rho_sig = pv(fy, "rho") < 0.05, rho_cover = abs(fy$rho - tr$rho) < 1.96 * se,
           in_ = V(xf, Mf) - V(xb, Mf), cf = (V(xA, MB) - V(xb, MB) + V(xB, MA) - V(xb, MA)) / 2,
           true = vft - vbt, regret = vot - vft)
    setNames(r, paste0(pre, names(r)))
  }
  c(est(0L, 0L, "FE."), est(1L, 1L, "IFE1."), est(ry, rb, "IC."), est(max(1L, ry), max(1L, rb), "IC1."), r_y = ry, r_b = rb)
}

SC <- list(no_factor_spill = list(40, TRUE, character(), 0), no_factor_null = list(40, FALSE, character(), 0),
           factor_null = list(40, FALSE, "lat", 0.3), factor_null_a10 = list(40, FALSE, "lat", 0.1), factor_null_a50 = list(40, FALSE, "lat", 0.5),
           factor_spill = list(40, TRUE, "lat", 0.3), two_factor_null = list(40, FALSE, c("lat", "lon"), 0.3), two_factor_spill = list(40, TRUE, c("lat", "lon"), 0.3),
           iid_loading_null = list(40, FALSE, "iid", 0.3), n63_factor_null = list(63, FALSE, "lat", 0.3), n63_factor_spill = list(63, TRUE, "lat", 0.3))
run <- function(f, s, R) parallel::mclapply(seq_len(R), function(i) tryCatch(f(9000 + i, s[[1]], s[[2]], s[[3]], s[[4]]), error = function(e) conditionMessage(e)), mc.cores = CORES, mc.preschedule = FALSE)

if (MODE == "select") {
  for (nm in names(SC)) {
    L <- run(select_one, SC[[nm]], RR); bad <- !vapply(L, is.numeric, TRUE); R <- do.call(rbind, L[!bad])
    cat(sprintf("\n== %s (true r = %d) reps %d errors %d\n", nm, length(SC[[nm]][[3]]), nrow(R), sum(bad)))
    print(round(sapply(colnames(R), function(k) table(factor(R[, k], levels = 0:2)) / nrow(R)), 2))
  }
} else {
  txt <- file.path(root, "kiem_dinh/ket_qua_mc_factor.txt"); raw <- list()
  cat("Common-factor Monte Carlo. T = 10, delta = 0.2, no IR, seeds 9000+i. Selection rule IC_", RULE, ".\n", sep = "", file = txt)
  for (nm in names(SC)) {
    s <- SC[[nm]]; R_ <- if (s[[1]] == 63) max(50, RR %/% 2) else RR; t0 <- Sys.time()
    L <- run(one, s, R_); bad <- !vapply(L, is.numeric, TRUE); errs <- unique(unlist(L[bad])); R <- do.call(rbind, L[!bad])
    raw[[nm]] <- data.frame(scenario = nm, R, check.names = FALSE)
    write.csv(do.call(rbind, raw), file.path(root, "kiem_dinh/ket_qua_mc_factor_raw.csv"), row.names = FALSE)
    sink(txt, append = TRUE)
    cat(sprintf("\n== %s  n=%d  true r=%d  a=%.1f  spill=%s  reps %d  errors %d  secs %.0f\n", nm, s[[1]], length(s[[3]]), s[[4]], s[[2]], nrow(R), sum(bad), as.numeric(difftime(Sys.time(), t0, units = "secs"))))
    if (length(errs)) cat(" errors:", paste(errs, collapse = " | "), "\n")
    print(round(t(rbind(mean = colMeans(R), mcse = apply(R, 2, sd) / sqrt(nrow(R)), share_gt0 = colMeans(R > 1e-6))), 4))
    sink()
    cat(nm, "done\n")
  }
}
