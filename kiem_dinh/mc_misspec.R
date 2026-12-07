# Monte Carlo under misspecification. No project writes.
proj <- paste0(Sys.getenv("G6_ROOT", "."), "/code")
SP <- paste0(Sys.getenv("G6_ROOT", "."), "/kiem_dinh")
.libPaths(c(file.path(SP, "rlib"), .libPaths()))
for (f in list.files(file.path(proj, "R"), full.names = TRUE, pattern = "\\.R$")) source(f)
options(g6.solver = "highs", warn = -1)
cfg <- list(id_var = "id", time_var = "year", x_vars = c("K", "L", "E"), y_var = "Y", b_var = "CO2")
CA <- function(My, Mb, X, y, b, ir = TRUE, fix = NULL) centralized_alloc(X, y, b, My, Mb, c("K", "E"), 0.2, ir, fix)
par_of <- function(f) list(rho = f$rho, beta = f$beta, theta = f$theta)

gen <- function(scn, sd_) {
  null <- scn %in% c("null", "factor")
  sm <- if (null) simulate_panel(n = 40, Tn = 10, seed = sd_, rho = 0, theta = c(K = 0, L = 0, E = 0), rho_b = 0, theta_b = c(K = 0, L = 0, E = 0))
        else simulate_panel(n = 40, Tn = 10, seed = sd_)
  dd <- sm$data; dd <- dd[order(dd$year, dd$id), ]; W0 <- sm$W
  if (scn == "factor") {            # spatially smooth loading x common shock, moves inputs and outcomes, no true spillover
    first <- dd[dd$year == 2011, ]; l <- as.numeric(scale(first$lat))
    set.seed(sd_ + 1e5); ft <- rnorm(10); a <- 0.3
    sh <- rep(l, 10) * rep(ft, each = 40) * a
    dd$K <- dd$K * exp(sh); dd$E <- dd$E * exp(sh)
    t_ <- sm$truth
    dd$Y <- dd$Y * exp((t_$beta["K"] + t_$beta["E"]) * sh + sh)
    dd$CO2 <- dd$CO2 * exp((t_$beta_b["K"] + t_$beta_b["E"]) * sh + sh)
  }
  We <- W0
  if (scn == "wrongW") {            # estimate with a W unrelated to geography
    set.seed(sd_ + 2e5); p <- sample(40); We <- W0[p, p]
  }
  if (scn == "k2W") {               # right idea, wrong neighbourhood size
    first <- dd[dd$year == 2011, ]; We <- W_knn(first$lon, first$lat, k = 2)
  }
  list(sm = sm, d = dd, Wt = W0, We = We, null = null)
}

one <- function(scn, sd_) {
  g <- gen(scn, sd_); dd <- g$d
  dt_ <- dd[dd$year == 2020, ]; X <- as.matrix(dt_[, cfg$x_vars]); y <- dt_$Y; b <- dt_$CO2
  fit <- function(yrs, dep) sdm_panel_fe(dd[dd$year %in% yrs, ], cfg, g$We, dep)
  M <- function(py, pb, W_) list(y = spill_from_par(py, W_, y, X), b = spill_from_par(pb, W_, b, X))
  tr <- g$sm$truth; Z_ <- zero_spill(40, 3)
  Mt <- if (g$null) list(y = Z_, b = Z_) else M(list(rho = tr$rho, beta = tr$beta, theta = tr$theta), list(rho = tr$rho_b, beta = tr$beta_b, theta = tr$theta_b), g$Wt)
  fy <- fit(2011:2020, "y"); fb <- fit(2011:2020, "b")
  Mf <- M(par_of(fy), par_of(fb), g$We)
  MA <- M(par_of(fit(2011:2015, "y")), par_of(fit(2011:2015, "b")), g$We); MB <- M(par_of(fit(2016:2020, "y")), par_of(fit(2016:2020, "b")), g$We)
  xb <- CA(Z_, Z_, X, y, b)$xh; xf <- CA(Mf$y, Mf$b, X, y, b)$xh; xA <- CA(MA$y, MA$b, X, y, b)$xh; xB <- CA(MB$y, MB$b, X, y, b)$xh
  V <- function(x, m) CA(m$y, m$b, X, y, b, FALSE, x)$beta
  pz <- function(f, t) f$coef$p[f$coef$term == t]
  c(in_full = V(xf, Mf) - V(xb, Mf), true_full = V(xf, Mt) - V(xb, Mt),
    cf = (V(xA, MB) - V(xb, MB) + V(xB, MA) - V(xb, MA)) / 2,
    true_split = (V(xA, Mt) - V(xb, Mt) + V(xB, Mt) - V(xb, Mt)) / 2,
    rho = fy$rho, rho_sig = pz(fy, "rho") < 0.05, WK_sig = pz(fy, "W_K") < 0.05)
}
scns <- c("null", "factor", "wrongW", "k2W"); out <- list()
for (s in scns) {
  t0 <- Sys.time(); R <- list(); i <- 0
  while (i < 150 && as.numeric(difftime(Sys.time(), t0, units = "secs")) < 130) { i <- i + 1; R[[i]] <- tryCatch(one(s, 9000 + i), error = function(e) rep(NA_real_, 7)) }
  R <- do.call(rbind, R); colnames(R) <- c("in_full", "true_full", "cf", "true_split", "rho", "rho_sig", "WK_sig")
  nf <- sum(!complete.cases(R)); R <- R[complete.cases(R), , drop = FALSE]
  cat(sprintf("\n== %s  reps %d failed %d\n", s, nrow(R), nf))
  print(round(rbind(mean = colMeans(R), mcse = apply(R, 2, sd) / sqrt(nrow(R)), share_gt0 = colMeans(R > 0)), 4))
}

cat("\n[M2 status at delta = 0]\n")
ex <- parse(file.path(SP, "diag_theory.R"))
for (e in ex) if (is.call(e) && identical(as.character(e[[2]]), "gen_lp")) eval(e)
RV <- c(TRUE, FALSE, TRUE)
sim <- simulate_panel(n = 40, Tn = 10, seed = 2026); d <- sim$data; d <- d[order(d$year, d$id), ]; W <- sim$W
dt <- d[d$year == 2020, ]; X0 <- as.matrix(dt[, cfg$x_vars]); fy <- sdm_panel_fe(d, cfg, W, "y"); fb <- sdm_panel_fe(d, cfg, W, "b")
o <- solve_lp
solve_lp <- function(obj, trip, dir, rhs, maximize = TRUE, solver = "highs") {
  trip <- trip[abs(trip[, 3]) > 1e-9, , drop = FALSE]; nv <- length(obj); nr <- length(rhs)
  A <- Matrix::sparseMatrix(i = trip[, 1], j = trip[, 2], x = trip[, 3], dims = c(nr, nv))
  s <- highs::highs_solve(L = obj, lower = rep(0, nv), upper = rep(Inf, nv), A = A, lhs = ifelse(dir == "<=", -Inf, rhs), rhs = ifelse(dir == ">=", Inf, rhs), maximum = maximize)
  cat(" status:", s$status_message, " obj:", s$objective_value, "\n"); list(ok = identical(s$status_message, "Optimal"), x = s$primal_solution, obj = s$objective_value)
}
r <- gen_lp(X0, dt$Y, dt$CO2, par_of(fy), par_of(fb), W, 0, basis = "used"); cat(" beta", r$beta, "\n")
r2 <- gen_lp(X0, dt$Y, dt$CO2, par_of(fy), par_of(fb), W, 0, ir = FALSE, basis = "used"); cat(" beta (IR off)", r2$beta, "\n")
