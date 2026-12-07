# Diagnostics only: sources the project's R/ code, writes nothing to the project.
proj <- paste0(Sys.getenv("G6_ROOT", "."), "/code")
for (f in list.files(file.path(proj, "R"), full.names = TRUE, pattern = "\\.R$")) source(f)
.libPaths(c(Sys.getenv("G6_RLIB", "rlib"), .libPaths())); options(g6.solver = Sys.getenv("G6S", "highs"))
cfg <- list(id_var = "id", time_var = "year", x_vars = c("K", "L", "E"), y_var = "Y", b_var = "CO2")
sim <- simulate_panel(n = 40, Tn = 10, seed = 2026)
d <- sim$data; d <- d[order(d$year, d$id), ]; W <- sim$W
dt <- d[d$year == max(d$year), ]
X0 <- as.matrix(dt[, cfg$x_vars]); y0 <- dt$Y; b0 <- dt$CO2
fy <- sdm_panel_fe(d, cfg, W, "y"); fb <- sdm_panel_fe(d, cfg, W, "b")
cat("rho_y", fy$rho, "rho_b", fb$rho, "\n")
My <- spill_from_par(list(rho = fy$rho, beta = fy$beta, theta = fy$theta), W, y0, X0)
Mb <- spill_from_par(list(rho = fb$rho, beta = fb$beta, theta = fb$theta), W, b0, X0)
Z0 <- zero_spill(40, 3); RV <- c("K", "E"); D <- 0.2

# Patched variants of centralized_alloc, built from the project's source text
src <- paste(readLines(file.path(proj, "R/03_allocation.R")), collapse = "\n")
variant <- function(subs) {
  s <- src
  for (p in names(subs)) { stopifnot(grepl(p, s, fixed = TRUE)); s <- sub(p, subs[[p]], s, fixed = TRUE) }
  e <- new.env(parent = globalenv()); eval(parse(text = s), e); e$centralized_alloc
}
AGG <- 'add(xcols_all(k), rep(1, n), "<=", sum(Xs[, k]))'
USE <- 'add(c(il(r), ix(r, k)), c(Xs[, k], -1), "<=", 0)'
ca_agg <- variant(setNames(list('add(xcols_all(k), rep(1, n), "=", sum(Xs[, k]))'), AGG))
ca_use <- variant(setNames(list('add(c(il(r), ix(r, k)), c(Xs[, k], -1), "=", 0)'), USE))
# Random secondary objective on yh, holding beta at its optimum
ca_rand <- variant(list("  s <- sol$x\n" = paste0(
  "  dense3 <- rbind(dense, c(row + 1, ib, 1)); obj3 <- numeric(nv)\n",
  "  obj3[vapply(1:n, iy, numeric(1))] <- runif(n, -1, 1)\n",
  "  sol3 <- solve_lp(obj3, dense3, c(dir, \">=\"), c(rhs, beta1 - tol)); if (sol3$ok) sol <- sol3\n",
  "  s <- sol$x\n")))

t0 <- Sys.time()
s_eff   <- centralized_alloc(X0, y0, b0, My, Mb, RV, 0)
s_blind <- centralized_alloc(X0, y0, b0, Z0, Z0, RV, D)
s_spat  <- centralized_alloc(X0, y0, b0, My, Mb, RV, D)
ev_b <- centralized_alloc(X0, y0, b0, My, Mb, RV, D, FALSE, s_blind$xh)
ev_s <- centralized_alloc(X0, y0, b0, My, Mb, RV, D, FALSE, s_spat$xh)
cat("\n[1] Reproduce: eff", s_eff$beta, "blind", s_blind$beta, "spat", s_spat$beta,
    "ev_b", ev_b$beta, "ev_s", ev_s$beta, " secs", format(Sys.time() - t0), "\n")

cat("\n[2] Slack: allocated xh minus input actually used by the DEA peers (spatial plan)\n")
for (nm in c("blind", "spat")) {
  p <- get(paste0("s_", nm)); used <- p$lambda %*% X0
  for (k in 1:3) cat(nm, colnames(X0)[k], "total slack % of total:",
                     round(100 * sum(p$xh[, k] - used[, k]) / sum(X0[, k]), 2),
                     " provinces with slack >1%:", sum((p$xh[, k] - used[, k]) / X0[, k] > 0.01), "\n")
}

cat("\n[3] Aggregate input change in spatial plan (%):",
    round(100 * (colSums(s_spat$xh) / colSums(X0) - 1), 3), "\n")
s_agg <- ca_agg(X0, y0, b0, My, Mb, RV, D)
ev_agg <- centralized_alloc(X0, y0, b0, My, Mb, RV, D, FALSE, s_agg$xh)
cat("    Forcing sum(xh) = sum(x) (pure reallocation): spatial planned", s_agg$beta,
    " realised", ev_agg$beta, " PoSI", ev_agg$beta - ev_b$beta, " vs baseline PoSI", ev_s$beta - ev_b$beta, "\n")

s_use <- ca_use(X0, y0, b0, My, Mb, RV, D); b_use <- ca_use(X0, y0, b0, Z0, Z0, RV, D)
cat("    No free disposal of allocated input (sum lambda x = xh): spatial", s_use$beta, " blind", b_use$beta, " eff",
    ca_use(X0, y0, b0, My, Mb, RV, 0)$beta, "\n")

cat("\n[4] Losers on the SAME fixed plan, varying only the beta-optimal vertex\n")
lose <- function(ev) sum(ev$yh < y0 * (1 - 1e-6))
cat("    code as-is: blind", lose(ev_b), " spatial", lose(ev_s), "\n")
set.seed(1)
lb <- ls <- integer(8); bb <- bs <- numeric(8)
for (i in 1:8) {
  e1 <- ca_rand(X0, y0, b0, My, Mb, RV, D, FALSE, s_blind$xh); e2 <- ca_rand(X0, y0, b0, My, Mb, RV, D, FALSE, s_spat$xh)
  lb[i] <- lose(e1); ls[i] <- lose(e2); bb[i] <- e1$beta; bs[i] <- e2$beta
}
cat("    random vertex, blind  :", lb, " beta range", range(bb), "\n")
cat("    random vertex, spatial:", ls, " beta range", range(bs), "\n")

cat("\n[5] Evaluate both plans under the TRUE simulated spillovers\n")
Myt <- spill_from_par(list(rho = sim$truth$rho, beta = sim$truth$beta, theta = sim$truth$theta), W, y0, X0)
Mbt <- spill_from_par(list(rho = sim$truth$rho_b, beta = sim$truth$beta_b, theta = sim$truth$theta_b), W, b0, X0)
tb <- centralized_alloc(X0, y0, b0, Myt, Mbt, RV, D, FALSE, s_blind$xh)
ts <- centralized_alloc(X0, y0, b0, Myt, Mbt, RV, D, FALSE, s_spat$xh)
to <- centralized_alloc(X0, y0, b0, Myt, Mbt, RV, D)
cat("    blind", tb$beta, " spatial", ts$beta, " PoSI_true", ts$beta - tb$beta, " oracle(IR)", to$beta, "\n")
cat("    total secs", format(Sys.time() - t0), "\n")
