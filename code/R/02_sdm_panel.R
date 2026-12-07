# =============================================================================
# 02_sdm_panel.R — Spatial Durbin panel with two-way fixed effects, by ML
#   ln z_t = rho W ln z_t + ln X_t beta + W ln X_t theta + mu + tau_t + e_t
# Estimated on within-transformed data with the Lee & Yu (2010) transformation
# likelihood: effective sample (n-1)(T-1) and Jacobian
# (T-1)[ln|I - rho W| - ln(1 - rho)] for two-way FE; n(T-1) and (T-1) ln|I - rho W|
# for individual FE. Requires a row-standardized W with no isolated unit.
# Concentrated likelihood over rho, then a full-likelihood Hessian for inference.
#
# Optional interactive effects, r > 0 (two-way FE only):
#   e_t = Lambda f_t + v_t
# Given rho and the coefficients, f is estimated by principal components of the
# residuals (as in Bai 2009), and the loadings are removed by M_F = I - F F' over
# time. Treating F as known, M_F is one more orthonormal time transformation, so
# the effective sample is (n-1)(T-1-r) and the Jacobian multiplier T-1-r. Standard
# errors hold F fixed, and F needs error variances that are constant over time.
# =============================================================================

within2 <- function(v, n, Tn) {
  M <- matrix(v, n, Tn)
  as.vector(M - rowMeans(M) - rep(colMeans(M), each = n) + mean(M))
}
Wapply <- function(v, W, Tn) as.vector(W %*% matrix(v, nrow(W), Tn))

sdm_panel_fe <- function(d, cfg, W, dep = c("y", "b"), effects = "twoway", r = 0L,
                         tol = 1e-7, maxit = 500, F_known = NULL, hessian = TRUE, warm = NULL) {
  dep <- match.arg(dep)
  n <- nrow(W); Tn <- nrow(d) / n
  if (any(abs(rowSums(W) - 1) > 1e-8))
    stop("Lee-Yu likelihood needs a row-standardized W with no isolated unit.")
  dvar <- if (dep == "y") cfg$y_var else cfg$b_var
  # data must be ordered by time, then id (done in load_panel)
  ly <- log(d[[dvar]]); LX <- log(as.matrix(d[, cfg$x_vars]))
  WLX <- apply(LX, 2, Wapply, W = W, Tn = Tn)
  colnames(WLX) <- paste0("W_", cfg$x_vars)
  dm <- if (effects == "twoway") function(v) within2(v, n, Tn)
        else function(v) { M <- matrix(v, n, Tn); as.vector(M - rowMeans(M)) }
  y  <- dm(ly); Wy <- dm(Wapply(ly, W, Tn))
  Z  <- cbind(apply(LX, 2, dm), apply(WLX, 2, dm)); colnames(Z) <- c(cfg$x_vars, colnames(WLX))
  if (r > 0 && effects != "twoway") stop("Interactive effects need two-way FE.")
  Tf <- Tn - 1 - r                     # time periods left after the transformations
  if (Tf < 2) stop("Too few periods (T = ", Tn, ") for r = ", r, " factors.")
  NT <- if (effects == "twoway") (n - 1) * Tf else n * Tf
  om <- eigen(W, only.values = TRUE)$values
  logdet <- if (effects == "twoway") function(r) sum(log(Mod(1 - r * om))) - log(1 - r)
            else function(r) sum(log(Mod(1 - r * om)))
  lo <- max(-0.99, 1 / min(Re(om)) + 1e-3); hi <- 0.99
  ZtZi <- solve(crossprod(Z))
  gam_of <- function(rh) ZtZi %*% crossprod(Z, y - rh * Wy)
  MF <- function(v, Fm) { M <- matrix(v, n, Tn); as.vector(M - M %*% Fm %*% t(Fm)) }
  # Alternate factors and coefficients at a given rho, from one starting value
  ife_from <- function(rh, g0) {
    yr <- y - rh * Wy; g <- g0
    for (it in seq_len(maxit)) {
      E <- matrix(yr - Z %*% g, n, Tn)
      Fm <- eigen(crossprod(E), symmetric = TRUE)$vectors[, seq_len(r), drop = FALSE]
      ZM <- apply(Z, 2, MF, Fm = Fm); yM <- MF(yr, Fm)
      g1 <- solve(crossprod(ZM), crossprod(ZM, yM))
      done <- max(abs(g1 - g)) < tol; g <- g1
      if (done) break
    }
    list(g = g, Fm = Fm, ssr = sum((yM - ZM %*% g)^2))
  }
  # The objective is not convex in the factors: keep the better of two starts
  ife_at <- function(rh) {
    if (!is.null(F_known)) {           # oracle factors, for diagnostics
      ZM <- apply(Z, 2, MF, Fm = F_known); yM <- MF(y - rh * Wy, F_known)
      g <- solve(crossprod(ZM), crossprod(ZM, yM))
      return(list(g = g, Fm = F_known, ssr = sum((yM - ZM %*% g)^2)))
    }
    if (!is.null(warm)) return(ife_from(rh, warm$gam))
    a <- ife_from(rh, gam_of(rh)); b <- ife_from(rh, 0 * gam_of(rh))
    if (b$ssr < a$ssr) b else a
  }
  llc <- function(rh) {
    ssr <- if (r > 0) ife_at(rh)$ssr else sum((y - rh * Wy - Z %*% gam_of(rh))^2)
    -NT / 2 * log(ssr / NT) + Tf * logdet(rh)
  }
  if (r > 0 && !is.null(warm)) {
    # bootstrap draws start from the original estimate and search around it
    rho <- optimize(llc, c(max(lo, warm$rho - 0.5), min(hi, warm$rho + 0.5)), maximum = TRUE)$maximum
    fac <- ife_at(rho)
    y <- MF(y, fac$Fm); Wy <- MF(Wy, fac$Fm); Z[] <- apply(Z, 2, MF, Fm = fac$Fm)
    gam <- as.vector(fac$g)
  } else if (r > 0) {
    # the profile can have several modes: bracket the best point of a grid
    gr <- seq(lo + 1e-3, hi - 1e-3, length.out = 25); b <- which.max(vapply(gr, llc, 1))
    rho <- optimize(llc, gr[c(max(1, b - 1), min(25, b + 1))], maximum = TRUE)$maximum
    fac <- ife_at(rho)
    # from here on the data are the M_F-transformed data, with F held fixed
    y <- MF(y, fac$Fm); Wy <- MF(Wy, fac$Fm); Z[] <- apply(Z, 2, MF, Fm = fac$Fm)
    gam <- as.vector(fac$g)
  } else {
    rho <- optimize(llc, c(lo, hi), maximum = TRUE)$maximum
    gam <- as.vector(gam_of(rho)); fac <- list(Fm = NULL)
  }
  e <- y - rho * Wy - Z %*% gam
  ssr <- sum(e^2); s2 <- ssr / NT
  # full log-likelihood for the Hessian
  nll <- function(p) {
    r <- p[1]; g <- p[2:(1 + ncol(Z))]; ls2 <- p[length(p)]
    ee <- y - r * Wy - Z %*% g
    -(-NT / 2 * (log(2 * pi) + ls2) + Tf * logdet(r) - sum(ee^2) / (2 * exp(ls2)))
  }
  par <- c(rho = rho, setNames(gam, colnames(Z)), log_s2 = log(s2))
  V <- if (hessian) solve(optimHess(par, nll)) else matrix(NA_real_, length(par), length(par))
  se <- sqrt(pmax(diag(V), 0))
  coef_tab <- data.frame(term = names(par), estimate = par, se = se,
                         z = par / se, p = 2 * pnorm(-abs(par / se)), row.names = NULL)
  coef_tab <- coef_tab[coef_tab$term != "log_s2", ]
  structure(list(dep = dvar, rho = rho, beta = gam[seq_along(cfg$x_vars)],
                 theta = gam[-seq_along(cfg$x_vars)], sigma2 = s2,
                 par = par, vcov = V, coef = coef_tab, x_vars = cfg$x_vars,
                 W = W, n = n, Tn = Tn, loglik = -nll(par), r = r, ssr = ssr, F = fac$Fm,
                 resid = as.vector(e)),
            class = "sdm_fit")
}

# Residual bootstrap at a fixed r: bias correction and basic intervals. The estimated
# fixed effects and factor part stay as they are, only the errors are redrawn:
#   ln z* = (I - rho W)^-1 [(I - rho W) ln z + e* - e]
# F is re-estimated in every draw, which is the source of the small-n bias when r > 0.
sdm_bootstrap <- function(fit, d, cfg, dep, B = 199, seed = 1, level = 0.95, warm = TRUE) {
  W <- fit$W; n <- fit$n; Tn <- fit$Tn; m <- length(fit$x_vars); idx <- 1:(1 + 2 * m)
  dvar <- fit$dep; e <- fit$resid; est <- fit$par[idx]
  df <- if (fit$r > 0) (n - 1) * (Tn - 1 - fit$r) else (n - 1) * (Tn - 1)
  sc <- sqrt(length(e) / df); Bi <- solve(diag(n) - fit$rho * W)
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (!is.null(old)) assign(".Random.seed", old, globalenv()))
  set.seed(seed)
  draws <- t(vapply(seq_len(B), function(i) {
    es <- sc * sample(e, length(e), replace = TRUE)
    ds <- d; ds[[dvar]] <- exp(log(d[[dvar]]) + as.vector(Bi %*% matrix(es - e, n, Tn)))
    sdm_panel_fe(ds, cfg, W, dep, r = fit$r, hessian = FALSE,
                 warm = if (warm) list(rho = fit$rho, gam = c(fit$beta, fit$theta)))$par[idx]
  }, numeric(length(idx))))
  a <- (1 - level) / 2; bc <- 2 * est - colMeans(draws)
  q <- apply(draws, 2, quantile, c(1 - a, a))
  bc[1] <- min(max(bc[1], -0.95), 0.95)
  list(est = est, bc = bc, bias = colMeans(draws) - est, se = apply(draws, 2, sd),
       lo = 2 * est - q[1, ], hi = 2 * est - q[2, ],
       par_bc = list(rho = bc[[1]], beta = unname(bc[2:(1 + m)]), theta = unname(bc[(2 + m):(1 + 2 * m)])))
}

# Number of factors by the Bai & Ng (2002) criteria IC_p1, IC_p2, IC_p3:
#   ln V(r) + r g,  V(r) = SSR(r) / (n T), with rho and the coefficients re-estimated at each r.
select_factors <- function(d, cfg, W, dep, rmax = 2L) {
  n <- nrow(W); Tn <- nrow(d) / n; rmax <- min(rmax, Tn - 3L)
  V <- vapply(0:rmax, function(r) sdm_panel_fe(d, cfg, W, dep, r = r)$ssr / (n * Tn), 1)
  cNT <- min(n, Tn); a <- (n + Tn) / (n * Tn)
  g <- c(p1 = a * log(n * Tn / (n + Tn)), p2 = a * log(cNT), p3 = log(cNT) / cNT)
  vapply(g, function(gi) which.min(log(V) + (0:rmax) * gi) - 1, 1)
}

# Number of factors for the main estimate. "auto" = max(1, IC_p2): IC_p2 alone often
# picks r = 0 in the Y equation when a factor is present, and in simulation the cost
# of one unneeded factor was much smaller than the cost of a missed one.
resolve_factors <- function(spec, d, cfg, W, dep) {
  if (identical(spec, "auto")) as.integer(max(1, select_factors(d, cfg, W, dep)[["p2"]])) else as.integer(spec)
}

# Elasticity-impact matrices S_k = (I - rho W)^{-1} (beta_k I + theta_k W)
impact_mats <- function(rho, beta, theta, W) {
  Ai <- solve(diag(nrow(W)) - rho * W)
  lapply(seq_along(beta), function(k) Ai %*% (beta[k] * diag(nrow(W)) + theta[k] * W))
}

# LeSage–Pace summary effects with simulated standard errors
sdm_effects <- function(fit, ndraw = 500, seed = 11) {
  set.seed(seed)
  m <- length(fit$x_vars); idx <- 1:(1 + 2 * m)
  D <- rmvn(ndraw, fit$par[idx], fit$vcov[idx, idx, drop = FALSE])
  summ <- function(r, b, t) {
    S <- impact_mats(r, b, t, fit$W)
    t(vapply(S, function(s) {
      dir <- mean(diag(s)); tot <- mean(rowSums(s)); c(dir, tot - dir, tot)
    }, numeric(3)))
  }
  point <- summ(fit$rho, fit$beta, fit$theta)
  sims <- array(NA, c(ndraw, m, 3))
  for (i in seq_len(ndraw)) sims[i, , ] <- summ(D[i, 1], D[i, 2:(1 + m)], D[i, (2 + m):(1 + 2 * m)])
  sd3 <- apply(sims, c(2, 3), sd)
  data.frame(dep = fit$dep, var = rep(fit$x_vars, 3),
             effect = rep(c("direct", "indirect", "total"), each = m),
             estimate = as.vector(point), se = as.vector(sd3),
             z = as.vector(point / sd3))
}

# Draws of (rho, beta, theta) for robust allocation
sdm_draws <- function(fit, ndraw, seed = 21) {
  set.seed(seed)
  m <- length(fit$x_vars); idx <- 1:(1 + 2 * m)
  D <- rmvn(ndraw, fit$par[idx], fit$vcov[idx, idx, drop = FALSE])
  D[, 1] <- pmin(pmax(D[, 1], -0.95), 0.95)
  lapply(seq_len(ndraw), function(i)
    list(rho = D[i, 1], beta = D[i, 2:(1 + m)], theta = D[i, (2 + m):(1 + 2 * m)]))
}
