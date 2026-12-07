# =============================================================================
# 00_utils.R — packages, spatial weights, data loading, simulation
# =============================================================================

load_packages <- function(pkgs = c("lpSolve")) {
  miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss)) install.packages(miss, repos = "https://cloud.r-project.org")
  invisible(lapply(pkgs, library, character.only = TRUE))
}

# ---- Spatial weight matrices -------------------------------------------------
row_standardize <- function(W) {
  rs <- rowSums(W); rs[rs == 0] <- 1
  W / rs
}

haversine_km <- function(lon, lat) {
  rad <- pi / 180
  la <- lat * rad; lo <- lon * rad
  dlat <- outer(la, la, "-"); dlon <- outer(lo, lo, "-")
  a <- sin(dlat / 2)^2 + cos(la) %o% cos(la) * sin(dlon / 2)^2
  D <- 2 * 6371 * asin(pmin(1, sqrt(a)))
  dim(D) <- dim(a); D
}

# k-nearest-neighbour W from coordinates (lon/lat in degrees, or planar x/y)
W_knn <- function(lon, lat, k = 5, geodesic = TRUE) {
  D <- if (geodesic) haversine_km(lon, lat) else as.matrix(dist(cbind(lon, lat)))
  n <- nrow(D); W <- matrix(0, n, n)
  for (i in seq_len(n)) W[i, order(D[i, ])[2:(k + 1)]] <- 1
  row_standardize(W)
}

# inverse-distance W with optional cutoff (km)
W_invdist <- function(lon, lat, alpha = 1, cutoff = Inf, geodesic = TRUE) {
  D <- if (geodesic) haversine_km(lon, lat) else as.matrix(dist(cbind(lon, lat)))
  W <- ifelse(D > 0 & D <= cutoff, 1 / D^alpha, 0)
  row_standardize(W)
}

# W from a CSV n x n matrix whose first column holds the ids (same order as header)
W_from_csv <- function(path, ids) {
  M <- read.csv(path, check.names = FALSE)
  rn <- as.character(M[[1]]); M <- as.matrix(M[, -1]); rownames(M) <- rn
  M <- M[as.character(ids), as.character(ids)]
  diag(M) <- 0
  row_standardize(M)
}

# ---- Data -------------------------------------------------------------------
# Expected long panel: one row per (id, year); balanced.
load_panel <- function(path, cfg) {
  d <- read.csv(path, stringsAsFactors = FALSE)
  need <- c(cfg$id_var, cfg$time_var, cfg$x_vars, cfg$y_var, cfg$b_var)
  miss <- setdiff(need, names(d))
  if (length(miss)) stop("Missing columns: ", paste(miss, collapse = ", "))
  d <- d[order(d[[cfg$time_var]], d[[cfg$id_var]]), ]
  tab <- table(d[[cfg$id_var]])
  if (length(unique(tab)) != 1) stop("Panel is unbalanced; balance it first.")
  if (any(d[, c(cfg$x_vars, cfg$y_var, cfg$b_var)] <= 0))
    stop("All inputs/outputs must be strictly positive (logs are taken).")
  d
}

# ---- Simulated panel with a known SDM data-generating process ---------------
simulate_panel <- function(n = 40, Tn = 10, seed = 1,
                           rho = 0.30,
                           beta  = c(K = 0.35, L = 0.40, E = 0.15),
                           theta = c(K = 0.12, L = 0.05, E = -0.06),
                           rho_b = 0.20,
                           beta_b  = c(K = 0.10, L = 0.05, E = 0.85),
                           theta_b = c(K = 0.00, L = 0.00, E = 0.10)) {
  set.seed(seed)
  lon <- runif(n, 102, 109.5); lat <- runif(n, 8.5, 23.4)   # Vietnam-like box
  W <- W_knn(lon, lat, k = 5)
  A_inv   <- solve(diag(n) - rho * W)
  A_inv_b <- solve(diag(n) - rho_b * W)
  mu  <- rnorm(n, 0, 0.3); mub <- rnorm(n, 0, 0.2)
  base <- cbind(K = rnorm(n, 3, 0.6), L = rnorm(n, 2, 0.5), E = rnorm(n, 1.5, 0.5))
  out <- vector("list", Tn)
  for (t in seq_len(Tn)) {
    lnX <- base + 0.04 * t + matrix(rnorm(n * 3, 0, 0.25), n, 3)
    u   <- abs(rnorm(n, 0, 0.15))                     # inefficiency
    lny <- A_inv %*% (lnX %*% beta + W %*% lnX %*% theta + mu + 0.02 * t +
                        rnorm(n, 0, 0.05) - u)
    lnb <- A_inv_b %*% (lnX %*% beta_b + W %*% lnX %*% theta_b + mub -
                          0.01 * t + rnorm(n, 0, 0.05))
    out[[t]] <- data.frame(id = sprintf("P%03d", 1:n), year = 2010 + t,
                           K = exp(lnX[, 1]), L = exp(lnX[, 2]), E = exp(lnX[, 3]),
                           Y = exp(lny[, 1]), CO2 = exp(lnb[, 1]),
                           lon = lon, lat = lat)
  }
  list(data = do.call(rbind, out), W = W,
       truth = list(rho = rho, beta = beta, theta = theta,
                    rho_b = rho_b, beta_b = beta_b, theta_b = theta_b))
}

# multivariate normal draws without MASS
rmvn <- function(nd, mu, Sigma) {
  R <- tryCatch(chol(Sigma), error = function(e) {
    ev <- eigen((Sigma + t(Sigma)) / 2, symmetric = TRUE)
    diag(sqrt(pmax(ev$values, 1e-12))) %*% t(ev$vectors)
  })
  sweep(matrix(rnorm(nd * length(mu)), nd) %*% R, 2, mu, "+")
}
