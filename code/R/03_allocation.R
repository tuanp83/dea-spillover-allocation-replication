# =============================================================================
# 03_allocation.R — Spillover-augmented centralized DEA (resource reallocation)
#
# Planner chooses, for every province r: lambda_r (peer weights), new inputs
# xh_r, new good output yh_r, new bad output bh_r, plus a common expansion
# factor beta (aggregate directional distance, direction (Y, -B)).
#
#  max beta
#  s.t. for each r:
#    sum_j lambda_rj x_kj                     <= xh_kr                 (k = 1..m)
#    yh_r <= sum_j lambda_rj y_j + sum_k sum_s My_k[r,s] (xh_ks - x_ks)   (A)
#    bh_r  = sum_j lambda_rj b_j + sum_k sum_s Mb_k[r,s] (xh_ks - x_ks)   (B)
#    sum_j lambda_rj = 1                                                  (VRS)
#    yh_r >= y_r                                     (optional: no province loses)
#  aggregate:
#    sum_r xh_kr <= sum_r x_kr                         (reallocatable inputs)
#    (1-delta) x_kr <= xh_kr <= (1+delta) x_kr          (mobility bounds)
#    xh_kr = x_kr                                       (non-reallocatable inputs)
#    sum_r yh_r >= (1 + beta) Y ,  sum_r bh_r <= (1 - beta) B
#
# (A),(B): neighbours' input changes shift r's attainable output, through the
# OFF-DIAGONAL part of the SDM impact matrix converted to levels:
#    My_k[r,s] = S_k[r,s] * y_r / x_ks  (r != s);  own effect is left to DEA.
# Setting My = Mb = 0 gives the classical centralized DEA (Lozano & Villa 2004)
# -> the "spatially blind" planner.
#
# beta is a free variable: a plan evaluated under spillovers may lower the
# objective, and beta >= 0 would turn that into a false infeasibility.
# Use plan_alloc() and eval_plan() rather than centralized_alloc() directly:
# a failed plan then stops the run instead of being re-solved as a free plan.
# =============================================================================

level_spillover <- function(S_list, z, X) {
  lapply(seq_along(S_list), function(k) {
    M <- S_list[[k]] * outer(z, 1 / X[, k]); diag(M) <- 0; M
  })
}
zero_spill <- function(n, m) replicate(m, matrix(0, n, n), simplify = FALSE)
# Optional planning restrictions, read from options() so every caller (plans, evaluation,
# PoSI interval, Monte Carlo) uses the same LP:
#   g6.lock : logical n-vector; TRUE rows keep their reallocatable inputs fixed
#   g6.peer : logical n x n matrix; peer[r, j] = FALSE forbids unit j in r's DEA reference set
opt_lock <- function(n) { l <- getOption("g6.lock"); if (is.null(l)) rep(FALSE, n) else as.logical(l) }
opt_peer <- function(n) getOption("g6.peer")

centralized_alloc <- function(X, y, b, My, Mb, realloc, delta = 0.2,
                              individual_rationality = TRUE, fix_x = NULL,
                              tiebreak = TRUE, tol = 1e-7) {
  X <- as.matrix(X); n <- nrow(X); m <- ncol(X)
  if (is.character(realloc)) realloc <- colnames(X) %in% realloc
  sx <- colMeans(X); sy <- mean(y); sb <- mean(b)
  Xs <- sweep(X, 2, sx, "/"); ys <- y / sy; bs <- b / sb
  Mys <- lapply(1:m, function(k) My[[k]] * sx[k] / sy)   # rescale to scaled units
  Mbs <- lapply(1:m, function(k) Mb[[k]] * sx[k] / sb)
  blk <- n + m + 2; ib <- n * blk + 1; nv <- ib + 2 * n * m
  idp <- function(r, k) ib + (r - 1) * m + k          # |xh - x| = d+ + d-
  idm <- function(r, k) ib + n * m + (r - 1) * m + k
  il <- function(r) (r - 1) * blk + 1:n
  ix <- function(r, k) (r - 1) * blk + n + k
  iy <- function(r) (r - 1) * blk + n + m + 1
  ibd <- function(r) (r - 1) * blk + n + m + 2

  ri <- ci <- vv <- list(); dir <- character(); rhs <- numeric(); row <- 0
  add <- function(cols, vals, d, r) {
    row <<- row + 1
    ri[[row]] <<- rep(row, length(cols)); ci[[row]] <<- cols; vv[[row]] <<- vals
    dir[row] <<- d; rhs[row] <<- r
  }
  xcols_all <- function(k) vapply(1:n, ix, numeric(1), k = k)
  lock <- opt_lock(n); peer <- opt_peer(n)
  for (r in 1:n) {
    for (k in 1:m) add(c(il(r), ix(r, k)), c(Xs[, k], -1), "<=", 0)
    # (A)
    cA <- c(iy(r), il(r)); vA <- c(1, -ys); rA <- 0
    for (k in 1:m) if (any(Mys[[k]][r, ] != 0)) {
      cA <- c(cA, xcols_all(k)); vA <- c(vA, -Mys[[k]][r, ])
      rA <- rA - sum(Mys[[k]][r, ] * Xs[, k])
    }
    add(cA, vA, "<=", rA)
    # (B)
    cB <- c(ibd(r), il(r)); vB <- c(1, -bs); rB <- 0
    for (k in 1:m) if (any(Mbs[[k]][r, ] != 0)) {
      cB <- c(cB, xcols_all(k)); vB <- c(vB, -Mbs[[k]][r, ])
      rB <- rB - sum(Mbs[[k]][r, ] * Xs[, k])
    }
    add(cB, vB, "=", rB)
    add(il(r), rep(1, n), "=", 1)
    if (!is.null(peer)) for (j in which(!peer[r, ])) add(il(r)[j], 1, "=", 0)
    if (individual_rationality) add(iy(r), 1, ">=", ys[r])
    for (k in 1:m) add(c(ix(r, k), idp(r, k), idm(r, k)), c(1, -1, 1), "=", Xs[r, k])
    for (k in 1:m) {
      if (!is.null(fix_x)) {
        add(ix(r, k), 1, "=", fix_x[r, k] / sx[k])
      } else if (realloc[k] && !lock[r]) {
        add(ix(r, k), 1, "<=", (1 + delta) * Xs[r, k])
        add(ix(r, k), 1, ">=", (1 - delta) * Xs[r, k])
      } else add(ix(r, k), 1, "=", Xs[r, k])
    }
  }
  if (is.null(fix_x)) for (k in which(realloc)) add(xcols_all(k), rep(1, n), "<=", sum(Xs[, k]))
  add(c(vapply(1:n, iy, numeric(1)), ib), c(rep(1, n), -sum(ys)), ">=", sum(ys))
  add(c(vapply(1:n, ibd, numeric(1)), ib), c(rep(1, n), sum(bs)), "<=", sum(bs))

  dense <- cbind(unlist(ri), unlist(ci), unlist(vv))
  obj <- numeric(nv); obj[ib] <- 1
  sol <- solve_lp(obj, dense, dir, rhs, free = ib)
  if (sol$status == "error") stop("LP solver failed (", lp_backend(), "): ", sol$msg,
                                  ". Install 'highs' if another solver is in use.")
  if (!sol$ok) return(list(status = 1, beta = NA_real_, xh = NULL))
  beta1 <- sol$obj
  # Stage 2 (lexicographic tie-break): among beta-optimal plans pick the least
  # disruptive one, min sum_k,r |xh_kr - x_kr| (scaled). Makes the plan unique
  # in practice, so results do not depend on which vertex the solver returns.
  if (tiebreak && is.null(fix_x)) {
    dense2 <- rbind(dense, c(row + 1, ib, 1))
    obj2 <- numeric(nv); obj2[(ib + 1):nv] <- -1
    sol2 <- solve_lp(obj2, dense2, c(dir, ">="), c(rhs, beta1 - tol), free = ib)
    if (sol2$ok) sol <- sol2 else warning("Tie-break LP failed: ", sol2$msg, "; plan is an arbitrary vertex.")
  }
  s <- sol$x
  xh <- t(vapply(1:n, function(r) s[ix(r, 1:m)], numeric(m))) * rep(sx, each = n)
  colnames(xh) <- colnames(X)
  list(status = 0, beta = beta1,
       xh = xh,
       yh = vapply(1:n, function(r) s[iy(r)], 1) * sy,
       bh = vapply(1:n, function(r) s[ibd(r)], 1) * sb,
       lambda = t(vapply(1:n, function(r) s[il(r)], numeric(n))))
}

# Convenience: build level spillover matrices from an SDM parameter set
spill_from_par <- function(par, W, z, X) {
  level_spillover(impact_mats(par$rho, par$beta, par$theta, W), z, X)
}

# Planning: a failure stops the run unless the caller accepts proven infeasibility
plan_alloc <- function(X, y, b, My, Mb, realloc, delta, ir = FALSE, allow_infeasible = FALSE) {
  p <- centralized_alloc(X, y, b, My, Mb, realloc, delta, ir)
  if (p$status != 0 && !allow_infeasible) stop("Planning LP is infeasible (delta = ", delta, ", IR = ", ir, ").")
  p
}

# Evaluation of a given plan: beta = NA means proven infeasible under this IR mode
# (for IR = TRUE: some province cannot be kept at its observed output).
eval_plan <- function(X, y, b, My, Mb, xh, ir = FALSE) {
  if (is.null(xh)) stop("eval_plan: no plan to evaluate (its planning LP failed).")
  centralized_alloc(X, y, b, My, Mb, colnames(X), 0, ir, xh)
}

# LP over the blind optimal face X^b = {x : M0 reaches v_blind at x}.
#   My = NULL : maximize `obj_x` over X^b, returns a plan (a vertex for random obj_x)
#   My given  : maximize V(x; My, Mb) over X^b, returns the value
blind_face_lp <- function(X, y, b, realloc, delta, ir, v_blind, My = NULL, Mb = NULL,
                          obj_x = NULL, tol = 1e-7) {
  X <- as.matrix(X); n <- nrow(X); m <- ncol(X)
  if (is.character(realloc)) realloc <- colnames(X) %in% realloc
  sx <- colMeans(X); sy <- mean(y); sb <- mean(b)
  Xs <- sweep(X, 2, sx, "/"); ys <- y / sy; bs <- b / sb
  ev <- !is.null(My)
  blk <- n + 2; nb <- if (ev) 2 else 1
  ix <- function(r, k) (r - 1) * m + k
  ofs <- function(a) n * m + (a - 1) * n * blk
  il <- function(a, r) ofs(a) + (r - 1) * blk + 1:n
  iy <- function(a, r) ofs(a) + (r - 1) * blk + n + 1
  ibd <- function(a, r) ofs(a) + (r - 1) * blk + n + 2
  ib <- n * m + nb * n * blk + 1; nv <- ib
  ri <- ci <- vv <- list(); dir <- character(); rhs <- numeric(); row <- 0
  add <- function(cols, vals, d, r) {
    row <<- row + 1
    ri[[row]] <<- rep(row, length(cols)); ci[[row]] <<- cols; vv[[row]] <<- vals
    dir[row] <<- d; rhs[row] <<- r
  }
  lock <- opt_lock(n); peer <- opt_peer(n)
  for (a in seq_len(nb)) for (r in 1:n) {
    for (k in 1:m) add(c(il(a, r), ix(r, k)), c(Xs[, k], -1), "<=", 0)
    cA <- c(iy(a, r), il(a, r)); vA <- c(1, -ys); rA <- 0
    cB <- c(ibd(a, r), il(a, r)); vB <- c(1, -bs); rB <- 0
    if (a == 2) for (k in 1:m) {
      gy <- My[[k]][r, ] * sx[k] / sy; gb <- Mb[[k]][r, ] * sx[k] / sb
      cA <- c(cA, ix(1:n, k)); vA <- c(vA, -gy); rA <- rA - sum(gy * Xs[, k])
      cB <- c(cB, ix(1:n, k)); vB <- c(vB, -gb); rB <- rB - sum(gb * Xs[, k])
    }
    add(cA, vA, "<=", rA); add(cB, vB, "=", rB)
    add(il(a, r), rep(1, n), "=", 1)
    if (!is.null(peer)) for (j in which(!peer[r, ])) add(il(a, r)[j], 1, "=", 0)
    if (ir) add(iy(a, r), 1, ">=", ys[r])
  }
  for (r in 1:n) for (k in 1:m) {
    if (realloc[k] && !lock[r]) {
      add(ix(r, k), 1, "<=", (1 + delta) * Xs[r, k]); add(ix(r, k), 1, ">=", (1 - delta) * Xs[r, k])
    } else add(ix(r, k), 1, "=", Xs[r, k])
  }
  for (k in which(realloc)) add(ix(1:n, k), rep(1, n), "<=", sum(Xs[, k]))
  add(iy(1, 1:n), rep(1, n), ">=", (1 + v_blind - tol) * sum(ys))
  add(ibd(1, 1:n), rep(1, n), "<=", (1 - v_blind + tol) * sum(bs))
  if (ev) {
    add(c(iy(2, 1:n), ib), c(rep(1, n), -sum(ys)), ">=", sum(ys))
    add(c(ibd(2, 1:n), ib), c(rep(1, n), sum(bs)), "<=", sum(bs))
  }
  obj <- numeric(nv)
  if (ev) obj[ib] <- 1 else obj[seq_len(n * m)] <- as.vector(t(obj_x))
  sol <- solve_lp(obj, cbind(unlist(ri), unlist(ci), unlist(vv)), dir, rhs, free = ib)
  if (sol$status == "error") stop("Face LP failed: ", sol$msg)
  if (!sol$ok) return(if (ev) NA_real_ else NULL)
  if (ev) return(sol$obj)
  xh <- t(matrix(sol$x[seq_len(n * m)], m, n)) * rep(sx, each = n)
  colnames(xh) <- colnames(X); xh
}

# PoSI under one IR mode, as an interval over the blind optimal face.
#   posi_point    : the least-disruptive blind plan
#   posi_lo       : exact lower end, V(x^s) - max_{X^b} V (an LP)
#   posi_hi_inner : INNER approximation of the upper end, using n_vertex random
#                   vertices; the true upper end can only be larger
posi_interval <- function(X, y, b, My, Mb, realloc, delta, ir = FALSE, x_s, x_b, v_blind,
                          n_vertex = 20, seed = 1) {
  v_s <- eval_plan(X, y, b, My, Mb, x_s, ir)$beta
  v_b <- eval_plan(X, y, b, My, Mb, x_b, ir)$beta
  v_max <- blind_face_lp(X, y, b, realloc, delta, ir, v_blind, My, Mb)
  # draws come from a local stream so the caller's RNG state stays untouched
  old <- if (exists(".Random.seed", globalenv())) get(".Random.seed", globalenv())
  on.exit(if (!is.null(old)) assign(".Random.seed", old, globalenv()))
  set.seed(seed)
  vs <- vapply(seq_len(n_vertex), function(i) {
    ob <- matrix(runif(length(X), -1, 1), nrow(X), ncol(X))
    xv <- blind_face_lp(X, y, b, realloc, delta, ir, v_blind, obj_x = ob)
    if (is.null(xv)) NA_real_ else eval_plan(X, y, b, My, Mb, xv, ir)$beta
  }, numeric(1))
  n_inf <- sum(is.na(vs))
  # an infeasible blind plan has V = -Inf, so the upper end is unbounded
  v_min <- if (n_inf > 0 || is.na(v_b)) -Inf else min(vs, v_b)
  c(V_spatial = v_s, V_blind = v_b, posi_point = v_s - v_b, posi_lo = v_s - v_max,
    posi_hi_inner = v_s - v_min, vertices_infeasible = n_inf)
}
