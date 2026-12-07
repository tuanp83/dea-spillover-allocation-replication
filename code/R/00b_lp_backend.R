# =============================================================================
# 00b_lp_backend.R — one LP interface, three solvers
#   "highs"   (recommended: fast, robust on degenerate DEA LPs)
#   "glpk"    (Rglpk)
#   "lpsolve" (lpSolve; can stall on highly degenerate centralized-DEA LPs)
# Variables are >= 0 except those listed in `free`. Constraints given as
# triplets (row, col, value).
# Returns status = "optimal" | "infeasible" | "error". Callers must not treat
# "error" as an answer: it means the solver did not settle the problem.
# =============================================================================

lp_backend <- function(pref = getOption("g6.solver", "auto")) {
  if (pref != "auto") return(pref)
  for (s in c("highs", "glpk", "lpsolve")) {
    pkg <- c(highs = "highs", glpk = "Rglpk", lpsolve = "lpSolve")[[s]]
    if (requireNamespace(pkg, quietly = TRUE)) return(s)
  }
  stop("Install one LP solver: install.packages('highs')  (or 'Rglpk' / 'lpSolve')")
}

lp_result <- function(status, msg, x = NULL, obj = NA_real_)
  list(ok = status == "optimal", status = status, msg = msg, x = x, obj = obj)

solve_lp <- function(obj, trip, dir, rhs, maximize = TRUE, solver = lp_backend(), free = integer()) {
  nv <- length(obj); nr <- length(rhs)
  trip <- trip[abs(trip[, 3]) > 1e-9, , drop = FALSE]   # drop numerical dust
  if (solver == "highs") {
    A <- Matrix::sparseMatrix(i = trip[, 1], j = trip[, 2], x = trip[, 3], dims = c(nr, nv))
    lhs <- ifelse(dir == "<=", -Inf, rhs); uhs <- ifelse(dir == ">=", Inf, rhs)
    lower <- rep(0, nv); lower[free] <- -Inf
    go <- function(...) highs::highs_solve(L = obj, lower = lower, upper = rep(Inf, nv), A = A,
                                           lhs = lhs, rhs = uhs, maximum = maximize,
                                           control = highs::highs_control(threads = 1L, ...))
    s <- go()
    # Presolve can stop short on degenerate LPs; let the plain simplex settle it.
    if (!s$status_message %in% c("Optimal", "Infeasible")) s <- go(presolve = "off")
    if (identical(s$status_message, "Optimal"))
      return(lp_result("optimal", "Optimal", s$primal_solution, s$objective_value))
    return(lp_result(if (identical(s$status_message, "Infeasible")) "infeasible" else "error", s$status_message))
  }
  if (solver == "glpk") {
    A <- slam::simple_triplet_matrix(trip[, 1], trip[, 2], trip[, 3], nrow = nr, ncol = nv)
    bd <- if (length(free)) list(lower = list(ind = as.integer(free), val = rep(-Inf, length(free))))
    s <- Rglpk::Rglpk_solve_LP(obj, A, ifelse(dir == "=", "==", dir), rhs, bounds = bd, max = maximize)
    if (s$status == 0) return(lp_result("optimal", "Optimal", s$solution, s$optimum))
    return(lp_result("error", paste("GLPK status", s$status)))
  }
  # lpSolve has no free variables: split each one into a difference of two columns
  neg <- seq_along(free) + nv
  if (length(free)) {
    hit <- trip[, 2] %in% free
    tn <- trip[hit, , drop = FALSE]
    tn[, 2] <- neg[match(tn[, 2], free)]; tn[, 3] <- -tn[, 3]
    trip <- rbind(trip, tn)
  }
  s <- lpSolve::lp(if (maximize) "max" else "min", c(obj, -obj[free]), const.dir = dir,
                   const.rhs = rhs, dense.const = trip, timeout = 60L)
  if (s$status == 0) {
    x <- s$solution[seq_len(nv)]; x[free] <- x[free] - s$solution[neg]
    return(lp_result("optimal", "Optimal", x, s$objval))
  }
  lp_result(if (s$status == 2) "infeasible" else "error", paste("lpSolve status", s$status))
}
