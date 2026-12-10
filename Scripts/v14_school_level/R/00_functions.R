################################################################################
# v14: school-level conditional logit with one constant per school.
# Estimator, standard errors and spline basis.
#
# The choice of student i among the schools within 30 km of the home:
#   U_is = ASC_s + f(d_is) + z_i' Gamma w_s + e_is
# with z_i = (Basque at home, socio-economic index) and
# w_s = (private, share of model D, share of model A). Everything that is a
# property of the school alone is absorbed by ASC_s.
#
# Sourced by the other scripts. Run them from Scripts/v14_school_level.
################################################################################

suppressPackageStartupMessages({
  library(Matrix)
  library(splines)
})

progress <- function(...) {
  cat(format(Sys.time(), "%H:%M:%S"), " ", ..., "\n", sep = "")
  flush.console()
}

haversine_km <- function(lat1, lon1, lat2, lon2) {
  earth_radius <- 6371.0088
  r <- pi / 180
  h <- sin((lat2 - lat1) * r / 2)^2 +
    cos(lat1 * r) * cos(lat2 * r) * sin((lon2 - lon1) * r / 2)^2
  2 * earth_radius * asin(pmin(1, sqrt(h)))
}

group_max <- function(v, g) {
  # rows are sorted by g
  m <- tapply(v, g, max)
  as.numeric(m)
}

################################################################################
# Conditional logit with a fixed effect per alternative
#
# Arguments: i (student, 1..n, sorted), s (school, 1..S), y (1 for the chosen
# row), X (row-level covariates with a common coefficient), base (school whose
# constant is fixed at zero), cluster (one value per student).
# Full Newton-Raphson on all parameters, using the block structure of the
# information matrix, so the constants are estimated jointly with the slopes and
# the variance matrix is the full one.
################################################################################

clogit_fe <- function(i, s, y, X, S, base, cluster = NULL, start = NULL,
                      max_iter = 200, tol = 1e-10, verbose = FALSE, return_score = FALSE) {
  X <- as.matrix(X)
  n <- max(i)
  K <- ncol(X)
  free <- setdiff(seq_len(S), base)
  chosen_s <- s[y == 1]
  count_s <- tabulate(chosen_s, nbins = S)
  if (any(count_s == 0)) stop("Every school must be chosen at least once.")

  beta <- if (is.null(start$beta)) rep(0, K) else start$beta
  delta <- if (is.null(start$delta)) log(count_s) - log(count_s[base]) else start$delta
  delta[base] <- 0

  loglik_at <- function(beta, delta) {
    v <- as.numeric(X %*% beta) + delta[s]
    v <- v - group_max(v, i)[i]
    e <- exp(v)
    den <- as.numeric(rowsum(e, i, reorder = FALSE))
    p <- e / den[i]
    list(p = p, ll = sum(log(p[y == 1])))
  }

  information <- function(p) {
    pX <- p * X
    xbar <- rowsum(pX, i, reorder = FALSE)
    I_bb <- crossprod(X, pX) - crossprod(xbar)
    A <- rowsum(pX, s, reorder = TRUE)
    Bm <- rowsum(xbar[i, , drop = FALSE] * p, s, reorder = TRUE)
    I_bd <- t(A - Bm)
    P <- sparseMatrix(i = i, j = s, x = p, dims = c(n, S))
    pred <- as.numeric(rowsum(p, s, reorder = TRUE))
    I_dd <- diag(pred) - as.matrix(crossprod(P))
    rbind(cbind(I_bb, I_bd[, free, drop = FALSE]),
          cbind(t(I_bd[, free, drop = FALSE]), I_dd[free, free, drop = FALSE]))
  }

  cur <- loglik_at(beta, delta)
  converged <- FALSE
  for (it in seq_len(max_iter)) {
    r <- y - cur$p
    g <- c(as.numeric(crossprod(X, r)), as.numeric(rowsum(r, s, reorder = TRUE))[free])
    info <- information(cur$p)
    # Newton step; if the information is numerically singular far from the
    # optimum, fall back to a damped (Levenberg-Marquardt) step.
    step <- tryCatch(solve(info, g), error = function(e) NULL)
    lambda <- 1e-8 * mean(diag(info))
    while (is.null(step)) {
      step <- tryCatch(solve(info + diag(lambda, nrow(info)), g), error = function(e) NULL)
      lambda <- lambda * 10
    }
    decrement <- sum(g * step)
    if (verbose) progress("iter ", it, " ll ", format(cur$ll, digits = 12), " decrement ", signif(decrement, 3))
    if (decrement < tol) {
      converged <- TRUE
      break
    }
    t <- 1
    repeat {
      nb <- beta + t * step[seq_len(K)]
      nd <- delta
      nd[free] <- delta[free] + t * step[-seq_len(K)]
      new <- loglik_at(nb, nd)
      if (is.finite(new$ll) && new$ll >= cur$ll - 1e-10) break
      t <- t / 2
      if (t < 1e-8) stop("Line search failed.")
    }
    beta <- nb
    delta <- nd
    cur <- new
  }
  if (!converged) warning("Newton-Raphson did not converge.")

  # Final information and variances at the optimum
  r <- y - cur$p
  g <- c(as.numeric(crossprod(X, r)), as.numeric(rowsum(r, s, reorder = TRUE))[free])
  info <- information(cur$p)
  info_inv <- solve(info)
  score_b <- rowsum(r * X, i, reorder = FALSE)
  R <- sparseMatrix(i = i, j = s, x = r, dims = c(n, S))
  score <- cbind(score_b, as.matrix(R[, free, drop = FALSE]))
  meat_robust <- crossprod(score) * n / (n - 1)
  V_model <- info_inv
  V_robust <- info_inv %*% meat_robust %*% info_inv
  V_cluster <- NULL
  if (!is.null(cluster)) {
    cs <- rowsum(score, cluster)
    G <- nrow(cs)
    meat_cluster <- crossprod(cs) * G / (G - 1)
    V_cluster <- info_inv %*% meat_cluster %*% info_inv
  }
  names_b <- colnames(X)
  idx <- seq_len(K)
  list(
    beta = setNames(beta, names_b), delta = delta,
    loglik = cur$ll, n = n, S = S, K = K, n_params = K + length(free),
    converged = converged, iterations = it, max_abs_gradient = max(abs(g)),
    V_model = V_model[idx, idx, drop = FALSE],
    V_robust = V_robust[idx, idx, drop = FALSE],
    V_cluster = if (is.null(V_cluster)) NULL else V_cluster[idx, idx, drop = FALSE],
    p = cur$p,
    # Optional: per-student scores on all free parameters and the inverse
    # information, so that other cluster definitions can be applied afterwards
    # (see sandwich_vcov below).
    score = if (return_score) score else NULL,
    info_inv = if (return_score) info_inv else NULL
  )
}

# Sandwich covariance of the slope parameters for an arbitrary clustering of
# students, from the scores kept by clogit_fe(..., return_score = TRUE), with
# the small-sample factor G / (G - 1). Two-way clustering (Cameron, Gelbach and
# Miller, 2011): V(a) + V(b) - V(a and b).
sandwich_vcov <- function(fit, cluster) {
  stopifnot(!is.null(fit$score), length(cluster) == nrow(fit$score))
  cs <- rowsum(fit$score, cluster)
  G <- nrow(cs)
  V <- fit$info_inv %*% (crossprod(cs) * G / (G - 1)) %*% fit$info_inv
  idx <- seq_len(fit$K)
  structure(V[idx, idx, drop = FALSE], n_clusters = G)
}
sandwich_vcov_twoway <- function(fit, a, b) {
  Va <- sandwich_vcov(fit, a); Vb <- sandwich_vcov(fit, b)
  Vab <- sandwich_vcov(fit, paste(a, b))
  V <- Va + Vb - Vab
  # guard against a non positive semi-definite result
  e <- eigen(V, symmetric = TRUE)
  if (min(e$values) < 0) V <- e$vectors %*% diag(pmax(e$values, 0)) %*% t(e$vectors)
  dimnames(V) <- dimnames(Va)
  V
}

# Constants only: the likelihood of the school shares, by the fixed point
# delta <- delta + log(observed) - log(predicted).
clogit_asc_only <- function(i, s, y, S, base, tol = 1e-12, max_iter = 5000) {
  count_s <- tabulate(s[y == 1], nbins = S)
  delta <- log(count_s) - log(count_s[base])
  for (it in seq_len(max_iter)) {
    v <- delta[s]
    v <- v - group_max(v, i)[i]
    e <- exp(v)
    den <- as.numeric(rowsum(e, i, reorder = FALSE))
    p <- e / den[i]
    pred <- as.numeric(rowsum(p, s, reorder = TRUE))
    step <- log(count_s) - log(pred)
    delta <- delta + step
    delta <- delta - delta[base]
    if (max(abs(step)) < tol) break
  }
  list(loglik = sum(log(p[y == 1])), delta = delta, n_params = S - 1, iterations = it)
}

# Log-likelihood of held-out students at given parameters.
heldout_loglik <- function(i, s, y, X, beta, delta) {
  v <- as.numeric(as.matrix(X) %*% beta) + delta[s]
  v <- v - group_max(v, i)[i]
  e <- exp(v)
  den <- as.numeric(rowsum(e, i, reorder = FALSE))
  p <- e / den[i]
  log(p[y == 1])
}

coef_table <- function(fit, wave, model) {
  se_m <- sqrt(diag(fit$V_model))
  se_r <- sqrt(diag(fit$V_robust))
  se_c <- if (is.null(fit$V_cluster)) NA else sqrt(diag(fit$V_cluster))
  data.frame(
    wave = wave, model = model, term = names(fit$beta), estimate = unname(fit$beta),
    se_model = se_m, se_robust = se_r, se_cluster = se_c,
    z_cluster = unname(fit$beta) / se_c,
    p_cluster = 2 * pnorm(-abs(unname(fit$beta) / se_c)),
    stringsAsFactors = FALSE
  )
}

wald_test <- function(fit, terms, V = fit$V_cluster) {
  b <- fit$beta[terms]
  v <- V[terms, terms, drop = FALSE]
  stat <- as.numeric(t(b) %*% solve(v, b))
  c(chisq = stat, df = length(terms), p = pchisq(stat, length(terms), lower.tail = FALSE))
}

################################################################################
# Spline basis for the distance: natural cubic spline in x = log(1 + km),
# written as x plus (B - 1) directions orthogonal to (1, x), so that B = 1 is
# the logarithmic form and the curvature beyond it is a joint test on the
# remaining columns. Knots are common to both waves.
################################################################################

make_spline_basis <- function(x_ref, B, boundary) {
  if (B == 1) {
    return(list(B = 1, transform = function(x) matrix(x, ncol = 1, dimnames = list(NULL, "dist_log"))))
  }
  probs <- seq_len(B - 1) / B
  knots <- unname(quantile(x_ref, probs))
  N_ref <- ns(x_ref, knots = knots, Boundary.knots = boundary)
  Z_ref <- cbind(1, x_ref)
  proj <- solve(crossprod(Z_ref), crossprod(Z_ref, N_ref))
  R_ref <- N_ref - Z_ref %*% proj
  sv <- svd(R_ref)
  rot <- sv$v[, seq_len(B - 1), drop = FALSE] / rep(sv$d[seq_len(B - 1)], each = ncol(R_ref)) * sqrt(nrow(R_ref))
  transform <- function(x) {
    N <- ns(x, knots = knots, Boundary.knots = boundary)
    R <- N - cbind(1, x) %*% proj
    U <- R %*% rot
    out <- cbind(x, U)
    colnames(out) <- c("dist_log", paste0("dist_curv", seq_len(B - 1)))
    out
  }
  list(B = B, knots = knots, boundary = boundary, transform = transform)
}

################################################################################
# Family x school interactions (revision of 4 November 2026). The language
# model of a school is described by three dummies: the school offers model D,
# offers model B, offers model A (at least one of its students in the grade is
# enrolled in that model). Each is interacted with Basque at home and with the
# socio-economic index, as is ownership (private). Since every school has its
# own ASC, the dummies enter only through these interactions, and all three are
# identified because a school can offer one, two or three models.
################################################################################
school_interactions <- function(L) {
  with(L, cbind(
    basque_x_private = basque * private, basque_x_offerD = basque * offer_D,
    basque_x_offerB = basque * offer_B, basque_x_offerA = basque * offer_A,
    ses_x_private = isec * private, ses_x_offerD = isec * offer_D,
    ses_x_offerB = isec * offer_B, ses_x_offerA = isec * offer_A))
}
