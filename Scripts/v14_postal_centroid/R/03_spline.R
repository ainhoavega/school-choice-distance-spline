################################################################################
# v14 step 3: the distance as a natural cubic spline in log(1 + km), with the
# interactions of step 2 unchanged, each wave separately.
#
# B = 1 is the logarithmic model of step 2. For B > 1 the basis is written as
# log(1 + km) plus (B - 1) directions orthogonal to (1, log(1 + km)), so the
# curvature beyond the logarithm is a joint test on those directions. Interior
# knots at quantiles of log(1 + distance to the school attended), pooled over
# both waves; boundary knots at 0 and log(1 + 30).
#
# B is chosen by 5-fold cross-validation over students (held-out log-likelihood
# per student). Students whose school is chosen by nobody in the training folds
# cannot be scored and are left out of every comparison in that fold.
#
# Run from Scripts/v14_postal_centroid:  Rscript R/03_spline.R   (about 45 min, 2 cores)
# Produces: Output/v14_spline_cv.csv, v14_spline_cv_folds.csv, v14_spline_fit.csv,
#           v14_spline_coefficients.csv, v14_spline_tests.csv, v14_spline_curve.csv,
#           v14_spline_knots.csv, v14_spline.log
################################################################################

source("R/00_functions.R")
library(parallel)
sink("Output/v14_spline.log", split = TRUE)
writeLines(capture.output(sessionInfo()), "Output/v14_sessionInfo_03.txt")

B_grid <- as.integer(strsplit(Sys.getenv("V14_B_GRID", "1,2,3,4,5,6,7,8,9,10,11,12"), ",")[[1]])
n_folds <- 5
seed_cv <- 20261102
cores <- as.integer(Sys.getenv("V14_CORES", "2"))

waves <- c(2015, 2017)
data_w <- lapply(waves, function(w) readRDS(sprintf("Output/v14_long_%d.rds", w)))
names(data_w) <- waves

x_chosen <- unlist(lapply(data_w, function(d) log1p(d$long$dist[d$long$y == 1])))
boundary <- c(0, log1p(data_w[[1]]$radius_km))
bases <- lapply(B_grid, function(B) make_spline_basis(x_chosen, B, boundary))
names(bases) <- B_grid
write.csv(do.call(rbind, lapply(bases, function(b) data.frame(
  B = b$B, knot = if (b$B == 1) NA else b$knots,
  knot_km = if (b$B == 1) NA else expm1(b$knots)))), "Output/v14_spline_knots.csv", row.names = FALSE)

interaction_columns <- function(L) school_interactions(L)
design <- function(L, B, bs = bases) cbind(bs[[as.character(B)]]$transform(log1p(L$dist)), interaction_columns(L))

# Fold of each student, fixed across B
folds <- lapply(data_w, function(d) {
  set.seed(seed_cv)
  sample(rep(seq_len(n_folds), length.out = max(d$long$i)))
})

# Bases used inside fold k: knots and orthogonalization are rebuilt from the
# chosen distances of the training students only (both waves pooled, fold k
# left out in both), so that the held-out students play no role in the basis
# that is evaluated on them (revision of 3 November 2026; before it, the basis
# of the full sample was used in every fold).
fold_bases <- lapply(seq_len(n_folds), function(k) {
  xk <- unlist(lapply(names(data_w), function(w) {
    L <- data_w[[w]]$long
    log1p(L$dist[L$y == 1 & folds[[w]][L$i] != k])
  }))
  b <- lapply(B_grid, function(B) make_spline_basis(xk, B, boundary))
  names(b) <- B_grid
  b
})

# Warm start for B > 1 from the logarithmic fit (B = 1), curvature terms at zero.
warm_start <- function(fit1, X) {
  beta <- setNames(rep(0, ncol(X)), colnames(X))
  common <- intersect(names(fit1$beta), colnames(X))
  beta[common] <- fit1$beta[common]
  list(beta = unname(beta), delta = fit1$delta)
}

# One task per wave and fold: every B is fitted on the same training students.
cv_task <- function(task) {
  w <- as.character(task$wave); k <- task$fold
  L <- data_w[[w]]$long
  f <- folds[[w]]
  train <- f[L$i] != k
  Lt <- L[train, ]
  used <- sort(unique(Lt$s[Lt$y == 1]))
  Lt <- Lt[Lt$s %in% used, ]
  Lt$s <- match(Lt$s, used)
  Lt$i <- match(Lt$i, unique(Lt$i))
  S <- length(used)
  base <- which.max(tabulate(Lt$s[Lt$y == 1], nbins = S))
  Lh <- L[!train, ]
  n_heldout <- sum(Lh$y)
  scorable_students <- unique(Lh$i[Lh$y == 1 & Lh$s %in% used])
  Lh <- Lh[Lh$i %in% scorable_students & Lh$s %in% used, ]
  Lh$s <- match(Lh$s, used)
  Lh$i <- match(Lh$i, unique(Lh$i))
  out <- list(); fit1 <- NULL
  for (B in B_grid) {
    Xt <- design(Lt, B, fold_bases[[k]])
    start <- if (is.null(fit1)) NULL else warm_start(fit1, Xt)
    fit <- clogit_fe(Lt$i, Lt$s, Lt$y, Xt, S, base, start = start)
    if (B == 1) fit1 <- fit
    ll <- heldout_loglik(Lh$i, Lh$s, Lh$y, design(Lh, B, fold_bases[[k]]), fit$beta, fit$delta)
    out[[length(out) + 1]] <- data.frame(wave = task$wave, B = B, fold = k, n_heldout = n_heldout,
      n_scored = length(ll), heldout_ll = sum(ll), converged = fit$converged)
  }
  do.call(rbind, out)
}

tasks <- list()
for (w in waves) for (k in seq_len(n_folds)) tasks[[length(tasks) + 1]] <- list(wave = w, fold = k)
progress("Cross-validation: ", length(tasks), " wave-by-fold tasks of ", length(B_grid), " fits each, on ", cores, " cores")
cv_folds <- mclapply(tasks, cv_task, mc.cores = cores, mc.preschedule = FALSE)
bad <- !vapply(cv_folds, is.data.frame, logical(1))
if (any(bad)) { print(cv_folds[bad]); stop("Cross-validation tasks failed.") }
cv_folds <- do.call(rbind, cv_folds)
write.csv(cv_folds, "Output/v14_spline_cv_folds.csv", row.names = FALSE)

# Same students scored for every B within a wave and fold
stopifnot(all(tapply(cv_folds$n_scored, paste(cv_folds$wave, cv_folds$fold), function(z) length(unique(z))) == 1))
cv <- aggregate(cbind(heldout_ll, n_scored) ~ wave + B, data = cv_folds, FUN = sum)
cv$ll_per_student <- cv$heldout_ll / cv$n_scored
both <- aggregate(cbind(heldout_ll, n_scored) ~ B, data = cv_folds, FUN = sum)
both$wave <- "both"; both$ll_per_student <- both$heldout_ll / both$n_scored
cv <- rbind(cv, both[, names(cv)])
write.csv(cv, "Output/v14_spline_cv.csv", row.names = FALSE)
print(cv, digits = 8)
B_star <- both$B[which.max(both$ll_per_student)]
progress("Selected B (both waves pooled in the criterion): ", B_star)

# Full-sample fits for every B, one task per wave with warm starts
full_task <- function(w) {
  d <- data_w[[as.character(w)]]; L <- d$long; S <- nrow(d$schools)
  base <- which.max(tabulate(L$s[L$y == 1], nbins = S))
  cluster <- d$students$schoolID[order(d$students$i)]
  res <- list(); fit1 <- NULL
  for (B in B_grid) {
    X <- design(L, B)
    start <- if (is.null(fit1)) NULL else warm_start(fit1, X)
    fit <- clogit_fe(L$i, L$s, L$y, X, S, base, cluster = cluster, start = start)
    fit$p <- NULL
    if (B == 1) fit1 <- fit
    res[[length(res) + 1]] <- list(wave = w, B = B, fit = fit)
  }
  res
}
full <- do.call(c, mclapply(waves, full_task, mc.cores = cores))
saveRDS(full, "Output/v14_spline_full_fits.rds")

fit_tab <- do.call(rbind, lapply(full, function(r) data.frame(
  wave = r$wave, B = r$B, n_students = r$fit$n, n_params = r$fit$n_params,
  loglik = r$fit$loglik, converged = r$fit$converged,
  max_abs_gradient = r$fit$max_abs_gradient)))
fit_tab$aic <- -2 * fit_tab$loglik + 2 * fit_tab$n_params
fit_tab$bic <- -2 * fit_tab$loglik + log(fit_tab$n_students) * fit_tab$n_params
write.csv(fit_tab, "Output/v14_spline_fit.csv", row.names = FALSE)
print(fit_tab, digits = 8)

coefs <- do.call(rbind, lapply(full, function(r) coef_table(r$fit, r$wave, paste0("spline_B", r$B))))
write.csv(coefs, "Output/v14_spline_coefficients.csv", row.names = FALSE)

tests <- do.call(rbind, lapply(full, function(r) {
  b <- r$fit$beta
  out <- list()
  curv <- grep("^dist_curv", names(b), value = TRUE)
  if (length(curv) > 0) out[[1]] <- data.frame(block = "curvature beyond log(1+km)",
    t(wald_test(r$fit, curv)), check.names = FALSE)
  out[[length(out) + 1]] <- data.frame(block = "Basque at home",
    t(wald_test(r$fit, grep("^basque_x_", names(b), value = TRUE))), check.names = FALSE)
  out[[length(out) + 1]] <- data.frame(block = "SES index",
    t(wald_test(r$fit, grep("^ses_x_", names(b), value = TRUE))), check.names = FALSE)
  cbind(wave = r$wave, B = r$B, do.call(rbind, out))
}))
write.csv(tests, "Output/v14_spline_tests.csv", row.names = FALSE)
print(tests, digits = 4)

# Distance curve f(d) - f(1 km) with a 95% pointwise band (clustered), for the
# selected B and for B = 1, both waves.
grid_km <- exp(seq(log(0.05), log(30), length.out = 200))
curve <- do.call(rbind, lapply(full, function(r) {
  if (!(r$B %in% c(1, 5, 9, B_star))) return(NULL)
  tf <- bases[[as.character(r$B)]]$transform
  G <- tf(log1p(grid_km)) - matrix(tf(log1p(1)), length(grid_km), r$B, byrow = TRUE)
  terms <- colnames(G)
  est <- as.numeric(G %*% r$fit$beta[terms])
  se <- sqrt(rowSums((G %*% r$fit$V_cluster[terms, terms, drop = FALSE]) * G))
  data.frame(wave = r$wave, B = r$B, km = grid_km, f = est, lower = est - 1.96 * se, upper = est + 1.96 * se)
}))
write.csv(curve, "Output/v14_spline_curve.csv", row.names = FALSE)
sink()
