################################################################################
# v14 step 11 (revision of 3 November 2026): radius of the choice set on a fixed
# sample of students.
#
# The robustness builds of 20 and 50 km (step 6) change both the radius and the
# estimation sample, since students whose school lies beyond the radius are
# excluded. Here the main specification is estimated on the same students in
# the three builds: those whose school lies within 20 km of the home, who are
# in every build. Only the choice set changes. The spline basis is the one of
# the main sample (boundary knot at 30 km), so with 50 km choice sets the decay
# is linear in log(1 + km) beyond 30 km, which is the extrapolation a natural
# spline imposes.
#
# Needs the builds of step 6:
#   V14_RADIUS=20 V14_TAG=_r20 Rscript R/01_build.R
#   V14_RADIUS=50 V14_TAG=_r50 Rscript R/01_build.R
# Run from Scripts/v14_postal_centroid:  Rscript R/11_radius_fixed_sample.R  (about 20 min, one core; 50 km sets need about 4 GB)
# Produces: Output/v14_radius_fixed_coefficients.csv, Output/v14_radius_fixed_fit.csv
################################################################################

source("R/00_functions.R")
waves <- c(2015, 2017)
main <- lapply(waves, function(w) readRDS(sprintf("Output/v14_long_%d.rds", w)))
x_chosen <- unlist(lapply(main, function(d) log1p(d$long$dist[d$long$y == 1])))
basis <- make_spline_basis(x_chosen, 10, c(0, log1p(30)))

design <- function(L) {
  ld <- log1p(L$dist)
  cbind(basis$transform(ld), school_interactions(L), with(L, cbind(
    ses_x_dist = isec * ld, ses_x_dist_x_private = isec * ld * private)))
}
slopes <- c("basque_x_private", "basque_x_offerD", "basque_x_offerB", "basque_x_offerA", "ses_x_private",
            "ses_x_offerD", "ses_x_offerB", "ses_x_offerA", "ses_x_dist", "ses_x_dist_x_private")

restrict <- function(d, ids) {
  st <- d$students[d$students$studentID %in% ids, ]
  st <- st[order(st$i), ]
  L <- d$long[d$long$i %in% st$i, ]
  used <- sort(unique(L$s[L$y == 1]))
  L <- L[L$s %in% used, ]
  L$s <- match(L$s, used)
  L$i <- match(L$i, st$i)
  st$i <- seq_len(nrow(st))
  list(long = L, students = st, S = length(used))
}

coef_rows <- list(); fit_rows <- list()
for (w in waves) {
  b20 <- readRDS(sprintf("Output/v14_long_%d_r20.rds", w))
  ids <- b20$students$studentID
  for (tag in c("_r20", "", "_r50")) {
    d <- if (tag == "_r20") b20 else readRDS(sprintf("Output/v14_long_%d%s.rds", w, tag))
    stopifnot(all(ids %in% d$students$studentID))
    r <- restrict(d, ids); rm(d); gc()
    L <- r$long
    base <- which.max(tabulate(L$s[L$y == 1], nbins = r$S))
    fit <- clogit_fe(L$i, L$s, L$y, design(L), r$S, base, cluster = r$students$schoolID)
    radius <- switch(if (tag == "") "main" else tag, "_r20" = 20, "main" = 30, "_r50" = 50)
    set_size <- tabulate(L$i, nbins = max(L$i))
    progress(w, ": radius ", radius, " km, students ", fit$n, ", schools ", fit$S,
             ", median choice set ", median(set_size), ", log-likelihood ", format(fit$loglik, digits = 10))
    b <- fit$beta[slopes]; se <- sqrt(diag(fit$V_cluster))[slopes]
    coef_rows[[length(coef_rows) + 1]] <- data.frame(wave = w, radius_km = radius, term = slopes,
      estimate = unname(b), se_cluster = unname(se), p_cluster = 2 * pnorm(-abs(unname(b / se))))
    fit_rows[[length(fit_rows) + 1]] <- data.frame(wave = w, radius_km = radius, n_students = fit$n,
      n_schools = fit$S, choice_set_median = median(set_size), loglik = fit$loglik, converged = fit$converged)
    rm(fit, r, L); gc()
  }
}
coefs <- do.call(rbind, coef_rows); fits <- do.call(rbind, fit_rows)
write.csv(coefs, "Output/v14_radius_fixed_coefficients.csv", row.names = FALSE)
write.csv(fits, "Output/v14_radius_fixed_fit.csv", row.names = FALSE)
print(fits)
print(reshape(coefs[, c("wave", "radius_km", "term", "estimate")], idvar = c("wave", "term"),
              timevar = "radius_km", direction = "wide"), digits = 3)
