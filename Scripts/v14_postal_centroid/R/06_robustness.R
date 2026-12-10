################################################################################
# v14 step 6: robustness of the main specification (distance as the B = 10
# spline of step 3, the six interactions, SES x log(1 + km) and
# SES x log(1 + km) x private), each wave:
#   1) students whose home is located at its full address;
#   2) choice sets of 20 km;   3) choice sets of 50 km
#      (builds with V14_RADIUS=20 V14_TAG=_r20 and V14_RADIUS=50 V14_TAG=_r50);
#   4) distance as log(1 + km) instead of the spline (from step 5).
# The spline basis is the one of the main sample in every case.
#
# Run from Scripts/v14_postal_centroid:  Rscript R/06_robustness.R   (about 20 min; one core, since the 50 km sets need about 4 GB)
# Produces: Output/v14_robust_coefficients.csv, Output/v14_robust_fit.csv
################################################################################

source("R/00_functions.R")
library(parallel)

waves <- c(2015, 2017)
main <- lapply(waves, function(w) readRDS(sprintf("Output/v14_long_%d.rds", w)))
x_chosen <- unlist(lapply(main, function(d) log1p(d$long$dist[d$long$y == 1])))
basis <- make_spline_basis(x_chosen, 10, c(0, log1p(30)))

design <- function(L) {
  ld <- log1p(L$dist)
  cbind(basis$transform(ld), school_interactions(L), with(L, cbind(
    ses_x_dist = isec * ld, ses_x_dist_x_private = isec * ld * private)))
}

# Keep a subset of students and drop the schools nobody in it chooses.
subset_long <- function(d, keep_students) {
  L <- d$long[d$long$i %in% keep_students, ]
  st <- d$students[d$students$i %in% keep_students, ]
  used <- sort(unique(L$s[L$y == 1]))
  L <- L[L$s %in% used, ]
  L$s <- match(L$s, used)
  new_i <- match(L$i, sort(unique(L$i)))
  st <- st[order(st$i), ]
  st$i <- match(st$i, sort(unique(st$i)))
  L$i <- new_i
  list(long = L, students = st, S = length(used))
}

tasks <- list()
for (k in seq_along(waves)) {
  w <- waves[k]
  d <- main[[k]]
  exact <- d$students$i[d$students$home_address_source == "admision_home_address"]
  tasks[[length(tasks) + 1]] <- list(wave = w, sample = "full address only", data = subset_long(d, exact))
  for (tag in c("_r20", "_r50")) {
    dd <- readRDS(sprintf("Output/v14_long_%d%s.rds", w, tag))
    tasks[[length(tasks) + 1]] <- list(wave = w, sample = paste0("choice set ", sub("_r", "", tag), " km"),
      data = list(long = dd$long, students = dd$students[order(dd$students$i), ], S = nrow(dd$schools)))
  }
}

run <- function(t) {
  L <- t$data$long; S <- t$data$S
  base <- which.max(tabulate(L$s[L$y == 1], nbins = S))
  cluster <- t$data$students$schoolID
  stopifnot(length(cluster) == max(L$i))
  fit <- clogit_fe(L$i, L$s, L$y, design(L), S, base, cluster = cluster)
  fit$p <- NULL
  list(wave = t$wave, sample = t$sample, fit = fit)
}
fits <- mclapply(tasks, run, mc.cores = as.integer(Sys.getenv("V14_CORES", "1")), mc.preschedule = FALSE)
bad <- !vapply(fits, is.list, logical(1))
if (any(bad)) { print(fits[bad]); stop("failed") }
saveRDS(fits, "Output/v14_robust_fits.rds")

coefs <- do.call(rbind, lapply(fits, function(r) {
  ct <- coef_table(r$fit, r$wave, r$sample)
  ct[!grepl("^dist_", ct$term), ]
}))
fit_tab <- do.call(rbind, lapply(fits, function(r) data.frame(wave = r$wave, sample = r$sample,
  n_students = r$fit$n, n_schools = r$fit$S, loglik = r$fit$loglik, converged = r$fit$converged)))
write.csv(coefs, "Output/v14_robust_coefficients.csv", row.names = FALSE)
write.csv(fit_tab, "Output/v14_robust_fit.csv", row.names = FALSE)
print(fit_tab)
print(coefs[, c("wave", "model", "term", "estimate", "se_cluster", "p_cluster")], digits = 3)
