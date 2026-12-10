################################################################################
# v14 step 5: socio-economic index x distance.
#
# Adds to the model of steps 2-3, each wave separately:
#   (1) SES_i x log(1 + d_is)                               one term
#   (2) SES_i x log(1 + d_is) + SES_i x log(1 + d_is) x Private_s
# so that the distance cost is
#   public:  f(d) + delta * SES * log(1 + d)
#   private: f(d) + (delta + delta_priv) * SES * log(1 + d).
# Each specification with the distance main effect as log(1 + km) and as the
# natural spline selected in step 3 (B = 10). The SES shifts are log-linear.
#
# Run from Scripts/v14_postal_centroid:  Rscript R/05_ses_distance.R   (about 15 min)
# Produces: Output/v14_sesdist_coefficients.csv, v14_sesdist_fit.csv,
#           v14_sesdist_tests.csv, v14_sesdist_cost.csv, v14_sesdist.log
################################################################################

source("R/00_functions.R")
library(parallel)
sink("Output/v14_sesdist.log", split = TRUE)

B_spline <- as.integer(Sys.getenv("V14_B_SPLINE", "10"))
waves <- c(2015, 2017)
data_w <- lapply(waves, function(w) readRDS(sprintf("Output/v14_long_%d.rds", w)))
names(data_w) <- waves
x_chosen <- unlist(lapply(data_w, function(d) log1p(d$long$dist[d$long$y == 1])))
basis <- make_spline_basis(x_chosen, B_spline, c(0, log1p(data_w[[1]]$radius_km)))

interaction_columns <- function(L) school_interactions(L)
ses_distance_columns <- function(L, version) {
  ld <- log1p(L$dist)
  if (version == 0) return(NULL)
  if (version == 1) return(cbind(ses_x_dist = L$isec * ld))
  cbind(ses_x_dist = L$isec * ld, ses_x_dist_x_private = L$isec * ld * L$private)
}
distance_columns <- function(L, form) {
  if (form == "log") cbind(dist_log = log1p(L$dist)) else basis$transform(log1p(L$dist))
}

run_wave <- function(w) {
  d <- data_w[[as.character(w)]]; L <- d$long; S <- nrow(d$schools)
  base <- which.max(tabulate(L$s[L$y == 1], nbins = S))
  cluster <- d$students$schoolID[order(d$students$i)]
  Z <- interaction_columns(L)
  res <- list()
  log_v0 <- NULL
  for (form in c("log", "spline")) {
    prev <- log_v0
    for (version in 0:2) {
      X <- cbind(distance_columns(L, form), Z, ses_distance_columns(L, version))
      start <- NULL
      if (!is.null(prev)) {
        b <- setNames(rep(0, ncol(X)), colnames(X))
        common <- intersect(names(prev$beta), names(b))
        b[common] <- prev$beta[common]
        start <- list(beta = unname(b), delta = prev$delta)
      }
      fit <- clogit_fe(L$i, L$s, L$y, X, S, base, cluster = cluster, start = start)
      fit$p <- NULL
      prev <- fit
      if (form == "log" && version == 0) log_v0 <- fit
      res[[length(res) + 1]] <- list(wave = w, form = form, version = version, fit = fit)
    }
  }
  res
}
all_fits <- do.call(c, mclapply(waves, run_wave, mc.cores = as.integer(Sys.getenv("V14_CORES", "2"))))
saveRDS(all_fits, "Output/v14_sesdist_fits.rds")

label <- function(r) paste0(r$form, "_v", r$version)
coefs <- do.call(rbind, lapply(all_fits, function(r) coef_table(r$fit, r$wave, label(r))))
coefs <- coefs[!grepl("^dist_curv", coefs$term), ]
write.csv(coefs, "Output/v14_sesdist_coefficients.csv", row.names = FALSE)

fit_tab <- do.call(rbind, lapply(all_fits, function(r) data.frame(
  wave = r$wave, form = r$form, version = r$version, n_students = r$fit$n,
  n_params = r$fit$n_params, loglik = r$fit$loglik, converged = r$fit$converged)))
fit_tab$bic <- -2 * fit_tab$loglik + log(fit_tab$n_students) * fit_tab$n_params
fit_tab$lr_vs_previous <- NA
for (k in seq_len(nrow(fit_tab))) if (fit_tab$version[k] > 0)
  fit_tab$lr_vs_previous[k] <- 2 * (fit_tab$loglik[k] - fit_tab$loglik[k - 1])
write.csv(fit_tab, "Output/v14_sesdist_fit.csv", row.names = FALSE)

tests <- do.call(rbind, lapply(all_fits, function(r) {
  b <- names(r$fit$beta); out <- list()
  if ("ses_x_dist" %in% b) out[[1]] <- data.frame(test = "SES x log(1+d)", t(wald_test(r$fit, "ses_x_dist")), check.names = FALSE)
  if ("ses_x_dist_x_private" %in% b) {
    out[[2]] <- data.frame(test = "SES x log(1+d) x private", t(wald_test(r$fit, "ses_x_dist_x_private")), check.names = FALSE)
    out[[3]] <- data.frame(test = "both SES x distance terms", t(wald_test(r$fit, c("ses_x_dist", "ses_x_dist_x_private"))), check.names = FALSE)
  }
  out[[length(out) + 1]] <- data.frame(test = "SES x school (private, D, B, A)", t(wald_test(r$fit, grep("^ses_x_(private|offer)", b, value = TRUE))), check.names = FALSE)
  out[[length(out) + 1]] <- data.frame(test = "Basque x school (private, D, B, A)", t(wald_test(r$fit, grep("^basque_x_", b, value = TRUE))), check.names = FALSE)
  cbind(wave = r$wave, form = r$form, version = r$version, do.call(rbind, out))
}))
write.csv(tests, "Output/v14_sesdist_tests.csv", row.names = FALSE)

# Distance coefficient on log(1 + km) by SES and network, log form, with
# clustered SEs: gamma + delta * z (+ delta_priv * z for private schools).
isec_q <- quantile(unlist(lapply(data_w, function(d) d$students$isec_student)), c(0.1, 0.5, 0.9))
cost <- do.call(rbind, lapply(all_fits, function(r) {
  if (r$form != "log" || r$version == 0) return(NULL)
  b <- r$fit$beta; V <- r$fit$V_cluster
  rows <- list()
  for (net in c("public", "private")) for (q in names(isec_q)) {
    z <- isec_q[[q]]
    a <- setNames(rep(0, length(b)), names(b))
    a["dist_log"] <- 1; a["ses_x_dist"] <- z
    if (net == "private" && "ses_x_dist_x_private" %in% names(b)) a["ses_x_dist_x_private"] <- z
    est <- sum(a * b); se <- sqrt(as.numeric(t(a) %*% V %*% a))
    rows[[length(rows) + 1]] <- data.frame(wave = r$wave, version = r$version, network = net,
      ses_quantile = q, ses = z, coef_log_distance = est, se_cluster = se,
      utility_change_1_to_3km = est * (log1p(3) - log1p(1)))
  }
  do.call(rbind, rows)
}))
write.csv(cost, "Output/v14_sesdist_cost.csv", row.names = FALSE)

print(fit_tab, digits = 8)
print(tests, digits = 4)
print(coefs[grepl("dist|ses", coefs$term), c("wave", "model", "term", "estimate", "se_cluster", "p_cluster")], digits = 4)
print(cost, digits = 4)
sink()
