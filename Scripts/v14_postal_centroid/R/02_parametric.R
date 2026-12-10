################################################################################
# v14 step 2: school-level conditional logit without splines, each wave
# separately.
#
#   U_is = ASC_s + gamma g(d_is) + Basque_i (b1 Private_s + b2 ShareD_s + b3 ShareA_s)
#                + SES_i (c1 Private_s + c2 ShareD_s + c3 ShareA_s) + e_is
# g(d) = log(1 + km) in the main specification, km as the alternative.
# Standard errors clustered by the school attended.
#
# Run from Scripts/v14_postal_centroid:  Rscript R/02_parametric.R
# Produces: Output/v14_param_coefficients.csv, v14_param_fit.csv,
#           v14_param_tests.csv, v14_param_equivalent_distance.csv, v14_param.log
################################################################################

source("R/00_functions.R")
sink("Output/v14_param.log", split = TRUE)

interaction_columns <- function(L) school_interactions(L)

coefs <- list(); fits <- list(); tests <- list(); equiv <- list()
for (w in c(2015, 2017)) {
  dat <- readRDS(sprintf("Output/v14_long_%d.rds", w))
  L <- dat$long
  S <- nrow(dat$schools)
  base <- which.max(tabulate(L$s[L$y == 1], nbins = S))
  cluster <- dat$students$schoolID[order(dat$students$i)]
  progress(w, ": ", max(L$i), " students, ", S, " schools, ", nrow(L), " rows; base school ",
           dat$schools$schoolID[base])

  Z <- interaction_columns(L)
  specs <- list(
    asc_dist_log = cbind(dist_log = log1p(L$dist)),
    asc_dist_km = cbind(dist_km = L$dist),
    main_log = cbind(dist_log = log1p(L$dist), Z),
    main_km = cbind(dist_km = L$dist, Z)
  )

  m0 <- clogit_asc_only(L$i, L$s, L$y, S, base)
  fits[[length(fits) + 1]] <- data.frame(wave = w, model = "asc_only", n_students = max(L$i),
    n_schools = S, n_params = m0$n_params, loglik = m0$loglik, converged = TRUE)
  progress(w, " asc_only: ll ", round(m0$loglik, 2))

  start <- NULL
  for (nm in names(specs)) {
    fit <- clogit_fe(L$i, L$s, L$y, specs[[nm]], S, base, cluster = cluster,
                     start = list(delta = m0$delta))
    progress(w, " ", nm, ": ll ", round(fit$loglik, 2), ", iterations ", fit$iterations,
             ", max |gradient| ", signif(fit$max_abs_gradient, 2))
    fits[[length(fits) + 1]] <- data.frame(wave = w, model = nm, n_students = fit$n, n_schools = S,
      n_params = fit$n_params, loglik = fit$loglik, converged = fit$converged)
    coefs[[length(coefs) + 1]] <- coef_table(fit, w, nm)
    if (grepl("^main", nm)) {
      for (blk in list(c("basque", "Basque at home"), c("ses", "SES index"))) {
        terms <- grep(paste0("^", blk[1], "_x_"), names(fit$beta), value = TRUE)
        tc <- wald_test(fit, terms, fit$V_cluster)
        tr <- wald_test(fit, terms, fit$V_robust)
        tests[[length(tests) + 1]] <- data.frame(wave = w, model = nm, block = blk[2],
          chisq_cluster = tc["chisq"], df = tc["df"], p_cluster = tc["p"],
          chisq_robust = tr["chisq"], p_robust = tr["p"])
      }
    }
    if (nm == "main_log") {
      g <- fit$beta["dist_log"]
      b <- fit$beta[colnames(Z)]
      # A utility difference b is worth the same as multiplying (1 + km) by exp(-b / g)
      equiv[[length(equiv) + 1]] <- data.frame(wave = w, term = names(b), estimate = unname(b),
        gamma = unname(g), factor_on_1_plus_km = unname(exp(-b / g)),
        km_equivalent_from_1km = unname(2 * exp(-b / g) - 1))
    }
    print(coef_table(fit, w, nm)[, c("term", "estimate", "se_cluster", "p_cluster")], digits = 4)
  }
}

coefs <- do.call(rbind, coefs); fits <- do.call(rbind, fits)
tests <- do.call(rbind, tests); equiv <- do.call(rbind, equiv)
fits$aic <- -2 * fits$loglik + 2 * fits$n_params
fits$bic <- -2 * fits$loglik + log(fits$n_students) * fits$n_params
fits$pseudo_r2_vs_asc <- NA
for (w in unique(fits$wave)) {
  ll0 <- fits$loglik[fits$wave == w & fits$model == "asc_only"]
  fits$pseudo_r2_vs_asc[fits$wave == w] <- 1 - fits$loglik[fits$wave == w] / ll0
}
write.csv(coefs, "Output/v14_param_coefficients.csv", row.names = FALSE)
write.csv(fits, "Output/v14_param_fit.csv", row.names = FALSE)
write.csv(tests, "Output/v14_param_tests.csv", row.names = FALSE)
write.csv(equiv, "Output/v14_param_equivalent_distance.csv", row.names = FALSE)
print(fits, digits = 8); print(tests, digits = 4); print(equiv, digits = 4)
sink()
