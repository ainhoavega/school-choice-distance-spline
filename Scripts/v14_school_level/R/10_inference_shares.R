################################################################################
# v14 step 10 (revision of 3 November 2026): inference and the construction of
# the language-model shares, for the main specification (B = 10 spline in
# distance, six interactions, SES x log(1 + km), SES x log(1 + km) x private).
#
#  A) Standard errors of the main specification under alternative covariance
#     estimators: model-based, robust by student, clustered by school attended,
#     clustered by postal-code area of the home, and two-way clustered by school
#     and postal-code area. The postal-code area of a home located at its postal
#     centroid is that centroid; a home located at its full address is assigned
#     to the nearest postal centroid observed in the data.
#  B) The language models offered by the school (dummies D, B, A) and its ownership,
#     computed in two further ways:
#       B1) leaving the student out (shares among the other students of the
#           school in the grade; only the row of the school attended changes);
#       B2) from the other cohort (2017 shares for 2015 and 2015 shares for
#           2017), on the schools present in both waves; the main specification
#           is re-estimated on that same restricted sample for comparison.
#
# Run from Scripts/v14_school_level:  Rscript R/10_inference_shares.R  (about 15 min)
# Produces: Output/v14_inference_se.csv, Output/v14_shares_coefficients.csv,
#           Output/v14_shares_fit.csv, Output/v14_inference.log
################################################################################

source("R/00_functions.R")
data_file <- Sys.getenv("V14_DATA", "../replication/mnl_clean_variables_v2.rds")
sink("Output/v14_inference.log", split = TRUE)

waves <- c(2015, 2017)
dat <- lapply(waves, function(w) readRDS(sprintf("Output/v14_long_%d.rds", w)))
names(dat) <- waves
x_chosen <- unlist(lapply(dat, function(d) log1p(d$long$dist[d$long$y == 1])))
basis <- make_spline_basis(x_chosen, 10, c(0, log1p(30)))

design <- function(L) {
  ld <- log1p(L$dist)
  cbind(basis$transform(ld), school_interactions(L), with(L, cbind(
    ses_x_dist = isec * ld, ses_x_dist_x_private = isec * ld * private)))
}
slopes <- c("basque_x_private", "basque_x_offerD", "basque_x_offerB", "basque_x_offerA", "ses_x_private",
            "ses_x_offerD", "ses_x_offerB", "ses_x_offerA", "ses_x_dist", "ses_x_dist_x_private")

fit_main <- function(L, students, S, return_score = FALSE) {
  base <- which.max(tabulate(L$s[L$y == 1], nbins = S))
  st <- students[order(students$i), ]
  fit <- clogit_fe(L$i, L$s, L$y, design(L), S, base, cluster = st$schoolID,
                   return_score = return_score)
  fit$p <- NULL
  fit
}
tidy <- function(fit, wave, spec, V, vcov_label) {
  b <- fit$beta[slopes]; se <- sqrt(diag(V)[slopes])
  data.frame(wave = wave, spec = spec, vcov = vcov_label, term = slopes, estimate = unname(b),
             se = unname(se), p = 2 * pnorm(-abs(unname(b / se))), stringsAsFactors = FALSE)
}

# Postal-code area of every home
raw <- as.data.frame(readRDS(data_file))
postal_points <- unique(raw[raw$home_address_source == "matricula_postal_code" & !is.na(raw$home_lat),
                            c("home_lat", "home_lon")])
postal_points$area <- seq_len(nrow(postal_points))
postal_area <- function(studentID) {
  h <- raw[match(studentID, raw$studentID), c("home_lat", "home_lon")]
  stopifnot(!any(is.na(h$home_lat)))
  vapply(seq_len(nrow(h)), function(k) {
    d <- haversine_km(h$home_lat[k], h$home_lon[k], postal_points$home_lat, postal_points$home_lon)
    postal_points$area[which.min(d)]
  }, integer(1))
}

se_rows <- list(); coef_rows <- list(); fit_rows <- list()
for (w in waves) {
  d <- dat[[as.character(w)]]; L <- d$long; S <- nrow(d$schools)
  st <- d$students[order(d$students$i), ]

  ## A) covariance estimators -------------------------------------------------
  fit <- fit_main(L, st, S, return_score = TRUE)
  area <- postal_area(st$studentID)
  progress(w, ": main fit, log-likelihood ", format(fit$loglik, digits = 12),
           "; postal-code areas ", length(unique(area)), "; schools ", length(unique(st$schoolID)))
  V_area <- sandwich_vcov(fit, area)
  V_two <- sandwich_vcov_twoway(fit, st$schoolID, area)
  for (vv in list(list("model-based", fit$V_model), list("robust, by student", fit$V_robust),
                  list("clustered by school", fit$V_cluster),
                  list("clustered by postal-code area", V_area),
                  list("two-way, school and postal-code area", V_two))) {
    se_rows[[length(se_rows) + 1]] <- tidy(fit, w, "main", vv[[2]], vv[[1]])
  }
  fit_rows[[length(fit_rows) + 1]] <- data.frame(wave = w, spec = "main", n_students = fit$n,
    n_schools = fit$S, n_postal_areas = length(unique(area)), loglik = fit$loglik, converged = fit$converged)
  coef_rows[[length(coef_rows) + 1]] <- tidy(fit, w, "main", fit$V_cluster, "clustered by school")
  rm(fit); gc()

  ## B1) leave-one-out shares and ownership ------------------------------------
  sch <- d$schools
  n_s <- sch$n_students_2eso
  own_row <- L$y == 1
  mdl <- st$model[L$i[own_row]]
  priv_i <- st$private[L$i[own_row]]
  s_own <- L$s[own_row]
  ok <- n_s[s_own] > 1
  Lloo <- L
  nD <- round(sch$share_D[s_own] * n_s[s_own]); nA <- round(sch$share_A[s_own] * n_s[s_own])
  nB <- round(sch$share_B[s_own] * n_s[s_own])
  nP <- sch$share_private_students[s_own] * n_s[s_own]
  # the school offers a model, among the other students, if at least one of them is enrolled in it
  Lloo$offer_D[which(own_row)[ok]] <- as.integer((nD - (mdl == "D"))[ok] > 0)
  Lloo$offer_B[which(own_row)[ok]] <- as.integer((nB - (mdl == "B"))[ok] > 0)
  Lloo$offer_A[which(own_row)[ok]] <- as.integer((nA - (mdl == "A"))[ok] > 0)
  progress(w, ": leave-one-out, offer dummies changed at the school attended for ",
           sum(Lloo$offer_D[own_row] != L$offer_D[own_row] | Lloo$offer_B[own_row] != L$offer_B[own_row] |
               Lloo$offer_A[own_row] != L$offer_A[own_row]), " students")
  Lloo$private[which(own_row)[ok]] <- as.integer(((nP - priv_i) / (n_s[s_own] - 1))[ok] > 0.5)
  progress(w, ": leave-one-out, students at schools with a single student in the grade (unchanged): ", sum(!ok),
           "; ownership label changed for ", sum(Lloo$private[own_row] != L$private[own_row]))
  fit <- fit_main(Lloo, st, S)
  coef_rows[[length(coef_rows) + 1]] <- tidy(fit, w, "leave-one-out shares", fit$V_cluster, "clustered by school")
  fit_rows[[length(fit_rows) + 1]] <- data.frame(wave = w, spec = "leave-one-out shares", n_students = fit$n,
    n_schools = fit$S, n_postal_areas = NA, loglik = fit$loglik, converged = fit$converged)
  rm(fit, Lloo); gc()

  ## B2) shares of the other cohort, on the schools present in both waves ------
  other <- dat[[as.character(setdiff(waves, w))]]$schools
  in_both <- sch$schoolID %in% other$schoolID
  keep_students <- st$i[in_both[st$chosen_s]]
  Lr <- L[L$i %in% keep_students & in_both[L$s], ]
  used <- sort(unique(Lr$s[Lr$y == 1]))
  Lr <- Lr[Lr$s %in% used, ]
  str <- st[st$i %in% unique(Lr$i), ]
  Lr$i <- match(Lr$i, sort(unique(Lr$i)))
  str$i <- match(str$i, sort(str$i))
  sid <- sch$schoolID[Lr$s]
  Lr$s <- match(Lr$s, used)
  S_r <- length(used)
  progress(w, ": schools present in both waves ", sum(in_both), " of ", nrow(sch), "; students kept ", nrow(str),
           " of ", nrow(st))
  fit <- fit_main(Lr, str, S_r)
  coef_rows[[length(coef_rows) + 1]] <- tidy(fit, w, "schools in both waves, own-cohort shares", fit$V_cluster, "clustered by school")
  fit_rows[[length(fit_rows) + 1]] <- data.frame(wave = w, spec = "schools in both waves, own-cohort shares",
    n_students = fit$n, n_schools = fit$S, n_postal_areas = NA, loglik = fit$loglik, converged = fit$converged)
  m <- match(sid, other$schoolID)
  Lo <- Lr
  Lo$offer_D <- as.integer(other$share_D[m] > 0); Lo$offer_B <- as.integer(other$share_B[m] > 0)
  Lo$offer_A <- as.integer(other$share_A[m] > 0); Lo$private <- other$private[m]
  progress(w, ": other cohort, ownership differs from own cohort for ", sum(Lo$private[Lo$y == 1] != Lr$private[Lr$y == 1]),
           " students; offer dummies differ at the school attended for ",
           sum(Lo$offer_D[Lo$y == 1] != Lr$offer_D[Lr$y == 1] | Lo$offer_B[Lo$y == 1] != Lr$offer_B[Lr$y == 1] |
               Lo$offer_A[Lo$y == 1] != Lr$offer_A[Lr$y == 1]), " students")
  fit <- fit_main(Lo, str, S_r)
  coef_rows[[length(coef_rows) + 1]] <- tidy(fit, w, "schools in both waves, other-cohort shares", fit$V_cluster, "clustered by school")
  fit_rows[[length(fit_rows) + 1]] <- data.frame(wave = w, spec = "schools in both waves, other-cohort shares",
    n_students = fit$n, n_schools = fit$S, n_postal_areas = NA, loglik = fit$loglik, converged = fit$converged)
  rm(fit, Lo, Lr); gc()
}

se_tab <- do.call(rbind, se_rows); coef_tab <- do.call(rbind, coef_rows); fit_tab <- do.call(rbind, fit_rows)
write.csv(se_tab, "Output/v14_inference_se.csv", row.names = FALSE)
write.csv(coef_tab, "Output/v14_shares_coefficients.csv", row.names = FALSE)
write.csv(fit_tab, "Output/v14_shares_fit.csv", row.names = FALSE)
print(fit_tab)
print(reshape(se_tab[, c("wave", "vcov", "term", "se")], idvar = c("wave", "term"), timevar = "vcov", direction = "wide"), digits = 3)
print(reshape(coef_tab[, c("wave", "spec", "term", "estimate")], idvar = c("wave", "term"), timevar = "spec", direction = "wide"), digits = 3)
writeLines(capture.output(sessionInfo()), "Output/v14_sessionInfo_10.txt")
sink()
