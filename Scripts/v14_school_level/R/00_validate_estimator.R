################################################################################
# v14: check the estimator against survival::clogit on simulated data with
# student-specific choice sets and school fixed effects, and run a small Monte
# Carlo for bias. Run from Scripts/v14_school_level.
# Produces: Output/v14_estimator_validation.txt
################################################################################

source("R/00_functions.R")
dir.create("Output", showWarnings = FALSE)
suppressPackageStartupMessages(library(survival))

simulate <- function(n, S, seed) {
  set.seed(seed)
  sch <- data.frame(lat = runif(S), lon = runif(S), private = rbinom(S, 1, 0.5),
                    share_D = runif(S), alpha = rnorm(S, 0, 0.7))
  sch$share_A <- (1 - sch$share_D) * runif(S)
  stu <- data.frame(lat = runif(n), lon = runif(n), basque = rbinom(n, 1, 0.3), isec = rnorm(n))
  rows <- list()
  for (i in seq_len(n)) {
    d <- 10 * sqrt((sch$lat - stu$lat[i])^2 + (sch$lon - stu$lon[i])^2)
    s <- which(d <= 6)
    if (length(s) < 2) next
    rows[[length(rows) + 1]] <- data.frame(id = i, s = s, dist = d[s])
  }
  long <- do.call(rbind, rows)
  long$i <- match(long$id, unique(long$id))
  long$basque <- stu$basque[long$id]
  long$isec <- stu$isec[long$id]
  long$private <- sch$private[long$s]; long$share_D <- sch$share_D[long$s]; long$share_A <- sch$share_A[long$s]
  true <- c(dist_log = -1.5, b_priv = 0.4, b_D = 1.2, b_A = -0.8, i_priv = 0.5, i_D = -0.2, i_A = 0.1)
  X <- with(long, cbind(dist_log = log1p(dist), b_priv = basque * private, b_D = basque * share_D,
                         b_A = basque * share_A, i_priv = isec * private, i_D = isec * share_D, i_A = isec * share_A))
  v <- as.numeric(X %*% true) + sch$alpha[long$s] + -log(-log(runif(nrow(long))))
  long$y <- as.integer(ave(v, long$i, FUN = function(z) z == max(z)))
  # keep chosen schools only
  used <- sort(unique(long$s[long$y == 1]))
  long <- long[long$s %in% used, ]
  long <- long[ave(long$y, long$i, FUN = sum) == 1, ]
  long$i <- match(long$i, unique(long$i))
  long$s <- match(long$s, used)
  X <- X[as.integer(rownames(long)), , drop = FALSE]
  list(long = long, X = X, true = true, S = length(used))
}

out <- c()
sim <- simulate(1500, 40, 1)
L <- sim$long
fit <- clogit_fe(L$i, L$s, L$y, sim$X, sim$S, base = 1, cluster = seq_len(max(L$i)))
dd <- data.frame(sim$X, y = L$y, i = L$i, sf = factor(L$s))
cl <- clogit(y ~ dist_log + b_priv + b_D + b_A + i_priv + i_D + i_A + sf + strata(i), data = dd, method = "exact")
cmp <- cbind(own = fit$beta, clogit = coef(cl)[names(fit$beta)],
             se_own = sqrt(diag(fit$V_model)), se_clogit = sqrt(diag(vcov(cl)))[names(fit$beta)])
out <- c(out, "Comparison with survival::clogit (simulated, 1,500 students, 40 schools)",
         capture.output(print(cmp, digits = 10)),
         sprintf("loglik own %.10f  clogit %.10f", fit$loglik, cl$loglik[2]),
         sprintf("max |coef diff| %.2e ; max |se diff| %.2e",
                 max(abs(cmp[, 1] - cmp[, 2])), max(abs(cmp[, 3] - cmp[, 4]))))

# Robust and clustered covariance against survival::clogit (revision of 3
# November 2026). With one chosen alternative per student, the Breslow partial
# likelihood equals the conditional logit, and coxph's robust variance with a
# cluster term is the sandwich without the small-sample factor G / (G - 1).
set.seed(7)
cl_id <- sample(1:60, max(L$i), replace = TRUE)          # 60 arbitrary clusters of students
fit_c <- clogit_fe(L$i, L$s, L$y, sim$X, sim$S, base = 1, cluster = cl_id, return_score = TRUE)
G <- length(unique(cl_id)); n <- max(L$i)
dd$cl <- cl_id[L$i]
cl_r <- clogit(y ~ dist_log + b_priv + b_D + b_A + i_priv + i_D + i_A + sf + strata(i), data = dd,
               method = "breslow", cluster = cl)
cl_s <- clogit(y ~ dist_log + b_priv + b_D + b_A + i_priv + i_D + i_A + sf + strata(i), data = dd,
               method = "breslow", cluster = i)
nm <- names(fit_c$beta)
cmp2 <- cbind(se_cluster_own = sqrt(diag(fit_c$V_cluster) * (G - 1) / G),
              se_cluster_clogit = sqrt(diag(vcov(cl_r)))[nm],
              se_robust_own = sqrt(diag(fit_c$V_robust) * (n - 1) / n),
              se_robust_clogit = sqrt(diag(vcov(cl_s)))[nm],
              se_cluster_sandwich_fn = sqrt(diag(sandwich_vcov(fit_c, cl_id)) * (G - 1) / G))
out <- c(out, "", "Robust (by student) and clustered (60 clusters) SEs against survival::clogit, small-sample factors removed",
         capture.output(print(cmp2, digits = 10)),
         sprintf("max |cluster se diff| %.2e ; max |robust se diff| %.2e ; sandwich_vcov vs V_cluster %.2e",
                 max(abs(cmp2[, 1] - cmp2[, 2])), max(abs(cmp2[, 3] - cmp2[, 4])), max(abs(cmp2[, 1] - cmp2[, 5]))))

# Monte Carlo
est <- t(sapply(1:30, function(r) {
  sm <- simulate(3000, 60, 100 + r)
  clogit_fe(sm$long$i, sm$long$s, sm$long$y, sm$X, sm$S, base = 1)$beta
}))
out <- c(out, "", "Monte Carlo, 30 replications, 3,000 students, 60 schools: true, mean, sd",
         capture.output(print(rbind(true = sim$true, mean = colMeans(est), sd = apply(est, 2, sd)), digits = 4)))
writeLines(out, "Output/v14_estimator_validation.txt")
cat(out, sep = "\n")
