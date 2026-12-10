################################################################################
# v14 step 9: figure and table of the distance decay by network and SES, from
# the main specification (step 5, spline, version 2).
# Weight of a school at distance d relative to an otherwise identical school at
# 1 km: exp(g(d) - g(1)), where g(d) = f(d) + (delta + delta_priv * private) * SES * log(1 + d).
# Produces: Output/v14_figure_ses_decay.png/.pdf, Output/v14_ses_decay_table.csv
################################################################################

source("R/00_functions.R")
waves <- c(2015, 2017)
dat <- lapply(waves, function(w) readRDS(sprintf("Output/v14_long_%d.rds", w)))
x_chosen <- unlist(lapply(dat, function(d) log1p(d$long$dist[d$long$y == 1])))
basis <- make_spline_basis(x_chosen, 10, c(0, log1p(30)))
ses_all <- unlist(lapply(dat, function(d) d$students$isec_student))
ses_q <- quantile(ses_all, c(0.1, 0.9))
fits <- readRDS("Output/v14_sesdist_fits.rds")

contrast <- function(km, ses, private, terms) {
  G <- basis$transform(log1p(km)) - matrix(basis$transform(log1p(1)), length(km), 10, byrow = TRUE)
  dl <- log1p(km) - log1p(1)
  A <- matrix(0, length(km), length(terms), dimnames = list(NULL, terms))
  A[, colnames(G)] <- G
  A[, "ses_x_dist"] <- ses * dl
  A[, "ses_x_dist_x_private"] <- ses * dl * private
  A
}
curve <- function(fit, km, ses, private) {
  A <- contrast(km, ses, private, names(fit$beta))
  est <- as.numeric(A %*% fit$beta)
  se <- sqrt(rowSums((A %*% fit$V_cluster) * A))
  data.frame(km = km, est = est, lo = est - 1.96 * se, hi = est + 1.96 * se)
}

grid <- exp(seq(log(0.1), log(20), length.out = 150))
curves <- list(); tab <- list()
for (w in waves) {
  fit <- Filter(function(r) r$wave == w && r$form == "spline" && r$version == 2, fits)[[1]]$fit
  for (net in c("public", "private")) for (qq in names(ses_q)) {
    cv <- curve(fit, grid, ses_q[[qq]], as.integer(net == "private"))
    curves[[length(curves) + 1]] <- cbind(wave = w, network = net, ses = qq, cv)
    pts <- curve(fit, c(0.5, 2, 3, 5), ses_q[[qq]], as.integer(net == "private"))
    tab[[length(tab) + 1]] <- data.frame(wave = w, network = net, ses_quantile = qq, ses = ses_q[[qq]],
      km = pts$km, weight_pct = 100 * exp(pts$est), lo_pct = 100 * exp(pts$lo), hi_pct = 100 * exp(pts$hi))
  }
}
curves <- do.call(rbind, curves); tab <- do.call(rbind, tab)
write.csv(tab, "Output/v14_ses_decay_table.csv", row.names = FALSE)
print(tab, digits = 3)

draw <- function() {
  par(mfrow = c(1, 2), mar = c(4.5, 4.5, 2, 0.8), family = "sans")
  cols <- c("10%" = "#c0392b", "90%" = "#1b6ca8")
  for (net in c("public", "private")) {
    plot(NA, xlim = range(grid), ylim = c(0.001, 6), log = "xy", axes = FALSE,
         xlab = "Distance from home (km, log scale)",
         ylab = if (net == "public") "Weight relative to a school at 1 km (log scale)" else "",
         main = if (net == "public") "Public schools" else "Private schools", font.main = 1, cex.main = 1)
    axis(1, at = c(0.1, 0.25, 0.5, 1, 2, 5, 10, 20), labels = c(0.1, 0.25, 0.5, 1, 2, 5, 10, 20))
    axis(2, at = c(0.001, 0.01, 0.1, 1, 5), labels = c("0.001", "0.01", "0.1", "1", "5"), las = 1)
    box(bty = "l"); abline(v = 1, h = 1, col = "grey85")
    for (qq in names(cols)) for (w in waves) {
      z <- curves[curves$network == net & curves$ses == qq & curves$wave == w, ]
      if (w == 2017) polygon(c(z$km, rev(z$km)), exp(c(z$lo, rev(z$hi))), col = adjustcolor(cols[qq], 0.18), border = NA)
      lines(z$km, exp(z$est), col = cols[qq], lwd = 2, lty = if (w == 2017) 1 else 2)
    }
    if (net == "private") legend("bottomleft", bty = "n", cex = 0.85,
      col = c(cols, "grey30", "grey30"), lwd = 2, lty = c(1, 1, 1, 2),
      legend = c("Socio-economic index, 10th percentile", "Socio-economic index, 90th percentile", "2017 (95% band)", "2015"))
  }
}
png("Output/v14_figure_ses_decay.png", width = 2200, height = 1100, res = 220); draw(); dev.off()
pdf("Output/v14_figure_ses_decay.pdf", width = 9, height = 4.5); draw(); dev.off()
