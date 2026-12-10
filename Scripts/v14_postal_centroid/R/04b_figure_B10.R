################################################################################
# v14_postal_centroid step 4b: the distance function at B = 10 (the B of the
# v14 paper and of every downstream script here), drawn exactly as in
# R/04_figure.R, so that it can be set beside Figure 1 of v14. With postal
# centroids for every home, cross-validation selects B = 12 (the top of the
# grid) and R/04_figure.R draws that curve instead.
# Run from Scripts/v14_postal_centroid after R/03_spline.R.
# Produces: Output/v14_spline_curve_B10.csv, Output/v14_figure_distance_B10.png/.pdf
################################################################################
source("R/00_functions.R")
B_show <- as.integer(Sys.getenv("V14_B_SPLINE", "10"))
waves <- c(2015, 2017)
data_w <- lapply(waves, function(w) readRDS(sprintf("Output/v14_long_%d.rds", w)))
names(data_w) <- waves
x_chosen <- unlist(lapply(data_w, function(d) log1p(d$long$dist[d$long$y == 1])))
boundary <- c(0, log1p(data_w[[1]]$radius_km))
basis <- make_spline_basis(x_chosen, B_show, boundary)   # same construction as R/03_spline.R

full <- readRDS("Output/v14_spline_full_fits.rds")
grid_km <- exp(seq(log(0.05), log(30), length.out = 200))
curve_new <- do.call(rbind, lapply(full, function(r) {
  if (r$B != B_show) return(NULL)
  G <- basis$transform(log1p(grid_km)) - matrix(basis$transform(log1p(1)), length(grid_km), B_show, byrow = TRUE)
  terms <- colnames(G)
  est <- as.numeric(G %*% r$fit$beta[terms])
  se <- sqrt(rowSums((G %*% r$fit$V_cluster[terms, terms, drop = FALSE]) * G))
  data.frame(wave = r$wave, B = r$B, km = grid_km, f = est, lower = est - 1.96 * se, upper = est + 1.96 * se)
}))
write.csv(curve_new, "Output/v14_spline_curve_B10.csv", row.names = FALSE)

curve <- rbind(read.csv("Output/v14_spline_curve.csv"), curve_new)
B_simple <- 5
cols <- c("2015" = "#1b6ca8", "2017" = "#c0392b")
draw <- function() {
  par(mar = c(4.5, 4.5, 1, 1), family = "sans")
  rng <- range(curve$lower, curve$upper)
  plot(NA, xlim = range(curve$km), ylim = rng, log = "x", axes = FALSE,
       xlab = "Distance from home to school (km, log scale)",
       ylab = "Utility relative to a school at 1 km")
  ticks <- c(0.1, 0.25, 0.5, 1, 2, 5, 10, 20, 30)
  axis(1, at = ticks, labels = ticks); axis(2, las = 1); box(bty = "l")
  abline(h = 0, v = 1, col = "grey85")
  for (w in names(cols)) {
    sp <- curve[curve$wave == as.integer(w) & curve$B == B_show, ]
    lg <- curve[curve$wave == as.integer(w) & curve$B == 1, ]
    s5 <- curve[curve$wave == as.integer(w) & curve$B == B_simple, ]
    polygon(c(sp$km, rev(sp$km)), c(sp$lower, rev(sp$upper)), col = adjustcolor(cols[w], 0.18), border = NA)
    lines(sp$km, sp$f, col = cols[w], lwd = 2)
    lines(lg$km, lg$f, col = cols[w], lwd = 1.2, lty = 2)
    lines(s5$km, s5$f, col = cols[w], lwd = 1.2, lty = 3)
  }
  legend("topright", bty = "n", lwd = c(2, 2, 1.2, 1.2), lty = c(1, 1, 3, 2),
         col = c(cols, "grey30", "grey30"),
         legend = c(paste0("2015, natural spline (K = ", B_show, ")"),
                    paste0("2017, natural spline (K = ", B_show, ")"),
                    paste0("natural spline (K = ", B_simple, "), same wave"),
                    "log(1 + km), same wave"))
}
png("Output/v14_figure_distance_B10.png", width = 1800, height = 1300, res = 220); draw(); dev.off()
pdf("Output/v14_figure_distance_B10.pdf", width = 7.5, height = 5.4); draw(); dev.off()
