################################################################################
# v14 step 4: figure of the distance function, spline (selected B) against the
# logarithmic form, both waves. Run from Scripts/v14_postal_centroid.
# Produces: Output/v14_figure_distance.png, Output/v14_figure_distance.pdf
################################################################################

curve <- read.csv("Output/v14_spline_curve.csv")
cv <- read.csv("Output/v14_spline_cv.csv")
cv_both <- cv[cv$wave == "both", ]
B_star <- cv_both$B[which.max(cv_both$ll_per_student)]   # selected by cross-validation
B_simple <- 5                                            # simpler curve shown for comparison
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
    sp <- curve[curve$wave == as.integer(w) & curve$B == B_star, ]
    lg <- curve[curve$wave == as.integer(w) & curve$B == 1, ]
    polygon(c(sp$km, rev(sp$km)), c(sp$lower, rev(sp$upper)),
            col = adjustcolor(cols[w], 0.18), border = NA)
    lines(sp$km, sp$f, col = cols[w], lwd = 2)
    lines(lg$km, lg$f, col = cols[w], lwd = 1.2, lty = 2)
    s5 <- curve[curve$wave == as.integer(w) & curve$B == B_simple, ]
    lines(s5$km, s5$f, col = cols[w], lwd = 1.2, lty = 3)
  }
  legend("topright", bty = "n", lwd = c(2, 2, 1.2, 1.2), lty = c(1, 1, 3, 2),
         col = c(cols, "grey30", "grey30"),
         legend = c(paste0("2015, natural spline (K = ", B_star, ")"),
                    paste0("2017, natural spline (K = ", B_star, ")"),
                    paste0("natural spline (K = ", B_simple, "), same wave"),
                    "log(1 + km), same wave"))
}
png("Output/v14_figure_distance.png", width = 1800, height = 1300, res = 220); draw(); dev.off()
pdf("Output/v14_figure_distance.pdf", width = 7.5, height = 5.4); draw(); dev.off()
