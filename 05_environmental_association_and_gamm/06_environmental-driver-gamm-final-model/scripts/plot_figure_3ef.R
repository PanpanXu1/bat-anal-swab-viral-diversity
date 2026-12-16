args <- commandArgs(FALSE)
module <- dirname(dirname(normalizePath(sub("^--file=", "", grep("^--file=", args, value=TRUE)[1]))))
dat <- read.csv(file.path(module, "input", "environmental_variables_selected_by_corr0.8_VIF10.csv"), check.names=FALSE)
out <- file.path(module, "output", "figures")
dir.create(out, recursive=TRUE, showWarnings=FALSE)
plot_observed_association <- function(x, y, xlab, selected_form, selected_k) {
  grid <- seq(min(x, na.rm = TRUE), max(x, na.rm = TRUE), length.out = 200)
  if (selected_form == "nonlinear") {
    fit <- mgcv::gam(y ~ s(x, bs = "tp", k = selected_k), method = "REML")
    pred_raw <- stats::predict(fit, newdata = data.frame(x = grid), se.fit = TRUE)
    pred <- cbind(fit = pred_raw$fit, lwr = pred_raw$fit - 1.96 * pred_raw$se.fit, upr = pred_raw$fit + 1.96 * pred_raw$se.fit)
    cat("Descriptive observed association plot:", xlab, "-> nonlinear smooth (k=", selected_k, ")\n")
  } else {
    fit <- stats::lm(y ~ x)
    pred <- stats::predict(fit, newdata = data.frame(x = grid), interval = "confidence")
    cat("Descriptive observed association plot:", xlab, "-> linear lm\n")
  }
  graphics::plot(x, y, pch = 16, col = "#386CB080", xlab = xlab, ylab = "Shannon index",
                 cex = 0.75, las = 1)
  graphics::grid(col = "#E5E5E5", lwd = 1)
  graphics::polygon(c(grid, rev(grid)), c(pred[, "lwr"], rev(pred[, "upr"])),
                    col = "#F4A34055", border = NA)
  graphics::points(x, y, pch = 16, col = "#386CB080", cex = 0.75)
  graphics::lines(grid, pred[, "fit"], col = "#E31A1C", lwd = 2.5)
  graphics::box()
}

variables <- c(e="Global Linear Hydrography (GLH)", f="Fractional Vegetation Cover (FVC)")
for (panel in names(variables)) {
  label <- variables[[panel]]
  pdf(file.path(out, paste0("Figure_3", panel, ".pdf")), width=5.2, height=5.8, family="Times")
  par(mar=c(5.5,5.5,1,1), cex.lab=1.25, cex.axis=1.05)
  plot_observed_association(dat[[label]], dat[["Shannon index"]], paste0(label, " (standardized)"), "linear", NA)
  dev.off()
}
