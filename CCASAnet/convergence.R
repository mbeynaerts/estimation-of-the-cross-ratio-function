# =====================================================================
# Estimation of the cross ratio function using penalized tensor product splines
# Author: Miguel Beynaerts
# Email: miguel.beynaerts@uhasselt.be
# Last modified: 26/12/2026 11:28:36
# License: MIT
#
# Description:
# R file to plot Figure 31 in Appendix E of the manuscript.
#
# References:
# Beynaerts et al. "Estimation of the cross ratio function using penalized tensor product splines". Lifetime Data Analysis, 2027.
# McGowan et al. "Cohort Profile: Caribbean, Central and South America Network for HIV research (CCASAnet) collaboration within the International Epidemiologic Databases to Evaluate AIDS (IeDEA) programme". International Journal of Epidemiology, 2007.
# Eden et al. "Spearman-like correlation measure adjusting for covariates in bivariate survival data". Biometrical Journal, 2023.
# ======================================================================

library(crossratio)
library(optparse)
library(scales)

load("data/CCASAnetData.rda")

set.seed(123)
z <- rlnorm(
  nrow(CCASAnetData),
  meanlog = log(CCASAnetData$timeToRegimenChange),
  sdlog = 0.0005
)
z <- z[CCASAnetData$site == "A" & CCASAnetData$regimenChange == 1]
grid.max <- quantile(z, 0.9)
z <- z[z <= grid.max]

X <- c(0.67, 1.59, 3.58)
grid <- expand.grid(t1 = seq(0.1, grid.max, length.out = 100), t2 = X)

df <- c(17, 25, 30, 40, 50)
crf <- matrix(0.0, nrow = nrow(grid), ncol = length(df))
for (i in 1:length(df)) {
  results <- readRDS(glue::glue("data/A/eden-{df[i]}-ps-A.RDS"))
  crf[, i] <- predict(results, new_data = grid, logCRF = FALSE)$.pred
}
resultsbs30 <- readRDS(glue::glue("data/A/eden-30-bs-A.RDS"))
resultsbs50 <- readRDS(glue::glue("data/A/eden-50-bs-A.RDS"))
crfbs30 <- predict(resultsbs30, new_data = grid, logCRF = FALSE)$.pred
crfbs50 <- predict(resultsbs50, new_data = grid, logCRF = FALSE)$.pred

pdf(
  "plots/convergenceA.pdf",
  width = 16,
  height = 6
)

{
  par(mfrow = c(1, 3), mar = c(5, 6, 4, 2))
  for (i in X) {
    x <- grid$t1[grid$t2 == i]
    plot(
      x,
      crf[grid$t2 == i, 1],
      type = "n",
      xlab = "Time to regimen change (years)",
      ylab = parse(text = paste0("hat(theta)(t[1],", i, ")")),
      ylim = c(0, max(crf[grid$t2 == i, length(df)]) + 4),
      cex.lab = 2,
      cex.axis = 2
    )
    abline(h = 1, lty = 3, lwd = 3)
    lines(x, crfbs30[grid$t2 == i, ], lty = 4, lwd = 2)
    lines(x, crfbs50[grid$t2 == i, ], lty = 5, lwd = 2)
    for (j in 1:length(df)) {
      y <- crf[grid$t2 == i, j]
      lines(x, y, lwd = 3, lty = 1, col = j)
    }
    legend(
      "topleft",
      legend = paste(df, "x", df),
      col = 1:length(df),
      lty = rep(1, length(df)),
      bty = "n",
      title = "P-spline degrees of freedom",
      cex = 1.8
    )
  }

  par(mfrow = c(1, 1))
}

dev.off()
