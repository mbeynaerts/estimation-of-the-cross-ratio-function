# =====================================================================
# Estimation of the cross ratio function using penalized tensor product splines
# Author: Miguel Beynaerts
# Email: miguel.beynaerts@uhasselt.be
# Last modified: 26/12/2026 11:56:17
# License: MIT
#
# Description:
# R file to plot the figures in Section 4 of the manuscript.
#
# References:
# Beynaerts et al. "Estimation of the cross ratio function using penalized tensor product splines". Lifetime Data Analysis, 2027.
# McGowan et al. "Cohort Profile: Caribbean, Central and South America Network for HIV research (CCASAnet) collaboration within the International Epidemiologic Databases to Evaluate AIDS (IeDEA) programme". International Journal of Epidemiology, 2007.
# Eden et al. "Spearman-like correlation measure adjusting for covariates in bivariate survival data". Biometrical Journal, 2023.
# ======================================================================

library(crossratio)
library(optparse)
library(scales)

marginal_top_only <- function(
  x,
  y,
  z,
  i,
  main_col = "black",
  margin_col = "gray"
) {
  # Define layout: 1 is the top histogram, 2 is the main plot
  lay <- matrix(c(1, 2), nrow = 2, byrow = TRUE)
  layout(lay, heights = c(1, 4)) # Histogram is 1/4th the height of the plot

  # 1. Top Histogram
  # mar: bottom margin is 0 to touch the plot, top is 2 for title space
  par(mar = c(0, 4, 2, 1))
  h_x <- hist(z, plot = FALSE)
  barplot(
    h_x$counts,
    axes = FALSE,
    space = 0,
    col = margin_col,
    border = "white"
  )

  # 2. Main Plot
  # mar: top margin is 0 to touch the histogram
  par(mar = c(4, 4, 0, 1))
  plot(
    x,
    y,
    type = "n",
    xlab = "Time to regimen change (years)",
    ylab = parse(text = paste0("hat(theta)(t[1],", i, ")")),
    ylim = c(0, max(y) + 4),
    cex.lab = 2,
    cex.axis = 1.7,
    xaxs = "i"
  )
  polygon(
    c(x, rev(x)),
    c(upper, rev(lower)),
    col = scales::alpha("grey", 0.8),
    border = NA
  )
  lines(x, y, lwd = 3)
  abline(h = 1, lty = 3, lwd = 3)
}

marginal_density_top <- function(
  x,
  y,
  z,
  i,
  pos,
  margin_col = "lightblue"
) {
  mid_y <- pos[3] + (pos[4] - pos[3]) * 0.75

  # 1. Calculate density
  dens <- density(z)

  # 3. Top Density Plot
  par(fig = c(pos[1], pos[2], mid_y, pos[4]), new = TRUE, mar = c(0, 5, 4, 2))
  # xaxs="i" and yaxs="i" remove the internal padding (the "gap")
  plot(
    dens,
    main = "",
    xlab = "",
    ylab = "",
    axes = FALSE,
    xaxs = "i",
    yaxs = "i",
    xlim = c(0, grid.max),
    ylim = c(0, max(dens$y) * 1.1)
  )
  polygon(dens, col = margin_col, border = NA)

  # 4. Main Scatterplot
  par(fig = c(pos[1], pos[2], pos[3], mid_y), new = TRUE, mar = c(5, 5, 0, 2))
  plot(
    x,
    y,
    type = "n",
    xlab = "Time to regimen change (years)",
    ylab = parse(text = paste0("hat(theta)(t[1],", i, ")")),
    ylim = c(0, max(y) + 4),
    cex.lab = 1.7,
    cex.axis = 1.7,
    xaxs = "i"
  )
  polygon(
    c(x, rev(x)),
    c(upper, rev(lower)),
    col = scales::alpha("grey", 0.8),
    border = NA
  )
  lines(x, y, lwd = 3)
  abline(h = 1, lty = 3, lwd = 3)
}

load("data/CCASAnetData.rda")

option_list <- list(
  make_option(
    c("-l", "--loc"),
    type = "character",
    default = "A",
    help = "Analysis location: [default %default]"
  ),
  make_option(
    c("-d", "--df"),
    type = "integer",
    default = 25,
    help = "degrees of freedom: [default %default]"
  )
)

opt_parser <- OptionParser(option_list = option_list)
opts <- parse_args(opt_parser)

loc <- opts$loc
df <- opts$df

filename.ps <- paste0("eden-", df, "-ps-", loc, ".RDS")
filename.bs <- paste0("eden-", df, "-bs-", loc, ".RDS")

fitps <- readRDS(glue::glue("data/{loc}/{filename.ps}"))
fitbs <- readRDS(glue::glue("data/{loc}/{filename.bs}"))

if (loc == "A") {
  X <- c(0.67, 1.59, 3.58)
} else if (loc == "B") {
  X <- c(0.08, 0.24, 1.57)
} else if (loc == "C") {
  X <- c(0.57, 1.36, 3.07)
} else if (loc == "E") {
  X <- c(0.08, 0.50, 1.66)
} else {
  stop("Invalid location specified.")
}

set.seed(123)
z <- rlnorm(
  nrow(CCASAnetData),
  meanlog = log(CCASAnetData$timeToRegimenChange),
  sdlog = 0.0005
)
z <- z[CCASAnetData$site == loc & CCASAnetData$regimenChange == 1]

grid.max <- quantile(z, 0.9)
z <- z[z <= grid.max]
grid <- expand.grid(t1 = seq(0.1, grid.max, length.out = 100), t2 = X)

{
  pred_ps <- predict(
    fitps,
    new_data = grid,
    interval = "confidence",
    log = FALSE
  )
  pred_bs <- predict(
    fitbs,
    new_data = grid,
    interval = "confidence",
    log = FALSE
  )

  crfps <- pred_ps$.pred
  crfbs <- pred_bs$.pred

  # 95% confidence interval for ps fit
  lwrps <- pred_ps$.pred_lower
  uprps <- pred_ps$.pred_upper

  # 95% confidence interval for bs fit
  lwrbs <- pred_bs$.pred_lower
  uprbs <- pred_bs$.pred_upper
}

pdf(
  glue::glue("plots/{loc}/df{df}/{loc}{df}ps.pdf"),
  width = 14,
  height = 5
)
{
  par(mfrow = c(1, 3), mar = c(5, 6, 4, 2))

  for (i in X) {
    x <- grid$t1[grid$t2 == i]
    y <- crfps[grid$t2 == i]
    lower <- lwrps[grid$t2 == i]
    upper <- uprps[grid$t2 == i]
    plot(
      x,
      y,
      type = "n",
      xlab = "Time to regimen change (years)",
      ylab = parse(text = paste0("hat(theta)(t[1],", i, ")")),
      ylim = c(0, max(y) + 4),
      cex.lab = 2,
      cex.axis = 2
    )
    polygon(
      c(x, rev(x)),
      c(upper, rev(lower)),
      col = scales::alpha("grey", 0.8),
      border = NA
    )
    lines(x, y, lwd = 3)
    abline(h = 1, lty = 3, lwd = 3)
  }

  par(mfrow = c(1, 1))
}
dev.off()

pdf(
  glue::glue("plots/{loc}/df{df}/{loc}{df}bs.pdf"),
  width = 14,
  height = 5
)
{
  par(mfrow = c(1, 3), mar = c(5, 6, 4, 2))

  for (i in X) {
    x <- grid$t1[grid$t2 == i]
    y <- crfbs[grid$t2 == i]
    lower <- lwrbs[grid$t2 == i]
    upper <- uprbs[grid$t2 == i]
    plot(
      x,
      y,
      type = "n",
      xlab = "Time to regimen change (years)",
      ylab = parse(text = paste0("hat(theta)(t[1],", i, ")")),
      ylim = c(0, max(y) + 4),
      cex.lab = 2,
      cex.axis = 2
    )
    polygon(
      c(x, rev(x)),
      c(upper, rev(lower)),
      col = scales::alpha("grey", 0.8),
      border = NA
    )
    lines(x, y, lwd = 3)
    abline(h = 1, lty = 3, lwd = 3)
  }

  par(mfrow = c(1, 1))
}
dev.off()


pdf(
  glue::glue("plots/{loc}/df{df}/{loc}{df}psknots.pdf"),
  width = 14,
  height = 5
)
{
  par(mfrow = c(1, 3), mar = c(5, 6, 4, 2))
  for (j in X) {
    plot(
      grid$t1[grid$t2 == j],
      crfps[grid$t2 == j],
      type = "l",
      xlab = "Time to regimen change (years)",
      ylab = parse(text = paste0("hat(theta)(t[1],", j, ")")),
      ylim = c(0, max(y) + 4),
      cex.lab = 2,
      cex.axis = 2,
      lwd = 3
    )
    abline(h = 1, lty = 2, lwd = 3)
    for (i in 1:length(fitps[["knots"]]$knots1)) {
      abline(v = fitps[["knots"]]$knots1[i], lty = 3, lwd = 3, col = "blue")
    }
  }

  par(mfrow = c(1, 1))
}
dev.off()

pdf(
  glue::glue("plots/{loc}/df{df}/{loc}{df}bsknots.pdf"),
  width = 14,
  height = 5
)
{
  par(mfrow = c(1, 3), mar = c(5, 6, 4, 2))
  for (j in X) {
    plot(
      grid$t1[grid$t2 == j],
      crfbs[grid$t2 == j],
      type = "l",
      xlab = "Time to regimen change (years)",
      ylab = parse(text = paste0("hat(theta)(t[1],", j, ")")),
      ylim = c(0, max(y) + 4),
      cex.lab = 2,
      cex.axis = 2,
      lwd = 3
    )
    abline(h = 1, lty = 2, lwd = 3)
    for (i in 1:length(fitbs[["knots"]]$knots1)) {
      abline(v = fitbs[["knots"]]$knots1[i], lty = 3, lwd = 3, col = "blue")
    }
  }

  par(mfrow = c(1, 1))
}
dev.off()

pdf(
  glue::glue("plots/{loc}/df{df}/{loc}{df}psdens.pdf"),
  width = 16,
  height = 6
)
{
  # Initialize the plot area
  plot.new()

  # Define the three horizontal zones
  zones <- list(c(0, 0.31), c(0.34, 0.65), c(0.68, 0.99))
  k <- 1
  for (i in X) {
    x <- grid$t1[grid$t2 == i]
    y <- crfps[grid$t2 == i]
    lower <- lwrps[grid$t2 == i]
    upper <- uprps[grid$t2 == i]
    marginal_density_top(x = x, y = y, z = z, i = i, pos = c(zones[[k]], 0, 1))
    k <- k + 1
  }
}
dev.off()

pdf(
  glue::glue("plots/{loc}/df{df}/{loc}{df}bsdens.pdf"),
  width = 16,
  height = 6
)
{
  # Initialize the plot area
  plot.new()

  # Define the three horizontal zones
  zones <- list(c(0, 0.31), c(0.34, 0.65), c(0.68, 0.99))
  k <- 1
  for (i in X) {
    x <- grid$t1[grid$t2 == i]
    y <- crfbs[grid$t2 == i]
    lower <- lwrbs[grid$t2 == i]
    upper <- uprbs[grid$t2 == i]
    marginal_density_top(x = x, y = y, z = z, i = i, pos = c(zones[[k]], 0, 1))
    k <- k + 1
  }
}
dev.off()
