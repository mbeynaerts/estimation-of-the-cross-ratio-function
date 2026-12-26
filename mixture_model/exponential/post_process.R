# =====================================================================
# Estimation of the cross ratio function using penalized tensor product splines
# Author: Miguel Beynaerts
# Email: miguel.beynaerts@uhasselt.be
# Last modified: 26/12/2026 11:49:32
# License: MIT
#
# Description:
# R file to reproduce the tables in the simulation study.
#
# References:
# Beynaerts et al. "Estimation of the cross ratio function using penalized tensor product splines". Lifetime Data Analysis 2027.
# ======================================================================

library(targets)
library(optparse)
library(glue)
library(ggplot2)
library(dplyr)

option_list <- list(make_option(
  c("-s", "--store"),
  type = "character",
  default = "mixture_cens30_500_ps",
  help = "Name of the store for targets"
))

opt <- parse_args(OptionParser(option_list = option_list))

tar_source()

# create_table() # Create and save table

pairs <- simulate_pairs(200)
pairs_cens <- generate_mixture(200, cens = 0.225, seed = 123)
pairs_cens$event1or2 <- ifelse(
  (pairs_cens$event1 == 1 | pairs_cens$event2 == 1) & pairs_cens$event12 == 0,
  1,
  0
)
pairs_cens$fullycens <- ifelse(
  pairs_cens$event12 == 0 & pairs_cens$event1or2 == 0,
  1,
  0
)

pdf("plots/pairs_uncensored.pdf", height = 12, width = 12)
par(
  mar = c(5, 7, 4, 2),
  cex.main = 2,
  cex.lab = 2,
  cex.axis = 2, # Axis parameters
  bty = "l", # Only draw axes without additional box
  lwd = 2
)
plot(
  pairs[, 1],
  pairs[, 2],
  xlab = expression(t[1]),
  ylab = expression(t[2]),
  pch = 16,
  cex = 2
)
title(
  "Mixture copula, exponential margins",
  adj = 0
)
dev.off()

pdf("plots/pairs_censored.pdf", height = 12, width = 12)
par(
  mar = c(5, 7, 4, 2),
  cex.main = 2,
  cex.lab = 2,
  cex.axis = 2, # Axis parameters
  bty = "l", # Only draw axes without additional box
  lwd = 2
)
plot(
  pairs_cens$t1[pairs_cens$event12 == 1],
  pairs_cens$t2[pairs_cens$event12 == 1],
  xlim = c(0, max(pairs_cens$t1)),
  ylim = c(0, max(pairs_cens$t2)),
  xlab = expression(t[1]),
  ylab = expression(t[2]),
  pch = 16,
  cex = 2
)
points(
  pairs_cens$t1[pairs_cens$event1or2 == 1],
  pairs_cens$t2[pairs_cens$event1or2 == 1],
  pch = 17,
  col = "blue",
  cex = 2
)
points(
  pairs_cens$t1[pairs_cens$fullycens == 1],
  pairs_cens$t2[pairs_cens$fullycens == 1],
  pch = 3,
  col = "red",
  cex = 2
)
title(
  "Mixture copula, exponential margins",
  adj = 0
)
dev.off()
