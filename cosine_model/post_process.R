# =====================================================================
# Estimation of the cross ratio function using penalized tensor product splines
# Author: Miguel Beynaerts
# Email: miguel.beynaerts@uhasselt.be
# Last modified: 26/12/2026 11:21:30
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
  default = "cosine_cens30_500_ps",
  help = "Name of the store for targets"
))

opt <- parse_args(OptionParser(option_list = option_list))

tar_source()

create_table() # Create and save table
