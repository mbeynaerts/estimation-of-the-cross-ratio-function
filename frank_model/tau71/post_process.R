library(targets)
library(optparse)
library(glue)
library(ggplot2)
library(dplyr)

option_list <- list(make_option(
  c("-s", "--store"),
  type = "character",
  default = "frank_cens30_500_ps",
  help = "Name of the store for targets"
))

opt <- parse_args(OptionParser(option_list = option_list))

tar_source()

tar_load(starts_with("plot"), store = opt$store)

create_table() # Create and save table
