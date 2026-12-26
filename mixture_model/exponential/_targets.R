# =====================================================================
# Estimation of the cross ratio function using penalized tensor product splines
# Author: Miguel Beynaerts
# Email: miguel.beynaerts@uhasselt.be
# Last modified: 26/12/2026 11:16:25
# License: MIT
#
# Description:
# R file that contains the targets pipeline to reproduce the simulation study using the mixture copula model in the manuscript.
#
# References:
# Beynaerts et al. "Estimation of the cross ratio function using penalized tensor product splines". Lifetime Data Analysis 2027.
# ======================================================================

library(targets)
library(crew)
library(dplyr)
library(crossratio)

tar_option_set(
  memory = "transient",
  garbage_collection = TRUE,
  controller = crew_controller_local(workers = 8),
  format = "qs"
)

tar_source()

B <- 500

store <- Sys.getenv("PIPELINE_STORE")

settings <- parse_scenario(store)

n <- settings$n
type <- settings$type
cens <- settings$cens
if (isTRUE(all.equal(cens, 30))) {
  cens <- 0.250
} else if (isTRUE(all.equal(cens, 60))) {
  cens <- 0.670
} else {
  stop("Please use a suitable censoring percentage")
}

grid <- build_conditional_grid(q_target_args = list(cens = cens))
grid_table <- build_table_grid()

list(
  tar_target(sim_ids, seq_len(B)),
  tar_target(
    data,
    generate_mixture(n, cens = cens, seed = sim_ids),
    pattern = map(sim_ids),
    iteration = "list"
  ),
  tar_target(
    fit,
    fit(
      biSurv(data$t1, data$t2, data$event1, data$event2),
      method = "spline",
      control = list(dim = 17, type = type),
      progress = FALSE,
      jackknife = FALSE,
    ),
    pattern = map(data),
    iteration = "list"
  ),
  tar_target(
    fit_poly,
    fit(
      biSurv(data$t1, data$t2, data$event1, data$event2),
      method = "polynomial",
      progress = FALSE
    ),
    pattern = map(data),
    iteration = "list"
  ),
  tar_target(
    predictions,
    grid_prediction(grid, fit),
    pattern = map(fit),
    iteration = "list"
  ),
  tar_target(
    log_predictions,
    predict(fit, new_data = grid_table, log = TRUE, se.fit = TRUE),
    pattern = map(fit),
    iteration = "list"
  ),
  tar_target(
    predictions_poly,
    grid_prediction(grid, fit_poly),
    pattern = map(fit_poly),
    iteration = "list"
  ),
  tar_target(results, aggregate_predictions(grid, predictions)),
  tar_target(
    # To be used for creating a table in post-processing
    log_results,
    aggregate_log_predictions(grid_table, log_predictions),
    iteration = "list"
  ),
  tar_target(results_poly, aggregate_predictions(grid, predictions_poly)),
  tar_target(plot, plot_results(grid, results, store), format = "file"),
  tar_target(
    plot_mse,
    plot_results_mse(grid, results, results_poly, store),
    format = "file"
  ),
  tar_target(
    plot_bias,
    plot_results_bias(grid, results, results_poly, store),
    format = "file"
  )
)
