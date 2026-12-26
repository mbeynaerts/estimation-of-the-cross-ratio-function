# =====================================================================
# Estimation of the cross ratio function using penalized tensor product splines
# Author: Miguel Beynaerts
# Email: miguel.beynaerts@uhasselt.be
# Last modified: 26/12/2026 11:22:08
# License: MIT
#
# Description:
# R file that contains the necessary functions to run the simulation pipeline.
#
# References:
# Beynaerts et al. "Estimation of the cross ratio function using penalized tensor product splines". Lifetime Data Analysis 2027.
# ======================================================================

a <- 0.7
b <- 0.7

h <- function(z) 0.5 * (-0.35 * cos(z) + 0.08 * sin(3 * z) - 0.04 * cos(5 * z))
hp <- function(z) 0.5 * (0.35 * sin(z) + 0.24 * cos(3 * z) + 0.20 * sin(5 * z))
hpp <- function(z) 0.5 * (0.35 * cos(z) - 0.72 * sin(3 * z) + 1.00 * cos(5 * z))

Sx <- function(x1, x2) exp(-x1 - x2 + h(x1 + x2) - h(0))
S <- function(t1, t2) Sx(a * t1^b, a * t2^b)

theta_x <- function(x1, x2) 1 + hpp(x1 + x2) / (1 - hp(x1 + x2))^2
theta <- function(t1, t2) theta_x(a * t1^b, a * t2^b)

surv_x1 <- function(x) exp(-x + h(x) - h(0)) # Note that the marginal distribution is symmetric in x1 and x2
cond_surv_x1 <- function(x1, x2) {
  exp(-x1 + h(x1 + x2) - h(x2)) *
    (1 - hp(x1 + x2)) /
    (1 - hp(x2))
}
cond_surv_x2 <- function(x2, x1) {
  exp(-x2 + h(x1 + x2) - h(x1)) *
    (1 - hp(x1 + x2)) /
    (1 - hp(x1))
}

invert_surv <- function(target, surv, upper = 1) {
  while (surv(upper) > target) {
    upper <- upper * 2
  }
  uniroot(function(x) surv(x) - target, c(0, upper))$root
}

simulate_pairs <- function(n) {
  x <- matrix(NA_real_, n, 2)
  for (i in seq_len(n)) {
    x1 <- invert_surv(runif(1), surv_x1)
    x2 <- invert_surv(runif(1), function(z) cond_surv_x2(z, x1))
    x[i, ] <- c(x1, x2)
  }
  (x / a)^(1 / b)
}

generate_cosine <- function(n, upper = 12.5, seed) {
  set.seed(seed)
  dat <- simulate_pairs(n)
  c1 <- runif(n, 0, upper)
  c2 <- runif(n, 0, upper)
  t1 <- pmin(dat[, 1], c1)
  t2 <- pmin(dat[, 2], c2)
  event1 <- 1 * (dat[, 1] <= c1)
  event2 <- 1 * (dat[, 2] <= c2)
  event12 <- event1 * event2

  data.frame(t1, t2, event1, event2, event12)
}

q_marginal <- function(p) {
  # Return marginal quantile of T1 at probability p
  f <- function(x) (1 - surv_x1(x)) - p
  x <- uniroot(f, interval = c(0, 20))$root
  (x / a)^(1 / b)
}

# Original version kept for reference.
# q_X2givenX1Delta1 <- function(p, conditioning_value, upper) {
#   # Return conditional quantile of X2 | X1, Delta1 = 1
#   # at probability p, given conditioning_value
#   t1 <- conditioning_value
#   f <- function(t2) {
#     1 -
#       cond_surv_x2(a * t2^b, a * t1^b) *
#         punif(a * t2^b, min = 0, max = upper, lower.tail = FALSE) -
#       p
#   }
#   x <- uniroot(f, interval = c(0, 20))$root
#   return(x)
# }

q_X2givenX1Delta1 <- function(p, conditioning_value, upper, grid_n = 4000) {
  # Name kept for compatibility; this is X2 | T1, Delta2 = 1.
  t1 <- conditioning_value
  t2 <- seq(0, upper, length.out = grid_n)
  latent_cdf <- 1 - cond_surv_x2(a * t2^b, a * t1^b)
  d_latent_cdf <- pmax(0, diff(latent_cdf))
  midpoint <- (t2[-1] + t2[-length(t2)]) / 2
  uncensored_prob <- punif(midpoint, min = 0, max = upper, lower.tail = FALSE)
  mass <- d_latent_cdf * uncensored_prob

  if (sum(mass) <= 0) {
    stop("Conditional event probability is zero.")
  }

  observed_cdf <- cumsum(mass / sum(mass))
  approx(c(0, observed_cdf), c(0, t2[-1]), xout = p, rule = 2)$y
}

build_conditional_grid <- function(
  q_conditioning = q_marginal,
  q_target_given_condition = q_X2givenX1Delta1,
  conditioning_probs = c(0.1, 0.5, 0.9),
  target_probs = c(0.10, 0.90),
  n = 100,
  q_conditioning_args = list(),
  q_target_args = list(upper = 12.5)
) {
  if (!is.function(q_conditioning)) {
    stop("`q_conditioning` must be a function.")
  }

  if (!is.function(q_target_given_condition)) {
    stop("`q_target_given_condition` must be a function.")
  }

  if (length(target_probs) != 2) {
    stop("`target_probs` must have length 2, e.g. c(0.10, 0.90).")
  }

  if (any(conditioning_probs <= 0 | conditioning_probs >= 1)) {
    stop("All `conditioning_probs` must be strictly between 0 and 1.")
  }

  if (any(target_probs <= 0 | target_probs >= 1)) {
    stop("All `target_probs` must be strictly between 0 and 1.")
  }

  if (n < 2) {
    stop("`n` must be at least 2.")
  }

  conditioning_values <- vapply(
    conditioning_probs,
    function(p) {
      do.call(q_conditioning, c(list(p = p), q_conditioning_args))
    },
    numeric(1)
  )

  grid_list <- lapply(seq_along(conditioning_values), function(i) {
    conditioning_value <- conditioning_values[i]

    lower_quantile <- do.call(
      q_target_given_condition,
      c(
        list(
          p = target_probs[1],
          conditioning_value = conditioning_value
        ),
        q_target_args
      )
    )

    upper_quantile <- do.call(
      q_target_given_condition,
      c(
        list(
          p = target_probs[2],
          conditioning_value = conditioning_value
        ),
        q_target_args
      )
    )

    if (!is.finite(lower_quantile) || !is.finite(upper_quantile)) {
      stop("Conditional target quantiles must be finite.")
    }

    if (lower_quantile > upper_quantile) {
      stop(
        "Lower conditional quantile is greater than upper conditional quantile."
      )
    }

    data.frame(
      conditioning_prob = conditioning_probs[i],
      conditioning_value = conditioning_value,
      target_prob_lower = target_probs[1],
      target_prob_upper = target_probs[2],
      target_lower = lower_quantile,
      target_upper = upper_quantile,
      grid_index = seq_len(n),
      target_grid = seq(
        from = lower_quantile,
        to = upper_quantile,
        length.out = n
      )
    )
  })

  out <- do.call(rbind, grid_list)
  rownames(out) <- NULL

  out
}

build_table_grid <- function(p = c(0.25, 0.5, 0.75)) {
  t1 <- t2 <- sapply(p, q_marginal)
  grid <- expand.grid(t1 = t1, t2 = t2)
  return(as.data.frame(grid))
}

grid_prediction <- function(grid, fit, log = FALSE, se.fit = FALSE) {
  pred_t2givent1 <- predict(
    fit,
    new_data = grid[, c("conditioning_value", "target_grid")],
    log = log,
    se.fit = se.fit
  )
  pred_t1givent2 <- predict(
    fit,
    new_data = grid[, c("target_grid", "conditioning_value")],
    log = log,
    se.fit = se.fit
  )

  c(pred_t2givent1$.pred, pred_t1givent2$.pred)
}

aggregate_log_predictions <- function(grid, predictions) {
  # predictions of crf
  predictions_full <- sapply(predictions, function(x) x$.pred)
  avg <- rowMeans(predictions_full)
  med <- apply(predictions_full, 1, median)
  lwr <- apply(predictions_full, 1, \(x) quantile(x, probs = 0.025))
  upr <- apply(predictions_full, 1, \(x) quantile(x, probs = 0.975))

  # model-based and empirical standard error
  se_full <- sapply(predictions, function(x) x$.std_error)
  se_modelbased <- rowMeans(se_full)
  se_empirical <- apply(predictions_full, 1, sd)

  # coverage probability
  true <- log(theta(grid$t1, grid$t2))
  # cp <- rowMeans(abs(predictions_full - true) <= 1.96 * se_full)
  cp <- rowMeans(abs(predictions_full - true) <= 1.96 * se_empirical)
  bias_corrected_cp <- rowMeans(
    # See Table 6 in Morris et al. (2018)
    abs(predictions_full - avg) <= 1.96 * se_empirical
  )

  data.frame(
    t1 = grid$t1,
    t2 = grid$t2,
    true = true,
    mean = avg,
    median = med,
    se_modelbased = se_modelbased,
    se_empirical = se_empirical,
    lwr = lwr,
    upr = upr,
    cp = cp,
    cp_corrected = bias_corrected_cp
  )
}

create_table_data <- function(
  stores = sprintf(
    "cosine_cens%s_%s_ps",
    rep(c(30, 60), each = 3),
    rep(c(500, 750, 1000), times = 2)
  )
) {
  out <- vector("list", length(stores))
  for (i in seq_along(stores)) {
    store <- stores[i]
    settings <- parse_scenario(store)
    x <- targets::tar_read(log_results, store = store)
    if (!all(c("t1", "t2") %in% names(x))) {
      x <- dplyr::bind_cols(build_table_grid(), x)
    }

    out[[i]] <- dplyr::mutate(
      x,
      censoring = if (settings$cens == 30) {
        "35%"
      } else {
        glue::glue("{settings$cens}%")
      },
      n = settings$n
    )
  }
  dplyr::bind_rows(out)
}

create_table_sheet <- function(results) {
  long <- results |>
    dplyr::mutate(
      X1 = sprintf("%.2f", t1),
      Censoring = censoring,
      N = n,
      t2 = sprintf("%.2f", t2),
      value = sprintf(
        "%.3f (%.3f, %.3f, %.1f%%, %.1f%%)",
        mean,
        se_empirical,
        se_modelbased,
        100 * cp,
        100 * cp_corrected
      )
    ) |>
    dplyr::select(X1, Censoring, N, t2, value) |>
    dplyr::arrange(as.numeric(X1), Censoring, N)

  out <- stats::reshape(
    as.data.frame(long),
    idvar = c("X1", "Censoring", "N"),
    timevar = "t2",
    direction = "wide"
  )
  names(out) <- sub("^value\\.", "", names(out))
  out
}

create_table <- function(path = file.path("tables", "simulation_table.xlsx")) {
  results <- create_table_data()
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  writexl::write_xlsx(create_table_sheet(results), path)
  path
}

aggregate_predictions <- function(grid, predictions) {
  predictions <- do.call(cbind, predictions)
  true <- theta(
    c(grid$conditioning_value, grid$target_grid),
    c(grid$target_grid, grid$conditioning_value)
  )
  avg <- rowMeans(predictions)
  med <- apply(predictions, 1, median)
  se_empirical <- apply(predictions, 1, sd)
  bias <- rowMeans(predictions - true)
  mse <- (avg - true)^2 + se_empirical^2
  lwr <- apply(predictions, 1, \(x) quantile(x, probs = 0.025))
  upr <- apply(predictions, 1, \(x) quantile(x, probs = 0.975))
  data.frame(
    true = true,
    mean = avg,
    median = med,
    se_empirical = se_empirical,
    bias = bias,
    mse = mse,
    lwr = lwr,
    upr = upr
  )
}

plot_results <- function(grid, results, store) {
  results1 <- results |>
    dplyr::slice_head(n = nrow(grid)) |>
    dplyr::mutate(t1 = grid$conditioning_value, t2 = grid$target_grid)
  results2 <- results |>
    dplyr::slice_tail(n = nrow(grid)) |>
    dplyr::mutate(t2 = grid$conditioning_value, t1 = grid$target_grid)

  filename <- glue::glue("plots/sim_{store}.pdf")
  pdf(filename, width = 14, height = 9)
  par(
    mfrow = c(2, 3),
    mar = c(5, 7, 4, 2),
    cex.main = 2,
    cex.lab = 2,
    cex.axis = 2, # Axis parameters
    bty = "l", # Only draw axes without additional box
    lwd = 2
  )
  for (i in unique(results1$t1)) {
    subgrid <- subset(results1, t1 == i)
    plot(
      subgrid$t2,
      subgrid$true,
      type = "n",
      ylim = c(max(min(subgrid$true) - 4, 0), max(subgrid$true) + 4),
      xlab = expression(t[2]),
      ylab = parse(text = paste0("hat(theta)(", round(i, 2), ",t[2])"))
    )
    polygon(
      c(subgrid$t2, rev(subgrid$t2)),
      c(subgrid$lwr, rev(subgrid$upr)),
      col = scales::alpha("grey", 0.8),
      border = NA
    )
    lines(subgrid$t2, subgrid$mean)
    lines(subgrid$t2, subgrid$true, lty = 2)
  }
  for (i in unique(results2$t2)) {
    subgrid <- subset(results2, t2 == i)
    plot(
      subgrid$t1,
      subgrid$true,
      type = "n",
      ylim = c(max(min(subgrid$true) - 4, 0), max(subgrid$true) + 4),
      xlab = expression(t[1]),
      ylab = parse(text = paste0("hat(theta)(t[1],", round(i, 2), ")"))
    )
    polygon(
      c(subgrid$t1, rev(subgrid$t1)),
      c(subgrid$lwr, rev(subgrid$upr)),
      col = scales::alpha("grey", 0.8),
      border = NA
    )
    lines(subgrid$t1, subgrid$mean)
    lines(subgrid$t1, subgrid$true, lty = 2)
  }
  par(mfrow = c(1, 1))
  dev.off()

  return(filename)
}

# TODO ylabel aanpassen
plot_results_bias <- function(grid, results, results_poly, store) {
  results$bias_poly <- results_poly$bias
  results1 <- results |>
    dplyr::slice_head(n = nrow(grid)) |>
    dplyr::mutate(t1 = grid$conditioning_value, t2 = grid$target_grid) |>
    dplyr::filter_all(all_vars(!is.infinite(.)))
  results2 <- results |>
    dplyr::slice_tail(n = nrow(grid)) |>
    dplyr::mutate(t2 = grid$conditioning_value, t1 = grid$target_grid) |>
    dplyr::filter_all(all_vars(!is.infinite(.)))

  filename <- glue::glue("plots/bias_{store}.pdf")
  pdf(filename, width = 14, height = 9)
  par(
    mfrow = c(2, 3),
    mar = c(5, 7, 4, 2),
    cex.main = 2,
    cex.lab = 2,
    cex.axis = 2, # Axis parameters
    bty = "l", # Only draw axes without additional box
    lwd = 2
  )
  for (i in unique(results1$t1)) {
    subgrid <- subset(results1, t1 == i)
    plot(
      subgrid$t2,
      subgrid$bias,
      type = "n",
      ylim = c(
        min(subgrid$bias, subgrid$bias_poly),
        max(subgrid$bias, subgrid$bias_poly)
      ),
      xlab = expression(t[2]),
      ylab = parse(
        text = glue::glue(
          "hat(theta)({round(i, 2)},t[2]) - theta({round(i, 2)},t[2])"
        )
      )
    )
    lines(subgrid$t2, subgrid$bias)
    lines(subgrid$t2, subgrid$bias_poly, lty = 2)
    abline(h = 0, lty = 3, col = "red")
  }
  for (i in unique(results2$t2)) {
    subgrid <- subset(results2, t2 == i)
    plot(
      subgrid$t1,
      subgrid$bias,
      type = "n",
      ylim = c(
        min(subgrid$bias, subgrid$bias_poly),
        max(subgrid$bias, subgrid$bias_poly)
      ),
      xlab = expression(t[1]),
      ylab = parse(
        text = glue::glue(
          "hat(theta)(t[1],{round(i, 2)}) - theta(t[1],{round(i, 2)})"
        )
      )
    )
    lines(subgrid$t1, subgrid$bias)
    lines(subgrid$t1, subgrid$bias_poly, lty = 2)
    abline(h = 0, lty = 3, col = "red")
  }
  par(mfrow = c(1, 1))
  dev.off()

  return(filename)
}

plot_results_mse <- function(grid, results, results_poly, store) {
  results$mse_poly <- results_poly$mse
  results1 <- results |>
    dplyr::slice_head(n = nrow(grid)) |>
    dplyr::mutate(t1 = grid$conditioning_value, t2 = grid$target_grid)
  # dplyr::filter_all(all_vars(!is.infinite(.)))
  results2 <- results |>
    dplyr::slice_tail(n = nrow(grid)) |>
    dplyr::mutate(t2 = grid$conditioning_value, t1 = grid$target_grid)
  # dplyr::filter_all(all_vars(!is.infinite(.)))

  filename <- glue::glue("plots/mse_{store}.pdf")
  pdf(filename, width = 14, height = 9)
  par(
    mfrow = c(2, 3),
    mar = c(5, 7, 4, 2),
    cex.main = 2,
    cex.lab = 2,
    cex.axis = 2, # Axis parameters
    bty = "l", # Only draw axes without additional box
    lwd = 2
  )
  for (i in unique(results1$t1)) {
    subgrid <- subset(results1, t1 == i)
    if (sum(is.infinite(subgrid$mse)) > 1) {
      plot.new()
      next
    }
    plot(
      subgrid$t2,
      subgrid$mse,
      type = "n",
      ylim = c(0, max(subgrid$mse, subgrid$mse_poly)),
      xlab = expression(t[2]),
      ylab = parse(text = glue::glue("MSE(hat(theta)({round(i, 2)},t[2]))"))
    )
    lines(subgrid$t2, subgrid$mse)
    lines(subgrid$t2, subgrid$mse_poly, lty = 2)
  }
  for (i in unique(results2$t2)) {
    subgrid <- subset(results2, t2 == i)
    if (sum(is.infinite(subgrid$mse)) > 1) {
      plot.new()
      next
    }
    plot(
      subgrid$t1,
      subgrid$mse,
      type = "n",
      ylim = c(0, max(subgrid$mse, subgrid$mse_poly)),
      xlab = expression(t[1]),
      ylab = parse(text = glue::glue("MSE(hat(theta)(t[1],{round(i, 2)}))"))
    )
    lines(subgrid$t1, subgrid$mse)
    lines(subgrid$t1, subgrid$mse_poly, lty = 2)
  }
  par(mfrow = c(1, 1))
  dev.off()

  return(filename)
}

parse_scenario <- function(s) {
  pattern <- "cens([0-9]+)_([0-9]+)_([a-zA-Z0-9]+)$"
  m <- regexec(pattern, s)
  matches <- regmatches(s, m)[[1]]

  if (length(matches) < 4) {
    stop(sprintf(
      "Scenario string '%s' does not match pattern '..._cens<num>_<num>_<type>'",
      s
    ))
  }

  list(
    cens = as.numeric(matches[2]),
    n = as.numeric(matches[3]),
    type = matches[4]
  )
}
