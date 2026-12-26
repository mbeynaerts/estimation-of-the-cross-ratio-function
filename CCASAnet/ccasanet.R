# =====================================================================
# Estimation of the cross ratio function using penalized tensor product splines
# Author: Miguel Beynaerts
# Email: miguel.beynaerts@uhasselt.be
# Last modified: 26/12/2026 11:51:51
# License: MIT
#
# Description:
# This R file can be used to fit the spline-based estimator of the cross ratio function, proposed in Beynaerts et al. (2027), on the CCASAnet dataset. The quantity of interest is the time-varying dependence between the time to viral failure and the time to regimen change.
#
# References:
# Beynaerts et al. "Estimation of the cross ratio function using penalized tensor product splines". Lifetime Data Analysis, 2027.
# McGowan et al. "Cohort Profile: Caribbean, Central and South America Network for HIV research (CCASAnet) collaboration within the International Epidemiologic Databases to Evaluate AIDS (IeDEA) programme". International Journal of Epidemiology, 2007.
# Eden et al. "Spearman-like correlation measure adjusting for covariates in bivariate survival data". Biometrical Journal, 2023.
# ======================================================================

library(crossratio)

load("data/CCASAnetData.rda")

cores <- 10

df <- 25
loc <- "A" # CCASAnet region
type <- "ps" # Spline type to fit

CCASAnetData <- subset(CCASAnetData, site == loc)

# Because of the no-tie assumption used in the derivation of the estimator, some jittering is needed to break any ties
set.seed(123)
t1 <- rlnorm(
  nrow(CCASAnetData),
  meanlog = log(CCASAnetData$timeToRegimenChange),
  sdlog = 0.0005
)
t2 <- rlnorm(
  nrow(CCASAnetData),
  meanlog = log(CCASAnetData$timeToViralFailure),
  sdlog = 0.0005
)

cens1 <- CCASAnetData$regimenChange
cens2 <- CCASAnetData$viralFailure

fit <- fit(
  biSurv(t1, t2, cens1, cens2),
  method = "spline",
  control = list(dim = df, type = type),
  progress = FALSE,
  jackknife = FALSE
)

saveRDS(fit, glue::glue("eden-{df}-{type}-{loc}.RDS"))
