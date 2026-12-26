# Estimation of the cross ratio function using penalized tensor product splines

<sup>1*</sup>Miguel Beynaerts, <sup>1,2</sup>Steven Abrams, <sup>1,3</sup>Niel Hens, <sup>1</sup>Anneleen Verhasselt

<b>Affiliations</b>

<sup>1</sup> I-BioStat, Data Science Institute, Hasselt University, Belgium;
<sup>2</sup> Global Health Institute, Department of Family Medicine and Population Health, University of Antwerp, Belgium;
<sup>3</sup> Centre for Health Economic Research and Modelling Infectious Diseases, Vaccine & Infectious Disease Institute, University of Antwerp, Belgium
<sup>*</sup>Corresponding author: miguel.beynaerts@uhasselt.be

## Repository and reuse information

This open access repository accompanies the article "Estimation of the cross ratio function using penalized tensor product splines" (Beynaerts et al.). It provides all data and code needed to repeat the analyses and reproduce the figures and tables.
When using the code and/or data available here, please refer to the project license and cite the article using the following citation:

Beynaerts et al. "Estimation of the cross ratio function using penalized tensor product splines". Lifetime Data Analysis; 2027.

```
@article{beynaerts2027,
title = {Estimation of the cross ratio function using penalized tensor product splines},
journal = {Lifetime Data Analysis},
author = {Beynaerts, Miguel and Abrams, Steven and Hens, Niel and Verhasselt, Anneleen},
year = {2027}
}
```

The estimator itself is implemented in the R package [`crossratio`](https://github.com/mbeynaerts/crossratio). This repository only contains the code that uses that package to run the simulation studies and the data application in the manuscript.

## Content description

```
.
├── CCASAnet/                    Data application (Section 4 and Appendix E)
│   ├── data/CCASAnetData.rda    CCASAnet data set
│   ├── ccasanet.R               Fits the spline estimator to one CCASAnet site
│   ├── analysis.R               Plots the fitted cross ratio functions (Section 4)
│   ├── convergence.R            Plots the sensitivity to the spline dimension (Appendix E)
│   └── plots/{A,B,C,E}/         Figures per CCASAnet site
├── cosine_model/                Simulation: cosine model
├── cosine_model_jackknife/      Simulation: cosine model, jackknife standard errors
├── frank_model/
│   ├── tau31/                   Simulation: Frank copula, Kendall's tau = 0.31
│   ├── tau56/                   Simulation: Frank copula, Kendall's tau = 0.56
│   └── tau71/                   Simulation: Frank copula, Kendall's tau = 0.71
└── mixture_model/
    ├── exponential/             Simulation: mixture copula, exponential margins
    └── uniform/                 Simulation: mixture copula, uniform margins
```

Every simulation folder is a self-contained R project with the same layout:

```
<pipeline>/
├── .Rprofile          Activates renv when R is started in this folder
├── renv.lock          Exact R and package versions used (renv)
├── renv/              renv infrastructure (activate.R, settings.json)
├── _dependencies.R    Declares qs2 so that renv records it (never run)
├── _targets.R         The targets pipeline (data generation → fit → prediction → summaries → figures)
├── R/functions.R      Model-specific functions: data generation, true cross ratio, grids, summaries, plots
├── run.R              Command-line entry point that runs the pipeline for one scenario (optparse)
├── post_process.R     Builds the tables (and extra figures) from the finished pipeline stores
├── plots/             Figures (PDF)
└── tables/            Tables (xlsx)
```

## Software requirements

- **R ≥ 4.6.2.** The R version used for each pipeline is recorded in its `renv.lock`.
- **renv** (version 1.2.4 was used). It is bootstrapped automatically the first time R is started in a pipeline folder (see below).
- A C/C++ and Fortran toolchain may be needed if packages have to be compiled from source (Rtools on Windows, Xcode command line tools on macOS, `r-base-dev` or equivalent on Linux).
- The main R packages used are:

| Package | Role |
|---|---|
| [`crossratio`](https://github.com/mbeynaerts/crossratio) | Implementation of the proposed estimator (installed from GitHub) |
| [`targets`](https://docs.ropensci.org/targets/) | Pipeline tool that runs and caches the simulation study |
| [`crew`](https://wlandau.github.io/crew/) | Runs pipeline targets in parallel on local worker processes |
| [`optparse`](https://cran.r-project.org/package=optparse) | Command-line arguments for `run.R`, `post_process.R` and `analysis.R` |
| [`qs2`](https://cran.r-project.org/package=qs2) | Fast storage format for target objects (`format = "qs"`) |
| `copula`, `dplyr`, `ggplot2`, `glue`, `scales`, `writexl` | Data generation, data wrangling, figures and table export |

You do not need to install these packages by hand: `renv::restore()` installs the exact versions listed in each `renv.lock`.

## Reproducing the simulation studies

The general workflow is the same for every simulation folder. The steps below use `frank_model/tau31` as an example.

### 1. Set up the package library with renv

Each simulation folder has its own [renv](https://rstudio.github.io/renv/) project, so the package versions of one pipeline never interfere with another pipeline or with your own R library. The R project folder is always the folder that contains `_targets.R` (for example `frank_model/tau31`), **not** the repository root.

1. Start R with the pipeline folder as working directory, for example:
   ```sh
   cd frank_model/tau31
   R
   ```
   In RStudio or Positron, open the folder as a project instead.
2. On start-up, `.Rprofile` runs `source("renv/activate.R")`. If renv is not installed yet, it downloads and installs the version recorded in `renv.lock`, and from then on R uses the project's private library instead of your user library.
3. Install all packages at the versions recorded in the lockfile:
   ```r
   renv::restore()
   ```
   This installs the CRAN packages from the repository recorded in `renv.lock` and `crossratio` from GitHub at the recorded commit. renv keeps a global package cache, so restoring the other pipelines afterwards is much faster.
4. Check that the library matches the lockfile:
   ```r
   renv::status()
   ```

> [!NOTE]
> If renv does not activate automatically (for example because the folder was opened from another working directory), run `source("renv/activate.R")` from inside the pipeline folder, or call `renv::load("path/to/pipeline")`.

### 2. Run a scenario with `run.R` (optparse + targets)

The simulation study is implemented as a [targets](https://docs.ropensci.org/targets/) pipeline in `_targets.R`. For each of the `B = 500` Monte Carlo replicates, the pipeline:

1. generates a censored bivariate data set (`data`, seeded with the replicate number);
2. fits the penalized tensor product spline estimator (`fit`) and, in most pipelines, the polynomial estimator used for comparison (`fit_poly`);
3. predicts the cross ratio function on a grid (`predictions`, `log_predictions`, `predictions_poly`);
4. aggregates the predictions over all replicates (`results`, `log_results`, `results_poly`);
5. writes the figures (`plot`, `plot_bias`, `plot_mse`) to `plots/`.

Each simulation scenario is stored in its own targets **store**, a folder named after the scenario. `run.R` uses [optparse](https://cran.r-project.org/package=optparse) to read the store name from the command line, passes it to `_targets.R` through the environment variable `PIPELINE_STORE`, and calls `targets::tar_make(store = <store>)`. Run it from the pipeline folder (renv activates through `.Rprofile`):

```sh
cd frank_model/tau31
Rscript run.R --store frank_cens30_500_ps
# short form
Rscript run.R -s frank_cens60_1000_ps
# list the available options
Rscript run.R --help
```

| Option | Default | Description |
|---|---|---|
| `-s`, `--store` | `<model>_cens30_500_ps` | Name of the targets store, which also defines the simulation scenario |

#### Scenario (store) names

`_targets.R` reads the scenario settings from the store name with `parse_scenario()`. Store names follow the pattern

```
<model>_cens<censoring>_<n>_<type>
```

| Field | Values | Meaning |
|---|---|---|
| `<model>` | `frank`, `cosine`, `mixture` | Data-generating model (descriptive only) |
| `<censoring>` | `30`, `60` | Censoring level. It is mapped to the censoring-distribution parameter in `_targets.R`; any other value stops the pipeline |
| `<n>` | e.g. `500`, `750`, `1000` | Sample size of each simulated data set |
| `<type>` | `ps`, `bs` | Spline basis: P-splines (`ps`) or B-splines (`bs`) |

For example, `frank_cens60_750_ps` fits P-splines to 500 data sets of size 750 with the higher censoring level. To reproduce all scenarios of a pipeline, run `run.R` once per store, for example:

```sh
for cens in 30 60; do
  for n in 500 750 1000; do
    Rscript run.R --store frank_cens${cens}_${n}_ps
  done
done
```

#### Parallel computing and resuming

- Targets are run in parallel through `crew_controller_local(workers = 8)` in `_targets.R`. Change `workers` to the number of cores you want to use. Each replicate is seeded through its replicate number (`seed = sim_ids`), so the results do not depend on the number of workers or on the order in which replicates finish.
- The store (e.g. `frank_model/tau31/frank_cens30_500_ps/`) caches every finished target. If a run is interrupted, running the same command again continues where it stopped and skips targets that are up to date. Use `targets::tar_destroy(store = "<store>")` to start a scenario from scratch.
- The stores are not part of this repository because of their size; they are created when you run the pipeline.

#### Inspecting a store

From an R session in the pipeline folder:

```r
library(targets)
Sys.setenv(PIPELINE_STORE = "frank_cens30_500_ps")      # _targets.R needs it to load
tar_visnetwork(store = "frank_cens30_500_ps")           # dependency graph
tar_progress_summary(store = "frank_cens30_500_ps")     # progress of a running or finished pipeline
tar_read(log_results, store = "frank_cens30_500_ps")    # mean, standard errors and coverage on the table grid
tar_read(results, store = "frank_cens30_500_ps")        # aggregated predictions used in the figures
```

### 3. Post-processing: tables and extra figures

After all scenarios of a pipeline have finished, run:

```sh
Rscript post_process.R
```

The figures of each scenario (`plots/sim_<store>.pdf`, `plots/bias_<store>.pdf`, `plots/mse_<store>.pdf`) are already written by `run.R` through the plot targets. `post_process.R` adds the simulation tables and, in some pipelines, figures of an example data set:

- **Table** (`frank_model/tau31`, `tau56`, `tau71` and `cosine_model`): `create_table()` reads the `log_results` target from the six P-spline stores `<model>_cens{30,60}_{500,750,1000}_ps` and writes `tables/simulation_table.xlsx`. Each cell has the form `mean (empirical SE, model-based SE, coverage %)`. All six stores must exist before you run `post_process.R` in these pipelines.
- **Example data set** (`frank_model/tau31`, `tau56`, `cosine_model_jackknife` and both mixture pipelines): `plots/pairs_uncensored.pdf` and `plots/pairs_censored.pdf` show one simulated sample of 200 pairs without and with censoring.

### Overview of the simulation pipelines

| Folder | Data-generating model | Notes |
|---|---|---|
| `frank_model/tau31` | Frank copula (parameter 3), uniform margins | Spline and polynomial estimators |
| `frank_model/tau56` | Frank copula (parameter 7), uniform margins | Spline and polynomial estimators |
| `frank_model/tau71` | Frank copula (parameter 12), uniform margins | Spline and polynomial estimators |
| `cosine_model` | Cosine model | Spline and polynomial estimators |
| `cosine_model_jackknife` | Cosine model | Jackknife standard errors (`jackknife = TRUE`); no polynomial fit or figures |
| `mixture_model/exponential` | Mixture of Clayton, Frank and Gumbel copulas, exponential margins | Spline and polynomial estimators |
| `mixture_model/uniform` | Mixture of Clayton, Frank and Gumbel copulas, uniform margins | Spline and polynomial estimators |

## Reproducing the data application (CCASAnet)

The `CCASAnet` folder contains the analysis of the time to regimen change and time to viral failure in the CCASAnet cohort (McGowan et al., 2007; data as in Eden et al., 2023). These scripts are plain R scripts, not a targets pipeline, and they have no renv lockfile. Run them from the `CCASAnet` folder in an R session where `crossratio`, `optparse`, `glue` and `scales` are installed, for example the library of one of the simulation pipelines.

1. **Fit the model** with `ccasanet.R`. Set the site (`loc`, one of `A`, `B`, `C`, `E`), the spline type (`type`, `ps` or `bs`) and the spline dimension (`df`) at the top of the script. Small random jitter (seed 123) is added to break ties, because the estimator assumes no ties. The fit is saved as `eden-<df>-<type>-<loc>.RDS`. Move it to `data/<loc>/` for the next steps.
2. **Plot the fitted cross ratio functions** (Section 4) with `analysis.R`, which reads the site and dimension through optparse:
   ```sh
   Rscript analysis.R --loc A --df 25
   ```
   | Option | Default | Description |
   |---|---|---|
   | `-l`, `--loc` | `A` | CCASAnet site (`A`, `B`, `C` or `E`) |
   | `-d`, `--df` | `25` | Spline dimension of the fits to load |

   The script expects `data/<loc>/eden-<df>-ps-<loc>.RDS` and `data/<loc>/eden-<df>-bs-<loc>.RDS` and writes its figures to `plots/<loc>/df<df>/`.
3. **Sensitivity to the spline dimension** (Appendix E) with `convergence.R`. It requires the site A P-spline fits with dimensions 17, 25, 30, 40 and 50 and the B-spline fits with dimensions 30 and 50 in `data/A/`, and writes `plots/convergenceA.pdf`.

## License

The code in this repository is released under the MIT license (see [`LICENSE`](LICENSE)).

## Contact

For questions about the code or the manuscript, contact Miguel Beynaerts (miguel.beynaerts@uhasselt.be) or open an issue in this repository.
