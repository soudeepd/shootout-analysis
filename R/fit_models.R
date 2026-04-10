# Fit the five Stan models used in the paper and save the resulting objects.
#
# This script assumes that data_prep.R has already been run and that the working
# directory is the repository root.

suppressPackageStartupMessages({
  library(tidyverse)
  library(rstan)
  library(loo)
  library(posterior)
})

source(file.path("R", "helpers.R"))

prep_file <- file.path("data", "derived", "analysis_data.rds")
if (!file.exists(prep_file)) {
  stop("Prepared data not found. Run R/data_prep.R first.")
}
prep <- readRDS(prep_file)

# Stan settings matching the main paper as closely as possible.
rstan::rstan_options(auto_write = TRUE)
options(mc.cores = parallel::detectCores())

model_names <- c("M0", "M1", "M2", "M3", "M4")
control_list <- list(
  M0 = list(adapt_delta = 0.95, max_treedepth = 12),
  M1 = list(adapt_delta = 0.95, max_treedepth = 12),
  M2 = list(adapt_delta = 0.95, max_treedepth = 15),
  M3 = list(adapt_delta = 0.95, max_treedepth = 12),
  M4 = list(adapt_delta = 0.95, max_treedepth = 12)
)

fit_list <- vector("list", length(model_names))
names(fit_list) <- model_names

for (nm in model_names) {
  message("Fitting ", nm, " ...")

  fit_list[[nm]] <- fit_one_model(
    model_name = nm,
    prep = prep,
    stan_dir = "stan",
    seed = 2025,
    chains = 4,
    iter = 5000,
    warmup = 3000,
    thin = 1,
    adapt_delta = control_list[[nm]]$adapt_delta,
    max_treedepth = control_list[[nm]]$max_treedepth
  )

  # Print compact diagnostics to console.
  message("Finished ", nm)
  print(rstan::check_hmc_diagnostics(fit_list[[nm]]$fit))
}

# Save individual objects in the same style as the paper's main code.
M0 <- list(fit_list$M0$stan_data, fit_list$M0$stan_model, fit_list$M0$fit, fit_list$M0$loo)
M1 <- list(fit_list$M1$stan_data, fit_list$M1$stan_model, fit_list$M1$fit, fit_list$M1$loo)
M2 <- list(fit_list$M2$stan_data, fit_list$M2$stan_model, fit_list$M2$fit, fit_list$M2$loo)
M3 <- list(fit_list$M3$stan_data, fit_list$M3$stan_model, fit_list$M3$fit, fit_list$M3$loo)
M4 <- list(fit_list$M4$stan_data, fit_list$M4$stan_model, fit_list$M4$fit, fit_list$M4$loo)

save(M0, M1, M2, M3, M4, file = file.path("results", "alloutputs_main.RData"))

# Save a compact summary table for quick inspection.
summary_tbl <- tibble(
  model = model_names,
  looic = c(M0[[4]]$estimates["looic", "Estimate"],
            M1[[4]]$estimates["looic", "Estimate"],
            M2[[4]]$estimates["looic", "Estimate"],
            M3[[4]]$estimates["looic", "Estimate"],
            M4[[4]]$estimates["looic", "Estimate"]),
  elpd_loo = c(M0[[4]]$estimates["elpd_loo", "Estimate"],
               M1[[4]]$estimates["elpd_loo", "Estimate"],
               M2[[4]]$estimates["elpd_loo", "Estimate"],
               M3[[4]]$estimates["elpd_loo", "Estimate"],
               M4[[4]]$estimates["elpd_loo", "Estimate"])
)

