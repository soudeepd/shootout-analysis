# Helper functions for the penalty-shootout workflow.
#
# These helpers are intentionally lightweight and are written to mirror the
# structure of the main analysis code used in the paper.

suppressPackageStartupMessages({
  library(tidyverse)
  library(loo)
  library(rstan)
})

# -----------------------------------------------------------------------------
# Build a grouped PSIS-LOO object at the shootout level.
#
# Stan returns pointwise log-likelihood contributions at the kick level. To
# respect within-shootout dependence when comparing models, we sum the kick-level
# log-likelihood values over all kicks within a shootout and treat each shootout
# as one cross-validation unit.
# -----------------------------------------------------------------------------
compute_grouped_loo <- function(fit, match_id, n_chains = 4L, draws_per_chain = 2000L) {
  ll_point <- rstan::extract(fit, pars = "log_lik")$log_lik

  if (length(dim(ll_point)) == 3L) {
    ll_point <- aperm(ll_point, c(1, 2, 3))
    dim(ll_point) <- c(dim(ll_point)[1] * dim(ll_point)[2], dim(ll_point)[3])
  }

  shoot_ids <- as.integer(match_id)
  M <- max(shoot_ids)

  ll_group <- matrix(0, nrow = nrow(ll_point), ncol = M)
  for (m in seq_len(M)) {
    idx <- which(shoot_ids == m)
    if (length(idx) > 0) {
      ll_group[, m] <- rowSums(ll_point[, idx, drop = FALSE])
    }
  }

  chain_id <- rep(seq_len(n_chains), each = draws_per_chain)
  r_eff_group <- loo::relative_eff(ll_group, chain_id = chain_id, log_scale = TRUE)
  loo::loo(ll_group, r_eff = r_eff_group, moment_match = TRUE)
}

# -----------------------------------------------------------------------------
# Compute skill-share summaries for models that include the relevant variance
# components. The exact formula depends on the model structure.
# -----------------------------------------------------------------------------
skillshare_M0 <- function(fit) {
  post <- rstan::extract(fit)
  ss <- (post$sigma_a^2 + post$sigma_b^2 + post$sigma_c^2) /
    (post$sigma_a^2 + post$sigma_b^2 + post$sigma_c^2 +
       post$sigma_u^2 / (1 - post$phi^2) + (pi^2 / 3))
  quantile(ss, c(0.025, 0.5, 0.975), na.rm = TRUE)
}

skillshare_M1 <- function(fit) {
  post <- rstan::extract(fit)
  ss <- rep(0, length(post$sigma_u))
  quantile(ss, c(0.025, 0.5, 0.975), na.rm = TRUE)
}

skillshare_M2 <- function(fit) {
  post <- rstan::extract(fit)
  ss <- (post$sigma_a^2 + post$sigma_b^2 + post$sigma_c^2) /
    (post$sigma_a^2 + post$sigma_b^2 + post$sigma_c^2 + post$sigma_u^2 + (pi^2 / 3))
  quantile(ss, c(0.025, 0.5, 0.975), na.rm = TRUE)
}

skillshare_M3 <- function(fit) {
  post <- rstan::extract(fit)
  ss <- rep(0, length(post$sigma_u))
  quantile(ss, c(0.025, 0.5, 0.975), na.rm = TRUE)
}

skillshare_M4 <- function(fit) {
  post <- rstan::extract(fit)
  ss <- (post$sigma_c^2) / (post$sigma_c^2 + post$sigma_u^2 + (pi^2 / 3))
  quantile(ss, c(0.025, 0.5, 0.975), na.rm = TRUE)
}

# -----------------------------------------------------------------------------
# Build model-specific Stan data lists from the common prepared analysis object.
# -----------------------------------------------------------------------------
build_stan_data <- function(prep, model = c("M0", "M1", "M2", "M3", "M4")) {
  model <- match.arg(model)

  common <- list(
    N = prep$N,
    M = prep$M,
    S = prep$S,
    Gk = prep$Gk,
    V = prep$V,
    P = prep$P,
    Z = as.integer(prep$df$Scored),
    X = prep$X,
    player_id = as.integer(prep$df$player_id),
    gk_id = as.integer(prep$df$gk_id),
    club_id = as.integer(prep$df$club_id),
    match_id = as.integer(prep$df$match_id),
    t_in_match = as.integer(prep$df$t_in_match),
    alpha0 = prep$alpha0,
    xi = 5
  )

  if (model == "M0") {
    common
  } else if (model == "M1") {
    list(
      N = prep$N, M = prep$M, P = prep$P,
      Z = as.integer(prep$df$Scored),
      X = prep$X,
      match_id = as.integer(prep$df$match_id),
      t_in_match = as.integer(prep$df$t_in_match),
      alpha0 = prep$alpha0,
      xi = 5
    )
  } else if (model == "M2") {
    common
  } else if (model == "M3") {
    list(
      N = prep$N, P = prep$P,
      Z = as.integer(prep$df$Scored),
      X = prep$X,
      alpha0 = prep$alpha0,
      xi = 5
    )
  } else if (model == "M4") {
    list(
      N = prep$N, M = prep$M, S = prep$S, Gk = prep$Gk, V = prep$V, P = prep$P,
      Z = as.integer(prep$df$Scored),
      X = prep$X,
      club_id = as.integer(prep$df$club_id),
      match_id = as.integer(prep$df$match_id),
      t_in_match = as.integer(prep$df$t_in_match),
      alpha0 = prep$alpha0,
      xi = 5
    )
  }
}

# -----------------------------------------------------------------------------
# Fit one Stan model and return a standard output bundle.
# -----------------------------------------------------------------------------
fit_one_model <- function(model_name, prep, stan_dir = "stan",
                          seed = 2025, chains = 4, iter = 5000,
                          warmup = 3000, thin = 1,
                          adapt_delta = 0.95, max_treedepth = 12) {
  stan_file <- file.path(stan_dir, paste0("shootout_", model_name, ".stan"))
  if (!file.exists(stan_file)) {
    stop("Stan file not found: ", stan_file)
  }

  stan_data <- build_stan_data(prep, model = model_name)

  st <- rstan::stanc(file = stan_file)
  sm <- rstan::stan_model(stanc_ret = st, verbose = FALSE)

  fit <- rstan::sampling(
    object = sm,
    data = stan_data,
    seed = seed,
    init = 0,
    chains = chains,
    iter = iter,
    warmup = warmup,
    thin = thin,
    control = list(adapt_delta = adapt_delta, max_treedepth = max_treedepth)
  )

  draws_per_chain <- (iter - warmup) / thin
  loo_obj <- compute_grouped_loo(fit, prep$df$match_id, n_chains = chains, draws_per_chain = draws_per_chain)

  list(
    stan_data = stan_data,
    stan_model = sm,
    fit = fit,
    loo = loo_obj
  )
}
