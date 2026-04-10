# eval_functions.R
# ------------------------------------------------------------------------------
# Helper functions for posterior predictive evaluation, grouped PSIS-LOO, and
# skill-impact analysis for penalty shootout models fitted in Stan.
#
# Expected inputs:
# - rstan fit objects containing:
#     alpha, beta
#     and optionally a, b, c, phi, sigma_u, eps_u, u_gq, log_lik
# - kick-level data frame `df` with columns:
#     match_id, t_in_match, Order, Scored, player_id, gk_id, club_id
# - design matrix `X` used in Stan fitting (same row order as `df`)
#
# Main exported functions:
# - simulate_skill_impact_with_u()
# - loo_predict_shootouts()
# - predict_all_models_loo()
# ------------------------------------------------------------------------------

# ------------------------------------------------------------------------------
# Low-level helpers
# ------------------------------------------------------------------------------

# Extract a draws matrix for a parameter from an rstan fit.
.get_mat <- function(fit, pars) {
  out <- as.matrix(fit, pars = pars)
  if (is.null(out) || ncol(out) == 0) {
    stop(sprintf("Parameter '%s' not found in fit.", pars), call. = FALSE)
  }
  out
}

# Extract parameter draws safely; return NULL if parameter is absent.
.get_opt_mat <- function(fit, pars) {
  out <- tryCatch(as.matrix(fit, pars = pars), error = function(e) NULL)
  if (!is.null(out) && ncol(out) == 0) out <- NULL
  out
}

# Numerically stable softmax.
.softmax <- function(log_weights) {
  log_weights <- log_weights - max(log_weights)
  w <- exp(log_weights)
  w / sum(w)
}

# Extract normalized PSIS weights from a loo::psis object.
get_psis_weights <- function(psis_obj) {
  log_weights <- if (!is.null(psis_obj$log_weights)) {
    psis_obj$log_weights
  } else {
    psis_obj$lw_smooth
  }
  .softmax(log_weights)
}

# Bernoulli-logit log PMF evaluated elementwise.
bernoulli_logit_lpmf_vec <- function(z, eta) {
  z * (-log1p(exp(-eta))) + (1 - z) * (-log1p(exp(eta)))
}

# Check that required columns exist in a data frame.
.check_required_columns <- function(df, required_cols) {
  missing_cols <- setdiff(required_cols, colnames(df))
  if (length(missing_cols) > 0) {
    stop(
      sprintf(
        "Missing required columns in df: %s",
        paste(missing_cols, collapse = ", ")
      ),
      call. = FALSE
    )
  }
}

# ------------------------------------------------------------------------------
# Shootout simulation
# ------------------------------------------------------------------------------

# Simulate a single shootout outcome given per-kick probabilities and a 0/1 order
# vector (1 = team shooting first in the pair, 0 = team shooting second).
simulate_shootout_once <- function(p, order_vec) {
  first <- 0L
  second <- 0L
  n <- length(p)
  
  for (i in seq_len(n)) {
    z <- stats::rbinom(1, 1, p[i])
    
    if (order_vec[i] == 1) {
      first <- first + z
    } else {
      second <- second + z
    }
    
    kicks_first <- sum(order_vec[seq_len(i)] == 1)
    kicks_second <- i - kicks_first
    remain_first <- max(0, 5 - kicks_first)
    remain_second <- max(0, 5 - kicks_second)
    
    # Early stopping during the first 5 kicks per side.
    if (kicks_first <= 5 && kicks_second <= 5) {
      if (first > second + remain_second) return(1L)
      if (second > first + remain_first) return(0L)
    }
  }
  
  # If still tied, assume sequence includes sudden death.
  # If unresolved, break tie randomly (rare fallback).
  if (first > second) {
    1L
  } else if (second > first) {
    0L
  } else {
    sample(c(0L, 1L), size = 1)
  }
}

# ------------------------------------------------------------------------------
# Latent AR(1) state reconstruction
# ------------------------------------------------------------------------------

# Reconstruct latent state draws U from a fit:
# - prefer u_gq if available;
# - else rebuild using eps_u, phi, sigma_u;
# - else return a zero matrix for models with no latent AR component.
get_u_draws_or_zero <- function(fit, N, match_id, t_in_match) {
  u_gq <- .get_opt_mat(fit, "u_gq")
  if (!is.null(u_gq)) return(u_gq)
  
  eps_u <- .get_opt_mat(fit, "eps_u")
  phi <- drop(.get_opt_mat(fit, "phi"))
  sigma_u <- drop(.get_opt_mat(fit, "sigma_u"))
  
  if (is.null(eps_u) || is.null(phi) || is.null(sigma_u)) {
    alpha <- .get_mat(fit, "alpha")
    return(matrix(0, nrow = nrow(alpha), ncol = N))
  }
  
  ord <- order(match_id, t_in_match)
  match_id_sorted <- match_id[ord]
  idx_by_match <- split(seq_len(N), match_id_sorted)
  
  D <- nrow(eps_u)
  U_sorted <- matrix(NA_real_, nrow = D, ncol = N)
  
  for (d in seq_len(D)) {
    phi_d <- phi[d]
    sigma_u_d <- sigma_u[d]
    sd1 <- sigma_u_d / sqrt(1 - phi_d^2 + 1e-12)
    eps_sorted <- eps_u[d, ord]
    
    for (blk in idx_by_match) {
      i1 <- blk[1]
      U_sorted[d, i1] <- sd1 * eps_sorted[i1]
      
      if (length(blk) > 1) {
        for (k in 2:length(blk)) {
          i <- blk[k]
          U_sorted[d, i] <- phi_d * U_sorted[d, blk[k - 1]] +
            sigma_u_d * eps_sorted[i]
        }
      }
    }
  }
  
  unsort_idx <- order(ord)
  U_sorted[, unsort_idx, drop = FALSE]
}

# Rebuild latent state draws U from a fit:
# - prefer u_gq if available;
# - else rebuild using eps_u, phi, sigma_u;
# - stop if neither is available.
get_u_draws <- function(fit, N, match_id, t_in_match) {
  U <- .get_opt_mat(fit, "u_gq")
  if (!is.null(U)) return(U)
  
  eps_u <- .get_mat(fit, "eps_u")
  phi <- drop(.get_mat(fit, "phi"))
  sigma_u <- drop(.get_mat(fit, "sigma_u"))
  
  ord <- order(match_id, t_in_match)
  if (!all(ord == seq_along(ord))) {
    warning(
      "Data are not sorted by (match_id, t_in_match); rebuilding U on the ",
      "sorted order and then restoring original row order."
    )
  }
  
  match_id_sorted <- match_id[ord]
  idx_by_match <- split(seq_len(N), match_id_sorted)
  
  D <- nrow(eps_u)
  U_sorted <- matrix(NA_real_, nrow = D, ncol = N)
  
  for (d in seq_len(D)) {
    phi_d <- phi[d]
    sigma_u_d <- sigma_u[d]
    sd1 <- sigma_u_d / sqrt(1 - phi_d^2 + 1e-12)
    eps_sorted <- eps_u[d, ord]
    
    for (blk in idx_by_match) {
      i1 <- blk[1]
      U_sorted[d, i1] <- sd1 * eps_sorted[i1]
      
      if (length(blk) > 1) {
        for (k in 2:length(blk)) {
          i <- blk[k]
          U_sorted[d, i] <- phi_d * U_sorted[d, blk[k - 1]] +
            sigma_u_d * eps_sorted[i]
        }
      }
    }
  }
  
  unsort_idx <- order(ord)
  U_sorted[, unsort_idx, drop = FALSE]
}

# ------------------------------------------------------------------------------
# Linear predictor construction
# ------------------------------------------------------------------------------

# Build per-kick logit eta for a block of rows using draw d.
# Here X_block, df_block, and U_block must already be subset to the same rows.
build_eta_block <- function(d, fit_mats, X_block, df_block, U_block) {
  alpha_d <- fit_mats$alpha[d]
  beta_d <- fit_mats$beta[d, ]
  base <- alpha_d + as.vector(X_block %*% beta_d)
  
  add_a <- if (!is.null(fit_mats$a)) fit_mats$a[d, df_block$player_id] else 0
  add_b <- if (!is.null(fit_mats$b)) fit_mats$b[d, df_block$gk_id] else 0
  add_c <- if (!is.null(fit_mats$c)) fit_mats$c[d, df_block$club_id] else 0
  add_u <- U_block[d, ]
  
  base + add_a + add_b + add_c + add_u
}

# ------------------------------------------------------------------------------
# Skill-impact analysis
# ------------------------------------------------------------------------------

# Compare posterior predictive shootout win probabilities with and without
# persistent player/team skill, keeping the latent AR component fixed.
simulate_skill_impact_with_u <- function(M0, df, X, ndraw = 400, Bsim = 100) {
  required_cols <- c("match_id", "t_in_match", "Order", "Scored",
                     "player_id", "gk_id", "club_id")
  .check_required_columns(df, required_cols)
  stopifnot(nrow(X) == nrow(df))
  
  fit <- M0[[3]]
  
  Alpha <- drop(.get_mat(fit, "alpha"))
  Beta <- .get_mat(fit, "beta")
  A <- .get_mat(fit, "a")
  B <- .get_mat(fit, "b")
  Cmat <- .get_mat(fit, "c")
  
  N <- nrow(df)
  U <- get_u_draws(fit, N, df$match_id, df$t_in_match)
  
  D_all <- nrow(Beta)
  sel <- if (ndraw < D_all) sample.int(D_all, ndraw) else seq_len(D_all)
  
  Alpha <- Alpha[sel]
  Beta <- Beta[sel, , drop = FALSE]
  A <- A[sel, , drop = FALSE]
  B <- B[sel, , drop = FALSE]
  Cmat <- Cmat[sel, , drop = FALSE]
  U <- U[sel, , drop = FALSE]
  
  X_mat <- as.matrix(X)
  base_lp <- matrix(NA_real_, nrow = length(Alpha), ncol = N)
  for (d in seq_along(Alpha)) {
    base_lp[d, ] <- Alpha[d] + as.vector(X_mat %*% Beta[d, ])
  }
  
  idx_by_match <- split(seq_len(N), df$match_id)
  
  res <- lapply(seq_along(Alpha), function(d) {
    eta_skill <- base_lp[d, ] +
      A[d, df$player_id] +
      B[d, df$gk_id] +
      Cmat[d, df$club_id] +
      U[d, ]
    
    eta_null <- base_lp[d, ] + U[d, ]
    
    p_skill <- stats::plogis(eta_skill)
    p_null <- stats::plogis(eta_null)
    
    do.call(rbind, lapply(idx_by_match, function(idx) {
      ord <- df$Order[idx]
      win_s <- mean(replicate(Bsim, simulate_shootout_once(p_skill[idx], ord)))
      win_0 <- mean(replicate(Bsim, simulate_shootout_once(p_null[idx], ord)))
      
      c(
        match_id = df$match_id[idx[1]],
        win_skill = win_s,
        win_null = win_0
      )
    }))
  })
  
  res_df <- dplyr::bind_rows(
    lapply(seq_along(res), function(i) {
      cbind(draw = i, as.data.frame(res[[i]]))
    })
  )
  res_df$match_id <- as.integer(res_df$match_id)
  
  by_match <- res_df %>%
    dplyr::group_by(match_id) %>%
    dplyr::summarise(
      win_skill_mean = mean(win_skill),
      win_null_mean = mean(win_null),
      lift = win_skill_mean - win_null_mean,
      lift_q05 = stats::quantile(win_skill - win_null, 0.05),
      lift_q50 = stats::quantile(win_skill - win_null, 0.50),
      lift_q95 = stats::quantile(win_skill - win_null, 0.95),
      .groups = "drop"
    )
  
  overall_by_draw <- res_df %>%
    dplyr::group_by(draw) %>%
    dplyr::summarise(
      lift = mean(win_skill - win_null),
      .groups = "drop"
    )
  
  overall_summ <- stats::quantile(overall_by_draw$lift, c(0.05, 0.5, 0.95))
  
  list(
    per_match = by_match,
    overall_q05 = unname(overall_summ[1]),
    overall_q50 = unname(overall_summ[2]),
    overall_q95 = unname(overall_summ[3]),
    ndraw_used = length(Alpha),
    Bsim = Bsim
  )
}

# ------------------------------------------------------------------------------
# Grouped PSIS-LOO prediction
# ------------------------------------------------------------------------------

# Compute leave-one-shootout-out predictive win probabilities for one model.
loo_predict_shootouts <- function(fit, df, X, Bsim = 100, ndraw = 400, seed = 2025) {
  required_cols <- c("match_id", "t_in_match", "Order", "Scored",
                     "player_id", "gk_id", "club_id")
  .check_required_columns(df, required_cols)
  stopifnot(nrow(df) == nrow(X))
  
  set.seed(seed)
  
  N <- nrow(df)
  
  Alpha <- drop(as.matrix(fit, pars = "alpha"))
  Beta <- as.matrix(fit, pars = "beta")
  A <- .get_opt_mat(fit, "a")
  B <- .get_opt_mat(fit, "b")
  Cmat <- .get_opt_mat(fit, "c")
  U <- get_u_draws_or_zero(fit, N, df$match_id, df$t_in_match)
  
  D_all <- nrow(Beta)
  sel <- if (ndraw < D_all) sample.int(D_all, ndraw) else seq_len(D_all)
  
  mats <- list(
    alpha = Alpha[sel],
    beta = Beta[sel, , drop = FALSE],
    a = if (is.null(A)) NULL else A[sel, , drop = FALSE],
    b = if (is.null(B)) NULL else B[sel, , drop = FALSE],
    c = if (is.null(Cmat)) NULL else Cmat[sel, , drop = FALSE]
  )
  Usel <- U[sel, , drop = FALSE]
  
  LL <- .get_opt_mat(fit, "log_lik")
  if (is.null(LL)) {
    Z <- df$Scored
    LL <- matrix(NA_real_, nrow = length(sel), ncol = N)
    
    for (d in seq_along(sel)) {
      eta_d <- build_eta_block(
        d = d,
        fit_mats = mats,
        X_block = X,
        df_block = df,
        U_block = Usel
      )
      LL[d, ] <- bernoulli_logit_lpmf_vec(Z, eta_d)
    }
  } else {
    LL <- LL[sel, , drop = FALSE]
  }
  
  ids <- df$match_id
  match_levels <- sort(unique(ids))
  match_index <- match(ids, match_levels)
  D <- nrow(LL)
  M <- length(match_levels)
  
  LLm <- matrix(0, nrow = D, ncol = M)
  for (m in seq_len(M)) {
    LLm[, m] <- rowSums(LL[, match_index == m, drop = FALSE])
  }
  
  psis_obj <- apply(-LLm, 2, loo::psis)
  pareto_k <- sapply(psis_obj, function(obj) max(loo::pareto_k_values(obj)))
  
  by_match <- split(seq_len(N), ids)
  pred_rows <- vector("list", length(by_match))
  
  for (j in seq_along(by_match)) {
    idx <- by_match[[j]]
    ord <- df$Order[idx]
    win_prob_draw <- numeric(D)
    
    for (d in seq_len(D)) {
      eta <- build_eta_block(
        d = d,
        fit_mats = mats,
        X_block = X[idx, , drop = FALSE],
        df_block = df[idx, , drop = FALSE],
        U_block = Usel[, idx, drop = FALSE]
      )
      p <- stats::plogis(eta)
      win_prob_draw[d] <- mean(
        replicate(Bsim, simulate_shootout_once(p, ord))
      )
    }
    
    wj <- get_psis_weights(psis_obj[[j]])
    loo_pred <- sum(wj * win_prob_draw)
    
    pred_rows[[j]] <- data.frame(
      match_id = match_levels[j],
      loo_winprob = loo_pred,
      pareto_k = pareto_k[j]
    )
  }
  
  dplyr::bind_rows(pred_rows)
}

# Compute leave-one-shootout-out predictive win probabilities for multiple models.
# models should be a named list, e.g.:
# list(M0 = M0[[3]], M1 = M1[[3]], M2 = M2[[3]], ...)
predict_all_models_loo <- function(models, df, X, Bsim = 100, ndraw = 400) {
  pieces <- lapply(names(models), function(model_name) {
    pr <- loo_predict_shootouts(
      fit = models[[model_name]],
      df = df,
      X = X,
      Bsim = Bsim,
      ndraw = ndraw
    )
    pr$model <- model_name
    pr
  })
  
  preds <- dplyr::bind_rows(pieces)
  
  rand <- dplyr::distinct(df, match_id) %>%
    dplyr::mutate(
      loo_winprob = 0.5,
      pareto_k = NA_real_,
      model = "Random"
    )
  
  dplyr::bind_rows(preds, rand)
}