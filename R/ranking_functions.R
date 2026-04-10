# ranking_functions.R
# ------------------------------------------------------------------------------
# Helper functions for posterior ranking of penalty shooters and goalkeepers
# from the fitted M0 model.
#
# Expected inputs:
# - an rstan fit object containing:
#     alpha, beta, a, b
# - an optional reference covariate vector X_ref aligned with beta
#
# Main exported functions:
# - rank_shooters()
# - rank_keepers()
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

# Posterior summaries for each column of a draws matrix.
.col_summ <- function(M) {
  q05 <- apply(M, 2, stats::quantile, probs = 0.025)
  q50 <- apply(M, 2, stats::quantile, probs = 0.50)
  q95 <- apply(M, 2, stats::quantile, probs = 0.975)
  
  data.frame(
    mean = colMeans(M),
    q05 = q05,
    q50 = q50,
    q95 = q95,
    row.names = NULL,
    check.names = FALSE
  )
}

# Posterior summaries of within-draw ranks across columns.
# Rank 1 corresponds to the "best" player under the chosen direction.
.rank_summ <- function(M, decreasing = TRUE) {
  rk <- t(apply(
    M, 1,
    function(row) {
      rank(
        if (decreasing) -row else row,
        ties.method = "average"
      )
    }
  ))
  
  data.frame(
    rank_mean = colMeans(rk),
    rank_p05 = apply(rk, 2, stats::quantile, probs = 0.025),
    rank_p95 = apply(rk, 2, stats::quantile, probs = 0.975),
    row.names = NULL,
    check.names = FALSE
  )
}

# Validate or create a reference covariate vector.
.make_X_ref <- function(beta_draw, X_ref = NULL) {
  P <- ncol(beta_draw)
  
  if (is.null(X_ref)) {
    X_ref <- rep(0, P)
  }
  
  if (length(X_ref) != P) {
    stop(
      sprintf(
        "X_ref must have length %d, matching the number of beta coefficients.",
        P
      ),
      call. = FALSE
    )
  }
  
  as.numeric(X_ref)
}

# ------------------------------------------------------------------------------
# Shooter ranking
# ------------------------------------------------------------------------------

# Compute posterior ranking summaries for shooters.
#
# Interpretation:
# - a larger shooter effect a_s implies a stronger penalty taker;
# - p_ref is the implied scoring probability under the reference covariate vector.
rank_shooters <- function(fit, X_ref = NULL) {
  alpha_draw <- drop(.get_mat(fit, "alpha"))
  beta_draw  <- .get_mat(fit, "beta")   # draws x P
  A          <- .get_mat(fit, "a")      # draws x S
  
  draws <- nrow(A)
  S <- ncol(A)
  X_ref <- .make_X_ref(beta_draw, X_ref)
  
  # Baseline logit under the reference covariate profile.
  base_eta <- as.numeric(alpha_draw + beta_draw %*% X_ref)
  
  # Shooter-specific linear predictor and reference scoring probability.
  eta_shooter <- sweep(A, 1, base_eta, `+`)   # draws x S
  p_ref <- stats::plogis(eta_shooter)
  
  abil_sum <- .col_summ(A)
  prob_sum <- .col_summ(p_ref)
  rank_sum <- .rank_summ(A, decreasing = TRUE)
  
  out <- data.frame(
    shooter_id = seq_len(S),
    ability_mean = abil_sum$mean,
    ability_q05 = abil_sum$q05,
    ability_q50 = abil_sum$q50,
    ability_q95 = abil_sum$q95,
    p_ref_mean = prob_sum$mean,
    p_ref_q05 = prob_sum$q05,
    p_ref_q50 = prob_sum$q50,
    p_ref_q95 = prob_sum$q95,
    pr_above_avg = colMeans(A > 0),
    rank_mean = rank_sum$rank_mean,
    rank_p05 = rank_sum$rank_p05,
    rank_p95 = rank_sum$rank_p95,
    check.names = FALSE
  )
  
  out[order(-out$ability_mean), , drop = FALSE]
}

# ------------------------------------------------------------------------------
# Goalkeeper ranking
# ------------------------------------------------------------------------------

# Compute posterior ranking summaries for goalkeepers.
#
# Interpretation:
# - in the model, a more negative keeper effect b_g reduces scoring odds;
# - therefore goalkeeper "ability" is defined as -b_g, so that larger is better;
# - p_save_ref is the implied save/miss probability against a neutral taker
#   under the reference covariate vector.
rank_keepers <- function(fit, X_ref = NULL) {
  alpha_draw <- drop(.get_mat(fit, "alpha"))
  beta_draw  <- .get_mat(fit, "beta")   # draws x P
  B          <- .get_mat(fit, "b")      # draws x Gk
  
  Gk <- ncol(B)
  X_ref <- .make_X_ref(beta_draw, X_ref)
  
  # Baseline logit for a neutral taker under the reference covariate profile.
  base_eta <- as.numeric(alpha_draw + beta_draw %*% X_ref)
  
  # Higher -b_g means a better goalkeeper.
  keeper_ability <- -B
  
  # Reference save/miss probability:
  # 1 - logistic(base + b_g) = logistic(-(base + b_g))
  p_save_ref <- stats::plogis(-(sweep(B, 1, base_eta, `+`)))
  
  abil_sum <- .col_summ(keeper_ability)
  prob_sum <- .col_summ(p_save_ref)
  rank_sum <- .rank_summ(keeper_ability, decreasing = TRUE)
  
  out <- data.frame(
    keeper_id = seq_len(Gk),
    ability_mean = abil_sum$mean,
    ability_q05 = abil_sum$q05,
    ability_q50 = abil_sum$q50,
    ability_q95 = abil_sum$q95,
    p_save_mean = prob_sum$mean,
    p_save_q05 = prob_sum$q05,
    p_save_q50 = prob_sum$q50,
    p_save_q95 = prob_sum$q95,
    pr_above_avg = colMeans(keeper_ability > 0),
    rank_mean = rank_sum$rank_mean,
    rank_p05 = rank_sum$rank_p05,
    rank_p95 = rank_sum$rank_p95,
    check.names = FALSE
  )
  
  out[order(-out$ability_mean), , drop = FALSE]
}