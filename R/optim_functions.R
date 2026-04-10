# optim_functions.R
# ------------------------------------------------------------------------------
# Helper functions for simulation-based optimization of penalty shootout order
# under model M0.
#
# Expected inputs:
# - rstan fit object containing:
#     alpha, beta, a, b, c, phi, sigma_u (or tau), sigma_a, sigma_b, sigma_c
# - integer Stan indices for players, goalkeepers, and teams
# - static covariate vector x_ref aligned with beta
#
# Main exported functions:
# - optimize_order_M0()
# - optimize_order_M0_fast()
# ------------------------------------------------------------------------------

# ------------------------------------------------------------------------------
# Packages
# ------------------------------------------------------------------------------

# These functions assume the following packages are available:
# - gtools
# - future.apply
# Explicit namespaces are used below where practical.

# ------------------------------------------------------------------------------
# Low-level helpers
# ------------------------------------------------------------------------------

# Extract a parameter matrix from an rstan fit.
.get_mat <- function(fit, pars) {
  as.matrix(fit, pars = pars)
}

# Extract a parameter matrix if present; otherwise return NULL.
.opt_mat <- function(fit, pars) {
  out <- try(.get_mat(fit, pars), silent = TRUE)
  if (inherits(out, "try-error")) return(NULL)
  out
}

# Safe vector extraction with default for NA or out-of-range indices.
.take_with_default <- function(vec, idx, default = 0) {
  out <- rep(default, length(idx))
  ok <- !is.na(idx) & idx >= 1 & idx <= length(vec)
  if (any(ok)) out[ok] <- vec[idx[ok]]
  out
}

# Fill unseen levels either as average effect (zero) or by sampling from the
# corresponding Gaussian random-effect distribution.
.fill_new_levels <- function(base, idx, sigma_draw, mode = c("zero", "sample")) {
  mode <- match.arg(mode)
  
  out <- .take_with_default(base, idx, default = 0)
  miss <- is.na(idx) | idx < 1 | idx > length(base)
  
  if (any(miss) && mode == "sample") {
    out[miss] <- stats::rnorm(sum(miss), mean = 0, sd = sigma_draw)
  }
  
  out
}

# Convert a matrix into a list-column of row vectors.
.rows_to_list <- function(M) {
  lapply(seq_len(nrow(M)), function(i) as.integer(M[i, ]))
}

# Ensure roster is length k and contains no duplicated players.
# Duplicates beyond the first occurrence are replaced by NA.
normalize_roster <- function(ids, k = 5L) {
  ids <- as.integer(ids)
  
  seen <- integer(0)
  out <- integer(0)
  
  for (id in ids) {
    if (!is.na(id) && id %in% seen) {
      out <- c(out, NA_integer_)
    } else {
      out <- c(out, id)
      seen <- c(seen, id)
    }
  }
  
  if (length(out) < k) {
    out <- c(out, rep(NA_integer_, k - length(out)))
  }
  
  out[seq_len(k)]
}

# ------------------------------------------------------------------------------
# Posterior subsetting for a specific match / case study
# ------------------------------------------------------------------------------

# Slice large posterior matrices down to only the columns needed for a specific
# optimization problem.
.subset_draws_for_match <- function(fit, our_ids, opp_ids = NULL,
                                    our_team_id, opp_team_id, opp_gk_id) {
  Alpha <- drop(.get_mat(fit, "alpha"))
  Beta  <- .get_mat(fit, "beta")
  Avec  <- .get_mat(fit, "a")
  Bvec  <- .get_mat(fit, "b")
  Cvec  <- .get_mat(fit, "c")
  Phi   <- drop(.get_mat(fit, "phi"))
  
  Tau <- .opt_mat(fit, "tau")
  if (is.null(Tau)) Tau <- drop(.get_mat(fit, "sigma_u"))
  
  sh_cols <- sort(unique(c(our_ids, if (is.null(opp_ids)) integer(0) else opp_ids)))
  map_our <- match(our_ids, sh_cols)
  map_opp <- if (is.null(opp_ids)) integer(0) else match(opp_ids, sh_cols)
  
  Avec_s <- if (length(sh_cols) > 0) {
    Avec[, sh_cols, drop = FALSE]
  } else {
    matrix(0, nrow(Avec), 0)
  }
  
  b_col <- if (!is.na(opp_gk_id)) opp_gk_id else integer(0)
  Bvec_s <- if (length(b_col) > 0) {
    Bvec[, b_col, drop = FALSE]
  } else {
    matrix(0, nrow(Bvec), 0)
  }
  
  c_cols <- sort(unique(c(our_team_id, opp_team_id)))
  Cvec_s <- if (length(c_cols) > 0) {
    Cvec[, c_cols, drop = FALSE]
  } else {
    matrix(0, nrow(Cvec), 0)
  }
  
  map_our_team <- match(our_team_id, c_cols)
  map_opp_team <- match(opp_team_id, c_cols)
  
  Sa <- drop(.get_mat(fit, "sigma_a"))
  Sb <- drop(.get_mat(fit, "sigma_b"))
  Sc <- drop(.get_mat(fit, "sigma_c"))
  
  list(
    Alpha = Alpha,
    Beta = Beta,
    Phi = Phi,
    Tau = Tau,
    Avec = Avec_s,
    Bvec = Bvec_s,
    Cvec = Cvec_s,
    map_our = map_our,
    map_opp = map_opp,
    map_b = if (length(b_col) > 0) 1L else NA_integer_,
    map_our_team = map_our_team,
    map_opp_team = map_opp_team,
    Sa = Sa,
    Sb = Sb,
    Sc = Sc
  )
}

# ------------------------------------------------------------------------------
# Latent AR(1) path and kick-level linear predictor
# ------------------------------------------------------------------------------

# Simulate one AR(1) path of length T using stationary SD = tau.
.sim_ar1_path <- function(T, phi, tau) {
  z <- stats::rnorm(T)
  u <- numeric(T)
  
  u[1] <- tau * z[1]
  if (T >= 2) {
    sig_innov <- tau * sqrt(1 - phi^2)
    for (t in 2:T) {
      u[t] <- phi * u[t - 1] + sig_innov * z[t]
    }
  }
  
  u
}

# Compute the logit-scale linear predictor for a single kick.
# x_static should contain the fixed covariates except that the dynamic slots for
# Order / Lead / Trail are set to zero and are added explicitly below.
.eta_one_kick <- function(alpha, beta, x_static, a_s, b_g, c_team, u_t,
                          turn, order_first, score_diff,
                          order_col, lead_col, trail_col) {
  order_now <- as.integer(
    (order_first == 1 && turn == 1) ||
      (order_first == 0 && turn == 0)
  )
  
  ss_lead  <- as.integer(score_diff > 0)
  ss_trail <- as.integer(score_diff < 0)
  
  alpha +
    sum(x_static * beta) +
    beta[order_col] * order_now +
    beta[lead_col] * ss_lead +
    beta[trail_col] * ss_trail +
    a_s + b_g + c_team + u_t
}

# ------------------------------------------------------------------------------
# Shootout simulation
# ------------------------------------------------------------------------------

# Simulate one shootout (including sudden death) from a given posterior draw.
.sim_one_shootout <- function(alpha, beta,
                              a_our, a_opp, b_opp,
                              c_our, c_opp,
                              phi, tau,
                              x_static,
                              order_first,
                              order_col, lead_col, trail_col) {
  T_max <- 20
  u <- .sim_ar1_path(T_max, phi, tau)
  
  g1 <- 0L
  g2 <- 0L
  i1 <- 1L
  i2 <- 1L
  t  <- 1L
  
  next5 <- function(i) if (i == 5L) 1L else i + 1L
  
  # First five rounds
  for (r in 1:5) {
    # Kick A
    if (order_first == 1L) {
      eta <- .eta_one_kick(
        alpha, beta, x_static, a_our[i1], b_opp, c_our, u[t],
        turn = 1, order_first = 1, score_diff = g1 - g2,
        order_col, lead_col, trail_col
      )
      g1 <- g1 + stats::rbinom(1, 1, stats::plogis(eta))
      i1 <- next5(i1)
    } else {
      eta <- .eta_one_kick(
        alpha, beta, x_static, a_opp[i2], 0, c_opp, u[t],
        turn = 0, order_first = 1, score_diff = g2 - g1,
        order_col, lead_col, trail_col
      )
      g2 <- g2 + stats::rbinom(1, 1, stats::plogis(eta))
      i2 <- next5(i2)
    }
    t <- t + 1L
    
    # Kick B
    if (order_first == 0L) {
      eta <- .eta_one_kick(
        alpha, beta, x_static, a_our[i1], b_opp, c_our, u[t],
        turn = 1, order_first = 0, score_diff = g1 - g2,
        order_col, lead_col, trail_col
      )
      g1 <- g1 + stats::rbinom(1, 1, stats::plogis(eta))
      i1 <- next5(i1)
    } else {
      eta <- .eta_one_kick(
        alpha, beta, x_static, a_opp[i2], 0, c_opp, u[t],
        turn = 0, order_first = 0, score_diff = g2 - g1,
        order_col, lead_col, trail_col
      )
      g2 <- g2 + stats::rbinom(1, 1, stats::plogis(eta))
      i2 <- next5(i2)
    }
    t <- t + 1L
  }
  
  if (g1 != g2) return(as.integer(g1 > g2))
  
  # Sudden death
  while (t <= T_max) {
    if (order_first == 1L) {
      eta <- .eta_one_kick(
        alpha, beta, x_static, a_our[i1], b_opp, c_our, u[t],
        turn = 1, order_first = 1, score_diff = g1 - g2,
        order_col, lead_col, trail_col
      )
      g1 <- g1 + stats::rbinom(1, 1, stats::plogis(eta))
      i1 <- next5(i1)
    } else {
      eta <- .eta_one_kick(
        alpha, beta, x_static, a_opp[i2], 0, c_opp, u[t],
        turn = 0, order_first = 1, score_diff = g2 - g1,
        order_col, lead_col, trail_col
      )
      g2 <- g2 + stats::rbinom(1, 1, stats::plogis(eta))
      i2 <- next5(i2)
    }
    t <- t + 1L
    
    if (order_first == 0L) {
      eta <- .eta_one_kick(
        alpha, beta, x_static, a_our[i1], b_opp, c_our, u[t],
        turn = 1, order_first = 0, score_diff = g1 - g2,
        order_col, lead_col, trail_col
      )
      g1 <- g1 + stats::rbinom(1, 1, stats::plogis(eta))
      i1 <- next5(i1)
    } else {
      eta <- .eta_one_kick(
        alpha, beta, x_static, a_opp[i2], 0, c_opp, u[t],
        turn = 0, order_first = 0, score_diff = g2 - g1,
        order_col, lead_col, trail_col
      )
      g2 <- g2 + stats::rbinom(1, 1, stats::plogis(eta))
      i2 <- next5(i2)
    }
    t <- t + 1L
    
    if (g1 != g2) return(as.integer(g1 > g2))
  }
  
  stats::rbinom(1, 1, 0.5)
}

# Bernoulli-via-uniforms version with common random numbers and early stopping.
.sim_one_shootout_CRN <- function(alpha, beta, a_our, a_opp, b_opp, c_our, c_opp,
                                  phi, tau, u_path, u_unif,
                                  x_static, order_first, order_col, lead_col, trail_col) {
  g1 <- 0L
  g2 <- 0L
  i1 <- 1L
  i2 <- 1L
  t <- 1L
  
  next5 <- function(i) if (i == 5L) 1L else i + 1L
  rem <- function(taken) 5L - taken
  
  kick <- function(turn, ord, sdif, a_s, b_g, c_tm, t_idx) {
    eta <- .eta_one_kick(
      alpha, beta, x_static, a_s, b_g, c_tm, u_path[t_idx],
      turn = turn, order_first = ord, score_diff = sdif,
      order_col, lead_col, trail_col
    )
    u_unif[t_idx] < stats::plogis(eta)
  }
  
  k1 <- 0L
  k2 <- 0L
  
  for (r in 1:5) {
    # Kick A
    if (order_first == 1L) {
      g1 <- g1 + as.integer(kick(1L, 1L, g1 - g2, a_our[i1], b_opp, c_our, t))
      k1 <- k1 + 1L
      i1 <- next5(i1)
    } else {
      g2 <- g2 + as.integer(kick(0L, 1L, g2 - g1, a_opp[i2], 0, c_opp, t))
      k2 <- k2 + 1L
      i2 <- next5(i2)
    }
    
    if ((g1 - g2) > rem(k2)) return(1L)
    if ((g2 - g1) > rem(k1)) return(0L)
    t <- t + 1L
    
    # Kick B
    if (order_first == 0L) {
      g1 <- g1 + as.integer(kick(1L, 0L, g1 - g2, a_our[i1], b_opp, c_our, t))
      k1 <- k1 + 1L
      i1 <- next5(i1)
    } else {
      g2 <- g2 + as.integer(kick(0L, 0L, g2 - g1, a_opp[i2], 0, c_opp, t))
      k2 <- k2 + 1L
      i2 <- next5(i2)
    }
    
    if ((g1 - g2) > rem(k2)) return(1L)
    if ((g2 - g1) > rem(k1)) return(0L)
    t <- t + 1L
  }
  
  if (g1 != g2) return(as.integer(g1 > g2))
  
  while (t <= length(u_path)) {
    if (order_first == 1L) {
      g1 <- g1 + as.integer(kick(1L, 1L, g1 - g2, a_our[i1], b_opp, c_our, t))
      i1 <- next5(i1)
    } else {
      g2 <- g2 + as.integer(kick(0L, 1L, g2 - g1, a_opp[i2], 0, c_opp, t))
      i2 <- next5(i2)
    }
    t <- t + 1L
    if (t > length(u_path)) break
    
    if (order_first == 0L) {
      g1 <- g1 + as.integer(kick(1L, 0L, g1 - g2, a_our[i1], b_opp, c_our, t))
      i1 <- next5(i1)
    } else {
      g2 <- g2 + as.integer(kick(0L, 0L, g2 - g1, a_opp[i2], 0, c_opp, t))
      i2 <- next5(i2)
    }
    
    if (g1 != g2) return(as.integer(g1 > g2))
    t <- t + 1L
  }
  
  stats::rbinom(1L, 1L, 0.5)
}

# ------------------------------------------------------------------------------
# Permutation evaluation
# ------------------------------------------------------------------------------

# Evaluate a single shooting order by integrating over posterior draws.
.eval_perm <- function(fit, perm, our_team_id, opp_team_id, opp_gk_id,
                       x_ref, order_first = 1L, opp_ids = NULL,
                       ndraw = 200, Bsim = 200, seed = 2025,
                       new_level = c("zero", "sample"),
                       idx_order = NULL, idx_ss_lead = NULL, idx_ss_trail = NULL) {
  set.seed(seed)
  new_level <- match.arg(new_level)
  
  Alpha <- drop(.get_mat(fit, "alpha"))
  Beta  <- .get_mat(fit, "beta")
  Avec  <- .get_mat(fit, "a")
  Bvec  <- .get_mat(fit, "b")
  Cvec  <- .get_mat(fit, "c")
  Phi   <- drop(.get_mat(fit, "phi"))
  
  Tau <- .opt_mat(fit, "tau")
  if (is.null(Tau)) Tau <- drop(.get_mat(fit, "sigma_u"))
  
  Sa <- drop(.get_mat(fit, "sigma_a"))
  Sb <- drop(.get_mat(fit, "sigma_b"))
  Sc <- drop(.get_mat(fit, "sigma_c"))
  
  D_all <- length(Alpha)
  sel <- if (ndraw < D_all) sample.int(D_all, ndraw) else seq_len(D_all)
  
  wins <- numeric(length(sel))
  
  for (k in seq_along(sel)) {
    d <- sel[k]
    
    a_row <- Avec[d, ]
    a_our_vec <- .fill_new_levels(a_row, perm, sigma_draw = Sa[d], mode = new_level)
    
    if (is.null(opp_ids)) {
      a_opp_vec <- if (new_level == "zero") {
        rep(0, length(perm))
      } else {
        stats::rnorm(length(perm), 0, Sa[d])
      }
    } else {
      a_opp_vec <- .fill_new_levels(a_row, opp_ids, sigma_draw = Sa[d], mode = new_level)
    }
    
    b_row <- Bvec[d, ]
    b_opp <- .take_with_default(b_row, opp_gk_id, default = 0)
    if (is.na(opp_gk_id) || opp_gk_id < 1 || opp_gk_id > length(b_row)) {
      if (new_level == "sample") b_opp <- stats::rnorm(1, 0, Sb[d])
    }
    
    c_row <- Cvec[d, ]
    c_our <- .take_with_default(c_row, our_team_id, default = 0)
    if (is.na(our_team_id) || our_team_id < 1 || our_team_id > length(c_row)) {
      if (new_level == "sample") c_our <- stats::rnorm(1, 0, Sc[d])
    }
    
    c_opp <- .take_with_default(c_row, opp_team_id, default = 0)
    if (is.na(opp_team_id) || opp_team_id < 1 || opp_team_id > length(c_row)) {
      if (new_level == "sample") c_opp <- stats::rnorm(1, 0, Sc[d])
    }
    
    for (b in seq_len(Bsim)) {
      wins[k] <- wins[k] + .sim_one_shootout(
        alpha = Alpha[d],
        beta = Beta[d, ],
        a_our = a_our_vec,
        a_opp = a_opp_vec,
        b_opp = b_opp,
        c_our = c_our,
        c_opp = c_opp,
        phi = Phi[d],
        tau = Tau[d],
        x_static = x_ref,
        order_first = order_first,
        order_col = idx_order,
        lead_col = idx_ss_lead,
        trail_col = idx_ss_trail
      )
    }
  }
  
  wp_draw <- wins / Bsim
  c(
    mean = mean(wp_draw),
    q05 = stats::quantile(wp_draw, 0.05),
    q95 = stats::quantile(wp_draw, 0.95)
  )
}

# Evaluate a batch of permutations using common random numbers.
.eval_perm_vec <- function(perms, subset, ndraw, Bsim, order_first,
                           x_ref, opp_ids = NULL, new_level = c("zero", "sample"),
                           seed = 2025,
                           order_col, lead_col, trail_col) {
  new_level <- match.arg(new_level)
  set.seed(seed)
  
  with(subset, {
    D_all <- length(Alpha)
    sel <- if (ndraw < D_all) sample.int(D_all, ndraw) else seq_len(D_all)
    
    T_max <- 20
    U_shot <- matrix(stats::runif(Bsim * T_max), nrow = Bsim)
    Z_innov <- matrix(stats::rnorm(Bsim * T_max), nrow = Bsim)
    
    eval_one_perm <- function(p) {
      wins <- numeric(length(sel))
      
      for (k in seq_along(sel)) {
        d <- sel[k]
        
        a_row <- if (ncol(Avec) > 0) Avec[d, ] else numeric(0)
        
        # our shooters
        a_our <- .fill_new_levels(
          a_row,
          map_our[match(p, p)],
          sigma_draw = Sa[d],
          mode = if (new_level == "sample") "sample" else "zero"
        )
        
        # opponent shooters
        if (is.null(opp_ids)) {
          a_opp <- if (new_level == "zero") {
            rep(0, length(p))
          } else {
            stats::rnorm(length(p), 0, Sa[d])
          }
        } else {
          a_opp <- .fill_new_levels(a_row, map_opp, sigma_draw = Sa[d], mode = new_level)
        }
        
        # opponent goalkeeper
        b_opp <- if (!is.na(map_b)) Bvec[d, map_b] else 0
        if (is.na(map_b) && new_level == "sample") {
          b_opp <- stats::rnorm(1, 0, Sb[d])
        }
        
        # team effects
        c_our <- if (!is.na(map_our_team)) Cvec[d, map_our_team] else 0
        if (is.na(map_our_team) && new_level == "sample") {
          c_our <- stats::rnorm(1, 0, Sc[d])
        }
        
        c_opp <- if (!is.na(map_opp_team)) Cvec[d, map_opp_team] else 0
        if (is.na(map_opp_team) && new_level == "sample") {
          c_opp <- stats::rnorm(1, 0, Sc[d])
        }
        
        # common AR(1) path
        row_idx <- ((k - 1) %% nrow(Z_innov)) + 1
        u <- numeric(T_max)
        u[1] <- Tau[d] * Z_innov[row_idx, 1]
        
        if (T_max >= 2) {
          sig_innov <- Tau[d] * sqrt(1 - Phi[d]^2)
          for (tt in 2:T_max) {
            u[tt] <- Phi[d] * u[tt - 1] + sig_innov * Z_innov[row_idx, tt]
          }
        }
        
        wins_d <- 0L
        for (b in seq_len(Bsim)) {
          wins_d <- wins_d + .sim_one_shootout_CRN(
            alpha = Alpha[d],
            beta = Beta[d, ],
            a_our = a_our,
            a_opp = a_opp,
            b_opp = b_opp,
            c_our = c_our,
            c_opp = c_opp,
            phi = Phi[d],
            tau = Tau[d],
            u_path = u,
            u_unif = U_shot[b, ],
            x_static = x_ref,
            order_first = order_first,
            order_col = order_col,
            lead_col = lead_col,
            trail_col = trail_col
          )
        }
        
        wins[k] <- wins_d / Bsim
      }
      
      c(
        mean = mean(wins),
        q05 = stats::quantile(wins, 0.05),
        q95 = stats::quantile(wins, 0.95)
      )
    }
    
    lapply(seq_len(nrow(perms)), function(i) eval_one_perm(perms[i, ]))
  })
}

# ------------------------------------------------------------------------------
# Public optimization wrappers
# ------------------------------------------------------------------------------

# Faster optimizer using screening plus refinement.
optimize_order_M0_fast <- function(fit, our_ids, our_team_id, opp_team_id, opp_gk_id,
                                   x_ref, opp_ids = NULL,
                                   ndraw = 200, Bsim = 200,
                                   screen = TRUE, topK = 20,
                                   screen_ndraw = 40, screen_Bsim = 40,
                                   new_level = c("sample", "zero"),
                                   order_col = 1, lead_col = 2, trail_col = 3) {
  new_level <- match.arg(new_level)
  
  subset1 <- .subset_draws_for_match(
    fit = fit,
    our_ids = our_ids,
    opp_ids = opp_ids,
    our_team_id = our_team_id,
    opp_team_id = opp_team_id,
    opp_gk_id = opp_gk_id
  )
  
  subset1$our_ids <- our_ids
  subset1$opp_ids <- opp_ids
  
  perms <- gtools::permutations(
    n = length(our_ids),
    r = length(our_ids),
    v = our_ids
  )
  
  future::plan(
    future::multisession,
    workers = max(1, parallel::detectCores() - 1)
  )
  
  if (screen) {
    resA_fast <- .eval_perm_vec(
      perms = perms,
      subset = subset1,
      ndraw = screen_ndraw,
      Bsim = screen_Bsim,
      order_first = 1,
      x_ref = x_ref,
      opp_ids = opp_ids,
      new_level = new_level,
      seed = 2025,
      order_col = order_col,
      lead_col = lead_col,
      trail_col = trail_col
    )
    
    resB_fast <- .eval_perm_vec(
      perms = perms,
      subset = subset1,
      ndraw = screen_ndraw,
      Bsim = screen_Bsim,
      order_first = 0,
      x_ref = x_ref,
      opp_ids = opp_ids,
      new_level = new_level,
      seed = 2025,
      order_col = order_col,
      lead_col = lead_col,
      trail_col = trail_col
    )
    
    meanA_fast <- sapply(resA_fast, `[[`, "mean")
    meanB_fast <- sapply(resB_fast, `[[`, "mean")
    
    keepA <- order(meanA_fast, decreasing = TRUE)[seq_len(min(topK, length(meanA_fast)))]
    keepB <- order(meanB_fast, decreasing = TRUE)[seq_len(min(topK, length(meanB_fast)))]
    
    permsA <- perms[keepA, , drop = FALSE]
    permsB <- perms[keepB, , drop = FALSE]
  } else {
    permsA <- perms
    permsB <- perms
  }
  
  resA <- .eval_perm_vec(
    perms = permsA,
    subset = subset1,
    ndraw = ndraw,
    Bsim = Bsim,
    order_first = 1,
    x_ref = x_ref,
    opp_ids = opp_ids,
    new_level = new_level,
    seed = 2025,
    order_col = order_col,
    lead_col = lead_col,
    trail_col = trail_col
  )
  
  resB <- .eval_perm_vec(
    perms = permsB,
    subset = subset1,
    ndraw = ndraw,
    Bsim = Bsim,
    order_first = 0,
    x_ref = x_ref,
    opp_ids = opp_ids,
    new_level = new_level,
    seed = 2025,
    order_col = order_col,
    lead_col = lead_col,
    trail_col = trail_col
  )
  
  meanA <- sapply(resA, `[[`, "mean")
  meanB <- sapply(resB, `[[`, "mean")
  bestA <- which.max(meanA)
  bestB <- which.max(meanB)
  
  list(
    start_first = list(perm = permsA[bestA, ], winprob = resA[[bestA]]),
    start_second = list(perm = permsB[bestB, ], winprob = resB[[bestB]]),
    all_first = data.frame(order = I(.rows_to_list(permsA)), wp = meanA),
    all_second = data.frame(order = I(.rows_to_list(permsB)), wp = meanB),
    screened_from = nrow(perms),
    evaluated = list(first = nrow(permsA), second = nrow(permsB)),
    settings = list(
      ndraw = ndraw,
      Bsim = Bsim,
      screen_ndraw = screen_ndraw,
      screen_Bsim = screen_Bsim,
      new_level = new_level
    )
  )
}

# Slower but direct optimizer evaluating all permutations.
optimize_order_M0 <- function(fit, our_ids, our_team_id, opp_team_id, opp_gk_id,
                              x_ref, opp_ids = NULL, ndraw = 200, Bsim = 200,
                              new_level = c("sample"),
                              idx_order = NULL, idx_ss_lead = NULL, idx_ss_trail = NULL) {
  new_level <- match.arg(new_level)
  
  our_ids <- normalize_roster(our_ids, 5L)
  if (!is.null(opp_ids)) opp_ids <- normalize_roster(opp_ids, 5L)
  
  k <- length(our_ids)
  
  perm_idx <- gtools::permutations(
    n = k,
    r = k,
    v = seq_len(k),
    repeats.allowed = FALSE
  )
  
  map_perm <- function(idx_mat, vals) {
    out <- t(apply(idx_mat, 1, function(i) vals[i]))
    unique(out, MARGIN = 1)
  }
  
  permsA <- map_perm(perm_idx, our_ids)
  permsB <- permsA
  
  eval_one <- function(PERMS, start_first_flag) {
    apply(
      PERMS, 1,
      function(p) .eval_perm(
        fit = fit,
        perm = p,
        our_team_id = our_team_id,
        opp_team_id = opp_team_id,
        opp_gk_id = opp_gk_id,
        x_ref = x_ref,
        order_first = start_first_flag,
        opp_ids = opp_ids,
        ndraw = ndraw,
        Bsim = Bsim,
        new_level = new_level,
        idx_order = idx_order,
        idx_ss_lead = idx_ss_lead,
        idx_ss_trail = idx_ss_trail
      )
    )
  }
  
  resA <- eval_one(permsA, start_first_flag = 1)
  resB <- eval_one(permsB, start_first_flag = 0)
  
  meanA <- sapply(resA, `[[`, "mean")
  meanB <- sapply(resB, `[[`, "mean")
  bestA <- which.max(meanA)
  bestB <- which.max(meanB)
  
  list(
    start_first = list(perm = permsA[bestA, ], winprob = resA[[bestA]]),
    start_second = list(perm = permsB[bestB, ], winprob = resB[[bestB]]),
    all_first = data.frame(order = I(.rows_to_list(permsA)), wp = as.numeric(meanA)),
    all_second = data.frame(order = I(.rows_to_list(permsB)), wp = as.numeric(meanB)),
    assumption = new_level
  )
}