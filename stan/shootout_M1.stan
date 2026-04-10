// Logistic model with covariates + within-shootout AR(1) state (no a/b/c random effects)

// ---------- DATA ----------
data {
  int<lower=1> N;                 // total kicks
  int<lower=1> M;                 // number of shootouts
  int<lower=1> P;                 // number of fixed-effect covariates

  int<lower=0,upper=1> Z[N];      // outcomes
  matrix[N,P] X;                  // covariates (include Order, ScoreDiff, etc.)
  int<lower=1,upper=M> match_id[N];
  int<lower=1> t_in_match[N];     // 1..tau_m within each match (data must be sorted by (match_id, t_in_match))

  real alpha0;
  real<lower=0> xi;               // prior scale for fixed effects (e.g., 5)
}

// ---------- PARAMETERS ----------
parameters {
  vector[P] beta;                 // fixed effects
  real alpha;                     // intercept

  // AR(1) latent state via innovations
  real<lower=-1, upper=1> phi;
  real<lower=0> sigma_u;
  vector[N] eps_u;                // standard-normal innovations, mapped per match
}

// ---------- MODEL ----------
model {
  // weakly-informative priors
  beta   ~ normal(0, xi);
  alpha  ~ normal(alpha0, 1);
  phi    ~ normal(0, 1);          // truncated to (-1,1) by bounds
  sigma_u ~ student_t(3, 0, 0.25);
  eps_u  ~ normal(0, 1);

  // AR(1) state construction and likelihood
  {
    vector[N] u_loc;
    int n = 1;
    // assume rows are sorted by (match_id, t_in_match)
    while (n <= N) {
      int m = match_id[n];
      // first state in match m: stationary variance sigma_u^2/(1 - phi^2)
      real sd1 = sigma_u / sqrt(1 - square(phi));
      u_loc[n] = sd1 * eps_u[n];
      n += 1;
      // subsequent states for the same match
      while (n <= N && match_id[n] == m) {
        u_loc[n] = phi * u_loc[n-1] + sigma_u * eps_u[n];
        n += 1;
      }
    }
    // Bernoulli-logit likelihood
    for (i in 1:N) {
      real eta = alpha + X[i] * beta + u_loc[i];
      Z[i] ~ bernoulli_logit(eta);
    }
  }
}

// ---------- GENERATED QUANTITIES ----------
generated quantities {
  // rebuild AR(1) path deterministically from eps_u so GQs match the model
  vector[N] u_gq;
  {
    int n = 1;
    while (n <= N) {
      int m = match_id[n];
      real sd1 = sigma_u / sqrt(1 - square(phi));
      u_gq[n] = sd1 * eps_u[n];
      n += 1;
      while (n <= N && match_id[n] == m) {
        u_gq[n] = phi * u_gq[n-1] + sigma_u * eps_u[n];
        n += 1;
      }
    }
  }

  // common linear predictor
  vector[N] eta;
  for (i in 1:N)
    eta[i] = alpha + X[i] * beta + u_gq[i];

  // pointwise log-likelihood (for PSIS-LOO; later sum by shootout in R)
  vector[N] log_lik;
  for (i in 1:N)
    log_lik[i] = bernoulli_logit_lpmf(Z[i] | eta[i]);

  // posterior predictive draws (in-sample)
  int Z_rep[N];
  for (i in 1:N)
    Z_rep[i] = bernoulli_logit_rng(eta[i]);
}
