// Logistic model: fixed effects + team random effects (c) + i.i.d. Gaussian noise (u)
// No shooter or keeper random effects; no AR(1).

data {
  int<lower=1> N;                 // kicks
  int<lower=1> V;                 // teams
  int<lower=1> P;                 // number of fixed-effect covariates

  int<lower=0,upper=1> Z[N];      // outcomes
  matrix[N,P] X;                  // covariates (no intercept)
  int<lower=1,upper=V> club_id[N];

  // kept for compatibility, not used here:
  int<lower=1> M;
  int<lower=1> S;
  int<lower=1> Gk;
  int<lower=1,upper=M> match_id[N];
  int<lower=1> t_in_match[N];

  real alpha0;                    // prior location for intercept
  real<lower=0> xi;               // prior scale for fixed effects (e.g., 5)
}

parameters {
  // fixed effects
  vector[P] beta;
  real alpha;

  // team random effects (non-centered, sum-to-zero via centering)
  vector[V] c_raw;                // ~ N(0,1)
  real<lower=0> sigma_c;

  // i.i.d. Gaussian noise on the linear predictor (non-centered)
  vector[N] u_raw;                // ~ N(0,1)
  real<lower=0> sigma_u;
}

transformed parameters {
  // enforce sum-to-zero on team effects after scaling
  vector[V] c = (c_raw - mean(c_raw)) * sigma_c;

  // i.i.d. noise on logit scale
  vector[N] u = sigma_u * u_raw;

  // linear predictor
  vector[N] eta = alpha + X * beta + c[club_id] + u;
}

model {
  // priors
  beta    ~ normal(0, xi);
  alpha   ~ normal(alpha0, 1);

  sigma_c ~ student_t(3, 0, 0.25);    // half-t via truncation at 0
  sigma_u ~ student_t(3, 0, 0.25);

  c_raw   ~ normal(0, 1);
  u_raw   ~ normal(0, 1);

  // likelihood (vectorized)
  Z ~ bernoulli_logit(eta);
}

generated quantities {
  vector[N] log_lik;
  int Z_rep[N];

  // pointwise log-likelihood for PSIS-LOO
  for (i in 1:N) {
    log_lik[i] = bernoulli_logit_lpmf(Z[i] | eta[i]);
  }

  // posterior predictive draws: use NEW i.i.d. noise, not the fitted u
  // to reflect the data-generating process
  for (i in 1:N) {
    real eta_rep = alpha + X[i] * beta + c[club_id[i]] + normal_rng(0, sigma_u);
    Z_rep[i] = bernoulli_logit_rng(eta_rep);
  }
}
