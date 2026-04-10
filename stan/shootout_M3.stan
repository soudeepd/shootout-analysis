// Logistic regression with covariates + i.i.d. Gaussian noise on the linear predictor

data {
  int<lower=1> N;                 // number of kicks
  int<lower=1> P;                 // number of covariates
  int<lower=0,upper=1> Z[N];      // outcomes (0/1)
  matrix[N, P] X;                 // covariate matrix
  real alpha0;
  real<lower=0> xi;               // prior scale for fixed effects (e.g., 5)
}

parameters {
  real alpha;                     // intercept
  vector[P] beta;                 // fixed effects
  real<lower=0> sigma_u;          // sd of i.i.d. Gaussian noise
  vector[N] u;                    // i.i.d. noise terms
}

model {
  // priors
  alpha   ~ normal(alpha0, 1);
  beta    ~ normal(0, xi);
  sigma_u ~ student_t(3, 0, 0.25);
  u       ~ normal(0, sigma_u);

  // likelihood
  for (i in 1:N) {
    real eta = alpha + X[i] * beta + u[i];
    Z[i] ~ bernoulli_logit(eta);
  }
}

generated quantities {
  vector[N] eta;
  vector[N] log_lik;
  int Z_rep[N];

  for (i in 1:N) {
    eta[i]     = alpha + X[i] * beta + u[i];
    log_lik[i] = bernoulli_logit_lpmf(Z[i] | eta[i]);
    Z_rep[i]   = bernoulli_logit_rng(eta[i]);
  }
}
