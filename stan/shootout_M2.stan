// Logistic model with fixed effects + random effects a/b/c
// and i.i.d. Gaussian noise u[i] on the linear predictor (no AR(1))

// ---------- DATA ----------
data {
  int<lower=1> N;                 // total number of kicks
  int<lower=1> M;                 // (unused now) number of shootouts
  int<lower=1> S;                 // shooters
  int<lower=1> Gk;                // goalkeepers
  int<lower=1> V;                 // teams
  int<lower=1> P;                 // number of fixed-effect covariates

  int<lower=0,upper=1> Z[N];      // outcomes
  matrix[N,P] X;                  // covariates
  int<lower=1,upper=S> player_id[N];
  int<lower=1,upper=Gk> gk_id[N];
  int<lower=1,upper=V> club_id[N];

  // (unused now, kept for compatibility)
  int<lower=1,upper=M> match_id[N];
  int<lower=1> t_in_match[N];

  real alpha0;
  real<lower=0> xi;               // prior scale for fixed effects (e.g., 5)
}

// ---------- PARAMETERS ----------
parameters {
  // fixed effects
  vector[P] beta;
  real alpha;

  // random effects (sum-to-zero via centering)
  vector[S] a_raw;                // shooter effects
  vector[Gk] b_raw;               // keeper effects
  vector[V] c_raw;                // team effects
  real<lower=0> sigma_a;
  real<lower=0> sigma_b;
  real<lower=0> sigma_c;

  // i.i.d. Gaussian noise on the linear predictor
  real<lower=0> sigma_u;
  vector[N] u;                    // u[i] ~ Normal(0, sigma_u)
}

// ---------- TRANSFORMED PARAMETERS ----------
transformed parameters {
  // impose sum-to-zero by centering, then scale
  vector[S] a = (a_raw - mean(a_raw)) * sigma_a;
  vector[Gk] b = (b_raw - mean(b_raw)) * sigma_b;
  vector[V] c = (c_raw - mean(c_raw)) * sigma_c;
}

// ---------- MODEL ----------
model {
  // weakly-informative priors
  beta    ~ normal(0, xi);
  alpha   ~ normal(alpha0, 1);

  sigma_a ~ student_t(3, 0, 0.25);
  sigma_b ~ student_t(3, 0, 0.25);
  sigma_c ~ student_t(3, 0, 0.25);
  sigma_u ~ student_t(3, 0, 0.25);

  a_raw   ~ normal(0, 1);
  b_raw   ~ normal(0, 1);
  c_raw   ~ normal(0, 1);

  // i.i.d. Gaussian noise
  u       ~ normal(0, sigma_u);

  // Bernoulli-logit likelihood
  for (i in 1:N) {
    real eta = alpha
             + X[i] * beta
             + a[player_id[i]]
             + b[gk_id[i]]
             + c[club_id[i]]
             + u[i];                 // simple Gaussian noise (no serial dependence)
    Z[i] ~ bernoulli_logit(eta);
  }
}

// ---------- GENERATED QUANTITIES ----------
generated quantities {
  vector[N] eta;
  vector[N] log_lik;
  int Z_rep[N];

  for (i in 1:N) {
    eta[i]     = alpha
               + X[i] * beta
               + a[player_id[i]]
               + b[gk_id[i]]
               + c[club_id[i]]
               + u[i];               // same noise as used in the model

    log_lik[i] = bernoulli_logit_lpmf(Z[i] | eta[i]);
    Z_rep[i]   = bernoulli_logit_rng(eta[i]);
  }
}
