

// The input data 
data {
  // counts
  int<lower=1> N;                 // total number of kicks (all matches stacked)
  int<lower=1> M;                 // number of shootouts
  int<lower=1> S;                 // shooters
  int<lower=1> Gk;                // goalkeepers
  int<lower=1> V;                 // teams
  int<lower=1> P;                 // number of fixed-effect covariates in X
  
  // outcomes and design
  int<lower=0,upper=1> Z[N];      // kick outcomes
  matrix[N,P] X;                  // covariates (include Order, ScoreDiff here if you like)
  int<lower=1,upper=S> player_id[N];
  int<lower=1,upper=Gk> gk_id[N];
  int<lower=1,upper=V> club_id[N];
  int<lower=1,upper=M> match_id[N];
  
  // within-match time index (1,...,tau_m), already aligned with match_id
  int<lower=1> t_in_match[N];
  
  // prior scales
  real alpha0;
  real<lower=0> xi;               // e.g., 5
}

// The parameters accepted by the model. 
parameters {
  // fixed effects
  vector[P] beta;
  
  // random effects (unconstrained); we center them to sum to zero
  vector[S] a_raw;                // shooter effects
  vector[Gk] b_raw;               // keeper effects
  vector[V] c_raw;                // team effects
  real<lower=0> sigma_a;
  real<lower=0> sigma_b;
  real<lower=0> sigma_c;

  // AR(1) latent state per kick
  // implemented via centered latent u with Gaussian innovations
  real<lower=-1, upper=1> phi;
  real<lower=0> sigma_u;
  vector[N] eps_u;                // AR(1) innovations mapped per match (N(0,1) -> scale later)

  // intercept 
  real alpha;
}
transformed parameters {
  // impose sum-to-zero by centering the random effects used in the predictor
  vector[S] a = (a_raw - mean(a_raw)) * sigma_a;
  vector[Gk] b = (b_raw - mean(b_raw)) * sigma_b;
  vector[V] c = (c_raw - mean(c_raw)) * sigma_c;
}

// The model to be estimated.
model {
  // Priors
  beta ~ normal(0, xi);
  alpha ~ normal(alpha0, 1);
  
  sigma_a ~ student_t(3, 0, 0.25);
  sigma_b ~ student_t(3, 0, 0.25);
  sigma_c ~ student_t(3, 0, 0.25);
  
  a_raw ~ normal(0, 1);
  b_raw ~ normal(0, 1);
  c_raw ~ normal(0, 1);
  
  phi ~ normal(0, 1); // implicitly truncated to (-1,1) by parameter bounds
  sigma_u ~ student_t(3, 0, 0.25);
  
  eps_u ~ normal(0, 1); // standard normal; we scale in the state recursion
  
  // Likelihood with AR(1) state construction
  {
    // To store u as we go:
      vector[N] u_loc;
    // We must walk each match independently. To avoid sorting in Stan,
    // assume the data are sorted by (match_id, t_in_match). 
    int n = 1;
    while (n <= N) {
      int m = match_id[n];
      int t = t_in_match[n]; // should be 1 at block start
      // First state in match m: stationary variance sigma_u^2/(1 - phi^2)
      real sd1 = sigma_u / sqrt(1 - square(phi));
      u_loc[n] = sd1 * eps_u[n];
      n += 1;
      // subsequent states for same match
      while (n <= N && match_id[n] == m) {
        // innovation
        u_loc[n] = phi * u_loc[n-1] + sigma_u * eps_u[n];
        n += 1;
      }
    }
    // Now likelihood over all kicks
    for (i in 1:N) {
      real eta = alpha
      + X[i] * beta
      + a[player_id[i]]
      + b[gk_id[i]]
      + c[club_id[i]]
      + u_loc[i];
      Z[i] ~ bernoulli_logit(eta);
    }
  }
}
generated quantities {
  // Rebuild latent AR(1) state u in the same order as the data (match_id, t_in_match)
  vector[N] u_gq;
  {
    int n = 1;
    while (n <= N) {
      int m = match_id[n];
      // first state in match m: stationary variance
      real sd1 = sigma_u / sqrt(1 - square(phi));
      u_gq[n] = sd1 * eps_u[n];
      n += 1;
      while (n <= N && match_id[n] == m) {
        u_gq[n] = phi * u_gq[n-1] + sigma_u * eps_u[n];
        n += 1;
      }
    }
  }

  // Common linear predictor for both log_lik and predictions
  vector[N] eta;
  for (i in 1:N) {
    eta[i] = alpha
           + X[i] * beta
           + a[player_id[i]]
           + b[gk_id[i]]
           + c[club_id[i]]
           + u_gq[i];   // include the same AR(1) term used in the model
  }

  // Pointwise log-likelihood (for PSIS-LOO; later sum by shootout in R)
  vector[N] log_lik;
  for (i in 1:N) {
    log_lik[i] = bernoulli_logit_lpmf(Z[i] | eta[i]);
  }

  // Posterior predictive draws (in-sample)
  int Z_rep[N];
  for (i in 1:N) {
    Z_rep[i] = bernoulli_logit_rng(eta[i]);
  }
}


