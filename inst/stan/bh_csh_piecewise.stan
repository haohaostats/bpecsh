data {
  int<lower=1> N;
  int<lower=1> P;
  int<lower=1> K;
  int<lower=1> M;
  matrix[N,P] X;
  int<lower=0, upper=1> has_predictors;
  matrix[N,M] Yexp;
  array[N] int<lower=0,upper=K> event_cause;
  array[N] int<lower=0,upper=M> event_interval;

  real<lower=0> sigma_mu;
  real<lower=0> scale_omega;
  real<lower=0> sigma_beta;
  real<lower=0> sigma_a0;
  real<lower=0> scale_sigma0;
}
transformed data {
  matrix[K,M] event_count = rep_matrix(0, K, M);
  matrix[K,P] event_x = rep_matrix(0, K, P);
  for (i in 1:N) {
    int k = event_cause[i];
    int m = event_interval[i];
    if (k > 0 && m > 0) {
      event_count[k,m] += 1;
      if (has_predictors == 1) event_x[k] += X[i];
    }
  }
}
parameters {
  matrix[K,P] beta_raw;
  vector[P] mu_beta;
  vector<lower=0>[P] omega_beta;

  matrix[K,M] eta_raw;
  vector[K] a0;
  vector<lower=0>[K] sigma0;
}
transformed parameters {
  matrix[K,P] beta;
  matrix[K,M] eta;
  for (k in 1:K) {
    for (p in 1:P) {
      beta[k,p] = (has_predictors == 1)
                  ? (mu_beta[p] + omega_beta[p] * beta_raw[k,p])
                  : 0;
    }
    for (m in 1:M) {
      eta[k,m] = a0[k] + sigma0[k] * eta_raw[k,m];
    }
  }
}
model {
  mu_beta ~ normal(0, sigma_mu);
  omega_beta ~ normal(0, scale_omega);
  a0 ~ normal(0, sigma_a0);
  sigma0 ~ normal(0, scale_sigma0);

  to_vector(beta_raw) ~ normal(0, 1);
  to_vector(eta_raw) ~ normal(0, 1);

  for (k in 1:K) {
    vector[N] lp = rep_vector(0, N);
    target += dot_product(event_count[k], eta[k]);
    if (has_predictors == 1) {
      lp = X * beta[k]';
      target += dot_product(event_x[k], beta[k]);
    }

    if (max(lp) < 300 && min(lp) > -300 &&
        max(eta[k]) < 300 && min(eta[k]) > -300) {
      target += -dot_product(exp(lp), Yexp * exp(eta[k]'));
    } else {
      for (i in 1:N) {
        for (m in 1:M) {
          if (Yexp[i,m] > 0)
            target += -Yexp[i,m] * exp(eta[k,m] + lp[i]);
        }
      }
    }
  }
}
generated quantities {
  matrix[K,M] lambda0;
  for (k in 1:K)
    for (m in 1:M)
      lambda0[k,m] = exp(eta[k,m]);
}
