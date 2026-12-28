//
// The conditional likelihood function.
functions {
  real hyper_cont_lpmf(int R, real N_tot, int C_mark, int M_draw) {
    real log_choose_M_R = lchoose(M_draw, R);
    real log_choose_NM_CR = lgamma(N_tot - M_draw + 1) - lgamma(C_mark - R + 1) - lgamma(N_tot - M_draw - C_mark + R + 1);
    real log_choose_N_C = lgamma(N_tot + 1) - lgamma(C_mark + 1) - lgamma(N_tot - C_mark + 1);
    return log_choose_M_R + log_choose_NM_CR - log_choose_N_C;
  }

  int safe_hyper_rng(int K, int M, int U) {
    int m_rem = M;
    int u_rem = U;
    int hits = 0;
    if (K <= 0 || M <= 0) return 0;
    if (K >= M + U) return M;
    for (k in 1:K) {
      real p = (m_rem * 1.0) / (m_rem + u_rem);
      if (bernoulli_rng(p) == 1) {
        hits += 1;
        m_rem -= 1;
      } else {
        u_rem -= 1;
      }
    }
    return hits;
  }
}

// The input data.
data {
  int<lower=1> T;                  // Number of calendar years
  int<lower=1> A;                  // Number of return age classes (e.g., 3)
  array[A] int<lower=1> ages;      // Return ages, e.g., {3, 4, 5}
  int<lower=1> max_age;            // Maximum return age, e.g., 5

  // CKMR genetic data per calendar year t (use -9 for missing years)
  array[T] int C;                  // Unique parents inferred from offspring
  array[T] int Mc;                 // Genotyped carcasses
  array[T] int Rc;                 // Carcass parent-offspring matches
  array[T] int Mm;                 // Genotyped migrating adults
  array[T] int Rm;                 // Migrating parent-offspring matches

  // Observed age counts from sampled adults in year t (set row to 0s if unavailable)
  array[T, A] int<lower=0> age_obs;
}

transformed data {
  array[T] real U_spawn;
  array[T] real U_mig;
  for (t in 1:T) {
    U_spawn[t] = (Rc[t] >= 0 && Mc[t] > 0) ? (C[t] - Rc[t] + Mc[t]) : 0;
    U_mig[t]   = (Rm[t] >= 0 && Mm[t] > 0) ? (C[t] - Rm[t] + Mm[t]) : 0;
  }
}

// The parameters accepted by the model. For 3 age classes, our model
// accepts 4*t + 10 parameters (e.g., for 2008-2022: 4*15 + 10 = 70 parameters).
// We use non-centered parameterization to decouple random effects (z_logit_s, 
// z_age) from the mean (mu_*) and sd (sigma_*) of the hyperprior. 
parameters {
  // Unobserved spawners on log scale guarantees N_spawn > U_spawn smoothly.
  vector<upper=15>[T] log_mu_spawn;

  // Pre-spawn survival parameters (hierarchical on logit scale).
  real mu_logit_s;
  real<lower=0> sigma_logit_s;
  vector[T] z_logit_s;

  // Ricker stock-recruitment parameters (beta scaled per 1,000 spawners)
  real log_alpha;
  real<lower=0> beta_scaled;
  real<lower=0> sigma_proc;

  // Initial log run size prior hyperparameters (for years 1..max_age)
  real mu_log_init;
  real<lower=0> sigma_log_init;

  // Hierarchical age-at-return parameters (logit-normal across brood years).
  vector[A - 1] mu_age_logit;      // Mean log-odds relative to reference age.
  real<lower=0> sigma_age;         // Inter-annual cohort variation.
  matrix[T, A - 1] z_age;          // Non-centered cohort deviations.
}

transformed parameters {
  vector<lower=0>[T] mu_spawn = exp(log_mu_spawn);
  vector<lower=0>[T] N_spawn;
  vector<lower=0>[T] N_run;
  vector<lower=0, upper=1>[T] s;
  vector[T] log_Recruits_expected;
  vector[T] log_N_run_expected;
  array[T] simplex[A] p_age;

  // Hierarchical cohort age-at-return proportions.
  for (t in 1:T) {
    vector[A] eta_age;
    eta_age[1:(A - 1)] = mu_age_logit + sigma_age * to_vector(z_age[t]);
    eta_age[A] = 0.0;
    p_age[t] = softmax(eta_age);
  }

  // Spawners, survival, entering run, and log Ricker recruitment.
  for (t in 1:T) {
    N_spawn[t] = U_spawn[t] + mu_spawn[t];

    real s_upper = fmin(1.0, N_spawn[t] / (U_mig[t] + 1e-6));
    s[t] = s_upper * inv_logit(mu_logit_s + sigma_logit_s * z_logit_s[t]);

    N_run[t] = N_spawn[t] / s[t];
    log_Recruits_expected[t] = log(N_spawn[t]) + log_alpha - beta_scaled * (N_spawn[t] / 1000.0);
  }

  // Log expected returning run via log_sum_exp.
  for (t in 1:max_age) {
    log_N_run_expected[t] = mu_log_init;
  }
  for (t in (max_age + 1):T) {
    vector[A] log_cohort_returns;
    for (a in 1:A) {
      int brood_yr = t - ages[a];
      log_cohort_returns[a] = log_Recruits_expected[brood_yr] + log(p_age[brood_yr][a]);
    }
    log_N_run_expected[t] = log_sum_exp(log_cohort_returns);
  }
}

// The model to be estimated.
model {
  // --- Priors ---
  log_alpha ~ normal(1.5, 0.7);
  beta_scaled ~ normal(0, 1.0);
  sigma_proc ~ normal(0, 0.5);

  mu_log_init ~ normal(8, 2);
  sigma_log_init ~ normal(0, 1);

  mu_logit_s ~ normal(1.5, 1.0);
  sigma_logit_s ~ normal(0, 0.5);
  z_logit_s ~ std_normal();

  // Centered around typical Chinook age comp: 0.35 age3, 0.55 age4, 0.1 age5
  mu_age_logit ~ normal([1.25, 1.70]', 0.75);
  sigma_age ~ normal(0, 0.4);
  to_vector(z_age) ~ std_normal();

  // Process model and Jacobian
  for (t in 1:T) {
    if (t <= max_age) {
      log(N_run[t]) ~ normal(mu_log_init, sigma_log_init);
    } else {
      log(N_run[t]) ~ normal(log_N_run_expected[t], sigma_proc);
    }
    target += log_mu_spawn[t] - log(N_spawn[t]);
  }

  // Observation model
  for (t in 1:T) {
    if (Rc[t] >= 0 && Mc[t] > 0) {
      target += hyper_cont_lpmf(Rc[t] | N_spawn[t], C[t], Mc[t]);
    }
    if (Rm[t] >= 0 && Mm[t] > 0) {
      target += hyper_cont_lpmf(Rm[t] | N_run[t],   C[t], Mm[t]);
    }

    if (sum(age_obs[t]) > 0 && t > max_age) {
      vector[A] log_q_cal;
      for (a in 1:A) {
        int brood_yr = t - ages[a];
        log_q_cal[a] = log_Recruits_expected[brood_yr] + log(p_age[brood_yr][a]);
      }
      age_obs[t] ~ multinomial(softmax(log_q_cal));
    }
  }
}

generated quantities {
  vector[T] log_lik;
  array[T] int Rc_rep;
  array[T] int Rm_rep;
  simplex[A] p_age_mean;

  {
    vector[A] eta_mean;
    eta_mean[1:(A - 1)] = mu_age_logit;
    eta_mean[A] = 0.0;
    p_age_mean = softmax(eta_mean);
  }

  for (t in 1:T) {
    log_lik[t] = 0;
    if (Rc[t] >= 0 && Mc[t] > 0) {
      log_lik[t] += hyper_cont_lpmf(Rc[t] | N_spawn[t], C[t], Mc[t]);
      int unmark_c = max({0, Mc[t] - C[t], to_int(round(N_spawn[t] - C[t]))});
      Rc_rep[t] = safe_hyper_rng(Mc[t], C[t], unmark_c);
    } else {
      Rc_rep[t] = -9;
    }

    if (Rm[t] >= 0 && Mm[t] > 0) {
      log_lik[t] += hyper_cont_lpmf(Rm[t] | N_run[t], C[t], Mm[t]);
      int unmark_m = max({0, Mm[t] - C[t], to_int(round(N_run[t] - C[t]))});
      Rm_rep[t] = safe_hyper_rng(Mm[t], C[t], unmark_m);
    } else {
      Rm_rep[t] = -9;
    }
  }
}
