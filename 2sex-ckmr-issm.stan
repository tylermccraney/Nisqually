functions {
  real hyper_cont_lpmf(int R, real N_tot, int C_mark, int M_draw) {
    real log_choose_M_R = lchoose(M_draw, R);
    real log_choose_NM_CR = lgamma(N_tot - M_draw + 1) - lgamma(C_mark - R + 1) - lgamma(N_tot - M_draw - C_mark + R + 1);
    real log_choose_N_C = lgamma(N_tot + 1) - lgamma(C_mark + 1) - lgamma(N_tot - C_mark + 1);
    return log_choose_M_R + log_choose_NM_CR - log_choose_N_C;
  }
  // Hypergeometric RNG drawing K items without replacement from M marked + U unmarked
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

data {
  int<lower=1> T;                  // Number of calendar years
  int<lower=1> A;                  // Number of return age classes (e.g., 4 with plus-group)
  array[A] int<lower=1> ages;      // Return ages, e.g., {2, 3, 4, 5}
  int<lower=1> max_age;            // Maximum return age, e.g., 5

  // Female CKMR & Mark-Recapture counts (-9 for missing years)
  array[T] int Cf;                 // Unique mothers inferred from offspring
  array[T] int Mcf;                // Genotyped female carcasses
  array[T] int Rcf;                // Female carcass CKMR matches
  array[T] int Mmf;                // Genotyped migrating females
  array[T] int Rmf;                // Female migrating CKMR matches
  array[T] int R_cm_f;             // Migrating females recovered as carcasses

  // Male CKMR & Mark-Recapture counts (-9 for missing years)
  array[T] int Cm;                 // Unique fathers inferred from offspring
  array[T] int Mcm;                // Genotyped male carcasses
  array[T] int Rcm;                // Male carcass CKMR matches
  array[T] int Mmm;                // Genotyped migrating males
  array[T] int Rmm;                // Male migrating CKMR matches
  array[T] int R_cm_m;             // Migrating males recovered as carcasses

  // Sex-specific observed age counts (set row to 0s if unavailable)
  array[T, A] int<lower=0> age_obs_f;
  array[T, A] int<lower=0> age_obs_m;
}

transformed data {
  array[T] real U_spawn_f;
  array[T] real U_mig_f;
  array[T] real U_spawn_m;
  array[T] real U_mig_m;

  for (t in 1:T) {
    // Minimum unique spawners known from carcass CKMR
    U_spawn_f[t] = (Cf[t] > 0 && Rcf[t] >= 0 && Mcf[t] > 0) ? (Cf[t] - Rcf[t] + Mcf[t]) : 0;
    U_spawn_m[t] = (Cm[t] > 0 && Rcm[t] >= 0 && Mcm[t] > 0) ? (Cm[t] - Rcm[t] + Mcm[t]) : 0;

    // Minimum unique run members known from migrating CKMR and/or migrator-carcass MR
    real u_ckmr_f = (Cf[t] > 0 && Rmf[t] >= 0 && Mmf[t] > 0) ? (Cf[t] - Rmf[t] + Mmf[t]) : 0;
    real u_mr_f   = (R_cm_f[t] >= 0 && Mmf[t] > 0 && Mcf[t] > 0) ? (Mmf[t] - R_cm_f[t] + Mcf[t]) : 0;
    U_mig_f[t]    = fmax(u_ckmr_f, u_mr_f);

    real u_ckmr_m = (Cm[t] > 0 && Rmm[t] >= 0 && Mmm[t] > 0) ? (Cm[t] - Rmm[t] + Mmm[t]) : 0;
    real u_mr_m   = (R_cm_m[t] >= 0 && Mmm[t] > 0 && Mcm[t] > 0) ? (Mmm[t] - R_cm_m[t] + Mcm[t]) : 0;
    U_mig_m[t]    = fmax(u_ckmr_m, u_mr_m);
  }
}

parameters {
  // Unconstrained log unobserved female & male spawners
  vector[T] log_mu_spawn_f;
  vector[T] log_mu_spawn_m;

  // Sex-specific pre-spawn survival (hierarchical on logit scale)
  real mu_logit_sf;
  real<lower=0> sigma_logit_sf;
  vector[T] z_logit_sf;

  real mu_logit_sm;
  real<lower=0> sigma_logit_sm;
  vector[T] z_logit_sm;

  // Female-driven Ricker stock-recruitment parameters
  real log_alpha;
  real<lower=0> beta_scaled;       // Density dependence per 1,000 female spawners
  real<lower=0> sigma_proc_f;
  real<lower=0> sigma_proc_m;

  // Primary cohort sex ratio (proportion female at recruitment)
  real<lower=0, upper=1> phi_female;

  // Initial log run sizes (years 1..max_age)
  real mu_log_init_f;
  real mu_log_init_m;
  real<lower=0> sigma_log_init;

  // Shared sex-specific age-at-return simplices
  simplex[A] p_age_f;
  simplex[A] p_age_m;
}

transformed parameters {
  vector<lower=0>[T] mu_spawn_f = exp(log_mu_spawn_f);
  vector<lower=0>[T] mu_spawn_m = exp(log_mu_spawn_m);

  vector<lower=0>[T] N_spawn_f;
  vector<lower=0>[T] N_spawn_m;
  vector<lower=0>[T] N_run_f;
  vector<lower=0>[T] N_run_m;

  vector<lower=0, upper=1>[T] sf;
  vector<lower=0, upper=1>[T] sm;

  vector[T] log_Recruits_expected;
  vector[T] log_N_run_exp_f;
  vector[T] log_N_run_exp_m;

  // 1. Spawners, uncoupled survival, smooth entering runs, and female-driven Ricker recruitment
  for (t in 1:T) {
    N_spawn_f[t] = U_spawn_f[t] + mu_spawn_f[t];
    N_spawn_m[t] = U_spawn_m[t] + mu_spawn_m[t];

    sf[t] = inv_logit(mu_logit_sf + sigma_logit_sf * z_logit_sf[t]);
    sm[t] = inv_logit(mu_logit_sm + sigma_logit_sm * z_logit_sm[t]);

    real N_run_f_raw = N_spawn_f[t] / sf[t];
    if (U_mig_f[t] > 0) {
      N_run_f[t] = U_mig_f[t] + log1p_exp(N_run_f_raw - U_mig_f[t]);
    } else {
      N_run_f[t] = N_run_f_raw;
    }

    real N_run_m_raw = N_spawn_m[t] / sm[t];
    if (U_mig_m[t] > 0) {
      N_run_m[t] = U_mig_m[t] + log1p_exp(N_run_m_raw - U_mig_m[t]);
    } else {
      N_run_m[t] = N_run_m_raw;
    }

    log_Recruits_expected[t] = log(N_spawn_f[t]) + log_alpha - beta_scaled * (N_spawn_f[t] / 1000.0);
  }

  // 2. Log expected returning runs by sex via log_sum_exp
  for (t in 1:max_age) {
    log_N_run_exp_f[t] = mu_log_init_f;
    log_N_run_exp_m[t] = mu_log_init_m;
  }
  for (t in (max_age + 1):T) {
    vector[A] log_ret_f;
    vector[A] log_ret_m;
    for (a in 1:A) {
      int brood_yr = t - ages[a];
      log_ret_f[a] = log(phi_female) + log_Recruits_expected[brood_yr] + log(p_age_f[a]);
      log_ret_m[a] = log1m(phi_female) + log_Recruits_expected[brood_yr] + log(p_age_m[a]);
    }
    log_N_run_exp_f[t] = log_sum_exp(log_ret_f);
    log_N_run_exp_m[t] = log_sum_exp(log_ret_m);
  }
}

model {
  // --- Priors (with exponential regularization on scale/rate parameters) ---
  log_alpha ~ normal(2.0, 0.7);
  beta_scaled ~ exponential(2.0);
  sigma_proc_f ~ exponential(4.0);
  sigma_proc_m ~ exponential(4.0);

  phi_female ~ beta(50, 50);

  mu_log_init_f ~ normal(7.5, 2);
  mu_log_init_m ~ normal(7.5, 2);
  sigma_log_init ~ normal(0.5, 0.25);

  mu_logit_sf ~ normal(1.5, 1.0);
  sigma_logit_sf ~ exponential(5.0);
  z_logit_sf ~ std_normal();

  mu_logit_sm ~ normal(1.5, 1.0);
  sigma_logit_sm ~ exponential(5.0);
  z_logit_sm ~ std_normal();

  // Informative Chinook sex-specific age priors (default A = 4: ages 2, 3, 4, 5+)
  // Adjust vector length if A != 4
  p_age_f ~ dirichlet([0.2, 1.5, 7.5, 0.8]');
  p_age_m ~ dirichlet([2.5, 5.0, 2.3, 0.2]');

  // --- Process Model & Jacobians ---
  for (t in 1:T) {
    if (t <= max_age) {
      log(N_run_f[t]) ~ normal(mu_log_init_f, sigma_log_init);
      log(N_run_m[t]) ~ normal(mu_log_init_m, sigma_log_init);
    } else {
      log(N_run_f[t]) ~ normal(log_N_run_exp_f[t], sigma_proc_f);
      log(N_run_m[t]) ~ normal(log_N_run_exp_m[t], sigma_proc_m);
    }

    target += log_mu_spawn_f[t] - log(N_spawn_f[t]);
    target += log_mu_spawn_m[t] - log(N_spawn_m[t]);
  }

  // --- Integrated Observation Model ---
  for (t in 1:T) {
    // 1. Female & Male Carcass CKMR (requires smolts + carcasses)
    if (Cf[t] > 0 && Rcf[t] >= 0 && Mcf[t] > 0) {
      target += hyper_cont_lpmf(Rcf[t] | N_spawn_f[t], Cf[t], Mcf[t]);
    }
    if (Cm[t] > 0 && Rcm[t] >= 0 && Mcm[t] > 0) {
      target += hyper_cont_lpmf(Rcm[t] | N_spawn_m[t], Cm[t], Mcm[t]);
    }

    // 2. Female & Male Migrating CKMR (requires smolts + migrators)
    if (Cf[t] > 0 && Rmf[t] >= 0 && Mmf[t] > 0) {
      target += hyper_cont_lpmf(Rmf[t] | N_run_f[t], Cf[t], Mmf[t]);
    }
    if (Cm[t] > 0 && Rmm[t] >= 0 && Mmm[t] > 0) {
      target += hyper_cont_lpmf(Rmm[t] | N_run_m[t], Cm[t], Mmm[t]);
    }

    // 3. Within-season Migrator-to-Carcass Mark-Recapture (works WITH OR WITHOUT smolts)
    if (R_cm_f[t] >= 0 && Mmf[t] > 0 && Mcf[t] > 0) {
      target += hyper_cont_lpmf(R_cm_f[t] | N_run_f[t], Mmf[t], Mcf[t]);
    }
    if (R_cm_m[t] >= 0 && Mmm[t] > 0 && Mcm[t] > 0) {
      target += hyper_cont_lpmf(R_cm_m[t] | N_run_m[t], Mmm[t], Mcm[t]);
    }

    // 4. Female & Male Age Composition across all years
    if (sum(age_obs_f[t]) > 0) {
      if (t <= max_age) {
        age_obs_f[t] ~ multinomial(p_age_f);
      } else {
        vector[A] log_qf;
        for (a in 1:A) {
          int brood_yr = t - ages[a];
          log_qf[a] = log_Recruits_expected[brood_yr] + log(p_age_f[a]);
        }
        age_obs_f[t] ~ multinomial(softmax(log_qf));
      }
    }

    if (sum(age_obs_m[t]) > 0) {
      if (t <= max_age) {
        age_obs_m[t] ~ multinomial(p_age_m);
      } else {
        vector[A] log_qm;
        for (a in 1:A) {
          int brood_yr = t - ages[a];
          log_qm[a] = log_Recruits_expected[brood_yr] + log(p_age_m[a]);
        }
        age_obs_m[t] ~ multinomial(softmax(log_qm));
      }
    }
  }
}

generated quantities {
  vector[T] N_spawn_total = N_spawn_f + N_spawn_m;
  vector[T] N_run_total   = N_run_f + N_run_m;
  vector[T] log_lik;

  array[T] int Rcf_rep;
  array[T] int Rmf_rep;
  array[T] int Rcmf_rep;
  array[T] int Rcm_rep;
  array[T] int Rmm_rep;
  array[T] int Rcmm_rep;

  for (t in 1:T) {
    log_lik[t] = 0;

    // Female carcass CKMR
    if (Cf[t] > 0 && Rcf[t] >= 0 && Mcf[t] > 0) {
      log_lik[t] += hyper_cont_lpmf(Rcf[t] | N_spawn_f[t], Cf[t], Mcf[t]);
      int unmark_cf = max({0, Mcf[t] - Cf[t], to_int(round(N_spawn_f[t] - Cf[t]))});
      Rcf_rep[t] = safe_hyper_rng(Mcf[t], Cf[t], unmark_cf);
    } else {
      Rcf_rep[t] = -9;
    }

    // Female migrating CKMR
    if (Cf[t] > 0 && Rmf[t] >= 0 && Mmf[t] > 0) {
      log_lik[t] += hyper_cont_lpmf(Rmf[t] | N_run_f[t], Cf[t], Mmf[t]);
      int unmark_mf = max({0, Mmf[t] - Cf[t], to_int(round(N_run_f[t] - Cf[t]))});
      Rmf_rep[t] = safe_hyper_rng(Mmf[t], Cf[t], unmark_mf);
      } else {
        Rmf_rep[t] = -9;
      }
    // Female migrator-to-carcass MR
    if (R_cm_f[t] >= 0 && Mmf[t] > 0 && Mcf[t] > 0) {
      log_lik[t] += hyper_cont_lpmf(R_cm_f[t] | N_run_f[t], Mmf[t], Mcf[t]);
      int unmark_cmf = max({0, Mcf[t] - Mmf[t], to_int(round(N_run_f[t] - Mmf[t]))});
      Rcmf_rep[t] = safe_hyper_rng(Mcf[t], Mmf[t], unmark_cmf);
      } else {
        Rcmf_rep[t] = -9;
      }
    // Male carcass CKMR
    if (Cm[t] > 0 && Rcm[t] >= 0 && Mcm[t] > 0) {
      log_lik[t] += hyper_cont_lpmf(Rcm[t] | N_spawn_m[t], Cm[t], Mcm[t]);
      int unmark_cm = max({0, Mcm[t] - Cm[t], to_int(round(N_spawn_m[t] - Cm[t]))});
      Rcm_rep[t] = safe_hyper_rng(Mcm[t], Cm[t], unmark_cm);
      } else {
        Rcm_rep[t] = -9;
      }
    // Male migrating CKMR
    if (Cm[t] > 0 && Rmm[t] >= 0 && Mmm[t] > 0) {
      log_lik[t] += hyper_cont_lpmf(Rmm[t] | N_run_m[t], Cm[t], Mmm[t]);
      int unmark_mm = max({0, Mmm[t] - Cm[t], to_int(round(N_run_m[t] - Cm[t]))});
      Rmm_rep[t] = safe_hyper_rng(Mmm[t], Cm[t], unmark_mm);
      } else {
        Rmm_rep[t] = -9;
      }
    // Male migrator-to-carcass MR
    if (R_cm_m[t] >= 0 && Mmm[t] > 0 && Mcm[t] > 0) {
      log_lik[t] += hyper_cont_lpmf(R_cm_m[t] | N_run_m[t], Mmm[t], Mcm[t]);
      int unmark_cmm = max({0, Mcm[t] - Mmm[t], to_int(round(N_run_m[t] - Mmm[t]))});
      Rcmm_rep[t] = safe_hyper_rng(Mcm[t], Mmm[t], unmark_cmm);
      } else {
        Rcmm_rep[t] = -9;
      }
    }
  }

// # Quick Reminder on Age Class Length (`A`)
// Notice the `p_age_f` and `p_age_m` Dirichlet priors in the `model` block are set to length **4** (`[0.2, 1.5, 7.5, 0.8]'` and `[2.5, 5.0, 2.3, 0.2]'`) to match your 4-class `5+` plus-group (`ages = c(2L, 3L, 4L, 5L)`). If you run a 3-class model (`ages = c(3L, 4L, 5L)`), trim those two prior vectors to 3 elements (`[1.0, 7.5, 1.5]'` and `[5.5, 4.0, 0.5]'`).
