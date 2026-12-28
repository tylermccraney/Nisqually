# Part 1: Clean Pedigree, Merge GetMaybeRel(), and Resolve Duplicates & Sex
# 
# Run this shared preprocessing block once on your sequoia() results:

library(sequoia)
library(dplyr)
library(tidyr)

# --- 1. Filter main Pedigree by LLR and Opposite Homozygotes (OH) ---
llr_min <- 2.0
oh_max  <- 2L

ped_base <- seq_out$Pedigree %>%
  mutate(
    dam=ifelse(
      is.na(dam) | is.na(LLRdam) | LLRdam < llr_min | LLRdam==777 | (!is.na(OHdam) & OHdam > oh_max),
      NA_character_, dam
    ),
    sire=ifelse(
      is.na(sire) | is.na(LLRsire) | LLRsire < llr_min | LLRsire==777 | (!is.na(OHsire) & OHsire > oh_max),
      NA_character_, sire
    )
  )

# --- 2. Run GetMaybeRel() to recover extra PO pairs & detect duplicate genotypes ---
maybe_out <- GetMaybeRel(
  GenoM=GenoM,
  Pedigree=ped_base[, 1:3],
  LifeHistData=life_hist,
  Err=0.005
)

# 2a. Identify physical/genetic duplicates (same fish sampled as migrator AND carcass)
# Maps any duplicate sample_id to a single canonical 'fish_id'
dup_pairs <- maybe_out$MaybeRel %>%
  filter(TopRel=="Dup", LLR >= 2.0)

meta_clean <- meta_df %>%
  filter(!sample_id %in% seq_out$ExcludedInd) %>%
  mutate(fish_id=sample_id)

if (nrow(dup_pairs) > 0) {
  for (i in seq_len(nrow(dup_pairs))) {
    id1 <- dup_pairs$ID1[i]
    id2 <- dup_pairs$ID2[i]
    # Standardize both samples to share id1 as canonical fish_id
    meta_clean$fish_id[meta_clean$fish_id==id2] <- meta_clean$fish_id[meta_clean$fish_id==id1][1]
  }
}

# 2b. Orient high-confidence Parent-Offspring ("PO") pairs from GetMaybeRel()
po_oriented <- maybe_out$MaybeRel %>%
  filter(TopRel=="PO", LLR >= llr_min) %>%
  left_join(meta_clean %>% select(ID1=sample_id, st1=stage, by1=brood_year, sy1=spawn_year, sx1=sex), by="ID1") %>%
  left_join(meta_clean %>% select(ID2=sample_id, st2=stage, by2=brood_year, sy2=spawn_year, sx2=sex), by="ID2") %>%
  mutate(
    id1_is_off=(st1=="offspring" & st2 != "offspring") | (!is.na(by1) & !is.na(sy2) & by1==sy2),
    id2_is_off=(st2=="offspring" & st1 != "offspring") | (!is.na(by2) & !is.na(sy1) & by2==sy1),
    off_id=case_when(id1_is_off ~ ID1, id2_is_off ~ ID2, TRUE ~ NA_character_),
    par_id=case_when(id1_is_off ~ ID2, id2_is_off ~ ID1, TRUE ~ NA_character_),
    par_sex=case_when(id1_is_off ~ sx2, id2_is_off ~ sx1, TRUE ~ NA_character_)
  ) %>%
  filter(!is.na(off_id), !is.na(par_id), par_sex %in% c("F", "M"))

new_dams <- po_oriented %>%
  filter(par_sex=="F") %>%
  arrange(desc(LLR)) %>%
  distinct(off_id, .keep_all=TRUE) %>%
  select(id=off_id, dam_new=par_id)

new_sires <- po_oriented %>%
  filter(par_sex=="M") %>%
  arrange(desc(LLR)) %>%
  distinct(off_id, .keep_all=TRUE) %>%
  select(id=off_id, sire_new=par_id)

# Merge into pedigree and re-verify Mendelian consistency with CalcOHLLR()
ped_merged <- ped_base %>%
  left_join(new_dams,  by="id") %>%
  left_join(new_sires, by="id") %>%
  mutate(
    dam=ifelse(is.na(dam)  | grepl("^F0", dam),  coalesce(dam_new, dam),   dam),
    sire=ifelse(is.na(sire) | grepl("^M0", sire), coalesce(sire_new, sire), sire)
  ) %>%
  select(id, dam, sire)

ped_verified <- CalcOHLLR(
  Pedigree=ped_merged,
  GenoM=GenoM,
  LifeHistData=life_hist,
  Err=0.005,
  CalcLLR=TRUE
) %>%
  mutate(
    dam=ifelse(!is.na(OHdam)  & OHdam  > oh_max, NA_character_, dam),
    sire=ifelse(!is.na(OHsire) & OHsire > oh_max, NA_character_, sire)
  )

# --- 3. Map all parent IDs to canonical fish_id & impute missing adult sex ---
id_to_fish <- setNames(meta_clean$fish_id, meta_clean$sample_id)

ped_final <- ped_verified %>%
  mutate(
    dam_fish=ifelse(dam  %in% names(id_to_fish), id_to_fish[dam],  dam),
    sire_fish=ifelse(sire %in% names(id_to_fish), id_to_fish[sire], sire)
  )

# Three-tier sex resolution (genetic/field sex -> sequoia dam/sire role)
meta_clean <- meta_clean %>%
  mutate(
    sex_final=case_when(
      sex %in% c("F", "M")            ~ sex,
      fish_id %in% ped_final$dam_fish ~ "F",
      fish_id %in% ped_final$sire_fish ~ "M",
      TRUE                            ~ NA_character_
    )
  )



# Part 2: Universal Builder Function for All Stan Models
# 
# This function builds the complete stan_data list for any combination of sex structure, adult sample types, and regular vs. integrated likelihoods—automatically inserting missing calendar years (e.g., 2018) with -9L so brood-year lags stay aligned:
  
build_ckmr_stan_data <- function(
    ped_final,
    meta_clean,
    all_years,                           # Complete sequence e.g. 2017:2025 (fills gap years!)
    ages=c(2L, 3L, 4L, 5L),    # Return ages (last=plus-group if used)
    sex_mode=c("1sex", "2sex"),
    adult_mode=c("carcass_only", "carcass_migrant"),
    integrated=FALSE,                # TRUE adds R_cm (requires adult_mode="carcass_migrant")
    alpha_age_1s=c(1.2, 3.5, 4.9, 0.4),
    alpha_age_f=c(0.2, 1.5, 7.5, 0.8),
    alpha_age_m=c(2.5, 5.0, 2.3, 0.2)
) {
  sex_mode   <- match.arg(sex_mode)
  adult_mode <- match.arg(adult_mode)
  if (integrated && adult_mode=="carcass_only") {
    stop("integrated=TRUE requires adult_mode='carcass_migrant'")
  }
  
  # 1. Offspring-inferred unique parents per Brood Year (BY)
  off_ped <- ped_final %>%
    inner_join(
      meta_clean %>% filter(stage=="offspring") %>% select(id=sample_id, BY=brood_year),
      by="id"
    )
  
  dams_by_yr <- off_ped %>% filter(!is.na(dam_fish))  %>% distinct(BY, fish_id=dam_fish)
  sires_by_yr <- off_ped %>% filter(!is.na(sire_fish)) %>% distinct(BY, fish_id=sire_fish)
  all_par_by_yr <- bind_rows(dams_by_yr, sires_by_yr) %>% distinct(BY, fish_id)
  
  # 2. Prepare adult sample pools according to Regular vs. Integrated rules
  adults_all <- meta_clean %>%
    filter(stage %in% c("carcass", "migrator"), spawn_year %in% all_years)
  
  if (!integrated) {
    # REGULAR SSM: Deduplicate so Mc and Mm are strictly disjoint (carcass takes precedence)
    adults_pool <- adults_all %>%
      arrange(fish_id, desc(stage=="carcass")) %>%
      distinct(fish_id, spawn_year, .keep_all=TRUE)
  } else {
    # INTEGRATED SSM: Keep fish in BOTH stages (deduplicate within each stage) so R_cm=overlap
    adults_pool <- adults_all %>%
      distinct(fish_id, spawn_year, stage, .keep_all=TRUE)
  }
  
  # Helper to format age matrix (T x A) with 0L for missing cells/years
  make_age_mat <- function(df_sub) {
    mat <- matrix(0L, nrow=length(all_years), ncol=length(ages),
                  dimnames=list(as.character(all_years), paste0("age", ages)))
    aged <- df_sub %>% filter(!is.na(age_class), age_class %in% ages)
    if (nrow(aged) > 0) {
      tab <- table(factor(aged$spawn_year, levels=all_years),
                   factor(aged$age_class,  levels=ages))
      mat[] <- as.integer(tab)
    }
    mat
  }
  
  # =========================================================================
  # BRANCH A: 1-SEX (SEX-AGGREGATED) MODELS
  # =========================================================================
  if (sex_mode=="1sex") {
    C_df <- all_par_by_yr %>% count(BY, name="C")
    
    M_df <- adults_pool %>%
      group_by(BY=spawn_year) %>%
      summarise(
        Mc=sum(stage=="carcass"),
        Mm=sum(stage=="migrator"),
        .groups="drop"
      )
    
    R_df <- all_par_by_yr %>%
      inner_join(adults_pool, by=c("fish_id", "BY"="spawn_year")) %>%
      group_by(BY) %>%
      summarise(
        Rc=sum(stage=="carcass"),
        Rm=sum(stage=="migrator"),
        .groups="drop"
      )
    
    # Within-season migrator-to-carcass recaptures (for Integrated SSM)
    Rcm_df <- adults_pool %>%
      group_by(BY=spawn_year, fish_id) %>%
      summarise(both=all(c("migrator", "carcass") %in% stage), .groups="drop") %>%
      group_by(BY) %>%
      summarise(R_cm=sum(both), .groups="drop")
    
    grid <- tibble(BY=all_years) %>%
      left_join(C_df,   by="BY") %>%
      left_join(M_df,   by="BY") %>%
      left_join(R_df,   by="BY") %>%
      left_join(Rcm_df, by="BY") %>%
      mutate(
        C=ifelse(is.na(C)  | C==0,  -9L, as.integer(C)),
        Mc=ifelse(is.na(Mc) | Mc==0, -9L, as.integer(Mc)),
        Mm=ifelse(is.na(Mm) | Mm==0, -9L, as.integer(Mm)),
        Rc=ifelse(C > 0 & Mc > 0, replace_na(as.integer(Rc), 0L), -9L),
        Rm=ifelse(C > 0 & Mm > 0, replace_na(as.integer(Rm), 0L), -9L),
        R_cm=ifelse(Mc > 0 & Mm > 0, replace_na(as.integer(R_cm), 0L), -9L)
      )
    
    age_df <- if (adult_mode=="carcass_only") {
      adults_pool %>% filter(stage=="carcass") %>% distinct(fish_id, spawn_year, .keep_all=TRUE)
    } else {
      adults_pool %>% distinct(fish_id, spawn_year, .keep_all=TRUE)
    }
    
    if (adult_mode=="carcass_only") {
      return(list(
        T=length(all_years), A=length(ages), ages=as.integer(ages), max_age=max(ages),
        C=grid$C, M=grid$Mc, R=grid$Rc,
        age_obs=make_age_mat(age_df)
      ))
    } else if (!integrated) {
      return(list(
        T=length(all_years), A=length(ages), ages=as.integer(ages), max_age=max(ages),
        C=grid$C, Mc=grid$Mc, Rc=grid$Rc, Mm=grid$Mm, Rm=grid$Rm,
        age_obs=make_age_mat(age_df)
      ))
    } else {
      return(list(
        T=length(all_years), A=length(ages), ages=as.integer(ages), max_age=max(ages),
        C=grid$C, Mc=grid$Mc, Rc=grid$Rc, Mm=grid$Mm, Rm=grid$Rm, R_cm=grid$R_cm,
        age_obs=make_age_mat(age_df)
      ))
    }
  }
  
  # =========================================================================
  # BRANCH B: 2-SEX MODELS
  # =========================================================================
  adults_sexed <- adults_pool %>% filter(sex_final %in% c("F", "M"))
  
  Cf_df <- dams_by_yr  %>% count(BY, name="Cf")
  Cm_df <- sires_by_yr %>% count(BY, name="Cm")
  
  M_df <- adults_sexed %>%
    group_by(BY=spawn_year) %>%
    summarise(
      Mcf=sum(stage=="carcass"  & sex_final=="F"),
      Mcm=sum(stage=="carcass"  & sex_final=="M"),
      Mmf=sum(stage=="migrator" & sex_final=="F"),
      Mmm=sum(stage=="migrator" & sex_final=="M"),
      .groups="drop"
    )
  
  Rf_df <- dams_by_yr %>%
    inner_join(adults_sexed %>% filter(sex_final=="F"), by=c("fish_id", "BY"="spawn_year")) %>%
    group_by(BY) %>%
    summarise(Rcf=sum(stage=="carcass"), Rmf=sum(stage=="migrator"), .groups="drop")
  
  Rm_df <- sires_by_yr %>%
    inner_join(adults_sexed %>% filter(sex_final=="M"), by=c("fish_id", "BY"="spawn_year")) %>%
    group_by(BY) %>%
    summarise(Rcm=sum(stage=="carcass"), Rmm=sum(stage=="migrator"), .groups="drop")
  
  Rcm_2sex_df <- adults_sexed %>%
    group_by(BY=spawn_year, sex_final, fish_id) %>%
    summarise(both=all(c("migrator", "carcass") %in% stage), .groups="drop") %>%
    group_by(BY) %>%
    summarise(
      R_cm_f=sum(both & sex_final=="F"),
      R_cm_m=sum(both & sex_final=="M"),
      .groups="drop"
    )
  
  grid2 <- tibble(BY=all_years) %>%
    left_join(Cf_df,       by="BY") %>%
    left_join(Cm_df,       by="BY") %>%
    left_join(M_df,        by="BY") %>%
    left_join(Rf_df,       by="BY") %>%
    left_join(Rm_df,       by="BY") %>%
    left_join(Rcm_2sex_df, by="BY") %>%
    mutate(
      Cf=ifelse(is.na(Cf)  | Cf==0,  -9L, as.integer(Cf)),
      Cm=ifelse(is.na(Cm)  | Cm==0,  -9L, as.integer(Cm)),
      Mcf=ifelse(is.na(Mcf) | Mcf==0, -9L, as.integer(Mcf)),
      Mcm=ifelse(is.na(Mcm) | Mcm==0, -9L, as.integer(Mcm)),
      Mmf=ifelse(is.na(Mmf) | Mmf==0, -9L, as.integer(Mmf)),
      Mmm=ifelse(is.na(Mmm) | Mmm==0, -9L, as.integer(Mmm)),
      Rcf=ifelse(Cf > 0 & Mcf > 0, replace_na(as.integer(Rcf), 0L), -9L),
      Rcm=ifelse(Cm > 0 & Mcm > 0, replace_na(as.integer(Rcm), 0L), -9L),
      Rmf=ifelse(Cf > 0 & Mmf > 0, replace_na(as.integer(Rmf), 0L), -9L),
      Rmm=ifelse(Cm > 0 & Mmm > 0, replace_na(as.integer(Rmm), 0L), -9L),
      R_cm_f=ifelse(Mcf > 0 & Mmf > 0, replace_na(as.integer(R_cm_f), 0L), -9L),
      R_cm_m=ifelse(Mcm > 0 & Mmm > 0, replace_na(as.integer(R_cm_m), 0L), -9L)
    )
  
  age_base <- if (adult_mode=="carcass_only") {
    adults_sexed %>% filter(stage=="carcass") %>% distinct(fish_id, spawn_year, .keep_all=TRUE)
  } else {
    adults_sexed %>% distinct(fish_id, spawn_year, .keep_all=TRUE)
  }
  
  age_obs_f <- make_age_mat(age_base %>% filter(sex_final=="F"))
  age_obs_m <- make_age_mat(age_base %>% filter(sex_final=="M"))
  
  if (adult_mode=="carcass_only") {
    return(list(
      T=length(all_years), A=length(ages), ages=as.integer(ages), max_age=max(ages),
      Cf=grid2$Cf, Mcf=grid2$Mcf, Rcf=grid2$Rcf,
      Cm=grid2$Cm, Mcm=grid2$Mcm, Rcm=grid2$Rcm,
      age_obs_f=age_obs_f, age_obs_m=age_obs_m,
      alpha_age_f=alpha_age_f, alpha_age_m=alpha_age_m
    ))
  } else if (!integrated) {
    return(list(
      T=length(all_years), A=length(ages), ages=as.integer(ages), max_age=max(ages),
      Cf=grid2$Cf, Mcf=grid2$Mcf, Rcf=grid2$Rcf, Mmf=grid2$Mmf, Rmf=grid2$Rmf,
      Cm=grid2$Cm, Mcm=grid2$Mcm, Rcm=grid2$Rcm, Mmm=grid2$Mmm, Rmm=grid2$Rmm,
      age_obs_f=age_obs_f, age_obs_m=age_obs_m
    ))
  } else {
    return(list(
      T=length(all_years), A=length(ages), ages=as.integer(ages), max_age=max(ages),
      Cf=grid2$Cf, Mcf=grid2$Mcf, Rcf=grid2$Rcf, Mmf=grid2$Mmf, Rmf=grid2$Rmf, R_cm_f=grid2$R_cm_f,
      Cm=grid2$Cm, Mcm=grid2$Mcm, Rcm=grid2$Rcm, Mmm=grid2$Mmm, Rmm=grid2$Rmm, R_cm_m=grid2$R_cm_m,
      age_obs_f=age_obs_f, age_obs_m=age_obs_m
    ))
  }
}


# Part 3: Generate stan_data for Each Model Variant

# Define complete chronological calendar years (automatically fills missing years like 2018!)
years_seq <- min(meta_clean$spawn_year, na.rm=TRUE):max(meta_clean$spawn_year, na.rm=TRUE)

# 1. 1-Sex Carcass-Only SSM
data_1sex_carcass <- build_ckmr_stan_data(
  ped_final, meta_clean, years_seq,
  sex_mode="1sex", adult_mode="carcass_only", integrated=FALSE
)

# 2. 2-Sex Carcass-Only SSM
data_2sex_carcass <- build_ckmr_stan_data(
  ped_final, meta_clean, years_seq,
  sex_mode="2sex", adult_mode="carcass_only", integrated=FALSE
)

# 3. 1-Sex Carcass + Migrant (Regular SSM: disjoint adults)
data_1sex_mig_reg <- build_ckmr_stan_data(
  ped_final, meta_clean, years_seq,
  sex_mode="1sex", adult_mode="carcass_migrant", integrated=FALSE
)

# 4. 2-Sex Carcass + Migrant (Regular SSM: disjoint adults)
data_2sex_mig_reg <- build_ckmr_stan_data(
  ped_final, meta_clean, years_seq,
  sex_mode="2sex", adult_mode="carcass_migrant", integrated=FALSE
)

# 5. 1-Sex Carcass + Migrant (Integrated SSM: includes R_cm)
data_1sex_mig_int <- build_ckmr_stan_data(
  ped_final, meta_clean, years_seq,
  sex_mode="1sex", adult_mode="carcass_migrant", integrated=TRUE
)

# 6. 2-Sex Carcass + Migrant (Integrated SSM: includes R_cm_f and R_cm_m)
data_2sex_mig_int <- build_ckmr_stan_data(
  ped_final, meta_clean, years_seq,
  sex_mode="2sex", adult_mode="carcass_migrant", integrated=TRUE
)

# (Note: Ensure meta_df includes an integer age_class column—e.g., 2L, 3L, 4L, 5L where 5L represents 5+—before running build_ckmr_stan_data() so make_age_mat() populates age_obs automatically.)


make_ckmr_init <- function(
  stan_data,
  alpha_age_1s=c(1.2, 3.5, 4.9, 0.4),
  alpha_age_f=c(0.2, 1.5, 7.5, 0.8),
  alpha_age_m=c(2.5, 5.0, 2.3, 0.2)
) {
  T_yrs    <- stan_data$T
  is_2sex  <- "Cf" %in% names(stan_data)
  has_mig  <- any(c("Mm", "Mmf") %in% names(stan_data))

  # Helper to safely compute initial unobserved spawner guesses (handles -9 missing years)
  calc_mu_guess <- function(C, Mc, Rc, Mm=NULL, Rm=NULL) {
    u_spawn <- ifelse(C > 0 & Mc > 0 & Rc >= 0, C - Rc + Mc, 0)
    u_mig   <- if (!is.null(Mm)) ifelse(C > 0 & Mm > 0 & Rm >= 0, C - Rm + Mm, 0) else rep(0, length(C))
    guess   <- ifelse(u_spawn > 0, u_spawn, ifelse(u_mig > 0, u_mig * 0.8, NA_real_))
    med_val <- median(guess, na.rm=TRUE)
    if (is.na(med_val) || med_val <= 0) med_val <- 50
    guess[is.na(guess) | guess <= 0] <- med_val
    pmax(guess, 10)
  }

  # =========================================================================
  # 1-SEX INITIALIZATION
  # =========================================================================
  if (!is_2sex) {
    M_carc <- if (has_mig) stan_data$Mc else stan_data$M
    R_carc <- if (has_mig) stan_data$Rc else stan_data$R
    M_mig  <- if (has_mig) stan_data$Mm else NULL
    R_mig  <- if (has_mig) stan_data$Rm else NULL

    mu_guess  <- calc_mu_guess(stan_data$C, M_carc, R_carc, M_mig, R_mig)
    init_mean <- log(mean(mu_guess) * 2)

    p_init <- alpha_age_1s / sum(alpha_age_1s)

    return(function() {
      base_list <- list(
        log_alpha=1.5,
        beta_scaled=0.2,
        sigma_proc=0.25,
        mu_log_init=init_mean,
        sigma_log_init=0.5,
        p_age=p_init
      )

      if (!has_mig) {
        # 1-Sex Carcass-Only uses 'log_mu'
        base_list$log_mu <- log(mu_guess)
      } else {
        # 1-Sex Carcass + Migrant (Regular & Integrated) uses 'log_mu_spawn' + 's'
        base_list$log_mu_spawn  <- log(mu_guess)
        base_list$mu_logit_s    <- 1.5
        base_list$sigma_logit_s <- 0.15
        base_list$z_logit_s     <- rep(0, T_yrs)
      }

      base_list
    })
  }

  # =========================================================================
  # 2-SEX INITIALIZATION
  # =========================================================================
  Mmf_vec <- if (has_mig) stan_data$Mmf else NULL
  Rmf_vec <- if (has_mig) stan_data$Rmf else NULL
  Mmm_vec <- if (has_mig) stan_data$Mmm else NULL
  Rmm_vec <- if (has_mig) stan_data$Rmm else NULL

  mu_f_guess  <- calc_mu_guess(stan_data$Cf, stan_data$Mcf, stan_data$Rcf, Mmf_vec, Rmf_vec)
  mu_m_guess  <- calc_mu_guess(stan_data$Cm, stan_data$Mcm, stan_data$Rcm, Mmm_vec, Rmm_vec)

  init_mean_f <- log(mean(mu_f_guess) * 2)
  init_mean_m <- log(mean(mu_m_guess) * 2)

  af <- if ("alpha_age_f" %in% names(stan_data)) stan_data$alpha_age_f else alpha_age_f
  am <- if ("alpha_age_m" %in% names(stan_data)) stan_data$alpha_age_m else alpha_age_m
  pf_init <- af / sum(af)
  pm_init <- am / sum(am)

  return(function() {
    base_list <- list(
      log_alpha=2.0,
      beta_scaled=0.3,
      sigma_proc_f=0.25,
      sigma_proc_m=0.25,
      phi_female=0.5,
      mu_log_init_f=init_mean_f,
      mu_log_init_m=init_mean_m,
      sigma_log_init=0.5,
      p_age_f=pf_init,
      p_age_m=pm_init
    )

    if (!has_mig) {
      # 2-Sex Carcass-Only uses 'log_mu_f' and 'log_mu_m'
      base_list$log_mu_f <- log(mu_f_guess)
      base_list$log_mu_m <- log(mu_m_guess)
    } else {
      # 2-Sex Carcass + Migrant (Regular & Integrated) uses 'log_mu_spawn_*' + 'sf'/'sm'
      base_list$log_mu_spawn_f <- log(mu_f_guess)
      base_list$log_mu_spawn_m <- log(mu_m_guess)
      base_list$mu_logit_sf    <- 1.5
      base_list$sigma_logit_sf <- 0.15
      base_list$z_logit_sf     <- rep(0, T_yrs)
      base_list$mu_logit_sm    <- 1.5
      base_list$sigma_logit_sm <- 0.15
      base_list$z_logit_sm     <- rep(0, T_yrs)
    }

    base_list
  })
}

# Universal make_ckmr_init() Wrapper Function

make_ckmr_init <- function(
    stan_data,
    alpha_age_1s=c(1.2, 3.5, 4.9, 0.4),
    alpha_age_f=c(0.2, 1.5, 7.5, 0.8),
    alpha_age_m=c(2.5, 5.0, 2.3, 0.2)
) {
  T_yrs    <- stan_data$T
  is_2sex  <- "Cf" %in% names(stan_data)
  has_mig  <- any(c("Mm", "Mmf") %in% names(stan_data))
  
  # Helper to safely compute initial unobserved spawner guesses (handles -9 missing years)
  calc_mu_guess <- function(C, Mc, Rc, Mm=NULL, Rm=NULL) {
    u_spawn <- ifelse(C > 0 & Mc > 0 & Rc >= 0, C - Rc + Mc, 0)
    u_mig   <- if (!is.null(Mm)) ifelse(C > 0 & Mm > 0 & Rm >= 0, C - Rm + Mm, 0) else rep(0, length(C))
    guess   <- ifelse(u_spawn > 0, u_spawn, ifelse(u_mig > 0, u_mig * 0.8, NA_real_))
    med_val <- median(guess, na.rm=TRUE)
    if (is.na(med_val) || med_val <= 0) med_val <- 50
    guess[is.na(guess) | guess <= 0] <- med_val
    pmax(guess, 10)
  }
  
  # =========================================================================
  # 1-SEX INITIALIZATION
  # =========================================================================
  if (!is_2sex) {
    M_carc <- if (has_mig) stan_data$Mc else stan_data$M
    R_carc <- if (has_mig) stan_data$Rc else stan_data$R
    M_mig  <- if (has_mig) stan_data$Mm else NULL
    R_mig  <- if (has_mig) stan_data$Rm else NULL
    
    mu_guess  <- calc_mu_guess(stan_data$C, M_carc, R_carc, M_mig, R_mig)
    init_mean <- log(mean(mu_guess) * 2)
    
    p_init <- alpha_age_1s / sum(alpha_age_1s)
    
    return(function() {
      base_list <- list(
        log_alpha=1.5,
        beta_scaled=0.2,
        sigma_proc=0.25,
        mu_log_init=init_mean,
        sigma_log_init=0.5,
        p_age=p_init
      )
      
      if (!has_mig) {
        # 1-Sex Carcass-Only uses 'log_mu'
        base_list$log_mu <- log(mu_guess)
      } else {
        # 1-Sex Carcass + Migrant (Regular & Integrated) uses 'log_mu_spawn' + 's'
        base_list$log_mu_spawn  <- log(mu_guess)
        base_list$mu_logit_s    <- 1.5
        base_list$sigma_logit_s <- 0.15
        base_list$z_logit_s     <- rep(0, T_yrs)
      }
      
      base_list
    })
  }
  
  # =========================================================================
  # 2-SEX INITIALIZATION
  # =========================================================================
  Mmf_vec <- if (has_mig) stan_data$Mmf else NULL
  Rmf_vec <- if (has_mig) stan_data$Rmf else NULL
  Mmm_vec <- if (has_mig) stan_data$Mmm else NULL
  Rmm_vec <- if (has_mig) stan_data$Rmm else NULL
  
  mu_f_guess  <- calc_mu_guess(stan_data$Cf, stan_data$Mcf, stan_data$Rcf, Mmf_vec, Rmf_vec)
  mu_m_guess  <- calc_mu_guess(stan_data$Cm, stan_data$Mcm, stan_data$Rcm, Mmm_vec, Rmm_vec)
  
  init_mean_f <- log(mean(mu_f_guess) * 2)
  init_mean_m <- log(mean(mu_m_guess) * 2)
  
  af <- if ("alpha_age_f" %in% names(stan_data)) stan_data$alpha_age_f else alpha_age_f
  am <- if ("alpha_age_m" %in% names(stan_data)) stan_data$alpha_age_m else alpha_age_m
  pf_init <- af / sum(af)
  pm_init <- am / sum(am)
  
  return(function() {
    base_list <- list(
      log_alpha=2.0,
      beta_scaled=0.3,
      sigma_proc_f=0.25,
      sigma_proc_m=0.25,
      phi_female=0.5,
      mu_log_init_f=init_mean_f,
      mu_log_init_m=init_mean_m,
      sigma_log_init=0.5,
      p_age_f=pf_init,
      p_age_m=pm_init
    )
    
    if (!has_mig) {
      # 2-Sex Carcass-Only uses 'log_mu_f' and 'log_mu_m'
      base_list$log_mu_f <- log(mu_f_guess)
      base_list$log_mu_m <- log(mu_m_guess)
    } else {
      # 2-Sex Carcass + Migrant (Regular & Integrated) uses 'log_mu_spawn_*' + 'sf'/'sm'
      base_list$log_mu_spawn_f <- log(mu_f_guess)
      base_list$log_mu_spawn_m <- log(mu_m_guess)
      base_list$mu_logit_sf    <- 1.5
      base_list$sigma_logit_sf <- 0.15
      base_list$z_logit_sf     <- rep(0, T_yrs)
      base_list$mu_logit_sm    <- 1.5
      base_list$sigma_logit_sm <- 0.15
      base_list$z_logit_sm     <- rep(0, T_yrs)
    }
    
    base_list
  })
}

# Example Usage Across All 6 Models

# Automatically creates the right init function for whichever stan_data object you pass in:
fit_1s_carc <- mod_1s_carc$sample(data=data_1sex_carcass, init=make_ckmr_init(data_1sex_carcass), ...)
fit_2s_carc <- mod_2s_carc$sample(data=data_2sex_carcass, init=make_ckmr_init(data_2sex_carcass), ...)
fit_1s_reg  <- mod_1s_mig$sample(data=data_1sex_mig_reg, init=make_ckmr_init(data_1sex_mig_reg), ...)
fit_2s_reg  <- mod_2s_mig$sample(data=data_2sex_mig_reg, init=make_ckmr_init(data_2sex_mig_reg), ...)
fit_1s_int  <- mod_1s_int$sample(data=data_1sex_mig_int, init=make_ckmr_init(data_1sex_mig_int), ...)
fit_2s_int  <- mod_2s_int$sample(data=data_2sex_mig_int, init=make_ckmr_init(data_2sex_mig_int), ...)
