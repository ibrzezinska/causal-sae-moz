# 07_causal_sae.R ----------------------------------------------------------
library(dplyr); library(tidyverse); library(sf); library(glmnet)
library(mquantreg); library(CausalSAE); library(grf); library(MASS)

# Parameters
post_date <- as.Date("2022-03-11")   # Gombe landfall: all three floods have occurred
min_n     <- 5                       # min treated AND control hh per district
min_ea    <- 1                       # min treated AND control EAs per district
outcome   <- "log_cons"              # outcome
treat_def <- "flood_any_all_b5km"    # treatment A

#  Data 
census <- read_rds("./Data/Output/census_analysis.rds")
survey <- read_rds("./Data/Output/survey_analysis.rds") %>%
  filter(int_date > post_date)                      # drop pre-flood interviews

prepare_sample <- function(survey, census, treat_def, min_n, min_ea) {
  survey <- survey %>% mutate(A = as.integer(.data[[treat_def]]))
  eligible <- survey %>% group_by(dist_id) %>%
    summarise(n_T  = sum(A == 1),             n_C  = sum(A == 0),
              ea_T = n_distinct(AES[A == 1]), ea_C = n_distinct(AES[A == 0]),
              .groups = "drop") %>%
    filter(n_T >= min_n, n_C >= min_n, ea_T >= min_ea, ea_C >= min_ea) %>%
    pull(dist_id)
  s <- survey %>% filter(dist_id %in% eligible)
  list(sample     = s,
       non_sample = census %>% filter(dist_id %in% eligible, !AES %in% unique(s$AES)),
       eligible   = eligible)
}

dat <- prepare_sample(survey, census, treat_def, min_n, min_ea)
sample_data      <- dat$sample
non_sampled_data <- dat$non_sample

# Covariate selection (LASSO): geo + census covariates 
census_vars <- grep("_ea$", names(sample_data), value = TRUE)

# Geospatial covariates - exclude population
geo_vars <- grep("_mean$|_sum$|_density$", names(sample_data), value = TRUE)
geo_vars <- setdiff(geo_vars, c("pop_sum", "pop_density", "bld_count_sum"))
geo_vars

# Candidates: present in BOTH files and numeric
s_df <- sample_data %>% st_drop_geometry() %>% as.data.frame()
cand <- Reduce(intersect, list(c(geo_vars, census_vars), names(s_df), names(non_sampled_data)))
cand <- cand[vapply(s_df[cand], is.numeric, logical(1))]
length(cand); setdiff(c(geo_vars, census_vars), cand)

# LASSO 1: outcome regression (survey) 
lasso_y_df <- s_df %>% dplyr::select(all_of(c(outcome, cand))) %>% na.omit()

set.seed(123)
lasso_y_cv <- cv.glmnet(as.matrix(lasso_y_df[cand]), lasso_y_df[[outcome]],
                        alpha = 1, lambda = 10 ^ seq(-3, 5, length.out = 100),
                        standardize = TRUE, nfolds = 10)
plot(lasso_y_cv)
c(min = lasso_y_cv$lambda.min, `1se` = lasso_y_cv$lambda.1se)
lambda_y <- 0.03                     # or lasso_y_cv$lambda.1se

y_predictors <- coef(lasso_y_cv, s = lambda_y) %>% as.matrix() %>% as.data.frame() %>%
  rename(coef = 1) %>% mutate(var = rownames(.)) %>%
  filter(coef != 0, var != "(Intercept)") %>% pull(var)

y_predictors

# LASSO 2: propensity score (census, logistic) 
ps_cand <- c(
  # terrain & hydrology
  "elevation_mean", "slope_mean", "dist_water_mean", "dist_flooded_forest_mean",
  # land use & remoteness
  "dist_cropland_mean", "dist_urban_mean", "dist_highway_mean", "tt_health_mean",
  # settlement
  "built_surface_mean", "bld_density_mean", "bld_count_density", "bld_mean_area_mean",
  # pre-flood welfare (census 2017)
  "mean_educat10_ea", "avgLiterature_ea", "floor_finished_ea", "roof_modern_ea",
  "wall_modern_ea", "light_elec_ea", "water_piped_ea", "hhSize_ea", "FemaleLead_ea"
)

lasso_ps_df <- non_sampled_data %>% st_drop_geometry() %>% as.data.frame() %>%
  dplyr::select(all_of(c(treat_def, ps_cand))) %>% na.omit()

set.seed(123)
lasso_ps_cv <- cv.glmnet(as.matrix(lasso_ps_df[ps_cand]), lasso_ps_df[[treat_def]],
                         family = "binomial", alpha = 1, standardize = TRUE, nfolds = 10)
plot(lasso_ps_cv)
lambda_ps <- lasso_ps_cv$lambda.1se

ps_predictors <- coef(lasso_ps_cv, s = lambda_ps) %>% as.matrix() %>% as.data.frame() %>%
  rename(coef = 1) %>% mutate(var = rownames(.)) %>%
  filter(coef != 0, var != "(Intercept)") %>% pull(var)

ps_predictors

predictors <- union(y_predictors, ps_predictors)

# Estimation data (same structure as before) 
sample_data_est <- sample_data %>% st_drop_geometry() %>% as.data.frame() %>%
  dplyr::select(all_of(predictors), dist_id, all_of(treat_def), all_of(outcome)) %>%
  rename(group = dist_id, A = all_of(treat_def), y = all_of(outcome))

non_sampled_data_est <- non_sampled_data %>% st_drop_geometry() %>% as.data.frame() %>%
  dplyr::select(all_of(predictors), dist_id, all_of(treat_def)) %>%
  rename(group = dist_id, A = all_of(treat_def)) %>%
  mutate(A = as.integer(A), y = NA_real_)
sample_data_est$A <- as.integer(sample_data_est$A)


# Naive IPW (sample-only propensity score) 
ipw_df <- sample_data_est %>%
  mutate(weight_hh = sample_data$weight_hh)          # same row order as sample_data

obj_p_score_EBLUP <- list(data_p_score = ipw_df)
class(obj_p_score_EBLUP) <- "EBLUP"

form <- as.formula(paste("A ~", paste(c(ps_predictors, "(1|group)"), collapse = " + ")))

ipw_df$ps_hat_EBLUP <- p_score(obj_p_score = obj_p_score_EBLUP, model_formula = form)

# treatment: (consumption x treatment ) / propensity score - mean of the district
# control: consumption x (1 - treatment) / 1 - propensity - mean of the districts 
# T - C for all districts 

district_ate <- ipw_df %>%
  group_by(group) %>%
  summarise(
    # IPW estimator
    T_mean_ipw = mean((y * A) / ps_hat_EBLUP, na.rm = TRUE),
    C_mean_ipw = mean((y * (1 - A)) / (1 - ps_hat_EBLUP), na.rm = TRUE),
    IPW_ATE    = T_mean_ipw - C_mean_ipw,
    
    # Survey-weighted IPW estimator
    T_mean_wipw = sum(weight_hh * y * A / ps_hat_EBLUP, na.rm = TRUE) /
      sum(weight_hh * A / ps_hat_EBLUP, na.rm = TRUE),
    C_mean_wipw = sum(weight_hh * y * (1 - A) / (1 - ps_hat_EBLUP), na.rm = TRUE) /
      sum(weight_hh * (1 - A) / (1 - ps_hat_EBLUP), na.rm = TRUE),
    WIPW_ATE    = T_mean_wipw - C_mean_wipw,
    .groups = "drop"
  )

ipw_plot_data <- district_ate %>%
  dplyr::select(group, IPW_ATE, WIPW_ATE) %>%
  pivot_longer(-group, names_to = "Method", values_to = "ATE") %>%
  mutate(Method = recode(Method, IPW_ATE = "Naive IPW",
                         WIPW_ATE = "Survey-weighted naive IPW"))

# Map the naive IPW estimator
naive_plot <- ggplot(ipw_plot_data, aes(x = group, y = ATE, colour = Method)) +
  geom_point(position = position_dodge(width = 0.4), size = 3) +
  geom_hline(yintercept = 0, linetype = "dotted", colour = "black") +
  labs(x = "District", y = "ATE", colour = "Method",
       title = paste("Naive IPW:", treat_def)) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

dir.create("./Data/Output/plots/csae", showWarnings = FALSE, recursive = TRUE)
ggsave(file.path("./Data/Output/plots/csae", paste0("naive_ATE_", treat_def, ".png")),
       naive_plot, width = 9, height = 5)


## Try to recreate the exact data structure as in example 
## and run functions from the CausalSAE package

# non_sampled_data
# sample_data

# A - treatment variable
# y - outcome 

# Keep only common variables and transform to data frame (not spatial) +
# rename all columns 

# ---- CausalSAE package estimators ----
x_y  <- paste(y_predictors,  collapse = " + ")   # outcome / imputation models
x_ps <- paste(ps_predictors, collapse = " + ")   # propensity score model

form_OR_eblup <- as.formula(paste("y ~", x_y, "+ (1|group)"))
form_impute_y <- as.formula(paste("y ~", x_y, "+ (1 + A||group)"))
form_p_score  <- as.formula(paste("A ~", x_ps, "+ (1|group)"))
form_OR_rf    <- as.formula(paste("y ~", x_y, "+ (1 + A||group)"))

# OR (EBLUP)
hte_OR <- hte(type_hte = "OR", sample_data_est, non_sampled_data_est,
              params_OR = list(model_formula = form_OR_eblup,
                               method = "EBLUP", type_model = "gaussian"))

# NIPW
hte_NIPW <- hte(type_hte = "NIPW", sample_data_est, non_sampled_data_est,
                params_impute_y = list(model_formula = form_impute_y,
                                       method = "EBLUP", type_model = "gaussian"),
                params_p_score  = list(model_formula = form_p_score, method = "EBLUP"))

# AIPW (RF outcome model)
hte_AIPW <- hte(type_hte = "AIPW", sample_data_est, non_sampled_data_est,
                params_impute_y = list(model_formula = form_impute_y,
                                       method = "EBLUP", type_model = "gaussian"),
                params_p_score  = list(model_formula = form_p_score, method = "EBLUP"),
                params_OR       = list(model_formula = form_OR_rf, method = "RF",
                                       tune_RF = FALSE, clust_RF = FALSE,
                                       type_model = "continuous"))

# ---- Save (file names carry the treatment definition) ----
res_dir <- "./Data/Output/csae"
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)
for (nm in c("OR", "NIPW", "AIPW"))
  write_csv(get(paste0("hte_", nm)), file.path(res_dir, paste0("hte_", nm, "_", treat_def, ".csv")))

#### MANUAL CODE FROM KASIA ####


csae_estimators <- function(data_sample, data_out_of_sample,
                            y = "y",
                            A = "corp",
                            group = "group") {
  
  # Covariates X
  #xvars <- c(
  #  "mean.buildings_count_BCB_gl_100m_v1_1",
  #  "mean.MOZ_level0_100m_2015_2030",
  #  "mean.highway_dist_osm_2023_100m_v1",
  #  "mean.ppt_2022_yravg_tc_100m_v1",
  #  "mean.tavg_2022_tlst_100m_v1",
  #  "mean.viirs_nvf_2022_100m_v1"
  #)
  
  xvars <- lasso_predictors
  
  # Mark sampled / nonsampled observations
  data_sample$.S <- 1
  data_out_of_sample$.S <- 0
  
  # Entire population N
  pop <- bind_rows(data_sample, data_out_of_sample)
  
  # ----------------------------------------------------------
  # 1. Outcome nuisance model: mu_n(X,A)
  #    Estimated ONLY in sampled data (n)
  # ----------------------------------------------------------
  
  # Allows treatment effect to vary with X
  f_y <- reformulate(
    paste0(A, " * (", paste(xvars, collapse = " + "), ")"),
    response = y
  )
  
  fit_y <- lm(f_y, data = data_sample)
  
  # mu_n(X,A): prediction under observed treatment
  pop$muA_n <- predict(fit_y, newdata = pop)
  
  # mu_1,n(X)
  dat1 <- pop
  dat1[[A]] <- 1
  pop$mu1_n <- predict(fit_y, newdata = dat1)
  
  # mu_0,n(X)
  dat0 <- pop
  dat0[[A]] <- 0
  pop$mu0_n <- predict(fit_y, newdata = dat0)
  
  # Y-tilde:
  # observed Y for sampled units;
  # imputed Y for nonsampled units
  pop$Ytilde <- ifelse(
    pop$.S == 1,
    pop[[y]],
    pop$muA_n
  )
  
  # ----------------------------------------------------------
  # 2. Propensity score: e_a,N(X)
  #    Estimated using ENTIRE population N
  # ----------------------------------------------------------
  
  f_e <- reformulate(xvars, response = A)
  
  fit_e <- glm(
    f_e,
    data = pop,
    family = binomial()
  )
  
  pop$e1_N <- predict(fit_e, newdata = pop, type = "response")
  pop$e0_N <- 1 - pop$e1_N
  
  # Trim propensity scores to [0.01, 0.99]
  pop$e1_N <- pmin(pmax(pop$e1_N, 0.02), 0.98)
  
  # Recompute complement after trimming
  pop$e0_N <- 1 - pop$e1_N
  
  # ----------------------------------------------------------
  # 3. CSAE estimators within each area/group j
  # ----------------------------------------------------------
  
  result <- pop %>%
    group_by(.data[[group]]) %>%
    summarise(
      
      N_j = n(),
      
      # ---------------------------------
      # CSAE-OR
      # P_Nj[mu_1,n - mu_0,n]
      # ---------------------------------
      OR = mean(mu1_n - mu0_n, na.rm = TRUE),
      
      # ---------------------------------
      # CSAE-IPW
      # ---------------------------------
      IPW =
        mean(.data[[A]] * Ytilde / e1_N, na.rm = TRUE) -
        mean((1 - .data[[A]]) * Ytilde / e0_N, na.rm = TRUE),
      
      # ---------------------------------
      # CSAE-NIPW
      # normalized / Hájek IPW
      # ---------------------------------
      NIPW =
        sum(.data[[A]] * Ytilde / e1_N, na.rm = TRUE) /
        sum(.data[[A]] / e1_N, na.rm = TRUE) -
        sum((1 - .data[[A]]) * Ytilde / e0_N, na.rm = TRUE) /
        sum((1 - .data[[A]]) / e0_N, na.rm = TRUE),
      
      # ---------------------------------
      # CSAE-AIPW
      # ---------------------------------
      AIPW =
        mean(
          .data[[A]] / e1_N * (Ytilde - mu1_n) + mu1_n,
          na.rm = TRUE
        ) -
        mean(
          (1 - .data[[A]]) / e0_N * (Ytilde - mu0_n) + mu0_n,
          na.rm = TRUE
        ),
      
      .groups = "drop"
    )
  
  return(list(
    estimates = result,
    population_data = pop,
    outcome_model = fit_y,
    propensity_model = fit_e
  ))
}

test_model <- csae_estimators(data_sample = sample_data_est,
                data_out_of_sample = non_sampled_data_est,
                A = "A")

test_result <- test_model$estimates

p_model <- test_model$propensity_model


## Plot results
# library(dplyr)
# library(ggplot2)
# 
# plot_data <- bind_rows(
#   `CSAE-OR`   = hte_OR_ida,
#   `CSAE-NIPW` = hte_NIPW_ida,
#   `CSAE-AIPW` = hte_AIPW_ida,
#   .id = "Method"
# ) %>%
#   group_by(Method) %>%
#   mutate(estimate = row_number()) %>%
#   ungroup()
# 
# # Remove outliers
# plot_data <- plot_data %>%
#   filter(tau > -2)
# 
# p <- ggplot(plot_data,
#        aes(x = estimate, y = tau, colour = Method)) +
#   geom_point(
#     position = position_dodge(width = 0.25),
#     size = 3
#   ) +
#   scale_x_continuous(
#     breaks = 1:n_distinct(plot_data$estimate),
#     labels = 1:n_distinct(plot_data$estimate)
#   ) +
#   geom_hline(
#     yintercept = 0,
#     linetype = "dotted",
#     colour = "black"
#   ) +
#   labs(
#     x = NULL,
#     y = "ATE",
#     colour = "Method"
#   ) +
#   theme_classic() +
#   theme(
#     legend.position = "right",
#     axis.text.x = element_text(size = 11),
#     axis.text.y = element_text(size = 11)
#   )
# 
# ggsave(p, 
#        filename = "./plots/causal_ATE_plot_package.png")
# 
# 
# library(tidyverse)

## MAP THE MANUAL CODE VERSION 

# Convert to long format
plot_data <- test_result %>%
  pivot_longer(
    cols = c(OR, NIPW, AIPW), # IPW, OR, NIPW, AIPW
    names_to = "Method",
    values_to = "Estimate"
  ) %>%
  mutate(
    group = factor(group, levels = unique(group))
  )# %>%
#filter(!(Method == "IPW" & Estimate < -15)) %>%
#filter(!(Method == "NIPW" & Estimate < -1)) %>%
#filter(!(Method == "OR" & Estimate < -1)) %>%
#filter(!(Method == "AIPW" & Estimate < -1))


# Plot
p <- ggplot(
  plot_data,
  aes(x = group, y = Estimate, colour = Method)
) +
  geom_point(
    position = position_dodge(width = 0.5),
    size = 3
  ) +
  geom_hline(
    yintercept = 0,
    linetype = "dotted",
    colour = "black"
  ) +
  labs(
    x = "Area",
    y = "ATE",
    colour = "Method"
  ) +
  theme_classic() +
  theme(
    legend.position = "right",
    axis.text.x = element_text(
      size = 11,
      angle = 45,
      hjust = 1
    ),
    axis.text.y = element_text(size = 11)
  )

ggsave(
  filename = "./plots/ATE_comparison_plot.png",
  plot = p,
  width = 8,
  height = 5
)

p

