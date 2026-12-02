# 07_causal_sae.R ----------------------------------------------------------
library(dplyr); library(tidyverse); library(sf); library(glmnet)
library(mquantreg); library(CausalSAE); library(grf); library(MASS)

# Parameters
post_date <- as.Date("2022-03-11")      # Gombe landfall: all three floods have occurred
min_n     <- 5                          # min treated AND control hh per district
min_ea    <- 0                          # min treated AND control EAs per district
outcome   <- "log_cons"                 # outcome
treat_def <- "flood_any_all_b20km"    # treatment A
lab <- if (treat_def %in% names(treat_lab)) treat_lab[[treat_def]] else treat_def
ps_lower <- 0.01; ps_upper <- 0.99      # propensity score trimming bounds
standardise <- TRUE                     # standardise predictors (pooled mean/SD)
urban_int <- FALSE                       # add urban x census-covariate interactions
log_skewed <- TRUE                      # log-transform right-skewed covariates 
fit_full <- TRUE                     # fit models on all districts, report eligible only
run_boot <- FALSE        # bootstrap CIs on/off
B        <- 200         # bootstrap replicates

# Directories
res_dir  <- "./Data/Output/csae"
plot_dir <- "./Data/Output/plots/csae"
dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)

# Functions
make_lab <- function(v) {
  storm <- sub("^flood_any_([a-z]+).*", "\\1", v)
  km    <- sub(".*_b([0-9]+)km$", "\\1", v)
  who   <- if (storm == "all") "Any flood" else paste0("Cyclone ", tools::toTitleCase(storm), " flooding")
  if (grepl("_b[0-9]+km$", v)) paste0(who, " within ", km, " km") else paste0(who, " inside the EA")
}
lab <- make_lab(treat_def)

#  Data 
census <- read_rds("./Data/Output/census_analysis.rds")
survey <- read_rds("./Data/Output/survey_analysis.rds") %>%
  filter(int_date > post_date)                      # drop pre-flood interviews
district_lookup <- read_rds("./Data/Output/district_lookup.rds")

# Check exposure
dist_exp <- survey %>% group_by(dist_id) %>%
  summarise(n_hh = n(), n_ea = n_distinct(AES),
            across(c(flood_any_gombe_b1km, flood_any_ana_b1km, flood_any_dumako_b1km),
                   ~ n_distinct(AES[.x == 1]), .names = "ea_{.col}"), .groups = "drop") %>%
  left_join(district_lookup, by = "dist_id") %>% arrange(desc(n_hh))


# For running individual floods - other floods excluded from the control group
storm <- regmatches(treat_def, regexpr("gombe|ana|dumako", treat_def))
if (length(storm) == 1) {
  any_var <- sub(storm, "all", treat_def)            # e.g. flood_any_all_b1km
  drop_other <- function(d) d %>% filter(!(.data[[any_var]] == 1 & .data[[treat_def]] == 0))
  survey <- drop_other(survey)
  census <- drop_other(census)
}

prepare_sample <- function(survey, census, treat_def, min_n, min_ea, fit_full = FALSE) {
  survey <- survey %>% mutate(A = as.integer(.data[[treat_def]]))
  eligible <- survey %>% group_by(dist_id) %>%
    summarise(n_T  = sum(A == 1),             n_C  = sum(A == 0),
              ea_T = n_distinct(AES[A == 1]), ea_C = n_distinct(AES[A == 0]),
              .groups = "drop") %>%
    filter(n_T >= min_n, n_C >= min_n, ea_T >= min_ea, ea_C >= min_ea) %>%
    pull(dist_id)
  fit_d <- if (fit_full) unique(survey$dist_id) else eligible
  s <- survey %>% filter(dist_id %in% fit_d)
  list(sample     = s,
       non_sample = census %>% filter(dist_id %in% fit_d, !AES %in% unique(s$AES)),
       eligible   = eligible)
}

dat <- prepare_sample(survey, census, treat_def, min_n, min_ea, fit_full)
sample_data      <- dat$sample
non_sampled_data <- dat$non_sample
eligible         <- dat$eligible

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

# Log-transform right-skewed, non-negative covariates (same offset in both files)
if (log_skewed) {
  pool <- bind_rows(s_df[cand], as.data.frame(st_drop_geometry(non_sampled_data))[cand])
  log_vars <- intersect(c("tt_health_mean", "bld_cv_area_mean", "bld_mean_area_mean",
                          "bld_mean_length_mean", "bld_total_area_mean", "bld_total_length_mean",
                          "built_surface_mean", "dist_highway_mean", "slope_mean",
                          "nightlights_mean", "bld_count_density"), cand)
  offsets  <- sapply(pool[log_vars], function(x) min(x[x > 0], na.rm = TRUE))
  
  tr <- function(df) { for (v in log_vars) df[[v]] <- log(df[[v]] + offsets[[v]]); df }
  s_df             <- tr(s_df)
  sample_data      <- tr(as.data.frame(st_drop_geometry(sample_data)))
  non_sampled_data <- tr(as.data.frame(st_drop_geometry(non_sampled_data)))
                                 # which ones got logged
}

# LASSO 1: outcome regression (survey) 
# Urban x census-covariate interactions (2018 spec)
if (urban_int) {
  add_urban_int <- function(df, vars) {
    for (v in vars) df[[paste0("urb_x_", v)]] <- df$urban * df[[v]]
    df
  }
  int_vars <- grep("_ea$", cand, value = TRUE)
  s_df             <- add_urban_int(s_df, int_vars)
  sample_data      <- add_urban_int(as.data.frame(st_drop_geometry(sample_data)), int_vars)
  non_sampled_data <- add_urban_int(as.data.frame(st_drop_geometry(non_sampled_data)), int_vars)
  cand <- union(cand, c("urban", paste0("urb_x_", int_vars)))
}

lasso_y_df <- s_df %>% dplyr::select(all_of(c(outcome, cand))) %>% na.omit()

# Set seed for reproducibility
set.seed(123)

# Add province fixed-effect - force LASSO to include it 
P <- model.matrix(~ factor(prov_id), s_df)[, -1]                 # province dummies
X <- cbind(as.matrix(lasso_y_df[cand]), P[rownames(lasso_y_df), ])
pf <- c(rep(1, length(cand)), rep(0, ncol(P)))                    # 0 = always kept

# Letting glmnet select its own optimal lambda
lasso_y_cv <- cv.glmnet(X, lasso_y_df[[outcome]], alpha = 1, standardize = TRUE,
                        penalty.factor = pf, nfolds = 10)        # or foldid = fold_ea

# Check MSE reduction by number of additional covariates 
plot(lasso_y_cv)
c(min = lasso_y_cv$lambda.min, `1se` = lasso_y_cv$lambda.1se)
lambda_y <- lasso_y_cv$lambda.1se                    # select lambda

y_predictors <- coef(lasso_y_cv, s = lambda_y) %>% as.matrix() %>% as.data.frame() %>%
  rename(coef = 1) %>% mutate(var = rownames(.)) %>%
  filter(coef != 0, var != "(Intercept)") %>% pull(var)

y_predictors

# Check the sign and coefficient of predictors 
X_sd <- sapply(lasso_y_df[cand], sd)

y_coefs <- coef(lasso_y_cv, s = lambda_y) %>% as.matrix() %>% as.data.frame() %>%
  rename(coef = 1) %>% mutate(var = rownames(.)) %>%
  filter(coef != 0, var != "(Intercept)") %>%
  mutate(coef_sd = coef * X_sd[var],                 # effect of +1 SD on log_cons
         sign = if_else(coef > 0, "+", "-")) %>%
  arrange(desc(abs(coef_sd)))
y_coefs

ggplot(y_coefs, aes(coef_sd, reorder(var, coef_sd), fill = coef_sd > 0)) +
  geom_col(show.legend = FALSE) +
  scale_fill_manual(values = c("#D55E00", "#0072B2")) +
  labs(x = "Change in log consumption per 1 SD", y = NULL,
       title = "LASSO outcome model: selected predictors") +
  theme_minimal(base_size = 11)

lasso_metrics <- function(cv_fit, X, y, ea, s = "lambda.1se", label = "") {
  i     <- which(cv_fit$lambda == cv_fit[[s]])
  y_hat <- as.numeric(predict(cv_fit, newx = X, s = s))
  ea_df <- tibble(ea, y, y_hat) %>% group_by(ea) %>%
    summarise(y = mean(y), y_hat = mean(y_hat), .groups = "drop")
  
  tibble(
    spec        = label,
    lambda      = cv_fit[[s]],
    n_vars      = cv_fit$nzero[i],
    cv_mse      = cv_fit$cvm[i],
    cv_mse_se   = cv_fit$cvsd[i],
    cv_r2       = 1 - cv_fit$cvm[i] / var(y),          # out-of-sample, the one to report
    in_r2       = 1 - mean((y - y_hat)^2) / var(y),    # in-sample, always higher
    ea_r2       = cor(ea_df$y, ea_df$y_hat)^2          # EA-level fit of mean log_cons
  )
}

ea_id <- s_df$AES[as.integer(rownames(lasso_y_df))]
lasso_metrics(lasso_y_cv, X, lasso_y_df[[outcome]], ea_id, label = "urban_int + logs")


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
  "wall_modern_ea", "light_elec_ea", "water_piped_ea", "hhSize_ea", "FemaleLead_ea",
  "urban"
)

lasso_ps_df <- non_sampled_data %>%
  distinct(AES, .keep_all = TRUE) %>%                       # one row per EA
  dplyr::select(all_of(c(treat_def, ps_cand, "prov_id"))) %>% na.omit()

P_ps  <- model.matrix(~ factor(prov_id), lasso_ps_df)[, -1]
X_ps  <- cbind(as.matrix(lasso_ps_df[ps_cand]), P_ps)
pf_ps <- c(rep(1, length(ps_cand)), rep(0, ncol(P_ps)))

set.seed(123)
lasso_ps_cv <- cv.glmnet(X_ps, lasso_ps_df[[treat_def]], family = "binomial",
                         alpha = 1, standardize = TRUE, penalty.factor = pf_ps, nfolds = 10)
plot(lasso_ps_cv)
lambda_ps <- lasso_ps_cv$lambda.1se

ps_predictors <- coef(lasso_ps_cv, s = lambda_ps) %>% as.matrix() %>% as.data.frame() %>%
  rename(coef = 1) %>% mutate(var = rownames(.)) %>%
  filter(coef != 0, var != "(Intercept)", !grepl("prov_id", var)) %>% pull(var)

ps_predictors

ps_metrics <- function(cv_fit, X, a, s = "lambda.1se", label = "") {
  i    <- which(cv_fit$lambda == cv_fit[[s]])
  e    <- as.numeric(predict(cv_fit, newx = X, s = s, type = "response"))
  null <- -2 * sum(a * log(mean(a)) + (1 - a) * log(1 - mean(a))) / length(a)
  auc  <- { r <- rank(e); (sum(r[a == 1]) - sum(a) * (sum(a) + 1) / 2) / (sum(a) * sum(1 - a)) }
  tibble(spec = label, lambda = cv_fit[[s]], n_vars = cv_fit$nzero[i],
         n_EA = length(a), share_treated = mean(a),
         cv_dev = cv_fit$cvm[i], cv_dev_se = cv_fit$cvsd[i],
         cv_pseudo_r2 = 1 - cv_fit$cvm[i] / null,       # out-of-sample
         auc = auc,                                     # in-sample discrimination
         share_trimmed = mean(e < ps_lower | e > ps_upper))
}

a_ps <- lasso_ps_df[[treat_def]]
ps_m <- ps_metrics(lasso_ps_cv, X_ps, a_ps, label = treat_def)
ps_m


# Coefficients: change in log-odds of flooding per 1 SD
ps_sd <- apply(X_ps, 2, sd)
ps_coefs <- coef(lasso_ps_cv, s = lambda_ps) %>% as.matrix() %>% as.data.frame() %>%
  rename(coef = 1) %>% mutate(var = rownames(.)) %>%
  filter(coef != 0, var != "(Intercept)") %>%
  mutate(coef_sd = coef * ps_sd[var], sign = if_else(coef > 0, "+", "-")) %>%
  arrange(desc(abs(coef_sd)))

ps_coef_plot <- ggplot(ps_coefs, aes(coef_sd, reorder(var, coef_sd), fill = coef_sd > 0)) +
  geom_col(show.legend = FALSE) +
  scale_fill_manual(values = c("#D55E00", "#0072B2")) +
  labs(x = "Change in log-odds of flood exposure per 1 SD", y = NULL,
       title = "Propensity LASSO: selected predictors") +
  theme_minimal(base_size = 11)
ps_coef_plot

# Estimation data 
y_predictors  <- y_predictors[!grepl("prov_id", y_predictors)]
ps_predictors <- ps_predictors[!grepl("prov_id", ps_predictors)]
predictors    <- union(y_predictors, ps_predictors)

sample_data_est <- sample_data %>% st_drop_geometry() %>% as.data.frame() %>%
  dplyr::select(all_of(predictors), AES, dist_id, prov_id, all_of(treat_def), all_of(outcome)) %>%
  rename(group = dist_id, prov = prov_id, A = all_of(treat_def), y = all_of(outcome))

non_sampled_data_est <- non_sampled_data %>% st_drop_geometry() %>% as.data.frame() %>%
  dplyr::select(all_of(predictors), dist_id, prov_id, all_of(treat_def)) %>%
  rename(group = dist_id, prov = prov_id, A = all_of(treat_def)) %>%
  mutate(A = as.integer(A), y = NA_real_)

# Standardise predictors using pooled (sample + census) mean and SD
if (standardise) {
  pooled <- bind_rows(sample_data_est[predictors], non_sampled_data_est[predictors])
  mu  <- colMeans(pooled, na.rm = TRUE)
  sdv <- sapply(pooled, sd, na.rm = TRUE)
  sample_data_est[predictors]      <- scale(sample_data_est[predictors],      center = mu, scale = sdv)
  non_sampled_data_est[predictors] <- scale(non_sampled_data_est[predictors], center = mu, scale = sdv)
}

# Naive IPW (sample-only propensity score) 
ipw_df <- sample_data_est %>%
  mutate(weight_hh = sample_data$weight_hh)          # same row order as sample_data

obj_p_score_EBLUP <- list(data_p_score = ipw_df)
class(obj_p_score_EBLUP) <- "EBLUP"

# Include province 
form <- as.formula(paste("A ~", paste(c(ps_predictors, "factor(prov)", "(1|group)"), collapse = " + ")))
ipw_df$ps_hat_EBLUP <- p_score(obj_p_score = obj_p_score_EBLUP, model_formula = form)

# Trim propensity scores 
ipw_df$ps_hat_EBLUP <- pmin(pmax(ipw_df$ps_hat_EBLUP, ps_lower), ps_upper)
mean(ipw_df$ps_hat_EBLUP %in% c(ps_lower, ps_upper))   # share of scores trimmed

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

district_ate <- district_ate %>% filter(group %in% eligible)           # after naive IPW

# Naive plot
ipw_plot_data <- district_ate %>%
  dplyr::select(group, IPW_ATE, WIPW_ATE) %>%
  pivot_longer(-group, names_to = "Method", values_to = "ATE") %>%
  mutate(Method = recode(Method, IPW_ATE = "Naive IPW", WIPW_ATE = "Survey-weighted naive IPW")) %>%
  left_join(district_lookup, by = c("group" = "dist_id")) %>%
  mutate(dist_name = reorder(dist_name, ATE * (Method == "Survey-weighted naive IPW"), sum))

naive_plot <- ggplot(ipw_plot_data, aes(x = ATE, y = dist_name, colour = Method, shape = Method)) +
  geom_vline(xintercept = 0, colour = "grey40", linewidth = 0.4) +
  geom_point(position = position_dodge(width = 0.6), size = 2.2) +
  scale_colour_manual(values = c("#D55E00", "#0072B2")) +
  scale_shape_manual(values = c(16, 17)) +
  labs(x = "Estimated effect on log consumption", y = NULL, colour = NULL, shape = NULL,
       title = "Naive IPW estimates by district",
       subtitle = paste0("Treatment: ", lab, ". Sample-only propensity score, trimmed to [",
                         ps_lower, ", ", ps_upper, "].")) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.major.y = element_line(colour = "grey92"),
        panel.grid.minor   = element_blank(),
        legend.position    = "top",
        plot.title         = element_text(face = "bold"),
        plot.subtitle      = element_text(colour = "grey30"),
        axis.text.y        = element_text(size = 8))

ggsave(file.path(plot_dir, paste0("naive_ATE_", treat_def, ".png")),
       naive_plot, width = 7, height = 9, dpi = 300)


#### MANUAL CODE FROM KASIA ####
csae_estimators <- function(data_sample, data_out_of_sample, xvars,
                            y = "y", A = "A", group = "group",
                            ps_lower = 0.01, ps_upper = 0.99) {
  
  # Collapse census: identical X and A within an EA, so one row per profile, weight = n households
  oos <- data_out_of_sample %>%
    dplyr::select(all_of(c(group, A, setdiff(all.vars(reformulate(xvars)), c(A, group))))) %>%
    count(across(everything()), name = ".w") %>%
    mutate(.S = 0, !!y := NA_real_)
  smp <- data_sample %>% mutate(.S = 1, .w = 1)
  pop <- bind_rows(smp, oos)
  pop <- pop[complete.cases(pop[, c(group, A, setdiff(all.vars(reformulate(xvars)), c(A, group)))]), ]
  
  # 1. Outcome model: sample only
  f_y   <- reformulate(paste0(A, " * (", paste(xvars, collapse = " + "), ")"), response = y)
  fit_y <- lm(f_y, data = smp)
  pop$muA_n <- predict(fit_y, newdata = pop)
  pop$mu1_n <- predict(fit_y, newdata = mutate(pop, !!A := 1))
  pop$mu0_n <- predict(fit_y, newdata = mutate(pop, !!A := 0))
  pop$Ytilde <- ifelse(pop$.S == 1, pop[[y]], pop$muA_n)
  
  # 2. Propensity score: whole population, household-weighted
  fit_e <- glm(reformulate(xvars, response = A), data = pop, weights = .w, family = binomial())
  pop$e1_N <- pmin(pmax(predict(fit_e, newdata = pop, type = "response"), ps_lower), ps_upper)
  pop$e0_N <- 1 - pop$e1_N
  
  # 3. Estimators per area (weighted by households)
  result <- pop %>% group_by(.data[[group]]) %>%
    summarise(
      N_j  = sum(.w),
      share_trimmed = weighted.mean(e1_N %in% c(ps_lower, ps_upper), .w),
      OR   = weighted.mean(mu1_n - mu0_n, .w),
      IPW  = sum(.w * .data[[A]] * Ytilde / e1_N) / N_j -
        sum(.w * (1 - .data[[A]]) * Ytilde / e0_N) / N_j,
      NIPW = sum(.w * .data[[A]] * Ytilde / e1_N) / sum(.w * .data[[A]] / e1_N) -
        sum(.w * (1 - .data[[A]]) * Ytilde / e0_N) / sum(.w * (1 - .data[[A]]) / e0_N),
      AIPW = sum(.w * (.data[[A]] / e1_N * (Ytilde - mu1_n) + mu1_n)) / N_j -
        sum(.w * ((1 - .data[[A]]) / e0_N * (Ytilde - mu0_n) + mu0_n)) / N_j,
      .groups = "drop")
  
  list(estimates = result, population_data = pop, outcome_model = fit_y, propensity_model = fit_e)
}

test_model <- csae_estimators(sample_data_est, non_sampled_data_est,
                              xvars = c(predictors, "factor(prov)"),
                              ps_lower = ps_lower, ps_upper = ps_upper)
test_result <- test_model$estimates %>% filter(group %in% eligible)
p_model     <- test_model$propensity_model

# Save manual result
write_csv(test_result %>% dplyr::select(group, N_j, share_trimmed, OR, NIPW, AIPW),
          file.path(res_dir, paste0("csae_manual_", treat_def, ".csv")))

# ---- Bootstrap CIs (optional) ----
ci <- NULL
if (run_boot) {
  set.seed(2022)
  ea_tab <- sample_data_est %>% distinct(group, AES, A)
  boot <- purrr::map_dfr(1:B, function(b) {
    draw <- ea_tab %>% group_by(group, A) %>%
      slice_sample(prop = 1, replace = TRUE) %>% ungroup() %>% dplyr::select(group, AES)
    s_b <- inner_join(draw, sample_data_est, by = c("group", "AES"), relationship = "many-to-many")
    tryCatch(
      csae_estimators(s_b, non_sampled_data_est, xvars = c(predictors, "factor(prov)"),
                      ps_lower = ps_lower, ps_upper = ps_upper)$estimates %>% mutate(b = b),
      error = function(e) NULL)
  })
  ci <- boot %>% filter(group %in% eligible) %>%
    pivot_longer(c(OR, NIPW, AIPW), names_to = "Method", values_to = "est") %>%
    group_by(group, Method) %>%
    summarise(se = sd(est, na.rm = TRUE),
              lo = quantile(est, 0.025, na.rm = TRUE),
              hi = quantile(est, 0.975, na.rm = TRUE),
              n_ok = sum(!is.na(est)), .groups = "drop")
  write_csv(ci, file.path(res_dir, paste0("csae_boot_ci_", treat_def, ".csv")))
}

# ---- Plot: manual CSAE estimators (publication style) ----
plot_data <- test_result %>%
  pivot_longer(c(OR, NIPW, AIPW), names_to = "Method", values_to = "Estimate") %>%
  { if (!is.null(ci)) left_join(., ci, by = c("group", "Method")) else . } %>%
  mutate(Method = factor(Method, levels = c("OR", "NIPW", "AIPW"),
                         labels = c("CSAE-OR", "CSAE-NIPW", "CSAE-AIPW"))) %>%
  left_join(district_lookup, by = c("group" = "dist_id")) %>%
  mutate(dist_name = reorder(dist_name, Estimate * (Method == "CSAE-OR"), sum))

p <- ggplot(plot_data, aes(x = Estimate, y = dist_name, colour = Method, shape = Method)) +
  geom_vline(xintercept = 0, colour = "grey40", linewidth = 0.4) +
  { if (!is.null(ci)) geom_linerange(aes(xmin = lo, xmax = hi),
                                     position = position_dodge(width = 0.6), linewidth = 0.4) } +
  geom_point(position = position_dodge(width = 0.6), size = 2.2) +
  scale_colour_manual(values = c("#0072B2", "#E69F00", "#009E73")) +   # Okabe-Ito
  scale_shape_manual(values = c(16, 17, 15)) +
  labs(x = "Estimated effect on log consumption", y = "District",
       colour = NULL, shape = NULL,
       title = "District-level effect of the 2022 floods on consumption",
       subtitle = paste0("Treatment: ", lab, ". Districts sorted by CSAE-OR estimate.")) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.major.y = element_line(colour = "grey92"),
        panel.grid.minor   = element_blank(),
        legend.position    = "top",
        plot.title         = element_text(face = "bold"),
        plot.subtitle      = element_text(colour = "grey30"),
        axis.text.y        = element_text(size = 8))

ggsave(file.path(plot_dir, paste0("ATE_comparison_manual_", treat_def, ".png")),
       p, width = 7, height = 9, dpi = 300)
p


# ---- CausalSAE package estimators ----
# x_y  <- paste(y_predictors,  collapse = " + ")   # outcome / imputation models
# x_ps <- paste(ps_predictors, collapse = " + ")   # propensity score model
# 
# form_OR_eblup <- as.formula(paste("y ~", x_y, "+ (1|group)"))
# form_impute_y <- as.formula(paste("y ~", x_y, "+ (1 + A||group)"))
# form_p_score  <- as.formula(paste("A ~", x_ps, "+ (1|group)"))
# form_OR_rf    <- as.formula(paste("y ~", x_y, "+ (1 + A||group)"))
# 
# # OR (EBLUP)
# hte_OR <- hte(type_hte = "OR", sample_data_est, non_sampled_data_est,
#               params_OR = list(model_formula = form_OR_eblup,
#                                method = "EBLUP", type_model = "gaussian"))
# 
# # NIPW
# hte_NIPW <- hte(type_hte = "NIPW", sample_data_est, non_sampled_data_est,
#                 params_impute_y = list(model_formula = form_impute_y,
#                                        method = "EBLUP", type_model = "gaussian"),
#                 params_p_score  = list(model_formula = form_p_score, method = "EBLUP"))
# 
# # AIPW (RF outcome model)
# hte_AIPW <- hte(type_hte = "AIPW", sample_data_est, non_sampled_data_est,
#                 params_impute_y = list(model_formula = form_impute_y,
#                                        method = "EBLUP", type_model = "gaussian"),
#                 params_p_score  = list(model_formula = form_p_score, method = "EBLUP"),
#                 params_OR       = list(model_formula = form_OR_rf, method = "RF",
#                                        tune_RF = FALSE, clust_RF = FALSE,
#                                        type_model = "continuous"))
# 
# hte_OR   <- hte_OR   %>% filter(group_name %in% eligible)              # after hte() calls
# hte_NIPW <- hte_NIPW %>% filter(group_name %in% eligible)
# hte_AIPW <- hte_AIPW %>% filter(group_name %in% eligible)
# 
# # ---- Save (file names carry the treatment definition) ----
# for (nm in c("OR", "NIPW", "AIPW"))
#   write_csv(get(paste0("hte_", nm)), file.path(res_dir, paste0("hte_", nm, "_", treat_def, ".csv")))