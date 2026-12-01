# 06_treatment_sensitivity.R -----------------------------------------------
# Treatment sensitivity and setup for causal SAE
library(dplyr)
library(readr)
library(purrr)
library(ggplot2)
library(tidyr)
library(sf)
library(sandwich)
library(lmtest)

census <- read_rds("./Data/Output/census_analysis.rds")
survey <- read_rds("./Data/Output/survey_analysis.rds")

# Parameters 
post_date <- as.Date("2022-03-11")   # Gombe landfall: all three floods have occurred
min_n     <- 5                       # min treated AND control hh per district
min_ea    <- 1                       # min treated AND control EAs per district

defs   <- c("flood_any_all", paste0("flood_any_all_b", c(1, 5, 10, 20), "km"))
labels <- setNames(c("Inside EA", "1 km", "5 km", "10 km", "20 km"), defs)

plot_dir <- "./Data/Output/plots"
out_dir  <- "./Data/Output/sensitivity"
for (d in c(file.path(plot_dir, c("sample_size", "diff", "eligible")), out_dir))
  dir.create(d, showWarnings = FALSE, recursive = TRUE)

# ---- Drop pre-flood interviews (fixed rule) ----
n0 <- nrow(survey)
survey <- survey %>% filter(int_date > post_date)
cat("Dropped", n0 - nrow(survey), "pre-flood interviews; kept", nrow(survey), "\n")

# ---- Helpers ----
district_counts <- function(def) {
  survey %>% mutate(A = as.integer(.data[[def]])) %>%
    group_by(dist_id) %>%
    summarise(n_T  = sum(A == 1),             n_C  = sum(A == 0),
              ea_T = n_distinct(AES[A == 1]), ea_C = n_distinct(AES[A == 0]),
              .groups = "drop")
}

prepare_sample <- function(def) {
  cnt <- district_counts(def)
  eligible <- cnt %>%
    filter(n_T >= min_n, n_C >= min_n, ea_T >= min_ea, ea_C >= min_ea) %>%
    pull(dist_id)
  s <- survey %>% mutate(A = as.integer(.data[[def]])) %>% filter(dist_id %in% eligible)
  list(sample     = s,
       non_sample = census %>% mutate(A = as.integer(.data[[def]])) %>%
         filter(dist_id %in% eligible, !AES %in% unique(s$AES)),
       eligible   = eligible,
       counts     = cnt %>% filter(dist_id %in% eligible))
}

# ---- 1. Sensitivity table ----
sens_table <- map_dfr(defs, function(def) {
  cnt <- district_counts(def)
  ok  <- prepare_sample(def)
  tibble(
    treatment            = def,
    label                = labels[[def]],
    pct_T_survey         = mean(survey[[def]]),
    pct_T_survey_w       = weighted.mean(survey[[def]], survey$weight_hh),
    pct_T_census         = mean(census[[def]]),
    n_dist               = nrow(cnt),
    n_dist_any_variation = sum(cnt$n_T > 0 & cnt$n_C > 0),
    n_dist_hh_rule       = sum(cnt$n_T >= min_n & cnt$n_C >= min_n),
    n_dist_eligible      = length(ok$eligible),          # hh AND EA rule
    hh_sample_eligible   = nrow(ok$sample),
    hh_nonsample         = nrow(ok$non_sample),
    median_T_hh          = median(ok$counts$n_T),
    median_C_hh          = median(ok$counts$n_C),
    median_T_ea          = median(ok$counts$ea_T),
    median_C_ea          = median(ok$counts$ea_C)
  )
})
print(sens_table, width = Inf)
write_csv(sens_table, file.path(out_dir, "treatment_sensitivity.csv"))

# ---- District layer for maps (dissolved from EAs) ----
districts <- st_read("./Data/Shapefiles/aes_2017.shp", quiet = TRUE) %>%
  mutate(AES = as.character(AES), dist_id = substr(AES, 1, 4)) %>%
  st_make_valid() %>%
  group_by(dist_id) %>% summarise(.groups = "drop")

# ---- Plot helpers ----
hist_plot <- function(df, title, fill, col) {
  ggplot(df, aes(x = n)) +
    geom_histogram(binwidth = 10, fill = fill, colour = col) +
    labs(title = title, x = "Sample size", y = "Number of districts") +
    theme_bw() + theme(plot.title = element_text(hjust = 0.5, face = "bold"))
}

naive_diff <- function(s, def) {
  s %>% group_split(dist_id) %>% map_dfr(function(d) {
    m  <- lm(log_cons ~ A, data = d)
    ct <- coeftest(m, vcov = vcovCL(m, cluster = ~ AES))
    tibble(dist_id = d$dist_id[1], diff = ct["A", 1], se = ct["A", 2],
           n_T = sum(d$A), n_C = sum(1 - d$A),
           ea_T = n_distinct(d$AES[d$A == 1]), ea_C = n_distinct(d$AES[d$A == 0]))
  }) %>%
    mutate(ci_lower = diff - 1.96 * se, ci_upper = diff + 1.96 * se,
           treatment = def, label = labels[[def]])
}

# ---- 2. Loop over definitions: one set of outputs per definition ----
all_diffs <- map_dfr(defs, function(def) {
  ok  <- prepare_sample(def)
  cnt <- ok$counts %>% mutate(n = n_T + n_C)
  lab <- labels[[def]]
  
  # Sample size histograms
  ggsave(file.path(plot_dir, "sample_size", paste0("total_", def, ".png")),
         hist_plot(cnt, paste("Treated and control units -", lab), "#dceaf6", "#4c63b6"),
         width = 6, height = 4)
  ggsave(file.path(plot_dir, "sample_size", paste0("control_", def, ".png")),
         hist_plot(cnt %>% mutate(n = n_C), paste("Control units -", lab), "#ffe85c", "#ffbf00"),
         width = 6, height = 4)
  ggsave(file.path(plot_dir, "sample_size", paste0("treated_", def, ".png")),
         hist_plot(cnt %>% mutate(n = n_T), paste("Treated units -", lab), "#66c24a", "#2f8f2f"),
         width = 6, height = 4)
  
  # Naive district differences (EA-clustered SEs)
  dd <- naive_diff(ok$sample, def)
  write_csv(dd, file.path(out_dir, paste0("district_diff_", def, ".csv")))
  
  p_diff <- ggplot(dd, aes(x = diff, y = reorder(dist_id, diff))) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "red") +
    geom_errorbarh(aes(xmin = ci_lower, xmax = ci_upper), height = 0.2) +
    geom_point(size = 2) +
    labs(x = "Difference in mean log consumption (Treated - Control)", y = "District",
         title = paste("Naive district-level differences -", lab),
         subtitle = "95% CI, standard errors clustered by EA") +
    theme_bw()
  ggsave(file.path(plot_dir, "diff", paste0("naive_diff_", def, ".png")),
         p_diff, width = 7, height = max(4, 0.18 * nrow(dd) + 2))
  
  # Eligible districts map
  p_map <- ggplot(districts) +
    geom_sf(aes(fill = dist_id %in% ok$eligible), colour = "grey70", linewidth = 0.05) +
    scale_fill_manual(values = c(`TRUE` = "#4c63b6", `FALSE` = "grey95"),
                      labels = c("Not eligible", "Eligible"), name = NULL) +
    labs(title = paste("Eligible districts -", lab),
         subtitle = paste(length(ok$eligible), "districts")) +
    theme_void()
  ggsave(file.path(plot_dir, "eligible", paste0("eligible_", def, ".png")),
         p_map, width = 6, height = 8)
  
  dd
})

write_csv(all_diffs, file.path(out_dir, "district_diff_all_defs.csv"))

# ---- 3. Combined effect-size plot (all five definitions) ----
summary_by_def <- all_diffs %>%
  group_by(label) %>%
  summarise(mean_diff = mean(diff), n_dist = n(),
            n_sig_pos = sum(ci_lower > 0), n_sig_neg = sum(ci_upper < 0), .groups = "drop")

p_all <- all_diffs %>%
  mutate(label = factor(label, levels = labels),
         sig = case_when(ci_lower > 0 ~ "Significant +", ci_upper < 0 ~ "Significant -",
                         TRUE ~ "Not significant")) %>%
  ggplot(aes(x = label, y = diff)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "red") +
  geom_jitter(aes(colour = sig, size = n_T + n_C), width = 0.15, alpha = 0.7) +
  stat_summary(fun = mean, geom = "crossbar", width = 0.5, colour = "black") +
  scale_colour_manual(values = c("Significant +" = "#2f8f2f", "Significant -" = "#c0392b",
                                 "Not significant" = "grey60"), name = NULL) +
  scale_size_continuous(range = c(1, 5), name = "Households") +
  labs(x = "Flood exposure definition", y = "District difference in mean log consumption",
       title = "Naive district-level differences by flood definition",
       subtitle = "Each point is one eligible district; bar = mean across districts") +
  theme_bw()
ggsave(file.path(plot_dir, "naive_diff_all_definitions.png"), p_all, width = 9, height = 6)

print(summary_by_def)