# Build analysis data to be used in Causal SAE framework
library(dplyr)
library(readr)

ea_cov    <- read_rds("./Data/Output/ea_geocovariates.rds")
census_hh <- read_rds("./Data/Output/census_hh_flood.rds")      # household census + flood vars
survey_hh <- read_rds("./Data/Output/iof2022_hh_flood.rds")

# 1. Census EA means of household covariates 
num_vars <- c("hhSize", "avgAge", "avgGender", "avgSchoolonce", "avgLiterature",
              "avgBiologicalChild", "avgGrandchild", "avgOther", "avgAdopted.Stepchild",
              "avgUnrelated", "avgFather.Mother", "avgFatherinlaw.Motherinlaw",
              "avgsmall_child", "avgworkforce_2young", "avgworkforce_2old",
              "Sons", "Spouse", "FemaleLead", "mean_educat10")
cat_vars <- c("floor", "roofcs", "wallcs", "fuellighcs", "watercs")   # categorical -> EA shares

census_ea <- census_hh %>%
  mutate(AES = as.character(AES),
         floor_finished = as.integer(grepl("^(7|9|11|13)\\.", floor)),
         roof_modern    = as.integer(roofcs %in% c("zincplates", "Concreteslap", "asbestosfiber", "rooftile/clay")),
         wall_modern    = as.integer(wallcs %in% c("CementBlock", "BrickBlock")),
         light_elec     = as.integer(fuellighcs == "PublicNetworkElectricity"),
         light_solar    = as.integer(fuellighcs == "Generator/SolarPanel"),
         water_piped    = as.integer(grepl("^Channeled|^Publictap", watercs))) %>%
  group_by(AES) %>%
  summarise(across(c(all_of(num_vars), floor_finished, roof_modern, wall_modern,
                     light_elec, light_solar, water_piped),
                   ~ mean(.x, na.rm = TRUE), .names = "{.col}_ea"),
            .groups = "drop")

# 2. Harmonised geoidentifiers (built from AES in both files) 
make_ids <- function(df) {
  df %>% mutate(AES     = as.character(AES),
                prov_id = substr(AES, 1, 2),
                dist_id = substr(AES, 1, 4))
}

flood_cols_census <- grep("^flood_", names(census_hh), value = TRUE)

# 3. Census (population) 
census_full <- census_hh %>%
  make_ids() %>%
  transmute(hh_id     = as.character(hid),
            AES, prov_id, dist_id,
            urban     = as.integer(URB_RUR == 1),           
            weight_hh = 1,
            log_cons  = NA_real_,
            in_sample = 0L,
            across(all_of(flood_cols_census))) %>%
  inner_join(ea_cov,    by = "AES") %>%
  inner_join(census_ea, by = "AES")

# Check for missing values
colSums(is.na(census_full))

# 4. Survey (sample) ----
survey_full <- survey_hh %>%
  make_ids() %>%
  transmute(hh_id     = as.character(hhid),
            AES, prov_id, dist_id,
            urban     = as.integer(urban == 1),             
            weight_hh,
            log_cons  = log(rcons_tot_pc),
            in_sample = 1L,
            across(starts_with("flood_")),                  # EA-level + point (_pt)
            int_date) %>%
  inner_join(ea_cov,    by = "AES") %>%
  inner_join(census_ea, by = "AES")

#  5. Checks 
only_census <- setdiff(names(census_full), names(survey_full))
only_survey <- setdiff(names(survey_full), names(census_full))
only_census                                                 # should be empty
only_survey                                                 # only flood_*_pt* and int_date
stopifnot(length(only_census) == 0,
          all(grepl("_pt\\d+km$|^int_date$", only_survey)))

cat("Census hh:", nrow(census_full), "| Survey hh:", nrow(survey_full), "\n")
cat("Survey hh dropped in merge:", nrow(survey_hh) - nrow(survey_full), "\n")
cat("Survey hh with non-finite log_cons:", sum(!is.finite(survey_full$log_cons)), "\n")
cat("Survey districts missing from census:",
    length(setdiff(unique(survey_full$dist_id), unique(census_full$dist_id))), "\n")
table(census = census_full$urban, useNA = "ifany")
table(survey = survey_full$urban, useNA = "ifany")

# 6. Save 
write_rds(census_full, "./Data/Output/census_analysis.rds")
write_rds(survey_full, "./Data/Output/survey_analysis.rds")