# Calculate flood exposure in survey data. Two versions: 1) using exact coordinates; and 2) using EAs

# Load libraries
library(haven)
library(sf)
library(terra)
library(exactextractr)
library(dplyr)
library(purrr)
library(tidyr)

# Load flood data and set parameters

# Lambert Azim Mozambique from: https://epsg.io/42106, covers all of Mozambique (in m)
crs_laea <- "+proj=laea +lat_0=5 +lon_0=20 +x_0=0 +y_0=0 +R=6370997 +units=m +no_defs"
storms   <- c("ana", "dumako", "gombe")
floods   <- set_names(
  map(storms, ~ rast(sprintf("./Data/Flood/maximum_extent_%s_flood_only.tif", .x))),
  storms)
radii_km <- c(1, 5, 10, 20)

# 1. Household coordinates 
hh_raw <- read_dta("./Data/IOF 2022/BASE Habitacao IOF 2022 com coordenadas_BM.dta",
                   col_select = c(interview__key, Coordenadas__Latitude, Coordenadas__Longitude)) %>%
  rename(lat = Coordenadas__Latitude, lon = Coordenadas__Longitude) %>%
  mutate(across(c(lon, lat), ~ as.numeric(zap_labels(.x))))

hh_xy <- hh_raw %>%
  filter(!is.na(lon), !is.na(lat), lon != 0, lat != 0)   

cat("Dropped:", nrow(hh_raw) - nrow(hh_xy), "of", nrow(hh_raw), "\n")

hh_pts <- st_as_sf(hh_xy, coords = c("lon", "lat"), crs = 4326)

# 2. Point-radius exposure (binary) 
pt_laea <- st_transform(hh_pts, crs_laea)

radius_exposure <- function(k) {
  buf <- pt_laea %>% st_buffer(k * 1000) %>% st_transform(crs(floods$ana))
  imap(floods, function(r, s) {
    m <- exact_extract(r, buf, "max", progress = FALSE)
    tibble(interview__key = buf$interview__key,
           !!sprintf("flood_any_%s_pt%dkm", s, k) := as.integer(m > 0))
  }) %>% reduce(left_join, by = "interview__key")
}

flood_pt <- map(radii_km, radius_exposure) %>%
  reduce(left_join, by = "interview__key") %>%
  mutate(across(starts_with("flood_"), ~ replace_na(.x, 0)))

for (k in radii_km) {
  flood_pt[[sprintf("flood_any_all_pt%dkm", k)]] <- pmax(
    flood_pt[[sprintf("flood_any_ana_pt%dkm", k)]],
    flood_pt[[sprintf("flood_any_dumako_pt%dkm", k)]],
    flood_pt[[sprintf("flood_any_gombe_pt%dkm", k)]])
}

# 3. EA-level exposure (same names as the census) 
ea <- st_read("./Data/Shapefiles/aes_2017.shp") %>%
  mutate(AES = as.character(AES)) %>%
  st_make_valid() %>%
  st_transform(4326)

hh_ea <- st_join(hh_pts, ea["AES"], join = st_within) %>%
  st_drop_geometry() %>%
  select(interview__key, AES)

# Load the EA-level flood exposure file (already computed for all EAs)
flood_all <- readRDS("./Data/Output/flood_exposure_EA.rds") %>%   # your Script A output
  mutate(AES = as.character(AES))
stopifnot(!anyDuplicated(flood_all$AES))   # one row per EA

# Join with household coordinates and point-level flood exposure
hh_flood <- hh_ea %>%
  left_join(flood_all, by = "AES") %>%
  left_join(flood_pt, by = "interview__key")

# 4. Merge with main household file 
iof <- read_dta("./Data/IOF 2022/iof2022_v3.dta")

survey <- iof %>% left_join(hh_flood, by = "interview__key")
cat("IOF households without flood data:", sum(is.na(survey$flood_any_all_pt1km)), "\n")

# 5. Prep the final household-level file

# 9 households do not have flood exposure data - dropping those
survey <- survey %>% filter(!is.na(flood_any_all_pt1km))

# Construct identifiers
survey <- survey %>%
  mutate(DIST_CODE = substr(AES, 1, 4),
         PA_ID     = substr(AES, 1, 6),
         int_date  = as.Date(substr(Data_Entrevista, 1, 10))) %>%
  relocate(interview__key, DIST_CODE, PA_ID, int_date)

# Variables to keep - consumption variables and geoidentifiers
keep_vars <- c("hhid", "interview__key", "IOF_ID",
               "DIST_CODE", "PA_ID",
               "Cod_provincia", "provincia", "Estrato", "UrbanoRural", "urban", "AES",
               "weight_hh", "weight_pop", "hh_size",
               "Data_Entrevista", "intw_day", "intw_month_rev", "intw_year_rev",
               "deflator", "cpi_index", "cpi2022", "pline_nat_2022", "pline_int_215",
               "cons_tot_hh", "cons_food_hh", "cons_nonfood_hh",
               "cons_tot_pc", "cons_food_pc", "cons_nonfood_pc",
               "rcons_tot_pc", "rcons_tot_pc_ppp",
               "poor_nat", "poor_int", "pgi_nat", "pgi_int", "sev_nat", "sev_int")

# Check nothing varies within household
survey %>%
  group_by(hhid) %>%
  summarise(across(any_of(keep_vars), n_distinct)) %>%
  summarise(across(-hhid, ~ sum(.x > 1)))    # all should be 0

# Collapse to one row per household
survey_hh <- survey %>%
  select(any_of(keep_vars), starts_with("flood_")) %>% # keep flood-exposed variables
  distinct(hhid, .keep_all = TRUE) %>%
  mutate(int_date = as.Date(substr(Data_Entrevista, 1, 10))) %>%
  relocate(hhid, interview__key, AES, int_date)

nrow(survey_hh); n_distinct(survey$hhid)    # should match

# Save ready household survey file
write_rds(survey_hh, "./Data/Output/iof2022_hh_flood.rds")
