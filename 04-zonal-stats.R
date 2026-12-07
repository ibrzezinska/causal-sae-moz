# 04_zonal_stats_EA.R ------------------------------------------------------
# Zonal statistics of geospatial covariates for all census EAs
library(sf)
library(terra)
library(exactextractr)
library(dplyr)
library(readr)

# Input data
ea <- st_read("./Data/Shapefiles/aes_2017.shp") %>%
  mutate(AES = as.character(AES)) %>%
  st_make_valid()

covs <- rast("./Data/Output/Geodata processed/covariates_stack_100m.tif")

# Rename layers 
name_lookup <- c(
  "Matlas_Global_Motorized_Travel_Time_to_Healthcare_2019" = "tt_health",
  "moz_buildings_count_BCB_gl_100m_v1_1"        = "bld_count",
  "moz_buildings_cv_area_BCB_gl_100m_v1_1"      = "bld_cv_area",
  "moz_buildings_cv_length_BCB_gl_100m_v1_1"    = "bld_cv_length",
  "moz_buildings_density_BCB_gl_100m_v1_1"      = "bld_density",
  "moz_buildings_mean_area_BCB_gl_100m_v1_1"    = "bld_mean_area",
  "moz_buildings_mean_length_BCB_gl_100m_v1_1"  = "bld_mean_length",
  "moz_buildings_total_area_BCB_gl_100m_v1_1"   = "bld_total_area",
  "moz_buildings_total_length_BCB_gl_100m_v1_1" = "bld_total_length",
  "moz_built_S_GHS_U_wFGW_100m_v1_2022"         = "built_surface",
  "moz_elevation_merit103_100m_v1"              = "elevation",
  "moz_slope_merit103_100m_v1"                  = "slope",
  "moz_esalc_11_dst_2022_100m_v1"               = "dist_cropland",
  "moz_esalc_40_dst_2022_100m_v1"               = "dist_mosaic_veg",
  "moz_esalc_130_dst_2022_100m_v1"              = "dist_grassland",
  "moz_esalc_140_dst_2022_100m_v1"              = "dist_lichen_moss",
  "moz_esalc_150_dst_2022_100m_v1"              = "dist_sparse_veg",
  "moz_esalc_160_dst_2022_100m_v1"              = "dist_flooded_forest",
  "moz_esalc_190_dst_2022_100m_v1"              = "dist_urban",
  "moz_esalc_200_dst_2022_100m_v1"              = "dist_bare",
  "moz_esalc_210_dst_2022_100m_v1"              = "dist_water",
  "moz_highway_dist_osm_2023_100m_v1"           = "dist_highway",
  "moz_pop_2022_CN_100m_R2025A_v1"              = "pop",
  "moz_ppt_2022_yravg_tc_100m_v1"               = "precip",
  "moz_tavg_2022_tlst_100m_v1"                  = "temp_lst",
  "moz_viirs_nvf_2022_100m_v1"                  = "nightlights",
  "urban_rural_catchment_areas"                 = "urca"
)

stopifnot(all(names(covs) %in% names(name_lookup)))   # catches unmatched layers
names(covs) <- unname(name_lookup[names(covs)])
print(names(covs))

# Match CRS
ea <- st_transform(ea, crs(covs))

# Statistic per layer 
sum_vars  <- c("pop", "bld_count")                    # counts -> EA totals
mode_vars <- c("urca")                                # categorical -> majority class
mean_vars <- setdiff(names(covs), c(sum_vars, mode_vars))

# Zonal statistics 
z_mean <- exact_extract(covs[[mean_vars]], ea, "mean", progress = TRUE)
z_sum  <- exact_extract(covs[[sum_vars]],  ea, "sum",  progress = TRUE)
z_mode <- tibble(urca_mode = exact_extract(covs[["urca"]], ea, "mode", progress = TRUE))

names(z_mean) <- paste0(mean_vars, "_mean")
names(z_sum)  <- paste0(sum_vars,  "_sum")

# Combine
ea_cov <- bind_cols(
  st_drop_geometry(ea) %>% select(AES),
  z_mean, z_sum, z_mode
) %>%
  mutate(
    area_km2      = as.numeric(st_area(ea)) / 1e6,
    pop_density   = pop_sum / area_km2,
    bld_count_density = bld_count_sum / area_km2,
    temp_lst_mean = temp_lst_mean - 273.15,           # Kelvin -> °C
    urca_mode     = factor(urca_mode)
  )

#  Checks
stopifnot(!anyDuplicated(ea_cov$AES))
summary(ea_cov)
colSums(is.na(ea_cov))      # EAs with no covered cells

n0 <- nrow(ea_cov)
ea_cov <- ea_cov %>% filter(if_all(everything(), ~ !is.na(.x)))
cat("Dropped", n0 - nrow(ea_cov), "EAs with missing covariates\n")   

# Dropped 68 EAs

write_rds(ea_cov, "./Data/Output/ea_geocovariates.rds")