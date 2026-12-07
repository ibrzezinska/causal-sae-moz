# Flood exposure for census EAs (Ana, Dumako, Gombe) + buffer sensitivity

# Load libraries
library(sf)
library(terra)
library(exactextractr)
library(dplyr)
library(readr)
library(purrr)
library(tidyr)

# Load data
ea_shp_census <- st_read("./Data/Shapefiles/aes_2017.shp") # Shapefile with census EAs
census_hh <- read_rds("./Data/Census 2017/newCensus_identifiers.rds") # Household-level census file, already contains covariates 

# Load flood rasters
storms <- c("ana", "dumako", "gombe")
floods <- set_names(
  map(storms, ~ rast(sprintf("./Data/Flood/maximum_extent_%s_flood_only.tif", .x))),
  storms)

# Lambert Azim Mozambique from: https://epsg.io/42106, covers all of Mozambique (in m)
crs_laea <- 'PROJCRS["WGS84_/_Lambert_Azim_Mozambique",BASEGEOGCRS["unknown",DATUM["Unknown based on Normal Sphere (r=6370997) ellipsoid",ELLIPSOID["Normal Sphere (r=6370997)",6370997,0,LENGTHUNIT["metre",1]]],PRIMEM["Greenwich",0,ANGLEUNIT["degree",0.0174532925199433]]],CONVERSION["unknown",METHOD["Lambert Azimuthal Equal Area (Spherical)",ID["EPSG",1027]],PARAMETER["Latitude of natural origin",5,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8801]],PARAMETER["Longitude of natural origin",20,ANGLEUNIT["degree",0.0174532925199433],ID["EPSG",8802]],PARAMETER["False easting",0,LENGTHUNIT["metre",1],ID["EPSG",8806]],PARAMETER["False northing",0,LENGTHUNIT["metre",1],ID["EPSG",8807]]],CS[Cartesian,2],AXIS["(E)",east,ORDER[1],LENGTHUNIT["metre",1]],AXIS["(N)",north,ORDER[2],LENGTHUNIT["metre",1]],ID["EPSG",42106]]'

# 1. Clean EA shapefile 

# Check that geometry valid
ea <- ea_shp_census %>%
  mutate(AES = as.character(AES)) %>%
  st_make_valid()

# Look for duplicate EA codes
cat("EAs in shapefile:", nrow(ea), "| unique AES:", n_distinct(ea$AES), "\n")
dup_aes <- ea %>% st_drop_geometry() %>% count(AES) %>% filter(n > 1)
cat("Duplicated AES:", nrow(dup_aes), "\n")

# No dupilcates

# Transform the EA census shapefile to the same projection as the flood rasters
ea <- st_transform(ea, crs(floods$ana))   # rasters are WGS 84

# 2. Compute flood exposure for EAa: any flooded cell + share flooded 
ea_exposure <- function(r, polys, name) {
  r <- crop(r, ext(vect(polys)))   # trims to the EA extent
  out <- exact_extract(r, polys, c("max", "mean"), progress = FALSE)
  tibble(
    AES = polys$AES,
    !!paste0("flood_any_",   name) := as.integer(out$max > 0),
    !!paste0("flood_share_", name) := out$mean   # coverage-weighted ≈ % area
  )
}

flood_ea <- imap(floods, ~ ea_exposure(.x, ea, .y)) %>%
  reduce(left_join, by = "AES")

# Recode NAs as 0 --> the extent of the flood rasters does not cover all of Mozambique
# and NAs represent non-flooded areas 
flood_ea <- flood_ea %>%
  mutate(across(starts_with("flood_"), ~ replace_na(.x, 0)))

# Take a look
summary(flood_ea)

# Buffer sensitivity: binary flood variable only
# EA is classified as flooded if a flooded grid cell intersects with the radius around the EA.
buffers_km <- c(1, 5, 10, 20)
ea_laea <- st_transform(ea, crs_laea)

buffer_exposure <- function(k) {
  buf <- ea_laea %>% st_buffer(k * 1000) %>% st_transform(crs(floods$ana))
  imap(floods, function(r, name) {
    m <- exact_extract(r, buf, "max", progress = FALSE)
    tibble(AES = buf$AES,
           !!sprintf("flood_any_%s_b%dkm", name, k) := as.integer(m > 0))
  }) %>% reduce(left_join, by = "AES")
}

flood_buf <- map(buffers_km, buffer_exposure) %>% reduce(left_join, by = "AES")

# Again recoding NAs as 0. NA means no flood in this case 
flood_buf <- flood_buf %>%
  mutate(across(starts_with("flood_"), ~ replace_na(.x, 0)))

# 4. Combine + "any of three floods" versions
flood_all <- flood_ea %>%
  left_join(flood_buf, by = "AES") %>%
  mutate(flood_any_all = pmax(flood_any_ana, flood_any_dumako, flood_any_gombe))

for (k in buffers_km) {
  flood_all[[sprintf("flood_any_all_b%dkm", k)]] <- pmax(
    flood_all[[sprintf("flood_any_ana_b%dkm", k)]],
    flood_all[[sprintf("flood_any_dumako_b%dkm", k)]],
    flood_all[[sprintf("flood_any_gombe_b%dkm", k)]])
}

# 5. Match with census 
census_hh <- census_hh %>% mutate(AES = as.character(AES))

only_shp    <- anti_join(flood_all, distinct(census_hh, AES), by = "AES")
only_census <- anti_join(distinct(census_hh, AES), flood_all, by = "AES")
cat("EAs in shapefile but not census:", nrow(only_shp),
    "| in census but not shapefile:", nrow(only_census), "\n")

# EAs in shapefile but not census: 1056 | in census but not shapefile: 430
# The 1056 are likely just unpopulated areas and not so much of a concern
# The 430 EAs from the household census file represent about 0.6% of the sample

census_flood <- census_hh %>% left_join(flood_all, by = "AES")

anti_join(census_hh, ea_shp_census, by = "AES") %>% count(nchar(AES))

# Drop observations with missing values in flood exposure (onl 0.6% of households)
census_flood <- census_flood %>%
  filter(!is.na(flood_any_ana))

# Check the data - get number of EAs flooded per district
census_flood %>%
  filter(flood_any_ana == 1) %>%
  distinct(AES, provincia, Distrito) %>%
  count(provincia, Distrito, name = "n_flooded_EAs", sort = TRUE) %>%
  as_tibble() %>%
  print(n = Inf)

# Looks good - districts are coastal or along Zambezi river

# 6. District lookup: dist_id -> district / province names (used for plot labels in 07)
dist_lookup <- census_hh %>%
  as.data.frame() %>%
  mutate(dist_id = substr(AES, 1, 4)) %>%          # PPDD: province + district code
  distinct(dist_id, dist_name = Distrito, prov_name = provincia)

# Each dist_id should map to exactly one name
dup_ids <- dist_lookup %>% count(dist_id) %>% filter(n > 1)
cat("District codes:", n_distinct(dist_lookup$dist_id),
    "| codes with >1 name:", nrow(dup_ids), "\n")
stopifnot(nrow(dup_ids) == 0)


# Save 
write_rds(flood_all,    "./Data/Output/flood_exposure_EA.rds")
write_rds(census_flood, "./Data/Output/census_hh_flood.rds")
write_rds(dist_lookup, "./Data/Output/district_lookup.rds")
