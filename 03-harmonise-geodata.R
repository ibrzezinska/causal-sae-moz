# Harmonise all geospatial covariates to the WorldPop 100 m Mozambique grid
library(terra)

# Base raster (template) - Mozambique boundaries from WorldPop
template <- rast("./Data/Geospatial covariates/Base_raster/moz_level0_100m_2000_2020.tif")
crs(template, describe = TRUE); ext(template); res(template)

# Directories 
input_dir  <- "./Data/Geospatial covariates"
output_dir <- "./Data/Output/Geodata processed"
dir.create(output_dir, showWarnings = FALSE)

# Input files (exclude base raster and earlier outputs) 
tif_files <- list.files(input_dir, pattern = "\\.tif$", full.names = TRUE, recursive = TRUE)
tif_files <- tif_files[!grepl("Base_raster|processed", tif_files)]
print(basename(tif_files))

# Resampling method
# Categorical (urban/rural, 1 km) -> nearest neighbour; everything else -> bilinear
pick_method <- function(f) {
  nm <- tolower(basename(f))
  if (grepl("urban|rural|smod", nm)) "near" else "bilinear"   # adjust pattern to your file name
}

# Harmonise one layer 
harmonise <- function(f) {
  r <- rast(f)
  m <- pick_method(f)
  
  if (compareGeom(r, template, stopOnError = FALSE)) {
    message(basename(f), ": already on template grid, masking only")
  } else {
    message(basename(f), ": res ", paste(signif(res(r), 3), collapse = " x "), " -> ", m)
    r <- project(r, template, method = m)   # CRS + res + extent + alignment in one step
  }
  
  r <- mask(r, template)                    # Mozambique outline (NA outside)
  stopifnot(compareGeom(r, template))
  
  out <- file.path(output_dir, basename(f))
  writeRaster(r, out, overwrite = TRUE,
              datatype = if (m == "near") "INT2S" else "FLT4S",
              gdal = c("COMPRESS=DEFLATE"))
  out
}

# Process all files 
results <- lapply(tif_files, function(f) {
  tryCatch(harmonise(f), error = function(e) {
    message("Error processing ", basename(f), ": ", e$message)
    NULL
  })
})

ok <- unlist(results)
message("\nProcessing complete: ", length(ok), " of ", length(tif_files), " files")

# Final check: all layers stack
covs <- rast(ok)
names(covs) <- tools::file_path_sans_ext(basename(ok))
covs

# Sense check the values
global(covs, c("min", "max", "mean"), na.rm = TRUE)
global(is.na(covs), "mean")          # NA share: should be similar across layers

# Save covariate stack
writeRaster(covs, file.path(output_dir, "covariates_stack_100m.tif"),
            overwrite = TRUE, gdal = c("COMPRESS=DEFLATE"))