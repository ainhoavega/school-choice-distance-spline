################################################################################
# v14_postal_centroid: input data with every home placed at the centroid of its
# postal code.
#
# In v14 a home was located at its full address when the Admision register had
# one (about 43 percent of 2 ESO students) and at the centroid of the Matricula
# postal code otherwise. Here every home is placed at the centroid of its
# Matricula postal code, geocoded with ArcGIS in the same run as v14
# (Scripts/v2/Data/geocoded_addresses.csv, keys "<postcode>, Euskadi, Spain").
# When the Matricula postal code is missing, the Admision postal code is used
# (the two agree for every student who has both). Schools keep their geocoded
# street addresses.
#
# Everything else in the file is identical to ../replication/mnl_clean_variables_v2.rds.
# home_address_source keeps the v14 label (where the full address was available),
# so that the full-address subsample can still be defined; the new column
# home_postal_code holds the postal code used.
#
# Run from Scripts/v14_postal_centroid:  Rscript R/00_postal_home.R
# Inputs (override with environment variables):
#   V14_CLEAN   ../replication/mnl_clean_variables_v2.rds
#   V14_REBUILT ../v2/Data/rebuilt_original_database_dist.rds
#   V14_GEOCODE ../v2/Data/geocoded_addresses.csv
# Produces: data/mnl_clean_variables_postal.rds, Output/v14_postal_home_log.csv
################################################################################

clean_file <- Sys.getenv("V14_CLEAN", "../replication/mnl_clean_variables_v2.rds")
rebuilt_file <- Sys.getenv("V14_REBUILT", "../v2/Data/rebuilt_original_database_dist.rds")
geocode_file <- Sys.getenv("V14_GEOCODE", "../v2/Data/geocoded_addresses.csv")
dir.create("data", showWarnings = FALSE)
dir.create("Output", showWarnings = FALSE)

clean_text <- function(x) {
  x <- iconv(as.character(x), from = "", to = "UTF-8", sub = "")
  x <- trimws(gsub("[[:space:]]+", " ", x))
  x[x == ""] <- NA_character_
  x
}
# Same key as make_address(postal_code = ...) in Scripts/v2/R/add_dist2school.R
postal_key <- function(cp) ifelse(is.na(cp), NA_character_, paste(cp, "Euskadi", "Spain", sep = ", "))
haversine_km <- function(lat1, lon1, lat2, lon2) {
  r <- 6371.0088; to_rad <- pi / 180
  a <- sin((lat2 - lat1) * to_rad / 2)^2 +
    cos(lat1 * to_rad) * cos(lat2 * to_rad) * sin((lon2 - lon1) * to_rad / 2)^2
  2 * r * atan2(sqrt(a), sqrt(1 - a))
}

cl <- as.data.frame(readRDS(clean_file))
rb <- readRDS(rebuilt_file)
m <- match(paste(cl$studentID, cl$academic_year_end), paste(rb$studentID, rb$academic_year_end))
stopifnot(!anyNA(m), !anyDuplicated(paste(rb$studentID, rb$academic_year_end)))

cp_mat <- clean_text(rb$matricula_codigo_postal[m])
cp_adm <- clean_text(rb$admision_codigo_postal[m])
both <- !is.na(cp_mat) & !is.na(cp_adm)
stopifnot(all(cp_mat[both] == cp_adm[both]))
cp <- ifelse(is.na(cp_mat), cp_adm, cp_mat)

geo <- read.csv(geocode_file, colClasses = "character")
geo <- geo[geo$address_type == "home", ]
geo$address_key <- clean_text(geo$address_key)
k <- match(postal_key(cp), geo$address_key)

old_lat <- cl$home_lat; old_lon <- cl$home_lon
cl$home_postal_code <- cp
cl$home_lat <- as.numeric(geo$lat[k])
cl$home_lon <- as.numeric(geo$lon[k])
cl$dist2school <- haversine_km(cl$home_lat, cl$home_lon, cl$school_lat, cl$school_lon)

# Log, 2 ESO only
eso <- cl$analysis_stage == "ESO"
fa <- eso & cl$home_address_source == "admision_home_address"
pc <- eso & cl$home_address_source == "matricula_postal_code"
shift <- haversine_km(old_lat, old_lon, cl$home_lat, cl$home_lon)
log <- do.call(rbind, lapply(c(2015, 2017), function(w) {
  e <- eso & cl$academic_year_end == w; f <- fa & cl$academic_year_end == w; p <- pc & cl$academic_year_end == w
  data.frame(wave = w, quantity = c(
    "2 ESO records",
    "full-address homes",
    "full-address homes without Matricula postal code (Admision code used)",
    "full-address homes whose postal code has no geocoded centroid (home set to missing)",
    "postal-code homes: location unchanged (share)",
    "full-address homes: shift to centroid, median km",
    "full-address homes: shift to centroid, p90 km",
    "full-address homes: shift to centroid, max km",
    "distinct postal codes located"),
    value = c(sum(e), sum(f),
              sum(f & is.na(cp_mat) & !is.na(cp_adm)),
              sum(f & is.na(cl$home_lat)),
              mean(abs(shift[p]) < 1e-6, na.rm = TRUE),
              median(shift[f], na.rm = TRUE), quantile(shift[f], 0.9, na.rm = TRUE),
              max(shift[f], na.rm = TRUE),
              length(unique(cp[e & !is.na(cl$home_lat)]))))
}))
print(log, row.names = FALSE)
write.csv(log, "Output/v14_postal_home_log.csv", row.names = FALSE)
saveRDS(cl, "data/mnl_clean_variables_postal.rds")
