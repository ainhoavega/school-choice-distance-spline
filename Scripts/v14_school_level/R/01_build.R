################################################################################
# v14: build the school-level choice data, one file per wave.
#
# Alternatives: the schools that offer 2 ESO in the wave, within 30 km of the
# home. Every school carries its ownership (the network of the majority of its
# 2 ESO students) and the shares of its 2 ESO students in model D and in model A
# (model B is the reference). These are computed from the full 2 ESO census of
# the wave, not only from the estimation sample.
#
# Run from Scripts/v14_school_level:  Rscript R/01_build.R
# Produces: Output/v14_long_<wave>.rds, Output/v14_schools.csv,
#           Output/v14_build_log.csv
################################################################################

source("R/00_functions.R")

data_file <- Sys.getenv("V14_DATA", "../replication/mnl_clean_variables_v2.rds")
radius_km <- as.numeric(Sys.getenv("V14_RADIUS", "30"))
tag <- Sys.getenv("V14_TAG", "")   # e.g. "_r20" for a robustness build
output_dir <- "Output"
dir.create(output_dir, showWarnings = FALSE)

log_rows <- list()
note <- function(wave, label, value) {
  log_rows[[length(log_rows) + 1]] <<- data.frame(wave = wave, quantity = label, value = value)
  progress(wave, ": ", label, " = ", value)
}

raw <- as.data.frame(readRDS(data_file))
eso <- raw[!is.na(raw$analysis_stage) & raw$analysis_stage == "ESO", , drop = FALSE]
placeholder <- !is.na(eso$home_lat) & abs(eso$home_lat - 43.043147818715) < 1e-6 &
  abs(eso$home_lon - (-2.61691514135)) < 1e-6
eso <- eso[!placeholder, , drop = FALSE]
eso$private <- as.integer(substr(as.character(eso$school_choice_6), 1, 2) == "Pr")
eso$model <- substr(as.character(eso$school_choice_6), 3, 3)

################################################################################
# School register per wave, from the census of 2 ESO students with a located
# school.
################################################################################

census <- eso[!is.na(eso$schoolID) & !is.na(eso$school_lat) & !is.na(eso$school_choice_6), ]
census$key <- paste(census$academic_year_end, census$schoolID)
mode_of <- function(x) names(sort(table(x), decreasing = TRUE))[1]

schools <- do.call(rbind, lapply(split(census, census$key), function(d) {
  loc <- paste(d$school_lat, d$school_lon)
  m <- mode_of(loc)
  data.frame(
    academic_year_end = d$academic_year_end[1],
    schoolID = d$schoolID[1],
    school_lat = d$school_lat[match(m, loc)],
    school_lon = d$school_lon[match(m, loc)],
    n_students_2eso = nrow(d),
    share_private_students = mean(d$private),
    private = as.integer(mean(d$private) > 0.5),
    share_D = mean(d$model == "D"),
    share_B = mean(d$model == "B"),
    share_A = mean(d$model == "A"),
    n_locations = length(unique(loc)),
    stringsAsFactors = FALSE
  )
}))
schools <- schools[order(schools$academic_year_end, schools$schoolID), ]
if (tag == "") write.csv(schools, file.path(output_dir, "v14_schools.csv"), row.names = FALSE)

################################################################################
# Estimation sample and choice sets, by wave
################################################################################

needed <- c("schoolID", "school_choice_6", "langhome_basque", "isec_student", "home_lat", "home_lon")

for (w in sort(unique(schools$academic_year_end))) {
  sw <- schools[schools$academic_year_end == w, ]
  sw$s <- seq_len(nrow(sw))
  note(w, "schools in the register", nrow(sw))
  note(w, "schools with students of both networks (minority > 0)",
       sum(sw$share_private_students > 0 & sw$share_private_students < 1))
  note(w, "schools offering more than one language model",
       sum((sw$share_D > 0) + (sw$share_B > 0) + (sw$share_A > 0) > 1))

  st <- eso[eso$academic_year_end == w, ]
  note(w, "2 ESO records", nrow(st))
  st <- st[complete.cases(st[, needed]), ]
  st <- st[st$schoolID %in% sw$schoolID, ]
  note(w, "complete on choice, Basque at home, SES, home and school", nrow(st))
  st$chosen_s <- sw$s[match(st$schoolID, sw$schoolID)]

  # Distance from each home to every school
  D <- matrix(NA_real_, nrow(st), nrow(sw))
  for (k in seq_len(nrow(sw))) {
    D[, k] <- haversine_km(st$home_lat, st$home_lon, sw$school_lat[k], sw$school_lon[k])
  }
  d_chosen <- D[cbind(seq_len(nrow(st)), st$chosen_s)]
  note(w, "students whose recorded distance differs from the school's main location by > 10 m",
       sum(abs(d_chosen - st$dist2school) > 0.01, na.rm = TRUE))
  keep <- d_chosen <= radius_km
  note(w, paste0("students whose school is beyond ", radius_km, " km, excluded"), sum(!keep))
  st <- st[keep, ]
  D <- D[keep, , drop = FALSE]
  st$i <- seq_len(nrow(st))

  # A school that no student in the sample chooses has a constant of minus
  # infinity, so it is removed from every choice set.
  used <- sort(unique(st$chosen_s))
  note(w, "schools never chosen in the sample, removed from the choice sets", nrow(sw) - length(used))
  sw <- sw[used, ]
  sw$s <- seq_len(nrow(sw))
  D <- D[, used, drop = FALSE]
  st$chosen_s <- match(st$chosen_s, used)

  inset <- which(D <= radius_km, arr.ind = TRUE)
  inset <- inset[order(inset[, 1], inset[, 2]), , drop = FALSE]
  long <- data.frame(
    i = inset[, 1], s = inset[, 2], dist = D[inset],
    stringsAsFactors = FALSE
  )
  long$y <- as.integer(long$s == st$chosen_s[long$i])
  stopifnot(all(rowsum(long$y, long$i) == 1))
  long$private <- sw$private[long$s]
  long$share_D <- sw$share_D[long$s]
  long$share_A <- sw$share_A[long$s]
  long$offer_D <- as.integer(sw$share_D[long$s] > 0)
  long$offer_B <- as.integer(sw$share_B[long$s] > 0)
  long$offer_A <- as.integer(sw$share_A[long$s] > 0)
  long$basque <- st$langhome_basque[long$i]
  long$isec <- st$isec_student[long$i]

  set_size <- tabulate(long$i, nbins = nrow(st))
  note(w, "students in the estimation sample", nrow(st))
  note(w, "schools chosen at least once", length(unique(st$chosen_s)))
  note(w, "choice set size, p10", quantile(set_size, 0.1))
  note(w, "choice set size, median", median(set_size))
  note(w, "choice set size, p90", quantile(set_size, 0.9))
  note(w, "student-school rows", nrow(long))
  note(w, "share attending the nearest school, percent",
       100 * mean(apply(D, 1, which.min) == st$chosen_s))

  students <- st[, c("studentID", "i", "schoolID", "chosen_s", "school_choice_6", "private",
                     "model", "langhome_basque", "isec_student", "dist2school",
                     "home_address_source", "territory")]
  saveRDS(list(long = long, students = students, schools = sw, radius_km = radius_km),
          file.path(output_dir, paste0("v14_long_", w, tag, ".rds")))
}

write.csv(do.call(rbind, log_rows), file.path(output_dir, paste0("v14_build_log", tag, ".csv")), row.names = FALSE)
