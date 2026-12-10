################################################################################
# v14 step 7: descriptive tables for the paper, on the v14 estimation sample.
#   - distance from the home to the nearest school offering each combination of
#     network and language model, by territory (Section 2);
#   - summary statistics of students, schools and choice sets, by wave;
#   - students by the network and language model of their school and the
#     language spoken at home;
#   - schools by network and by the language models they offer.
#
# Run from Scripts/v14_school_level:  Rscript R/07_descriptives.R
# Produces: Output/v14_desc_*.csv
################################################################################

source("R/00_functions.R")
data_file <- Sys.getenv("V14_DATA", "../replication/mnl_clean_variables_v2.rds")
waves <- c(2015, 2017)
dat <- lapply(waves, function(w) readRDS(sprintf("Output/v14_long_%d.rds", w)))
names(dat) <- waves

recode_territory <- function(x) {
  key <- c("1" = "Alava", "2" = "Bizkaia", "3" = "Gipuzkoa", "ARA" = "Alava", "BIZ" = "Bizkaia", "GIP" = "Gipuzkoa")
  unname(key[as.character(x)])
}

# School-by-type register from the 2 ESO census (a school appears once for each
# network-model combination in which it has students).
raw <- as.data.frame(readRDS(data_file))
eso <- raw[!is.na(raw$analysis_stage) & raw$analysis_stage == "ESO" &
           !is.na(raw$schoolID) & !is.na(raw$school_lat) & !is.na(raw$school_choice_6), ]
register <- unique(eso[, c("academic_year_end", "schoolID", "school_lat", "school_lon", "school_choice_6")])

types <- c("PuD", "PrD", "PuA", "PrA")
nearest <- do.call(rbind, lapply(waves, function(w) {
  st <- dat[[as.character(w)]]$students
  home <- raw[match(st$studentID, raw$studentID) , c("home_lat", "home_lon")]
  # studentID is unique within the file; check the match is exact
  stopifnot(!any(is.na(home$home_lat)))
  out <- data.frame(wave = w, territory = recode_territory(st$territory))
  for (t in types) {
    r <- register[register$academic_year_end == w & register$school_choice_6 == t, ]
    D <- sapply(seq_len(nrow(r)), function(k) haversine_km(home$home_lat, home$home_lon, r$school_lat[k], r$school_lon[k]))
    out[[paste0("d_", t)]] <- apply(D, 1, min)
  }
  out
}))
summ <- function(x) c(median = median(x), p90 = unname(quantile(x, 0.9)))
tab1 <- do.call(rbind, lapply(c(sort(unique(nearest$territory)), "All"), function(tr) {
  z <- if (tr == "All") nearest else nearest[nearest$territory == tr, ]
  data.frame(territory = tr, n = nrow(z),
    public_D_median = median(z$d_PuD), public_D_p90 = quantile(z$d_PuD, 0.9),
    private_D_median = median(z$d_PrD), private_D_p90 = quantile(z$d_PrD, 0.9),
    public_A_median = median(z$d_PuA), private_A_median = median(z$d_PrA))
}))
write.csv(tab1, "Output/v14_desc_nearest_by_territory.csv", row.names = FALSE)
print(tab1, digits = 3)

# Summary statistics by wave
stats <- do.call(rbind, lapply(waves, function(w) {
  d <- dat[[as.character(w)]]; st <- d$students; L <- d$long; sc <- d$schools
  set_size <- tabulate(L$i)
  nearest_s <- tapply(seq_len(nrow(L)), L$i, function(r) L$s[r][which.min(L$dist[r])])
  chosen_d <- L$dist[L$y == 1][order(L$i[L$y == 1])]
  st <- st[order(st$i), ]
  n_models <- (sc$share_D > 0) + (sc$share_B > 0) + (sc$share_A > 0)
  data.frame(wave = w, quantity = c(
    "students", "schools", "choice set, median", "choice set, p10", "choice set, p90",
    "distance to school attended, mean", "distance, median", "distance, p10", "distance, p90",
    "attend nearest school, share", "SES mean", "SES sd", "SES p10", "SES p90",
    "Basque at home, share", "home at full address, share", "attend private school, share",
    "attend model D, share", "attend model B, share", "attend model A, share",
    "schools private, share", "schools offering D", "schools offering B", "schools offering A",
    "schools offering more than one model", "school share D, mean", "school share A, mean",
    "students per school, median"),
    value = c(nrow(st), nrow(sc), median(set_size), quantile(set_size, 0.1), quantile(set_size, 0.9),
      mean(chosen_d), median(chosen_d), quantile(chosen_d, 0.1), quantile(chosen_d, 0.9),
      mean(nearest_s == st$chosen_s), mean(st$isec_student), sd(st$isec_student),
      quantile(st$isec_student, 0.1), quantile(st$isec_student, 0.9),
      mean(st$langhome_basque), mean(st$home_address_source == "admision_home_address"),
      mean(st$private), mean(st$model == "D"), mean(st$model == "B"), mean(st$model == "A"),
      mean(sc$private), sum(sc$share_D > 0), sum(sc$share_B > 0), sum(sc$share_A > 0),
      sum(n_models > 1), mean(sc$share_D), mean(sc$share_A), median(sc$n_students_2eso)))
}))
write.csv(stats, "Output/v14_desc_summary.csv", row.names = FALSE)
print(reshape(stats, idvar = "quantity", timevar = "wave", direction = "wide"), digits = 4)

# Students by network x model and language at home, both waves
st_all <- do.call(rbind, lapply(dat, function(d) d$students))
tab_lang <- as.data.frame.matrix(table(st_all$school_choice_6, st_all$langhome_basque))
names(tab_lang) <- c("spanish_home", "basque_home")
tab_lang$type <- rownames(tab_lang)
tab_lang$n <- tab_lang$spanish_home + tab_lang$basque_home
tab_lang$share <- tab_lang$n / sum(tab_lang$n)
write.csv(tab_lang, "Output/v14_desc_type_by_language.csv", row.names = FALSE)
print(tab_lang)

# Schools by network and number of language models offered
sc_all <- do.call(rbind, lapply(dat, function(d) d$schools))
sc_all$n_models <- (sc_all$share_D > 0) + (sc_all$share_B > 0) + (sc_all$share_A > 0)
tab_sc <- as.data.frame.matrix(table(ifelse(sc_all$private == 1, "private", "public"), sc_all$n_models))
write.csv(cbind(network = rownames(tab_sc), tab_sc), "Output/v14_desc_schools_models.csv", row.names = FALSE)
print(tab_sc)
# Mean shares by network
agg <- aggregate(cbind(share_D, share_B, share_A, n_students_2eso) ~ private, data = sc_all, FUN = mean)
write.csv(agg, "Output/v14_desc_schools_shares.csv", row.names = FALSE)
print(agg)
# Model D share among students by home language and network
st_all$net <- ifelse(st_all$private == 1, "private", "public")
print(with(st_all, tapply(model == "D", list(net, langhome_basque), mean)))
