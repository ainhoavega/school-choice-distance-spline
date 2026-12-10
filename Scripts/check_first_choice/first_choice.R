# Run from Scripts/check_first_choice. Inputs: ../v2/Data/rebuilt_original_database_dist.rds (override with V14_REBUILT) and ../v14_school_level/Output/v14_long_<wave>.rds.
# Share of applicants admitted to their first-choice school, estimation sample of v14
rb <- readRDS(Sys.getenv("V14_REBUILT", "../v2/Data/rebuilt_original_database_dist.rds"))
norm <- function(x) { x <- trimws(as.character(x)); x <- sub("[.]0$", "", x); x[x == ""] <- NA; ifelse(is.na(x), NA, sprintf("%06d", suppressWarnings(as.integer(x)))) }
out <- list()
for (w in c(2015, 2017)) {
  L <- readRDS(sprintf("../v14_school_level/Output/v14_long_%d.rds", w))
  st <- L$students
  r <- rb[rb$academic_year_end == w, ]
  r <- r[match(st$studentID, r$studentID), ]
  st$level <- r$admision_desc_abr_012
  st$opc1 <- norm(r$admision_opc1_cod_cav_centro); st$opc2 <- norm(r$admision_opc2_cod_cav_centro); st$opc3 <- norm(r$admision_opc3_cod_cav_centro)
  st$adj <- norm(r$admision_adj_cod_cav_centro)
  st$sch <- norm(st$schoolID)
  st$dom <- suppressWarnings(as.numeric(sub(",", ".", r$admision_criterio_domicilio)))
  st$fam <- suppressWarnings(as.numeric(sub(",", ".", r$admision_criterio_familiar)))
  st$applied <- !is.na(st$opc1) & grepl("ESO", st$level) & grepl("^1", st$level)
  a <- st[st$applied, ]
  cat("\n===", w, "===\n")
  cat("students", nrow(st), "| any admission record", sum(!is.na(st$opc1)), "| applied to 1st ESO", nrow(a), sprintf("(%.1f%%)", 100*mean(st$applied)), "\n")
  cat("code match check: enrolled == assigned", sprintf("%.1f%%", 100*mean(a$sch == a$adj, na.rm=TRUE)), "| assigned missing", sum(is.na(a$adj)), "\n")
  nopt <- 1 + (!is.na(a$opc2)) + (!is.na(a$opc3))
  cat("options listed: 1/2/3 =", paste(sprintf("%.1f%%", 100*prop.table(table(factor(nopt, 1:3)))), collapse=" / "), "\n")
  cat("assigned to 1st choice", sprintf("%.1f%%", 100*mean(a$adj == a$opc1, na.rm=TRUE)),
      "| 2nd", sprintf("%.1f%%", 100*mean(a$adj == a$opc2 & a$adj != a$opc1, na.rm=TRUE)),
      "| 3rd", sprintf("%.1f%%", 100*mean(a$adj == a$opc3 & a$adj != a$opc1 & a$adj != a$opc2, na.rm=TRUE)), "\n")
  cat("enrolled in 1st choice (Matricula, 2nd ESO)", sprintf("%.1f%%", 100*mean(a$sch == a$opc1, na.rm=TRUE)), "\n")
  a$first <- a$adj == a$opc1
  g <- function(lab, f) { t <- tapply(a$first, f, function(x) round(100*mean(x, na.rm=TRUE), 1)); n <- table(f); cat(lab, paste(names(t), t, paste0("(n=", n, ")"), collapse="; "), "\n") }
  g("by number of options listed:", nopt)
  g("by network enrolled:", ifelse(a$private == 1, "private", "public"))
  g("by Basque at home:", a$langhome_basque)
  q <- cut(a$isec_student, quantile(st$isec_student, 0:5/5), include.lowest = TRUE, labels = paste0("Q", 1:5))
  g("by SES quintile:", q)
  cat("non-applicants by network: private share", sprintf("%.1f%%", 100*mean(st$private[!st$applied] == 1)), "| applicants private share", sprintf("%.1f%%", 100*mean(a$private == 1)), "\n")
  out[[as.character(w)]] <- data.frame(wave = w, studentID = a$studentID, private = a$private, basque = a$langhome_basque, isec = a$isec_student,
                                       nopt = nopt, first_choice = a$first, enrolled_first = a$sch == a$opc1)
}
saveRDS(do.call(rbind, out), "first_choice_applicants.rds")
