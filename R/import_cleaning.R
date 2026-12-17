import_data <- function(force = FALSE) {
  cache_path <- here::here("data", "cache", "raw_data.fst")
  if (!force && file.exists(cache_path)) {
    message("Loading from cache. Use force = TRUE to rebuild.")
    return(fst::read_fst(cache_path, as.data.table = TRUE))
  }

  message("Building raw_data.fst and writing to cache.")

  ukhls_raw <- here::here("data", "raw", "ukhls")

  library(data.table)
  library(haven)
  library(purrr)

  waves <- letters[1:13]

  # indall
  vars_indall <- c("pidp", "hidp", "hhorig", "fnspid", "mnspid", "ivfio", "ppid",
                   "pns1pid", "pns2pid", "age_dv", "sex_dv", "gor_dv",
                   "depchl_dv", "intdaty_dv", "intdatm_dv", "intdatd_dv",
                   "mastat_dv", "nchild_dv", "ethn_dv")
  indall <- rbindlist(map(seq_along(waves), function(i) {
    w <- waves[i]

    # wave-prefixed names; pidp has no prefix
    wave_vars <- setdiff(vars_indall, "pidp")
    cols <- c("pidp", paste0(w, "_", c(wave_vars)))
    # haven decodes pre-Stata-14 files as Windows-1252, encoding = latin1 prevents mismatch between labels characters (which will be removed by zap_labels anyway)
    dt <- read_dta(paste0(ukhls_raw, "/", w, "_indall.dta"), encoding = "latin1", col_select = all_of(cols)) |> 
      zap_labels() |> 
      as.data.table()

    # strip wave prefix
    prefix <- paste0(w, "_")
    setnames(dt, \(x) ifelse(startsWith(x, prefix), substr(x, nchar(prefix) + 1, nchar(x)), x))

    dt$wave <- i
    return(dt)
  }), fill = TRUE)
  indall[, pidp := bit64::as.integer64(pidp)]

  # indresp
  vars_indresp <- c("pidp", "hidp", "jbstat", "scsf1", "sclfsato",
                   "fimnlabgrs_dv", "fimnpen_dv", "finnow",
                   "hiqual_dv", "sf12mcs_dv", "sf12pcs_dv")
  indresp <- rbindlist(map(seq_along(waves), function(i) {
    w <- waves[i]

    # wave-prefixed names; scsf1 not in wave 1
    wave_vars <- setdiff(vars_indresp, "pidp")
    if (i == 1) wave_vars <- setdiff(wave_vars, "scsf1")
    cols <- c("pidp", paste0(w, "_", wave_vars))
    dt <- read_dta(paste0(ukhls_raw, "/", w, "_indresp.dta"), col_select = all_of(cols)) |> 
      zap_labels() |> 
      as.data.table()

    # strip wave prefix
    prefix <- paste0(w, "_")
    setnames(dt, \(x) ifelse(startsWith(x, prefix), substr(x, nchar(prefix) + 1, nchar(x)), x))
    dt$wave <- i
    return(dt)
  }), fill = TRUE)
  indresp[, pidp := bit64::as.integer64(pidp)]

  # hhresp (household level, no pidp)
  vars_hhrep <- c("hidp", "fihhmnsben_dv", "hsownd", "tenure_dv")
  hhrep <- rbindlist(map(seq_along(waves), function(i) {
    w <- waves[i]
    # wave-prefixed names, hidp included
    cols <- c(paste0(w, "_", c(vars_hhrep)))
    dt <- read_dta(paste0(ukhls_raw, "/", w, "_hhresp.dta"), col_select = all_of(cols)) |>
      zap_labels() |> 
      as.data.table()
    # strip wave prefix
    prefix <- paste0(w, "_")
    setnames(dt, \(x) ifelse(startsWith(x, prefix), substr(x, nchar(prefix) + 1, nchar(x)), x))
    dt$wave <- i
    return(dt)
  }), fill = TRUE)

  # income: one row per income source (ficode)
  vars_income <- c("pidp", "hidp", "frmnthimp_dv", "ficode")
  income <- rbindlist(map(seq_along(waves), function(i) {
    w <- waves[i]
    cols <- c("pidp", paste0(w, "_", setdiff(vars_income, "pidp")))

    dt <- read_dta(paste0(ukhls_raw, "/", w, "_income.dta"), col_select = all_of(cols)) |>
      zap_labels() |>
      as.data.table()

    prefix <- paste0(w, "_")
    setnames(dt, \(x) ifelse(startsWith(x, prefix), substr(x, nchar(prefix) + 1, nchar(x)), x))

    dt$wave <- i
    dt
  }), fill = TRUE)
  income[, pidp := bit64::as.integer64(pidp)]

  ## income components by ficode
  income[, inc_pp  := fifelse(ficode == 4,  frmnthimp_dv, NA_real_)]
  income[, inc_tu  := fifelse(ficode == 25, frmnthimp_dv, NA_real_)]
  income[, inc_ma  := fifelse(ficode == 26, frmnthimp_dv, NA_real_)]
  income[, inc_fm  := fifelse(ficode == 27, frmnthimp_dv, NA_real_)]
  income[, inc_oth := fifelse(ficode == 38, frmnthimp_dv, NA_real_)]

  ## one row per person-wave: sum components
  income_collapsed <- income[,
    map(.SD, \(x) sum(x, na.rm = TRUE)),
    by = .(pidp, hidp, wave),
    .SDcols = c("inc_pp", "inc_tu", "inc_ma", "inc_fm", "inc_oth")
  ]

  ## benefit receipt: Universal Credit (UC) and legacy benefits, max per household-wave
  income[, benefits_uc := fifelse(ficode == 40, 1L, 0L)]
  income[, benefits_lb := fifelse(ficode %in% c(15L, 16L, 19L, 20L, 22L, 33L), 1L, 0L)]

  benefits_collapsed <- income[,
    .(benefits_uc = max(benefits_uc), benefits_lb = max(benefits_lb)),
    by = .(hidp, wave)
  ]

  raw_data <- merge(indall, indresp, by = c("pidp", "hidp", "wave"), all.x = TRUE)
  raw_data <- merge(raw_data, hhrep, by = c("hidp", "wave"), all.x = TRUE)
  raw_data <- merge(raw_data, income_collapsed, by = c("pidp", "hidp", "wave"), all.x = TRUE)
  raw_data <- merge(raw_data, benefits_collapsed, by = c("hidp", "wave"), all.x = TRUE)

  fst::write_fst(raw_data, cache_path)

  return(raw_data)
}

clean_data <- function(DT) {
  library(data.table)

  if (!is.data.table(DT)) stop("Input must be a data.table")

  # age thresholds
  age_responsible <- 18
  age_seek_employment <- 16
  age_leave_parents <- 18
  age_forced_retirement <- 75
  age_max_dependent <- 17

  # drop UKHLS IEMB 2014-15 sample (hhorig = 8)
  raw_data <- DT[hhorig != 8]

  # partnerid for household income; idmother, idfather = parents' pidp (mnspid, fnspid)
  raw_data[, `:=`(partnerid = ppid, idmother = mnspid, idfather = fnspid)]

  # interview date
  raw_data[, int_date := lubridate::make_date(intdaty_dv, intdatm_dv, intdatd_dv)]

  # age_probe: age with negative codes as NA, for composite variables (employment, partnership)
  # age_dv in UKHLS is coded as 0 for inconsistent ,1 for male and 2 for female
  raw_data[, age_probe := fifelse(age_dv < 0, NA_integer_, as.integer(age_dv))]

  # gender_probe: female (sex_dv 2) recoded to 0, other codes kept
  raw_data[, gender_probe := fcase(sex_dv == 1, 1, 
                                   sex_dv == 2, 0)]
  # has_partner: 1 = has partner, 0 = not
  raw_data[, has_partner := fifelse(partnerid > 0 & !is.na(partnerid), 1L, 0L)]

  # dnc: dependent children in household (depChild: 1 = person is a dependent child)
  raw_data[, depChild := fcase(
    age_probe >= age_max_dependent, 0L,                    # adults: never dependent
    is.na(age_probe) | !depchl_dv %in% 1:2, NA_integer_,   # unknown status
    depchl_dv == 1 & (pns1pid > 0 | pns2pid > 0), 1L,
    default = 0L
  )]
  raw_data[, dnc := sum(depChild), by = .(wave, hidp)]   # NA if any member unknown
  raw_data[, depChild := NULL]

  # age_pension: 1 = at/above state pension age (SPA), 0 = below
  raw_data[, age_pension := fcase(
    # missing age, sex or interview year gives NA, not the default 0L (below SPA)
    is.na(age_probe) | is.na(gender_probe) | is.na(intdaty_dv) |intdaty_dv < 0, NA_integer_,
    # men
    gender_probe == 1 & age_probe >= 66 & intdaty_dv >= 2020,                     1L,
    gender_probe == 1 & age_probe >= 65 & intdaty_dv >= 2009 & intdaty_dv < 2020, 1L,
    # women: phased SPA increase
    gender_probe == 0 & age_probe >= 66 & intdaty_dv >= 2021,                     1L,
    gender_probe == 0 & age_probe >= 65 & intdaty_dv >= 2019 & intdaty_dv < 2021, 1L,
    gender_probe == 0 & age_probe >= 64 & intdaty_dv >= 2018 & intdaty_dv < 2019, 1L,
    gender_probe == 0 & age_probe >= 63 & intdaty_dv >= 2016 & intdaty_dv < 2018, 1L,
    gender_probe == 0 & age_probe >= 62 & intdaty_dv >= 2014 & intdaty_dv < 2016, 1L,
    gender_probe == 0 & age_probe >= 61 & intdaty_dv >= 2012 & intdaty_dv < 2014, 1L,
    gender_probe == 0 & age_probe >= 60 & intdaty_dv >= 2009 & intdaty_dv < 2012, 1L,
    default = 0L
  )]

  # race: 0 = White (ethn_dv 1-4), 1 = Non-white (ethn_dv 5-97)
  raw_data[, race := fcase(ethn_dv < 0, NA_integer_,
                           ethn_dv %in% 1:4, 0L,
                           ethn_dv %in% 5:97, 1L,
                           default = NA_integer_)]

  # les_c3: employment status from jbstat
  raw_data[, les_c3 := fcase(
    jbstat < 0,                            NA_integer_,
    jbstat %in% c(1,2,5,12,13,14,15),      1L, # 1 = employed
    jbstat == 7,                           2L, # 2 = students
    jbstat %in% c(3,6,8,10,11,97,9,4),     3L, # 3 = unemployed or inactive
    default = NA_integer_
  )]
  ## below age to leave home: not at risk of work, so not employed
  raw_data[age_probe < age_leave_parents, les_c3 := 3L]
  ## under 16: student
  raw_data[age_probe < age_seek_employment, les_c3 := 2L]

  # les_c4: les_c3 plus 4 = retired (jbstat 4)
  raw_data[, les_c4 := les_c3]
  raw_data[jbstat == 4, les_c4 := 4L]

  # adultchildflag: 1 = adult child living with a parent
  ## parent age, pension and les_c4, matched on idmother/idfather
  mothers <- raw_data[gender_probe == 0, .(
    wave, hidp,
    idmother       = pidp,
    has_mother     = 1L,
    age_mother     = age_probe,
    pension_mother = age_pension,
    les_c4mother   = les_c4
  )]
  fathers <- raw_data[gender_probe == 1, .(
    wave, hidp,
    idfather       = pidp,
    has_father     = 1L,
    age_father     = age_probe,
    pension_father = age_pension,
    les_c4father   = les_c4
  )]
  raw_data <- merge(raw_data, mothers, by = c("wave", "hidp", "idmother"), all.x = TRUE)
  raw_data <- merge(raw_data, fathers, by = c("wave", "hidp", "idfather"), all.x = TRUE)

  ## Phase 2: set flag to 1
  raw_data[, adultchildflag := as.integer(
    (idmother > 0 | idfather > 0) & between(age_probe, age_max_dependent, age_forced_retirement) & partnerid <= 0
  )]

  ## Phase 3a: back to 0 if parents retired (age_pension == 1 or les_c4 == 4)
  raw_data[pension_mother == 1  & is.na(has_father),  adultchildflag := 0L]
  raw_data[is.na(has_mother) & pension_father == 1,   adultchildflag := 0L]
  raw_data[pension_mother == 1  & pension_father == 1,    adultchildflag := 0L]

  raw_data[les_c4mother == 4L & is.na(has_father),     adultchildflag := 0L]
  raw_data[is.na(has_mother) & les_c4father == 4L,     adultchildflag := 0L]
  raw_data[les_c4mother == 4L & les_c4father == 4L,      adultchildflag := 0L]

  raw_data[les_c4mother == 4L & pension_father == 1,     adultchildflag := 0L]
  raw_data[les_c4father == 4L & pension_mother == 1,     adultchildflag := 0L]

  ## Phase 3b: back to 0 if age gap to parent is 15 years or less
  raw_data[(age_father - age_probe) <= 15 & is.na(has_mother),              adultchildflag := 0L]
  raw_data[is.na(has_father) & (age_mother - age_probe) <= 15,              adultchildflag := 0L]
  raw_data[(age_father - age_probe) <= 15 & (age_mother - age_probe) <= 15, adultchildflag := 0L]

  # house_comp: household composition
  raw_data[, house_comp := fcase(
    has_partner == 1 & dnc == 0,                                                        1L,  # couple, no children
    has_partner == 1 & dnc > 0  & !is.na(dnc),                                         2L,  # couple, children
    has_partner == 0 & (dnc == 0 | age_probe <= age_responsible | adultchildflag == 1), 3L,  # single, no children
    has_partner == 0 & dnc > 0  & !is.na(dnc),                                         4L,  # single, children
    default = NA_integer_
  )]

  # CPI by interview year, for deflation
  cpi_lookup <- c("2009" = 0.879, "2010" = 0.901, "2011" = 0.936, "2012" = 0.960,
                  "2013" = 0.982, "2014" = 0.996, "2015" = 1.000, "2016" = 1.010,
                  "2017" = 1.036, "2018" = 1.060, "2019" = 1.078, "2020" = 1.089,
                  "2021" = 1.116, "2022" = 1.205, "2023" = 1.286, "2024" = 1.329,
                  "2025" = 1.329)
  raw_data[, cpi := cpi_lookup[as.character(intdaty_dv)]]

  # ---- YPNB: Gross personal non-benefit income ----
  # negative sentinel missing codes (e.g. -9, -1) to NA before summing
  sentinel_cols <- c("fimnlabgrs_dv", "fimnpen_dv", "inc_pp", "inc_tu", "inc_ma", "inc_fm", "inc_oth")
  raw_data[, (sentinel_cols) := map(.SD, \(x) fifelse(x < 0, NA_real_, x)), .SDcols = sentinel_cols]

  # NA if every component is NA
  raw_data[, ypnb := fifelse(rowSums(!is.na(.SD)) == 0L, NA_real_, rowSums(.SD, na.rm = TRUE)),
           .SDcols = sentinel_cols]
  raw_data[ypnb < 0, ypnb := 0]
  raw_data[, ypnb := ypnb / cpi]   # deflate to 2015 prices

  # ---- YPNBSP: Partner's gross personal non-benefit income ----
  # partner's ypnb, linked on wave, hidp and partnerid
  ypnb_lookup <- raw_data[, .(pidp, wave, hidp, ypnbsp = ypnb)]
  raw_data <- merge(raw_data, ypnb_lookup,
                    by.x = c("wave", "hidp", "partnerid"),
                    by.y = c("wave", "hidp", "pidp"),
                    all.x = TRUE)
  # ypnbsp is already in 2015 prices (copy of ypnb): no second CPI division

  # ---- OECD modified equivalence scale (moecd_eq) ----
  raw_data[, depChild_013 := fcase(
    age_probe >= 0 & age_probe <= 13, 1L,
    is.na(age_probe) | !depchl_dv %in% 1:2, NA_integer_,
    default = 0L
  )]
  raw_data[, depChild_1418 := fcase(
    age_probe >= 14 & age_probe <= 18, 1L,
    is.na(age_probe) | !depchl_dv %in% 1:2, NA_integer_,
    default = 0L
  )]
  raw_data[, c("dnc013", "dnc1418") := .(sum(depChild_013), sum(depChild_1418)), by = .(wave, hidp)]
  raw_data[, c("depChild_013", "depChild_1418") := NULL]

  raw_data[, moecd_eq := fcase(
    house_comp == 1L, 1.5,
    house_comp == 2L, 0.3 * dnc013 + 0.5 * dnc1418 + 1.5,
    house_comp == 3L, 1.0,
    house_comp == 4L, 0.3 * dnc013 + 0.5 * dnc1418 + 1.0,
    default = NA_real_
  )]
  raw_data[, c("dnc013", "dnc1418") := NULL]

  # ---- YHHNB: Equivalised household non-benefit income ----
  # ypnb already in 2015 prices: no further CPI division here
  # (do-file line 391 divides yhhnb by CPI again: double-deflation bug)
  raw_data[, yhhnb := fcase(
    house_comp %in% c(1L, 2L), ypnb + fifelse(is.na(ypnbsp), 0, ypnbsp),
    house_comp %in% c(3L, 4L), ypnb,
    default = NA_real_
  ) / moecd_eq]
  raw_data[, log_income := asinh(yhhnb)]

  # ---- HOME OWNERSHIP ----
  raw_data[, home_owner := fcase(
    tenure_dv < 0,                        NA_integer_,
    tenure_dv >= 1 & tenure_dv <= 2,      1L,
    tenure_dv %in% c(3L, 4L, 5L, 6L, 7L), 0L,
    tenure_dv == 8L & hsownd == 97,       NA_integer_,
    default = NA_integer_
  )]

  # ---- ECONOMIC BENEFITS ----
  raw_data[, econ_benefits := fcase(
    fihhmnsben_dv > 0 & !is.na(fihhmnsben_dv), 1L,
    fihhmnsben_dv == 0,                         0L,
    default = NA_integer_
  )]
  raw_data[benefits_uc == 1L, econ_benefits := 1L]

  # ---- FINANCIAL DISTRESS ----
  raw_data[finnow < 0, finnow := NA_integer_]
  raw_data[, econ_dist := finnow]

  ## main exposure: 1 = in financial distress, 0 = not
  raw_data[, econ_dist_bin := fcase(
    econ_dist %in% 1:3, 0L,
    econ_dist %in% 4:5, 1L,
    default = NA_integer_
  )]
  raw_data[, econ_dist_bin_fact := as.factor(econ_dist_bin)]

  # ---- Final recodes ----
  # employment status; long-term sick (jbstat 8) takes priority over les_c4
  raw_data[, econ_emp := fcase(
    jbstat == 8,  "Long-term sick",
    les_c4 == 1L, "Employed or self-employed",
    les_c4 == 2L, "Student",
    les_c4 == 3L, "Not employed (at risk of work)",
    les_c4 == 4L, "Retired",
    default = NA_character_
  )]

  # 0 = employed, 1 = not employed
  raw_data[, econ_emp_bin := fcase(
    econ_emp == "Employed or self-employed", 0L,
    !is.na(econ_emp),                        1L,
    default = NA_integer_
  )]

  # sensitivity exposure, labour force only: students and retired NA (not at risk of work)
  raw_data[, econ_emp_bin_narrow := fcase(
    econ_emp == "Employed or self-employed",                             0L,
    econ_emp %in% c("Not employed (at risk of work)", "Long-term sick"), 1L,
    default = NA_integer_
  )]

  # factors only after all integer recodes
  raw_data[, les_c3 := factor(les_c3, levels = 1:3,
    labels = c("Employed or self-employed", "Student", "Not employed"))]
  raw_data[, les_c4 := factor(les_c4, levels = 1:4,
    labels = c("Employed or self-employed", "Student", "Not employed", "Retired"))]
  raw_data[, race := factor(race, levels = c(0L, 1L), labels = c("White", "Non-white"))]
  raw_data[, home_owner := factor(home_owner, levels = c(0L, 1L), labels = c("Renter", "Owner"))]
  raw_data[, econ_benefits := factor(econ_benefits, levels = c(0L, 1L), labels = c("No benefits", "Benefits"))]

  # sex_dv: 0/1 gender_probe replaces the 1/2 coding; rows with missing sex (NA, -9, 0) dropped
  raw_data[, sex_dv := factor(gender_probe, levels = c(0, 1), labels = c("Female", "Male"))]
  raw_data <- raw_data[!is.na(gender_probe)]

  # age_dv: overwrite with age_probe (original has negative missing codes)
  raw_data[, age_dv := age_probe]

  # gor_dv: -9 to NA, then fill missing region within person, forward then backward
  raw_data[gor_dv == -9, gor_dv := NA_integer_]
  setorder(raw_data, pidp, wave)
  raw_data[, gor_dv := nafill(nafill(gor_dv, type = "locf"), type = "nocb"), by = pidp]
  gor_labels <- c("North East", "North West", "Yorkshire and the Humber", "East Midlands", "West Midlands",
                  "East of England", "London", "South East", "South West", "Wales", "Scotland", "Northern Ireland")
  raw_data[, gor_dv_fact := factor(gor_dv, levels = 1:12, labels = gor_labels)]

  # marital status (mastat_dv): partnered (1) vs not partnered (0)
  # negatives and 0 "Child under 16" become NA (no adult marital status), then dropped.
  ## partnered     = Married (2), Same-sex civil partnership (3), Living as couple (10)
  ## not partnered = Single/never married (1), Separated but legally married (4),
  ##                 Divorced (5), Widowed (6), Separated from civil partner (7),
  ##                 Former civil partner (8), Surviving civil partner (9)
  raw_data[, mastat_dv := fifelse(mastat_dv %in% c(2L, 3L, 10L), 1L,
                            fifelse(mastat_dv %in% c(1L, 4L, 5L, 6L, 7L, 8L, 9L), 0L, NA_integer_))]
  raw_data <- raw_data[!is.na(mastat_dv)]
  # factor so mice's logreg method matches the variable type
  raw_data[, mastat_dv := factor(mastat_dv, levels = c(0L, 1L), labels = c("Not partnered", "Partnered"))]

  # negative missing codes to NA
  raw_data[sf12mcs_dv < 0, sf12mcs_dv := NA_integer_]
  raw_data[sf12pcs_dv < 0, sf12pcs_dv := NA_integer_]
  raw_data[hiqual_dv < 0, hiqual_dv := NA_integer_]

  # drop cleaning intermediates and unused raw variables
  raw_data[, c("age_probe", "gender_probe", "has_partner", "age_pension",
               "idmother", "has_mother", "age_mother", "pension_mother", "les_c4mother",
               "idfather", "has_father", "age_father", "pension_father", "les_c4father",
               "partnerid", "adultchildflag",
               "jbstat", "cpi", "yhhnb", "ypnbsp", "ypnb", "moecd_eq", "house_comp",
               "hsownd", "tenure_dv", "depchl_dv", "nchild_dv",
               "intdaty_dv", "intdatm_dv", "intdatd_dv", "sclfsato", "finnow",
               "fimnpen_dv", "fimnlabgrs_dv", "scsf1", "inc_pp", "inc_tu", "inc_ma",
               "inc_fm", "inc_oth", "benefits_uc", "benefits_lb", "fihhmnsben_dv", "ethn_dv") := NULL]
  return(raw_data)
}

preproc_data <- function(DT) {
  library(data.table)

  if (!is.data.table(DT)) stop("Input must be a data.table")

  # ---- 1. Working age (25-64), analysis columns ----
  cols_to_keep <- c("pidp", "wave",
                    "sf12mcs_dv", "sf12pcs_dv", "log_income",
                    "econ_emp_bin", "econ_dist", "econ_dist_bin", "econ_dist_bin_fact", "econ_benefits", "gor_dv_fact",
                    "gor_dv", "mastat_dv", "home_owner", "dnc", "age_dv",
                    "race", "sex_dv", "hiqual_dv")
  DT <- DT[age_dv >= 25 & age_dv <= 64, ..cols_to_keep]
  DT[, response := 1L]

  # ---- 2. Balanced panel: all pidp x wave combinations ----
  grid     <- CJ(pidp = unique(DT$pidp), wave = sort(unique(DT$wave)))
  pop_data <- merge(grid, DT, by = c("pidp", "wave"), all.x = TRUE)
  pop_data[is.na(response), response := 0L]
  setorder(pop_data, pidp, wave)

  # time-invariant: first observed value per person, on every row (fills response = 0 rows)
  time_inv <- c("sex_dv", "race", "hiqual_dv")
  pop_data[, (time_inv) := map(.SD, \(x) x[!is.na(x)][1L]), by = pidp, .SDcols = time_inv]
  # collapse UKHLS hiqual_dv codes: 1-2 (degree/other higher degree) = High,
  # 3-5 (A-level/GCSE/other qualification) = Medium, 9 (no qualification) = Low
  pop_data[, hiqual_dv_fact := factor(fcase(
    hiqual_dv %in% 1:2, "High",
    hiqual_dv %in% 3:5, "Medium",
    hiqual_dv == 9L,    "Low"
  ), levels = c("High", "Medium", "Low"))]

  # ---- 3. Recodes ----
  pop_data[, dnc_fact := factor(fcase(
    is.na(dnc), NA_character_,
    dnc == 0L,  "Zero",
    dnc == 1L,  "One",
    default    = "Two or more"
  ), levels = c("Zero", "One", "Two or more"))]
  pop_data[, econ_emp_bin_fact := as.factor(econ_emp_bin)]
  # sex_dv is already a factor (clean_data)
  pop_data[, sex_dv_fact := sex_dv]

  # ---- 4. Final columns ----
  final_cols <- c("pidp", "wave", "response", "race",
                  "sf12mcs_dv", "sf12pcs_dv", "log_income",
                  "econ_emp_bin", "econ_emp_bin_fact", "econ_dist", 
                  "econ_dist_bin", "econ_dist_bin_fact", "econ_benefits",
                  "gor_dv", "mastat_dv", "home_owner", "dnc", "dnc_fact", "age_dv",
                  "sex_dv_fact", "hiqual_dv_fact", "gor_dv_fact")

  pop_data[, ..final_cols]
}
