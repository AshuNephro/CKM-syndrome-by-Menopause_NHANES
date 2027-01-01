# Build the analysis data file from the public NHANES files (2011-August 2023)
# Input:  none needed; files are downloaded from cdc.gov into the raw folder the first time (85 files)
# Output: ckm_analysis_data.csv, one row per eligible woman (n = 15 899)
# Needs:  R >= 4.1 and the foreign package, which comes with R

library(foreign)
if (!file.exists("01_build_data.R")) stop("Open ckm-menopause-nhanes.Rproj first, or run run_all.R, so that R works in this folder.")
raw_dir <- Sys.getenv("NHANES_DIR", "raw"); dir.create(raw_dir, showWarnings = FALSE, recursive = TRUE)
out_file <- Sys.getenv("CKM_OUT", "ckm_analysis_data.csv")
options(timeout = 600)

# 1. Download and read ------------------------------------------------------------------------------
releases <- data.frame(code = c("G", "H", "I", "P", "L"), year = c(2011, 2013, 2015, 2017, 2021), years_covered = c(2, 2, 2, 3.2, 2),
                       label = c("2011-2012", "2013-2014", "2015-2016", "2017-Mar2020", "Aug2021-Aug2023"))
files <- c("DEMO", "BMX", "BP", "BPQ", "DIQ", "MCQ", "RHQ", "SMQ", "KIQ_U", "TCHOL", "HDL", "TRIGLY", "GHB", "GLU", "BIOPRO", "ALB_CR", "FASTQX")
get_file <- function(code, year, f) {
  if (f == "BP") f <- if (code %in% c("P", "L")) "BPXO" else "BPX"
  path <- file.path(raw_dir, paste0(code, "_", f, ".xpt"))
  if (!file.exists(path)) {
    name <- if (code == "P") paste0("P_", f) else paste0(f, "_", code)
    url <- sprintf("https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/%d/DataFiles/%s.xpt", year, name)
    message("Downloading ", name); tmp <- paste0(path, ".part")
    download.file(url, tmp, mode = "wb", quiet = TRUE); file.rename(tmp, path)
  }
  x <- read.xport(path); names(x) <- toupper(names(x)); x
}
# first of several possible variable names, or NA if none is present
pick <- function(x, ...) { for (v in c(...)) if (v %in% names(x)) return(as.numeric(x[[v]])); rep(NA_real_, nrow(x)) }
is1 <- function(v) !is.na(v) & v == 1
num <- function(v) as.numeric(v)

# compare the downloads with the versions used for the paper; CDC sometimes revises a file
check_files <- function() {
  m <- read.csv("nhanes_source_files.csv"); got <- tools::md5sum(file.path(raw_dir, m$file))
  changed <- m$file[is.na(got) | got != m$md5]
  if (length(changed)) warning("These CDC files differ from the versions used for the paper: ", paste(changed, collapse = ", ")) else cat("All", nrow(m), "CDC files match the versions used for the paper\n")
}

# 2. Equations --------------------------------------------------------------------------------------
# 2021 CKD-EPI creatinine equation, women
egfr_2021 <- function(scr, age) 142 * pmin(scr / 0.7, 1)^-0.241 * pmax(scr / 0.7, 1)^-1.2 * 0.9938^age * 1.012
# PREVENT base equation, 10-year total cardiovascular disease, women (Khan et al, Circulation 2024)
prevent <- function(age, tc, hdl, sbp, dm, smk, egfr, bpmed, statin) {
  clip <- function(v, lo, hi) pmin(pmax(v, lo), hi)
  age <- clip(age, 30, 79); tc <- clip(tc, 130, 320); hdl <- clip(hdl, 20, 100); sbp <- clip(sbp, 90, 180); egfr <- clip(egfr, 15, 140)
  a <- (age - 55) / 10; n <- (tc - hdl) * 0.02586 - 3.5; h <- (hdl * 0.02586 - 1.3) / 0.3
  s1 <- (pmin(sbp, 110) - 110) / 20; s2 <- (pmax(sbp, 110) - 130) / 20; e1 <- (pmin(egfr, 60) - 60) / -15; e2 <- (pmax(egfr, 60) - 90) / -15
  x <- -3.307728 + 0.7939329 * a + 0.0305239 * n - 0.1606857 * h - 0.2394003 * s1 + 0.360078 * s2 + 0.8667604 * dm + 0.5360739 * smk +
    0.6045917 * e1 + 0.0433769 * e2 + 0.3151672 * bpmed - 0.1477655 * statin - 0.0663612 * bpmed * s2 + 0.1197879 * statin * n -
    0.0819715 * a * n + 0.0306769 * a * h - 0.0946348 * a * s2 - 0.27057 * a * dm - 0.078715 * a * smk - 0.1637806 * a * e1
  plogis(x)
}
stopifnot(round(100 * prevent(50, 200, 45, 160, 1, 0, 90, 1, 0), 1) == 14.7)     # published example
# KDIGO risk: 0 low; 1 moderate or high; 2 very high
kdigo <- function(e, u) {
  very <- e < 30 | (e < 45 & u >= 30) | (e < 60 & u >= 300); some <- !very & (e < 60 | u >= 30)
  out <- ifelse(very, 2, ifelse(some, 1, 0)); out[is.na(e) | (is.na(u) & !(e < 30))] <- NA; out[!is.na(e) & e < 30] <- 2; out
}

# 3. One row per woman 20 years or older ------------------------------------------------------------
one_release <- function(code, year, yrs, label) {
  x <- get_file(code, year, "DEMO"); x <- x[x$RIAGENDR == 2 & x$RIDAGEYR >= 20, ]
  for (f in files[-1]) { y <- get_file(code, year, f); x <- merge(x, y[, c("SEQN", setdiff(names(y), names(x)))], by = "SEQN", all.x = TRUE) }
  w <- function(...) { v <- pick(x, ...) * yrs / sum(releases$years_covered); v[is.na(v) | v < 1e-3] <- 0; v }
  sy <- as.matrix(x[, grep("^BPXO?SY[0-9]$", names(x))]); di <- as.matrix(x[, grep("^BPXO?DI[0-9]$", names(x))]); di[!is.na(di) & di < 1] <- NA   # diastolic 0 dropped
  rmean <- function(m) { v <- rowMeans(m, na.rm = TRUE); v[is.nan(v)] <- NA; v }
  cv <- x[, paste0("MCQ160", c("B", "C", "D", "E", "F"))]; any_cv <- rowSums(cv == 1, na.rm = TRUE) > 0; known <- any_cv | rowSums(cv == 1 | cv == 2, na.rm = TRUE) == 5
  dx <- sapply(c("B", "C", "D", "E", "F"), function(k) { v <- pick(x, paste0("MCQ180", k), paste0("MCD180", k)); v[!is.na(v) & v >= 150] <- NA; v })
  age_of <- function(v, top) { v[!is.na(v) & v >= top] <- NA; v }
  fpg <- pick(x, "LBXGLU"); if (code %in% c("G", "H")) fpg <- 1.023 * fpg - 0.5108       # NCHS equation, 2015 change of analyzer (GLU_I)
  sm <- ifelse(x$SMQ020 %in% c(1, 2), as.numeric(x$SMQ020 == 1 & x$SMQ040 %in% c(1, 2)), NA)
  data.frame(seqn = x$SEQN, release = label, strata = paste0(code, x$SDMVSTRA), psu = paste0(code, x$SDMVSTRA, "_", x$SDMVPSU),
    weight_exam = w("WTMEC2YR", "WTMECPRP"), weight_fasting = w("WTSAF2YR", "WTSAFPRP"), weight_blood = if (code == "L") w("WTPH2YR") else w("WTMEC2YR", "WTMECPRP"),
    examined = x$RIDSTATR == 2, pregnant = is1(pick(x, "RIDEXPRG")) | is1(pick(x, "RHD143")), age = x$RIDAGEYR, race1 = x$RIDRETH1, asian = as.integer(x$RIDRETH3 == 6),
    period = pick(x, "RHQ031"), reason = pick(x, "RHD043", "RHD042"), hyst = pick(x, "RHD280"), both_ov = pick(x, "RHQ305"),
    age_last_period = age_of(pick(x, "RHQ060"), 200), age_hysterectomy = age_of(pick(x, "RHQ291"), 150), age_oophorectomy = age_of(pick(x, "RHQ332"), 150),
    bmi = num(x$BMXBMI), waist_cm = num(x$BMXWAIST), sbp_mean = rmean(sy), dbp_mean = rmean(di), hba1c = num(x$LBXGH), fasting_hours = num(x$PHAFSTHR),
    glucose_fasting = fpg, triglycerides_fasting = pick(x, "LBXTR", "LBXTLG"), triglycerides_panel = num(x$LBXSTR), hdl = num(x$LBDHDD), total_cholesterol = num(x$LBXTC),
    egfr_2021 = egfr_2021(num(x$LBXSCR), x$RIDAGEYR), uacr = num(x$URXUMA) / num(x$URXUCR) * 100,
    bp_medication = as.integer(is1(pick(x, "BPQ050A", "BPQ150"))), lipid_medication = as.integer(is1(pick(x, "BPQ100D", "BPQ101D"))),
    diabetes_reported = as.integer(is1(pick(x, "DIQ010")) | is1(pick(x, "DIQ050")) | is1(pick(x, "DIQ070", "DID070"))), current_smoker = sm,
    income_poverty_ratio = num(x$INDFMPIR), education = ifelse(x$DMDEDUC2 < 7, x$DMDEDUC2, NA), cvd = ifelse(known, as.numeric(any_cv), NA),
    age_first_cvd_dx = suppressWarnings(apply(dx, 1, min, na.rm = TRUE)), dialysis = as.integer(is1(pick(x, "KIQ025"))), stringsAsFactors = FALSE)
}
d <- do.call(rbind, lapply(seq_len(nrow(releases)), function(i) one_release(releases$code[i], releases$year[i], releases$years_covered[i], releases$label[i])))
check_files()
d$age_first_cvd_dx[is.infinite(d$age_first_cvd_dx)] <- NA
d <- d[d$examined & !d$pregnant & d$weight_exam > 0, ]; cat("Eligible women:", nrow(d), "\n")

# 4. Menopausal status and surgery, assigned in this order -------------------------------------------
both <- is1(d$both_ov); hy <- is1(d$hyst) | (!is.na(d$reason) & d$reason == 3)
kept <- !is.na(d$both_ov) & d$both_ov == 2; meno <- !is.na(d$period) & d$period == 2 & !is.na(d$reason) & d$reason == 7
early <- !is.na(d$age_last_period) & d$age_last_period < 40
d$group <- ifelse(both, "oophorectomy", ifelse(hy, ifelse(kept, "hysterectomy", "unclassifiable"), ifelse(is1(d$period), "premenopausal",
           ifelse(meno, ifelse(early, "premature_natural", "natural"), "unclassifiable"))))
d$race_ethnicity <- c("Mexican American", "Other Hispanic", "Non-Hispanic White", "Non-Hispanic Black", "Other or multiracial")[d$race1]

# 5. Predicted risk and kidney risk -------------------------------------------------------------------
yes <- function(x) !is.na(x) & x
dm_all <- as.numeric(d$diabetes_reported == 1 | yes(d$hba1c >= 6.5) | yes(d$glucose_fasting >= 126)); dm_a1c <- as.numeric(d$diabetes_reported == 1 | yes(d$hba1c >= 6.5))
risk <- function(dm) prevent(d$age, d$total_cholesterol, d$hdl, d$sbp_mean, dm, d$current_smoker, d$egfr_2021, d$bp_medication, d$lipid_medication)
d$prevent_cvd_10y <- risk(dm_all); d$prevent_cvd_10y_a1c <- risk(dm_a1c)
d$kdigo <- ifelse(d$dialysis == 1, 2, kdigo(d$egfr_2021, d$uacr))

# 6. Save. CKM stage itself is assigned in 02_analysis.R ------------------------------------------------
keep <- c("seqn", "release", "strata", "psu", "weight_exam", "weight_fasting", "weight_blood", "age", "race_ethnicity", "asian", "group", "age_last_period", "age_hysterectomy",
  "age_oophorectomy", "bmi", "waist_cm", "sbp_mean", "dbp_mean", "hba1c", "fasting_hours", "glucose_fasting", "triglycerides_fasting", "triglycerides_panel", "hdl",
  "total_cholesterol", "egfr_2021", "uacr", "bp_medication", "lipid_medication", "diabetes_reported", "current_smoker", "income_poverty_ratio", "education", "prevent_cvd_10y",
  "prevent_cvd_10y_a1c", "kdigo", "cvd", "age_first_cvd_dx", "dialysis")
d <- d[order(match(d$release, releases$label), d$seqn), keep]
d$fasting_hours[yes(d$fasting_hours < 0.5)] <- 0
write.csv(d, out_file, row.names = FALSE, na = ""); cat("Saved", out_file, "\n"); print(table(d$group))

