# CKM stage by menopausal status and gynecologic surgery in US women, NHANES 2011-August 2023
# Criteria adapted from the 2026 AHA/ACC/ADA/ASN CKM guideline
#
# Input:  ckm_analysis_data.csv (made by 01_build_data.R)
# Output: Table_1.html, Table_2_all_models.html, Table_3_age_standardized.html, Figure_1.pdf and .png, results.txt, ckm_stages.csv
# Needs:  R >= 4.1 and the survey package
#
# SURVEY WEIGHTS follow the NCHS rule: use the weight of the variable collected on the fewest people.
#   CKM staging uses fasting triglycerides and fasting glucose -> weight_fasting (WTSAF2YR, WTSAFPRP)
#   Clinical cardiovascular disease (stage 4) needs no blood test -> weight_exam (WTMEC2YR, WTMECPRP)
#   Sensitivity analysis adding nonfasting women uses routine-panel triglycerides -> weight_blood (exam weight; WTPH2YR in 2021-2023)
#   All are pooled over 11.2 years: weight x 2/11.2 per 2-year release, x 3.2/11.2 for 2017-March 2020.

library(survey)
options(survey.lonely.psu = "certainty", width = 130)

# 0. Data ----------------------------------------------------------------------------------------
if (!file.exists("02_analysis.R")) stop("Open ckm-menopause-nhanes.Rproj first, or run run_all.R, so that R works in this folder.")
d <- read.csv(Sys.getenv("CKM_OUT", "ckm_analysis_data.csv"), stringsAsFactors = FALSE)
stopifnot(nrow(d) == 15899, c("weight_exam", "weight_fasting", "weight_blood") %in% names(d))
out_dir <- Sys.getenv("CKM_OUTPUT", "."); dir.create(out_dir, showWarnings = FALSE)
sink(file.path(out_dir, "results.txt"), split = TRUE)
cat("Eligible women:", nrow(d), "\n")

# 1. CKM staging (the steps match "How Each Woman Was Staged" in Supplement 1) ------------------------
yes <- function(x) !is.na(x) & x
# Step 1. Staging sample: fasting weight above 0 and fasted 8 to <24 hours; all measurements present (checked at the end)
fs   <- d$weight_fasting > 0 & yes(d$fasting_hours >= 8 & d$fasting_hours < 24)
# Step 2. Components
as_  <- d$asian == 1                                                        # lower body size cutoffs if Asian
waist <- yes(d$waist_cm >= ifelse(as_, 80, 88))                             # high waist circumference
adip <- yes(d$bmi >= ifelse(as_, 23, 25)) | waist                           # excess adiposity
dm   <- d$diabetes_reported == 1 | yes(d$hba1c >= 6.5) | yes(d$glucose_fasting >= 126)                            # diabetes
prediab <- yes(d$hba1c >= 5.7 & d$hba1c < 6.5) | yes(d$glucose_fasting >= 100 & d$glucose_fasting < 126)          # prediabetes
htn  <- yes(d$sbp_mean >= 130) | yes(d$dbp_mean >= 80) | d$bp_medication == 1                                     # hypertension
htg  <- yes(d$triglycerides_fasting >= 150)                                 # hypertriglyceridemia
mets <- (waist + yes(d$hdl < 50) + htg + htn + (yes(d$glucose_fasting >= 100) | dm)) >= 3                         # metabolic syndrome, 3 of 5
ckd_mod <- yes(d$kdigo == 1); ckd_vhigh <- yes(d$kdigo == 2)                # KDIGO moderate/high; very high (or dialysis)
prevent20 <- yes(d$prevent_cvd_10y >= 0.20)                                 # 10-year PREVENT risk 20% or higher
# Step 3. Highest stage met: check stage 4 first, then 3, 2, 1, and 0. Within a stage, any one criterion is enough (OR, not AND)
stage4 <- yes(d$cvd == 1)
stage3 <- ckd_vhigh | prevent20
stage2 <- htn | htg | mets | dm | ckd_mod
stage1 <- adip | prediab
stage  <- ifelse(stage4, 4, ifelse(stage3, 3, ifelse(stage2, 2, ifelse(stage1, 1, 0))))
need <- c("bmi","waist_cm","hba1c","glucose_fasting","triglycerides_fasting","hdl","total_cholesterol","sbp_mean","dbp_mean",
          "egfr_2021","uacr","current_smoker","cvd")
stage[!(fs & complete.cases(d[, need]))] <- NA
# Step 4. Stage 0 also needs normal lipids: see d$lip in section 2 (HDL <50, total cholesterol >=240, or cholesterol medication)

# Sensitivity staging: all women with a blood test; triglycerides >=150 mg/dL if fasting 8 h or longer, >=175 otherwise; hemoglobin A1c only
fast8 <- yes(d$fasting_hours >= 8); dmb <- d$diabetes_reported == 1 | yes(d$hba1c >= 6.5)
htgb <- yes(d$triglycerides_panel >= ifelse(fast8, 150, 175)); metb <- (waist + yes(d$hdl < 50) + htgb + htn + (yes(d$hba1c >= 5.7) | dmb)) >= 3
stageb <- ifelse(yes(d$cvd == 1), 4, ifelse(yes(d$kdigo == 2) | yes(d$prevent_cvd_10y_a1c >= 0.20), 3,
          ifelse(htn | htgb | metb | dmb | yes(d$kdigo == 1), 2, ifelse(adip | yes(d$hba1c >= 5.7 & d$hba1c < 6.5), 1, 0))))
stageb[!(d$weight_blood > 0 & complete.cases(d[, c(setdiff(need, c("glucose_fasting", "triglycerides_fasting")), "triglycerides_panel")]))] <- NA

# 2. Groups, samples, outcomes --------------------------------------------------------------------
lev <- c("premenopausal", "natural", "premature_natural", "hysterectomy", "oophorectomy")
d$grp <- factor(ifelse(d$group %in% lev, d$group, NA), levels = lev); d$stage <- stage
S  <- !is.na(d$grp) & !is.na(d$stage)                    # staging sample, weight_fasting
C4 <- !is.na(d$grp) & !is.na(d$cvd)                      # cardiovascular disease sample, weight_exam
d$any <- as.numeric(d$stage >= 1); d$st2 <- as.numeric(d$stage >= 2); d$adv <- as.numeric(d$stage >= 3); d$cvd1 <- d$cvd   # CKM syndrome = stages 1-4; advanced = stages 3-4
d$grp3 <- ifelse(is.na(d$grp), NA, ifelse(d$grp == "premenopausal", "premenopausal", "after_menopause_or_surgery"))
d$lip <- as.numeric(yes(d$stage == 0) & (yes(d$hdl < 50) | yes(d$total_cholesterol >= 240) | d$lipid_medication == 1))  # not stage 0
d$race <- relevel(factor(d$race_ethnicity), ref = "Non-Hispanic White"); d$rel <- factor(d$release)
d$edu <- factor(ifelse(d$education <= 2, 1, d$education - 1))
B2 <- !is.na(d$grp) & !is.na(stageb); d$any_b <- as.numeric(stageb >= 1); d$st2_b <- as.numeric(stageb >= 2); d$adv_b <- as.numeric(stageb >= 3)
ses <- !is.na(d$income_poverty_ratio) & !is.na(d$edu) & !is.na(d$current_smoker)
post <- d$grp %in% lev[-1]
cat("\nUnclassifiable menopausal status:", sum(is.na(d$grp)), "\n")
cat("Staging: fasting subsample", sum(fs), "| unclassifiable", sum(fs & is.na(d$grp)), "| incomplete", sum(fs & !is.na(d$grp) & is.na(d$stage)), "| analyzed", sum(S), "\n")
print(table(d$grp[S]))
cat("Cardiovascular disease: unknown", sum(!is.na(d$grp) & is.na(d$cvd)), "| analyzed", sum(C4), "| events", sum(d$cvd1[C4]), "\n"); print(table(d$grp[C4]))

# one row per woman: stage (NA if not staged) and which analyses she is in; lipids_only = 1 means no stage is assigned
write.csv(data.frame(seqn = d$seqn, ckm_stage = ifelse(d$lip == 1, NA, d$stage), lipids_only = d$lip, in_staging = as.numeric(S), in_cvd = as.numeric(C4)),
          file.path(out_dir, "ckm_stages.csv"), row.names = FALSE, na = "")

# 3. Estimators -----------------------------------------------------------------------------------
design <- function(x, w) svydesign(ids = ~psu, strata = ~strata, weights = as.formula(paste0("~", w)), data = x, nest = TRUE)
DES <- list(weight_fasting = design(d, "weight_fasting"), weight_exam = design(d, "weight_exam"), weight_blood = design(d, "weight_blood"))
# percentage, logit 95% CI, and the NCHS presentation standard (Korn-Graubard interval); flag = TRUE means unreliable
prev <- function(keep, y, w) {
  ds <- DES[[w]]; s <- subset(update(ds, yy = y), keep); df <- degf(ds); n <- sum(keep)
  p <- svyciprop(~yy, s, method = "logit", df = df); ci <- as.numeric(confint(p)); se <- as.numeric(SE(svymean(~yy, s))); q <- as.numeric(p)
  ne <- min(n, q * (1 - q) / se^2 * (qt(.975, n - 1) / qt(.975, df))^2); x <- q * ne
  wd <- qbeta(.975, x + 1, ne - x) - qbeta(.025, x, ne - x + 1)
  data.frame(pct = 100 * q, lo = 100 * ci[1], hi = 100 * ci[2], flag = ne < 30 | wd >= .30 | (wd > .05 & wd / q > 1.30), n = n)
}
f1 <- function(r) sprintf("%.1f (%.1f-%.1f)%s", r$pct, r$lo, r$hi, ifelse(r$flag, "*", ""))
rcs_basis <- function(x, k) { f <- function(a) pmax(a, 0)^3; n <- length(k)     # Harrell restricted cubic spline, 5 knots
  cbind(x, sapply(1:(n - 2), function(j) (f(x - k[j]) - f(x - k[n-1]) * (k[n] - k[j]) / (k[n] - k[n-1]) +
    f(x - k[n]) * (k[n-1] - k[j]) / (k[n] - k[n-1])) / (k[n] - k[1])^2)) }
knots <- function(x) quantile(x, c(.05, .275, .5, .725, .95))
pr <- function(keep, outcome, ref, w, linear = FALSE, extra = NULL, gvar = "grp") {
  x <- d; x$g <- droplevels(relevel(factor(x[[gvar]]), ref = ref)); x$y <- x[[outcome]]
  B <- rcs_basis(x$age, knots(x$age[keep])); for (i in 1:4) x[[paste0("a", i)]] <- B[, i]
  ds <- design(x, w); s <- subset(ds, keep); s$variables$g <- droplevels(s$variables$g); s$variables$rel <- droplevels(s$variables$rel)
  rhs <- c("g", if (linear) "age" else paste0("a", 1:4), "race", "rel", extra)
  m <- svyglm(as.formula(paste("y ~", paste(rhs, collapse = "+"))), design = s, family = quasipoisson()); tidy(m, degf(ds), sum(keep))
}
tidy <- function(m, df, n) { i <- grep("^g", names(coef(m))); b <- coef(m)[i]; se <- sqrt(diag(vcov(m)))[i]; t <- qt(.975, df)
  data.frame(group = sub("^g", "", names(b)), ratio = exp(b), lo = exp(b - t * se), hi = exp(b + t * se), P = 2 * pt(-abs(b / se), df), n = n, row.names = NULL) }
f2 <- function(r) sprintf("%.2f (%.2f-%.2f)", r$ratio, r$lo, r$hi)
say <- function(title, r) { cat("\n", title, " [n = ", r$n[1], "]\n", sep = ""); print(data.frame(group = r$group, ratio = f2(r), P = signif(r$P, 2)), row.names = FALSE) }

# 4. Percentages ----------------------------------------------------------------------------------
pct <- lapply(lev, function(g) { k <- S & d$grp %in% g; k4 <- C4 & d$grp %in% g
  st <- function(s) prev(k, as.numeric(d$stage == s), "weight_fasting")
  list(n = sum(k), age = weighted.mean(d$age[k], d$weight_fasting[k]), `0` = prev(k, as.numeric(d$stage == 0 & d$lip == 0), "weight_fasting"),
       lip = prev(k, d$lip, "weight_fasting"), `1` = st(1), `2` = st(2), `3` = st(3), `4` = st(4), any = prev(k, d$any, "weight_fasting"), ge2 = prev(k, d$st2, "weight_fasting"), adv = prev(k, d$adv, "weight_fasting"),
       n4 = sum(k4), age4 = weighted.mean(d$age[k4], d$weight_exam[k4]), cvd = prev(k4, d$cvd1, "weight_exam")) })
names(pct) <- lev
row_of <- function(key) vapply(pct, function(p) f1(p[[key]]), "")
tab <- rbind(n = vapply(pct, function(p) as.character(p$n), ""), `Mean age, y` = sprintf("%.1f", vapply(pct, function(p) p$age, 0)),
  `Stage 0` = row_of("0"), `Abnormal lipids only` = row_of("lip"), `Stage 1` = row_of("1"), `Stage 2` = row_of("2"), `Stage 3` = row_of("3"),
  `Stage 4` = row_of("4"), `CKM syndrome (stages 1-4)` = row_of("any"), `Stage >=2` = row_of("ge2"), `Stages 3-4` = row_of("adv"), `n, CVD sample` = vapply(pct, function(p) as.character(p$n4), ""),
  `Mean age, CVD sample` = sprintf("%.1f", vapply(pct, function(p) p$age4, 0)), `Clinical CVD` = row_of("cvd"))
cat("\nPERCENTAGES (95% CI); * = does not meet NCHS presentation standards\n"); print(noquote(tab))
all_ <- lapply(c(premenopausal = "premenopausal", after = "after_menopause_or_surgery"), function(g) { k <- S & d$grp3 %in% g
  list(any = prev(k, d$any, "weight_fasting"), ge2 = prev(k, d$st2, "weight_fasting"), adv = prev(k, d$adv, "weight_fasting")) })
cat("\nPremenopausal vs all women after menopause or surgery, % (95% CI)\n")
for (o in c("any", "ge2", "adv")) cat(" ", c(any = "CKM syndrome", ge2 = "Stage >=2", adv = "Stages 3-4")[[o]], ":", f1(all_$premenopausal[[o]]), "vs", f1(all_$after[[o]]), "| unadjusted ratio", sprintf("%.2f", all_$after[[o]]$pct / all_$premenopausal[[o]]$pct), "\n")

# Age-standardized percentages: direct method, US women counted in the 2020 census (Census Brief C2020BR-06, Table 2)
# Before vs after menopause uses ages 40-59 only: 5 premenopausal women in the staging sample were 60 or older, and few women after menopause were under 40
std_pop <- c(`40-49` = 20505488, `50-59` = 21907628, `60-69` = 20718605, `70+` = 21139393)
d$band <- factor(ifelse(d$age < 40, NA, ifelse(d$age < 50, "40-49", ifelse(d$age < 60, "50-59", ifelse(d$age < 70, "60-69", "70+")))), levels = names(std_pop))
std_prev <- function(keep, y, w, bands) {
  ds <- update(DES[[w]], yy = y, band = d$band); s <- subset(ds, keep & d$band %in% bands); s$variables$band <- droplevels(s$variables$band); df <- degf(ds)
  m <- svymean(~yy, svystandardize(s, by = ~band, over = ~1, population = std_pop[bands])); p <- as.numeric(coef(m)); h <- qt(.975, df) * as.numeric(SE(m)) / (p * (1 - p))
  data.frame(pct = 100 * p, lo = 100 * plogis(qlogis(p) - h), hi = 100 * plogis(qlogis(p) + h), n = sum(keep & d$band %in% bands))
}
f3 <- function(r) sprintf("%.1f (%.1f-%.1f)", r$pct, r$lo, r$hi)
y4059 <- c("40-49", "50-59"); outs <- list(`CKM syndrome (stages 1-4)` = list("any", S, "weight_fasting"), `Stage >=2` = list("st2", S, "weight_fasting"),
  `Stages 3-4` = list("adv", S, "weight_fasting"), `Clinical CVD` = list("cvd1", C4, "weight_exam"))
STD1 <- lapply(outs, function(o) lapply(c("premenopausal", "after_menopause_or_surgery"), function(g) std_prev(o[[2]] & d$grp3 %in% g, d[[o[[1]]]], o[[3]], y4059)))
STD2 <- lapply(outs, function(o) lapply(c("natural", "hysterectomy", "oophorectomy"), function(g) std_prev(o[[2]] & d$grp %in% g, d[[o[[1]]]], o[[3]], names(std_pop))))
cat("\nAGE STANDARDIZED to US women in the 2020 census, % (95% CI)\nAges 40-59 years: premenopausal vs after menopause or surgery\n")
for (o in names(outs)) cat(" ", o, ":", f3(STD1[[o]][[1]]), "n =", STD1[[o]][[1]]$n, "vs", f3(STD1[[o]][[2]]), "n =", STD1[[o]][[2]]$n, "\n")
cat("Ages 40 years or older: natural menopause | hysterectomy | oophorectomy\n")
for (o in names(outs)) cat(" ", o, ":", paste(vapply(STD2[[o]], f3, ""), collapse = " | "), "\n")

cat("\nSensitivity, nonfasting women added, n =", sum(B2), "\n")
for (o in c("any_b", "st2_b", "adv_b")) cat(" ", c(any_b = "CKM syndrome", st2_b = "Stage >=2", adv_b = "Stages 3-4")[[o]], ":",
  f1(prev(B2 & d$grp3 %in% "premenopausal", d[[o]], "weight_blood")), "vs", f1(prev(B2 & d$grp3 %in% "after_menopause_or_surgery", d[[o]], "weight_blood")), "\n")

# 5. Models ---------------------------------------------------------------------------------------
more <- c("income_poverty_ratio", "current_smoker", "edu"); M <- list()
for (o in c("any", "st2", "adv")) { M[[paste0("p_", o)]] <- pr(S, o, "premenopausal", "weight_fasting", gvar = "grp3") }
for (o in c("any_b", "st2_b", "adv_b")) { M[[paste0("p_", o)]] <- pr(B2, o, "premenopausal", "weight_blood", gvar = "grp3"); M[[paste0("n_", o)]] <- pr(B2 & post, o, "natural", "weight_blood") }
M$a_pre <- pr(S, "any", "premenopausal", "weight_fasting"); M$a_nat <- pr(S & post, "any", "natural", "weight_fasting")
M$v_pre <- pr(S, "adv", "premenopausal", "weight_fasting"); M$v_nat <- pr(S & post, "adv", "natural", "weight_fasting")
M$s_pre  <- pr(S, "st2", "premenopausal", "weight_fasting");            M$s_nat <- pr(S & post, "st2", "natural", "weight_fasting")
M$s_lin  <- pr(S & post, "st2", "natural", "weight_fasting", TRUE);     M$s_ses <- pr(S & post & ses, "st2", "natural", "weight_fasting", extra = more)
M$s_4555 <- pr(S & d$age >= 45 & d$age <= 55, "st2", "premenopausal", "weight_fasting")
M$c_pre  <- pr(C4, "cvd1", "premenopausal", "weight_exam");             M$c_nat <- pr(C4 & post, "cvd1", "natural", "weight_exam")
M$c_lin  <- pr(C4 & post, "cvd1", "natural", "weight_exam", TRUE);      M$c_ses <- pr(C4 & post & ses, "cvd1", "natural", "weight_exam", extra = more)
M$c_fast <- pr(S & post, "cvd1", "natural", "weight_fasting")
# weighted for the probability of inclusion in the cardiovascular disease analysis
d$pir0 <- ifelse(is.na(d$income_poverty_ratio), 0, d$income_poverty_ratio); d$pirm <- as.numeric(is.na(d$income_poverty_ratio))
d$smk0 <- ifelse(is.na(d$current_smoker), 0, d$current_smoker); d$edu0 <- factor(ifelse(is.na(d$edu), "missing", as.character(d$edu)))
d$cvd0 <- ifelse(is.na(d$cvd), 0, d$cvd); d$inc1 <- as.numeric(C4)
B <- rcs_basis(d$age, knots(d$age)); for (i in 1:4) d[[paste0("b", i)]] <- B[, i]
sm <- suppressWarnings(glm(inc1 ~ b1 + b2 + b3 + b4 + race + rel + pir0 + pirm + smk0 + edu0 + cvd0 + bp_medication + diabetes_reported,
          family = binomial, weights = weight_exam / mean(weight_exam), data = d))
d$w_ipw <- d$weight_exam / pmax(fitted(sm), .05); M$c_ipw <- pr(C4 & post, "cvd1", "natural", "w_ipw")
# age at oophorectomy (exploratory)
d$g2 <- as.character(d$grp); o <- d$g2 %in% "oophorectomy"
d$g2[o] <- ifelse(is.na(d$age_oophorectomy[o]), NA, ifelse(d$age_oophorectomy[o] < 40, "oophorectomy_lt40", "oophorectomy_ge40"))
k <- C4 & post & !is.na(d$g2); n40 <- c(sum(k & d$g2 %in% "oophorectomy_lt40"), sum(k & d$g2 %in% "oophorectomy_ge40"))
M$c_age <- pr(k, "cvd1", "natural", "weight_exam", gvar = "g2"); M$c_dif <- pr(k, "cvd1", "oophorectomy_ge40", "weight_exam", gvar = "g2")
M$c_dif <- M$c_dif[M$c_dif$group == "oophorectomy_lt40", ]
# first cardiovascular diagnosis after menopause or surgery, 2011-March 2020, by attained age
d$index <- ifelse(d$group %in% c("natural", "premature_natural"), d$age_last_period, ifelse(d$group == "hysterectomy",
           ifelse(is.na(d$age_hysterectomy), d$age_last_period, d$age_hysterectomy), ifelse(d$group == "oophorectomy", d$age_oophorectomy, NA)))
k <- C4 & post & d$release != "Aug2021-Aug2023" & !is.na(d$index) & d$index <= d$age & !(d$cvd1 %in% 1 & is.na(d$age_first_cvd_dx)) &
     !(d$cvd1 %in% 1 & yes(d$age_first_cvd_dx < d$index))
z <- d[which(k), ]; z$end <- ifelse(z$cvd1 == 1, z$age_first_cvd_dx, z$age); n <- floor(z$end - z$index + 1); p <- z[rep(seq_len(nrow(z)), n), ]
p$att <- p$index + sequence(n) - 1; p$y <- as.numeric(p$cvd1 == 1 & p$att == p$end)
B <- rcs_basis(p$att, knots(p$att)); for (i in 1:4) p[[paste0("a", i)]] <- B[, i]
p$g <- droplevels(relevel(factor(p$grp), ref = "natural")); p$rel <- droplevels(p$rel); dp <- design(p, "weight_exam")
M$c_time <- tidy(svyglm(y ~ g + a1 + a2 + a3 + a4 + race + rel, design = dp, family = quasipoisson()), degf(dp), nrow(z))
cat("\nFirst-diagnosis analysis: women", nrow(z), "| person-years", nrow(p), "| diagnoses", sum(p$y), "\nOophorectomy before age 40, later:", n40, "\n")
ttl <- c(p_any = "CKM syndrome (stages 1-4): all women after menopause or surgery vs premenopausal", p_st2 = "Stage >=2: all women after menopause or surgery vs premenopausal",
  p_adv = "Stages 3-4: all women after menopause or surgery vs premenopausal", a_pre = "CKM syndrome (stages 1-4) vs premenopausal", a_nat = "CKM syndrome (stages 1-4) vs natural menopause",
  v_pre = "Stages 3-4 vs premenopausal", v_nat = "Stages 3-4 vs natural menopause", s_pre = "Stage >=2 vs premenopausal", s_nat = "Stage >=2 vs natural menopause", s_lin = "Stage >=2 vs natural menopause, linear age",
  s_ses = "Stage >=2 vs natural menopause, + smoking, education, income", s_4555 = "Stage >=2 vs premenopausal, ages 45-55 years",
  c_pre = "Clinical CVD vs premenopausal", c_nat = "Clinical CVD vs natural menopause", c_lin = "Clinical CVD vs natural menopause, linear age",
  c_ses = "Clinical CVD vs natural menopause, + smoking, education, income", c_ipw = "Clinical CVD vs natural menopause, weighted for inclusion",
  c_fast = "Clinical CVD vs natural menopause, staging sample with fasting weights", c_age = "Clinical CVD vs natural menopause, by age at oophorectomy",
  c_dif = "Clinical CVD, oophorectomy before age 40 years vs later", c_time = "First CVD diagnosis after menopause or surgery vs natural menopause (rate ratio)",
  p_any_b = "Nonfasting women added: CKM syndrome (stages 1-4), all after menopause or surgery vs premenopausal", n_any_b = "Nonfasting women added: CKM syndrome (stages 1-4) vs natural menopause",
  p_st2_b = "Nonfasting women added: stage >=2, all after menopause or surgery vs premenopausal", n_st2_b = "Nonfasting women added: stage >=2 vs natural menopause",
  p_adv_b = "Nonfasting women added: stages 3-4, all after menopause or surgery vs premenopausal", n_adv_b = "Nonfasting women added: stages 3-4 vs natural menopause")
for (i in names(ttl)) say(ttl[[i]], M[[i]])

# 6. HTML tables ----------------------------------------------------------------------------------
esc <- function(x) { x <- gsub("&", "&amp;", x); x <- gsub("<", "&lt;", x); x <- gsub(">=", "&ge;", gsub(">", "&gt;", x), fixed = TRUE); gsub("&gt;=", "&ge;", x, fixed = TRUE) }
css <- "<style>body{font-family:Arial,Helvetica,sans-serif;font-size:10pt;color:#000;max-width:1000px;margin:24px auto;padding:0 12px}
table{border-collapse:collapse;width:100%;border-top:2px solid #000;border-bottom:2px solid #000}caption{text-align:left;font-weight:bold;font-size:11pt;padding-bottom:6px}
th{font-weight:bold;vertical-align:bottom;border-bottom:1px solid #000}th,td{padding:4px 6px;text-align:center}th:first-child,td:first-child{text-align:left}
td.in{padding-left:18px!important}tr.sec td{font-weight:bold;border-top:1px solid #999;text-align:left}p.note{font-size:9pt;line-height:1.4}</style>"
html <- function(file, title, head, rows, notes) {
  tr <- vapply(rows, function(r) if (length(r) == 1) sprintf("<tr class='sec'><td colspan='%d'>%s</td></tr>", length(head), r) else
    paste0("<tr><td class='in'>", r[1], "</td>", paste0("<td>", r[-1], "</td>", collapse = ""), "</tr>"), "")
  writeLines(c("<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'><title>", title, "</title>", css, "</head><body><table><caption>", title, "</caption><thead><tr>",
    paste0("<th>", head, "</th>"), "</tr></thead><tbody>", tr, "</tbody></table>", paste0("<p class='note'>", notes, "</p>"), "</body></html>"), file.path(out_dir, file)) }
head5 <- c("", "Premenopausal", "Natural menopause, age &ge;40 y", "Premature natural menopause, age &lt;40 y", "Hysterectomy, ovary retained", "Bilateral oophorectomy")
pr_row <- function(r, ref) { v <- setNames(rep("", 5), lev); v[ref] <- "1 [Reference]"; v[r$group] <- f2(r); unname(v) }
T1 <- list("CKM stages: fasting subsample", c("No. of women", tab["n", ]), c("Mean age, y", tab["Mean age, y", ]), c("Stage 0, %", tab["Stage 0", ]), c("Abnormal lipids only, %<sup>a</sup>", tab["Abnormal lipids only", ]),
  c("Stage 1, %", tab["Stage 1", ]), c("Stage 2, %", tab["Stage 2", ]), c("Stage 3, %", tab["Stage 3", ]), c("Stage 4, %", tab["Stage 4", ]), "CKM syndrome: fasting subsample", c("CKM syndrome (stages 1-4), %", tab["CKM syndrome (stages 1-4)", ]), c("PR<sup>b</sup>", pr_row(M$a_pre, "premenopausal")), c("PR<sup>c</sup>", pr_row(M$a_nat, "natural")),
  c("Stage &ge;2, %", tab["Stage >=2", ]), c("PR<sup>b</sup>", pr_row(M$s_pre, "premenopausal")), c("PR<sup>c</sup>", pr_row(M$s_nat, "natural")),
  c("Stages 3-4, %", tab["Stages 3-4", ]), c("PR<sup>b</sup>", pr_row(M$v_pre, "premenopausal")), c("PR<sup>c</sup>", pr_row(M$v_nat, "natural")),
  "Clinical cardiovascular disease (stage 4): all examined women", c("No. of women", tab["n, CVD sample", ]), c("Mean age, y", tab["Mean age, CVD sample", ]), c("Prevalence, %", tab["Clinical CVD", ]),
  c("PR<sup>b</sup>", pr_row(M$c_pre, "premenopausal")), c("PR<sup>c</sup>", pr_row(M$c_nat, "natural")))
html("Table_1.html", "Table. Prevalence of CKM Syndrome and Clinical Cardiovascular Disease by Menopausal Status, NHANES 2011-August 2023", head5, T1,
  c("Values in parentheses are 95% CIs. Counts are unweighted. CKM stages use fasting subsample weights; clinical cardiovascular disease uses examination weights. Prevalence ratios (PRs) are adjusted for age, race and ethnicity, and survey cycle. CKM indicates cardiovascular-kidney-metabolic.",
    "<sup>a</sup> High-density lipoprotein cholesterol less than 50 mg/dL, total cholesterol of 240 mg/dL or greater, or cholesterol medication, without a criterion for stages 1 to 4.",
    "<sup>b</sup> Compared with premenopausal women.", "<sup>c</sup> Compared with natural menopause at age 40 years or older.",
    "* Does not meet National Center for Health Statistics presentation standards for proportions; interpret with caution."))
lab <- c(natural = "Natural menopause", premature_natural = "Premature natural menopause", hysterectomy = "Hysterectomy, ovary retained", oophorectomy = "Bilateral oophorectomy", after_menopause_or_surgery = "After menopause or surgery",
  oophorectomy_lt40 = "Bilateral oophorectomy before age 40 y", oophorectomy_ge40 = "Bilateral oophorectomy at age 40 y or later")
T2 <- unlist(lapply(names(ttl), function(i) c(list(paste0(esc(ttl[[i]]), " (n = ", M[[i]]$n[1], ")")),
  lapply(seq_len(nrow(M[[i]])), function(j) c(lab[[M[[i]]$group[j]]], f2(M[[i]][j, ]), ifelse(M[[i]]$P[j] < .001, "&lt;.001", sub("^0", "", sprintf(ifelse(M[[i]]$P[j] < .01, "%.3f", "%.2f"), M[[i]]$P[j]))))))), recursive = FALSE)
html("Table_2_all_models.html", "All Models and Sensitivity Analyses", c("Group", "Ratio (95% CI)", "P value"), T2,
  "Ratios are prevalence ratios unless stated, adjusted for age (5-knot spline unless stated), race and ethnicity, and survey cycle. CKM stage models use fasting weights, except those with nonfasting women added, which use examination weights (phlebotomy weights in 2021-2023); cardiovascular disease (CVD) models use examination weights unless stated. P values are not adjusted for multiple comparisons.")

T3 <- c(list("Ages 40 to 59 years: before vs after menopause or surgery"), lapply(names(outs), function(o) c(esc(paste0(o, ", %")), f3(STD1[[o]][[1]]), f3(STD1[[o]][[2]]), "", "", "")),
  list("Ages 40 years or older: by type of menopause"), lapply(names(outs), function(o) c(esc(paste0(o, ", %")), "", "", vapply(STD2[[o]], f3, ""))))
html("Table_3_age_standardized.html", "Age-Standardized Prevalence, NHANES 2011-August 2023", c("", "Premenopausal", "After menopause or surgery", "Natural menopause, age &ge;40 y", "Hysterectomy, ovary retained", "Bilateral oophorectomy"), T3,
  "Values are percentages (95% CIs), standardized by the direct method to US women in the 2020 census in 10-year age groups. CKM stages use fasting subsample weights; clinical cardiovascular disease (CVD) uses examination weights.")

# 7. Figure, vector PDF ---------------------------------------------------------------------------
# Shows: percentage with CKM stage 2 or higher (A) and CKM stages 3-4 (B) by age, for 4 menopause and surgery groups; points with 95% CIs.
# Methods:
# 1. Survey-weighted, unadjusted percentages in 4 age bands; fasting subsample and fasting weights.
# 2. Error bars are logit 95% CIs from the survey design.
# 3. Groups with fewer than 30 women in a band are not drawn; hollow points do not meet NCHS presentation standards.
bands <- list(c(40, 49), c(50, 59), c(60, 69), c(70, 200)); bl <- c("40-49", "50-59", "60-69", ">=70"); fg <- lev[-3]
fd <- do.call(rbind, lapply(fg, function(g) do.call(rbind, lapply(1:4, function(a) do.call(rbind, lapply(c("A", "B"), function(q) {
  k <- S & d$grp %in% g & d$age >= bands[[a]][1] & d$age <= bands[[a]][2]
  if (sum(k) < 30) return(NULL)
  cbind(panel = q, group = g, age = bl[a], x = a, prev(k, if (q == "A") d$st2 else d$adv, "weight_fasting")) }))))))
cat("\nFIGURE DATA\n"); print(data.frame(fd[, c("panel", "group", "age", "n")], pct = f1(fd)), row.names = FALSE)
col <- c(premenopausal = "#6B6B6B", natural = "#0072B2", hysterectomy = "#C77800", oophorectomy = "#8B2F6B"); sh <- c(premenopausal = 21, natural = 22, hysterectomy = 24, oophorectomy = 23)
nm <- c("Premenopausal", "Natural menopause", "Hysterectomy, ovary retained", "Bilateral oophorectomy"); off <- setNames(c(-.24, -.08, .08, .24), fg)
draw <- function() {
  layout(matrix(c(1, 2, 3, 3), 2, byrow = TRUE), heights = c(1, .13)); par(ps = 9, cex = 1, las = 1, mgp = c(2.3, .5, 0), tcl = -.25, lwd = 1)
  for (q in c("A", "B")) {
    par(mar = c(3.4, 3.8, 2, .6)); top <- if (q == "A") 100 else 80; at <- seq(0, top, 20)
    plot(NA, xlim = c(.55, 4.45), ylim = c(0, top), axes = FALSE, xlab = "Age, y", ylab = "Weighted prevalence, % (95% CI)", xaxs = "i", yaxs = "i")
    abline(h = at[-1], col = "#E6E6E6", lwd = .6); axis(2, at, cex.axis = 8/9, lwd = .8); axis(1, c(.55, 1:4, 4.45), c("", "40-49", "50-59", "60-69", "", ""), cex.axis = 8/9, lwd = .8, lwd.ticks = 0)
    axis(1, 4, expression("" >= 70), cex.axis = 8/9, tick = FALSE)
    mtext(q, 3, .6, adj = -.16, font = 2, cex = 10/9); mtext(if (q == "A") "CKM stage 2 or higher" else "CKM stages 3 to 4", 3, .6, adj = 0, cex = 1)
    f <- fd[fd$panel == q, ]; X <- f$x + off[f$group]
    segments(X, f$lo, X, f$hi, col = col[f$group], lwd = 1.2)
    points(X, f$pct, pch = sh[f$group], col = col[f$group], bg = ifelse(f$flag, "white", col[f$group]), cex = .95, lwd = 1.2, xpd = NA)
  }
  par(mar = c(0, 0, 0, 0)); plot.new(); legend("center", nm, pch = sh, col = col, pt.bg = col, horiz = TRUE, bty = "n", cex = 8/9, pt.cex = .95, x.intersp = .8, text.width = NA)
}
pdf_file <- file.path(out_dir, "Figure_1.pdf")
ok <- capabilities("cairo") && tryCatch({ cairo_pdf(pdf_file, 7.2, 3.6, family = "sans"); TRUE }, warning = function(w) FALSE, error = function(e) FALSE)
if (!ok) pdf(pdf_file, 7.2, 3.6, family = "Helvetica", useDingbats = FALSE)
draw(); invisible(dev.off())
png(file.path(out_dir, "Figure_1.png"), 7.2, 3.6, units = "in", res = 600); draw(); invisible(dev.off())

cat("\n"); print(R.version.string); cat("survey", as.character(packageVersion("survey")), "\n")
sink()

