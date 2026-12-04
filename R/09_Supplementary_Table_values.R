# 09_Supplementary_Table_values.R
# Writes the values (TSV) of the Supplementary Tables of the BCY paper and the numbers they rest on. The Word
# file Supplementary_Tables.docx is typeset from these TSV files and is not rebuilt here.
# Published items (published table numbers, each with the TSV that holds its values, whose file number is an
# older numbering): Supplementary Table 1 (models quoted in the text, shown in no figure) = Supplementary_Table_5.tsv,
# Table 2 (stage windows) = Supplementary_Table_7.tsv, Table 3 (external SIA models, prespecified vs uniform) =
# Supplementary_Table_10.tsv, Table 4 (patient and tumour characteristics, follow-up 18.4 y) = Supplementary_Table_1.tsv,
# Table 5 (visual mTIL and digital measures vs DDFS) = Supplementary_Table_3.tsv (Supplementary_Table_2.tsv, crude vs
# adjusted, is not a published table), Table 7 (late recurrence: landmark and time-varying tests) = F112_landmark.tsv
# (needs F55_ph_timevarying.tsv), Table 9 (proliferation and SIA in both directions) = Supplementary_Table_6.tsv,
# Table 11 (SIA tertiles in the proliferation-high half) = Supplementary_Table_9.tsv, Table 12 (external cohorts by
# age threshold) = Supplementary_Table_8.tsv, and the follow-up completeness check of the Discussion
# (F114_followup_completeness.tsv). Supplementary Tables 8 and 10 are built in R/10 and R/07, and Supplementary Table 6 in R/04.
# Inputs (data/): bcy_mif/BCY_workingr_832_updated_211024.sav, bcy_mif/BCY_endpoint_time_patch.tsv,
#   metabric/ (clinical, mRNA genes), tcga_brca/ (TPM, clin, CDR), scanb/ (via R/00_functions.R),
#   other/BCY_cleanfile_notpnr_1158_211024_merged.sav (parent database, read by F114 only).
# Inputs from earlier scripts (output/tables/, written by the scripts of R/02 to R/08): F2_visual_vs_digital,
#   F54_bootstrap_corrected_gain, F89_sia_within_proliferation, F53_three_cohort_forest,
#   F61_sia_vs_ki67, F61_orthogonality, F84_young_external_sia, F88_uniform_check_fig3c, F89_three_cohort_forest,
#   F89_frame_metabric, F89_frame_metabric_allstage, F89_frame_tcga, F89_trichotomised, F89_trichotomised_pooled,
#   F93_stage_panel_uniform, F107_pooled_external_replication, Table_S_decomposition, Table_S_crude_vs_adjusted.
# Outputs (output/tables/): F25_reproduce_paper.tsv, F71_abstract_number_audit.tsv, Supplementary_Table_5.tsv,
#   F81_ki67_grade_free.tsv, Supplementary_Table_6.tsv, F82_stage_sensitivity.tsv, Supplementary_Table_7.tsv,
#   Supplementary_Table_8.tsv, Supplementary_Table_9.tsv, Supplementary_Table_10.tsv, Supplementary_Table_1.tsv,
#   Supplementary_Table_2.tsv, Supplementary_Table_3.tsv, F55_ph_timevarying.tsv, F112_landmark.tsv,
#   F114_followup_completeness.tsv, F109_ddfs_round_manuscript_numbers.tsv (BCY numbers of the text that no other table
#   stores), F91_chemo_interaction_scope_LOG.txt (SIA and chemotherapy, numbers in the Discussion).
# Original scripts merged, in order: step_F25_reproduce_paper_sia.R, step_F71_abstract_number_audit.R,
#   step_F80_build_supplementary_table_5.R, step_F81_ki67_grade_free_and_both_directions.R,
#   step_F82_stage_sensitivity_table.R, step_F85_build_supp_tables_8_9.R, step_F90_supp_table_1.R,
#   step_FT_build_supp_tables.R, step_F55_ph_timevarying.R, step_F112_landmark_late_recurrence.R,
#   step_F114_followup_completeness.R, step_F109_ddfs_round_manuscript_numbers.R, step_F91_chemo_interaction_scope.R
# Run from the repository root: Rscript R/09_Supplementary_Table_values.R
source("R/00_functions.R")

# ---- step_F25_reproduce_paper_sia.R: reproduce the SIA numbers of the original paper ----------------------------------------
local({
# Tests the SIA analysis of the original paper in early stage I-IIa Luminal A/B (n = 250 + 122 = 372): SIA tertiles,
# DDFS and BCSS, overall, by subtype (Luminal A and B) and by age. The originally reported numbers must reproduce
# first. Only then is SIA compared with lymphocyte density and split by age. Lymphocyte density is tertiled in the
# same way, so the comparison is like for like (a 3-level SIA against a per-SD continuous density would favour one
# or the other depending on shape). Reference table: output/tables/F25_reproduce_paper.tsv.
suppressWarnings(suppressMessages({ library(foreign); library(survival); library(data.table) }))
options(warn = 1, width = 210)
OUT <- "output/tables"

d <- suppressWarnings(read.spss("data/bcy_mif/BCY_workingr_832_updated_211024.sav",
      use.value.labels = TRUE, to.data.frame = TRUE, max.value.labels = Inf, trim.factor.names = TRUE))
d <- bcy_apply_endpoint_fix(d)   # BCSS time is the date of death

num <- function(v) as.numeric(d[[v]])
d$ddfs_t <- num("DDFStime2021"); d$ddfs_e <- as.integer(as.character(d$DDFScens2021) == "Distant recurrence")
d$bcss_t <- num("futime2021");   d$bcss_e <- as.integer(as.character(d$BCcens2021)   == "Breast cancer death")
d$age2 <- factor(ifelse(grepl("^<", as.character(d$Age_cat_2)), "<40", ">=40"), levels = c(">=40","<40"))
d$El <- factor(as.character(d$Elston_final_NE)); d$St <- factor(as.character(d$Stage_TNM_44))
d$Sy <- factor(as.character(d$Syst_treat_NE));   d$Dm <- factor(as.character(d$diadtm_final))
d$SIA3 <- factor(as.character(d$SIA_cat), levels = c("Low","Medium","High"))

sb <- as.character(d$Subtype_BCY21)
stg <- as.character(d$Stage_TNM_44)
EARLY <- stg %in% c("Stage I","Stage IIa")
POP <- list(
  "early Lum A/B" = (sb %in% c("Lum A","Lum B")) & EARLY,
  "early Lum B"   = (sb == "Lum B") & EARLY,
  "early Lum A"   = (sb == "Lum A") & EARLY)
cat("population sizes (should be 372 for early Lum A/B, per the manuscript):\n")
for (p in names(POP)) cat(sprintf("  %-16s n = %d\n", p, sum(POP[[p]])))

# lymphocyte density, tertiled the same way SIA is
LY <- rowSums(cbind(num("CD8_T"), num("CD4_T"), num("CD20_T"),
                    num("CD8_S"), num("CD4_S"), num("CD20_S")))
d$LYM3 <- factor(cut(rank(LY, ties.method = "first", na.last = "keep"),
                     breaks = 3, labels = c("Low","Medium","High")), levels = c("Low","Medium","High"))
CLIN <- "age2 + El + St + Sy + Dm"

grab <- function(f, pat) {
  s <- summary(f)$coefficients
  rn <- grep(pat, rownames(s), value = TRUE)
  data.table(term = rn, HR = exp(s[rn,1]), lo = exp(s[rn,1]-1.96*s[rn,3]),
             hi = exp(s[rn,1]+1.96*s[rn,3]), p = s[rn,5])
}
run <- function(sub, ep, var, clin, label) {
  D <- data.frame(v = d[[var]], time = d[[paste0(ep,"_t")]], ev = d[[paste0(ep,"_e")]],
                  age2 = d$age2, El = d$El, St = d$St, Sy = d$Sy, Dm = d$Dm)[sub, ]
  D <- D[complete.cases(D), ]; D$St <- droplevels(D$St); D$v <- droplevels(D$v)
  if (nrow(D) < 40 || sum(D$ev) < 10 || nlevels(D$v) < 2) return(NULL)
  f <- if (is.null(clin)) coxph(Surv(time, ev) ~ v, data = D)
       else coxph(as.formula(paste0("Surv(time,ev)~v+", clin)), data = D)
  cbind(model = label, n = nrow(D), events = sum(D$ev), grab(f, "^v"))
}

## =====================================================================================
cat("\n=====================================================================\n")
cat("1.  Reproducing the manuscript   (SIA tertiles, high/medium vs low)\n")
cat("=====================================================================\n")
cat("manuscript: 'stage I-IIa Lum A/B (n=372) ... DDFS HR high-to-low 0.44'\n")
cat("manuscript: 'prognostic for both DDFS and BCSS only in [Lum B]'\n")
cat("manuscript: 'independent predictor ... adjusting for age, stage, grade, systemic treatment,\n")
cat("             and year of diagnosis' (early Lum B)\n\n")
REP <- rbindlist(lapply(names(POP), function(pn) rbindlist(lapply(c("ddfs","bcss"), function(ep)
  rbindlist(list(
    cbind(population = pn, endpoint = toupper(ep), run(POP[[pn]], ep, "SIA3", NULL,  "SIA crude")),
    cbind(population = pn, endpoint = toupper(ep), run(POP[[pn]], ep, "SIA3", CLIN,  "SIA + clinical"))))))),
  fill = TRUE)
print(REP[, .(population, endpoint, model, n, events, term = sub("^v","SIA ",term),
              HR = round(HR,3), CI = sprintf("%.2f-%.2f", lo, hi), p = signif(p,3))],
      row.names = FALSE)
fwrite(REP, file.path(OUT, "F25_reproduce_paper.tsv"), sep = "\t")

## =====================================================================================
cat("\n=====================================================================\n")
cat("2.  The same populations: SIA vs lymphocyte density, both as tertiles\n")
cat("=====================================================================\n")
HH <- rbindlist(lapply(names(POP), function(pn) rbindlist(lapply(c("ddfs","bcss"), function(ep) {
  D <- data.frame(sia = d$SIA3, lym = d$LYM3, time = d[[paste0(ep,"_t")]], ev = d[[paste0(ep,"_e")]],
                  age2 = d$age2, El = d$El, St = d$St, Sy = d$Sy, Dm = d$Dm)[POP[[pn]], ]
  D <- D[complete.cases(D), ]; D$St <- droplevels(D$St)
  if (nrow(D) < 40 || sum(D$ev) < 10) return(NULL)
  fS <- coxph(as.formula(paste0("Surv(time,ev)~sia+", CLIN)), data = D)
  fL <- coxph(as.formula(paste0("Surv(time,ev)~lym+", CLIN)), data = D)
  fB <- coxph(as.formula(paste0("Surv(time,ev)~sia+lym+", CLIN)), data = D)
  data.table(population = pn, endpoint = toupper(ep), n = nrow(D), events = sum(D$ev),
             SIA_high_alone = exp(coef(fS)["siaHigh"]),
             SIA_high_joint = exp(coef(fB)["siaHigh"]),
             LYM_high_alone = exp(coef(fL)["lymHigh"]),
             LYM_high_joint = exp(coef(fB)["lymHigh"]),
             p_add_SIA_to_LYM = anova(fL, fB)$`Pr(>|Chi|)`[2],
             p_add_LYM_to_SIA = anova(fS, fB)$`Pr(>|Chi|)`[2],
             C_SIA = unname(summary(fS)$concordance[1]),
             C_LYM = unname(summary(fL)$concordance[1]))
}))))
print(HH[, .(population, endpoint, n, events,
             SIA_high = round(SIA_high_alone,3), LYM_high = round(LYM_high_alone,3),
             `add SIA to density p` = signif(p_add_SIA_to_LYM,3),
             `add density to SIA p` = signif(p_add_LYM_to_SIA,3),
             C_SIA = round(C_SIA,3), C_LYM = round(C_LYM,3))], row.names = FALSE)
fwrite(HH, file.path(OUT, "F25_sia_vs_density_paper_pop.tsv"), sep = "\t")

## =====================================================================================
cat("\n=====================================================================\n")
cat("3.  By age: the manuscript's conclusion sentence names young women specifically\n")
cat("=====================================================================\n")
AG <- rbindlist(lapply(names(POP), function(pn) rbindlist(lapply(c("ddfs","bcss"), function(ep)
  rbindlist(lapply(c("<40",">=40"), function(ag) {
    sub <- POP[[pn]] & (as.character(d$age2) == ag)
    r <- run(sub, ep, "SIA3", "El + St + Sy + Dm", sprintf("SIA + clinical | %s", ag))
    if (is.null(r)) return(NULL)
    cbind(population = pn, endpoint = toupper(ep), age = ag, r)
  }))))), fill = TRUE)
print(AG[, .(population, endpoint, age, n, events, term = sub("^v","SIA ",term),
             HR = round(HR,3), CI = sprintf("%.2f-%.2f", lo, hi), p = signif(p,3))],
      row.names = FALSE)
fwrite(AG, file.path(OUT, "F25_sia_by_age_paper_pop.tsv"), sep = "\t")
cat(sprintf("\nwrote %s/F25_*.tsv\n", OUT))
})

# ---- step_F71_abstract_number_audit.R: refit every number the Abstract quotes ----------------------------------------
local({
# Refits every number quoted in the Abstract and asserts it, so that each is held in a stored table
# (output/tables/F71_abstract_number_audit.tsv). Reference fits: the age estimate under several model variants
# (all-stage Luminal A/B, DDFS). The variant that reproduces the quoted estimate keeps "Missing" as a level of
# Re_Inflammatory_1 (four levels, the missing-indicator approach also used for SCAN-B's unrecorded systemic
# treatment), collapsing it to three levels turns 7 patients into NA and changes the population. Figure 2D fits
# clinical covariates only, because the visual TIL score does not exist in the external cohorts. No variable is
# named after a column, to avoid locals shadowing columns (`..var`, `spec`, `p`).
suppressWarnings(suppressMessages({ library(foreign); library(survival); library(data.table) }))
options(warn = 1, width = 200)

dd <- suppressWarnings(read.spss("data/bcy_mif/BCY_workingr_832_updated_211024.sav",
      use.value.labels = TRUE, to.data.frame = TRUE, max.value.labels = Inf,
      trim.factor.names = TRUE))
dd <- bcy_apply_endpoint_fix(dd)  # DDFS censored at death for the 27 other-cause deaths before the 2012 review

dd$ev_   <- as.integer(as.character(dd$DDFScens2021) == "Distant recurrence")
dd$time_ <- as.numeric(dd$DDFStime2021)
dd$age_  <- factor(ifelse(grepl("^<", as.character(dd$Age_cat_2)), "<40", ">=40"),
                   levels = c(">=40", "<40"))
# four levels, "Missing" retained (see the header). Do not collapse to three.
dd$til_  <- relevel(factor(as.character(dd$Re_Inflammatory_1)), ref = "None or mild")
dd$gr_   <- factor(as.character(dd$Elston_final_NE))
dd$st_   <- factor(as.character(dd$Stage_TNM_44))
dd$sy_   <- factor(as.character(dd$Syst_treat_NE))
dd$dm_   <- factor(as.character(dd$diadtm_final))
dd$sia_  <- relevel(factor(as.character(dd$SIA_cat)), ref = "Low")
dd$sub_  <- as.character(dd$Subtype_BCY21)

stopifnot(sum(is.na(dd$Re_Inflammatory_1)) == 0,
          "Missing" %in% levels(dd$til_))

LUMSET   <- c("Lum A", "Lum B")
EARLYSET <- c("Stage I", "Stage IIa")
CLIN     <- "gr_ + st_ + sy_ + dm_"

fit_rows <- function(keep, rhs, term_rx, lab, pop) {
  fr <- dd[keep, , drop = FALSE]
  fr <- fr[as.character(fr$st_) != "Stage missing", , drop = FALSE]
  fr$st_ <- droplevels(factor(as.character(fr$st_)))
  ff <- coxph(as.formula(paste("Surv(time_, ev_) ~", rhs)), data = fr)
  sm <- summary(ff)$coefficients
  rbindlist(lapply(grep(term_rx, rownames(sm), value = TRUE), function(tn)
    data.table(population = pop, model = lab, term = tn, n = ff$n, events = ff$nevent,
               HR = exp(sm[tn, 1]), lo = exp(sm[tn, 1] - 1.96 * sm[tn, 3]),
               hi = exp(sm[tn, 1] + 1.96 * sm[tn, 3]), p = sm[tn, 5])))
}

keep_all   <- dd$sub_ %in% LUMSET
keep_early <- keep_all & as.character(dd$st_) %in% EARLYSET
keep_yng   <- keep_early & dd$age_ == "<40"

out <- rbindlist(list(
  # ---- the age estimate: the Abstract's model, plus the variants it is confused with ----
  fit_rows(keep_all, paste("age_ +", CLIN, "+ til_"), "^age_",
           "age + clinical + mTIL(4-level, Missing kept)  <- ABSTRACT", "Lum A/B, all stages"),
  fit_rows(keep_all, paste("age_ +", CLIN), "^age_",
           "age + clinical                                <- FIGURE 2D", "Lum A/B, all stages"),
  fit_rows(keep_all, "age_", "^age_", "age crude", "Lum A/B, all stages"),
  fit_rows(keep_early, paste("age_ +", CLIN, "+ til_"), "^age_",
           "age + clinical + mTIL(4-level, Missing kept)", "Lum A/B, stage I-IIa"),
  fit_rows(keep_early, paste("age_ +", CLIN), "^age_",
           "age + clinical", "Lum A/B, stage I-IIa"),
  # ---- the four SIA tertile contrasts the Abstract quotes -------------------------------
  fit_rows(keep_early, paste("sia_ + age_ +", CLIN), "^sia_",
           "SIA tertiles + age + clinical", "Lum A/B, stage I-IIa"),
  fit_rows(keep_yng, paste("sia_ +", CLIN), "^sia_",
           "SIA tertiles + clinical", "Lum A/B, stage I-IIa, age <40")
))
fwrite(out, "output/tables/F71_abstract_number_audit.tsv", sep = "\t")

fm <- function(i) sprintf("%.2f [%.2f-%.2f]", out$HR[i], out$lo[i], out$hi[i])
cat("\n================ REFITTED ================\n")
for (i in seq_len(nrow(out)))
  cat(sprintf("%-30s %-48s %-12s n=%4d ev=%4d  %-20s p=%.4g\n", out$population[i],
              out$model[i], out$term[i], out$n[i], out$events[i], fm(i), out$p[i]))

# ---- ASSERT the Abstract, string for string --------------------------------------------
grab1 <- function(popn, mod_rx, term_rx) {
  i <- which(out$population == popn & grepl(mod_rx, out$model) & grepl(term_rx, out$term))
  stopifnot(length(i) == 1)
  list(txt = fm(i), n = out$n[i], ev = out$events[i])
}
# The Abstract gives the early-stage adjusted age hazard ratio, 2.08 (1.26-3.46). The all-stage model
# (1.70 [1.15-2.51]) is kept as a reference fit, because the specification it documents is easy to lose,
# but it is not asserted against the Abstract.
QUOTED <- list(
  list("age <40, all stages (reference fit, no longer in the Abstract)",
       grab1("Lum A/B, all stages", "ABSTRACT", "age_"),
       NA_character_, 485L, 125L),
  list("SIA high vs low, stage I-IIa", grab1("Lum A/B, stage I-IIa", "SIA tertiles \\+ age", "High"),
       "0.43 [0.24-0.76]", 371L, 70L),
  list("SIA medium vs low, stage I-IIa", grab1("Lum A/B, stage I-IIa", "SIA tertiles \\+ age", "Medium"),
       "0.40 [0.22-0.74]", 371L, 70L),
  list("SIA high vs low, young", grab1("Lum A/B, stage I-IIa, age <40", "SIA tertiles \\+ clin", "High"),
       "0.42 [0.20-0.89]", 144L, 42L),
  list("SIA medium vs low, young", grab1("Lum A/B, stage I-IIa, age <40", "SIA tertiles \\+ clin", "Medium"),
       "0.50 [0.22-1.12]", 144L, 42L))

cat("\n================ Against the abstract ================\n")
bad <- 0L
for (q in QUOTED) {
  ok <- identical(q[[2]]$txt, q[[3]])
  if (is.na(q[[3]])) {
    cat(sprintf("  %-46s refit %-20s (reference only, not asserted)\n", q[[1]], q[[2]]$txt))
    next
  }
  cat(sprintf("  %-32s refit %-20s abstract %-20s %s  (n=%d, %d events)\n",
              q[[1]], q[[2]]$txt, q[[3]], if (ok) "MATCH" else "<-- DIFFERS",
              q[[2]]$n, q[[2]]$ev))
  if (!ok) bad <- bad + 1L
  if (q[[2]]$n != q[[4]] || q[[2]]$ev != q[[5]]) {
    cat(sprintf("        Note: n/events differ: refit %d/%d vs recorded %d/%d\n",
                q[[2]]$n, q[[2]]$ev, q[[4]], q[[5]]))
    bad <- bad + 1L
  }
}

# ---- the four external estimates, straight off the stored forest -----------------------
fo <- fread("output/tables/F53_three_cohort_forest.tsv")[var == "SIA"]
EXT <- list(c("BCY (mIF)", "DDFS", "0.65 [0.51-0.83]"),
            c("METABRIC", "relapse-free", "0.87 [0.76-0.99]"),
            c("TCGA", "PFI", "0.71 [0.53-0.96]"),
            c("SCAN-B", "DRFi", "0.77 [0.59-1.00]"),
            c("SCAN-B", "RFi", "0.87 [0.71-1.05]"))
cat("\n============ EXTERNAL SERIES, vs F53_three_cohort_forest.tsv ============\n")
for (e in EXT) {
  rr <- fo[cohort == e[1] & endpoint == e[2]]
  stopifnot(nrow(rr) == 1)
  got <- sprintf("%.2f [%.2f-%.2f]", rr$HR, rr$lo, rr$hi)
  ok <- identical(got, e[3])
  cat(sprintf("  %-10s %-14s stored %-20s abstract %-20s %s  p=%.4f\n",
              e[1], e[2], got, e[3], if (ok) "MATCH" else "<-- DIFFERS", rr$p))
  if (!ok) bad <- bad + 1L
  # the rounding hazard: a bound that rounds to 1.00 reads as null next to a sentence claiming
  # replication, so it is flagged
  if (rr$hi > 0.99 && rr$hi < 1.0)
    cat(sprintf("        Note: upper bound is %.4f, displays as 1.00 at two decimals while p = %.3f.\n",
                rr$hi, rr$p))
}

cat(sprintf("\n  [%s] %d discrepancies\n", if (bad == 0L) "PASS" else "FAIL", bad))
cat("  [written] output/tables/F71_abstract_number_audit.tsv\n")
if (bad > 0L) quit(status = 1)
})

# ---- step_F80_build_supplementary_table_5.R: models quoted in the text but shown in no figure ----------------------------------------
local({
# Supplementary Table 1 (written as Supplementary_Table_5.tsv): the models quoted in the text but shown in no
# figure, each with population, n, events, endpoint, category mapping, reference group, covariates, HR, CI and p.
# Rows: SIA tertiles in young early-luminal patients (Abstract, the figure shows all ages), SIA and BCSS,
# SCAN-B relapse-free interval (RFi), reported beside DRFi. The pooled external tertile contrast. No number is
# typed: each value is read from the table that produced it (F71, F25, F53/F89, F107) and asserted against it.
# The two grade codings differ and the table says so per row: the rows here drop Re_Inflammatory_1's "Missing"
# category, the Abstract's age model keeps it. The script decides only row order and wording.
suppressWarnings(suppressMessages({ library(data.table) }))
options(warn = 1, width = 220)

# No HER2 producer is read here: the HER2 rows were removed from this table (see below).
F71 <- fread("output/tables/F71_abstract_number_audit.tsv")
F25 <- fread("output/tables/F25_reproduce_paper.tsv")
F53 <- fread("output/tables/F53_three_cohort_forest.tsv")
# uniform regime: the RFi row comes from the F89 forest
F89 <- fread("output/tables/F89_three_cohort_forest.tsv")
# The pooled external tertile contrast is quoted in the Results and shown by no figure (Figure 3C is per SD
# only), so it gets a row here.
F107 <- fread("output/tables/F107_pooled_external_replication.tsv")

ci <- function(hr, lo, hi) sprintf("%.2f (%.2f-%.2f)", hr, lo, hi)
# the standard p formatter: two significant digits, no trailing-zero padding
# (formatC(..., format = "fg", flag = "#") keeps the padding and prints "0.001900", "0.3500")
pp <- function(p) ifelse(p < 0.001, "<0.001",
        sub("\\.$", "", sub("0+$", "", formatC(signif(p, 2), format = "f", digits = 4))))
ne <- function(n, e) sprintf("%d / %d", n, e)

pick <- function(DT, ..., what) {
  g <- DT[...]
  if (nrow(g) != 1L) stop(sprintf("%s: expected 1 row, got %d", what, nrow(g)))
  g
}

ROWS <- list()
add <- function(pop, endp, model, ref, g) {
  ROWS[[length(ROWS) + 1]] <<- data.table(
    Population = pop, Endpoint = endp, `Model (covariates)` = model,
    `n / events` = ne(g$n, if ("events" %in% names(g)) g$events else g$ev),
    `Contrast` = ref, `HR (95% CI)` = ci(g$HR, g$lo, g$hi), p = pp(g$p))
}

## ---- HER2-positive visual grade: no rows ---------------------------------------------------
# This table holds the models that the Abstract or Results quote. The HER2 rows (DDFS and BCSS, all ages and
# under 40) are not quoted, so they are not in this table.
## ---- SIA tertiles in young patients (F71) ----------------------------------------------------
SMOD <- "grade, stage, systemic treatment and diagnosis period"
for (lv in c("Medium", "High")) {
  g <- pick(F71, population == "Lum A/B, stage I-IIa, age <40" & term == paste0("sia_", lv),
            what = sprintf("F71 young SIA %s", lv))
  add("Luminal A and B, stage I-IIa, age under 40", "DDFS", SMOD,
      sprintf("%s vs low SIA", tolower(lv)), g)
}

## ---- SIA and breast-cancer-specific survival (F25) -------------------------------------------
for (lv in c("Medium", "High")) {
  g <- pick(F25, population == "early Lum A/B" & endpoint == "BCSS" &
                 model == "SIA + clinical" & term == paste0("v", lv),
            what = sprintf("F25 BCSS SIA %s", lv))
  add("Luminal A and B, stage I-IIa", "BCSS", paste("age,", SMOD),
      sprintf("%s vs low SIA", tolower(lv)), g)
}

## ---- SCAN-B, the broader relapse endpoint (F53) ----------------------------------------------
RMOD <- "age group, tumour size, node status, grade and systemic treatment"
for (v in c("CD8", "M2", "SIA")) {
  g <- pick(F89, cohort == "SCAN-B" & endpoint == "RFi" & var == v,
            what = sprintf("F53 SCAN-B RFi %s", v))
  add("SCAN-B, luminal HER2-negative, stage I-II", "RFi (relapse-free interval)", "age and stage",
      sprintf("%s, per standard deviation",
              c(CD8 = "CD8A", M2 = "C1q macrophage arm", SIA = "SIA")[v]), g)
}

## ---- the pooled external tertile contrast (F107) ---------------------------------------------
# n / events here are the contrast cells, 2,865 patients and 300 events, not the 4,297 / 457 of the whole
# pooled population: only the top and bottom tertiles inform a top-versus-bottom contrast, and quoting it on
# all 457 would overstate what it rests on.
gT <- pick(F107, contrast == "highest vs lowest tertile" & cohort == "POOLED external",
           what = "F107 pooled tertile contrast")
ROWS[[length(ROWS) + 1]] <- data.table(
  Population = "Pooled external cohorts, luminal HER2-negative",
  Endpoint = "each cohort's own recurrence endpoint",
  `Model (covariates)` = "age and stage, inverse-variance fixed effect",
  `n / events` = ne(gT$n_contrast, gT$ev_contrast),
  Contrast = "highest vs lowest SIA tertile",
  `HR (95% CI)` = ci(gT$HR, gT$lo, gT$hi), p = pp(gT$p))

TAB <- rbindlist(ROWS)

## ---- assertions: the published wording must match this table ---------------------------------
# these are the exact strings the Abstract and Results print. If a model is refitted and moves, this fails
# here rather than in the paper. They are keyed on content, not on row number, so that inserting a row
# cannot make the assertions check the wrong rows.
must <- function(pop_rx, endp, contr, want) {
  g <- TAB[grepl(pop_rx, Population) & Endpoint == endp & Contrast == contr]
  if (nrow(g) != 1L)
    stop(sprintf("expected exactly one row for %s / %s / %s, found %d",
                 pop_rx, endp, contr, nrow(g)))
  if (g$`HR (95% CI)` != want)
    stop(sprintf("%s / %s / %s is %s, the paper prints %s",
                 pop_rx, endp, contr, g$`HR (95% CI)`, want))
}
must("age under 40$",             "DDFS", "medium vs low SIA",        "0.50 (0.22-1.12)")
must("age under 40$",             "DDFS", "high vs low SIA",          "0.42 (0.20-0.89)")
must("^SCAN-B",  "RFi (relapse-free interval)", "SIA, per standard deviation", "0.91 (0.77-1.08)")
must("^Pooled external", "each cohort's own recurrence endpoint",
     "highest vs lowest SIA tertile", "0.62 (0.49-0.78)")
stopifnot("7 rows after the HER2 cull, plus the pooled tertile row" = nrow(TAB) == 8L)

fwrite(TAB, "output/tables/Supplementary_Table_5.tsv", sep = "\t")
print(TAB)
cat(sprintf("\nwrote output/tables/Supplementary_Table_5.tsv (%d rows)\n", nrow(TAB)))
cat("  every value asserted against F71, F25 and F53\n")
})

# ---- step_F81_ki67_grade_free_and_both_directions.R: Ki67 with and without grade ----------------------------------------
local({
# Supplementary Table 9 (written as Supplementary_Table_6.tsv): Ki67 with and without grade in the model, and
# both directions of incremental model comparison (Figure 4C and D). Two models answer different questions:
# grade-free (what Ki67 is associated with) and grade-adjusted (what Ki67 adds beyond the clinical model, grade
# contains mitotic count and overlaps with Ki67). Figure 4 carries the grade-adjusted model. In women aged 40 and
# over its Ki67 coefficient is below 1, which must not be read as protective (unadjusted Ki67 is 1.34, adverse).
# Specification as in step_F61. The grade-adjusted fits are asserted against F61_sia_vs_ki67.tsv before the
# grade-free ones are reported. Writes F81_ki67_grade_free.tsv and Supplementary_Table_6.tsv.
suppressWarnings(suppressMessages({ library(foreign); library(survival); library(data.table) }))
options(warn = 1, width = 220)

LRT <- function(a, b) anova(a, b)$`Pr(>|Chi|)`[2]
# This is step_F61's z, character for character. Two details decide the answer: (1) SIA is not
# log-transformed here, unlike the external cohorts, (2) siaz is standardised on the full 832-patient
# cohort, before the early-luminal subset, as in F53, while kiz is standardised after subsetting.
# Standardising SIA after the subset moves the stratum estimate from 0.71 to 0.79. The assertion against
# F61 protects this.
zf <- function(v) { v <- as.numeric(v); o <- is.finite(v); (v - mean(v[o])) / sd(v[o]) }

d <- suppressWarnings(read.spss("data/bcy_mif/BCY_workingr_832_updated_211024.sav",
      use.value.labels = TRUE, to.data.frame = TRUE, max.value.labels = Inf,
      trim.factor.names = TRUE))
d <- bcy_apply_endpoint_fix(d)  # DDFS censored at death for the 27 other-cause deaths before the 2012 review
KL <- c("0-1%","2-10%","11-14%","15-20%","21-30%","31-40%","41-50%","51-75%",">75%")
D <- data.table(
  siaraw = as.numeric(d$SIA),
  ki     = match(as.character(d$Ki67_QUANEW_1_NE), KL),
  age2   = ifelse(grepl("^<", as.character(d$Age_cat_2)), "age <40", "age >=40"),
  time   = as.numeric(d$DDFStime2021),
  ev     = as.integer(as.character(d$DDFScens2021) == "Distant recurrence"),
  El = factor(as.character(d$Elston_final_NE)), St = factor(as.character(d$Stage_TNM_44)),
  Sy = factor(as.character(d$Syst_treat_NE)),   Dm = factor(as.character(d$diadtm_final)),
  sub = as.character(d$Subtype_BCY21))
D[, siaz := zf(siaraw)]                       # on the FULL cohort, before any subsetting
D <- D[sub %in% c("Lum A", "Lum B") & St %in% c("Stage I", "Stage IIa")]
D <- D[complete.cases(D[, .(siaz, ki, time, ev, age2, El, St, Sy, Dm)])]
D[, St := droplevels(St)][, kiz := zf(ki)]    # on the analysis set, as F61 does

WITH    <- "El + St + Sy + Dm"      # exactly step_F61's covariate set
WITHOUT <- "St + Sy + Dm"           # the same set with grade removed, nothing else changed

one_stratum <- function(dat, lab, clin, clin_lab) {
  dat <- copy(dat)[, St := droplevels(St)]
  # a covariate that has collapsed to one level in a stratum breaks coxph
  terms_ <- unlist(strsplit(clin, " \\+ "))
  terms_ <- terms_[vapply(terms_, function(k) nlevels(droplevels(dat[[k]])) > 1L, logical(1))]
  rhs_ <- paste(terms_, collapse = " + ")
  f <- function(lead) coxph(as.formula(paste0("Surv(time, ev) ~ ", lead, " + ", rhs_)), data = dat)
  m_base <- f("kiz + siaz"); m_k <- f("kiz"); m_s <- f("siaz")
  sk <- summary(m_k)$conf.int; ss <- summary(m_s)$conf.int
  pk <- summary(m_k)$coefficients; ps <- summary(m_s)$coefficients
  data.table(stratum = lab, covariates = clin_lab, n = nrow(dat), ev = sum(dat$ev),
             HR_Ki67 = sk["kiz", 1], lo_Ki67 = sk["kiz", 3], hi_Ki67 = sk["kiz", 4],
             p_Ki67 = pk["kiz", 5],
             HR_SIA = ss["siaz", 1], lo_SIA = ss["siaz", 3], hi_SIA = ss["siaz", 4],
             p_SIA = ps["siaz", 5],
             sia_adds = LRT(m_k, m_base), ki_adds = LRT(m_s, m_base))
}

RES <- rbindlist(lapply(c("age <40", "age >=40"), function(st)
  rbind(one_stratum(D[age2 == st], st, WITH,    "grade included (as in Figure 4B)"),
        one_stratum(D[age2 == st], st, WITHOUT, "grade removed"))))

## ---- assert the grade-included arm reproduces step_F61 ---------------------------------------
# if this fails, the grade-free numbers below are not comparable with the published figure
# and must not be reported beside it
K61 <- fread("output/tables/F61_sia_vs_ki67.tsv")
for (st in c("age <40", "age >=40")) {
  a <- RES[stratum == st & covariates == "grade included (as in Figure 4B)"]
  b <- K61[stratum == st]
  if (nrow(b) != 1L) stop(sprintf("F61_sia_vs_ki67 has no row for %s", st))
  for (k in c("n", "ev", "HR_Ki67", "HR_SIA", "sia_adds", "ki_adds"))
    if (abs(as.numeric(a[[k]]) - as.numeric(b[[k]])) > 1e-6)
      stop(sprintf("%s: %s is %.6g here and %.6g in F61, the specification has drifted",
                   st, k, as.numeric(a[[k]]), as.numeric(b[[k]])))
}
cat("  [asserted] the grade-included fits reproduce F61_sia_vs_ki67 exactly\n\n")
fwrite(RES, "output/tables/F81_ki67_grade_free.tsv", sep = "\t")
print(RES[, .(stratum, covariates, n, ev,
              Ki67 = sprintf("%.2f (%.2f-%.2f)", HR_Ki67, lo_Ki67, hi_Ki67),
              SIA  = sprintf("%.2f (%.2f-%.2f)", HR_SIA, lo_SIA, hi_SIA),
              `SIA adds` = signif(sia_adds, 2), `Ki67 adds` = signif(ki_adds, 2))])

## ---- Supplementary Table 9 (written as Supplementary_Table_6.tsv) ---------------------------------
# SCAN-B prints to three decimals, the rule also applied in the manuscript: at two decimals its interval
# rounds to (0.59-1.00) beside p = 0.047 and looks self-contradictory. A cohort rule, not a row rule,
# so it keys on the cohort name.
ci <- function(hr, lo, hi, dp3 = FALSE)
  if (isTRUE(dp3)) sprintf("%.3f (%.3f-%.3f)", hr, lo, hi) else
                   sprintf("%.2f (%.2f-%.2f)", hr, lo, hi)
pp <- function(p) ifelse(p < 0.001, "<0.001",
        sub("\\.$", "", sub("0+$", "", formatC(signif(p, 2), format = "f", digits = 4))))

PART1 <- RES[, .(
  Comparison = sprintf("Ki67 vs SIA, %s", stratum),
  Population = "Luminal A and B, stage I-IIa",
  `Model` = covariates,
  `n / events` = sprintf("%d / %d", n, ev),
  `Proliferation HR (95% CI)` = ci(HR_Ki67, lo_Ki67, hi_Ki67),
  `SIA HR (95% CI)` = ci(HR_SIA, lo_SIA, hi_SIA),
  `SIA adds, p` = pp(sia_adds), `Proliferation adds, p` = pp(ki_adds))]

OR <- fread("output/tables/F61_orthogonality.tsv")[nzchar(cohort)]
OR[, .ord := match(cohort, c("BCY (mIF)", "METABRIC", "TCGA", "SCAN-B"))]
setorder(OR, .ord)
PART2 <- OR[, .(
  Comparison = sprintf("proliferation vs SIA, %s", cohort),
  Population = sprintf("%s, all ages, %s", cohort, endpoint),
  Model = ifelse(cohort == "BCY (mIF)",
                 "grade, stage, systemic treatment, diagnosis period; proliferation is Ki67",
                 "cohort's own covariate set; proliferation is the 11-gene PAM50 score"),
  `n / events` = sprintf("%d / %d", n, ev),
  `Proliferation HR (95% CI)` = ci(HR_prol, lo_prol, hi_prol),
  `SIA HR (95% CI)` = mapply(ci, HR_sia, lo_sia, hi_sia, cohort == "SCAN-B"),
  `SIA adds, p` = pp(sia_adds), `Proliferation adds, p` = pp(prol_adds))]

TAB6 <- rbind(PART1, PART2)
# both columns are populated for every cohort: Figure 4D prints only the "SIA adds" column, so the Results
# claim about proliferation adding in METABRIC and TCGA needs the other one
stopifnot("both incremental directions must be present for every cohort" =
            all(nzchar(TAB6$`SIA adds, p`)) && all(nzchar(TAB6$`Proliferation adds, p`)),
          "Supplementary_Table_6.tsv should have 8 rows" = nrow(TAB6) == 8L)
fwrite(TAB6, "output/tables/Supplementary_Table_6.tsv", sep = "\t")
cat("\n"); print(TAB6[, .(Comparison, `n / events`, `Proliferation HR (95% CI)`,
                          `SIA HR (95% CI)`, `SIA adds, p`, `Proliferation adds, p`)])
cat(sprintf("\nwrote output/tables/{F81_ki67_grade_free,Supplementary_Table_6}.tsv (%d rows)\n",
            nrow(TAB6)))
})

# ---- step_F82_stage_sensitivity_table.R: stage windows, one table ----------------------------------------
local({
# Supplementary Table 2 (written as Supplementary_Table_7.tsv): one table for every stage window, with cohort,
# stage field used, stage window, n/events, endpoint, covariates, HR/CI/p and the reason for the primary window.
# Sources: BCY recomputed from the SPSS file (step_F53's brow() model, DDFS censoring correction from
# lib_bcy_endpoints.R), METABRIC and TCGA from step_F89's stored frames (uniform age + stage, TCGA de-duplicated and
# staged on paper_pathologic_stage), SCAN-B refitted here. Every primary is asserted against F89 first. It also
# produces the BCY numbers of the Discussion (stage IIb weakens the hazard ratio from 0.68 to 0.81, 22 more events).
# External windows are standardised within themselves, as in the published estimates, BCY follows brow(), which
# standardises on the full 832 before subsetting. The table says which per row.
suppressWarnings(suppressMessages({ library(foreign); library(survival); library(data.table) }))
options(warn = 1, width = 240)

z <- function(x) { x <- as.numeric(x); o <- is.finite(x); (x - mean(x[o])) / sd(x[o]) }
# Anchored on F89, the forest that Figure 3C is drawn from (external cohorts adjusted for age + stage on
# expanded populations).
FG <- fread("output/tables/F89_three_cohort_forest.tsv")
# the METABRIC all-stage sensitivity cell is anchored separately, against the output of step_F93
F93 <- fread("output/tables/F93_stage_panel_uniform.tsv")
ROWS <- list()
addrow <- function(cohort, field, window, endpoint, covs, role, why, fit) {
  ROWS[[length(ROWS) + 1]] <<- data.table(
    cohort = cohort, stage_field = field, window = window, endpoint = endpoint,
    covariates = covs, role = role, reason = why,
    n = fit$n, ev = fit$ev, HR = fit$HR, lo = fit$lo, hi = fit$hi, p = fit$p)
}
pull <- function(mod, term_, dat) {
  s <- summary(mod)$coefficients
  list(HR = exp(s[term_, 1]), lo = exp(s[term_, 1] - 1.96 * s[term_, 3]),
       hi = exp(s[term_, 1] + 1.96 * s[term_, 3]), p = s[term_, 5],
       n = nrow(dat), ev = sum(dat$ev))
}

## =============================================================================================
## BCY: stage I-IIa (primary) against stage I-IIb
## =============================================================================================
bd <- suppressWarnings(read.spss("data/bcy_mif/BCY_workingr_832_updated_211024.sav",
      use.value.labels = TRUE, to.data.frame = TRUE, max.value.labels = Inf,
      trim.factor.names = TRUE))
bd <- bcy_apply_endpoint_fix(bd)  # DDFS censored at death for the 27 other-cause deaths before the 2012 review
bd$ev   <- as.integer(as.character(bd$DDFScens2021) == "Distant recurrence")
bd$time <- as.numeric(bd$DDFStime2021)
bd$age2 <- factor(ifelse(grepl("^<", as.character(bd$Age_cat_2)), "<40", ">=40"),
                  levels = c(">=40", "<40"))
bd$El <- factor(as.character(bd$Elston_final_NE)); bd$St <- factor(as.character(bd$Stage_TNM_44))
bd$Sy <- factor(as.character(bd$Syst_treat_NE));   bd$Dm <- factor(as.character(bd$diadtm_final))
# z() on the full 832 and then subset: step_F53's brow() does exactly this, and doing it in the other
# order moves the estimate by about 10%. See the note in step_F81.
bsia <- z(as.numeric(bd$SIA))
bcy_cell <- function(stages) {
  keep <- as.character(bd$Subtype_BCY21) %in% c("Lum A", "Lum B") &
          as.character(bd$Stage_TNM_44) %in% stages
  D <- data.frame(x = bsia, time = bd$time, ev = bd$ev, age2 = bd$age2,
                  El = bd$El, St = bd$St, Sy = bd$Sy, Dm = bd$Dm)[keep, ]
  D <- D[complete.cases(D), ]; D <- D[D$St != "Stage missing", ]; D$St <- droplevels(D$St)
  pull(coxph(Surv(time, ev) ~ x + age2 + El + St + Sy + Dm, data = D), "x", D)
}
BCLIN <- "age group, grade, stage, systemic treatment, diagnosis period"
# The level is printed as "III", not the file's "III-IV". No patient in this cohort is stage IV: Stage_met
# is M0 for all 832 and Stage_TNM gives 82 IIIa + 1 IIIb + 31 IIIc + 0 IV. The TCGA rows keep "III-IV":
# TCGA is analysed across all stages and does contain stage IV patients.
b_iia <- bcy_cell(c("Stage I", "Stage IIa"))
b_iib <- bcy_cell(c("Stage I", "Stage IIa", "Stage IIb"))
addrow("BCY (mIF)", "Stage_TNM_44 (I / IIa / IIb / III)", "stage I-IIa", "DDFS", BCLIN,
       "primary",
       "the paper's population: the early-disease window the cohort can express exactly",
       b_iia)
addrow("BCY (mIF)", "Stage_TNM_44 (I / IIa / IIb / III)", "stage I-IIb", "DDFS", BCLIN,
       "sensitivity",
       "the next window the cohort can express, adding 22 recurrences and moving the estimate towards 1",
       b_iib)

## =============================================================================================
## METABRIC: stage I-II (primary) against all stages
## =============================================================================================
# Uniform regime: both cells come from the frames step_F89 writes and are adjusted for age + stage only.
# step_F93 makes the same two cells, and the all-stage cell is asserted against it below so that the two
# cannot drift apart.
MRES <- fread("output/tables/F89_frame_metabric.tsv")           # the stage I-II window
MALL <- fread("output/tables/F89_frame_metabric_allstage.tsv")  # every stage
met_cell <- function(DD) {
  # standardise on the window, as every external row of this table does
  DD <- copy(DD)[, siaz := z(SIA)]
  pull(coxph(Surv(time, ev) ~ siaz + age + factor(stage), data = DD), "siaz", DD)
}
MCLIN <- "age, stage"
addrow("METABRIC", "Tumor Stage (0-4, single digit)", "stage I-II", METABRIC_ENDPOINT, MCLIN,
       "primary", "the closest window METABRIC can express; it cannot separate IIa from IIb",
       met_cell(MRES))
addrow("METABRIC", "Tumor Stage (0-4, single digit)", "all stages", METABRIC_ENDPOINT, MCLIN,
       "sensitivity", "the wider window the same single-digit field supports, where the estimate sat closer to 1",
       met_cell(MALL))

## =============================================================================================
## TCGA: all stages with stage as a covariate (primary) against stage I-II restricted
## =============================================================================================
# the frame that Figure 3C is fitted on (TCGA is adjusted for age + stage)
Tt <- fread("output/tables/F89_frame_tcga.tsv")          # de-duplicated and staged by step_F89
Tt[, stg2 := factor(stg2, levels = c("I", "II", "III", "IV"))]
tcga_cell <- function(DD) {
  DD <- copy(DD)[, siaz := z(SIA)][, stg2 := droplevels(stg2)]
  rhs <- if (nlevels(DD$stg2) > 1L) "siaz + age + stg2" else "siaz + age"
  pull(coxph(as.formula(paste("Surv(time, ev) ~", rhs)), data = DD), "siaz", DD)
}
TCLIN <- "age, stage (grade is not recorded in TCGA-BRCA)"
addrow("TCGA-BRCA", TCGA_STAGE_COL, "all stages, stage as a covariate", "PFI", TCLIN, "primary",
       "restriction discards 34 of 75 events; the estimate barely moves, so the loss is precision, not signal",
       tcga_cell(Tt))
addrow("TCGA-BRCA", TCGA_STAGE_COL, "stage I-II", "PFI", TCLIN, "sensitivity",
       "shown so the panel's one unrestricted row can be checked against the restricted estimate",
       tcga_cell(Tt[stg2 %in% c("I", "II")]))

## =============================================================================================
## SCAN-B: three windows, all under the uniform age + stage regime
## =============================================================================================
# The three windows are refitted here on the uniform population rule (every patient of the window complete on
# SIA, age and the reconstructed stage) and adjusted for age + stage. The stage I-IIB cell reproduces
# F89_three_cohort_forest.tsv exactly and is asserted against it below.
#
# Reasons for the windows:
#   * the primary is I-IIB, because it is the same clinical window that METABRIC's coarse stage I-II describes
#     (a window is not chosen by its p value),
#   * in the I-IIA cell the association is not unchanged: 0.770 -> 0.808, towards 1, on 79 events rather than 73.
sbc <- fread(SCANB_CLINICAL, sep = "\t", na.strings = c("NA", ""))
sbe <- fread(SCANB_EXPR,     sep = "\t", na.strings = c("NA", ""))
sgc <- names(sbe)[1]; sgs <- sbe[[sgc]]; ssm <- setdiff(names(sbe), sgc)
geS <- function(g) { i <- which(sgs == g); as.numeric(unlist(sbe[i[1], ..ssm])) }
sbc[, assay := trimws(as.character(get(SCANB_ASSAY_COL)))]
smm <- match(ssm, sbc[["assay"]])
epS <- scanb_endpoint(sbc, smm, which = SCANB_ENDPOINT_KEY)
SB <- data.table(assay = ssm,
  lum = sbc[[SCANB_PAM50_COL]][smm] %in% c("LumA", "LumB"),
  fup = sbc[["Follow.up.cohort"]][smm] %in% TRUE,
  pat = sbc[["Patient"]][smm], grp = as.character(sbc[["ClinGroup"]][smm]),
  CD8A = geS("CD8A"), C1Q = rowMeans(cbind(geS("C1QA"), geS("C1QB"), geS("C1QC")), na.rm = TRUE),
  age = as.numeric(sbc[["Age_5y_bin_upper"]][smm]),
  pT_raw = sbc[["pT"]][smm], ln_raw = sbc[["LN.spec"]][smm],
  time = epS$time, ev = epS$ev)
SB <- SB[fup == TRUE & lum == TRUE & grepl("^ERpHER2n", grp)]
setorder(SB, pat, assay); SB <- SB[!duplicated(pat)]
SB[, SIA := CD8A / (CD8A + C1Q)]
SB <- SB[is.finite(time) & time > 0 & !is.na(ev) & is.finite(SIA) & is.finite(age)]
.t1 <- function(pT) pT %in% c("T1mi", "T1a", "T1b", "T1c")
.n0 <- function(LN) LN %in% c("N0", "SubMicroMet")
.n1 <- function(LN) LN == "1to3"
SB[, I_IIA := (.t1(pT_raw) & (.n0(ln_raw) | .n1(ln_raw))) | (pT_raw == "T2" & .n0(ln_raw))]
SB[, I_IIB := scanb_stage_I_IIB(pT_raw, ln_raw)]
# The unrestricted row still needs a stage term, and scanb_stage_levels() stops at IIB, so the reconstruction
# is carried one level further. Under AJCC 7 with no distant disease every combination outside I-IIB is
# stage III, so the fourth level is exact rather than a residual bucket. 13 patients have no pT or no node
# status and cannot be staged. The uniform population rule drops them, so the unrestricted row is 3,213
# and not 3,226.
SB[, stg4 := factor(fifelse(is.na(pT_raw) | is.na(ln_raw), NA_character_,
              fifelse(.t1(pT_raw) & .n0(ln_raw), "I",
              fifelse((pT_raw == "T2" & .n0(ln_raw)) | (.t1(pT_raw) & .n1(ln_raw)), "IIA",
              fifelse((pT_raw == "T2" & .n1(ln_raw)) | (pT_raw == "T3" & .n0(ln_raw)),
                      "IIB", "III")))),
              levels = c("I", "IIA", "IIB", "III"))]
sb_cell <- function(DD) {
  DD <- copy(DD)[, siaz := z(SIA)][, stg := droplevels(stg4)]
  pull(coxph(Surv(time, ev) ~ siaz + age + stg, data = DD), "siaz", DD)
}
SCLIN <- "age, stage"
addrow("SCAN-B", "reconstructed from pT and lymph-node status", "stage I-IIB",
       SCANB_ENDPOINT_KEY, SCLIN, "primary",
       "the same clinical window METABRIC's coarse stage I-II describes, so the two stage-restricted external cohorts share one definition",
       sb_cell(SB[I_IIB == TRUE]))
addrow("SCAN-B", "reconstructed from pT and lymph-node status", "stage I-IIA",
       SCANB_ENDPOINT_KEY, SCLIN, "sensitivity",
       "the exact match to the BCY window, costing 32 of the 111 recurrences and moving the estimate towards 1",
       sb_cell(SB[I_IIA == TRUE]))
addrow("SCAN-B", "reconstructed from pT and lymph-node status", "unrestricted",
       SCANB_ENDPOINT_KEY, SCLIN, "sensitivity",
       "every stageable patient, shown so both restrictions can be read against the whole cohort",
       sb_cell(SB[!is.na(stg4)]))

TAB <- rbindlist(ROWS)

## =============================================================================================
## Anchors: every primary must reproduce the published forest exactly
## =============================================================================================
anchor <- function(coh_rx, want_pop) {
  g <- TAB[grepl(coh_rx, cohort) & role == "primary"]
  f <- FG[startsWith(cohort, sub("-BRCA", "", coh_rx)) & var == "SIA" &
          !(cohort == "SCAN-B" & endpoint == "RFi")]
  stopifnot("primary row not unique" = nrow(g) == 1L, "F89 row not unique" = nrow(f) == 1L)
  if (abs(g$HR - f$HR) > 1e-6 || g$n != f$n || g$ev != f$ev)
    stop(sprintf("%s primary is %.4f on %d/%d here and %.4f on %d/%d in F89",
                 coh_rx, g$HR, g$n, g$ev, f$HR, f$n, f$ev))
  cat(sprintf("  anchor OK  %-10s %-32s HR = %.4f  (%d / %d)\n",
              coh_rx, want_pop, g$HR, g$n, g$ev))
}
cat("\n=== every primary window reproduces the published estimate ===\n")
anchor("BCY", "stage I-IIa"); anchor("METABRIC", "stage I-II")
anchor("TCGA", "all stages"); anchor("SCAN-B", "stage I-IIB")

# METABRIC all stages is also computed by step_F93, so this cell is asserted against that source.
.g <- TAB[cohort == "METABRIC" & window == "all stages"]
.w <- F93[cohort == "METABRIC" & pop == "all stages" & var == "SIA"]
stopifnot("METABRIC all-stage row not unique" = nrow(.g) == 1L && nrow(.w) == 1L)
if (abs(.g$HR - .w$HR) > 1e-6 || .g$n != .w$n || .g$ev != .w$ev)
  stop(sprintf("METABRIC all stages is %.4f on %d/%d here and %.4f on %d/%d in F93",
               .g$HR, .g$n, .g$ev, .w$HR, .w$n, .w$ev))
cat(sprintf("  anchor OK  %-10s %-32s HR = %.4f  (%d / %d)\n",
            "METABRIC", "all stages (Supp Fig 5B)", .g$HR, .g$n, .g$ev))

## =============================================================================================
## Report
## =============================================================================================
cat("\n=== stage sensitivity, adjusted, per standard deviation of SIA ===\n")
print(TAB[, .(cohort, window, role, n, ev, HR = round(HR, 3),
              CI = sprintf("%.3f-%.3f", lo, hi), p = signif(p, 3))], row.names = FALSE)
fwrite(TAB, "output/tables/F82_stage_sensitivity.tsv", sep = "\t")

# SCAN-B to three decimals, every other cohort to two
ci <- function(coh, hr, lo, hi) ifelse(coh == "SCAN-B",
        sprintf("%.3f (%.3f-%.3f)", hr, lo, hi), sprintf("%.2f (%.2f-%.2f)", hr, lo, hi))
pp <- function(p) ifelse(p < 0.001, "<0.001",
        sub("\\.$", "", sub("0+$", "", formatC(signif(p, 2), format = "f", digits = 4))))
S7 <- TAB[, .(Cohort = cohort, `Stage field used` = stage_field, `Stage window` = window,
              Endpoint = endpoint, `n / events` = sprintf("%d / %d", n, ev),
              Covariates = covariates, `SIA HR (95% CI)` = ci(cohort, HR, lo, hi),
              p = pp(p), Role = role, `Why this window` = reason)]
fwrite(S7, "output/tables/Supplementary_Table_7.tsv", sep = "\t")
cat(sprintf("\nwrote output/tables/{F82_stage_sensitivity,Supplementary_Table_7}.tsv (%d rows)\n",
            nrow(S7)))

## the two numbers the Discussion quotes
cat(sprintf("\nBCY stage window, for the Discussion sentence: I-IIa %.2f on %d/%d -> I-IIb %.2f on %d/%d (%+d events)\n",
            b_iia$HR, b_iia$n, b_iia$ev, b_iib$HR, b_iib$n, b_iib$ev, b_iib$ev - b_iia$ev))
})

# ---- step_F85_build_supp_tables_8_9.R: presentation TSVs of the adjustment-set, Ki67-high and young-external tables ----------------------------------------
local({
# Presentation TSVs for Supplementary Tables 12, 11 and 3 (written as Supplementary_Table_8, _9 and _10.tsv).
# Values are asserted against their producers, formatting only, no refitting.
# Table 12 (_8): SIA per SD in the external cohorts by age threshold (<40, <45, <50, SCAN-B <= because its
# age is a 5-year bin), published stage windows, unadjusted and adjusted with each cohort's covariate set, both
# SCAN-B endpoints, pooled per threshold, BCY young reference rows. A sensitivity analysis: the thresholds were
# chosen after the under-40 rows were seen. Source: F84_young_external_sia.tsv.
# Table 11 (_9): cohort-wide SIA tertiles restricted to the high-proliferation half, highest and middle
# versus lowest, per cohort plus pooled, as in Figure 4C, rank-based, so independent of each cohort's SIA scale.
# Source: F89_trichotomised.tsv and F89_trichotomised_pooled.tsv.
suppressWarnings(suppressMessages(library(data.table)))
options(warn = 1)

fmt <- function(h, l, u, dig = 2) fifelse(is.finite(h),
        sprintf(paste0("%.", dig, "f (%.", dig, "f-%.", dig, "f)"), h, l, u), "--")
pfmt <- function(p) fifelse(is.finite(p),
        fifelse(p < 0.001, "<0.001", sprintf("%.3f", p)), "--")

## ---- Supplementary Table 12 (written as Supplementary_Table_8.tsv) --------------------------------
F84 <- fread("output/tables/F84_young_external_sia.tsv")
stopifnot(nrow(F84) > 20)
# published windows only, plus the BCY reference and the pooled rows for those windows
keep <- F84[
  (cohort == "TCGA"     & grepl("^all stages, age <", population)) |
  (cohort == "METABRIC" & grepl("^stage I-II, age <", population)) |
  (cohort == "SCAN-B"   & grepl("^stage I-IIB, age <=", population)) |
  (cohort == "BCY (mIF)") |
  (grepl("^POOLED", cohort) & grepl("published windows", population))]
# assertions against the stored producer values
a <- function(coh, popl, mod, hr) {
  r <- keep[cohort == coh & population == popl & grepl(mod, model, fixed = TRUE)]
  stopifnot(nrow(r) >= 1)
  if (!is.na(hr)) stopifnot(abs(r$HR[1] - hr) < 0.005)
}
a("SCAN-B", "stage I-IIB, age <=50", "unadjusted", 0.43)
a("METABRIC", "stage I-II, age <40", "unadjusted", 1.15)
a("TCGA", "all stages, age <50", "unadjusted", 0.76)
stopifnot(abs(keep[grepl("^POOLED", cohort) & population == "published windows, age <50" &
                   model == "unadjusted", HR] - 0.80) < 0.005)

T8 <- keep[, .(
  Cohort = cohort,
  Population = population,
  Endpoint = endpoint,
  Model = model,
  n = as.character(n),
  Events = as.character(events),
  `HR per SD (95% CI)` = fmt(HR, lo, hi),
  p = pfmt(p),
  Note = note)]
fwrite(T8, "output/tables/Supplementary_Table_8.tsv", sep = "\t")

## ---- Supplementary Table 11 (written as Supplementary_Table_9.tsv) -------------------------------
# uniform regime sources
TRI <- fread("output/tables/F89_trichotomised.tsv")
TPL <- fread("output/tables/F89_trichotomised_pooled.tsv")
stopifnot(nrow(TRI) == 3L, "TCGA" %in% TRI$cohort,
          abs(TRI[cohort == "METABRIC", HR_high] - 0.703) < 0.005,
          abs(TRI[cohort == "SCAN-B",   HR_high] - 0.577) < 0.005,
          TRI[cohort == "TCGA", paste(ev_low, ev_med, ev_high)] == "17 14 11",
          abs(TPL$HR_fixed - 0.665) < 0.005)

T9 <- TRI[, .(
  Cohort = cohort,
  `n (low/medium/high SIA)` = sprintf("%d / %d / %d", n_low, n_med, n_high),
  `Events (low/medium/high)` = sprintf("%d / %d / %d", ev_low, ev_med, ev_high),
  `Medium vs low, HR (95% CI)` = fmt(HR_med, lo_med, hi_med),
  p_medium = pfmt(p_med),
  `High vs low, HR (95% CI)` = fmt(HR_high, lo_high, hi_high),
  p_high = pfmt(p_high),
  Note = fifelse(is.finite(HR_high), "", "below the 12-event floor, no estimate"))]
T9 <- rbind(T9, data.table(
  Cohort = "Pooled (METABRIC + SCAN-B)",
  `n (low/medium/high SIA)` = "--",
  `Events (low/medium/high)` = sprintf("%d total", TPL$ev),
  `Medium vs low, HR (95% CI)` = "--", p_medium = "--",
  `High vs low, HR (95% CI)` = fmt(TPL$HR_fixed, TPL$lo_fixed, TPL$hi_fixed),
  p_high = pfmt(TPL$p_fixed),
  Note = sprintf("fixed effect; I2 = %.0f%%, Q p = %.2f", TPL$I2, TPL$p_Q)))
fwrite(T9, "output/tables/Supplementary_Table_9.tsv", sep = "\t")

## ---- Supplementary Table 3 (written as Supplementary_Table_10.tsv): prespecified vs uniform models ---
# The Methods promise the prespecified fully adjusted estimates in the Supplement. This table gives whole-cohort
# SIA per SD under the cohort-specific covariate sets specified before analysis (F53) and under the uniform
# age + stage models on the expanded populations (F89), plus the same-patients uniform variant for SCAN-B (F88),
# so that the covariate and population steps are separable.
F53T <- fread("output/tables/F53_three_cohort_forest.tsv")
F89T <- fread("output/tables/F89_three_cohort_forest.tsv")
F88T <- fread("output/tables/F88_uniform_check_fig3c.tsv")
r10 <- function(coh, dt, mod, note = "") {
  r <- dt[cohort == coh & var == "SIA"][1]
  data.table(Cohort = coh, Model = mod, n = as.character(r$n), Events = as.character(r$ev),
             `HR per SD (95% CI)` = fmt(r$HR, r$lo, r$hi, 3), p = pfmt(r$p), Note = note)
}
sx <- F88T[cohort == "SCAN-B" & model == "uniform (age + stage)"][1]
T10 <- rbindlist(list(
  r10("METABRIC", F53T[endpoint != "RFi"], "prespecified (age + grade + stage)"),
  r10("METABRIC", F89T[endpoint != "RFi"], "uniform (age + stage)", "grade-missing readmitted"),
  r10("TCGA", F53T, "prespecified (age + stage)"),
  r10("TCGA", F89T, "uniform (age + stage)", "identical model and population"),
  r10("SCAN-B", F53T[endpoint == SCANB_ENDPOINT_KEY], "prespecified (full covariate set)"),
  data.table(Cohort = "SCAN-B", Model = "uniform (age + stage), same patients",
             n = as.character(sx$n), Events = as.character(sx$ev),
             `HR per SD (95% CI)` = fmt(sx$HR, sx$lo, sx$hi, 3), p = pfmt(sx$p),
             Note = "isolates the covariate change"),
  r10("SCAN-B", F89T[endpoint == SCANB_ENDPOINT_KEY], "uniform (age + stage)",
      "grade/period/treatment-missing readmitted")))
stopifnot(nrow(T10) == 7L)
fwrite(T10, "output/tables/Supplementary_Table_10.tsv", sep = "\t")

cat(sprintf("wrote Supplementary_Table_8.tsv (%d), 9 (%d) and 10 (%d rows)\n",
            nrow(T8), nrow(T9), nrow(T10)))
})

# ---- step_F90_supp_table_1.R: patient and tumour characteristics, follow-up ----------------------------------------
local({
# Supplementary Table 4 (written as Supplementary_Table_1.tsv): patient and tumour characteristics and
# follow-up, in columns age <40, age >=40 and the whole cohort (the design over-sampled young women, so the two
# groups are not a random split). Age comes from Age_cat_2, not Age_cont, which is corrupted in this file,
# Age_cat gives the four sampling bands and is reported too, because those bands are the sampling frame.
# Variables are those the other scripts use: Subtype_BCY21, Stage_TNM_44, Elston_final_NE, Syst_treat_NE,
# diadtm_final, Re_Inflammatory_1 (visual mTIL), SIA_cat, DDFS and BCSS times and events. p values compare <40
# with >=40 (chi-square, Fisher when any expected count is below 5) and are descriptive: the groups differ by design.
suppressWarnings(suppressMessages({ library(foreign); library(data.table); library(survival) }))
options(warn = 1)

d <- suppressWarnings(read.spss("data/bcy_mif/BCY_workingr_832_updated_211024.sav",
      use.value.labels = TRUE, to.data.frame = TRUE, max.value.labels = Inf, trim.factor.names = TRUE))
d <- bcy_apply_endpoint_fix(d)   # BCSS time is the date of death

stopifnot("the cohort is 832 women" = nrow(d) == 832L)

young <- grepl("^<", as.character(d$Age_cat_2))
stopifnot("Age_cat_2 must split the cohort in two" = !any(is.na(young)))
grp <- factor(ifelse(young, "<40", ">=40"), levels = c("<40", ">=40"))
cat(sprintf("age split: %d under 40, %d aged 40 or over\n", sum(young), sum(!young)))

rows <- list()
add <- function(label, a, b, c, p = "") rows[[length(rows) + 1]] <<-
  data.table(Characteristic = label, `Age <40` = a, `Age >=40` = b, `All patients` = c, p = p)

pct <- function(k, n) sprintf("%d (%.0f%%)", k, 100 * k / n)
ptest <- function(v) {
  v <- factor(as.character(v)); ok <- !is.na(v)
  tb <- table(v[ok], grp[ok])
  if (nrow(tb) < 2) return("")
  # Fisher when the chi-square approximation is not safe, which happens in the small
  # subtype and stage cells, simulate for tables too big for the exact test.
  p <- tryCatch({
    e <- suppressWarnings(chisq.test(tb)$expected)
    if (any(e < 5)) fisher.test(tb, simulate.p.value = any(dim(tb) > 4), B = 1e5)$p.value
    else chisq.test(tb)$p.value
  }, error = function(...) NA_real_)
  if (is.na(p)) "" else if (p < 0.001) "<0.001" else sprintf("%.3f", p)
}
block <- function(label, v, order_levels = NULL) {
  v <- factor(as.character(v))
  if (!is.null(order_levels)) v <- factor(as.character(v), levels = order_levels)
  add(label, "", "", "", ptest(v))
  for (L in levels(v)) {
    k <- c(sum(v[young] == L, na.rm = TRUE), sum(v[!young] == L, na.rm = TRUE), sum(v == L, na.rm = TRUE))
    add(paste0("   ", L), pct(k[1], sum(young)), pct(k[2], sum(!young)), pct(k[3], nrow(d)))
  }
  nmiss <- c(sum(is.na(v[young])), sum(is.na(v[!young])), sum(is.na(v)))
  if (nmiss[3] > 0) add("   not available", nmiss[1], nmiss[2], nmiss[3])
}

add("Patients, n", sum(young), sum(!young), nrow(d))
block("Age band at diagnosis", d$Age_cat, c("<35", "35-39", "40-49", "50-69"))
# The labels are the file's own, not the paper's prose: "Triple neg" not TNBC, and HER2-positive is split
# across "Lum Her2" and "Her2 exp" as the Results describe it (14% HER2-positive, of which 53% luminal
# and 47% non-luminal).
block("Surrogate subtype", d$Subtype_BCY21,
      c("Lum A", "Lum B", "Lum Her2", "Her2 exp", "Triple neg", "Unclassified"))
.stage <- as.character(d$Stage_TNM_44); .stage[.stage == "Stage missing"] <- NA
# The file's label for the top stage band is "Stage III-IV", which is wrong for this cohort: no patient is
# stage IV (Stage_met is M0 for all 832, and Stage_TNM resolves the same 114 patients as 82 IIIa + 1 IIIb +
# 31 IIIc + 0 IV). Stage_TNM_33, whose distribution is identical, already labels them "Stage III".
# Recoded for display only, after matching on the file's label: several scripts filter on the literal value
# "Stage III-IV", so renaming the level in the data would break them without a warning.
stopifnot("Stage_TNM_44 no longer carries the level this recode targets" =
            "Stage III-IV" %in% .stage,
          "a stage IV patient has appeared. The recode to 'Stage III' is no longer safe" =
            all(as.character(d$Stage_met) == "M0"))
.stage[.stage == "Stage III-IV"] <- "Stage III"
block("Stage", .stage, c("Stage I", "Stage IIa", "Stage IIb", "Stage III"))
block("Histological grade (Elston)", d$Elston_final_NE)
block("Visual TIL grade (mTIL)", d$Re_Inflammatory_1, c("None or mild", "Moderate", "Strong"))
block("SIA tertile (cohort-wide)", d$SIA_cat, c("Low", "Medium", "High"))
block("Systemic treatment", d$Syst_treat_NE)
block("Period of diagnosis", d$diadtm_final)

# ---- follow-up and events -------------------------------------------------------------------
# futime2021 is the corrected time to death or last contact (lib_bcy_endpoints.R). Median follow-up is
# reported by the reverse Kaplan-Meier method (censoring as the event), the standard for potential follow-up
# in a cohort where about a quarter of the patients stop in 2011-12 (no 2021 record review). The plain
# median of the corrected times is printed in the log for comparison.
ft <- as.numeric(d$futime2021)
.dead <- as.integer(as.character(d$Cens2021) == "Dead")
.rkm <- function(i) unname(summary(survival::survfit(survival::Surv(ft[i], 1 - .dead[i]) ~ 1))$table["median"])
med <- function(i) sprintf("%.1f", .rkm(i))
add("Median follow-up, years (reverse Kaplan-Meier)", med(young), med(!young), med(rep(TRUE, nrow(d))))
dd <- as.integer(as.character(d$DDFScens2021) == "Distant recurrence")
bc <- as.integer(as.character(d$BCcens2021) == "Breast cancer death")
add("Distant recurrence, n", pct(sum(dd[young], na.rm = TRUE), sum(young)),
    pct(sum(dd[!young], na.rm = TRUE), sum(!young)), pct(sum(dd, na.rm = TRUE), nrow(d)))
add("Breast cancer death, n", pct(sum(bc[young], na.rm = TRUE), sum(young)),
    pct(sum(bc[!young], na.rm = TRUE), sum(!young)), pct(sum(bc, na.rm = TRUE), nrow(d)))

T1 <- rbindlist(rows)
# ---- assertions against what the paper already states ---------------------------------------
stopifnot("the age groups must sum to the cohort" = sum(young) + sum(!young) == 832L)
.sub <- table(as.character(d$Subtype_BCY21))
.her2 <- .sub[["Lum Her2"]] + .sub[["Her2 exp"]]
cat(sprintf("subtype check: LumA %d, LumB %d, triple negative %d, HER2-positive %d\n",
            .sub[["Lum A"]], .sub[["Lum B"]], .sub[["Triple neg"]], .her2))
# the Results say 29% Lum A, 29% Lum B, 21% TNBC, 14% HER2-positive and 7% unclassified
stopifnot("Lum A share must match the Results" = abs(100 * .sub[["Lum A"]] / 832 - 29) < 1.0,
          "Lum B share must match the Results" = abs(100 * .sub[["Lum B"]] / 832 - 29) < 1.0,
          "triple-negative share must match"   = abs(100 * .sub[["Triple neg"]] / 832 - 21) < 1.0,
          "HER2-positive share must match"     = abs(100 * .her2 / 832 - 14) < 1.0,
          "unclassified share must match"      = abs(100 * .sub[["Unclassified"]] / 832 - 7) < 1.0)
.md <- .rkm(rep(TRUE, nrow(d)))
cat(sprintf("median follow-up: reverse Kaplan-Meier %.2f y (young %.2f, older %.2f), plain median of corrected times %.2f y\n",
            .md, .rkm(young), .rkm(!young), median(ft, na.rm = TRUE)))
stopifnot("median follow-up must match the Results (18.4 years, reverse Kaplan-Meier)" = abs(.md - 18.41) < 0.15)

fwrite(T1, "output/tables/Supplementary_Table_1.tsv", sep = "\t", quote = FALSE)
cat(sprintf("wrote output/tables/Supplementary_Table_1.tsv (%d rows)\n", nrow(T1)))
cat(sprintf("median follow-up %.2f y | %d distant recurrences | %d breast cancer deaths\n",
            .md, sum(dd, na.rm = TRUE), sum(bc, na.rm = TRUE)))
})

# ---- step_FT_build_supp_tables.R: visual vs digital TILs, model spelled out ----------------------------------------
local({
# Supplementary Table 5 (written as Supplementary_Table_3.tsv, visual and digital TILs) and Supplementary_Table_2.tsv
# (crude vs adjusted, covariates added one at a time to the visual mTIL model, not published), with the model spelled out: population, endpoint and what the
# adjusted model contains. Model as in Figure 2C: complete cases, "Stage missing" dropped, adjusted = age
# (<40 vs >=40) + tumour grade + stage + systemic treatment + year of diagnosis. Digital measures are z-scores
# of log1p(density), mTIL is the 1-3 ordinal score. Population OUTPOP = luminal A+B, stage I-IIa, endpoint
# DDFS. Every HR/CI string is asserted against the stored tsv, so the tables cannot drift from Figure 2C.
suppressWarnings(suppressMessages({ library(foreign); library(survival); library(data.table) }))
options(warn = 1, width = 200)

d <- suppressWarnings(read.spss("data/bcy_mif/BCY_workingr_832_updated_211024.sav",
      use.value.labels = TRUE, to.data.frame = TRUE, max.value.labels = Inf, trim.factor.names = TRUE))
d <- bcy_apply_endpoint_fix(d)  # DDFS censored at death for the 27 other-cause deaths before the 2012 review
n_ <- function(v) as.numeric(d[[v]])
d$ev   <- as.integer(as.character(d$DDFScens2021) == "Distant recurrence")
d$time <- as.numeric(d$DDFStime2021)
d$mTIL <- as.integer(factor(as.character(d$Re_Inflammatory_1),
                            levels = c("None or mild", "Moderate", "Strong")))
d$LYM   <- n_("CD8") + n_("CD4") + n_("CD20")
d$LYM_T <- n_("CD8_T") + n_("CD4_T") + n_("CD20_T")
d$LYM_S <- n_("CD8_S") + n_("CD4_S") + n_("CD20_S")
d$age2 <- factor(ifelse(grepl("^<", as.character(d$Age_cat_2)), "<40", ">=40"), levels = c(">=40","<40"))
d$El <- factor(as.character(d$Elston_final_NE)); d$St <- factor(as.character(d$Stage_TNM_44))
d$Sy <- factor(as.character(d$Syst_treat_NE));   d$Dm <- factor(as.character(d$diadtm_final))
LUM    <- as.character(d$Subtype_BCY21) %in% c("Lum A", "Lum B")
OUTPOP <- LUM & as.character(d$Stage_TNM_44) %in% c("Stage I", "Stage IIa")
z <- function(x) { x <- as.numeric(x); o <- is.finite(x); (x - mean(x[o]))/sd(x[o]) }
FULL <- "age2 + El + St + Sy + Dm"

cox <- function(vec, adj = "", sub = OUTPOP) {
  D <- data.frame(zz = vec, time = d$time, ev = d$ev, age2 = d$age2,
                  El = d$El, St = d$St, Sy = d$Sy, Dm = d$Dm)[sub, ]
  D <- D[complete.cases(D), ]; D <- D[D$St != "Stage missing", ]; D$St <- droplevels(D$St)
  f <- coxph(as.formula(paste0("Surv(time, ev) ~ zz",
                               if (nzchar(adj)) paste0(" + ", adj) else "")), data = D)
  s <- summary(f)$coefficients
  list(HR = exp(s["zz",1]), lo = exp(s["zz",1]-1.96*s["zz",3]), hi = exp(s["zz",1]+1.96*s["zz",3]),
       p = s["zz",5], n = f$n, e = f$nevent)
}
hrci <- function(b) sprintf("%.2f (%.2f-%.2f)", b$HR, b$lo, b$hi)
pf   <- function(p) if (p < 0.001) sprintf("%.4f", p) else sprintf("%.3g", p)

MEAS <- list(c("visual mTIL","mTIL"), c("digital TILs","LYM"), c("TILs, tumour","LYM_T"),
             c("TILs, stroma","LYM_S"), c("CD8","CD8"), c("CD8, tumour","CD8_T"),
             c("CD8, stroma","CD8_S"), c("CD4","CD4"), c("B cells","CD20"))

T3 <- rbindlist(lapply(MEAS, function(m) {
  v <- if (m[2] == "mTIL") d$mTIL else z(log1p(n_(m[2])))
  u <- cox(v, ""); a <- cox(v, FULL)
  data.table(Measure = m[1], n = u$n, Events = u$e,
             `Unadjusted HR (95% CI)` = hrci(u), `Unadjusted p` = pf(u$p),
             `Adjusted HR (95% CI)` = hrci(a),   `Adjusted p`   = pf(a$p))
}))

## ---- covariates added one at a time to the visual mTIL model (Supplementary_Table_2.tsv) ----
CV <- list(c("+ year of diagnosis","Dm"), c("+ systemic treatment","Sy"),
           c("+ age (<40 vs >=40)","age2"), c("+ stage","St"), c("+ tumour grade","El"))
crude <- cox(d$mTIL, "")
T2 <- rbindlist(c(
  list(data.table(Model = "crude", `Hazard ratio (95% CI)` = hrci(crude), p = pf(crude$p),
                  `% of crude effect removed` = "-")),
  lapply(CV, function(cv) { b <- cox(d$mTIL, cv[2])
    data.table(Model = cv[1], `Hazard ratio (95% CI)` = hrci(b), p = pf(b$p),
               `% of crude effect removed` = sprintf("%.0f%%", 100*(1 - log(b$HR)/log(crude$HR)))) }),
  list({ b <- cox(d$mTIL, FULL)
    data.table(Model = "all of the above", `Hazard ratio (95% CI)` = hrci(b), p = pf(b$p),
               `% of crude effect removed` = sprintf("%.0f%%", 100*(1 - log(b$HR)/log(crude$HR)))) })))

## ---- assert against the stored tsv so the tables cannot drift from Figure 2C -----------
# Compare the intersection, not the whole column: Figure 2C publishes five measures, whereas this table also
# has four compartment-resolved rows (tumour / stroma) that exist only here. The check is that every measure
# Figure 2C does publish agrees with this table exactly.
old3 <- fread("output/tables/Table_S_crude_vs_adjusted.tsv", sep = "\t")
common <- intersect(T3$Measure, old3$Measure)
stopifnot("Figure 2C and this table no longer share the five published measures" =
            length(common) >= 5L)
a <- T3[match(common, Measure)]; b <- old3[match(common, Measure)]
stopifnot(identical(a$`Unadjusted HR (95% CI)`, b$`Unadjusted HR (95% CI)`),
          identical(a$`Adjusted HR (95% CI)`,   b$`Adjusted HR (95% CI)`))
cat(sprintf("anchor: %d measures checked against Figure 2C (%s)\n",
            length(common), paste(common, collapse = ", ")))
old2 <- fread("output/tables/Table_S_decomposition.tsv", sep = "\t")
stopifnot(identical(T2$Model, old2$Model),
          identical(T2$`Hazard ratio (95% CI)`, old2$`Hazard ratio (95% CI)`))
cat("assertions passed: both tables reproduce the stored values exactly\n\n")

cat("--- Supplementary Table 3 ---\n"); print(T3, row.names = FALSE)
cat("\n--- Supplementary Table 2 ---\n"); print(T2, row.names = FALSE)
nsig <- sum(as.numeric(T3$`Unadjusted p`[-1]) < 0.05)
cat(sprintf("\nNote: %d of the 8 digital measures are significant unadjusted, %d adjusted.\n", nsig,
            sum(as.numeric(T3$`Adjusted p`[-1]) < 0.05)))

fwrite(T3, "output/tables/Supplementary_Table_3.tsv", sep = "\t")
fwrite(T2, "output/tables/Supplementary_Table_2.tsv", sep = "\t")
cat("wrote output/tables/Supplementary_Table_{2,3}.tsv\n")
})

# ---- step_F55_ph_timevarying.R: does the SIA effect fade with time ----------------------------------------
local({
# Does the SIA effect fade with time? Proportional-hazards test (cox.zph on the marker term) and
# administratively censored refits at several horizons, for SIA, CD8 and the macrophage arm (M2), in BCY,
# METABRIC, TCGA and SCAN-B. Populations, endpoints and models are those of F53_three_cohort_forest.tsv, and the
# full-follow-up column is asserted against it (see the anchor block). All three markers are tested: if CD8 and the
# macrophage arm fade in the same way, that is a property of immune infiltration, not of SIA. Truncation is
# administrative censoring, not selection: nobody is dropped, follow-up is cut at the horizon.
suppressWarnings(suppressMessages({ library(survival); library(data.table); library(foreign) }))
options(warn = 1, width = 210)

z <- function(x) { x <- as.numeric(x); o <- is.finite(x); (x - mean(x[o]))/sd(x[o]) }

# =====================================================================================
# 1. BCY mIF: luminal A+B, stage I-IIa, DDFS
# =====================================================================================
bd <- suppressWarnings(read.spss("data/bcy_mif/BCY_workingr_832_updated_211024.sav",
      use.value.labels = TRUE, to.data.frame = TRUE, max.value.labels = Inf, trim.factor.names = TRUE))
bd <- bcy_apply_endpoint_fix(bd)  # DDFS censored at death for the 27 other-cause deaths before the 2012 review
bn <- function(v) as.numeric(bd[[v]])
bd$ev   <- as.integer(as.character(bd$DDFScens2021) == "Distant recurrence")
bd$time <- as.numeric(bd$DDFStime2021)
bd$age2 <- factor(ifelse(grepl("^<", as.character(bd$Age_cat_2)), "<40", ">=40"), levels = c(">=40","<40"))
bd$El <- factor(as.character(bd$Elston_final_NE)); bd$St <- factor(as.character(bd$Stage_TNM_44))
bd$Sy <- factor(as.character(bd$Syst_treat_NE));   bd$Dm <- factor(as.character(bd$diadtm_final))
BSUB <- as.character(bd$Subtype_BCY21) %in% c("Lum A","Lum B") &
        as.character(bd$Stage_TNM_44) %in% c("Stage I","Stage IIa")

bdat <- function(v) {
  D <- data.frame(x = z(v), time = bd$time, ev = bd$ev, age2 = bd$age2,
                  El = bd$El, St = bd$St, Sy = bd$Sy, Dm = bd$Dm)[BSUB, ]
  D <- D[complete.cases(D), ]; D <- D[D$St != "Stage missing", ]; D$St <- droplevels(D$St); D
}
BCY <- list(CD8 = bdat(log1p(bn("CD8"))), M2 = bdat(log1p(bn("M2"))), SIA = bdat(bn("SIA")))
BFORM <- Surv(time, ev) ~ x + age2 + El + St + Sy + Dm
cat(sprintf("BCY DDFS follow-up: median %.1f, max %.1f (time units as stored)\n",
            median(BCY$SIA$time), max(BCY$SIA$time)))

# =====================================================================================
# 2. METABRIC: luminal, HER2-negative (IHC/FISH), stage 1-2, relapse-free survival
# =====================================================================================
mc  <- fread("data/metabric/brca_metabric_clinical_data-2.tsv", sep = "\t", na.strings = c("NA",""))
mex <- fread("data/metabric/metabric_mrna_selected_genes.tsv", sep = "\t", na.strings = c("NA",""))
icx <- grep("Patient ID", names(mc), value = TRUE)[1]
pcx <- grep("Pam50", names(mc), value = TRUE)[1]
gc2 <- names(mex)[1]; sy2 <- mex[[gc2]]; sm2 <- setdiff(names(mex), gc2)
mm2 <- match(sm2, mc[[icx]])
lin <- function(x, is_log) {                       # METABRIC is log2. Same check as F45/F53
  v <- if (is_log) 2^as.numeric(x) else as.numeric(x)
  stopifnot(all(is.finite(v) | is.na(v)), max(v, na.rm = TRUE) < 1e7); v
}
ge2 <- function(s) { i <- which(sy2 == s); lin(unlist(mex[i[1], ..sm2]), is_log = TRUE) }
vit <- as.character(mc[["Patient's Vital Status"]][mm2])
K <- data.table(
  lum = grepl("LumA|LumB", mc[[pcx]][mm2]),
  her2neg = mc[["HER2 Status"]][mm2] %in% HER2NEG_METABRIC_VALUE,
  early = as.character(mc[["Tumor Stage"]][mm2]) %in% c("1","2"),
  CD8A = ge2("CD8A"), CD68 = ge2("CD68"), CD163 = ge2("CD163"),
  C1Q = rowMeans(cbind(ge2("C1QA"), ge2("C1QB"), ge2("C1QC")), na.rm = TRUE),
  age = as.numeric(mc[["Age at Diagnosis"]][mm2]),
  grade = as.numeric(mc[["Neoplasm Histologic Grade"]][mm2]),
  stage = as.numeric(mc[["Tumor Stage"]][mm2]),
  # endpoint comes from lib_external_cohorts.R: one definition for the whole paper
  time = metabric_endpoint(mc, mm2)$time,
  ev   = metabric_endpoint(mc, mm2)$ev)
K <- K[lum & her2neg & early]
K[, M2g := rowMeans(cbind(CD68, CD163), na.rm = TRUE)]
K[, SIA := CD8A / (CD8A + C1Q)]; K[, SIA_dp := CD8A / (CD8A + M2g)]
K <- K[is.finite(time) & time > 0 & !is.na(ev) & is.finite(SIA) & is.finite(SIA_dp)]
K[, `:=`(cd8z = z(log2(CD8A)), c1qz = z(log2(C1Q)), siaz = z(SIA))]
MET <- K[complete.cases(K[, .(cd8z, c1qz, siaz, time, ev, age, grade, stage)])]
cat(sprintf("METABRIC: n = %d, %d relapse events, median follow-up %.1f y, max %.1f y\n",
            nrow(MET), sum(MET$ev), median(MET$time), max(MET$time)))

# =====================================================================================
# 3. TCGA: luminal, ERBB2-low proxy, all stages, PFI
# =====================================================================================
tpm  <- readRDS("data/tcga_brca/TCGA_BRCA_TPM_symbols.rds")
clin <- readRDS("data/tcga_brca/TCGA_BRCA_clin.rds")
cdr  <- read.delim("data/tcga_brca/TCGA_CDR_xena_sp.tsv", check.names = FALSE, stringsAsFactors = FALSE)
ids  <- intersect(rownames(clin), colnames(tpm))
gT   <- function(s) as.numeric(tpm[s, ids])
lumT <- grepl("LumA|LumB", clin[ids, "paper_BRCA_Subtype_PAM50"])
erbb2 <- log2(gT("ERBB2") + 1)
keepT <- lumT & (erbb2 < quantile(erbb2[lumT], ERBB2_CENTILE, na.rm = TRUE))
ck <- match(substr(ids, 1, 12), cdr[["_PATIENT"]])
stopifnot(sum(!is.na(ck)) > 0.8 * length(ids))
# the same TCGA corrections as Figure 3C, because a proportional-hazards test must interrogate the model that
# is published: age + stage models on 634 patients, not age-only models on 657 sample-rows
Tt <- data.table(bar = substr(ids, 1, 12), sid = ids,
                 CD8A = gT("CD8A"),
                 C1Q = rowMeans(cbind(gT("C1QA"), gT("C1QB"), gT("C1QC")), na.rm = TRUE),
                 age = as.numeric(clin[ids, "age_at_index"]),
                 stage = as.character(clin[ids, TCGA_STAGE_COL]),
                 time = as.numeric(cdr$PFI.time[ck]) / 365.25,
                 ev = as.integer(cdr$PFI[ck]))[keepT]
Tt[, SIA := CD8A / (CD8A + C1Q)]
Tt <- Tt[is.finite(time) & time > 0 & !is.na(ev) & is.finite(SIA) & is.finite(age)]
Tt <- tcga_dedup(Tt)
Tt[, stg2 := factor(sub("^Stage_", "", stage), levels = c("I", "II", "III", "IV"))]
Tt <- Tt[!is.na(stg2)]
Tt[, `:=`(cd8z = z(log2(CD8A + 1)), c1qz = z(log2(C1Q + 1)), siaz = z(SIA))]
cat(sprintf("TCGA: n = %d, %d PFI events, median follow-up %.1f y, max %.1f y\n\n",
            nrow(Tt), sum(Tt$ev), median(Tt$time), max(Tt$time)))

# =====================================================================================
# 4. SCAN-B: Specification S1: PAM50 luminal AND clinically ER+/HER2-negative, on the mature Mendeley
# follow-up, DRFi, adjusted with BCY's full covariate set. This gives a proportional-hazards result for the
# one external cohort that can be adjusted properly.
# =====================================================================================
SE <- fread(SCANB_EXPR, sep = "\t")
sgn <- SE[[1]]; scols <- setdiff(names(SE), names(SE)[1])
gS <- function(g) as.numeric(unlist(SE[which(sgn == g)[1], ..scols]))
SC <- fread(SCANB_CLINICAL, sep = "\t", na.strings = c("NA",""))
SC[, assay := trimws(as.character(get(SCANB_ASSAY_COL)))]
Sb <- merge(data.table(assay = scols, CD8A = gS("CD8A"),
                       C1Q = rowMeans(cbind(gS("C1QA"), gS("C1QB"), gS("C1QC")))),
            SC, by = "assay")
Sb <- Sb[`Follow.up.cohort` == TRUE]
Sb <- Sb[get(SCANB_PAM50_COL) %in% c("LumA","LumB") & grepl("^ERpHER2n", as.character(ClinGroup))]
setorder(Sb, Patient, assay); Sb <- Sb[!duplicated(Patient)]
Sb <- Sb[scanb_stage_I_IIB(pT, LN.spec)]     # S2, same population as Figures 3C and 4D
.se <- scanb_endpoint(Sb, which = SCANB_ENDPOINT_KEY)
Sb[, `:=`(time = .se$time, ev = .se$ev,
          SIA = CD8A/(CD8A + C1Q), age = as.numeric(`Age_5y_bin_upper`),
          grade = factor(as.character(NHG)),
          ptc = factor(fifelse(pT %in% c("T1mi","T1a","T1b","T1c"), "T1",
                       fifelse(pT == "T2", "T2", "T3-4")), levels = c("T1","T2","T3-4")),
          nodes = factor(fifelse(LN.spec %in% c("N0","SubMicroMet"), "N0",
                         fifelse(LN.spec == "1to3", "N1", "N2-3")), levels = c("N0","N1","N2-3")),
          yearc = factor(fifelse(ReferenceYear <= 2012, "2010-12",
                         fifelse(ReferenceYear <= 2015, "2013-15", "2016-18"))),
          treat = factor(fifelse(is.na(TreatGroup), NA_character_,
                         fifelse(as.character(TreatGroup) == "Endo", "endocrine only",
                                 "chemotherapy-containing"))))]
Sb <- Sb[is.finite(time) & time > 0 & !is.na(ev) & is.finite(SIA) & is.finite(age)]
for (v in c("grade","ptc","nodes","yearc","treat")) Sb <- Sb[!is.na(Sb[[v]])]
Sb[, `:=`(grade = droplevels(grade), ptc = droplevels(ptc), nodes = droplevels(nodes))]
Sb[, `:=`(cd8z = z(log2(CD8A + 1)), c1qz = z(log2(C1Q + 1)), siaz = z(SIA))]
SBADJ <- "age + grade + ptc + nodes + yearc + treat"
cat(sprintf("SCAN-B: n = %d, %d %s events, median follow-up %.1f y, max %.1f y\n\n",
            nrow(Sb), sum(Sb$ev), SCANB_ENDPOINT_KEY, median(Sb$time), max(Sb$time)))

# =====================================================================================
# Anchor block: reproduce the published adjusted HRs before doing anything new.
# =====================================================================================
FG <- fread("output/tables/F53_three_cohort_forest.tsv")
anchor <- function(coh, vv, got, ep = NULL) {
  # `var` is a column of FG, so the lookup key must not be called `var` (same class of collision as the
  # reserved `key` argument in data.table()). SCAN-B contributes two rows per marker (DRFi and RFi), so the
  # cohort + marker key is not unique and the endpoint must be given. The assertion fails rather than
  # anchoring, without a warning, to whichever row came first.
  want <- if (is.null(ep)) FG[startsWith(cohort, coh) & var == vv, HR]
          else FG[startsWith(cohort, coh) & var == vv & endpoint == ep, HR]
  stopifnot(length(want) == 1, abs(got - want) < 1e-6)
  cat(sprintf("  anchor OK  %-9s %-4s  HR = %.4f\n", coh, vv, got))
}
hr <- function(fit, term = "x") unname(exp(coef(fit)[term]))
fB <- lapply(BCY, function(D) coxph(BFORM, data = D))
fM <- lapply(c(CD8 = "cd8z", M2 = "c1qz", SIA = "siaz"), function(v)
        coxph(as.formula(paste0("Surv(time, ev) ~ ", v, " + age + grade + stage")), data = MET))
fT <- lapply(c(CD8 = "cd8z", M2 = "c1qz", SIA = "siaz"), function(v)
        coxph(as.formula(paste0("Surv(time, ev) ~ ", v, " + age + stg2")), data = Tt))
fS <- lapply(c(CD8 = "cd8z", M2 = "c1qz", SIA = "siaz"), function(v)
        coxph(as.formula(paste0("Surv(time, ev) ~ ", v, " + ", SBADJ)), data = Sb))
cat("=== reproducing the published adjusted estimates ===\n")
for (v in c("CD8","M2","SIA")) anchor("BCY", v, hr(fB[[v]]))
for (v in c("CD8","M2","SIA")) anchor("METABRIC", v, hr(fM[[v]], c(CD8="cd8z",M2="c1qz",SIA="siaz")[v]))
for (v in c("CD8","M2","SIA")) anchor("TCGA", v, hr(fT[[v]], c(CD8="cd8z",M2="c1qz",SIA="siaz")[v]))
for (v in c("CD8","M2","SIA")) anchor("SCAN-B", v, hr(fS[[v]], c(CD8="cd8z",M2="c1qz",SIA="siaz")[v]),
                                             ep = SCANB_ENDPOINT_KEY)

# =====================================================================================
# The test. cox.zph on the marker term, plus administratively censored refits.
# =====================================================================================
CELLS <- list(
  list(coh = "BCY (mIF)",  ep = "DDFS",            pop = "stage I-IIa", tv = "x",
       fits = fB, dat = BCY, form = BFORM, adj = "age2 + El + St + Sy + Dm"),
  list(coh = "METABRIC",   ep = METABRIC_ENDPOINT, pop = "stage I-II",  tv = NULL,
       fits = fM, dat = MET, adj = "age + grade + stage"),
  list(coh = "TCGA",       ep = "PFI",             pop = "all stages", tv = NULL, fits = fT, dat = Tt,  adj = "age + stg2"),
  list(coh = "SCAN-B",     ep = SCANB_ENDPOINT_KEY, pop = SCANB_POP_LABEL, tv = NULL,
       fits = fS, dat = Sb,  adj = SBADJ))
VMAP <- c(CD8 = "cd8z", M2 = "c1qz", SIA = "siaz")
HZ <- c(5, 10)                                     # truncation horizons, years

res <- rbindlist(lapply(CELLS, function(C) rbindlist(lapply(c("CD8","M2","SIA"), function(v) {
  isB  <- C$coh == "BCY (mIF)"
  term <- if (isB) "x" else VMAP[[v]]
  D    <- if (isB) C$dat[[v]] else C$dat
  fml  <- as.formula(paste0("Surv(time, ev) ~ ", term, " + ", C$adj))
  full <- coxph(fml, data = D)
  zp   <- cox.zph(full)
  s    <- summary(full)$coefficients
  out  <- data.table(cohort = C$coh, endpoint = C$ep, pop = C$pop, var = v,
                     n = full$n, ev = full$nevent,
                     HR = exp(s[term,1]), lo = exp(s[term,1]-1.96*s[term,3]),
                     hi = exp(s[term,1]+1.96*s[term,3]), p = s[term,5],
                     ph_p = zp$table[term, "p"], ph_global = zp$table["GLOBAL", "p"])
  for (h in HZ) {                                  # administrative censoring at h years
    Dh <- copy(as.data.table(D))
    Dh[, `:=`(ev = as.integer(ev == 1 & time <= h), time = pmin(time, h))]
    if (sum(Dh$ev) >= 10) {
      sh <- summary(coxph(fml, data = Dh))$coefficients
      set(out, j = paste0("HR_", h, "y"), value = exp(sh[term,1]))
      set(out, j = paste0("p_",  h, "y"), value = sh[term,5])
      set(out, j = paste0("ev_", h, "y"), value = sum(Dh$ev))
    } else {
      for (nm in paste0(c("HR_","p_","ev_"), h, "y")) set(out, j = nm, value = NA_real_)
    }
  }
  out
}))))

cat("\n=== proportional hazards and time-truncated estimates (all adjusted, per SD) ===\n")
print(res[, .(cohort, var, n, ev, HR = round(HR,2), p = signif(p,2),
              `PH p` = signif(ph_p,2), `HR<=5y` = round(HR_5y,2), `ev<=5y` = ev_5y,
              `HR<=10y` = round(HR_10y,2), `ev<=10y` = ev_10y)], row.names = FALSE)

cat("\n=== summary ===\n")
sia <- res[var == "SIA"]
cat(sprintf("SIA violates PH (p<0.05) in %d of %d cohorts\n", sum(sia$ph_p < 0.05), nrow(sia)))
for (v in c("CD8","M2","SIA")) {
  r <- res[var == v]
  cat(sprintf("  %-4s PH p: %s | 5y HR stronger than full in %d of %d\n", v,
              paste(signif(r$ph_p, 2), collapse = ", "),
              sum(r$HR_5y < r$HR, na.rm = TRUE), sum(is.finite(r$HR_5y))))
}
fwrite(res, "output/tables/F55_ph_timevarying.tsv", sep = "\t")
cat("\nwrote output/tables/F55_ph_timevarying.tsv\n")
})

# ---- step_F112_landmark_late_recurrence.R: landmark analysis of late recurrence ----------------------------------------
local({
# Landmark analysis of late recurrence (Supplementary Table 7, written as F112_landmark.tsv): does SIA measured at
# diagnosis still separate risk among the women who are still recurrence-free five years later? BCY, stage I-IIa
# Luminal A/B (n = 371, 70 DDFS events). A landmark conditions on being event-free and resets the clock. The paper
# still reports ten-year recurrence. For BCSS the block is built twice: "alive at the landmark" keeps women who had
# already recurred before it, whose deaths carry the apparent late effect, so the reported version is restricted to
# women recurrence-free at the landmark (reported = TRUE) and the naive version is a warning (reported = FALSE).
# A landmark is selection, an administrative truncation is not (Block 4). The two are compared through a formal
# period interaction (Block 4b). Age is age at diagnosis (Age_cont is corrupted). SIA is z-scored on the full 832
# before subsetting, with the cohort's own tertile cut points (SIA_cat). Anchors (asserted first): adjusted
# full-follow-up SIA 0.653 (0.514-0.830) on n = 371 / 70 events, equal to F55_ph_timevarying.tsv to 1e-6, cox.zph
# 0.42. The BCSS frame has 371 patients and 50 breast cancer deaths. Model frame as in step_F44 (age2 +
# Elston_final_NE + Stage_TNM_44 + Syst_treat_NE + diadtm_final). Every null carries the smallest effect
# detectable at 80% power, two-sided 0.05, exp(2.8016 * se). Under BCY_FIX_DDFS=0 the script stops at anchor 1 by
# design: its anchors are values after the DDFS correction.
suppressPackageStartupMessages({library(foreign); library(survival); library(data.table)})
options(warn = 1, width = 205)

OUTDIR <- "output/tables"
OUT    <- file.path(OUTDIR, "F112_landmark.tsv")
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

sav <- "data/bcy_mif/BCY_workingr_832_updated_211024.sav"
d <- suppressWarnings(read.spss(sav, use.value.labels = TRUE, to.data.frame = TRUE,
                                max.value.labels = Inf, trim.factor.names = TRUE))
d <- bcy_apply_endpoint_fix(d)

num <- function(v) as.numeric(as.character(d[[v]]))
z   <- function(x) { o <- is.finite(x); (x - mean(x[o])) / sd(x[o]) }          # full 832, then subset

d$ddfs_t <- num("DDFStime2021")
d$ddfs_e <- as.integer(as.character(d$DDFScens2021) == "Distant recurrence")
d$bcss_t <- num("futime2021")
d$bcss_e <- as.integer(as.character(d$BCcens2021) == "Breast cancer death")
d$age2 <- factor(ifelse(grepl("^<", as.character(d$Age_cat_2)), "<40", ">=40"), levels = c(">=40","<40"))
d$El <- factor(as.character(d$Elston_final_NE)); d$St <- factor(as.character(d$Stage_TNM_44))
d$Sy <- factor(as.character(d$Syst_treat_NE));   d$Dm <- factor(as.character(d$diadtm_final))
d$siacat <- factor(trimws(as.character(d$SIA_cat)), levels = c("Low","Medium","High"))
sb  <- as.character(d$Subtype_BCY21); stg <- as.character(d$Stage_TNM_44)
POP <- sb %in% c("Lum A","Lum B") & stg %in% c("Stage I","Stage IIa")

CLIN <- c("age2","El","St","Sy","Dm")

## the DDFS frame: the primary population, 371 / 70
D0 <- data.frame(sia = z(num("SIA")), siacat = d$siacat, time = d$ddfs_t, ev = d$ddfs_e,
                 age2 = d$age2, El = d$El, St = d$St, Sy = d$Sy, Dm = d$Dm)
mk <- function(sub, D = D0) { X <- D[sub, ]; X <- X[complete.cases(X), ]
                              X <- X[X$St != "Stage missing", ]
                              X$St <- droplevels(X$St); X$siacat <- droplevels(X$siacat); X }
E <- mk(POP)

## the BCSS frame: same patients, same covariates, the death endpoint, plus the DDFS clock so
## the recurrence-free landmark can be defined at all.
B0 <- data.frame(sia = z(num("SIA")), siacat = d$siacat, time = d$bcss_t, ev = d$bcss_e,
                 rec_t = d$ddfs_t, rec_e = d$ddfs_e,
                 age2 = d$age2, El = d$El, St = d$St, Sy = d$Sy, Dm = d$Dm)
B <- mk(POP, B0)

stopifnot("DDFS frame must be the published 371 / 70" = nrow(E) == 371L && sum(E$ev) == 70L,
          "BCSS frame must be the published 371 / 50"  = nrow(B) == 371L && sum(B$ev) == 50L,
          "times must be in years"                     = max(E$time) > 15 && max(E$time) < 30,
          "no zero survival times (tt(log t) needs them)" = min(E$time) > 0)

# =====================================================================================
# small functions
# =====================================================================================
Z80 <- 2.8016                                   # qnorm(0.975) + qnorm(0.80), two-sided 0.05

# keep only covariates that still have two or more levels in this subset
adj_rhs <- function(X, base = CLIN) {
  keep <- base[vapply(base, function(v) nlevels(droplevels(X[[v]])) >= 2L, logical(1))]
  if (!length(keep)) "1" else paste(keep, collapse = " + ")
}
drop_lv <- function(X) { for (v in intersect(CLIN, names(X))) X[[v]] <- droplevels(X[[v]]); X }

# Likelihood-ratio p. anova.coxph names its p column "Pr(>|Chi|)", indexing a data.frame with a name that does
# not exist returns NULL without a warning, so `anova(m1, m2)[2, "P(>|Chi|)"]` yields a zero-length value, sprintf()
# returns character(0), and data.table() drops the column instead of erroring. Here the p is taken from the
# last column by position, and both this function and add() refuse a value that is not a finite scalar.
lrt_p <- function(m1, m2) {
  a <- anova(m1, m2); v <- a[[ncol(a)]][2]
  stopifnot("likelihood-ratio p is not a finite scalar" = length(v) == 1L && is.finite(v))
  v
}

RES <- list()
add <- function(block, endpoint, population, quantity, n = NA_integer_, events = NA_integer_,
                est = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_, se = NA_real_,
                reported = TRUE, note = "") {
  for (nm in c("n","events","est","lo","hi","p","se","reported","note"))
    if (length(get(nm)) != 1L)
      stop(sprintf("add(%s / %s): '%s' has length %d, not 1, a zero-length value would drop a column without a warning",
                   block, quantity, nm, length(get(nm))))
  det_r <- if (is.finite(se)) exp(Z80 * se) else NA_real_
  RES[[length(RES) + 1L]] <<- data.table(
    block, endpoint, population, quantity, n = as.integer(n), events = as.integer(events),
    estimate = est, lo, hi, p, se_log = se,
    det80_ratio = det_r, det80_HR_protective = if (is.finite(se)) 1 / det_r else NA_real_,
    reported, note)
}

# one adjusted (and one crude) per-SD SIA row, from whatever subset is handed in
sia_fit <- function(X, term = "sia", adjusted = TRUE) {
  X <- drop_lv(X)
  f <- as.formula(paste0("Surv(time, ev) ~ ", term, if (adjusted) paste0(" + ", adj_rhs(X)) else ""))
  m <- try(coxph(f, data = X), silent = TRUE)
  if (inherits(m, "try-error")) return(NULL)
  s <- summary(m)
  if (!term %in% rownames(s$coefficients)) return(NULL)
  list(fit = m, n = m$n, ev = m$nevent, HR = s$conf.int[term, 1],
       lo = s$conf.int[term, 3], hi = s$conf.int[term, 4],
       p = s$coefficients[term, 5], se = s$coefficients[term, 3],
       maxabs = max(abs(coef(m))))
}
say_hr <- function(lab, r) cat(sprintf("  %-46s n = %3d, %2d events   HR %.3f (%.3f-%.3f)  p = %.4f   detectable at 80%%: %.2f  (i.e. %.2f protective)\n",
                                       lab, r$n, r$ev, r$HR, r$lo, r$hi, r$p, exp(Z80*r$se), exp(-Z80*r$se)))
# power to detect a stated hazard ratio, given the observed standard error
pow_at <- function(se, hr) pnorm(abs(log(hr)) / se - qnorm(0.975))

# =====================================================================================
# Anchor block: reproduce two already-published values before reporting anything new
# =====================================================================================
cat("\n=== ANCHORS ===\n")
F55 <- fread("output/tables/F55_ph_timevarying.tsv")[cohort == "BCY (mIF)" & var == "SIA"]
stopifnot("F55 must hold exactly one BCY SIA row" = nrow(F55) == 1L)

full <- sia_fit(E)
zph  <- cox.zph(full$fit)
ph_p <- unname(zph$table["sia", "p"])

stopifnot(
  "ANCHOR 1: full-follow-up adjusted SIA must print 0.653 (0.514-0.830) on 371 / 70, if this fires under BCY_FIX_DDFS=0 it is the check working, the anchors are post-correction values" =
    full$n == 371L && full$ev == 70L &&
    sprintf("%.3f (%.3f-%.3f)", full$HR, full$lo, full$hi) == "0.653 (0.514-0.830)",
  "ANCHOR 1b: and must equal F55_ph_timevarying.tsv to 1e-6" =
    abs(full$HR - F55$HR) < 1e-6 && full$ev == F55$ev && full$n == F55$n,
  "ANCHOR 2: cox.zph for SIA must print 0.42 and match F55 to 1e-6" =
    sprintf("%.2f", ph_p) == "0.42" && abs(ph_p - F55$ph_p) < 1e-6)
cat(sprintf("  anchor OK  adjusted SIA per SD, full follow-up  %.3f (%.3f-%.3f), n = %d, %d events  [matches F55 and the manuscript]\n",
            full$HR, full$lo, full$hi, full$n, full$ev))
cat(sprintf("  anchor OK  cox.zph for SIA in that model         p = %.2f                                  [matches F55_ph_timevarying.tsv]\n", ph_p))
cat(sprintf("  anchor OK  BCSS frame                            n = %d, %d breast cancer deaths            [matches Methods]\n",
            nrow(B), sum(B$ev)))
add("0 anchor", "DDFS", "early luminal A+B, stage I-IIa", "SIA per SD, adjusted, full follow-up",
    full$n, full$ev, full$HR, full$lo, full$hi, full$p, full$se,
    note = "ANCHOR: manuscript 0.65 (0.51-0.83); F55 to 1e-6")
add("0 anchor", "DDFS", "early luminal A+B, stage I-IIa", "cox.zph for SIA, main model",
    full$n, full$ev, p = ph_p, note = "ANCHOR: F55_ph_timevarying.tsv = 0.42")

# =====================================================================================
# Block 1. The five-year landmark, DDFS
# =====================================================================================
LM <- 5
cat(sprintf("\n=== BLOCK 1. the %d-year landmark, DDFS ===\n", LM))
cat("Restricted to women event-free and still under observation at the landmark, with the clock\nreset to zero there. The reporting horizon of the paper is unchanged.\n")
L5 <- E[E$time > LM, ]; L5$time <- L5$time - LM
cat(sprintf("  %d of %d patients reached the landmark event-free and under observation (%d recurrences and %d censorings before it)\n",
            nrow(L5), nrow(E), sum(E$ev == 1 & E$time <= LM), sum(E$ev == 0 & E$time <= LM)))
l5a <- sia_fit(L5); l5c <- sia_fit(L5, adjusted = FALSE)
say_hr("SIA per SD, adjusted, after the landmark", l5a)
say_hr("SIA per SD, crude, after the landmark", l5c)
add("1 landmark 5y", "DDFS", "event-free at 5 y", "SIA per SD, adjusted",
    l5a$n, l5a$ev, l5a$HR, l5a$lo, l5a$hi, l5a$p, l5a$se, note = "PRIMARY landmark claim")
add("1 landmark 5y", "DDFS", "event-free at 5 y", "SIA per SD, crude",
    l5c$n, l5c$ev, l5c$HR, l5c$lo, l5c$hi, l5c$p, l5c$se)

# =====================================================================================
# Block 2. Conditional recurrence by SIA tertile after the landmark
# =====================================================================================
cat(sprintf("\n=== BLOCK 2. conditional recurrence by SIA tertile, %d further years and %d further years ===\n", 5, 10))
for (L in levels(L5$siacat))
  cat(sprintf("  tertile %-6s %3d women reached the landmark, %2d recurred after it\n",
              L, sum(L5$siacat == L), sum(L5$ev[L5$siacat == L])))
km <- survfit(Surv(time, ev) ~ siacat, data = L5)
sd5 <- survdiff(Surv(time, ev) ~ siacat, data = L5)
lr_p <- 1 - pchisq(sd5$chisq, length(sd5$n) - 1)
for (h in c(5, 10)) {
  sm <- summary(km, times = h, extend = TRUE)
  lab <- sub("^siacat=", "", as.character(sm$strata))
  for (i in seq_along(lab)) {
    cat(sprintf("  +%2d y after the landmark  %-6s  recurrence %5.1f%% (95%% CI %.1f-%.1f), %d still at risk\n",
                h, lab[i], 100*(1-sm$surv[i]), 100*(1-sm$upper[i]), 100*(1-sm$lower[i]), sm$n.risk[i]))
    add(sprintf("2 conditional KM +%dy", h), "DDFS", sprintf("event-free at 5 y, SIA %s", lab[i]),
        sprintf("conditional recurrence %d y after the landmark (%%)", h),
        n = sm$n.risk[i], est = 100*(1-sm$surv[i]), lo = 100*(1-sm$upper[i]), hi = 100*(1-sm$lower[i]),
        note = sprintf("%d y from diagnosis; n = number still at risk at that point", h + LM))
  }
}
cat(sprintf("  log-rank across the three tertiles after the landmark: p = %.4f\n", lr_p))
add("2 conditional KM", "DDFS", "event-free at 5 y", "log-rank across SIA tertiles",
    nrow(L5), sum(L5$ev), p = lr_p)
for (adj in c(TRUE, FALSE)) {
  X <- drop_lv(L5)
  f <- as.formula(paste0("Surv(time, ev) ~ siacat", if (adj) paste0(" + ", adj_rhs(X)) else ""))
  m <- coxph(f, data = X); s <- summary(m)
  for (tm in grep("^siacat", rownames(s$coefficients), value = TRUE)) {
    cat(sprintf("  %-8s %-16s HR %.3f (%.3f-%.3f)  p = %.3f\n", if (adj) "adjusted" else "crude",
                sub("^siacat", "", tm), s$conf.int[tm,1], s$conf.int[tm,3], s$conf.int[tm,4],
                s$coefficients[tm,5]))
    add("2 conditional KM", "DDFS", "event-free at 5 y",
        sprintf("SIA %s vs Low, %s", sub("^siacat", "", tm), if (adj) "adjusted" else "crude"),
        m$n, m$nevent, s$conf.int[tm,1], s$conf.int[tm,3], s$conf.int[tm,4],
        s$coefficients[tm,5], s$coefficients[tm,3], reported = adj)
  }
}

# =====================================================================================
# Block 3. Women under 40 at diagnosis who reached the landmark
# =====================================================================================
cat("\n=== BLOCK 3. under 40 at diagnosis, event-free at the landmark ===\n")
Y5 <- L5[L5$age2 == "<40", ]
y5a <- sia_fit(Y5); y5c <- sia_fit(Y5, adjusted = FALSE)
if (!is.null(y5a)) say_hr("SIA per SD, adjusted, young, after the landmark", y5a)
say_hr("SIA per SD, crude, young, after the landmark", y5c)
if (!is.null(y5a) && y5a$maxabs > 5)
  cat("  Warning: a covariate coefficient exceeds |5| in the young adjusted fit: it is near-separated, read the crude estimate and the interaction model below\n")
if (!is.null(y5a))
  add("3 landmark 5y, young", "DDFS", "under 40, event-free at 5 y", "SIA per SD, adjusted",
      y5a$n, y5a$ev, y5a$HR, y5a$lo, y5a$hi, y5a$p, y5a$se,
      note = sprintf("largest |coef| in the fit %.2f", y5a$maxabs))
add("3 landmark 5y, young", "DDFS", "under 40, event-free at 5 y", "SIA per SD, crude",
    y5c$n, y5c$ev, y5c$HR, y5c$lo, y5c$hi, y5c$p, y5c$se)
# within-stratum estimates also come off an interaction model: a separate fit in a small stratum drops covariate
# levels and stops estimating the quantity the ratio relates. Both forms are printed, so the difference is
# visible rather than chosen.
XL <- drop_lv(L5)
fi <- coxph(as.formula(paste0("Surv(time, ev) ~ sia * age2 + ", adj_rhs(XL, setdiff(CLIN, "age2")))), data = XL)
bv <- vcov(fi)[c("sia","sia:age2<40"), c("sia","sia:age2<40")]
b_o <- unname(coef(fi)["sia"]); b_i <- unname(coef(fi)["sia:age2<40"])
se_o <- sqrt(bv[1,1]); se_y <- sqrt(bv[1,1] + 2*bv[1,2] + bv[2,2]); se_i <- sqrt(bv[2,2])
p_i  <- lrt_p(coxph(as.formula(paste0("Surv(time, ev) ~ sia + age2 + ", adj_rhs(XL, setdiff(CLIN,"age2")))), data = XL), fi)
cat(sprintf("  from the interaction model: under 40 %.3f (%.3f-%.3f) | 40 or over %.3f (%.3f-%.3f) | ratio %.2f (%.2f-%.2f), LRT p = %.3f, detectable ratio %.2f\n",
            exp(b_o+b_i), exp(b_o+b_i-1.96*se_y), exp(b_o+b_i+1.96*se_y),
            exp(b_o), exp(b_o-1.96*se_o), exp(b_o+1.96*se_o),
            exp(b_i), exp(b_i-1.96*se_i), exp(b_i+1.96*se_i), p_i, exp(Z80*se_i)))
add("3 landmark 5y, young", "DDFS", "under 40, event-free at 5 y",
    "SIA per SD, adjusted, from the age interaction model", sum(XL$age2 == "<40"),
    sum(XL$ev[XL$age2 == "<40"]), exp(b_o+b_i), exp(b_o+b_i-1.96*se_y), exp(b_o+b_i+1.96*se_y),
    se = se_y, note = "house rule from step_F109: within-stratum HRs come off the interaction model")
add("3 landmark 5y, young", "DDFS", "40 or over, event-free at 5 y",
    "SIA per SD, adjusted, from the age interaction model", sum(XL$age2 == ">=40"),
    sum(XL$ev[XL$age2 == ">=40"]), exp(b_o), exp(b_o-1.96*se_o), exp(b_o+1.96*se_o), se = se_o)
add("3 landmark 5y, young", "DDFS", "event-free at 5 y", "SIA by age, ratio of hazard ratios",
    nrow(XL), sum(XL$ev), exp(b_i), exp(b_i-1.96*se_i), exp(b_i+1.96*se_i), p_i, se_i)

# =====================================================================================
# Block 4. The 0-5 year window, and a formal period interaction
# =====================================================================================
cat("\n=== BLOCK 4. the 0-5 year window (administrative truncation, nobody dropped) ===\n")
T5 <- E; T5$ev <- as.integer(T5$ev == 1 & T5$time <= LM); T5$time <- pmin(T5$time, LM)
t5a <- sia_fit(T5); t5c <- sia_fit(T5, adjusted = FALSE)
say_hr("SIA per SD, adjusted, 0-5 years", t5a)
say_hr("SIA per SD, crude, 0-5 years", t5c)
add("4 window 0-5y", "DDFS", "all 371, follow-up truncated at 5 y", "SIA per SD, adjusted",
    t5a$n, t5a$ev, t5a$HR, t5a$lo, t5a$hi, t5a$p, t5a$se,
    note = "administrative censoring, not a landmark: nobody is dropped")
add("4 window 0-5y", "DDFS", "all 371, follow-up truncated at 5 y", "SIA per SD, crude",
    t5c$n, t5c$ev, t5c$HR, t5c$lo, t5c$hi, t5c$p, t5c$se)

cat("\n=== BLOCK 4b. SIA effect in the early versus the late period ===\n")
SP <- survSplit(Surv(time, ev) ~ ., data = E, cut = LM, episode = "per", start = "tstart")
SP$per <- factor(ifelse(SP$per == 1, "0-5y", "after 5y"), levels = c("0-5y","after 5y"))
SP <- drop_lv(SP)
rhs <- adj_rhs(SP)
f_add <- coxph(as.formula(paste0("Surv(tstart, time, ev) ~ sia + per + ", rhs)), data = SP)
f_int <- coxph(as.formula(paste0("Surv(tstart, time, ev) ~ sia * per + ", rhs)), data = SP)
it <- grep("^sia:per", names(coef(f_int)), value = TRUE)[1]
si <- summary(f_int); se_pi <- si$coefficients[it, 3]
p_lrt <- lrt_p(f_add, f_int)
cat(sprintf("  ratio of hazard ratios, late against early: %.2f (%.2f-%.2f), Wald p = %.3f, LRT p = %.3f\n",
            si$conf.int[it,1], si$conf.int[it,3], si$conf.int[it,4], si$coefficients[it,5], p_lrt))
cat(sprintf("  smallest ratio this comparison could detect at 80%% power: %.2f (or %.2f the other way)\n",
            exp(Z80*se_pi), exp(-Z80*se_pi)))
add("4b period interaction", "DDFS", "all 371, split at 5 y", "SIA by period, ratio of hazard ratios",
    nrow(E), sum(E$ev), si$conf.int[it,1], si$conf.int[it,3], si$conf.int[it,4], p_lrt, se_pi,
    note = sprintf("Wald p = %.3f; LRT p in the p column", si$coefficients[it,5]))
# consistency check, not a result: a Cox fit on the late period with delayed entry at the landmark must give
# exactly the Block 1 coefficient, because subtracting 5 from every time is monotone and leaves every risk set
# identical. If this fires, the landmark subset and the split disagree about who is at risk.
LATE <- drop_lv(SP[SP$per == "after 5y", ])
f_late <- coxph(as.formula(paste0("Surv(tstart, time, ev) ~ sia + ", adj_rhs(LATE))), data = LATE)
stopifnot("the delayed-entry late-period fit must reproduce the landmark fit exactly" =
            abs(unname(coef(f_late)["sia"]) - unname(coef(l5a$fit)["sia"])) < 1e-8)
cat("  check OK  the delayed-entry late-period fit reproduces the Block 1 landmark coefficient exactly\n")

# =====================================================================================
# Block 5. The ten-year landmark: uninformative, not negative
# =====================================================================================
cat("\n=== BLOCK 5. the 10-year landmark, DDFS ===\n")
L10 <- E[E$time > 10, ]; L10$time <- L10$time - 10
l10a <- sia_fit(L10); l10c <- sia_fit(L10, adjusted = FALSE)
cat(sprintf("  %d patients reached 10 years event-free and under observation, %d recurrences after that\n",
            nrow(L10), sum(L10$ev)))
# The ten-year landmark is thin, and not only for biological reasons: register follow-up beyond the 2011-12
# record review was completed for one group of counties and not for another (Methods, 215 of 832 and 109 of
# the 371). Those women are censored event-free well before the late landmark, so the risk set is depleted
# administratively as well as by recurrence. The median remaining follow-up is a reverse Kaplan-Meier, the same
# clock convention as the cohort's 18.4 y.
n_cens10 <- sum(E$ev == 0 & E$time <= 10)
rkm <- survfit(Surv(time, 1 - ev) ~ 1, data = L10)
med_rest <- unname(summary(rkm)$table["median"])
cat(sprintf("  %d of the 371 were censored event-free before 10 years, and the median follow-up remaining\n  after the landmark was %.1f years (reverse Kaplan-Meier)\n", n_cens10, med_rest))
add("5 landmark 10y", "DDFS", "early luminal A+B, stage I-IIa",
    "censored event-free before 10 years", n = n_cens10, reported = FALSE,
    note = "administrative depletion of the late risk set, on top of recurrence")
add("5 landmark 10y", "DDFS", "event-free at 10 y", "median follow-up after the landmark (years)",
    n = nrow(L10), events = sum(L10$ev), est = med_rest, reported = FALSE,
    note = "reverse Kaplan-Meier")
if (!is.null(l10a)) say_hr("SIA per SD, adjusted, after 10 years", l10a)
say_hr("SIA per SD, crude, after 10 years", l10c)
for (r in list(list(l10a, "adjusted"), list(l10c, "crude"))) {
  if (is.null(r[[1]])) next
  cat(sprintf("  power of the %-8s 10-year landmark to detect the paper's own HR of 0.65: %.0f%%\n",
              r[[2]], 100 * pow_at(r[[1]]$se, 0.65)))
  add("5 landmark 10y", "DDFS", "event-free at 10 y", sprintf("SIA per SD, %s", r[[2]]),
      r[[1]]$n, r[[1]]$ev, r[[1]]$HR, r[[1]]$lo, r[[1]]$hi, r[[1]]$p, r[[1]]$se,
      note = sprintf("Uninformative, not negative: power to detect HR 0.65 is %.0f%%", 100*pow_at(r[[1]]$se, 0.65)))
}

# =====================================================================================
# Block 6. Proportional hazards and the time-varying coefficient
# =====================================================================================
cat("\n=== BLOCK 6. proportional hazards for SIA, and tt(sia) = sia * log(t) ===\n")
cat(sprintf("  cox.zph  SIA p = %.3f | global p = %.3f\n", ph_p, unname(zph$table["GLOBAL","p"])))
add("6 proportional hazards", "DDFS", "early luminal A+B, stage I-IIa", "cox.zph GLOBAL",
    nrow(E), sum(E$ev), p = unname(zph$table["GLOBAL","p"]))
ftt <- coxph(as.formula(paste0("Surv(time, ev) ~ sia + tt(sia) + ", adj_rhs(E))), data = drop_lv(E),
             tt = function(x, t, ...) x * log(t))
stt <- summary(ftt)
cat(sprintf("  time-varying model: sia %.3f (%.3f-%.3f) p = %.3f | tt(sia) per log-year %.3f (%.3f-%.3f) p = %.3f\n",
            stt$conf.int["sia",1], stt$conf.int["sia",3], stt$conf.int["sia",4], stt$coefficients["sia",5],
            stt$conf.int["tt(sia)",1], stt$conf.int["tt(sia)",3], stt$conf.int["tt(sia)",4],
            stt$coefficients["tt(sia)",5]))
cat(sprintf("  smallest drift in the log hazard ratio per log-year detectable at 80%% power: ratio %.2f\n",
            exp(Z80*stt$coefficients["tt(sia)",3])))
for (tm in c("sia","tt(sia)"))
  add("6 proportional hazards", "DDFS", "early luminal A+B, stage I-IIa",
      sprintf("time-varying model, %s", tm), nrow(E), sum(E$ev),
      stt$conf.int[tm,1], stt$conf.int[tm,3], stt$conf.int[tm,4],
      stt$coefficients[tm,5], stt$coefficients[tm,3])
# the implied hazard ratio at a few times, so "constant or not" is readable rather than abstract
for (tt0 in c(2, 5, 10, 15)) {
  cv <- c(1, log(tt0)); V2 <- vcov(ftt)[c("sia","tt(sia)"), c("sia","tt(sia)")]
  bb <- sum(cv * coef(ftt)[c("sia","tt(sia)")]); ss <- sqrt(drop(t(cv) %*% V2 %*% cv))
  cat(sprintf("    implied SIA HR at t = %2d y: %.3f (%.3f-%.3f)\n", tt0, exp(bb), exp(bb-1.96*ss), exp(bb+1.96*ss)))
  add("6 proportional hazards", "DDFS", "early luminal A+B, stage I-IIa",
      sprintf("implied SIA HR per SD at t = %d y", tt0), nrow(E), sum(E$ev),
      exp(bb), exp(bb-1.96*ss), exp(bb+1.96*ss), se = ss, reported = FALSE,
      note = "from the tt(sia) model, illustrative")
}

# =====================================================================================
# Block 7. BCSS landmarks: "alive at the landmark" is not "recurrence-free at the landmark"
# =====================================================================================
cat("\n=== BLOCK 7. BCSS landmarks: the naive version and the recurrence-free version ===\n")
cat("Note: a landmark defined only as alive at the landmark keeps women who had already recurred.\n")
cat("   Their deaths are the whole apparent late effect. The recurrence-free version is reported.\n")
bcss_landmark <- function(FR, h, tag = "") {
  alive   <- FR[FR$time > h, ]
  recfree <- alive[!(alive$rec_e == 1 & alive$rec_t <= h), ]
  n_rec   <- nrow(alive) - nrow(recfree)
  cat(sprintf("\n  %d-year landmark%s: %d alive, of whom %d had already had a distant recurrence\n",
              h, tag, nrow(alive), n_rec))
  out <- list()
  for (v in list(list(alive, "alive at the landmark (NAIVE, not reported)", FALSE),
                 list(recfree, "alive AND recurrence-free at the landmark (REPORTED)", TRUE))) {
    X <- v[[1]]; X$time <- X$time - h
    for (adj in c(TRUE, FALSE)) {
      r <- sia_fit(X, adjusted = adj)
      if (is.null(r)) { cat(sprintf("    %-52s %-8s did not fit\n", v[[2]], "")); next }
      # With 10 deaths the full clinical model is not really estimable: coxph warns that a coefficient may be
      # infinite. The SIA term is still identified, and the crude estimate is printed beside it.
      flag <- if (r$maxabs > 5) "  Warning: a covariate coefficient diverges" else ""
      cat(sprintf("    %-52s %-8s n = %3d, %2d deaths   HR %.3f (%.3f-%.3f)  p = %.4f   detectable %.2f  power to detect 0.65: %2.0f%%%s\n",
                  v[[2]], if (adj) "adjusted" else "crude", r$n, r$ev, r$HR, r$lo, r$hi, r$p,
                  exp(Z80*r$se), 100*pow_at(r$se, 0.65), flag))
      out[[paste0(v[[3]], adj)]] <- r
      add(sprintf("7 BCSS landmark %dy%s", h, tag), "BCSS",
          sprintf("%s at %d y", if (v[[3]]) "alive and recurrence-free" else "alive only", h),
          sprintf("SIA per SD, %s", if (adj) "adjusted" else "crude"),
          r$n, r$ev, r$HR, r$lo, r$hi, r$p, r$se, reported = v[[3]] && adj && !nzchar(tag),
          note = paste0(
            if (v[[3]]) sprintf("recurrence-free version; %d already-recurred women excluded", n_rec)
            else sprintf("Naive, shown only as a warning: includes %d women who had already recurred", n_rec),
            sprintf("; power to detect HR 0.65 = %.0f%%", 100*pow_at(r$se, 0.65)),
            if (nzchar(flag)) "; largest covariate |coef| > 5, the adjusted fit is near-separated" else "",
            if (nzchar(tag)) "; provenance check only, pre-AVDTM_2 BCSS times" else ""))
    }
  }
  invisible(out)
}
for (h in c(5, 10)) bcss_landmark(B, h)

# ---- 7b. sensitivity: the nine AVDTM_2 patients on their uncorrected BCSS clock ------------
# Not a result. This block reverts the BCSS clock of nine patients (the AVDTM_2 residual patch) in memory only,
# to show how much that patch moves the two landmark estimates: without it they are 0.535 (0.344-0.833) and
# 1.164 (0.470-2.886). Nothing on disk is touched and the reported rows above remain the corrected ones.
cat("\n  --- source check: the same two landmarks on the pre-AVDTM_2 BCSS times ---\n")
PT <- read.delim("data/bcy_mif/BCY_endpoint_time_patch.tsv", check.names = FALSE)
mm <- match(as.numeric(d$AnnUnit), PT$AnnUnit)
rev9 <- PT$bcss_time_changed[mm] == 1L & PT$death_date_source[mm] == "AVDTM_2 (2021 register)"
cat(sprintf("  reverting %d AVDTM_2 rows to their pre-patch futime2021\n", sum(rev9)))
B0p <- B0; B0p$time[rev9] <- d$futime2021_orig[rev9]
prov <- bcss_landmark(mk(POP, B0p), 10, tag = " [pre-AVDTM_2]")
pf <- function(r) sprintf("%.3f (%.3f-%.3f)", r$HR, r$lo, r$hi)
stopifnot(
  "the pre-AVDTM_2 naive 10-year BCSS landmark must reproduce the scoping value 0.535 (0.344-0.833)" =
    pf(prov[["FALSETRUE"]]) == "0.535 (0.344-0.833)",
  "the pre-AVDTM_2 recurrence-free 10-year BCSS landmark must reproduce 1.164 (0.470-2.886)" =
    pf(prov[["TRUETRUE"]]) == "1.164 (0.470-2.886)")
cat("  check OK  both scoping values reproduce exactly on the pre-AVDTM_2 clock, so the whole of\n")
cat("            0.535 -> 0.531 and 1.164 -> 1.157 is the 2026-08-24 residual patch and nothing else\n")

# =====================================================================================
R <- rbindlist(RES)
fwrite(R, OUT, sep = "\t")
cat(sprintf("\n[written] %s   (%d rows)\n", OUT, nrow(R)))
cat("[asserted] full-follow-up adjusted SIA 0.653 (0.514-0.830) on 371 / 70, cox.zph 0.42 against F55,\n")
cat("           BCSS frame 371 / 50. The delayed-entry late period reproduces the landmark fit,\n")
cat("           and the two scoping BCSS values reproduce on the pre-AVDTM_2 clock\n")
cat("\n=== the table ===\n")
print(R[, .(block, quantity, population, n, events, est = round(estimate, 3),
            lo = round(lo, 3), hi = round(hi, 3), p = signif(p, 3),
            det80 = round(det80_ratio, 2), reported)], row.names = FALSE)
})

# ---- step_F114_followup_completeness.R: incomplete follow-up sensitivity ----------------------------------------
local({
# Does the incomplete later follow-up of part of the cohort move the primary SIA estimate? Methods: for 215 (26%),
# recurrence follow-up ended at the 2011-2012 record review. This is the sensitivity analysis the Limitations cite.
# The 215 are flagged here (the .sav has no flag): alive in 2021 (Cens2021 == "Censored") and futime2021_orig ==
# Visitdate - diagnosis, because the 2021 time variables were built from pmax(Visitdate_2, Visitdate). This gives 215
# of 832 (188 of 392 in Uppsala-Orebro, 27 of 440 in Stockholm-Gotland, lan_2) and 109 of the 371, cross-checked
# against the parent 1158 file (Visitdate_2 missing for 213, dated on or before their own review for 2). Eight women
# alive at 2012 whose time also ends at the review were found dead in 2021 and are not in the 215.
# The review cut is each woman's own Visitdate (2011-07-01 to 2012-12-31). A common calendar cut at 2011-07-01 is
# run as well. Anchor: 0.653 (0.514-0.830) on 371 / 70, equal to the anchor row of F112_landmark.tsv to 1e-9.
# Frame and covariates as in step_F112 (age2 + El + St + Sy + Dm, SIA z-scored on the full 832, then subset).
# Writes output/tables/F114_followup_completeness.tsv
suppressPackageStartupMessages({library(foreign); library(survival); library(data.table)})
options(warn = 1, width = 205)

OUT <- "output/tables/F114_followup_completeness.tsv"
d <- bcy_read_sav()                                        # BCY_workingr_832_updated_211024.sav + endpoint fix
stopifnot("the DDFS correction must be active" = isTRUE(attr(d, "bcy_endpoint_fix")$ddfs))

num <- function(v) as.numeric(as.character(d[[v]]))
lv  <- function(x) trimws(as.character(x))
z   <- function(x) { o <- is.finite(x); (x - mean(x[o])) / sd(x[o]) }          # full 832, then subset
spss_date <- function(x) as.Date(as.numeric(x) / 86400, origin = "1582-10-14")

# ---- the incomplete-follow-up flag ---------------------------------------------------------------
diag_d <- spss_date(d$diadtm_journal_1)                    # the origin of every time variable
vis_d  <- spss_date(d$Visitdate)                           # each woman's own 2011-12 review date
t_vis  <- as.numeric(vis_d - diag_d) / 365.25
alive21 <- lv(d$Cens2021) == "Censored"
d$fu_incomplete <- as.integer(alive21 & abs(d$futime2021_orig - t_vis) < 1e-6)
reg <- lv(d$lan_2)
stopifnot("215 of 832"            = sum(d$fu_incomplete) == 215L,
          "188 of 392 Uppsala-Orebro"   = sum(d$fu_incomplete[reg == "Uppsala-Orebro"]) == 188L && sum(reg == "Uppsala-Orebro") == 392L,
          "27 of 440 Stockholm-Gotland" = sum(d$fu_incomplete[reg == "Stockholm-Gotland"]) == 27L && sum(reg == "Stockholm-Gotland") == 440L,
          "the flag must not depend on the tolerance" =
            sum(alive21 & abs(d$futime2021_orig - t_vis) < 0.01) == 215L)
# cross-check against the parent file's 2021 contact date
PARENT <- "data/other/BCY_cleanfile_notpnr_1158_211024_merged.sav"
pp <- suppressWarnings(read.spss(PARENT, use.value.labels = TRUE, to.data.frame = TRUE,
                                 max.value.labels = Inf, trim.factor.names = TRUE))
mm <- match(as.numeric(d$AnnUnit), as.numeric(pp$AnnUnit)); stopifnot(!anyNA(mm))
v2 <- spss_date(pp$Visitdate_2[mm])
flag_parent <- alive21 & (is.na(v2) | v2 <= vis_d)
stopifnot("flag must equal: alive 2021 and no 2021 contact date after the review (parent file)" =
            identical(as.integer(flag_parent), d$fu_incomplete))
cat(sprintf("flag OK  %d of 832 (%d no Visitdate_2, %d Visitdate_2 on or before own review), %d/%d Uppsala-Orebro, %d/%d Stockholm-Gotland\n",
            sum(d$fu_incomplete), sum(alive21 & is.na(v2)), sum(alive21 & !is.na(v2) & v2 <= vis_d),
            sum(d$fu_incomplete[reg == "Uppsala-Orebro"]), sum(reg == "Uppsala-Orebro"),
            sum(d$fu_incomplete[reg == "Stockholm-Gotland"]), sum(reg == "Stockholm-Gotland")))

# ---- the primary frame, unchanged from step_F112 ---------------------------------------------------
d$ddfs_t <- num("DDFStime2021")
d$ddfs_e <- as.integer(as.character(d$DDFScens2021) == "Distant recurrence")
d$age2 <- factor(ifelse(grepl("^<", as.character(d$Age_cat_2)), "<40", ">=40"), levels = c(">=40","<40"))
d$El <- factor(as.character(d$Elston_final_NE)); d$St <- factor(as.character(d$Stage_TNM_44))
d$Sy <- factor(as.character(d$Syst_treat_NE));   d$Dm <- factor(as.character(d$diadtm_final))
sb  <- as.character(d$Subtype_BCY21); stg <- as.character(d$Stage_TNM_44)
POP <- sb %in% c("Lum A","Lum B") & stg %in% c("Stage I","Stage IIa")
CLIN <- c("age2","El","St","Sy","Dm")

cal_cut <- min(vis_d)                                      # 2011-07-01, the earliest review date
D0 <- data.frame(sia = z(num("SIA")), time = d$ddfs_t, ev = d$ddfs_e,
                 age2 = d$age2, El = d$El, St = d$St, Sy = d$Sy, Dm = d$Dm,
                 t_vis = t_vis, t_cal = as.numeric(cal_cut - diag_d) / 365.25,
                 inc = d$fu_incomplete, region = factor(reg),
                 alive12 = lv(d$Cens) == "Censored")              # alive at the 2011-12 review
mk <- function(sub, D = D0) { X <- D[sub, ]; X <- X[complete.cases(X), ]
                              X <- X[X$St != "Stage missing", ]
                              X$St <- droplevels(X$St); X }
E <- mk(POP)
stopifnot("primary frame must be 371 / 70" = nrow(E) == 371L && sum(E$ev) == 70L,
          "109 of the 371 carry the flag"  = sum(E$inc) == 109L)

adj_rhs <- function(X, base = CLIN) {
  keep <- base[vapply(base, function(v) nlevels(droplevels(X[[v]])) >= 2L, logical(1))]
  if (!length(keep)) "1" else paste(keep, collapse = " + ")
}
drop_lv <- function(X) { for (v in intersect(CLIN, names(X))) X[[v]] <- droplevels(X[[v]]); X }
sia_fit <- function(X, adjusted = TRUE, extra = "") {
  X <- drop_lv(X)
  f <- as.formula(paste0("Surv(time, ev) ~ sia", if (adjusted) paste0(" + ", adj_rhs(X)) else "", extra))
  m <- coxph(f, data = X); s <- summary(m)
  list(fit = m, n = m$n, ev = m$nevent, HR = s$conf.int["sia", 1], lo = s$conf.int["sia", 3],
       hi = s$conf.int["sia", 4], p = s$coefficients["sia", 5], se = s$coefficients["sia", 3])
}
RES <- list()
add <- function(analysis, population, model, r, reported = TRUE, note = "") {
  RES[[length(RES) + 1L]] <<- data.table(analysis, population, model, n = as.integer(r$n),
    events = as.integer(r$ev), HR = r$HR, lo = r$lo, hi = r$hi, p = r$p, se_log = r$se,
    reported, note)
  cat(sprintf("  %-44s %-26s n = %3d, %2d events   HR %.3f (%.3f-%.3f)  p = %.5f\n",
              analysis, model, r$n, r$ev, r$HR, r$lo, r$hi, r$p))
}

# ---- (1) anchor -----------------------------------------------------------------------------------
cat("\n=== (1) primary estimate, full follow-up ===\n")
a1 <- sia_fit(E); c1 <- sia_fit(E, adjusted = FALSE)
F112 <- fread("output/tables/F112_landmark.tsv")[block == "0 anchor" & quantity == "SIA per SD, adjusted, full follow-up"]
stopifnot("ANCHOR: 0.653 (0.514-0.830) on 371 / 70" =
            a1$n == 371L && a1$ev == 70L && sprintf("%.3f (%.3f-%.3f)", a1$HR, a1$lo, a1$hi) == "0.653 (0.514-0.830)",
          "ANCHOR: equals F112 to 1e-9" = nrow(F112) == 1L && abs(a1$HR - F112$estimate) < 1e-9)
add("1 primary, full follow-up", "early luminal A+B, stage I-IIa", "SIA per SD, adjusted", a1,
    note = "ANCHOR: manuscript 0.65 (0.51-0.83); equals F112 to 1e-9")
add("1 primary, full follow-up", "early luminal A+B, stage I-IIa", "SIA per SD, crude", c1)

# ---- (2) common administrative censoring at the review --------------------------------------------
cat("\n=== (2) every woman censored at the end of her own 2011-12 record review ===\n")
# a check that the 215 really stop at the review: none has DDFS time beyond it
stopifnot("no flagged woman has DDFS follow-up beyond her review" =
            all(E$time[E$inc == 1] <= E$t_vis[E$inc == 1] + 1e-6))
cens_at <- function(X, cut) { X$ev <- as.integer(X$ev == 1 & X$time <= cut); X$time <- pmin(X$time, cut); X }
R2 <- cens_at(E, E$t_vis)
ev_after <- sum(E$ev == 1 & E$time > E$t_vis)
cat(sprintf("  %d of the %d events fall after the woman's own review and become censorings, %d remain\n",
            ev_after, sum(E$ev), sum(R2$ev)))
cat(sprintf("  of the %d after-review events, %d are in women with complete later follow-up (always all of them)\n",
            ev_after, sum(E$ev == 1 & E$time > E$t_vis & E$inc == 0)))
stopifnot(min(R2$time) > 0)
a2 <- sia_fit(R2); c2 <- sia_fit(R2, adjusted = FALSE)
nt <- sprintf("own Visitdate (2011-07-01 to 2012-12-31); %d of 70 events after the cut censored; median review-time %.1f y from diagnosis",
              ev_after, median(E$t_vis))
add("2 censored at own 2011-12 review", "early luminal A+B, stage I-IIa", "SIA per SD, adjusted", a2, note = nt)
add("2 censored at own 2011-12 review", "early luminal A+B, stage I-IIa", "SIA per SD, crude", c2, note = nt)
R2b <- cens_at(E, E$t_cal)
ev_after_b <- sum(E$ev == 1 & E$time > E$t_cal)
a2b <- sia_fit(R2b); c2b <- sia_fit(R2b, adjusted = FALSE)
ntb <- sprintf("common calendar cut %s (earliest review date); %d of 70 events after the cut censored", format(cal_cut), ev_after_b)
add("2b censored at common date 2011-07-01", "early luminal A+B, stage I-IIa", "SIA per SD, adjusted", a2b, note = ntb)
add("2b censored at common date 2011-07-01", "early luminal A+B, stage I-IIa", "SIA per SD, crude", c2b, note = ntb)
cat(sprintf("  common calendar cut %s: %d events after it\n", format(cal_cut), ev_after_b))

# ---- (3) restricted to the women whose follow-up continued ----------------------------------------
cat("\n=== (3) restricted to the women whose recurrence follow-up continued after the review ===\n")
R3 <- E[E$inc == 0, ]
cat(sprintf("  %d of 371 women, %d of the 70 events (%d events among the %d excluded)\n",
            nrow(R3), sum(R3$ev), sum(E$ev[E$inc == 1]), sum(E$inc)))
a3 <- sia_fit(R3); c3 <- sia_fit(R3, adjusted = FALSE)
add("3 follow-up continued after review", "early luminal A+B, stage I-IIa, not flagged", "SIA per SD, adjusted", a3,
    note = sprintf("excludes the %d of 371 whose follow-up ended at the review (%d events)", sum(E$inc), sum(E$ev[E$inc == 1])))
add("3 follow-up continued after review", "early luminal A+B, stage I-IIa, not flagged", "SIA per SD, crude", c3)

# ---- (4) primary model plus the indicator ---------------------------------------------------------
cat("\n=== (4) primary model plus an indicator for incomplete later follow-up ===\n")
a4 <- sia_fit(E, extra = " + inc"); c4 <- sia_fit(E, adjusted = FALSE, extra = " + inc")
s4 <- summary(a4$fit)
nt4 <- sprintf("indicator HR %.2f (%.2f-%.2f), p = %.3f", s4$conf.int["inc",1], s4$conf.int["inc",3],
               s4$conf.int["inc",4], s4$coefficients["inc",5])
cat("  ", nt4, "\n")
add("4 primary model + incomplete-FU indicator", "early luminal A+B, stage I-IIa", "SIA per SD, adjusted", a4, note = nt4)
add("4 primary model + incomplete-FU indicator", "early luminal A+B, stage I-IIa", "SIA per SD, crude (+ indicator)", c4,
    note = "SIA plus the indicator only")

# ---- supplementary: effect modification and region -------------------------------------
cat("\n=== supplementary: SIA effect by follow-up completeness ===\n")
XE <- drop_lv(E)
m0 <- coxph(as.formula(paste0("Surv(time, ev) ~ sia + inc + ", adj_rhs(XE))), data = XE)
mi <- coxph(as.formula(paste0("Surv(time, ev) ~ sia * inc + ", adj_rhs(XE))), data = XE)
an <- anova(m0, mi); p_int <- an[[ncol(an)]][2]; stopifnot(length(p_int) == 1L, is.finite(p_int))
si <- summary(mi)
r_int <- list(n = mi$n, ev = mi$nevent, HR = si$conf.int["sia:inc",1], lo = si$conf.int["sia:inc",3],
              hi = si$conf.int["sia:inc",4], p = p_int, se = si$coefficients["sia:inc",3])
add("S1 SIA x incomplete-FU interaction", "early luminal A+B, stage I-IIa", "ratio of HRs, flagged/not", r_int,
    reported = FALSE, note = "likelihood-ratio p; not requested, context only")
# (3) and (4) are not clean comparisons. The flag is defined after baseline: a woman can only carry it if she
# was alive at her review (and in 2021). Women who recurred early and died before 2012 are therefore all in the
# unflagged group, so the flag is strongly outcome-related (indicator HR about 0.1 in (4)). Restricting or
# adjusting on it conditions on post-baseline survival. Region (lan_2) is fixed at diagnosis and carries almost all
# of the gap (188/392 against 27/440), so it is the baseline proxy for the same administrative defect. Both are
# printed beside (3) and (4).
pre <- E$ev == 1 & E$time <= E$t_vis
cat(sprintf("  events up to the review: flagged %d of %d, unflagged %d of %d, of whom %d in women alive at their review (%d alive)\n",
            sum(pre & E$inc == 1), sum(E$inc == 1), sum(pre & E$inc == 0), sum(E$inc == 0),
            sum(pre & E$inc == 0 & E$alive12), sum(E$inc == 0 & E$alive12)))
a5 <- sia_fit(E, extra = " + region")
add("S2 primary model + region (lan_2)", "early luminal A+B, stage I-IIa", "SIA per SD, adjusted", a5,
    reported = FALSE, note = "baseline proxy for (4): region fixed at diagnosis carries the gap (188/392 vs 27/440)")
SG <- E[E$region == "Stockholm-Gotland", ]
a6 <- sia_fit(SG); c6 <- sia_fit(SG, adjusted = FALSE)
nt6 <- sprintf("baseline proxy for (3): region where follow-up was near complete; %d of %d flagged",
               sum(SG$inc), nrow(SG))
add("S3 restricted to Stockholm-Gotland", "early luminal A+B, stage I-IIa, Stockholm-Gotland", "SIA per SD, adjusted", a6,
    reported = FALSE, note = nt6)
add("S3 restricted to Stockholm-Gotland", "early luminal A+B, stage I-IIa, Stockholm-Gotland", "SIA per SD, crude", c6,
    reported = FALSE, note = nt6)
UO <- E[E$region == "Uppsala-Orebro", ]
a7 <- sia_fit(UO)
add("S4 restricted to Uppsala-Orebro", "early luminal A+B, stage I-IIa, Uppsala-Orebro", "SIA per SD, adjusted", a7,
    reported = FALSE, note = sprintf("the region with the gap; %d of %d flagged", sum(UO$inc), nrow(UO)))
mr0 <- coxph(as.formula(paste0("Surv(time, ev) ~ sia + region + ", adj_rhs(XE))), data = XE)
mr1 <- coxph(as.formula(paste0("Surv(time, ev) ~ sia * region + ", adj_rhs(XE))), data = XE)
ar <- anova(mr0, mr1); p_reg <- ar[[ncol(ar)]][2]; stopifnot(length(p_reg) == 1L, is.finite(p_reg))
sr <- summary(mr1); itr <- grep("^sia:region", rownames(sr$coefficients), value = TRUE)
add("S5 SIA x region interaction", "early luminal A+B, stage I-IIa", "ratio of HRs, Uppsala-Orebro/Stockholm-Gotland",
    list(n = mr1$n, ev = mr1$nevent, HR = sr$conf.int[itr,1], lo = sr$conf.int[itr,3], hi = sr$conf.int[itr,4],
         p = p_reg, se = sr$coefficients[itr,3]), reported = FALSE, note = "likelihood-ratio p; context only")
cat(sprintf("  mean SIA (z) flagged %.3f vs not %.3f, Wilcoxon p = %.3f\n", mean(E$sia[E$inc == 1]),
            mean(E$sia[E$inc == 0]), wilcox.test(sia ~ inc, data = E)$p.value))

T <- rbindlist(RES)
T[, endpoint := "DDFS"]; T[, ddfs_fix := TRUE]; setcolorder(T, c("analysis","endpoint","population","model"))
fwrite(T, OUT, sep = "\t")
cat(sprintf("\nwrote %s (%d rows)\n", OUT, nrow(T)))
})

# ---- step_F109_ddfs_round_manuscript_numbers.R: BCY numbers of the text that no other table stores ---------
local({
# Recomputes the printed BCY DDFS numbers that no other script stores (stage contrasts, ratios of hazard ratios by
# age and by stage group, ten-year risks by age and SIA tertile, CD8 against SIA, the mTIL decomposition) and reads
# those that other scripts store. Column printed_before holds the value printed before DDFS was censored at death
# from other causes (bcy_apply_endpoint_fix() in R/00_functions.R). Model frame and covariates as in step_F44.
# Writes output/tables/F109_ddfs_round_manuscript_numbers.tsv.
suppressPackageStartupMessages({library(foreign); library(survival); library(data.table)})
sav <- "data/bcy_mif/BCY_workingr_832_updated_211024.sav"
d <- suppressWarnings(read.spss(sav, use.value.labels = TRUE, to.data.frame = TRUE,
                                max.value.labels = Inf, trim.factor.names = TRUE))
d <- bcy_apply_endpoint_fix(d)

num <- function(v) as.numeric(as.character(d[[v]]))
z   <- function(x) { o <- is.finite(x); (x - mean(x[o])) / sd(x[o]) }
d$ddfs_t <- num("DDFStime2021")
d$ddfs_e <- as.integer(as.character(d$DDFScens2021) == "Distant recurrence")
d$age2 <- factor(ifelse(grepl("^<", as.character(d$Age_cat_2)), "<40", ">=40"), levels = c(">=40","<40"))
d$El <- factor(as.character(d$Elston_final_NE)); d$St <- factor(as.character(d$Stage_TNM_44))
d$Sy <- factor(as.character(d$Syst_treat_NE));   d$Dm <- factor(as.character(d$diadtm_final))
d$siacat <- factor(trimws(as.character(d$SIA_cat)), levels = c("Low","Medium","High"))
sb <- as.character(d$Subtype_BCY21); stg <- as.character(d$Stage_TNM_44)
EARLY <- stg %in% c("Stage I","Stage IIa")

D0 <- data.frame(sia = z(num("SIA")), siacat = d$siacat, time = d$ddfs_t, ev = d$ddfs_e,
                 age2 = d$age2, El = d$El, St = d$St, Sy = d$Sy, Dm = d$Dm)
mk <- function(sub) { D <- D0[sub, ]; D <- D[complete.cases(D), ]; D <- D[D$St != "Stage missing", ]
                      D$St <- droplevels(D$St); D$siacat <- droplevels(D$siacat); D }
E  <- mk(sb %in% c("Lum A","Lum B") & EARLY)          # the primary frame, 371 / 70
A  <- mk(sb %in% c("Lum A","Lum B"))                  # all stages, 485 / 125
stopifnot(nrow(E) == 371L, sum(E$ev) == 70L, nrow(A) == 485L, sum(A$ev) == 125L)

R <- list()
# add() stops on a length-zero value, so that a wrong column name or index cannot drop a row without a warning.
add <- function(where, what, got, was) {
  if (length(got) != 1L || is.na(got) || !nzchar(got))
    stop(sprintf("add(): '%s' produced no value. A column name or an index is wrong", what))
  R[[length(R) + 1]] <<- data.table(where, quantity = what, value = got, printed_before = was,
                                    changed = !identical(got, was))
}

# the p column of anova.coxph is taken by position, not by name
lrt_p <- function(a, b) { t <- anova(a, b); unname(t[[ncol(t)]][2]) }
hr <- function(f, t) { s <- summary(f); sprintf("%.2f (%.2f-%.2f)", s$conf.int[t,1], s$conf.int[t,3], s$conf.int[t,4]) }
h2 <- function(f, t) sprintf("%.2f", summary(f)$conf.int[t,1])

## ---- age, Results, Abstract and Figure 2D -------------------------------------------------
add("Results", "age <40, crude, stage I-IIa",
    hr(coxph(Surv(time, ev) ~ age2, data = E), "age2<40"), "2.51 (1.55-4.05)")
add("Abstract / Fig 2D", "age <40, + clinical, stage I-IIa",
    hr(coxph(Surv(time, ev) ~ age2 + El + St + Sy + Dm, data = E), "age2<40"), "2.16 (1.30-3.58)")
add("Fig 2D", "age <40, crude, all stages",
    hr(coxph(Surv(time, ev) ~ age2, data = A), "age2<40"), "2.21 (1.54-3.16)")
add("Fig 2D", "age <40, + clinical, all stages",
    hr(coxph(Surv(time, ev) ~ age2 + El + St + Sy + Dm, data = A), "age2<40"), "1.65 (1.13-2.43)")
add("Methods", "age HR moves from X to Y across the two populations",
    sprintf("%s to %s", h2(coxph(Surv(time, ev) ~ age2, data = E), "age2<40"),
                        h2(coxph(Surv(time, ev) ~ age2, data = A), "age2<40")), "2.51 to 2.21")

## ---- SIA, Results ----------------------------------------------------------------------------
fs <- coxph(Surv(time, ev) ~ siacat + age2 + El + St + Sy + Dm, data = E)
add("Results", "SIA medium vs low, adjusted", h2(fs, "siacatMedium"), "0.39")
add("Results", "SIA high vs low, adjusted",   h2(fs, "siacatHigh"),   "0.43")
add("Results", "SIA per SD, adjusted, early luminal",
    hr(coxph(Surv(time, ev) ~ sia + age2 + El + St + Sy + Dm, data = E), "sia"), "0.65 (0.51-0.83)")

## ---- ten-year distant recurrence by SIA tertile, Figure 3A ----------------------------------
km <- survfit(Surv(time, ev) ~ siacat, data = E)
r10 <- sapply(c("siacat=Low","siacat=Medium","siacat=High"), function(s) {
  z <- summary(km[s], times = 10); round(100 * (1 - z$surv)) })
add("Fig 3A", "ten-year distant recurrence, low / medium / high",
    paste0(r10, "%", collapse = " / "), "25% / 8% / 9%")

## ---- the stage contrasts, Discussion -----------------------------------------------------------
# Stage-only complete cases (n = 419), not the SIA model frame.
S <- data.frame(time = d$ddfs_t, ev = d$ddfs_e,
                St = factor(stg, levels = c("Stage I","Stage IIa","Stage IIb")))[
       sb %in% c("Lum A","Lum B") & stg %in% c("Stage I","Stage IIa","Stage IIb"), ]
S <- S[complete.cases(S), ]
stopifnot(nrow(S) == 419L)
fS <- coxph(Surv(time, ev) ~ St, data = S)
add("Discussion", "stage IIa vs I, crude", hr(fS, "StStage IIa"), "1.50 (0.93-2.42)")
S2 <- S[S$St != "Stage I", ]; S2$St <- droplevels(S2$St)
add("Discussion", "stage IIb vs IIa, crude",
    hr(coxph(Surv(time, ev) ~ St, data = S2), "StStage IIb"), "2.41 (1.38-4.22)")
kS <- survfit(Surv(time, ev) ~ St, data = S2)
rS <- sapply(c("St=Stage IIb","St=Stage IIa"), function(s) {
  z <- summary(kS[s], times = 10); round(100 * (1 - z$surv)) })
add("Discussion", "ten-year recurrence, IIb against IIa",
    sprintf("%d%% against %d%%", rS[1], rS[2]), "43% against 16%")

## ---- SIA by age, Results ---------------------------------------------------------------------
fi <- coxph(Surv(time, ev) ~ sia * age2 + El + St + Sy + Dm, data = E)
ci <- summary(fi)$conf.int["sia:age2<40", ]
add("Results", "SIA by age, ratio of hazard ratios",
    sprintf("%.2f (%.2f-%.2f)", ci[1], ci[3], ci[4]), "1.19 (0.75-1.90)")
add("Results", "SIA by age, interaction p",
    sprintf("%.2f", summary(fi)$coefficients["sia:age2<40", 5]), "0.47")

## ---- numbers stored by other scripts -----------------------------------------------------------
g <- fread("output/tables/F54_bootstrap_corrected_gain.tsv")
add("Results", "bootstrap-corrected C gain, DDFS",
    sprintf("%.3f", g[endpoint == "DDFS", corrected_gain]), "0.026")
k <- fread("output/tables/F61_sia_vs_ki67.tsv")
add("Fig 4B", "Ki67 per SD, age >=40",
    sprintf("%.2f (%.2f-%.2f)", k[stratum == "age >=40", HR_Ki67],
            k[stratum == "age >=40", lo_Ki67], k[stratum == "age >=40", hi_Ki67]), "0.61 (0.37-1.00)")
add("Fig 4B", "SIA per SD, age <40",
    sprintf("%.2f (%.2f-%.2f)", k[stratum == "age <40", HR_SIA],
            k[stratum == "age <40", lo_SIA], k[stratum == "age <40", hi_SIA]), "0.71 (0.52-0.96)")
pr <- fread("output/tables/F89_sia_within_proliferation.tsv")[grepl("BCY", cohort)]
add("Results", "BCY, all ages, proliferation-high, SIA per SD",
    sprintf("%.2f (%.2f-%.2f)", pr$HR, pr$lo, pr$hi_ci), "0.64 (0.50-0.83)")
V <- fread("output/tables/F2_visual_vs_digital.tsv")
add("Results", "CD4 per SD, adjusted", sprintf("%.2f", V[lab == "CD4", aHR]), "0.75")
add("Results", "CD8 per SD, adjusted",
    sprintf("%.2f (%.2f-%.2f)", V[lab == "CD8", aHR], V[lab == "CD8", alo], V[lab == "CD8", ahi]),
    "0.60 (0.45-0.79)")

## ---- further numbers of the Results and the Discussion ---------------------------------------

## (a) can SIA and CD8 be separated in the study cohort?
E$cd8 <- NA_real_
CD8 <- suppressWarnings(as.numeric(as.character(d[["CD8"]])))
D8 <- data.frame(sia = z(num("SIA")), cd8 = z(log1p(CD8)), siacat = d$siacat,
                 time = d$ddfs_t, ev = d$ddfs_e, age2 = d$age2,
                 El = d$El, St = d$St, Sy = d$Sy, Dm = d$Dm)[sb %in% c("Lum A","Lum B") & EARLY, ]
D8 <- D8[complete.cases(D8), ]; D8 <- D8[D8$St != "Stage missing", ]
D8$St <- droplevels(D8$St); D8$siacat <- droplevels(D8$siacat)
stopifnot(nrow(D8) == 371L, sum(D8$ev) == 70L)
f_cd8  <- coxph(Surv(time, ev) ~ cd8 + age2 + El + St + Sy + Dm, data = D8)
f_sia  <- coxph(Surv(time, ev) ~ sia + age2 + El + St + Sy + Dm, data = D8)
f_both <- coxph(Surv(time, ev) ~ sia + cd8 + age2 + El + St + Sy + Dm, data = D8)
add("Results", "CD8 alone per SD, adjusted", hr(f_cd8, "cd8"), "0.60 (0.45-0.79)")
add("Results", "likelihood-ratio p, adding SIA to clinical + CD8",
    sprintf("%.2f", lrt_p(f_cd8, f_both)), "0.12")
add("Results", "likelihood-ratio p, adding CD8 to clinical + SIA",
    sprintf("%.3f", lrt_p(f_sia, f_both)), "0.045")
lr_sia <- survdiff(Surv(time, ev) ~ siacat, data = D8)
D8$cd8cat <- cut(D8$cd8, quantile(D8$cd8, c(0, 1/3, 2/3, 1)), include.lowest = TRUE)
lr_cd8 <- survdiff(Surv(time, ev) ~ cd8cat, data = D8)
pv <- function(x) 1 - pchisq(x$chisq, length(x$n) - 1)
add("Results", "log-rank across SIA tertiles, early luminal",
    sprintf("%.4f", pv(lr_sia)), "0.0007")
add("Results", "log-rank across CD8 tertiles, early luminal",
    sprintf("%.2f", pv(lr_cd8)), "0.50")

## (b) ten-year distant recurrence by age and SIA tertile
# ten-year distant recurrence, low tertile against the other two, within each age stratum.
# each stratum is subset first, because indexing a two-factor survfit by strata name is fragile.
r10_split <- function(A) {
  A <- A[!is.na(A$siacat), ]
  A$grp <- factor(ifelse(A$siacat == "Low", "low", "rest"), levels = c("low", "rest"))
  k <- survfit(Surv(time, ev) ~ grp, data = A)
  sm <- summary(k, times = 10)
  v <- setNames(100 * (1 - sm$surv), sub("^grp=", "", as.character(sm$strata)))
  sprintf("%.1f%% against %.1f%%", v[["low"]], v[["rest"]])
}
add("Results", "ten-year recurrence, age <40, low SIA against the other two tertiles",
    r10_split(E[E$age2 == "<40", ]), "40.1% against 14.8%")
add("Results", "ten-year recurrence, age >=40, low SIA against the other two tertiles",
    r10_split(E[E$age2 == ">=40", ]), "13.3% against 4.1%")

## (c) SIA by stage group, as an interaction
SI <- data.frame(sia = z(num("SIA")), time = d$ddfs_t, ev = d$ddfs_e, age2 = d$age2,
                 El = d$El, St = d$St, Sy = d$Sy, Dm = d$Dm)[
        sb %in% c("Lum A","Lum B") & stg %in% c("Stage I","Stage IIa","Stage IIb"), ]
SI <- SI[complete.cases(SI), ]; SI$St <- droplevels(SI$St)
SI$IIb <- factor(ifelse(as.character(SI$St) == "Stage IIb", "IIb", "I-IIa"), levels = c("I-IIa","IIb"))
fi2 <- coxph(Surv(time, ev) ~ sia * IIb + age2 + El + St + Sy + Dm, data = SI)
ci2 <- summary(fi2)$conf.int["sia:IIbIIb", ]
add("Discussion", "SIA by stage group, ratio of hazard ratios",
    sprintf("%.2f (%.2f-%.2f)", ci2[1], ci2[3], ci2[4]), "1.91 (1.14-3.20)")
add("Discussion", "SIA by stage group, likelihood-ratio p",
    sprintf("%.3f", lrt_p(coxph(Surv(time, ev) ~ sia + IIb + age2 + El + St + Sy + Dm, data = SI),
                          fi2)), "0.008")
# The within-stratum HRs come from the interaction model, not from two separate fits, so that they are the
# estimates the ratio relates (a separate fit drops covariate levels in the 47-patient IIb group).
b_sia <- unname(coef(fi2)["sia"]); b_int <- unname(coef(fi2)["sia:IIbIIb"])
V <- vcov(fi2)[c("sia", "sia:IIbIIb"), c("sia", "sia:IIbIIb")]
se_a <- sqrt(V[1, 1]); se_b <- sqrt(V[1, 1] + 2 * V[1, 2] + V[2, 2])
add("Discussion", "SIA per SD within stage I-IIa (interaction model)",
    sprintf("%.2f (%.2f-%.2f)", exp(b_sia), exp(b_sia - 1.96 * se_a), exp(b_sia + 1.96 * se_a)),
    "0.68 (0.54-0.86)")
add("Discussion", "SIA per SD within stage IIb (interaction model)",
    sprintf("%.2f (%.2f-%.2f)", exp(b_sia + b_int), exp(b_sia + b_int - 1.96 * se_b),
            exp(b_sia + b_int + 1.96 * se_b)), "1.30 (0.81-2.09)")

## (d) how much of the crude mTIL association age and grade each remove
mtf <- factor(as.character(d$Re_Inflammatory_1), levels = c("None or mild","Moderate","Strong"))
MT <- data.frame(mTIL = as.integer(mtf), time = d$ddfs_t, ev = d$ddfs_e,
                 age2 = d$age2, El = d$El, St = d$St, Sy = d$Sy, Dm = d$Dm)[
        sb %in% c("Lum A","Lum B") & EARLY, ]
MT <- MT[complete.cases(MT), ]; MT <- MT[MT$St != "Stage missing", ]; MT$St <- droplevels(MT$St)
bC <- coef(coxph(Surv(time, ev) ~ mTIL, data = MT))["mTIL"]
pctrm <- function(f) sprintf("%.0f%%", 100 * (1 - unname(coef(f)["mTIL"]) / unname(bC)))
add("Discussion", "mTIL per category, crude",
    hr(coxph(Surv(time, ev) ~ mTIL, data = MT), "mTIL"), "1.21 (0.83-1.78)")
add("Discussion", "share of the crude mTIL association removed by age alone",
    pctrm(coxph(Surv(time, ev) ~ mTIL + age2, data = MT)), "67%")
add("Discussion", "share removed by grade alone",
    pctrm(coxph(Surv(time, ev) ~ mTIL + El, data = MT)), "124%")
add("Discussion", "mTIL per category, + age and grade",
    hr(coxph(Surv(time, ev) ~ mTIL + age2 + El, data = MT), "mTIL"), "0.88 (0.58-1.33)")
add("Discussion", "mTIL frame, n and events",
    sprintf("%d / %d", nrow(MT), sum(MT$ev)), "366 / 68")

OUT <- rbindlist(R)
stopifnot("three likelihood-ratio rows must be present. See the add() note above" =
            sum(grepl("likelihood-ratio", OUT$quantity)) == 3L)
fwrite(OUT, "output/tables/F109_ddfs_round_manuscript_numbers.tsv", sep = "\t")
})

# ---- step_F91_chemo_interaction_scope.R: SIA and chemotherapy ------------------------------------------------
local({
# Whether the association of SIA with DDFS differs between women treated and not treated with chemotherapy
# (interaction per SD of SIA), with the smallest ratio of hazard ratios detectable at 80% power, whether an
# all-stage interaction is explained by stage. The same tests in women <40, and the same interaction for the other
# markers. No main effect of chemotherapy is estimated, as it is confounded by indication. Numbers in the
# Discussion. The printed output is also written to output/tables/F91_chemo_interaction_scope_LOG.txt.
suppressWarnings(suppressMessages({ library(foreign); library(survival); library(data.table) }))
options(warn = 1, width = 200)
sink("output/tables/F91_chemo_interaction_scope_LOG.txt", split = TRUE); on.exit(sink(), add = TRUE)

d <- suppressWarnings(read.spss("data/bcy_mif/BCY_workingr_832_updated_211024.sav",
      use.value.labels = TRUE, to.data.frame = TRUE, max.value.labels = Inf, trim.factor.names = TRUE))
d <- bcy_apply_endpoint_fix(d)  # DDFS censored at death for the 27 other-cause deaths before the 2012 review (step_F106)
stopifnot(nrow(d) == 832L)

d$age2  <- factor(ifelse(grepl("^<", as.character(d$Age_cat_2)), "<40", ">=40"), levels = c(">=40", "<40"))
d$El    <- factor(as.character(d$Elston_final_NE))
d$St    <- factor(as.character(d$Stage_TNM_44))
d$Dm    <- factor(as.character(d$diadtm_final))
d$siacat<- factor(trimws(as.character(d$SIA_cat)), levels = c("Low", "Medium", "High"))
d$time  <- as.numeric(d$DDFStime2021)
d$ev    <- as.integer(as.character(d$DDFScens2021) == "Distant recurrence")
sy      <- as.character(d$Syst_treat_NE)
d$chemo <- factor(ifelse(grepl("Chemotherapy", sy), "chemo", "no chemo"), levels = c("no chemo", "chemo"))
d$endo  <- factor(ifelse(grepl("Endocrine",    sy), "endo",  "no endo"),  levels = c("no endo", "endo"))
# SIA per SD, untransformed and standardized across all 832 women, as in the Methods
d$siaz  <- as.numeric(scale(as.numeric(d$SIA)))

sb <- as.character(d$Subtype_BCY21); stg <- as.character(d$Stage_TNM_44)
POP <- list(
  "early luminal A+B (the paper's population)" = sb %in% c("Lum A","Lum B") & stg %in% c("Stage I","Stage IIa"),
  "all-stage luminal A+B"                      = sb %in% c("Lum A","Lum B"),
  "whole cohort"                               = rep(TRUE, nrow(d)))

hr <- function(f, dat, term) {
  m <- tryCatch(coxph(f, data = dat), error = function(e) NULL)
  if (is.null(m)) return(NULL)
  s <- summary(m)$coefficients
  i <- grep(term, rownames(s), fixed = TRUE)
  if (!length(i)) return(NULL)
  ci <- suppressWarnings(confint(m))[i[1], ]
  list(hr = exp(s[i[1], "coef"]), lo = exp(ci[1]), hi = exp(ci[2]), p = s[i[1], "Pr(>|z|)"])
}

for (nm in names(POP)) {
  D <- d[POP[[nm]] & !is.na(d$chemo) & !is.na(d$time) & !is.na(d$ev) & d$St != "Stage missing", ]
  D$St <- droplevels(D$St)
  cat(sprintf("\n================ %s : n = %d, events = %d ================\n", nm, nrow(D), sum(D$ev)))
  tb <- table(D$chemo, D$siacat); ev <- tapply(D$ev, list(D$chemo, D$siacat), sum)
  cat("patients by chemotherapy and SIA tertile:\n"); print(tb)
  cat("distant recurrences in the same cells:\n"); print(ev)
  cat(sprintf("chemotherapy: %d of %d (%.0f%%) | events treated %d, untreated %d\n",
      sum(D$chemo == "chemo"), nrow(D), 100*mean(D$chemo == "chemo"),
      sum(D$ev[D$chemo == "chemo"]), sum(D$ev[D$chemo == "no chemo"])))

  # ---- 1. is treatment assignment related to SIA once the clinical factors are in? ----
  g <- glm(I(chemo == "chemo") ~ siaz + age2 + El + St + Dm, data = D, family = binomial)
  sg <- summary(g)$coefficients
  cat(sprintf("\n[assignment] SIA per SD -> odds of chemotherapy, adjusted: OR %.2f (p = %.3f)\n",
              exp(sg["siaz","Estimate"]), sg["siaz","Pr(>|z|)"]))

  # ---- 2. the interaction, per SD of SIA ----
  a <- hr(Surv(time, ev) ~ siaz * chemo + age2 + El + St + Dm, D, "siaz:chemochemo")
  if (!is.null(a)) cat(sprintf("[interaction] SIA per SD x chemotherapy: ratio of HRs %.2f (95%% CI %.2f-%.2f), p = %.3f\n",
                               a$hr, a$lo, a$hi, a$p))
  for (lv in c("no chemo","chemo")) {
    s <- hr(Surv(time, ev) ~ siaz + age2 + El + St + Dm, D[D$chemo == lv, ], "siaz")
    if (!is.null(s)) cat(sprintf("   SIA per SD within %-9s: HR %.2f (%.2f-%.2f), p = %.3f  [n %d, ev %d]\n",
        lv, s$hr, s$lo, s$hi, s$p, sum(D$chemo == lv), sum(D$ev[D$chemo == lv])))
  }
  # ---- 3. what interaction could this have detected at 80% power? ----
  # Variance of an interaction log-HR is approximately the sum of the two stratum variances.
  v <- 0
  ok <- TRUE
  for (lv in c("no chemo","chemo")) {
    s <- hr(Surv(time, ev) ~ siaz + age2 + El + St + Dm, D[D$chemo == lv, ], "siaz")
    if (is.null(s)) { ok <- FALSE; next }
    v <- v + ((log(s$hi) - log(s$lo)) / (2*1.96))^2
  }
  if (ok) cat(sprintf("[power] smallest ratio of HRs detectable at 80%% power, two-sided 0.05: %.2f (or %.2f the other way)\n",
                      exp(2.802*sqrt(v)), exp(-2.802*sqrt(v))))
}
cat("\nNOTE: no main effect of chemotherapy is estimated anywhere above. It is confounded by\n",
    "indication and this design cannot recover it.\n")

# =====================================================================================
# PART 2: is an all-stage interaction a treatment effect or an effect of stage? The association of SIA
# with DDFS is concentrated in stage I-IIa, and chemotherapy was given more often at higher stage. A stage
# covariate does not remove effect modification by stage, so the SIA x chemotherapy and SIA x stage
# interactions are fitted alone and together.
# =====================================================================================
cat("\n\n########## PART 2: chemotherapy or stage ##########\n")
D <- d[sb %in% c("Lum A","Lum B") & !is.na(d$chemo) & d$St != "Stage missing", ]
D$St <- droplevels(D$St)
D$early <- factor(ifelse(as.character(D$St) %in% c("Stage I","Stage IIa"), "I-IIa", "IIb+"),
                  levels = c("I-IIa","IIb+"))
cat("\nstage by chemotherapy, all-stage luminal A+B:\n"); print(table(D$early, D$chemo))
cat(sprintf("chemotherapy at stage I-IIa: %.0f%% | at stage IIb+: %.0f%%\n",
  100*mean(D$chemo[D$early=="I-IIa"]=="chemo"), 100*mean(D$chemo[D$early=="IIb+"]=="chemo")))

sh <- function(f, dat, term, lab) {
  m <- tryCatch(coxph(f, data = dat), error = function(e) NULL); if (is.null(m)) { cat(lab," FAILED\n"); return(invisible()) }
  s <- summary(m)$coefficients; i <- grep(term, rownames(s), fixed = TRUE)
  if (!length(i)) { cat(lab, " term absent\n"); return(invisible()) }
  ci <- suppressWarnings(confint(m))[i[1], ]
  cat(sprintf("%-56s %.2f (%.2f-%.2f)  p = %.4f\n", lab,
      exp(s[i[1],"coef"]), exp(ci[1]), exp(ci[2]), s[i[1],"Pr(>|z|)"]))
}
cat("\n-- the SIA x stage interaction, on its own --\n")
sh(Surv(time,ev) ~ siaz*early + age2 + El + Dm, D, "siaz:earlyIIb+", "SIA per SD x stage IIb+ :")
cat("\n-- the SIA x chemotherapy interaction, on its own (as in Part 1) --\n")
sh(Surv(time,ev) ~ siaz*chemo + age2 + El + St + Dm, D, "siaz:chemochemo", "SIA per SD x chemotherapy :")
cat("\n-- both in the same model: chemotherapy and stage --\n")
sh(Surv(time,ev) ~ siaz*chemo + siaz*early + age2 + El + Dm, D, "siaz:chemochemo", "SIA x chemotherapy, adjusted for SIA x stage :")
sh(Surv(time,ev) ~ siaz*chemo + siaz*early + age2 + El + Dm, D, "siaz:earlyIIb+",  "SIA x stage, adjusted for SIA x chemotherapy :")

cat("\n-- the interaction WITHIN each stage window (no pooling, so stage cannot leak in) --\n")
for (lv in c("I-IIa","IIb+")) {
  S <- D[D$early == lv, ]
  cat(sprintf("   stage %-6s n = %3d, events = %3d, chemo %d\n", lv, nrow(S), sum(S$ev), sum(S$chemo=="chemo")))
  sh(Surv(time,ev) ~ siaz*chemo + age2 + El + Dm, S, "siaz:chemochemo", sprintf("      SIA x chemotherapy at stage %s :", lv))
}
cat("\n-- endocrine therapy, the same test (a negative control of sorts) --\n")
sh(Surv(time,ev) ~ siaz*endo + age2 + El + St + Dm, D, "siaz:endoendo", "SIA per SD x endocrine therapy :")
cat("\n-- and by age, since that is the paper's question --\n")
for (lv in c("<40",">=40")) {
  S <- D[D$age2 == lv, ]
  sh(Surv(time,ev) ~ siaz*chemo + El + St + Dm, S, "siaz:chemochemo",
     sprintf("   SIA x chemotherapy, age %-5s (n %d, ev %d) :", lv, nrow(S), sum(S$ev)))
}

# =====================================================================================
# PART 3: the same tests within women aged <40.
# =====================================================================================
cat("\n\n########## PART 3: the young stratum, tested the same way ##########\n")
Y <- D[D$age2 == "<40", ]
cat("\nstage by chemotherapy, luminal A+B, age <40:\n"); print(table(Y$early, Y$chemo))
cat(sprintf("chemotherapy at stage I-IIa: %.0f%% | at stage IIb+: %.0f%%\n",
  100*mean(Y$chemo[Y$early=="I-IIa"]=="chemo"), 100*mean(Y$chemo[Y$early=="IIb+"]=="chemo")))
cat("\n-- the two candidate interactions, each on its own --\n")
sh(Surv(time,ev) ~ siaz*chemo + El + St + Dm, Y, "siaz:chemochemo", "SIA x chemotherapy, age <40 :")
sh(Surv(time,ev) ~ siaz*early + El + Dm,      Y, "siaz:earlyIIb+",  "SIA x stage,        age <40 :")
cat("\n-- both in one model --\n")
sh(Surv(time,ev) ~ siaz*chemo + siaz*early + El + Dm, Y, "siaz:chemochemo", "SIA x chemotherapy, adjusted for SIA x stage :")
sh(Surv(time,ev) ~ siaz*chemo + siaz*early + El + Dm, Y, "siaz:earlyIIb+",  "SIA x stage, adjusted for SIA x chemotherapy :")
cat("\n-- within stage I-IIa only, age <40 (the population the paper reports) --\n")
YE <- Y[Y$early == "I-IIa", ]
cat(sprintf("   n = %d, events = %d, chemotherapy %d, untreated %d\n",
    nrow(YE), sum(YE$ev), sum(YE$chemo=="chemo"), sum(YE$chemo=="no chemo")))
sh(Surv(time,ev) ~ siaz*chemo + El + St + Dm, YE, "siaz:chemochemo", "   SIA x chemotherapy, young and early :")
for (lv in c("no chemo","chemo")) {
  S <- YE[YE$chemo == lv, ]
  sh(Surv(time,ev) ~ siaz + El + St + Dm, S, "siaz",
     sprintf("      SIA per SD, young early %-9s (n %d, ev %d) :", lv, nrow(S), sum(S$ev)))
}
cat("\n-- the three-way test, which is what an age-specific claim needs --\n")
sh(Surv(time,ev) ~ siaz*chemo*age2 + El + St + Dm, D, "siaz:chemochemo:age2<40",
   "SIA x chemotherapy x age, all-stage luminal :")
sh(Surv(time,ev) ~ siaz*chemo*age2 + siaz*early + El + Dm, D, "siaz:chemochemo:age2<40",
   "   the same, adjusted for SIA x stage :")

# =====================================================================================
# PART 4: specificity: the same interaction for the other markers. Hazard ratios can attenuate in the
# treated group for reasons unrelated to the marker (a selected group with a narrower range of risk).
# =====================================================================================
cat("\n\n########## PART 4: flattening of every marker in the treated young ##########\n")
z <- function(v) as.numeric(scale(log(pmax(as.numeric(v), 1e-4))))
d$CD8z <- z(d$CD8); d$M2z <- z(d$M2); d$CD4z <- z(d$CD4); d$TILz <- z(d$CD4 + d$CD8 + d$CD20)
d$Ki67z <- as.numeric(scale(as.numeric(d$Ki67_QUANEW)))
d$grz  <- as.numeric(as.character(factor(d$Elston_final_NE, labels = seq_along(levels(factor(d$Elston_final_NE))))))
D <- d[sb %in% c("Lum A","Lum B") & !is.na(d$chemo) & d$St != "Stage missing", ]
D$St <- droplevels(D$St)
D$early <- factor(ifelse(as.character(D$St) %in% c("Stage I","Stage IIa"), "I-IIa","IIb+"), levels=c("I-IIa","IIb+"))
Y <- D[D$age2 == "<40", ]

row <- function(dat, mk, lab) {
  f <- as.formula(sprintf("Surv(time,ev) ~ %s*chemo + %s*early + El + Dm", mk, mk))
  m <- tryCatch(coxph(f, data = dat), error = function(e) NULL); if (is.null(m)) return(invisible())
  s <- summary(m)$coefficients; i <- grep(sprintf("%s:chemochemo", mk), rownames(s), fixed = TRUE)
  ci <- suppressWarnings(confint(m))[i[1], ]
  g <- function(sub) {
    mm <- tryCatch(coxph(as.formula(sprintf("Surv(time,ev) ~ %s + El + St + Dm", mk)), data = sub), error=function(e) NULL)
    if (is.null(mm)) return(NA_real_)
    exp(summary(mm)$coefficients[1, "coef"])
  }
  cat(sprintf("%-14s untreated HR %.2f | treated HR %.2f | interaction %.2f (%.2f-%.2f) p = %.3f\n",
      lab, g(dat[dat$chemo=="no chemo",]), g(dat[dat$chemo=="chemo",]),
      exp(s[i[1],"coef"]), exp(ci[1]), exp(ci[2]), s[i[1],"Pr(>|z|)"]))
}
cat("\nluminal A+B, age <40, each marker per SD, stage interaction always in the model:\n")
for (mk in list(c("siaz","SIA"), c("CD8z","CD8"), c("M2z","M2"), c("CD4z","CD4"),
                c("TILz","digital TILs"), c("Ki67z","Ki67"), c("grz","grade")))
  row(Y, mk[1], mk[2])
cat("\nsame, age >=40 (where Part 3 found nothing, so nothing should flatten here either):\n")
for (mk in list(c("siaz","SIA"), c("CD8z","CD8"), c("M2z","M2"), c("TILz","digital TILs"), c("Ki67z","Ki67")))
  row(D[D$age2 == ">=40", ], mk[1], mk[2])
})
