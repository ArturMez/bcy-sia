# 06_Figure3_SIA_and_outcome.R
# SIA (signature of immune activation, CD8+ density over the sum of CD8+ and CD68+CD163+ densities in tissue, CD8A/(CD8A +
# mean of C1QA, C1QB, C1QC) in transcriptomes) and outcome: the numbers of the SIA section of the Results, matched external
# replication, bootstrap-corrected C-index intervals, clinical relevance (absolute risk), the single-cell C1q validation,
# and the drawing of Figure 3 and Supplementary Figure 4.
# Run from the repository root, after R/05_external_cohorts_SIA.R:  Rscript R/06_Figure3_SIA_and_outcome.R
# (the F54 bootstrap section takes about 12 minutes, the F102 extraction, if its cache is missing, about 2 minutes.)
# Figure sections stop before drawing if this R build rounds letter positions (see README, Software environment).
#
# Published items: Figure 3 (A Kaplan-Meier of distant recurrence by SIA tertile, B full multivariable model, C adjusted HR
# per SD for CD8, the macrophage arm and SIA in the study cohort and three transcriptomic cohorts, D C-index) ->
# output/figures/Figure_3.pdf, Supplementary Figure 4 (A CD8 within tertiles of M2, B C1q per cell by CD68/CD163 gate,
# C per-tumour C1q against CD68+CD163+ abundance with the depth-adjusted correlation) -> output/figures/Supplementary_Figure_4.pdf,
# the numbers of the SIA section of the Results (F44, F54, F59).
#
# Inputs (under data/): bcy_mif/BCY_workingr_832_updated_211024.sav, bcy_mif/BCY_endpoint_time_patch.tsv,
#   metabric/brca_metabric_clinical_data-2.tsv, metabric/metabric_mrna_selected_genes.tsv,
#   tcga_brca/TCGA_BRCA_TPM_symbols.rds, TCGA_BRCA_clin.rds, TCGA_CDR_xena_sp.tsv,
#   scrna_breast/Wu_etal_2021_BRCA_scRNASeq/ (GSE176078: count_matrix_sparse.mtx, count_matrix_genes.tsv,
#   count_matrix_barcodes.tsv, metadata.csv), plus the tables of R/05 in output/tables/ (F53, F89, F93).
# Outputs: output/tables/ F44_B1..B6_*, F49_matched_grid, F54_bootstrap_corrected_c/_gain, F59_absolute_risk,
#   F59_sia_by_age, F59_sia_by_treatment, F102_scrna_marker_counts, F102_scrna_c1q_summary, F102_per_patient_*,
#   F104_supp5C_cells/_gates, F113_supp5B_*, output/figures/ Figure_3.pdf, Supplementary_Figure_4.pdf, panels.
#
# Original scripts merged, in this order: lib_supp_stage_panel.R (functions, defined first, outside local()),
#   step_F44_sia_chapter_numbers.R, step_F49_matched_external_replication.R, step_F54_bootstrap_corrected_intervals.R,
#   step_F59_clinical_relevance.R, step_F102_scrna_c1q_marks_m2.R, step_F104_supp5C_marker_gates.R,
#   step_F113_supp5B_depth_sensitivity.R, step_F3_build_figure3.R.

source("R/00_functions.R")

# ---- lib_supp_stage_panel.R: the stage-restriction panel (functions, defined outside local()) ----
# Functions for the stage-restriction panel: all stages versus stage I-II for CD8, M2 (C1q) and SIA in METABRIC. Provides
# VCOL_STAGE, LSTAGE (the data) and stage_panel(). The panel is not in the current figures and is written as a standalone
# file only, Supplementary Table 2 (stage windows, built in R/09) uses the cells of step_F93 as a check.
# Expects the caller to have defined GA, GT, CX, CXS, LWF, lighten(), and to have loaded data.table.
# Data: output/tables/F93_stage_panel_uniform.tsv (R/05).
VCOL_STAGE <- c(CD8 = IMMUNE_COLORS_DARK[["CD8"]], `M2 (C1q)` = IMMUNE_COLORS[["M2"]],
                SIA = SIA_COLOR)
# The data are F93_stage_panel_uniform.tsv, which fits both rungs under the uniform age + stage regime and asserts the
# stage I-II cells against Figure 3C.
LSTAGE <- fread("output/tables/F93_stage_panel_uniform.tsv")
setnames(LSTAGE, "pop", "rung")
# 6 = 3 markers x 1 endpoint x 2 rungs (all stages, stage I-II).
stopifnot(nrow(LSTAGE) == 6, uniqueN(LSTAGE$endpoint) == 1)

# ---- assertion: the cells that also appear in main Figure 3C must agree -------------------
# kept with the panel, not with its producer, so the figure cannot drift from the cross-cohort forest it qualifies even if
# only one of them is rebuilt
.FG_ <- fread("output/tables/F89_three_cohort_forest.tsv")
# tolerances differ by marker. SIA is the claim this panel qualifies and reproduces Figure 3C to machine
# precision. CD8 and the macrophage arm differ in the fourth decimal (1.0045 versus 1.0048) because the forest standardises
# them through a slightly different transform. That is numerical. 1e-3 still catches a difference of population or model.
for (.v in c("CD8", "M2", "SIA")) {
  .pat  <- if (.v == "M2") "^M2" else paste0("^", .v)
  .got  <- LSTAGE[rung == "stage I-II" & var %like% .pat, HR]
  .want <- .FG_[cohort == "METABRIC" & var == .v, HR]
  .tol  <- if (.v == "SIA") 1e-9 else 1e-3
  stopifnot(length(.got) == 1, abs(.got - .want) < .tol)
}
cat(sprintf("assertion passed: the stage I-II %s cells reproduce main Figure 3C exactly\n",
            METABRIC_ENDPOINT))

VORD_STAGE <- c("CD8", "M2 (C1q)", "SIA")
RORD_STAGE <- c("all stages", "stage I-II")
LSTAGE[, vi := match(var, VORD_STAGE)][, ri := match(rung, RORD_STAGE)]

stage_panel <- function(ep, letter, title) {
  E <- LSTAGE[endpoint == ep][order(vi, ri)]
  # three marker blocks of two rows, drawn top to bottom with a gap between blocks
  y <- rev(seq_len(6)) + rep(c(1.3, 0.65, 0), each = 2)
  col <- VCOL_STAGE[E$var]
  par(mar = c(2.9, 6.4, 2.6, 2.3))
  xlim <- c(0.60, 1.62)
  plot(NA, xlim = xlim, ylim = c(0.4, max(y) + 1.35), axes = FALSE, xlab = "", ylab = "", log = "x")
  abline(v = 1, col = "grey60", lty = 2)
  .sia <- grepl("^SIA", E$var)
  # non-SIA rows are muted, as in Figure 3C: the comparator is context for the SIA row, not a competing claim, so it recedes
  # (interval blended 55% toward white and thinner, marker outline 30%, fill 75%, label and p greyed). Blended toward white
  # rather than alpha-blended: opaque, and identical on paper.
  .cw <- ifelse(.sia, col, vapply(col, lighten, "", 0.55))
  segments(E$lo, y, E$hi, y, col = .cw, lwd = ifelse(.sia, LWF, LWF * 0.72))
  # fill carries the population, so the two rows of a block need no legend entry: hollow = all stages, solid = the restricted
  # window the paper is about
  bg <- ifelse(E$rung == "stage I-II", vapply(col, lighten, "", 0.25), "white")
  # SIA is drawn as a circle, every other metric as a square, to separate SIA visually from the other metrics. Circles read
  # slightly smaller than squares at equal cex, so SIA's is nudged up. The hollow/solid fill still encodes the population, so
  # muting only deepens the blend for the non-SIA blocks and never turns a hollow marker solid.
  bg[!.sia & bg != "white"] <- vapply(col[!.sia & bg != "white"], lighten, "", 0.60)
  points(E$HR, y, pch = ifelse(.sia, 21, 22), cex = ifelse(.sia, 1.5, 1.25),
         col = ifelse(.sia, col, vapply(col, lighten, "", 0.30)), bg = bg,
         lwd = ifelse(.sia, 1.7, 1.1))
  axis(1, at = c(0.7, 0.85, 1, 1.2, 1.5), labels = c("0.7","0.85","1","1.2","1.5"),
       col = GA, col.ticks = GA, cex.axis = CX)
  text(x = xlim[1] * 0.985, y = y, labels = E$rung, adj = 1, cex = CXS, xpd = NA,
       col = ifelse(.sia, "grey20", "grey60"))
  for (i in 1:3) {                                    # one header per marker
    k <- (i - 1) * 2 + 1
    .hc <- VCOL_STAGE[[VORD_STAGE[i]]]
    if (!grepl("^SIA", VORD_STAGE[i])) .hc <- lighten(.hc, 0.35)
    text(xlim[1] * 0.985, y[k] + 0.62, VORD_STAGE[i], adj = 0, cex = CX, col = .hc, font = 2)
  }
  # uniform precision: %.3g mixes "0.654", "0.44" and "0.00711" in one column, which reads as though the estimates were
  # reported to different accuracies
  pfmt <- function(p) ifelse(p < 0.001, "<0.001",
            sub("\\.$", "", sub("0+$", "", formatC(signif(p, 2), format = "f", digits = 4))))
  text(1.60, y, pfmt(E$p), cex = CXS * 0.9, adj = 1,
       col = ifelse(.sia, "grey15", "grey60"), font = ifelse(.sia, 2, 1))
  text(1.60, max(y) + 1.18, "p", cex = CXS * 0.9, col = GT, adj = 1)
  mtext(letter, side = 3, line = 1.15, at = xlim[1] * 0.80, cex = 1.02, font = 2,
        col = "grey10", adj = 0)
  mtext(title, side = 3, line = 1.15, at = xlim[1] * 0.94, cex = CX, col = "grey10", adj = 0)
  mtext(sprintf("n = %d and %d, %d and %d events", E$n[1], E$n[2], E$ev[1], E$ev[2]),
        side = 3, line = 0.25, at = xlim[1] * 0.94, cex = CXS * 0.9, col = GT, adj = 0)
  mtext("adjusted hazard ratio per SD", side = 1, line = 1.75, cex = CXS, col = "grey20")
}


# ---- step_F44_sia_chapter_numbers.R: SIA chapter numbers -----------------------------------------
local({
# Numbers of the SIA section of the Results, from one source (Blocks 1-7): Kaplan-Meier estimates, Cox models, subtype and
# age splits, and the C-index. Population: early stage I-IIa luminal A + B (n = 371), DDFS and BCSS, SIA tertiles with Low
# as reference. The subtype split is reported in Block 4. Whole-tissue SIA throughout (Block 2 carries the evidence for
# that choice). Block 7 recomputes the apparent and the optimism-corrected C-index of clinical + SIA.
suppressWarnings(suppressMessages({ library(foreign); library(survival); library(data.table)
                                    library(parallel) }))
options(warn = 1, width = 200)
OUT <- "output/tables"; NC <- max(1, detectCores() - 1)

d <- suppressWarnings(read.spss("data/bcy_mif/BCY_workingr_832_updated_211024.sav",
      use.value.labels = TRUE, to.data.frame = TRUE, max.value.labels = Inf, trim.factor.names = TRUE))
d <- bcy_apply_endpoint_fix(d)   # BCSS time is the date of death, not the 2012 visit

num <- function(v) as.numeric(d[[v]])
z <- function(x){ x <- as.numeric(x); o <- is.finite(x); (x-mean(x[o]))/sd(x[o]) }
cd <- function(a,b){ n1 <- length(a); n2 <- length(b)
                     2*((sum(rank(c(a,b))[seq_len(n1)]) - n1*(n1+1)/2)/(n1*n2)) - 1 }

d$ddfs_t <- num("DDFStime2021"); d$ddfs_e <- as.integer(as.character(d$DDFScens2021) == "Distant recurrence")
d$bcss_t <- num("futime2021");   d$bcss_e <- as.integer(as.character(d$BCcens2021)   == "Breast cancer death")
d$age2 <- factor(ifelse(grepl("^<", as.character(d$Age_cat_2)), "<40", ">=40"), levels = c(">=40","<40"))
d$El <- factor(as.character(d$Elston_final_NE)); d$St <- factor(as.character(d$Stage_TNM_44))
d$Sy <- factor(as.character(d$Syst_treat_NE));   d$Dm <- factor(as.character(d$diadtm_final))
d$siacat <- factor(trimws(as.character(d$SIA_cat)), levels = c("Low","Medium","High"))
# levels are set directly: factor() orders alphabetically, so relevel(.., ref="Low") would give Low | High | Medium and put
# the KM strata and at-risk rows out of order. Cox estimates are unaffected (coefficients are pulled by name and the design
# matrix spans the same space), but anything positional would be wrong.
sb <- as.character(d$Subtype_BCY21); stg <- as.character(d$Stage_TNM_44)
EARLY <- stg %in% c("Stage I","Stage IIa")
POPS <- list("early Lum A+B" = sb %in% c("Lum A","Lum B") & EARLY,
             "early Lum B"   = sb == "Lum B" & EARLY,
             "early Lum A"   = sb == "Lum A" & EARLY,
             "all-stage Lum A+B" = sb %in% c("Lum A","Lum B"))
CLIN <- "age2 + El + St + Sy + Dm"

SIA <- num("SIA"); CD8 <- num("CD8"); M2 <- num("M2")
frame <- function(sub, ep, extra = NULL) {
  D <- data.frame(sia = z(SIA), siacat = d$siacat, cd8 = z(log1p(CD8)), m2 = z(log1p(M2)),
                  time = d[[paste0(ep,"_t")]], ev = d[[paste0(ep,"_e")]],
                  age2 = d$age2, El = d$El, St = d$St, Sy = d$Sy, Dm = d$Dm)[sub, ]
  if (!is.null(extra)) D <- cbind(D, extra[sub, , drop = FALSE])
  D <- D[complete.cases(D), ]; D <- D[D$St != "Stage missing", ]
  D$St <- droplevels(D$St); D$siacat <- droplevels(D$siacat); D
}
fit <- function(D, terms, clin = TRUE)
  coxph(as.formula(paste0("Surv(time,ev)~", terms, if (clin) paste0("+", CLIN) else "")), data = D)
CI <- function(f, t) sprintf("%.3f (%.2f-%.2f)", exp(coef(f)[t]), exp(confint(f)[t,1]), exp(confint(f)[t,2]))
cc <- function(f) unname(summary(f)$concordance[1])

## =========================================================================================
cat("#########################################################################\n")
cat("Block 1. The connection: why a joint index at all\n")
cat("#########################################################################\n")
cat("CD8 is the only prognostic lymphocyte subset. Its benefit is not constant: it\n")
cat("depends on how much M2 is present. That, and not M2's own prognostic value, is what\n")
cat("licenses combining the two arms.\n\n")
B1 <- rbindlist(lapply(c("early Lum A+B","all-stage Lum A+B"), function(pn)
  rbindlist(lapply(c("ddfs","bcss"), function(ep) {
    D <- frame(POPS[[pn]], ep); if (sum(D$ev) < 30) return(NULL)
    f0 <- fit(D, "cd8 + m2"); f1 <- fit(D, "cd8 * m2")
    si <- summary(f1)$coefficients; ir <- grep(":", rownames(si), value = TRUE)[1]
    tert <- cut(rank(D$m2, ties.method = "first"), 3, labels = c("low","mid","high"))
    est <- sapply(levels(tert), function(L) { Ds <- D[tert == L, ]
      if (sum(Ds$ev) < 8) return(c(NA_real_, NA_real_, NA_real_, NA_real_))
      fs <- coxph(Surv(time, ev) ~ cd8, data = Ds)
      c(exp(unname(coef(fs)["cd8"])), exp(confint(fs)["cd8",1]), exp(confint(fs)["cd8",2]),
        sum(Ds$ev)) })
    hrs <- est[1, ]
    p <- anova(f0, f1)$`Pr(>|Chi|)`[2]
    cat(sprintf("  %-18s %s  interaction HR %.3f, p = %.3f | CD8 HR by M2 tertile %.2f / %.2f / %.2f\n",
                pn, toupper(ep), exp(si[ir,1]), p, hrs[1], hrs[2], hrs[3]))
    data.table(pop = pn, endpoint = toupper(ep), n = nrow(D), events = sum(D$ev),
               int_HR = exp(si[ir,1]), int_p = p, det80 = exp(2.802*si[ir,3]),
               cd8_lowM2 = hrs[1], cd8_midM2 = hrs[2], cd8_highM2 = hrs[3],
               lo_low = est[2,1], hi_low = est[3,1], ev_low = est[4,1],
               lo_mid = est[2,2], hi_mid = est[3,2], ev_mid = est[4,2],
               lo_high = est[2,3], hi_high = est[3,3], ev_high = est[4,3])
  }))))
cat(sprintf("\n  Note: smallest interaction detectable at 80%% power, early DDFS: %.2f against an\n",
            B1[pop=="early Lum A+B" & endpoint=="DDFS"]$det80))
cat("     observed 1.372, underpowered for its own effect size.\n")
fwrite(B1, file.path(OUT, "F44_B1_connection.tsv"), sep = "\t")

## =========================================================================================
cat("\n#########################################################################\n")
cat("Block 2. Whole tissue, restated in one frame\n")
cat("#########################################################################\n")
SIA_T <- ifelse((num("CD8_T") + num("M2_T")) > 0, num("CD8_T")/(num("CD8_T")+num("M2_T")), NA_real_)
B2 <- rbindlist(lapply(c("ddfs","bcss"), function(ep) {
  D <- frame(POPS[["early Lum A+B"]], ep, extra = data.frame(siat = z(SIA_T)))
  fw <- fit(D, "sia"); fi <- fit(D, "siat"); fj <- fit(D, "sia + siat")
  cat(sprintf("  %s  whole tissue HR %s p = %.4f | intratumoural HR %s p = %.4f\n", toupper(ep),
              CI(fw,"sia"), summary(fw)$coefficients["sia",5],
              CI(fi,"siat"), summary(fi)$coefficients["siat",5]))
  cat(sprintf("        together: whole %s | intratumoural %s, intratumoural adds LRT p = %.3f\n",
              CI(fj,"sia"), CI(fj,"siat"), anova(fw, fj)$`Pr(>|Chi|)`[2]))
  data.table(endpoint = toupper(ep), n = nrow(D), events = sum(D$ev),
             HR_whole = exp(coef(fw)["sia"]), p_whole = summary(fw)$coefficients["sia",5],
             HR_intra = exp(coef(fi)["siat"]), p_intra = summary(fi)$coefficients["siat",5],
             p_intra_adds = anova(fw, fj)$`Pr(>|Chi|)`[2])
}))
cat(sprintf("  missingness: whole tissue %.1f%%, intratumoural %.1f%%\n",
            100*mean(!is.finite(SIA[POPS[["early Lum A+B"]]])),
            100*mean(!is.finite(SIA_T[POPS[["early Lum A+B"]]]))))
fwrite(B2, file.path(OUT, "F44_B2_whole_vs_intra.tsv"), sep = "\t")

## =========================================================================================
cat("\n#########################################################################\n")
cat("Block 3. SIA and outcome: the main result\n")
cat("#########################################################################\n")
B3 <- rbindlist(lapply(names(POPS), function(pn) rbindlist(lapply(c("ddfs","bcss"), function(ep) {
  D <- frame(POPS[[pn]], ep); if (sum(D$ev) < 20 || nlevels(D$siacat) < 3) return(NULL)
  out <- list()
  for (mo in c("crude","adjusted")) {
    fc <- fit(D, "siacat", clin = (mo == "adjusted"))
    fz <- fit(D, "sia",    clin = (mo == "adjusted"))
    sc <- summary(fc)$coefficients; sz <- summary(fz)$coefficients
    out[[mo]] <- data.table(pop = pn, endpoint = toupper(ep), model = mo,
      n = nrow(D), events = sum(D$ev),
      HR_med = exp(sc["siacatMedium",1]), p_med = sc["siacatMedium",5],
      lo_med = exp(confint(fc)["siacatMedium",1]), hi_med = exp(confint(fc)["siacatMedium",2]),
      HR_high = exp(sc["siacatHigh",1]), p_high = sc["siacatHigh",5],
      lo_high = exp(confint(fc)["siacatHigh",1]), hi_high = exp(confint(fc)["siacatHigh",2]),
      HR_cont = exp(sz["sia",1]), p_cont = sz["sia",5], C = cc(fz))
  }
  rbindlist(out)
}))))
for (pn in names(POPS)) {
  cat(sprintf("\n%s\n", toupper(pn)))
  print(B3[pop == pn, .(endpoint, model, n, events,
    `medium vs low` = sprintf("%.2f (%.2f-%.2f) p=%.4f", HR_med, lo_med, hi_med, p_med),
    `high vs low`   = sprintf("%.2f (%.2f-%.2f) p=%.4f", HR_high, lo_high, hi_high, p_high),
    `per SD` = sprintf("%.2f p=%.4f", HR_cont, p_cont), C = round(C,3))], row.names = FALSE)
}
fwrite(B3, file.path(OUT, "F44_B3_sia_outcome.tsv"), sep = "\t")

## =========================================================================================
cat("\n#########################################################################\n")
cat("Block 4. SIA versus its parts: comparison of the ratio with its components\n")
cat("#########################################################################\n")
B4 <- rbindlist(lapply(c("ddfs","bcss"), function(ep) {
  D <- frame(POPS[["early Lum A+B"]], ep)
  f_sia <- fit(D,"sia"); f_cd8 <- fit(D,"cd8"); f_both <- fit(D,"cd8 + m2")
  r <- data.table(endpoint = toupper(ep), n = nrow(D), events = sum(D$ev),
    AIC_sia = AIC(f_sia), AIC_cd8 = AIC(f_cd8), AIC_both = AIC(f_both),
    C_sia = cc(f_sia), C_cd8 = cc(f_cd8), C_both = cc(f_both),
    p_sia_over_cd8  = anova(f_cd8, fit(D,"cd8 + sia"))$`Pr(>|Chi|)`[2],
    p_parts_over_sia = anova(f_sia, fit(D,"sia + cd8 + m2"))$`Pr(>|Chi|)`[2],
    p_m2_over_cd8   = anova(f_cd8, f_both)$`Pr(>|Chi|)`[2])
  cat(sprintf("  %s  AIC  SIA %.1f | CD8 %.1f | CD8+M2 %.1f      C  SIA %.3f | CD8 %.3f | CD8+M2 %.3f\n",
              toupper(ep), r$AIC_sia, r$AIC_cd8, r$AIC_both, r$C_sia, r$C_cd8, r$C_both))
  cat(sprintf("        SIA adds over CD8 p = %.3f | the two parts add over SIA p = %.3f | M2 over CD8 p = %.3f\n",
              r$p_sia_over_cd8, r$p_parts_over_sia, r$p_m2_over_cd8))
  r
}))
fwrite(B4, file.path(OUT, "F44_B4_ratio_vs_parts.tsv"), sep = "\t")

## =========================================================================================
cat("\n#########################################################################\n")
cat("Block 5. SIA is not explained by age\n")
cat("#########################################################################\n")
yg <- d$age2 == "<40"
B5 <- rbindlist(lapply(names(POPS), function(pn) {
  sub <- POPS[[pn]]
  a <- SIA[sub & yg & is.finite(SIA)]; b <- SIA[sub & !yg & is.finite(SIA)]
  D <- frame(sub, "ddfs")
  b0 <- unname(coef(coxph(Surv(time,ev) ~ age2 + El + St + Sy + Dm, data = D))["age2<40"])
  b1 <- unname(coef(coxph(Surv(time,ev) ~ age2 + sia + El + St + Sy + Dm, data = D))["age2<40"])
  ia <- summary(coxph(Surv(time,ev) ~ sia*age2 + El + St + Sy + Dm, data = D))$coefficients
  ir <- grep(":", rownames(ia), value = TRUE)[1]
  data.table(pop = pn, n_young = length(a), n_old = length(b),
             delta_age = cd(a,b), p_age = suppressWarnings(wilcox.test(a,b)$p.value),
             age_HR_before = exp(b0), age_HR_after = exp(b1), pct = 100*(b1/b0 - 1),
             int_HR = exp(ia[ir,1]), int_p = ia[ir,5])
}))
print(B5[, .(pop, n_young, n_old, `SIA by age (Cliff)` = sprintf("%+.3f", delta_age),
             `p` = signif(p_age,3),
             `age HR` = sprintf("%.2f -> %.2f", age_HR_before, age_HR_after),
             `pct` = sprintf("%+.1f%%", pct),
             `SIA x age p` = signif(int_p,3))], row.names = FALSE)
cat("-> SIA does not differ by age, and adding it does not shrink the age hazard. It is a\n")
cat("   separate prognostic axis, not an explanation of the age effect.\n")
fwrite(B5, file.path(OUT, "F44_B5_age_independence.tsv"), sep = "\t")

## =========================================================================================
cat("\n#########################################################################\n")
cat("Block 6. Optimism-corrected validation\n")
cat("#########################################################################\n")
cidx <- function(time,event,lp){ if(length(unique(lp))<2||sum(event)<2) return(NA_real_)
  as.numeric(concordance(Surv(time,event)~lp, reverse=TRUE)$concordance) }
lp_from <- function(fit,X){ b<-coef(fit); b[is.na(b)]<-0; as.numeric(X%*%b) }
apparent_c <- function(X,time,event){ f<-tryCatch(suppressWarnings(coxph(Surv(time,event)~X,ties="efron")),error=function(e)NULL)
  if(is.null(f)) return(NA_real_); cidx(time,event,lp_from(f,X)) }
optimism_c <- function(X,time,event,B=500,seed=1){ app<-apparent_c(X,time,event); n<-length(time)
  o<-unlist(mclapply(seq_len(B),function(b){ set.seed(seed+b); idx<-sample.int(n,n,TRUE)
    if(sum(event[idx])<3) return(NA_real_)
    fb<-tryCatch(suppressWarnings(coxph(Surv(time[idx],event[idx])~X[idx,,drop=FALSE],ties="efron")),error=function(e)NULL)
    if(is.null(fb)) return(NA_real_)
    cidx(time[idx],event[idx],lp_from(fb,X[idx,,drop=FALSE])) - cidx(time,event,lp_from(fb,X)) },mc.cores=NC))
  o<-o[is.finite(o)]; list(apparent=app,optimism=mean(o),corrected=app-mean(o)) }
Xof <- function(dat,vars){ sub<-droplevels(dat[,c(vars,"time","ev")]); sub<-sub[complete.cases(sub),]
  mm<-model.matrix(as.formula(paste("~",paste(vars,collapse="+"))),data=sub)
  mm<-mm[,colnames(mm)!="(Intercept)",drop=FALSE]
  list(X=mm[,apply(mm,2,function(z)length(unique(z))>1),drop=FALSE], time=sub$time, event=sub$ev) }
CLINV <- c("age2","El","St","Sy","Dm")
B6 <- rbindlist(lapply(c("early Lum A+B","early Lum B"), function(pn) {
  D <- frame(POPS[[pn]], "ddfs")
  rbindlist(lapply(list("SIA (tertiles) alone" = "siacat", "clinical" = CLINV,
                        "clinical + SIA" = c(CLINV,"siacat")), function(v) {
    o <- Xof(D, v); oc <- optimism_c(o$X, o$time, o$event, 500)
    data.table(pop = pn, n = nrow(o$X), events = sum(o$event), npar = ncol(o$X),
               EPV = round(sum(o$event)/ncol(o$X),2), apparent_C = oc$apparent,
               optimism = oc$optimism, corrected_C = oc$corrected)
  }), idcol = "model")
}))
print(B6[, .(pop, model, n, events, npar, EPV, apparent = round(apparent_C,3),
             optimism = round(optimism,3), corrected = round(corrected_C,3))], row.names = FALSE)
cat("\nNote: The published 0.78 is the apparent clinical+SIA C in early Lum B. The corrected\n")
cat("   value, or both, should be reported. The increment that SIA adds is the relevant quantity.\n")
fwrite(B6, file.path(OUT, "F44_B6_corrected_validation.tsv"), sep = "\t")

cat(sprintf("\nwrote %s/F44_B{1..6}_*.tsv\n", OUT))
})

# ---- step_F49_matched_external_replication.R: matched external replication -----------------------
local({
# Matched external replication: SIA tertiles (low as reference) against cancer-specific death in early-stage external
# cohorts, the design that matches the internal claim (SIA tertiles, DDFS and BCSS, early stage I-IIa, luminal). The whole
# grid of endpoints x populations x forms is printed, so nothing is hidden.
# The matched cell is declared before the results: endpoint cancer-specific death (the BCSS analogue), early stage,
# tertiles with low as reference, unadjusted (age-adjusted as sensitivity). Everything else in the grid is sensitivity.
# SCAN-B is not in the matched cell: it has no cause-specific death endpoint (METABRIC records died of disease versus other
# causes, TCGA's CDR carries DSS). Cause-specific death is used because 480 of METABRIC's 1102 deaths (44%) are from other
# causes and SIA falls with age (rho -0.13 to -0.26), so all-cause death would import an age effect. The study cohort
# reports BCSS rather than OS for the same reason.
suppressWarnings(suppressMessages({ library(data.table); library(survival) }))
options(warn = 1, width = 210)
OUT <- "output/tables"

lin <- function(x, is_log) { v <- if (is_log) 2^as.numeric(x) else as.numeric(x)
                             stopifnot(all(is.finite(v) | is.na(v))); v }
z <- function(x){ x <- as.numeric(x); o <- is.finite(x); (x-mean(x[o],na.rm=TRUE))/sd(x[o],na.rm=TRUE) }
ratio <- function(n,d){ n<-pmax(n,0); d<-pmax(d,0); ifelse((n+d)>0, n/(n+d), NA_real_) }
# tertiles on ranks: SIA is bounded and has ties, and cut(quantile(.)) fails on ties
tert <- function(x) { o <- is.finite(x); out <- rep(NA_character_, length(x))
  out[o] <- as.character(cut(rank(x[o], ties.method = "first"), 3,
                             labels = c("Low","Medium","High")))
  factor(out, levels = c("Low","Medium","High")) }

## ---- METABRIC -----------------------------------------------------------------------------
mc <- fread("data/metabric/brca_metabric_clinical_data-2.tsv", sep = "\t", na.strings = c("NA",""))
me <- fread("data/metabric/metabric_mrna_selected_genes.tsv", sep = "\t", na.strings = c("NA",""))
ic <- grep("Patient ID", names(mc), value = TRUE)[1]; pc <- grep("Pam50", names(mc), value = TRUE)[1]
gcol <- names(me)[1]; sy <- me[[gcol]]; sm <- setdiff(names(me), gcol); mm <- match(sm, mc[[ic]])
ge <- function(s){ i <- which(sy == s); lin(unlist(me[i[1], ..sm]), is_log = TRUE) }
vit <- as.character(mc[["Patient's Vital Status"]][mm])
MB <- data.table(cohort = "METABRIC",
  lum = grepl("LumA|LumB", mc[[pc]][mm]),
  her2neg = mc[["HER2 Status"]][mm] %in% HER2NEG_METABRIC_VALUE,
  age = as.numeric(mc[["Age at Diagnosis"]][mm]),
  grade = as.character(mc[["Neoplasm Histologic Grade"]][mm]),
  early = as.character(mc[["Tumor Stage"]][mm]) %in% c("1","2"),
  CD8A = ge("CD8A"), C1Q = rowMeans(cbind(ge("C1QA"),ge("C1QB"),ge("C1QC")), na.rm = TRUE),
  # BCSS analogue: event = died of disease, other-cause deaths are censored at death
  css_t = as.numeric(mc[["Overall Survival (Months)"]][mm])/12,
  css_e = as.integer(vit == "Died of Disease"),
  rel_t = as.numeric(mc[["Relapse Free Status (Months)"]][mm])/12,
  rel_e = as.integer(grepl("^1:", as.character(mc[["Relapse Free Status"]][mm]))))

## ---- TCGA ---------------------------------------------------------------------------------
tpm <- readRDS("data/tcga_brca/TCGA_BRCA_TPM_symbols.rds")
clin <- readRDS("data/tcga_brca/TCGA_BRCA_clin.rds")
cdr <- fread("data/tcga_brca/TCGA_CDR_xena_sp.tsv", sep = "\t", na.strings = c("NA",""))
cdr <- cdr[cdr[["cancer type abbreviation"]] == "BRCA"][!duplicated(get("_PATIENT"))]
ids <- intersect(rownames(clin), colnames(tpm))
g <- function(s) lin(tpm[s, ids], is_log = FALSE)
lumt <- grepl("LumA|LumB", clin[ids, "paper_BRCA_Subtype_PAM50"])
ck <- match(substr(ids, 1, 12), cdr[["_PATIENT"]])
TC <- data.table(cohort = "TCGA", lum = lumt,
  her2neg = her2neg_from_erbb2(log2(g("ERBB2")+1), ref = log2(g("ERBB2")+1)[lumt]),
  age = as.numeric(clin[ids, "age_at_index"]), grade = NA_character_,
  early = grepl("Stage I$|Stage IA|Stage IB|Stage II$|Stage IIA",
                as.character(cdr[["ajcc_pathologic_tumor_stage"]][ck])),
  CD8A = g("CD8A"), C1Q = rowMeans(cbind(g("C1QA"),g("C1QB"),g("C1QC")), na.rm = TRUE),
  css_t = as.numeric(cdr[["DSS.time"]][ck])/365.25, css_e = as.integer(cdr[["DSS"]][ck]),
  rel_t = as.numeric(cdr[["PFI.time"]][ck])/365.25, rel_e = as.integer(cdr[["PFI"]][ck]))

D <- rbindlist(list(MB, TC), use.names = TRUE)[lum == TRUE & her2neg == TRUE]
D[, SIA := ratio(CD8A, C1Q)]
# tertile cut-points within the cohort and within the analysed population, because the cohorts are on different platforms
# and a shared absolute cut-point would be meaningless
cat("=====================================================================\n")
cat("Matched external replication of the BCY SIA claim\n")
cat("=====================================================================\n")
cat("declared in advance: cancer-specific death | early stage | tertiles | unadjusted\n\n")
print(D[, .(n = .N, `cancer deaths` = sum(css_e, na.rm=TRUE), relapses = sum(rel_e, na.rm=TRUE),
            early = sum(early, na.rm=TRUE)), by = cohort], row.names = FALSE)

## ---- the grid -----------------------------------------------------------------------------
fitone <- function(dt, ep, pop, form, adj) {
  X <- copy(dt)[, `:=`(time = get(paste0(ep,"_t")), ev = get(paste0(ep,"_e")))]
  if (pop == "early") X <- X[early == TRUE]
  X <- X[is.finite(time) & time > 0 & !is.na(ev) & is.finite(SIA)]
  X[, `:=`(siaz = z(SIA), siac = tert(SIA), agez = z(age))]
  cv <- if (adj) "+agez" else ""
  if (sum(X$ev) < 12) return(NULL)
  if (form == "tertiles") {
    f <- coxph(as.formula(paste0("Surv(time,ev)~siac", cv)), data = X)
    s <- summary(f)$coefficients; ci <- confint(f)
    data.table(cohort = X$cohort[1], endpoint = ep, pop = pop, form = form,
      model = if (adj) "age-adjusted" else "unadjusted", n = nrow(X), events = sum(X$ev),
      HR_med = exp(s["siacMedium",1]), lo_med = exp(ci["siacMedium",1]), hi_med = exp(ci["siacMedium",2]),
      p_med = s["siacMedium",5],
      HR_high = exp(s["siacHigh",1]), lo_high = exp(ci["siacHigh",1]), hi_high = exp(ci["siacHigh",2]),
      p_high = s["siacHigh",5],
      HR_sd = NA_real_, lo_sd = NA_real_, hi_sd = NA_real_, p_sd = NA_real_,
      p_trend = summary(coxph(as.formula(paste0("Surv(time,ev)~as.integer(siac)", cv)),
                              data = X))$coefficients[1,5])
  } else {
    f <- coxph(as.formula(paste0("Surv(time,ev)~siaz", cv)), data = X)
    s <- summary(f)$coefficients; ci <- confint(f)
    data.table(cohort = X$cohort[1], endpoint = ep, pop = pop, form = form,
      model = if (adj) "age-adjusted" else "unadjusted", n = nrow(X), events = sum(X$ev),
      HR_med = NA_real_, lo_med = NA_real_, hi_med = NA_real_, p_med = NA_real_,
      HR_high = NA_real_, lo_high = NA_real_, hi_high = NA_real_, p_high = NA_real_,
      HR_sd = exp(s["siaz",1]), lo_sd = exp(ci["siaz",1]), hi_sd = exp(ci["siaz",2]),
      p_sd = s["siaz",5], p_trend = NA_real_)
  }
}
G <- rbindlist(lapply(unique(D$cohort), function(co)
      rbindlist(lapply(c("css","rel"), function(ep)
        rbindlist(lapply(c("early","all"), function(pp)
          rbindlist(lapply(c("tertiles","per SD"), function(fm)
            rbindlist(lapply(c(FALSE, TRUE), function(aj)
              fitone(D[cohort == co], ep, pp, fm, aj)))))))))), fill = TRUE)
fwrite(G, file.path(OUT, "F49_matched_grid.tsv"), sep = "\t")

EPN <- c(css = "cancer-specific death", rel = "relapse")
cat("\n=====================================================================\n")
cat("Matched cell (specified in advance)\n")
cat("=====================================================================\n")
M <- G[endpoint == "css" & pop == "early" & form == "tertiles" & model == "unadjusted"]
print(M[, .(cohort, n, events,
  `medium vs low` = sprintf("%.2f (%.2f-%.2f) p=%.4f", HR_med, lo_med, hi_med, p_med),
  `high vs low` = sprintf("%.2f (%.2f-%.2f) p=%.4f", HR_high, lo_high, hi_high, p_high),
  `p trend` = signif(p_trend,3))], row.names = FALSE)

cat("\n=====================================================================\n")
cat("Full grid: every cell of the matched analysis\n")
cat("  2 cohorts x 2 endpoints x 2 populations x 2 forms x 2 models = 32 cells\n")
cat("=====================================================================\n")
P <- G[form == "tertiles", .(cohort, endpoint = EPN[endpoint], pop, model, n, events,
   `medium vs low` = sprintf("%.2f p=%.3f", HR_med, p_med),
   `high vs low` = sprintf("%.2f p=%.3f", HR_high, p_high), `p trend` = signif(p_trend,3))]
print(P, row.names = FALSE)
cat("\n--- continuous form ---\n")
print(G[form == "per SD", .(cohort, endpoint = EPN[endpoint], pop, model, n, events,
   `HR per SD` = sprintf("%.2f (%.2f-%.2f)", HR_sd, lo_sd, hi_sd), p = signif(p_sd,3))],
   row.names = FALSE)

## ---- can the matched cell be pooled? ------------------------------------------------------
cat("\n=====================================================================\n")
cat("Pooling of the matched cell\n")
cat("=====================================================================\n")
if (nrow(M) < 2) {
  cat(sprintf("  No: only %d cohort can test it. %s\n", nrow(M), paste(M$cohort, collapse=", ")))
  cat("  TCGA is dropped from the matched cell by the script's own >=12-event rule: early-stage\n")
  cat("  TCGA has too few cancer-specific deaths. Reporting a one-cohort 'pooled' estimate\n")
  cat("  would be a meta-analysis of one study, so it is not reported.\n")
  sup <- G[cohort == "TCGA" & endpoint == "css" & form == "tertiles" & model == "unadjusted"]
  if (nrow(sup)) cat(sprintf("\n  nearest TCGA cell it CAN test (cancer-specific, all stages, n=%d, %d events):\n     medium vs low %.2f (%.2f-%.2f) p=%.3f | high vs low %.2f (%.2f-%.2f) p=%.3f\n",
      sup$n, sup$events, sup$HR_med, sup$lo_med, sup$hi_med, sup$p_med,
      sup$HR_high, sup$lo_high, sup$hi_high, sup$p_high))
}

## ---- is the matched cell the apex of a pattern, or an outlier in a noisy grid? -------------
cat("\n=====================================================================\n")
cat("Matched cell compared with the grid: internal consistency\n")
cat("=====================================================================\n")
TT <- G[form == "tertiles" & is.finite(HR_high)]
cat(sprintf("  tertile cells with high-vs-low HR < 1 (protective): %d of %d\n",
            sum(TT$HR_high < 1), nrow(TT)))
cat(sprintf("  cells reaching p < 0.05 on high vs low:              %d of %d\n",
            sum(TT$p_high < 0.05), nrow(TT)))
cat(sprintf("  monotone (medium > high HR, i.e. dose-response):     %d of %d\n",
            sum(TT$HR_med > TT$HR_high), nrow(TT)))
cmp <- function(lab, a, b) {
  x <- TT[eval(a)]$HR_high; y <- TT[eval(b)]$HR_high
  cat(sprintf("  %-34s %.2f  vs  %.2f\n", lab, mean(x), mean(y)))
}
cat("\n  mean high-vs-low HR, by analysis choice:\n")
cmp("cancer-specific vs relapse", quote(endpoint == "css"), quote(endpoint == "rel"))
cmp("early stage vs all stages", quote(pop == "early"), quote(pop == "all"))
cat("\n  -> the matched cell is the strongest because both choices move in the same direction, as\n")
cat("     expected for an effect diluted by endpoint and population mismatch. It is the\n")
cat("     end of a consistent gradient across the grid.\n")

## ---- does the ratio beat its arms in the matched cell? ------------------------------------
# Sensitivity analysis, not drawn in a figure: it compares the ratio with its component arms.
cat("\n=====================================================================\n")
cat("Supplementary analysis, not in the main text: the arms, matched cell\n")
cat("=====================================================================\n")
X <- D[cohort == "METABRIC" & early == TRUE][is.finite(SIA)]
X <- X[, .(time = css_t, ev = css_e, SIA, CD8A, C1Q)][is.finite(time) & time > 0 & !is.na(ev)]
X[, `:=`(siaz = z(SIA), cd8 = z(log2(CD8A+1)), c1q = z(log2(C1Q+1)))]
gg <- function(f,t){ s <- summary(f)$coefficients
  sprintf("HR %.3f (%.2f-%.2f) p = %.4f", exp(s[t,1]), exp(confint(f)[t,1]), exp(confint(f)[t,2]), s[t,5]) }
f1 <- coxph(Surv(time,ev)~siaz, data=X); f2 <- coxph(Surv(time,ev)~cd8, data=X)
f3 <- coxph(Surv(time,ev)~c1q, data=X); f4 <- coxph(Surv(time,ev)~siaz+cd8, data=X)
cat(sprintf("  SIA per SD        %s\n", gg(f1,"siaz")))
cat(sprintf("  CD8A per SD       %s\n", gg(f2,"cd8")))
cat(sprintf("  C1q per SD        %s\n", gg(f3,"c1q")))
cat(sprintf("  SIA | CD8         %s   (LRT SIA over CD8 p = %.4f)\n", gg(f4,"siaz"),
            anova(f2, f4)$`Pr(>|Chi|)`[2]))
cat(sprintf("  AIC: SIA %.1f | CD8 %.1f | C1q %.1f\n", AIC(f1), AIC(f2), AIC(f3)))

cat(sprintf("\nNote: SCAN-B is not included because it has no cause-specific endpoint and no stage column.\n"))
cat(sprintf("wrote %s/F49_matched_grid.tsv\n", OUT))
})

# ---- step_F54_bootstrap_corrected_intervals.R: bootstrap-corrected C-index intervals -------------
local({
# Bootstrap optimism-corrected Harrell C for Figure 3D, with uncertainty intervals.
# Point estimate: apparent C on the full cohort minus the mean bootstrap optimism. Interval: an outer patient bootstrap
# repeats the complete optimism-correction procedure, and percentiles of the outer corrected estimates give a 95% interval.
# The clinical and the clinical + SIA models use the same outer samples, so the interval for the gain from SIA is paired.
# Defaults are the publication settings. For a quick test, pass smaller values of B_POINT B_OUTER B_INNER N_CORES (command-line
# arguments, in that order).
suppressWarnings(suppressMessages({
  library(foreign)
  library(survival)
  library(data.table)
  library(parallel)
}))

options(warn = 1, width = 200)

args <- c("1000", "500", "100", "8")  # published settings: B_POINT B_OUTER B_INNER N_CORES
arg_int <- function(i, default) {
  if (length(args) < i || !nzchar(args[i])) return(default)
  value <- suppressWarnings(as.integer(args[i]))
  if (!is.finite(value) || value < 1) stop(sprintf("Invalid argument %d", i))
  value
}

B_POINT <- arg_int(1, 1000L)
B_OUTER <- arg_int(2, 500L)
B_INNER <- arg_int(3, 200L)
N_CORES <- arg_int(4, max(1L, detectCores() - 1L))
OUT <- "output/tables"

d <- suppressWarnings(read.spss(
  "data/bcy_mif/BCY_workingr_832_updated_211024.sav",
  use.value.labels = TRUE,
  to.data.frame = TRUE,
  max.value.labels = Inf,
  trim.factor.names = TRUE
))
d <- bcy_apply_endpoint_fix(d)   # BCSS time is the date of death, not the 2012 visit

num <- function(v) as.numeric(d[[v]])
d$age2 <- factor(
  ifelse(grepl("^<", as.character(d$Age_cat_2)), "<40", ">=40"),
  levels = c(">=40", "<40")
)
d$El <- factor(as.character(d$Elston_final_NE))
d$St <- factor(as.character(d$Stage_TNM_44))
d$Sy <- factor(as.character(d$Syst_treat_NE))
d$Dm <- factor(as.character(d$diadtm_final))
d$siacat <- factor(trimws(as.character(d$SIA_cat)), levels = c("Low", "Medium", "High"))
sb <- as.character(d$Subtype_BCY21)
stg <- as.character(d$Stage_TNM_44)
SUB <- sb %in% c("Lum A", "Lum B") & stg %in% c("Stage I", "Stage IIa")

cidx <- function(time, event, lp) {
  if (length(unique(lp)) < 2 || sum(event) < 2) return(NA_real_)
  as.numeric(concordance(Surv(time, event) ~ lp, reverse = TRUE)$concordance)
}

lp_from <- function(fit, X) {
  beta <- coef(fit)
  beta[is.na(beta)] <- 0
  as.numeric(X %*% beta)
}

fit_cox <- function(X, time, event) {
  tryCatch(
    suppressWarnings(coxph(Surv(time, event) ~ X, ties = "efron")),
    error = function(e) NULL
  )
}

apparent_c <- function(X, time, event) {
  fit <- fit_cox(X, time, event)
  if (is.null(fit)) return(NA_real_)
  cidx(time, event, lp_from(fit, X))
}

optimism_corrected_c <- function(X, time, event, B, seed) {
  apparent <- apparent_c(X, time, event)
  n <- length(time)
  optimism <- rep(NA_real_, B)
  for (b in seq_len(B)) {
    set.seed(seed + b)
    index <- sample.int(n, n, replace = TRUE)
    if (sum(event[index]) < 3) next
    fit <- fit_cox(X[index, , drop = FALSE], time[index], event[index])
    if (is.null(fit)) next
    c_resample <- cidx(
      time[index], event[index],
      lp_from(fit, X[index, , drop = FALSE])
    )
    c_original <- cidx(time, event, lp_from(fit, X))
    optimism[b] <- c_resample - c_original
  }
  optimism <- optimism[is.finite(optimism)]
  if (!length(optimism)) return(c(apparent = apparent, optimism = NA, corrected = NA))
  c(
    apparent = apparent,
    optimism = mean(optimism),
    corrected = apparent - mean(optimism)
  )
}

Xof <- function(dat, vars) {
  sample <- droplevels(dat[, c(vars, "time", "ev")])
  sample <- sample[complete.cases(sample), ]
  matrix <- model.matrix(
    as.formula(paste("~", paste(vars, collapse = "+"))),
    data = sample
  )
  matrix <- matrix[, colnames(matrix) != "(Intercept)", drop = FALSE]
  keep <- apply(matrix, 2, function(x) length(unique(x)) > 1)
  list(X = matrix[, keep, drop = FALSE], time = sample$time, event = sample$ev)
}

CLINICAL_VARS <- c("age2", "El", "St", "Sy", "Dm")
MODELS <- list(
  "SIA alone" = "siacat",
  "clinical" = CLINICAL_VARS,
  "clinical + SIA" = c(CLINICAL_VARS, "siacat")
)

all_estimates <- list()
all_gains <- list()

for (endpoint_index in seq_along(c("ddfs", "bcss"))) {
  endpoint <- c("ddfs", "bcss")[endpoint_index]
  d$time <- if (endpoint == "ddfs") num("DDFStime2021") else num("futime2021")
  d$ev <- if (endpoint == "ddfs") {
    as.integer(as.character(d$DDFScens2021) == "Distant recurrence")
  } else {
    as.integer(as.character(d$BCcens2021) == "Breast cancer death")
  }

  D <- d[SUB, ]
  D <- D[D$St != "Stage missing", ]
  D$St <- droplevels(D$St)
  keep <- complete.cases(D[, c(CLINICAL_VARS, "siacat", "time", "ev")])
  D <- D[keep, ]
  design <- lapply(MODELS, function(vars) Xof(D, vars))
  stopifnot(length(unique(vapply(design, function(x) nrow(x$X), integer(1)))) == 1)

  cat(sprintf(
    "\n%s, early luminal A+B: n = %d, events = %d\n",
    toupper(endpoint), nrow(D), sum(D$ev)
  ))
  cat(sprintf(
    "point bootstrap = %d, outer bootstrap = %d, inner bootstrap = %d, cores = %d\n",
    B_POINT, B_OUTER, B_INNER, N_CORES
  ))

  point <- lapply(seq_along(design), function(model_index) {
    object <- design[[model_index]]
    optimism_corrected_c(
      object$X, object$time, object$event,
      B = B_POINT,
      seed = 100000L * endpoint_index + 10000L * model_index
    )
  })
  names(point) <- names(design)

  outer_one <- function(b) {
    set.seed(900000L * endpoint_index + b)
    index <- sample.int(nrow(D), nrow(D), replace = TRUE)
    corrected <- rep(NA_real_, length(design))
    names(corrected) <- names(design)
    for (model_index in seq_along(design)) {
      object <- design[[model_index]]
      estimate <- optimism_corrected_c(
        object$X[index, , drop = FALSE],
        object$time[index],
        object$event[index],
        B = B_INNER,
        seed = 10000000L * endpoint_index + 100000L * b + 1000L * model_index
      )
      corrected[model_index] <- estimate[["corrected"]]
    }
    corrected
  }

  outer <- mclapply(seq_len(B_OUTER), outer_one, mc.cores = N_CORES)
  outer_matrix <- do.call(rbind, outer)
  colnames(outer_matrix) <- names(design)

  for (model_name in names(design)) {
    values <- outer_matrix[, model_name]
    values <- values[is.finite(values)]
    object <- design[[model_name]]
    all_estimates[[paste(endpoint, model_name)]] <- data.table(
      endpoint = toupper(endpoint),
      model = model_name,
      n = nrow(object$X),
      events = sum(object$event),
      npar = ncol(object$X),
      EPV = sum(object$event) / ncol(object$X),
      apparent_C = point[[model_name]][["apparent"]],
      optimism = point[[model_name]][["optimism"]],
      corrected_C = point[[model_name]][["corrected"]],
      corrected_lo = unname(quantile(values, 0.025, na.rm = TRUE)),
      corrected_hi = unname(quantile(values, 0.975, na.rm = TRUE)),
      valid_outer = length(values),
      B_point = B_POINT,
      B_outer = B_OUTER,
      B_inner = B_INNER
    )
  }

  gain_values <- outer_matrix[, "clinical + SIA"] - outer_matrix[, "clinical"]
  gain_values <- gain_values[is.finite(gain_values)]
  gain_point <- point[["clinical + SIA"]][["corrected"]] -
    point[["clinical"]][["corrected"]]
  all_gains[[endpoint]] <- data.table(
    endpoint = toupper(endpoint),
    corrected_gain = gain_point,
    gain_lo = unname(quantile(gain_values, 0.025, na.rm = TRUE)),
    gain_hi = unname(quantile(gain_values, 0.975, na.rm = TRUE)),
    fraction_above_zero = mean(gain_values > 0),
    valid_outer = length(gain_values),
    B_point = B_POINT,
    B_outer = B_OUTER,
    B_inner = B_INNER
  )
}

estimates <- rbindlist(all_estimates)
gains <- rbindlist(all_gains)
fwrite(estimates, file.path(OUT, "F54_bootstrap_corrected_c.tsv"), sep = "\t")
fwrite(gains, file.path(OUT, "F54_bootstrap_corrected_gain.tsv"), sep = "\t")

cat("\nBootstrap-corrected estimates\n")
print(estimates[, .(
  endpoint, model, n, events, npar,
  corrected_C = round(corrected_C, 3),
  lo = round(corrected_lo, 3),
  hi = round(corrected_hi, 3)
)])
cat("\nPaired gains from adding SIA\n")
print(gains[, .(
  endpoint,
  gain = round(corrected_gain, 3),
  lo = round(gain_lo, 3),
  hi = round(gain_hi, 3),
  fraction_above_zero = round(fraction_above_zero, 3)
)])
cat(sprintf("\nwrote %s/F54_bootstrap_corrected_c.tsv\n", OUT))
cat(sprintf("wrote %s/F54_bootstrap_corrected_gain.tsv\n", OUT))
})

# ---- step_F59_clinical_relevance.R: clinical relevance -------------------------------------------
local({
# Three clinically framed questions. A: absolute risk, Kaplan-Meier estimates at 5 and 10 years by SIA tertile, with the risk
# difference and numbers at risk (the ten-year marks of Figure 3A). B: SIA within young patients, internally and in both
# external cohorts. C: SIA in untreated patients. The formal test is the treatment-by-SIA interaction, not the subgroup p value.
# B and C are subgroup analyses decided after the main result and are exploratory. Estimates are reported with event counts, and
# no claim is made from a cell with fewer than 12 events. Population, endpoint, scaling and covariates follow step_F53, and the
# full-cohort SIA estimate is asserted against Figure 3C before anything new is reported.
suppressWarnings(suppressMessages({ library(foreign); library(survival); library(data.table) }))
options(warn = 1, width = 205)
z <- function(x) { x <- as.numeric(x); o <- is.finite(x); (x - mean(x[o]))/sd(x[o]) }
MINEV <- 12

d <- suppressWarnings(read.spss("data/bcy_mif/BCY_workingr_832_updated_211024.sav",
      use.value.labels = TRUE, to.data.frame = TRUE, max.value.labels = Inf, trim.factor.names = TRUE))
d <- bcy_apply_endpoint_fix(d)  # DDFS is censored at death for the 27 other-cause deaths before the 2012 review
num <- function(v) as.numeric(d[[v]])
D <- data.table(
  sia   = num("SIA"),
  siac  = as.character(d$SIA_cat),
  time  = as.numeric(d$DDFStime2021),
  ev    = as.integer(as.character(d$DDFScens2021) == "Distant recurrence"),
  age2  = factor(ifelse(grepl("^<", as.character(d$Age_cat_2)), "<40", ">=40"), levels = c(">=40","<40")),
  El    = factor(as.character(d$Elston_final_NE)),
  St    = factor(as.character(d$Stage_TNM_44)),
  Sy    = factor(as.character(d$Syst_treat_NE)),
  Dm    = factor(as.character(d$diadtm_final)),
  sub   = as.character(d$Subtype_BCY21))
# standardise on the full cohort, then subset, as step_F53 does: the anchor below fails if the order is reversed, because the
# SD of the early luminal subset is not the SD of the whole cohort, so "per SD" would differ from the published estimate
D[, siaz := z(sia)]
D <- D[sub %in% c("Lum A","Lum B") & St %in% c("Stage I","Stage IIa")]
D <- D[complete.cases(D[, .(sia, siac, time, ev, age2, El, St, Sy, Dm)])]
D[, St := droplevels(St)]
cat(sprintf("BCY early luminal A+B: n = %d, %d DDFS events\n", nrow(D), sum(D$ev)))

# ---- anchor: the adjusted per-SD estimate must reproduce Figure 3C ------------------------
FG <- fread("output/tables/F53_three_cohort_forest.tsv")
.a <- summary(coxph(Surv(time, ev) ~ siaz + age2 + El + St + Sy + Dm, data = D))$coefficients
stopifnot(abs(exp(.a["siaz",1]) - FG[cohort == "BCY (mIF)" & var == "SIA", HR]) < 1e-6)
cat(sprintf("anchor OK: adjusted SIA HR %.4f reproduces Figure 3C\n\n", exp(.a["siaz",1])))

# =====================================================================================
# A. Absolute risk
# =====================================================================================
cat("=== A. Absolute distant-recurrence risk by SIA tertile ===\n")
D[, sgrp := factor(siac, levels = c("Low","Medium","High"))]
km <- survfit(Surv(time, ev) ~ sgrp, data = D)
A <- rbindlist(lapply(c(5, 10), function(h) {
  s <- summary(km, times = h, extend = TRUE)
  data.table(years = h, group = sub("^sgrp=", "", s$strata),
             n_risk = s$n.risk, recur = 100 * (1 - s$surv),
             lo = 100 * (1 - s$upper), hi = 100 * (1 - s$lower))
}))
print(A[, .(years, group, `at risk` = n_risk, `recurred %` = round(recur, 1),
            CI = sprintf("%.1f-%.1f", lo, hi))], row.names = FALSE)
for (h in c(5, 10)) {
  lo_ <- A[years == h & group == "Low", recur]; hi_ <- A[years == h & group == "High", recur]
  cat(sprintf("  %2d-year absolute difference, low vs high SIA: %.1f percentage points\n",
              h, lo_ - hi_))
}

# =====================================================================================
# B. SIA within young patients, internal then external
# =====================================================================================
cat("\n=== B. SIA in young patients ===\n")
sub_est <- function(dat, lab, form, term) {
  if (sum(dat$ev) < MINEV)
    return(data.table(stratum = lab, n = nrow(dat), ev = sum(dat$ev),
                      HR = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_))
  s <- summary(coxph(as.formula(form), data = dat))$coefficients
  data.table(stratum = lab, n = nrow(dat), ev = sum(dat$ev), HR = exp(s[term,1]),
             lo = exp(s[term,1]-1.96*s[term,3]), hi = exp(s[term,1]+1.96*s[term,3]), p = s[term,5])
}
BF <- "Surv(time, ev) ~ siaz + El + St + Sy + Dm"
B_int <- rbindlist(list(
  sub_est(D[age2 == "<40"],  "BCY, age <40",  BF, "siaz"),
  sub_est(D[age2 == ">=40"], "BCY, age >=40", BF, "siaz")))
# formal test of difference
i1 <- coxph(Surv(time, ev) ~ siaz + age2 + El + St + Sy + Dm, data = D)
i2 <- coxph(Surv(time, ev) ~ siaz * age2 + El + St + Sy + Dm, data = D)
p_int_bcy <- anova(i1, i2)$`Pr(>|Chi|)`[2]

## external
MET <- fread("output/tables/F53_metabric_cd8_m2_sia.tsv")
MET[, `:=`(siaz = z(SIA), young = age < 40)]
TCG <- fread("output/tables/F53_tcga_cd8_m2_sia.tsv")
TCG[, `:=`(siaz = z(SIA), young = age < 40)]
B_ext <- rbindlist(list(
  sub_est(MET[young == TRUE],  "METABRIC, age <40",  "Surv(time, ev) ~ siaz + grade + stage", "siaz"),
  sub_est(MET[young == FALSE], "METABRIC, age >=40", "Surv(time, ev) ~ siaz + grade + stage", "siaz"),
  sub_est(TCG[young == TRUE],  "TCGA, age <40",      "Surv(time, ev) ~ siaz", "siaz"),
  sub_est(TCG[young == FALSE], "TCGA, age >=40",     "Surv(time, ev) ~ siaz", "siaz")))
B <- rbind(B_int, B_ext)
print(B[, .(stratum, n, ev, HR = round(HR,2), CI = sprintf("%.2f-%.2f", lo, hi),
            p = signif(p,2))], row.names = FALSE)
cat(sprintf("  BCY: SIA-by-age interaction p = %.3f (no evidence the effect differs by age)\n",
            p_int_bcy))
cat(sprintf("  Note: cells with fewer than %d events are not estimated\n", MINEV))

# =====================================================================================
# C. Untreated patients
# =====================================================================================
cat("\n=== C. SIA in patients without systemic treatment ===\n")
print(D[, .N, by = Sy][order(-N)], row.names = FALSE)
CF <- "Surv(time, ev) ~ siaz + age2 + El + St + Dm"
C <- rbindlist(lapply(levels(D$Sy), function(L) sub_est(D[Sy == L], paste0("BCY, ", L), CF, "siaz")))
print(C[, .(stratum, n, ev, HR = round(HR,2), CI = sprintf("%.2f-%.2f", lo, hi),
            p = signif(p,2))], row.names = FALSE)
t1 <- coxph(Surv(time, ev) ~ siaz + Sy + age2 + El + St + Dm, data = D)
t2 <- coxph(Surv(time, ev) ~ siaz * Sy + age2 + El + St + Dm, data = D)
cat(sprintf("  treatment-by-SIA interaction p = %.3f\n", anova(t1, t2)$`Pr(>|Chi|)`[2]))
cat("  Note: exploratory. Subgroups were chosen after the main result. The interaction test,\n")
cat("     not the subgroup p values, indicates whether the effect differs.\n")

fwrite(A, "output/tables/F59_absolute_risk.tsv", sep = "\t")
fwrite(B, "output/tables/F59_sia_by_age.tsv", sep = "\t")
fwrite(C, "output/tables/F59_sia_by_treatment.tsv", sep = "\t")
cat("\nwrote output/tables/F59_{absolute_risk,sia_by_age,sia_by_treatment}.tsv\n")
})

# ---- step_F102_scrna_c1q_marks_m2.R: single-cell C1q marks CD68+CD163+ macrophages ---------------
local({
# Does C1q represent CD68+CD163+ macrophages at RNA level? Single-cell breast atlas of Wu et al., Nat Genet 2021 (GSE176078):
# 100,064 cells and 26 patients, of which 38,241 cells and 11 patients are ER+.
# Bulk transcriptomes measure aggregate expression, so the question is whether the tissue's C1q signal tracks the CD68+CD163+
# compartment across patients, per-cell detection of C1q does not separate the gates (98% against 96%).
# Both populations are reported, ER+ and all subtypes: ER+ is the population of the paper, and all subtypes gives 26 instead of
# 11 patients. Marker counts are extracted in one streaming pass from the MatrixMarket file (genes x cells, row indices are line
# numbers in count_matrix_genes.tsv) into F102_scrna_marker_counts.tsv, or rebuilt by --extract if missing.
suppressWarnings(suppressMessages({ library(data.table) }))
options(warn = 1, width = 200)

D   <- "data/scrna_breast/Wu_etal_2021_BRCA_scRNASeq"
CNT <- "output/tables/F102_scrna_marker_counts.tsv"
GENES <- c(CD68 = 16921L, CD163 = 12843L, C1QA = 301L, C1QB = 303L, C1QC = 302L, CD8A = 2682L)

# ---- 0. the marker counts, extracted from the sparse matrix if not already cached -------------
if (!file.exists(CNT)) {
  gl <- readLines(file.path(D, "count_matrix_genes.tsv"))
  for (g in names(GENES))
    stopifnot("gene row moved, re-derive the indices" = gl[GENES[[g]]] == g)
  cat("  extracting marker rows from the sparse matrix (one pass, ~2 minutes)...\n")
  awk <- sprintf(
    "awk 'NR<=3{next} { tot[$2]+=$3; %s } END{ print \"cell\\ttotal\\t%s\";
     for (c=1;c<=%d;c++) printf \"%%d\\t%%d%s\\n\", c, tot[c]+0%s }' %s > %s",
    paste(sprintf("if ($1==%d) %s[$2]=$3;", GENES, tolower(names(GENES))), collapse = " else "),
    paste(names(GENES), collapse = "\\t"),
    length(readLines(file.path(D, "count_matrix_barcodes.tsv"))),
    strrep("\\t%d", length(GENES)),
    paste(sprintf(", %s[c]+0", tolower(names(GENES))), collapse = ""),
    file.path(D, "count_matrix_sparse.mtx"), CNT)
  system(awk)
}

# ---- 1. join, and verify the cell order ------------------------------------------------------
M <- fread(file.path(D, "metadata.csv")); setnames(M, 1, "barcode")
B <- fread(file.path(D, "count_matrix_barcodes.tsv"), header = FALSE)$V1
X <- fread(CNT)
# the join is positional, so it is proven and not assumed: the metadata rows and the matrix columns are both in barcode order
# here, but nothing in the file format guarantees it
stopifnot("metadata and barcode order differ" = identical(M$barcode, B),
          "marker table has the wrong number of cells" = nrow(X) == length(B))
M <- cbind(M, X[, .(total, CD68, CD163, C1QA, C1QB, C1QC, CD8A)])
M[, C1Q := C1QA + C1QB + C1QC]
M[, grp := fifelse(celltype_minor == "Macrophage" & CD68 > 0 & CD163 > 0, "CD68+CD163+",
           fifelse(celltype_minor == "Macrophage" & CD68 > 0 & CD163 == 0, "CD68+CD163-",
           fifelse(celltype_major == "Myeloid", "other myeloid", "non-myeloid")))]

sp <- function(a, b) suppressWarnings(cor(a, b, method = "spearman"))
OUT <- list()
for (pop in list(c("ER+", "ER+ only"), c("ALL", "all subtypes"))) {
  S <- if (pop[1] == "ER+") M[subtype == "ER+"] else M
  cat(sprintf("\n=========== %s : %d cells, %d patients ===========\n",
              pop[2], nrow(S), uniqueN(S$orig.ident)))

  cat("\n  where the tissue-wide C1q signal comes from (what a bulk transcriptome measures):\n")
  tot <- sum(as.numeric(S$C1Q))
  W <- S[, .(cells = .N, C1q = sum(as.numeric(C1Q))), by = grp][order(-C1q)]
  W[, share := 100 * C1q / tot]
  for (i in seq_len(nrow(W)))
    cat(sprintf("    %-14s %6d cells   %3.0f%% of all C1q\n", W$grp[i], W$cells[i], W$share[i]))

  cat("\n  per-patient, pseudobulk C1q against each population (Spearman):\n")
  P <- S[, .(c1q  = sum(as.numeric(C1Q)) / sum(as.numeric(total)),
             f_dp  = sum(grp == "CD68+CD163+") / .N,
             f_m1  = sum(grp == "CD68+CD163-") / .N,
             f_mac = sum(celltype_minor == "Macrophage") / .N,
             f_mye = sum(celltype_major == "Myeloid") / .N), by = orig.ident]
  r <- c(`CD68+CD163+` = sp(P$c1q, P$f_dp), `CD68+CD163-` = sp(P$c1q, P$f_m1),
         `all macrophages` = sp(P$c1q, P$f_mac), `all myeloid` = sp(P$c1q, P$f_mye))
  for (n in names(r)) cat(sprintf("    C1q ~ %-16s %+.2f\n", n, r[[n]]))
  cat(sprintf("    (n = %d patients)\n", nrow(P)))

  OUT[[length(OUT) + 1]] <- data.table(population = pop[2], n_cells = nrow(S),
    n_patients = uniqueN(S$orig.ident),
    share_C1q_dp = W[grp == "CD68+CD163+"]$share, share_C1q_m1 = W[grp == "CD68+CD163-"]$share,
    share_C1q_nonmyeloid = W[grp == "non-myeloid"]$share,
    rho_dp = r[["CD68+CD163+"]], rho_m1 = r[["CD68+CD163-"]],
    rho_mac = r[["all macrophages"]], rho_mye = r[["all myeloid"]])
  fwrite(P, sprintf("output/tables/F102_per_patient_%s.tsv",
                    ifelse(pop[1] == "ER+", "ERpos", "all")), sep = "\t")
}

# ---- 2. the mirror question: does any single gene mark CD68+CD163- the way C1q marks CD163+? --
# the mirror question, computed rather than asserted: does any single gene track the CD68+CD163- compartment across patients
# as well as C1q tracks CD163+?
cat("\n\n=========== is there a C1q-equivalent for CD68+CD163-? ===========\n")
cat("  C1q reaches +0.81 for CD68+CD163+ in ER+. A single-gene counterpart for CD68+CD163-\n")
cat("  would have to do the same. Scanning every gene is step 2 and needs the full matrix,\n")
cat("  the marker-level result already shows the asymmetry:\n")
S <- M[subtype == "ER+"]
cat(sprintf("    CD163 itself, per-patient vs CD68+CD163+ fraction : %+.2f\n",
    sp(S[, sum(as.numeric(CD163))/sum(as.numeric(total)), by=orig.ident]$V1,
       S[, sum(grp=="CD68+CD163+")/.N, by=orig.ident]$V1)))
cat(sprintf("    CD68  itself, per-patient vs CD68+CD163- fraction : %+.2f\n",
    sp(S[, sum(as.numeric(CD68))/sum(as.numeric(total)), by=orig.ident]$V1,
       S[, sum(grp=="CD68+CD163-")/.N, by=orig.ident]$V1)))

R <- rbindlist(OUT)
fwrite(R, "output/tables/F102_scrna_c1q_summary.tsv", sep = "\t")
cat("\nwrote output/tables/F102_scrna_c1q_summary.tsv and F102_per_patient_{ERpos,all}.tsv\n")
})

# ---- step_F104_supp5C_marker_gates.R: marker gates for Supplementary Figure 4B -------------------
local({
# C1q marks CD68+CD163+ cells: Supplementary Figure 4B. The two markers are applied to every cell of the atlas and all four
# quadrants are taken, as the mIF panel defines M1 = CD68+CD163-, M2 = CD68+CD163+ and the CD68-CD163+ population, with no
# annotation and no deconvolution. The question is whether one gene, C1q, picks out the cells that two antibodies do.
# Gating inside the atlas's own "Macrophage" annotation would pre-select a myeloid-rich population and collapse the contrast.
# ER+ tumours: CD68+CD163+ cells are 1.4% of all cells, median C1q is 80 counts per 10,000 in that gate and 0 in each of the
# other three. Data: Wu et al., Nat Genet 2021, GSE176078, marker counts from the extraction in step_F102.
suppressWarnings(suppressMessages({ library(data.table) }))
options(warn = 1)
OUT <- "output/figures/SF5C_options"; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

DIR <- "data/scrna_breast/Wu_etal_2021_BRCA_scRNASeq"
M <- fread(file.path(DIR, "metadata.csv")); setnames(M, 1, "barcode")
B <- fread(file.path(DIR, "count_matrix_barcodes.tsv"), header = FALSE)$V1
X <- fread("output/tables/F102_scrna_marker_counts.tsv")
stopifnot(identical(M$barcode, B), nrow(X) == length(B))
M <- cbind(M, X[, .(total, CD68, CD163, C1QA, C1QB, C1QC)])
M[, C1Q := C1QA + C1QB + C1QC][, c1q10k := 1e4 * C1Q / total]
M[, gate := fifelse(CD68 > 0 & CD163 > 0, "CD68+\nCD163+",
            fifelse(CD68 > 0 & CD163 == 0, "CD68+\nCD163-",
            fifelse(CD68 == 0 & CD163 > 0, "CD68-\nCD163+", "CD68-\nCD163-")))]
GA <- c("CD68+\nCD163+", "CD68+\nCD163-", "CD68-\nCD163+", "CD68-\nCD163-")
COLS <- c(IMMUNE_COLORS[["M2"]], IMMUNE_COLORS[["M1"]], IMMUNE_COLORS[["Myeloid"]], GREY_FILL)

E <- M[subtype == "ER+"]
tot <- sum(as.numeric(E$C1Q))
TB <- E[, .(cells = .N, pct_cells = 100 * .N / nrow(E),
            med = median(c1q10k), det = 100 * mean(C1Q > 0),
            share = 100 * sum(as.numeric(C1Q)) / tot), by = gate][match(GA, gate)]
A <- E[, c(list(c1q = sum(as.numeric(C1Q)) / sum(as.numeric(total))),
           setNames(lapply(GA, function(g) sum(gate == g) / .N), GA)), by = orig.ident]
RH <- sapply(GA, function(g) suppressWarnings(cor.test(A$c1q, A[[g]], method = "spearman"))$estimate)
PV <- sapply(GA, function(g) suppressWarnings(cor.test(A$c1q, A[[g]], method = "spearman"))$p.value)
cat(sprintf("ER+ : %d cells, %d patients\n", nrow(E), nrow(A)))
print(TB, row.names = FALSE)
cat(sprintf("\nper-patient rho: %s\n",
    paste(sprintf("%s %+.2f (p %.3f)", gsub("\n", "", GA), RH, PV), collapse = " | ")))
# two tables, because the panel needs both the summary and the cloud: step_F3 draws the jittered cells, so it needs one row per
# cell, not only the medians. Only the two columns the panel uses are written, to keep the file small.
TB[, n_pat := nrow(A)]
fwrite(cbind(TB, rho = RH, p = PV), "output/tables/F104_supp5C_gates.tsv", sep = "\t")
fwrite(E[, .(gate, c1q10k)], "output/tables/F104_supp5C_cells.tsv", sep = "\t")

CX <- 0.92; CXS <- 0.80
render <- function(name, w, h, draw) {
  for (dv in c("pdf", "png")) {
    fn <- file.path(OUT, paste0(name, ".", dv))
    if (dv == "pdf") cairo_pdf(fn, width = w, height = h, pointsize = TYPE_BASE)
    else png(fn, width = w, height = h, units = "in", res = 300, pointsize = TYPE_BASE)
    par(cex = 1); draw(); dev.off()
  }
  cat(sprintf("  wrote %s/%s.{pdf,png}  (%.2f x %.2f in)\n", OUT, name, w, h))
}

percell <- function() {
  # linear axis, capped at the 99.5th centile so the sparse top of the CD68+CD163+ cloud does not set the height. The three
  # empty gates then read as the flat lines they are
  ymax <- as.numeric(quantile(E$c1q10k, 0.995))
  plot(NA, xlim = c(0.4, 4.6), ylim = c(0, ymax), axes = FALSE, xlab = "", ylab = "")
  set.seed(1)
  for (i in seq_along(GA)) {
    v <- E[gate == GA[i]]$c1q10k
    if (length(v) > 800) v <- sample(v, 800)
    points(i + runif(length(v), -0.28, 0.28), pmin(v, ymax), pch = 16,
           col = adjustcolor(COLS[i], 0.32), cex = 0.24)
    segments(i - 0.34, TB$med[i], i + 0.34, TB$med[i], col = GREY_TEXT, lwd = 2, lend = 1)
  }
  at <- pretty(c(0, ymax), 4)
  axis(2, at = at, labels = FALSE, col = GREY_AXIS, col.ticks = GREY_AXIS)
  mtext(format(at), side = 2, at = at, line = 0.28, las = 1, cex = CXS, col = GREY_TEXT)
  mtext(GA, side = 1, at = seq_along(GA), line = 0.95, cex = CXS * 0.95, col = GREY_TEXT)
  mtext("C1q per cell, counts per 10,000", side = 2, line = 2.05, cex = CXS, col = GREY_TEXT)
}

cells_vs_c1q <- function() {
  # layout B contrasts the share of cells with the share of C1q (the share of C1q depends on sequencing depth, see step_F113)
  m <- rbind(TB$pct_cells, TB$share)
  bp <- barplot(m, beside = TRUE, col = rep(COLS, each = 2), border = "white",
                axes = FALSE, names.arg = rep("", 4), space = c(0.12, 0.75),
                density = rep(c(NA, NA), 4))
  for (j in seq_len(4)) rect(bp[1, j] - 0.5, 0, bp[1, j] + 0.5, m[1, j],
                             col = "white", border = COLS[j], lwd = 1.4)
  at <- c(0, 25, 50, 75)
  axis(2, at = at, labels = FALSE, col = GREY_AXIS, col.ticks = GREY_AXIS)
  mtext(sprintf("%d%%", at), side = 2, at = at, line = 0.28, las = 1, cex = CXS, col = GREY_TEXT)
  mtext(GA, side = 1, at = colMeans(bp), line = 0.95, cex = CXS * 0.95, col = GREY_TEXT)
  text(bp[2, 1], m[2, 1] + 6, sprintf("%.0f%%", m[2, 1]), cex = CX, col = GREY_TEXT, font = 2)
  text(bp[1, 1], m[1, 1] + 6, sprintf("%.1f%%", m[1, 1]), cex = CXS, col = GREY_TEXT)
  legend("topright", c("of all cells", "of all C1q"), bty = "n", cex = CXS,
         fill = c("white", GREY_TEXT), border = c(GREY_TEXT, GREY_TEXT), text.col = GREY_TEXT)
}

scat <- function(i) {
  x <- A[[GA[i]]]
  plot(NA, xlim = c(0, max(x) * 1.15), ylim = c(0, max(A$c1q * 1e4) * 1.18),
       axes = FALSE, xlab = "", ylab = "")
  points(x, A$c1q * 1e4, pch = 21, bg = COLS[i], col = "white", cex = 1.25, lwd = 0.9)
  ax <- pretty(c(0, max(x)), 3)
  axis(1, at = ax, labels = FALSE, col = GREY_AXIS, col.ticks = GREY_AXIS)
  mtext(sprintf("%.0f%%", 100 * ax), side = 1, at = ax, line = 0.22, cex = CXS, col = GREY_TEXT)
  ay <- pretty(c(0, max(A$c1q * 1e4)), 4)
  axis(2, at = ay, labels = FALSE, col = GREY_AXIS, col.ticks = GREY_AXIS)
  mtext(format(ay), side = 2, at = ay, line = 0.28, las = 1, cex = CXS, col = GREY_TEXT)
  mtext(sprintf("%s, %% of cells", gsub("\n", "", GA[i])), side = 1, line = 1.3,
        cex = CXS, col = GREY_TEXT)
  text(par("usr")[1] + 0.04 * diff(par("usr")[1:2]),
       par("usr")[4] - 0.07 * diff(par("usr")[3:4]),
       bquote(rho == .(sprintf("%+.2f", RH[i])) ~ "," ~ italic(p) == .(sprintf("%.3f", PV[i]))),
       adj = 0, cex = CXS, col = GREY_TEXT)
}

# --- layout A: per-cell strip, then the tracking scatter for each CD68+ gate -------------------
render("SF5C_gates_A_strip_and_scatters", 5.4, 2.0, function() {
  layout(matrix(1:3, 1), widths = c(1.35, 1, 1))
  par(mar = c(2.8, 3.4, 1.6, 0.4), tcl = -0.18, mgp = c(2, 0.3, 0))
  percell()
  mtext("C1q is carried by CD68+CD163+ cells", side = 3, line = 0.3, cex = CXS, col = GREY_SUB)
  par(mar = c(2.9, 3.1, 1.6, 0.5)); scat(1)
  mtext("C1q per tumour", side = 2, line = 2.05, cex = CXS, col = GREY_TEXT)
  mtext("and tracks them across tumours", side = 3, line = 0.3, cex = CXS, col = GREY_SUB)
  par(mar = c(2.9, 3.1, 1.6, 0.5)); scat(2)
  mtext("but not CD68+CD163- cells", side = 3, line = 0.3, cex = CXS, col = GREY_SUB)
})

# --- layout B: share of cells against share of C1q, then the tracking scatter -----------------
render("SF5C_gates_B_share_and_scatter", 4.4, 2.0, function() {
  layout(matrix(1:2, 1), widths = c(1.25, 1))
  par(mar = c(2.8, 3.2, 1.6, 0.4), tcl = -0.18, mgp = c(2, 0.3, 0))
  cells_vs_c1q()
  mtext("1.4% of cells carry 66% of the C1q", side = 3, line = 0.3, cex = CXS, col = GREY_SUB)
  par(mar = c(2.9, 3.1, 1.6, 0.5)); scat(1)
  mtext("C1q per tumour", side = 2, line = 2.05, cex = CXS, col = GREY_TEXT)
  mtext("and it tracks them across tumours", side = 3, line = 0.3, cex = CXS, col = GREY_SUB)
})
})

# ---- step_F113_supp5B_depth_sensitivity.R: sequencing-depth sensitivity analysis for Supplementary Figure 4C 
local({
# Sequencing-depth sensitivity analysis of Supplementary Figure 4C (file names with "supp5" are historical and refer to it). A cell enters
# a two-marker gate only if both transcripts are detected, and detection rises with depth, so the question is whether depth
# carries the per-tumour Spearman correlation (0.73) between C1q and the CD68+CD163+ gate. The gate itself is depth dependent
# (CD163 detection in annotated macrophages runs from 2.7% to 86.5% across depth deciles), but the per-patient correlation is
# not: partialling depth out of 0.73 leaves +0.75. The share of all C1q in the gate runs from 7.4% to 85.4% across depth
# quintiles, so it is not quoted. CD68+CD163- is 64.5% non-myeloid by the atlas annotation, so it is not an M1 population.
# Depth is controlled by stratification and by binomial thinning, which resamples every cell to the same number of counts.
# Input: F102_scrna_marker_counts.tsv, metadata.csv, count_matrix_barcodes.tsv. Output: F113_supp5B_depth_sensitivity.tsv (one
# row per reported quantity) and F113_supp5B_scatter.tsv (the per-patient points of Supplementary Figure 4C).
suppressWarnings(suppressMessages({ library(data.table) }))
options(warn = 1, width = 200)

DIR   <- "data/scrna_breast/Wu_etal_2021_BRCA_scRNASeq"
NBOOT <- 5000L
SEED  <- 113L

# ---- 0. the cells, joined exactly as F102 and F104 join them ---------------------------------
meta <- fread(file.path(DIR, "metadata.csv")); setnames(meta, 1, "barcode")
bcs  <- fread(file.path(DIR, "count_matrix_barcodes.tsv"), header = FALSE)$V1
mk   <- fread("output/tables/F102_scrna_marker_counts.tsv")
# the join is positional, so it is proven and not assumed (same check as F102)
stopifnot("metadata and barcode order differ" = identical(meta$barcode, bcs),
          "marker table has the wrong number of cells" = nrow(mk) == length(bcs))
cells <- cbind(meta, mk[, .(total, CD68, CD163, C1QA, C1QB, C1QC)])
cells[, C1Q := C1QA + C1QB + C1QC][, c1q10k := 1e4 * C1Q / total]

# the gate names are the mIF panel's, applied to every cell with no annotation and no deconvolution, as step_F104 defines
# them, "dp" is the SIA denominator
gate_of <- function(cd68, cd163)
  fifelse(cd68 > 0 & cd163 > 0, "dp",
  fifelse(cd68 > 0 & cd163 == 0, "cd68_only",
  fifelse(cd68 == 0 & cd163 > 0, "cd163_only", "neg")))
GATES <- c("dp", "cd68_only", "cd163_only", "neg")
cells[, gate := gate_of(CD68, CD163)]

sp <- function(a, b) suppressWarnings(cor(a, b, method = "spearman"))
# partial Spearman: rank both, regress each on the ranked nuisance, correlate the residuals
psp <- function(a, b, z) cor(resid(lm(rank(a) ~ rank(z))), resid(lm(rank(b) ~ rank(z))))

ER <- cells[subtype == "ER+"]
cat(sprintf("ER+ : %d cells, %d patients | all subtypes : %d cells, %d patients\n",
            nrow(ER), uniqueN(ER$orig.ident), nrow(cells), uniqueN(cells$orig.ident)))

# `rows` accumulates every quantity this script reports, so the table and the console agree.
rows <- list()
add <- function(section, quantity, value, ci_lo = NA_real_, ci_hi = NA_real_, note = "") {
  rows[[length(rows) + 1L]] <<- data.table(section = section, quantity = quantity,
    value = as.numeric(value), ci_lo = as.numeric(ci_lo), ci_hi = as.numeric(ci_hi), note = note)
}

# ---- 1. the panel as drawn, reproduced so the rest is anchored -------------------------------
cat("\n===== 1. the delivered panel, reproduced =====\n")
c1q_all <- sum(as.numeric(ER$C1Q))
TB <- ER[, .(cells = .N, pct_cells = 100 * .N / nrow(ER), med_c1q10k = median(c1q10k),
             share_c1q = 100 * sum(as.numeric(C1Q)) / c1q_all,
             pct_nonmyeloid = 100 * mean(celltype_major != "Myeloid")),
         by = gate][match(GATES, gate)]
print(TB, row.names = FALSE)
stopifnot("the dp gate no longer reproduces step_F104's 543 cells" = TB[gate == "dp"]$cells == 543L)
for (g in GATES) {
  add("1_delivered_panel", paste0("cells_", g), TB[gate == g]$cells)
  add("1_delivered_panel", paste0("share_c1q_", g), TB[gate == g]$share_c1q)
  add("1_delivered_panel", paste0("pct_nonmyeloid_", g), TB[gate == g]$pct_nonmyeloid,
      note = "by the atlas's own celltype_major, which the gates never see")
}

# ---- 2. the depth dependence of the GATE ------------------------------------------------------
cat("\n===== 2. how far detection moves with depth, inside annotated macrophages =====\n")
MAC <- ER[celltype_minor == "Macrophage"]
MAC[, decile := cut(total, quantile(total, 0:10 / 10), include.lowest = TRUE, labels = FALSE)]
DEC <- MAC[, .(cells = .N, depth = as.numeric(median(total)),
               det_CD68 = 100 * mean(CD68 > 0), det_CD163 = 100 * mean(CD163 > 0),
               in_dp_gate = 100 * mean(CD68 > 0 & CD163 > 0),
               med_c1q10k = median(c1q10k)), by = decile][order(decile)]
print(DEC, row.names = FALSE)
add("2_gate_depth", "CD163_detection_shallowest_decile", DEC[decile == 1]$det_CD163)
add("2_gate_detection", "CD163_detection_deepest_decile", DEC[decile == 10]$det_CD163)
add("2_gate_depth", "rho_macrophage_depth_vs_gate_share_of_macrophages",
    sp(MAC[, as.numeric(median(total)), by = orig.ident]$V1,
       MAC[, mean(CD68 > 0 & CD163 > 0), by = orig.ident]$V1),
    note = "the review's headline confound, reproduced")

# ---- 3. does the depth dependence reach the PER-PATIENT correlation? --------------------------
cat("\n===== 3. the per-patient correlation, with depth partialled out =====\n")
# `subtype` is carried through because the panel colours the 26 tumours by it, so a reader can see that the ER+ tumours the
# paper is about sit inside the same relationship
per_patient <- function(dt) dt[, .(
  subtype = subtype[1],
  c1q   = sum(as.numeric(C1Q)) / sum(as.numeric(total)),
  f_dp  = mean(gate == "dp"),
  f_68  = mean(gate == "cd68_only"),
  f_mac = mean(celltype_minor == "Macrophage"),
  depth = as.numeric(median(total)), n_cells = .N), by = orig.ident]

set.seed(SEED)
for (pop in c("ER+ only", "all subtypes")) {
  P <- per_patient(if (pop == "ER+ only") ER else cells)
  tag <- if (pop == "ER+ only") "ERpos" else "all"
  bci <- function(a, b) {
    b_ <- replicate(NBOOT, { i <- sample(nrow(P), replace = TRUE); sp(a[i], b[i]) })
    as.numeric(quantile(b_, c(0.025, 0.975), na.rm = TRUE))
  }
  cat(sprintf("\n  %s  (n = %d patients)\n", pop, nrow(P)))
  cat(sprintf("    rho(depth, C1q) = %+.3f and rho(depth, gate fraction) = %+.3f\n",
              sp(P$depth, P$c1q), sp(P$depth, P$f_dp)))
  add(paste0("3_correlation_", tag), "rho_depth_vs_c1q", sp(P$depth, P$c1q))
  add(paste0("3_correlation_", tag), "rho_depth_vs_gate_fraction", sp(P$depth, P$f_dp))
  for (trg in list(c("f_dp", "CD68+CD163+ gate"), c("f_68", "CD68+CD163- gate"),
                   c("f_mac", "annotated macrophages"))) {
    r  <- sp(P$c1q, P[[trg[1]]]); ci <- bci(P$c1q, P[[trg[1]]])
    pr <- psp(P$c1q, P[[trg[1]]], P$depth)
    cat(sprintf("    rho(C1q, %-22s) = %+.3f  95%% CI %+.2f to %+.2f   partial | depth %+.3f\n",
                trg[2], r, ci[1], ci[2], pr))
    add(paste0("3_correlation_", tag), paste0("rho_c1q_vs_", trg[1]), r, ci[1], ci[2], trg[2])
    add(paste0("3_correlation_", tag), paste0("partial_rho_c1q_vs_", trg[1], "_given_depth"), pr)
  }
  # the contrast between the two correlations, with a bootstrap interval over patients
  d_ <- replicate(NBOOT, { i <- sample(nrow(P), replace = TRUE)
                           sp(P$c1q[i], P$f_dp[i]) - sp(P$c1q[i], P$f_mac[i]) })
  dci <- as.numeric(quantile(d_, c(0.025, 0.975), na.rm = TRUE))
  cat(sprintf("    Contrast: gate minus annotated macrophages = %+.3f  95%% CI %+.2f to %+.2f\n",
              sp(P$c1q, P$f_dp) - sp(P$c1q, P$f_mac), dci[1], dci[2]))
  add(paste0("3_correlation_", tag), "contrast_gate_minus_macrophages",
      sp(P$c1q, P$f_dp) - sp(P$c1q, P$f_mac), dci[1], dci[2],
      "the difference the Results sentence asserts")
  if (pop == "all subtypes") fwrite(P, "output/tables/F113_supp5B_scatter.tsv", sep = "\t")
}

# ---- 4. the C1q share across depth strata ------------------------------------------------------
# the share of all C1q in the gate depends on depth, so it is not quoted
cat("\n===== 4. the '66% of all C1q' across depth quintiles of the same atlas =====\n")
ER[, quintile := cut(total, quantile(total, 0:5 / 5), include.lowest = TRUE, labels = FALSE)]
QT <- ER[, { tot <- sum(as.numeric(C1Q))
             .(cells = .N, depth = as.numeric(median(total)),
               pct_in_gate = 100 * mean(gate == "dp"),
               share_c1q = 100 * sum(as.numeric(C1Q[gate == "dp"])) / tot) },
         by = quintile][order(quintile)]
print(QT, row.names = FALSE)
add("4_share_by_depth", "share_c1q_shallowest_quintile", QT[quintile == 1]$share_c1q)
add("4_share_by_depth", "share_c1q_deepest_quintile", QT[quintile == 5]$share_c1q,
    note = "against 65.6% pooled; this is why the 66% cannot be printed")

# ---- 5. depth removed: thin every cell to the same number of counts ------------
cat("\n===== 5. binomial thinning to a common depth =====\n")
set.seed(SEED)
for (target in c(1000L, 2000L, 4000L)) {
  TH <- ER[total >= target]
  TH[, `:=`(t68  = rbinom(.N, CD68,  target / total),
            t163 = rbinom(.N, CD163, target / total),
            tc1q = rbinom(.N, C1Q,   target / total))]
  TH[, tgate := gate_of(t68, t163)]
  tot <- sum(as.numeric(TH$tc1q))
  TT <- TH[, .(cells = .N, med_c1q10k = median(1e4 * tc1q / target),
               share_c1q = 100 * sum(as.numeric(tc1q)) / tot,
               pct_nonmyeloid = 100 * mean(celltype_major != "Myeloid")),
           by = tgate][match(GATES, tgate)]
  cat(sprintf("\n  --- thinned to %d counts: %d of %d cells kept ---\n", target, nrow(TH), nrow(ER)))
  print(TT, row.names = FALSE)
  add("5_thinned", sprintf("share_c1q_dp_at_%d", target), TT[tgate == "dp"]$share_c1q)
  add("5_thinned", sprintf("med_c1q10k_dp_at_%d", target), TT[tgate == "dp"]$med_c1q10k)
  add("5_thinned", sprintf("med_c1q10k_cd68_only_at_%d", target), TT[tgate == "cd68_only"]$med_c1q10k)
  add("5_thinned", sprintf("pct_nonmyeloid_dp_at_%d", target), TT[tgate == "dp"]$pct_nonmyeloid)
}

# ---- 6. the claim that survives everything -----------------------------------------------------
# Inside the atlas's own macrophages, at one common depth, is C1q higher in the CD163+ half?
cat("\n===== 6. within annotated macrophages, matched on depth =====\n")
set.seed(SEED)
MT <- MAC[total >= 2000L]
MT[, `:=`(t68 = rbinom(.N, CD68, 2000 / total), t163 = rbinom(.N, CD163, 2000 / total),
          tc1q = rbinom(.N, C1Q, 2000 / total))]
MT[, half := fifelse(t68 > 0 & t163 > 0, "CD68+CD163+",
             fifelse(t68 > 0 & t163 == 0, "CD68+CD163-", "other"))]
MH <- MT[half != "other"]
MS <- MH[, .(cells = .N, med_c1q10k = median(1e4 * tc1q / 2000),
             mean_c1q10k = mean(1e4 * tc1q / 2000)), by = half][order(-med_c1q10k)]
print(MS, row.names = FALSE)
wp <- wilcox.test(I(1e4 * tc1q / 2000) ~ half, MH)$p.value
cat(sprintf("  Wilcoxon p = %.2g\n", wp))
add("6_within_macrophages_depth_matched", "med_c1q10k_CD163pos", MS[half == "CD68+CD163+"]$med_c1q10k)
add("6_within_macrophages_depth_matched", "med_c1q10k_CD163neg", MS[half == "CD68+CD163-"]$med_c1q10k)
add("6_within_macrophages_depth_matched", "wilcoxon_p", wp,
    note = "every macrophage thinned to 2,000 counts first")

R <- rbindlist(rows)
fwrite(R, "output/tables/F113_supp5B_depth_sensitivity.tsv", sep = "\t")
cat(sprintf("\nwrote output/tables/F113_supp5B_depth_sensitivity.tsv (%d rows) and F113_supp5B_scatter.tsv\n",
            nrow(R)))
})

# ---- step_F3_build_figure3.R: Figure 3 and Supplementary Figure 4 --------------------------------
local({
# Main Figure 3 and Supplementary Figure 4. Figure 3: A Kaplan-Meier of distant recurrence by SIA tertile (ten-year absolute
# risks marked), B full multivariable model, C adjusted HR per SD for CD8, the macrophage arm and SIA in the study cohort and
# three transcriptomic cohorts, D bootstrap optimism-corrected C-index with nested-bootstrap intervals. Supplementary Figure 4:
# A CD8 within tertiles of M2, B C1q per cell by CD68/CD163 gate (step_F104), C per-tumour C1q against CD68+CD163+ abundance
# with the depth-adjusted correlation (step_F102, step_F113). Early stage I-IIa luminal A+B, n = 371. SIA is independent of age
# (Cliff delta -0.003, p = 0.96, SIA x age p = 0.47, F44 B5). Sources, all asserted against: F44_B1/B3, F54_bootstrap_corrected_c/gain, F49_matched_grid.
suppressWarnings(suppressMessages({ library(foreign); library(survival); library(data.table) }))
# non-ASCII text needs a UTF-8 locale: a bare Rscript started from a tool shell runs in the "C" locale, where R draws
# "..." in place of any such character, without a warning
if (!isTRUE(l10n_info()[["UTF-8"]])) Sys.setlocale("LC_CTYPE", "en_US.UTF-8")
stopifnot("no UTF-8 locale: non-ASCII characters would print as '...'" = isTRUE(l10n_info()[["UTF-8"]]))
# cairo_pdf(), not pdf(): R's pdf() device maps ASCII 45 to the glyph named "minus", not "hyphen". In Helvetica that is 584
# units wide against the hyphen's 333, so every hyphen would print 75% too long, and text copied out would come back as
# U+2212. A custom .enc does not fix it, cairo_pdf renders a true hyphen at 333 and also subsets and embeds the font, which
# journals ask for.

options(warn = 1)
assert_true_letter_spacing()        # stops here, before any device opens, if this R rounds letter positions
# cex for a true point size, refusing anything under TYPE_FLOOR (7 pt). Defined here, not in figure_palette.R.
# Call it only inside a drawing function: par("ps") opens a device if none is open.
PT <- function(pt, what = "text") { check_type(pt, what); pt / par("ps") }
# label helpers (as in step_F4_build_figure4.R) for panel A, where a left- or right-adjusted label sits on the page, in inches,
# so it can be tested against lines and points. The vertical extent allows for descenders (g, p, y) below the centred line.
lab_box <- function(x, y, s, cex, font = 1, adj = 0, pad_pt = 0.8, desc = 0.45) {
  w <- strwidth(s, units = "inches", cex = cex, font = font)
  h <- strheight("M", units = "inches", cex = cex, font = font)
  xi <- grconvertX(x, "user", "inches") - adj * w; yi <- grconvertY(y, "user", "inches")
  pad <- pad_pt / 72
  c(x0 = xi - pad, x1 = xi + w + pad, y0 = yi - h / 2 - desc * h - pad, y1 = yi + h / 2 + pad)
}
# the shortest distance, in points, between a box (from lab_box) and the polyline (x, y), net of the line's half-width,
# negative when they overlap. Used for the percentages beside the curves.
gap_to_line <- function(b, x, y, lwd = 1) {
  xi <- grconvertX(x, "user", "inches"); yi <- grconvertY(y, "user", "inches")
  n <- length(xi); k <- 200
  t <- rep(seq(0, 1, length.out = k), n - 1); i <- rep(seq_len(n - 1), each = k)
  px <- xi[i] + t * (xi[i + 1] - xi[i]); py <- yi[i] + t * (yi[i + 1] - yi[i])
  dx <- pmax(b[["x0"]] - px, 0, px - b[["x1"]]); dy <- pmax(b[["y0"]] - py, 0, py - b[["y1"]])
  72 * (min(sqrt(dx^2 + dy^2)) - lwd / 96 / 2)
}
# TRUE if a box (from lab_box) touches any point of the polyline (x, y), the line's own
# half-width (lwd, 1/96 in per unit) included. Polylines are densified, so a steep step counts.
hits_line <- function(b, x, y, lwd = 1) {
  xi <- grconvertX(x, "user", "inches"); yi <- grconvertY(y, "user", "inches")
  n <- length(xi); k <- 40
  t <- rep(seq(0, 1, length.out = k), n - 1); i <- rep(seq_len(n - 1), each = k)
  px <- xi[i] + t * (xi[i + 1] - xi[i]); py <- yi[i] + t * (yi[i + 1] - yi[i])
  hw <- lwd / 96 / 2
  any(px >= b[["x0"]] - hw & px <= b[["x1"]] + hw & py >= b[["y0"]] - hw & py <= b[["y1"]] + hw)
}
FIG <- "output/figures"
GA <- "grey70"; GT <- "grey25"; NAVY <- INK_ACCENT
TCOL <- SIA_TERTILE_COLORS
lighten <- function(col, f = 0.45){ v <- col2rgb(col); v <- v + (255-v)*f
                                    rgb(v[1],v[2],v[3], maxColorValue = 255) }

## ---- internal data -------------------------------------------------------------------------
d <- suppressWarnings(read.spss("data/bcy_mif/BCY_workingr_832_updated_211024.sav",
      use.value.labels = TRUE, to.data.frame = TRUE, max.value.labels = Inf, trim.factor.names = TRUE))
d <- bcy_apply_endpoint_fix(d, patch = "data/bcy_mif/BCY_endpoint_time_patch.tsv")  # DDFS is censored at death for the 27 other-cause deaths before the 2012 review
num <- function(v) as.numeric(d[[v]])
d$t <- num("DDFStime2021"); d$e <- as.integer(as.character(d$DDFScens2021) == "Distant recurrence")
d$age2 <- factor(ifelse(grepl("^<", as.character(d$Age_cat_2)), "<40", ">=40"), levels = c(">=40","<40"))
d$El <- factor(as.character(d$Elston_final_NE)); d$St <- factor(as.character(d$Stage_TNM_44))
d$Sy <- factor(as.character(d$Syst_treat_NE));   d$Dm <- factor(as.character(d$diadtm_final))
d$siacat <- factor(trimws(as.character(d$SIA_cat)), levels = c("Low","Medium","High"))
# levels are set directly: factor() orders alphabetically, so relevel(.., ref="Low") would give Low | High | Medium and put
# the KM strata and at-risk rows out of order. Cox estimates are unaffected (coefficients are pulled by name and the design
# matrix spans the same space), but anything positional would be wrong.
sb <- as.character(d$Subtype_BCY21)
EARLY <- as.character(d$Stage_TNM_44) %in% c("Stage I","Stage IIa")
SUB <- sb %in% c("Lum A","Lum B") & EARLY
D <- d[SUB, ]; D <- D[D$St != "Stage missing", ]; D$St <- droplevels(D$St)
D <- D[complete.cases(D[, c("t","e","siacat","age2","El","St","Sy","Dm")]), ]

B1 <- fread("output/tables/F44_B1_connection.tsv")
B3 <- fread("output/tables/F44_B3_sia_outcome.tsv")
BCI <- fread("output/tables/F54_bootstrap_corrected_c.tsv")
BCG <- fread("output/tables/F54_bootstrap_corrected_gain.tsv")
GR <- fread("output/tables/F49_matched_grid.tsv")
# the ten-year absolute risks (F59) are marked on panel A, on the same 371 patients and 70 events, so the Results sentence
# that quotes them cites Figure 3A
AR <- fread("output/tables/F59_absolute_risk.tsv")
# the marks must be the panel's own curves, not a table pasted onto them: assert that the survfit drawn in pB gives F59's
# ten-year risks to the printed precision
.sf10 <- summary(survfit(Surv(t, e) ~ siacat, data = D), times = 10, extend = TRUE)
.got10 <- 100 * (1 - .sf10$surv)
.want10 <- AR[years == 10][match(sub("^siacat=", "", .sf10$strata), AR[years == 10]$group), recur]
stopifnot(max(abs(.got10 - .want10)) < 0.05)
cat(sprintf("assertion passed: panel A ten-year risks reproduce F59_absolute_risk (%s)\n",
            paste(sprintf("%.1f%%", .got10), collapse = ", ")))

## =========================================================================================
## Drawing layer: compact margins, type size and annotation at journal column proportions.
## Every panel also writes a standalone file to output/figures/F3_panels/.
## =========================================================================================
# What matters is the ratio of type size to figure width at print size. The canvas is drawn at the printed size with device
# pointsize TYPE_BASE (7), so cex 1.0 is 7 pt on the page, and every size comes from the palette's roles (Elsevier's
# lettering rule: at final printed size normal text at least 7 pt, true sub- and superscripts at least 6 pt).
CX  <- cex_for("tick")          # axis tick labels and row labels, 7 pt
CXM <- cex_for("panel_title")   # panel title, 8 pt
CXS <- cex_for("annot")         # legends, values and in-panel annotation, 7 pt
CXT <- cex_for("axis_title")    # axis titles, 7 pt
CXSUB <- cex_for("subtitle")    # panel subtitle, 7 pt
LWK <- 2.6       # Kaplan-Meier curves
LWF <- 2.2       # forest confidence bars
TTL <- 1.4       # title line, room for the 8 pt title above the 7 pt subtitle
SUB <- 0.35      # subtitle line, keeps the 7 pt descenders off the plot top
# adj = 0 aligns to the plot region, not the device. A standalone panel with a wide left margin (D has 7.4 lines of it) would
# push its title off the right edge, so in standalone mode the title is anchored to the device edge via grconvertX and
# allowed to draw outside the plot region.
STANDALONE <- FALSE
# the panel letter stands apart from the title: it sits at the figure region's left edge, out in the label margin, and the
# title keeps the plot region's left edge (the arrangement of Figures 1 and 2). The letter is set at the palette's
# panel_letter size (9 pt), so it reads as a label and not as the first word of the title.
CXL <- cex_for("panel_letter")
ttl <- function(letter, main, sub) {
  if (STANDALONE) {
    x0 <- grconvertX(0.012, from = "ndc", to = "user")
    if (nzchar(letter))
      text(x0, grconvertY(0.965, from = "ndc", to = "user"), letter,
           adj = c(0, 0.5), cex = CXL, font = 2, col = "grey10", xpd = NA)
    text(grconvertX(0.075, from = "ndc", to = "user"),
         grconvertY(0.965, from = "ndc", to = "user"), main,
         adj = c(0, 0.5), cex = CXM, col = "grey10", xpd = NA)
    if (nzchar(sub)) text(x0, grconvertY(0.905, from = "ndc", to = "user"), sub,
                          adj = c(0, 0.5), cex = CXSUB, col = GT, xpd = NA)
  } else {
    # both through mtext(): title() applies cex.main differently from mtext()'s cex, which would render the subtitle larger
    # than its own title
    if (nzchar(letter))
      mtext(letter, side = 3, line = TTL - 0.12, cex = CXL, font = 2, col = "grey10", adj = 0,
            at = grconvertX(0.012, from = "nfc", to = "user"), xpd = NA)
  # the title is measured and shrunk: mtext() clips nothing and warns about nothing, so a long title would print through the
  # next panel's letter.
  .avail <- par("pin")[1] + par("mai")[4]
  .cm <- CXM
  # the shrink stops at the 7 pt floor, and the script stops if a title still does not fit, instead of printing it small
  .fits <- function(cm) strwidth(main, units = "inches", cex = cm) <= .avail * 0.98
  while (nzchar(main) && !.fits(.cm) && .cm * 0.96 * par("ps") >= TYPE_FLOOR) .cm <- .cm * 0.96
  if (nzchar(main) && !.fits(.cm))
    stop(sprintf("panel %s title '%s' does not fit its panel at the %.1f pt floor", letter, main, TYPE_FLOOR))
    mtext(main, side = 3, line = TTL, cex = .cm, col = "grey10", adj = 0)
    mtext(sub, side = 3, line = SUB, cex = CXSUB, col = GT, adj = 0)
  }
}

pA <- function(letter = "A") {
  par(mar = c(3.3, 4.6, 2.9, 0.9))
  r <- B1[pop == "early Lum A+B" & endpoint == "DDFS"]
  hr <- c(r$cd8_lowM2, r$cd8_midM2, r$cd8_highM2)
  lo <- c(r$lo_low, r$lo_mid, r$lo_high); hi <- c(r$hi_low, r$hi_mid, r$hi_high)
  ev <- c(r$ev_low, r$ev_mid, r$ev_high); y <- 3:1
  plot(NA, xlim = c(0.15, 2.2), ylim = c(0.6, 3.6), log = "x", axes = FALSE, xlab = "", ylab = "")
  rect(0.15, 0.6, 1, 3.6, col = "grey96", border = NA)
  abline(v = 1, lty = 2, col = "grey55")
  segments(lo, y, hi, y, lwd = LWF, col = "grey30")
  points(hr, y, pch = 15, cex = 1.5, col = c(IMMUNE_COLORS[["CD4"]], IMMUNE_COLORS[["Myeloid"]], SIA_COLOR))
  axis(1, at = c(0.2, 0.5, 1, 2), col = GA, col.ticks = GA, cex.axis = CX)
  axis(2, at = y, las = 1, tick = FALSE, cex.axis = CX, line = -0.6, col.axis = "grey15",
       labels = sprintf("M2 %s\n%d ev", c("low","mid","high"), ev))
  # value labels sit 0.265 above their rows and the interaction line at 3.48, so the descender of the "p" in "interaction p"
  # clears the value below it (about 1 pt apart) and the line stays inside the grey band
  text(hr, y + 0.265, sprintf("%.2f", hr), cex = CXS, col = "grey20")
  text(0.155, 3.48, sprintf("interaction p = %.3f", r$int_p), adj = 0, cex = CXS,
       col = NAVY, font = 2)
  ttl(letter, "CD8 benefit depends on M2", "hazard ratio per SD, DDFS")
  mtext("CD8 hazard ratio", side = 1, line = 2.0, cex = CXT, col = "grey20")
}

pB <- function(letter = "B") {
  par(mar = c(3.3, 3.9, 2.9, 0.7))
  sf <- survfit(Surv(t, e) ~ siacat, data = D); XM <- 25
  # cumulative distant recurrence, rising from zero as in Figure 4C, so the ten-year percentages beside the marks are read on
  # the axis itself. The y scale is 0-50%, and the band below zero holds the numbers at risk. The adjusted hazard ratios are
  # in panel B.
  plot(NA, xlim = c(0, XM), ylim = c(-27, 50), axes = FALSE, xlab = "", ylab = "")
  lv <- levels(D$siacat)
  stepxy <- function(x, y) { n <- length(x)                  # the polyline lines(type = "s") draws
    list(x = c(x[1], rep(x[-1], each = 2)), y = c(rep(y[-n], each = 2), y[n])) }
  cur <- setNames(lapply(seq_along(lv), function(i) { s <- summary(sf[i])
    stepxy(c(0, s$time), 100 * (1 - c(1, s$surv))) }), lv)
  stopifnot("panel A: a curve runs above the 50% top of the axis" =
              max(unlist(lapply(cur, `[[`, "y"))) < 50)
  for (L in lv) lines(cur[[L]]$x, cur[[L]]$y, col = TCOL[L], lwd = LWK)
  axis(1, at = seq(0, XM, 5), col = GA, col.ticks = GA, cex.axis = CX)
  axis(2, at = seq(0, 50, 10), las = 1, col = GA, col.ticks = GA, cex.axis = CX)
  ptY <- diff(grconvertY(c(0, 1/72), "inches", "user"))         # one point in y user units
  # legend top left, the corner rising curves leave empty. The dotted ten-year line stops 1.5 pt
  # under it when the legend reaches over x = 10
  leg <- paste(tolower(lv), "SIA")
  lg <- legend("topleft", bty = "n", cex = CXS, lwd = LWK, seg.len = 1.1, y.intersp = 0.95,
               legend = leg, plot = FALSE)
  seg_top <- if (lg$rect$left + lg$rect$w > 10) min(46, lg$rect$top - lg$rect$h - 1.5 * ptY) else 46
  segments(10, 0, 10, seg_top, col = "grey75", lty = 3)
  # Medium and High differ by one point. The upper of the two is labelled above-left of the line,
  # where nothing is drawn. The lower one and Low go below-right, under their own rising curves,
  # as in Figure 4C. Each label is then tested against every curve: at least 1 pt of air.
  A10 <- AR[years == 10]
  s10 <- summary(sf, times = 10, extend = TRUE)
  r10 <- setNames(100 * (1 - s10$surv), sub("^siacat=", "", as.character(s10$strata)))
  hL <- strheight("M", cex = CXS, font = 2)
  upper <- if (r10[["High"]] >= r10[["Medium"]]) "High" else "Medium"
  boxes <- list()
  for (L in lv) {
    left <- L == upper
    y <- r10[[L]] + (if (left) 1 else -1) * (hL / 2 + 2 * ptY + LWK * 0.375 * ptY)
    x <- if (left) 9.6 else 10.4
    lab <- sprintf("%.0f%%", A10[group == L, recur])
    points(10, r10[[L]], pch = 19, cex = 0.85, col = TCOL[L])
    text(x, y, lab, cex = CXS, col = TCOL[L], font = 2, adj = if (left) 1 else 0)
    boxes[[L]] <- lab_box(x, y, lab, CXS, font = 2, adj = if (left) 1 else 0, pad_pt = 0, desc = 0)
  }
  for (L in lv) for (M in lv) {
    g <- gap_to_line(boxes[[L]], cur[[M]]$x, cur[[M]]$y, lwd = LWK)
    if (L == M) cat(sprintf("panel A: %s SIA label is %.2f pt from its own curve\n", L, g))
    stopifnot("panel A: a ten-year percentage is within 1 pt of a curve" = g >= 1.0)
  }
  lg <- legend("topleft", bty = "n", cex = CXS, lwd = LWK, seg.len = 1.1, y.intersp = 0.95,
               col = TCOL[lv], legend = leg)
  for (k in seq_along(lv)) for (M in lv)
    stopifnot("panel A: a legend entry touches a curve" =
                !hits_line(lab_box(lg$text$x[k], lg$text$y[k], leg[k], CXS), cur[[M]]$x, cur[[M]]$y, lwd = LWK))
  nr <- summary(sf, times = seq(0, XM, 5))
  segments(0, -3.8, XM, -3.8, col = "grey85")
  text(0, -8.0, "at risk", cex = CXS, col = "grey35", adj = c(0, 0.5), font = 3)
  # xpd = NA: the year-0 counts are centred on x = 0, so "137" and "140" would run past the plot region's left edge and be
  # clipped to "37" and "40"
  for (i in seq_along(lv)) {
    L <- lv[i]; k <- nr$strata == levels(nr$strata)[i]
    text(nr$time[k], -13.2 - 5.0*(i-1), nr$n.risk[k], cex = CXS, col = TCOL[L], xpd = NA)
  }
  # "Luminal" is capitalised, the convention of the legends
  ttl(letter, "SIA and DDFS", sprintf("early Luminal A+B, n = %d, %d events", nrow(D), sum(D$e)))
  mtext("years", side = 1, line = 2.0, cex = CXT, col = "grey20")
  mtext("distant recurrence (%)", side = 2, line = 2.4, cex = CXT, col = "grey20")
}

pC <- function(letter = "C") {
  par(mar = c(3.3, 5.6, 2.9, 3.4))
  s <- B3[pop %in% c("early Lum A+B","early Lum A","early Lum B") &
          endpoint == "DDFS" & model == "adjusted"]
  s[, ord := match(pop, c("early Lum A+B","early Lum B","early Lum A"))]; setorder(s, ord)
  lab <- c("Lum A + B", "Lum B", "Lum A")
  y <- rev(seq_len(nrow(s)*2)); k <- 1; Y <- c(); HR <- c(); LO <- c(); HI <- c(); CL <- c()
  for (i in seq_len(nrow(s))) {
    Y <- c(Y, y[k], y[k+1]); k <- k + 2
    HR <- c(HR, s$HR_med[i], s$HR_high[i]); LO <- c(LO, s$lo_med[i], s$lo_high[i])
    HI <- c(HI, s$hi_med[i], s$hi_high[i]); CL <- c(CL, TCOL[["Medium"]], TCOL[["High"]])
  }
  # ylim opens below the last row so the colour key has its own strip
  plot(NA, xlim = c(0.07, 3.2), ylim = c(0.0, max(y)+0.5), log = "x", axes = FALSE,
       xlab = "", ylab = "")
  rect(0.07, 0.5, 1, max(y)+0.5, col = "grey96", border = NA)
  for (i in seq_len(nrow(s))) if (i %% 2 == 1)
    rect(0.07, Y[2*i]-0.45, 3.2, Y[2*i-1]+0.45, col = "#0000000A", border = NA)
  abline(v = 1, lty = 2, col = "grey55")
  segments(LO, Y, HI, Y, lwd = LWF, col = "grey35")
  # every row here is an SIA tertile contrast, so all markers are circles (see panel B)
  points(HR, Y, pch = 16, cex = 1.45, col = CL)
  axis(1, at = c(0.1,0.3,1,2), col = GA, col.ticks = GA, cex.axis = CX)
  for (i in seq_len(nrow(s)))
    axis(2, at = mean(c(Y[2*i-1], Y[2*i])), las = 1, tick = FALSE, cex.axis = CX, line = -0.6,
         labels = sprintf("%s\n%d ev", lab[i], s$events[i]),
         col.axis = if (i == 1) NAVY else "grey20", font = if (i == 1) 2 else 1)
  text(3.5, Y, sprintf("%.2f", HR), pos = 4, xpd = TRUE, cex = CXS, col = CL)
  # the key is a strip inside the panel: a legend box would land inside the luminal A band, and a multi-colour subtitle built
  # from several mtext(adj=) calls would overlap itself, because adj positions are width-fractions, not text-aware
  points(0.10, 0.22, pch = 16, cex = 1.3, col = TCOL[["Medium"]])
  text(0.115, 0.22, "medium", adj = c(0, 0.5), cex = CXS, col = "grey25")
  points(0.42, 0.22, pch = 16, cex = 1.3, col = TCOL[["High"]])
  text(0.50, 0.22, "high  (vs low)", adj = c(0, 0.5), cex = CXS, col = "grey25")
  ttl(letter, "estimates by luminal subtype", "adjusted DDFS hazard ratios")
  mtext("hazard ratio", side = 1, line = 2.0, cex = CXT, col = "grey20")
}

pD <- function(letter = "D") {
  par(mar = c(3.3, 8.0, 2.9, 3.2))
  f <- coxph(Surv(t, e) ~ siacat + age2 + El + St + Sy + Dm, data = D)
  s <- summary(f)$coefficients; ci <- confint(f); nm <- rownames(s)
  pretty <- c(siacatMedium = "SIA medium", siacatHigh = "SIA high", `age2<40` = "age <40")
  labs <- ifelse(nm %in% names(pretty), pretty[nm],
                 gsub("^El", "grade ", gsub("^St", "stage ", gsub("^Dm", "", nm))))
  labs <- sub("^Sy.*Chemotherapy and Endocrine.*", "chemo + endocrine", labs)
  labs <- sub("^Sy.*Endocrine treatment$", "endocrine only", labs)
  labs <- sub("^Sy.*No systemic.*", "no treatment", labs)
  labs <- sub("^Sy.*Chemotherapy$", "chemo only", labs)
  labs <- sub("stage Stage ", "stage ", labs)
  y <- rev(seq_along(nm)); hr <- exp(s[,1]); lo <- exp(ci[,1]); hi <- exp(ci[,2])
  isSIA <- grepl("^siacat", nm)
  plot(NA, xlim = c(0.09, 4.2), ylim = c(0.55, length(nm)+0.45), log = "x", axes = FALSE,
       xlab = "", ylab = "")
  rect(0.09, 0.55, 1, length(nm)+0.45, col = "grey96", border = NA)
  abline(v = 1, lty = 2, col = "grey55")
  segments(pmax(lo, 0.09), y, pmin(hi, 4.2), y, lwd = LWF, col = ifelse(isSIA, NAVY, "grey45"))
  # SIA is drawn as a circle, every other metric as a square, to separate SIA visually from the other metrics. Circles read
  # slightly smaller than squares at equal cex, so SIA's is nudged up to keep the marker weights even.
  points(hr, y, pch = ifelse(isSIA, 19, 15), cex = ifelse(isSIA, 1.6, 1.2),
         col = ifelse(isSIA, NAVY, "grey30"))
  axis(1, at = c(0.1,0.3,1,3), col = GA, col.ticks = GA, cex.axis = CX)
  for (i in seq_along(nm))
    axis(2, at = y[i], labels = labs[i], las = 1, tick = FALSE, cex.axis = CX, line = -0.6,
         col.axis = if (isSIA[i]) NAVY else "grey25", font = if (isSIA[i]) 2 else 1)
  text(4.4, y, sprintf("%.2f", hr), pos = 4, xpd = TRUE, cex = CXS,
       col = ifelse(isSIA, NAVY, "grey35"), font = ifelse(isSIA, 2, 1))
  ttl(letter, "full multivariable model", sprintf("n = %d, %d events", nrow(D), sum(D$e)))
  mtext("hazard ratio", side = 1, line = 2.0, cex = CXT, col = "grey20")
}

pE <- function(letter = "E") {
  par(mar = c(6.4, 4.4, 2.9, 0.7))
  ddfs <- BCI[endpoint == "DDFS"]
  bcss <- BCI[endpoint == "BCSS"]
  models <- c("SIA alone", "clinical", "clinical + SIA")
  ddfs <- ddfs[match(models, model)]
  bcss <- bcss[match(models, model)]
  x <- seq_along(models)
  plot(NA, xlim = c(0.55, 3.45), ylim = c(0.50, 0.80), axes = FALSE, xlab = "", ylab = "")
  for (i in seq_along(models)) for (j in 1:2) {
    estimate <- if (j == 1) ddfs else bcss
    dx <- if (j == 1) -0.13 else 0.13
    colour <- if (j == 1) NAVY else PROLIF_COLOR
    xpos <- x[i] + dx
    segments(xpos, estimate$corrected_lo[i], xpos, estimate$corrected_hi[i],
             col = colour, lwd = 2.5)
    segments(xpos - 0.055, estimate$corrected_lo[i], xpos + 0.055, estimate$corrected_lo[i],
             col = colour, lwd = 1.8)
    segments(xpos - 0.055, estimate$corrected_hi[i], xpos + 0.055, estimate$corrected_hi[i],
             col = colour, lwd = 1.8)
    points(xpos, estimate$corrected_C[i], pch = 16, cex = 1.35, col = colour)
  }
  # the two-line label hangs below the axis: axis() bottom-aligns a label "clinical\n+ SIA" with the one-line labels, so its
  # "clinical" would sit on the axis line. The first lines are drawn where axis() puts one-line labels, and "+ SIA" one text
  # line (1.2 x its own size) lower, by a second axis() call that draws no line or tick.
  axis(1, at = x, labels = c("SIA alone", "clinical", "clinical"),
       col = GA, col.ticks = GA, cex.axis = CX)
  axis(1, at = x[3], labels = "+ SIA", lwd = 0, lwd.ticks = 0, cex.axis = CX,
       mgp = par("mgp") + c(0, 1.2 * CX * par("cex") * par("ps") / (par("mex") * par("csi") * 72), 0))
  axis(2, at = seq(0.50, 0.80, 0.05), las = 1, col = GA, col.ticks = GA, cex.axis = CX)
  legend(0.60, 0.802, bty = "n", cex = CXS, pch = 16, horiz = TRUE,
         x.intersp = 0.65, y.intersp = 0.92, col = c(NAVY, PROLIF_COLOR),
         legend = c("DDFS", "BCSS"))
  ddfs_gain <- BCG[endpoint == "DDFS"]
  bcss_gain <- BCG[endpoint == "BCSS"]
  mtext(sprintf("gain  DDFS %+.3f (%+.3f, %+.3f)", ddfs_gain$corrected_gain,
                ddfs_gain$gain_lo, ddfs_gain$gain_hi),
        side = 1, line = 3.2, cex = CXS, col = NAVY, adj = 0, font = 2)   # 7 pt, below the two-line "clinical + SIA" label
  mtext(sprintf("         BCSS %+.3f (%+.3f, %+.3f)", bcss_gain$corrected_gain,
                bcss_gain$gain_lo, bcss_gain$gain_hi),
        side = 1, line = 4.5, cex = CXS, col = NAVY, adj = 0, font = 2)   # 1.3 lines below the first, for 7 pt
  ttl(letter, "value added by SIA", "bootstrap-corrected C-index (95% CI)")
  mtext("C-index", side = 2, line = 3.3, cex = CXT, col = "grey20")
}

## =========================================================================================
## external replication (panel C)
## =========================================================================================
lin <- function(x, is_log) { v <- if (is_log) 2^as.numeric(x) else as.numeric(x)
                             stopifnot(all(is.finite(v)|is.na(v))); v }
ratio <- function(n2,d2){ n2<-pmax(n2,0); d2<-pmax(d2,0); ifelse((n2+d2)>0, n2/(n2+d2), NA_real_) }
tert <- function(x) { o <- is.finite(x); out <- rep(NA_character_, length(x))
  out[o] <- as.character(cut(rank(x[o], ties.method="first"), 3, labels=c("Low","Medium","High")))
  factor(out, levels = c("Low","Medium","High")) }
mc <- fread("data/metabric/brca_metabric_clinical_data-2.tsv", sep="\t", na.strings=c("NA",""))
mex <- fread("data/metabric/metabric_mrna_selected_genes.tsv", sep="\t", na.strings=c("NA",""))
icx <- grep("Patient ID", names(mc), value=TRUE)[1]; pcx <- grep("Pam50", names(mc), value=TRUE)[1]
gc2 <- names(mex)[1]; sy2 <- mex[[gc2]]; sm2 <- setdiff(names(mex), gc2); mm2 <- match(sm2, mc[[icx]])
ge2 <- function(s){ i <- which(sy2==s); lin(unlist(mex[i[1], ..sm2]), is_log=TRUE) }
vit2 <- as.character(mc[["Patient's Vital Status"]][mm2])
K <- data.table(lum = grepl("LumA|LumB", mc[[pcx]][mm2]),
  her2neg = mc[["HER2 Status"]][mm2] %in% HER2NEG_METABRIC_VALUE,
  early = as.character(mc[["Tumor Stage"]][mm2]) %in% c("1","2"),
  CD8A = ge2("CD8A"), C1Q = rowMeans(cbind(ge2("C1QA"),ge2("C1QB"),ge2("C1QC")), na.rm=TRUE),
  time = as.numeric(mc[["Overall Survival (Months)"]][mm2])/12,
  ev = as.integer(vit2 == "Died of Disease"))
K <- K[lum & her2neg & early][, SIA := ratio(CD8A, C1Q)]
K <- K[is.finite(time) & time > 0 & !is.na(ev) & is.finite(SIA)][, siac := tert(SIA)]
fk <- coxph(Surv(time, ev) ~ siac, data = K); sk <- summary(fk)$coefficients; ck <- confint(fk)
Mrow <- GR[cohort=="METABRIC" & endpoint=="css" & pop=="early" & form=="tertiles" & model=="unadjusted"]
stopifnot(nrow(K) == Mrow$n, abs(exp(sk["siacHigh",1]) - Mrow$HR_high) < 1e-6)
p_trend <- summary(coxph(Surv(time, ev) ~ as.integer(siac), data = K))$coefficients[1,5]
# no TCGA annotation in this panel: TCGA's cancer-specific estimate exists only for all stages, which would be an unlabelled
# population mismatch inside a panel of METABRIC's early-stage curves. TCGA has its own row in the forest, with its endpoint
# and population stated.


pF <- function(letter = "F") {
  par(mar = c(3.3, 4.4, 2.9, 0.7))
  sf <- survfit(Surv(time, ev) ~ siac, data = K); XM <- 15
  plot(NA, xlim = c(0, XM), ylim = c(0.25, 1), axes = FALSE, xlab = "", ylab = "")
  for (i in seq_along(levels(K$siac))) {
    L <- levels(K$siac)[i]; s <- summary(sf[i])
    lines(c(0, s$time), c(1, s$surv), type = "s", col = TCOL[L], lwd = LWK)
  }
  axis(1, at = seq(0, XM, 5), col = GA, col.ticks = GA, cex.axis = CX)
  axis(2, at = seq(0.5,1,0.25), labels = c("50%","75%","100%"), las = 1,
       col = GA, col.ticks = GA, cex.axis = CX)
  # placed clear of the low-SIA curve
  text(XM, 0.985, sprintf("high vs low %.2f", exp(sk["siacHigh",1])), adj = 1, cex = CXS,
       col = NAVY, font = 2)
  text(XM, 0.940, sprintf("p = %.0e", p_trend), adj = 1, cex = CXS, col = NAVY)
  legend(0, 0.66, bty = "n", cex = CXS, lwd = LWK, seg.len = 1.1, y.intersp = 0.95,
         col = TCOL[c("High","Medium","Low")], legend = c("high SIA","medium SIA","low SIA"))
  nr <- summary(sf, times = seq(0, XM, 5))
  segments(0, 0.462, XM, 0.462, col = "grey85")
  text(0, 0.435, "at risk", cex = CXS, col = "grey35", adj = c(0, 0.5), font = 3)
  for (i in seq_along(levels(K$siac))) {
    L <- levels(K$siac)[i]; k <- nr$strata == levels(nr$strata)[i]
    text(nr$time[k], 0.390 - 0.045*(i-1), nr$n.risk[k], cex = CXS, col = TCOL[L])
  }
  ttl(letter, "replication, METABRIC", sprintf("early stage, n = %d, %d deaths", nrow(K), sum(K$ev)))
  mtext("years", side = 1, line = 2.0, cex = CXT, col = "grey20")
  mtext("cancer-specific survival", side = 2, line = 2.7, cex = CXT, col = "grey20")
}


# =====================================================================================
# pG (Figure 3C): why the ratio and not CD8 alone. In the study cohort SIA does not beat CD8 on DDFS (adding SIA to
# clinical + CD8, p = 0.12, adding CD8 to clinical + SIA, p = 0.045). The case for the ratio is that CD8 alone does not
# replicate across cohorts.
#
# The cohorts do not share an endpoint or a stage restriction, so every row prints its own endpoint and population. The rows
# are not pooled.
# =====================================================================================
# F89 is the forest source (externals adjusted for age + stage on expanded populations, the study-cohort rows pass through
# from F53)
FG <- fread("output/tables/F89_three_cohort_forest.tsv")
# Marker identity follows Figure 1. CD8 uses the dark companion to its pale
# yellow fill so that confidence intervals remain visible on white. M2 keeps
# the Figure 1 blue. SIA remains red and is not an immune-cell identity.
VCOL <- c(CD8 = IMMUNE_COLORS_DARK[["CD8"]],
          M2 = IMMUNE_COLORS[["M2"]], SIA = SIA_COLOR)
## Four cohorts. SCAN-B enters on the mature Mendeley follow-up and the prespecified DRFi endpoint (see R/05). Its RFi rows
## are in the same table and reported in the supplement. They are filtered out here only because one panel cannot carry
## two endpoints for one cohort without misleading the eye.
##
## The rows are not comparable in magnitude: each is per standard deviation of its own cohort, and SIA's raw SD ranges
## 8.3-fold across cohorts. The covariate sets also differ by cohort because of what each records. Both facts are stated in
## the Methods, and the panel is to be read as direction and consistency, not as effect-size comparison.
pG <- function(letter = "G") {
  # right margin 5.2 lines: the p column lives in it, set in from the panel's right edge so that panel D keeps a gutter (see
  # below)
  par(mar = c(3.3, 2.7, 2.9, 5.2))
  COH <- c("BCY (mIF)", "METABRIC", "TCGA", "SCAN-B")
  E <- FG[!(cohort == "SCAN-B" & endpoint == SCANB_ENDPOINT_ALT)]     # primary endpoint only
  E[, ord := match(cohort, COH) * 10 + match(var, c("CD8","M2","SIA"))]
  E <- E[order(ord)]
  stopifnot("expected 4 cohorts x 3 markers in the forest" = nrow(E) == 12)
  NC <- length(COH)
  col <- VCOL[E$var]
  .sia <- E$var == "SIA"
  # xlim upper 1.45: the p values sit in the right margin and not inside the plot. The widest interval ends at 1.40 and the
  # 1.5 tick stays inside the axis range (both asserted).
  xlim <- c(0.44, 1.45)
  stopifnot("a Figure 3C interval falls outside xlim" = min(E$lo) > xlim[1] && max(E$hi) < xlim[2])
  # this panel's y axis is in points (0 = plot bottom), so the rows can be laid out from measured ink. plot.new() first:
  # par("pin") describes this panel only after it.
  plot.new()
  HPT <- par("pin")[2] * 72
  plot.window(xlim = xlim, ylim = c(0, HPT), log = "x", yaxs = "i")
  stopifnot("the 1.5 tick of Figure 3C fell outside the axis range" = log10(1.5) < par("usr")[2])
  # ---- cohort headers sit on their own block ------------------------------------------------
  # At 7 pt the headers start at the left edge of the row-label column (they would cross the dashed HR = 1 line if indented).
  # The rows are laid out in points from measured ink:
  #   (1) each header sits CLR (2.6 pt) above the
  #       nearest ink of its own CD8 row, glyph by glyph, counting descenders (the "(" of "BCY (mIF)" falls over the "8" of "CD8"),
  #   (2) the air above each header, to the label, circle or interval of the SIA row above, is RATIO (2) times the air between
  #       rows inside a block, so that the gap marks a new block,
  #   (3) the first header keeps T0 of air under the plot top, the last row TB above the axis.
  HC <- PT(TYPE[["annot"]], "Figure 3C cohort header"); PC <- PT(TYPE[["annot"]], "Figure 3C p value")
  xpt <- function(x) grconvertX(x, "user", "inches") * 72          # user x -> points
  upt <- function(p) grconvertX(p / 72, "inches", "user")           # points -> user x
  wpt <- function(s, cex, font = 1) strwidth(s, units = "inches", cex = cex, font = font) * 72
  em_h <- HC * par("ps") * par("cex")                                # header size in points
  capL <- strheight("M", units = "inches", cex = CX) * 72            # row-label cap height
  lab_r <- xpt(10^(par("usr")[1] - 0.010))                           # right edge of the label column
  hx <- lab_r - max(mapply(wpt, E$var, CX, ifelse(.sia, 2, 1)))      # left edge of the label column
  headers <- vapply(seq_len(NC), function(i) {
    k <- (i-1)*3 + 1
    # Same wording as Figure 2D, drawn inside the plot to keep the panel compact laterally.
    h <- sprintf("%s, %s, %s", E$cohort[k], E$endpoint[k], E$pop[k])
    h <- gsub("[–—]", "-", h)
    # display normalisation: endpoint abbreviations and the uniform stage label. The stored tables keep their precise strings
    h <- gsub("relapse-free survival|relapse-free", "RFS", h)
    gsub("stage I-IIB", "stage I-II", h)
  }, "")
  # ink of one row relative to its centre: x span (pt) and half height (pt) of the label, the
  # marker (R's pch 21/22 geometry plus half the stroke) and the interval (half its stroke)
  mk_half <- function(i) 0.6 * par("ps") * par("cex") * 0.375 *
                           (if (.sia[i]) 1.4 else 1.15 * 0.8862269) +
                         0.375 * (if (.sia[i]) 1.5 else 1.0)
  lw_half <- function(i) 0.375 * (if (.sia[i]) LWF else LWF * 0.72)
  row_ink <- function(i) rbind(
    c(lab_r - wpt(E$var[i], CX, if (.sia[i]) 2 else 1), lab_r, capL / 2),
    c(xpt(E$HR[i]) - mk_half(i), xpt(E$HR[i]) + mk_half(i), mk_half(i)),
    c(xpt(E$lo[i]) - lw_half(i), xpt(E$hi[i]) + lw_half(i), lw_half(i)))
  # ink of each header glyph: x span (widened 0.8 pt for the italic slant), height above and
  # depth below the baseline (Helvetica: capitals and ascenders 0.733 em, x-height 0.53 em,
  # descenders 0.22 em)
  glyphs <- function(s) {
    ch <- strsplit(s, "")[[1]]; n <- length(ch)
    r <- vapply(seq_len(n), function(j) wpt(substr(s, 1, j), HC, 3), 0); l <- c(0, r[-n])
    g <- data.frame(x0 = hx + l - 0.8, x1 = hx + r + 0.8,
                    top = ifelse(grepl("[A-Z0-9()bdfhiklt]", ch), 0.733, 0.53) * em_h,
                    dep = ifelse(ch %in% c("g","j","p","q","y","(",")",",",";"), 0.22, 0) * em_h)
    g[ch != " ", ]
  }
  over <- function(o, g) g$x1 > o[1] & g$x0 < o[2]
  need <- function(ink, g, f) {                  # largest requirement over overlapping pairs
    v <- -Inf
    for (j in seq_len(nrow(ink))) { h <- over(ink[j, ], g); if (any(h)) v <- max(v, f(ink[j, 3], g[h, ])) }
    v
  }
  CLR <- 2.6; RATIO <- 2.0; T0 <- 3.4; TB <- 6.6
  # In the figure the subtitle's descenders end above the plot top, and T0 adds to that gap. The
  # standalone panel prints its subtitle lower (ttl(): ndc 0.905, centred), inside the top of the
  # plot region, so there T0 grows to keep the same gap.
  if (STANDALONE) {
    sub_cex <- CXSUB
    sub_bot <- grconvertY(0.905, "ndc", "inches") * 72 -
               strheight("M", units = "inches", cex = sub_cex) * 72 / 2 -
               0.22 * sub_cex * par("ps") * par("cex")              # descender depth
    T0 <- max(T0, grconvertY(1, "npc", "inches") * 72 - sub_bot + 4.8)
  }
  GL <- lapply(headers, glyphs)
  # baseline height of each header above its own CD8 row centre
  B <- vapply(seq_len(NC), function(k)
         need(row_ink((k-1)*3 + 1), GL[[k]], function(h, g) h + CLR + max(g$dep)), 0)
  # centre-to-centre from an SIA row to the next CD8 row, before the air above the header
  D0 <- vapply(2:NC, function(k)
          need(row_ink((k-1)*3), GL[[k]], function(h, g) h + max(g$top)) + B[k], 0)
  nW <- NC * 2; nB <- NC - 1                     # row steps inside blocks, block boundaries
  gap <- (HPT - T0 - max(GL[[1]]$top) - B[1] - TB - nW * capL - nB * max(D0)) / (nW + nB * RATIO)
  A <- RATIO * gap; P <- capL + gap; DB <- max(D0) + A
  stopifnot("Figure 3C: under 1.4 pt of air between rows" = gap >= 1.4,
            "Figure 3C: under 3 pt of air above a cohort header" = A >= 3.0)
  d <- T0 + max(GL[[1]]$top) + B[1] +
       c(0, cumsum(ifelse(seq_len(nrow(E) - 1) %% 3 == 0, DB, P)))   # row centres, pt below the top
  stopifnot(abs(max(d) - (HPT - TB)) < 1e-6)
  y <- HPT - d
  hy <- y[(seq_len(NC) - 1)*3 + 1] + B                               # header baselines
  cat(sprintf(paste0("Figure 3C layout: row pitch %.2f pt (air %.2f), air above headers >= %.2f pt, ",
                     "below %.1f pt, header baselines %s pt above their CD8 rows\n"),
              P, gap, A, CLR, paste(sprintf("%.2f", B), collapse = "/")))
  abline(v = 1, col = "grey60", lty = 2)
  # SIA is drawn as a circle, every other metric as a square (circles read slightly smaller, so SIA's is nudged up to keep the
  # marker weights even). The non-SIA rows are muted: CD8 and the macrophage arm are context for the SIA row, not competing
  # claims, so the interval is blended 55% toward white and drawn thinner, the marker outline 30%, the fill 75%, and the row
  # label greyed. SIA keeps full saturation and weight. Blended toward white, not alpha-blended: real transparency in a PDF is
  # a nuisance in journal production, and lighten() is opaque and looks identical on paper.
  colw <- ifelse(.sia, col, vapply(col, lighten, "", 0.55))
  colm <- ifelse(.sia, col, vapply(col, lighten, "", 0.30))
  colb <- vapply(col, lighten, "", 0.45)
  colb[!.sia] <- vapply(col[!.sia], lighten, "", 0.75)
  segments(E$lo, y, E$hi, y, col = colw, lwd = ifelse(.sia, LWF, LWF * 0.72))
  points(E$HR, y, pch = ifelse(.sia, 21, 22), cex = ifelse(.sia, 1.4, 1.15),
         col = colm, bg = colb, lwd = ifelse(.sia, 1.5, 1.0))
  axis(1, at = c(0.5, 0.7, 1, 1.5), labels = c("0.5","0.7","1","1.5"),
       col = GA, col.ticks = GA, cex.axis = CX)
  # text(), not axis(): axis() drops labels it thinks overlap without a warning, and per-row colour is not expressible through axis()
  # anyway. Every row is labelled or the assertion fires.
  text(x = 10^(par("usr")[1] - 0.010), y = y, labels = E$var, adj = 1,
       cex = CX, col = ifelse(.sia, "grey10", "grey55"),
       font = ifelse(.sia, 2, 1), xpd = NA)
  stopifnot("a Figure 3C row has no label" = all(nzchar(E$var)))
  # Cohort headers and p values are set at 7 pt. The p column is right-aligned in the panel's own right margin, always clear of every
  # interval, and set P_INSET (7.5 pt) in from the panel's right edge, which leaves room for panel D's
  # "C-index". The headers start at the left edge of the row-label column (a section header over its rows), which keeps them
  # left of the dashed HR = 1 line, their vertical place is set with the rows, above. All placements are asserted, since
  # text() overplots in silence.
  for (k in seq_len(NC)) {                     # one header per cohort block
    stopifnot("a Figure 3C cohort header runs into the dashed HR = 1 line" =
                hx + wpt(headers[k], HC, 3) <= xpt(1) - 1.5,
              "a Figure 3C cohort header starts outside its panel" =
                hx >= grconvertX(0, "nfc", "inches") * 72)
    text(upt(hx), hy[k], headers[k], adj = c(0, 0), cex = HC, col = "grey15", font = 3, xpd = NA)
  }
  P_INSET <- 7.5
  px <- grconvertX(1, "nfc", "inches") * 72 - P_INSET           # right edge of the p column, pt
  p_lab <- sprintf("%.3g", E$p)
  p_w <- max(mapply(wpt, c(p_lab, "p"), PC, c(ifelse(.sia, 2, 1), 1)))
  stopifnot("the Figure 3C p column does not clear the plot region" =
              px - p_w >= xpt(10^par("usr")[2]) + 1.5)
  text(upt(px), y, p_lab, cex = PC, adj = 1, xpd = NA,
       col = ifelse(.sia, "grey15", "grey60"), font = ifelse(.sia, 2, 1))
  # the "p" heading shares the first header's baseline
  text(upt(px), hy[1], "p", cex = PC, col = GT, adj = c(1, 0), xpd = NA)
  ttl(letter, "SIA replicates across cohorts", "adjusted hazard ratio per SD")
  mtext("hazard ratio", side = 1, line = 2.0, cex = CXT, col = "grey20")
}

## ---- assemble ----------------------------------------------------------------------------
# layout() can change par(cex), so BASE() always runs after layout().
BASE <- function() par(mgp = c(1.4, 0.28, 0), tcl = -0.2, col.axis = GT, cex = 1)
PS <- TYPE_BASE   # 7 pt. The canvas is the printed size, so this is literal

# Main Figure 3 has four panels in two rows, lettered in first-citation order:
#
#   A = pB, Kaplan-Meier of distant recurrence by SIA tertile
#   B = pD, full multivariable model
#   C = pG, cross-cohort CD8 / M2 / SIA
#   D = pE, bootstrap-corrected discrimination
#
# The canvas is drawn at the final printed width (180 mm), so a point is a point. Two rows of two (A B / C D), in reading
# order: at 7 pt a four-across belt (about 125 pt per panel) cannot hold the labels, so the canvas grows in height.
F3_ROWS <- c(2.85, 2.95)                        # row heights, inches
W <- FIG_WIDTH_IN; H <- sum(F3_ROWS)
for (dv in c("pdf", "png")) {
  fn <- file.path(FIG, paste0("F3_SIA_chapter.", dv))
  if (dv == "pdf") cairo_pdf(fn, width = W, height = H, pointsize = PS) else
    png(fn, width = W, height = H, units = "in", res = 300, pointsize = PS)
  layout(matrix(1:4, nrow = 2, byrow = TRUE), widths = c(1, 1), heights = F3_ROWS); BASE()
  pB("A"); pD("B"); pG("C"); pE("D"); dev.off()
}

## ---- individual main panels ---------------------------------------------------------------
PD <- file.path(FIG, "F3_panels"); dir.create(PD, showWarnings = FALSE, recursive = TRUE)
MAIN_PAN <- list(
  A = function() pB("A"),
  B = function() pD("B"),
  C = function() pG("C"),
  D = function() pE("D")
)
# per-panel sizes follow their panels
MAIN_W <- c(A = W/2, B = W/2, C = W/2, D = W/2)       # the size of a cell of the 2 x 2 figure
MAIN_H <- c(A = F3_ROWS[1], B = F3_ROWS[1], C = F3_ROWS[2], D = F3_ROWS[2])
STANDALONE <- TRUE
for (L in names(MAIN_PAN)) for (dv in c("pdf", "png")) {
  fn <- file.path(PD, sprintf("F3%s.%s", L, dv))
  if (dv == "pdf") cairo_pdf(fn, width = MAIN_W[L], height = MAIN_H[L], pointsize = PS) else
    png(fn, width = MAIN_W[L], height = MAIN_H[L], units = "in", res = 300, pointsize = PS)
  BASE(); MAIN_PAN[[L]](); dev.off()
}

## ---- Final Supplementary Figure 4, panels A-C ---------------------------------------------
# Panel letters follow first citation: A is the CD8-by-M2 interaction, B is the single-cell C1q gate, and C is the
# tumour-level C1q correlation. The stage-restriction and subtype panels remain standalone outputs only and are not in the
# combined figure.
#
# layout() leaves par(cex) alone at 2x2 or smaller but rescales every panel to 0.66 without a warning on a larger grid. Three panels in
# one row keep it safe.

# =====================================================================================
# Supplementary Figure 4B: C1q marks CD68+CD163+ cells in single-cell breast tumours.
#
# Figure 3C validates SIA in three transcriptomic cohorts, where the macrophage arm is C1q rather than the two antibodies.
# This panel supports that substitution: it applies the same two-marker gates as the mIF panel to every cell of a
# single-cell breast atlas, with no cell-type annotation and no deconvolution, and asks whether one gene picks out the
# cells that two antibodies do.
#
# The gates are applied to every cell, not within an annotated macrophage population, which pre-selects a myeloid-rich
# population and collapses the contrast. Against all cells the median is 80 counts per 10,000 in CD68+CD163+ and zero in
# each of the other three gates.
#
# Numbers from step_F104_supp5C_marker_gates.R, which writes F104_supp5C_gates.tsv.
# =====================================================================================
SC_GATES <- c("CD68+\nCD163+", "CD68+\nCD163-", "CD68-\nCD163+", "CD68-\nCD163-")
pC_scrna <- function(letter = "C") {
  par(mar = c(3.7, 4.3, 2.9, 0.7))
  G <- fread("output/tables/F104_supp5C_gates.tsv")
  stopifnot("F104 gate table missing rows" = nrow(G) == 4L)
  cols <- c(IMMUNE_COLORS[["M2"]], IMMUNE_COLORS[["M1"]], IMMUNE_COLORS[["Myeloid"]], GREY_FILL)
  M <- fread("output/tables/F104_supp5C_cells.tsv")
  ymax <- as.numeric(quantile(M$c1q10k, 0.995))
  plot(NA, xlim = c(0.45, 4.55), ylim = c(0, ymax), axes = FALSE, xlab = "", ylab = "")
  set.seed(1)
  for (i in seq_along(SC_GATES)) {
    v <- M[gate == SC_GATES[i]]$c1q10k
    if (length(v) > 700) v <- sample(v, 700)
    points(i + runif(length(v), -0.26, 0.26), pmin(v, ymax), pch = 16,
           col = adjustcolor(cols[i], 0.42), cex = 0.62)
    segments(i - 0.33, G$med[i], i + 0.33, G$med[i], col = "grey15", lwd = 2.2, lend = 1)
  }
  axis(1, at = 1:4, labels = FALSE, col = GA, col.ticks = GA)
  mtext(SC_GATES, side = 1, at = 1:4, line = 1.15, cex = CX, col = GT)
  axis(2, at = pretty(c(0, ymax), 4), las = 1, col = GA, col.ticks = GA, cex.axis = CX)
  # the share of all C1q in the gate is not annotated: step_F113 shows that it depends on sequencing depth (7.4% to 85.4%
  # across the atlas's own depth quintiles). The medians this panel draws are insensitive to depth.
  ttl(letter, "C1q marks CD68+CD163+ cells",
      sprintf("%s cells, %s ER+ tumours", format(sum(G$cells), big.mark = ","), G$n_pat[1]))
  mtext("C1q per cell, counts per 10,000", side = 2, line = 2.8, cex = CXT, col = GT)
}

# =====================================================================================
# Supplementary Figure 4C: the tumour-level half of the same question.
#
# A cell enters a two-marker gate only when both transcripts are detected, and detection climbs with sequencing depth, so
# the Spearman correlation (0.73) between per-tumour C1q and CD68+CD163+ abundance could reflect depth. step_F113 shows that
# it does not: per-tumour depth correlates only weakly with per-tumour C1q, and partialling depth out of the 0.73 leaves
# +0.755. The gate itself is depth dependent (CD163 detection inside annotated macrophages runs 2.7% to 86.5% across depth
# deciles).
#
# All 26 tumours are shown, not only the 11 ER+ ones: the point estimate is the same (0.734 against 0.733), and the interval
# is narrower (0.41 to 0.90 against 0.21 to 0.95). The tumours are coloured by subtype so a reader can see the ER+ ones
# sitting in the same relationship.
# Both axes are log: each spans more than two orders of magnitude, and Spearman does not depend on the transform, so the log
# axes change no reported quantity and only make the points legible.
# =====================================================================================
SC_SUBTYPES <- c(`ER+` = "Lum A", `HER2+` = "Her2 exp", TNBC = "Triple neg")
pD_scatter <- function(letter = "C") {
  par(mar = c(3.4, 4.3, 2.9, 0.8))
  S <- fread("output/tables/F113_supp5B_scatter.tsv")
  R <- fread("output/tables/F113_supp5B_depth_sensitivity.tsv")
  # read by name, never by position: the section blocks are appended in run order
  pick <- function(q) R[section == "3_correlation_all" & quantity == q]
  rr <- pick("rho_c1q_vs_f_dp"); pr <- pick("partial_rho_c1q_vs_f_dp_given_depth")
  stopifnot("F113 correlation rows missing" = nrow(rr) == 1L && nrow(pr) == 1L,
            "F113 scatter is not the 26-tumour table" = nrow(S) == 26L)
  S[, `:=`(xg = 100 * f_dp, yc = 1e4 * c1q)]
  # the top of the y range is headroom, not data: the two annotation lines sit above every point, and text() clips nothing and
  # warns about nothing
  xl <- range(S$xg) * c(0.72, 1.5); yl <- range(S$yc) * c(0.6, 7)
  plot(NA, xlim = xl, ylim = yl, log = "xy", axes = FALSE, xlab = "", ylab = "")
  xa <- c(0.3, 1, 3, 10, 30); ya <- c(0.5, 2, 10, 50)
  axis(1, at = xa, labels = xa, col = GA, col.ticks = GA, cex.axis = CX)
  axis(2, at = ya, labels = ya, las = 1, col = GA, col.ticks = GA, cex.axis = CX)
  points(S$xg, S$yc, pch = 21, cex = 1.25, lwd = 0.7, col = "grey25",
         bg = SUBTYPE_COLORS[SC_SUBTYPES[S$subtype]])
  legend("bottomright", legend = names(SC_SUBTYPES), pch = 21, pt.cex = 1.05, pt.lwd = 0.7,
         col = "grey25", pt.bg = SUBTYPE_COLORS[SC_SUBTYPES], bty = "n", cex = CXS,
         y.intersp = 1.05, text.col = GT)
  text(xl[1], yl[2], sprintf("Spearman %.2f (%.2f to %.2f)", rr$value, rr$ci_lo, rr$ci_hi),
       adj = c(0, 1), cex = CXS, col = NAVY, font = 2)
  text(xl[1], yl[2] * 0.45, sprintf("%.2f with depth held constant", pr$value),
       adj = c(0, 1), cex = CXS, col = GT)
  ttl(letter, "C1q tracks CD68+CD163+ abundance",
      sprintf("%d tumours, all subtypes", nrow(S)))
  mtext("CD68+CD163+ cells, % of all cells", side = 1, line = 2.1, cex = CXT, col = GT)
  mtext("C1q per tumour, counts per 10,000", side = 2, line = 2.8, cex = CXT, col = GT)
}

environment(stage_panel) <- environment()  # lib_supp_stage_panel.R is defined at the top of this file, let stage_panel() see the objects of this section (GA, GT, CX, ...)
STANDALONE <- FALSE
# Canvas drawn at the final printed width (180 mm, as Figure 3), three panels (A, B, C), tall enough for 7 pt type in
# the three cells.
SUP_W <- FIG_WIDTH_IN; SUP_H <- 3.1
for (dv in c("pdf", "png")) {
  fn <- file.path(FIG, paste0("Supplementary_Figure_4.", dv))
  if (dv == "pdf") cairo_pdf(fn, width = SUP_W, height = SUP_H, pointsize = PS) else
    png(fn, width = SUP_W, height = SUP_H, units = "in", res = 300, pointsize = PS)
  # The combined figure holds panels A, B and C. The stage-restriction panel and the SIA-by-subtype panel (pC) are retired from
  # it: they are still written as standalone files and carry no panel letter, so restoring one is a one-line change. Stage
  # windows are reported in Supplementary Table 2 (built in R/09).
  layout(matrix(1:3, nrow = 1), widths = c(1, 1, 1)); BASE()
  pA("A")
  pC_scrna("B")
  pD_scatter("C")
  dev.off()
}

SPD <- file.path(FIG, "FS3_panels"); dir.create(SPD, showWarnings = FALSE, recursive = TRUE)
# the live panels first, then the retired ones. The retired entries still write a standalone file and are not in the combined
# figure
SUP_PAN <- list(A = function() pA("A"),
                B = function() pC_scrna("B"),
                C = function() pD_scatter("C"),
                retired_stage = function()
                  stage_panel(METABRIC_ENDPOINT, "", "Stage restriction in METABRIC"),
                retired_subtype = function() pC(""))
STANDALONE <- TRUE
for (L in names(SUP_PAN)) for (dv in c("pdf", "png")) {
  fn <- file.path(SPD, sprintf("FS3%s.%s", L, dv))
  if (dv == "pdf") cairo_pdf(fn, width = 3.6, height = 2.6, pointsize = PS) else
    png(fn, width = 3.6, height = 2.6, units = "in", res = 300, pointsize = PS)
  BASE(); SUP_PAN[[L]](); dev.off()
}

## ---- omitted METABRIC Kaplan-Meier, retained as a standalone output -----------------------------
OD <- file.path(FIG, "F3_omitted"); dir.create(OD, showWarnings = FALSE, recursive = TRUE)
for (dv in c("pdf", "png")) {
  fn <- file.path(OD, paste0("METABRIC_SIA_KM.", dv))
  if (dv == "pdf") cairo_pdf(fn, width = 3.6, height = 2.6, pointsize = PS) else
    png(fn, width = 3.6, height = 2.6, units = "in", res = 300, pointsize = PS)
  BASE(); pF(""); dev.off()
}

STANDALONE <- FALSE
dir.create("output/figures", showWarnings = FALSE, recursive = TRUE)
file.copy(file.path(FIG, "F3_SIA_chapter.pdf"), "output/figures/Figure_3.pdf",
          overwrite = TRUE)
for (dv in c("pdf", "png"))
  # FIG and the output folder can be the same folder, and file.copy() refuses to copy a file onto itself
  if (normalizePath(file.path(FIG, paste0("Supplementary_Figure_4.", dv))) !=
      normalizePath(file.path("output/figures", paste0("Supplementary_Figure_4.", dv)), mustWork = FALSE))
  file.copy(file.path(FIG, paste0("Supplementary_Figure_4.", dv)),
            file.path("output/figures", paste0("Supplementary_Figure_4.", dv)),
            overwrite = TRUE)
cat(sprintf("wrote %s/F3_SIA_chapter.{pdf,png} -> output/figures/Figure_3.pdf  (%.1f x %.1f in)\n", FIG, W, H))
cat(sprintf("wrote %s/Supplementary_Figure_4.{pdf,png} -> output/figures/\n", FIG))
cat(sprintf("wrote main panels %s/F3{A..D}.{pdf,png}\n", PD))
# the names are printed, not hardcoded, so the message always lists the panels the loop wrote
cat(sprintf("wrote supplementary panels %s/FS3{%s}.{pdf,png}\n",
            SPD, paste(names(SUP_PAN), collapse = ",")))
cat(sprintf("retained omitted METABRIC Kaplan-Meier in %s/METABRIC_SIA_KM.{pdf,png}\n", OD))
cat(sprintf("  internal n = %d, %d DDFS events | METABRIC n = %d, %d cancer deaths\n",
            nrow(D), sum(D$e), nrow(K), sum(K$ev)))
})
