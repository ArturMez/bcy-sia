# 02_endpoints_and_tcga_hne.R
# Corrected endpoint times for the BCY cohort, and the PathExplore H&E features of TCGA-BRCA.
#
# Produces (not a figure itself, both feed Figure 2 and everything on BCY survival):
#   data/bcy_mif/BCY_endpoint_time_patch.tsv   corrected BCSS and DDFS times (read by bcy_apply_endpoint_fix() in 00_functions.R)
#   output/tables/F106_endpoint_time_fix_summary.tsv, F106_endpoint_time_fix_LOG.txt
#   output/tables/A10_pathexplore_tcga_features.tsv   TCGA H&E morphology panel of Figure 2B
#   output/tables/A10_pathexplore_tcga_LOG.txt
#
# Inputs (under data/):
#   data/bcy_mif/BCY_workingr_832_updated_211024.sav
#   data/other/BCY_cleanfile_notpnr_1158_211024_merged.sav          (parent database, used by F106 only)
#   data/pathexplore/TCGA_BRCA_HIFs.tsv                             (or, if absent, converted once from
#       data/other/TCGA_BRCA_Harmonized_HIFs_20231120.xlsx, needs python3 with openpyxl)
#   data/tcga_brca/TCGA_BRCA_clin.rds, data/tcga_brca/TCGA_CDR_xena_sp.tsv
#
# Original scripts merged, in order: step_F106_endpoint_time_fix.R, step_A10_pathexplore_tcga.R
# Run from the repository root:  Rscript R/02_endpoints_and_tcga_hne.R

source("R/00_functions.R")

# ---- step_F106_endpoint_time_fix.R: corrected BCSS/DDFS times (endpoint patch) -------------------
local({
# Builds a patch table with corrected BCSS time to death (and the DDFS censoring-at-death correction),
# keyed by AnnUnit, for the 832 women. In the working file futime2021 is not always the time to death:
# for patients dead at the 2012 review (196) and for 9 of the 59 deaths found in 2021 it ends at the
# last visit. The corrected time is the recorded death date minus the journal diagnosis date.
# Feeds Figure 2 and all BCY survival analyses. Writes the patch table, a summary table and a log.
suppressWarnings(suppressMessages({ library(foreign); library(survival); library(data.table) }))
options(warn = 1, width = 200)
LOG <- "output/tables/F106_endpoint_time_fix_LOG.txt"
sink(LOG, split = TRUE)
cat("step_F106_endpoint_time_fix.R: run", format(Sys.time(), "%Y-%m-%d %H:%M"), "\n\n")

SAV    <- "data/bcy_mif/BCY_workingr_832_updated_211024.sav"
PARENT <- "data/other/BCY_cleanfile_notpnr_1158_211024_merged.sav"
rd <- function(f) suppressWarnings(read.spss(f, use.value.labels = TRUE, to.data.frame = TRUE,
                                             max.value.labels = Inf, trim.factor.names = TRUE))
dd <- rd(SAV)
stopifnot(nrow(dd) == 832L, !any(duplicated(dd$AnnUnit)))
spss_date <- function(x) as.Date(x / 86400, origin = "1582-10-14")
lv <- function(x) trimws(as.character(x))

# Time origin: every time variable here (DDFStime2021, futime2021, futime) is measured from the journal
# diagnosis date diadtm_journal_1, not from the registry date diadtm_1 (the two differ by 0 to 735 days).
# futime = EOFU - diadtm_journal_1 and DDFStime2021 = Distantmet_datum - diadtm_journal_1. The corrected
# BCSS time keeps this origin.
diag_d   <- spss_date(dd$diadtm_journal_1)
eofu_d   <- spss_date(dd$EOFU)
visit_d  <- spss_date(dd$Visitdate)
dead_2012 <- lv(dd$Cens) == "Dead"                          # dead at the 2012 review (old file)
dead_2021 <- lv(dd$Cens2021) == "Dead"
bcd_2021  <- lv(dd$BCcens2021) == "Breast cancer death"
bcd_2012  <- lv(dd$BCcens) == "Breast cancer"
dr_2021   <- lv(dd$DDFScens2021) == "Distant recurrence"
t_fu21    <- as.numeric(dd$futime2021)
t_fu_old  <- as.numeric(dd$futime)
t_ddfs21  <- as.numeric(dd$DDFStime2021)
t_eofu    <- as.numeric(eofu_d - diag_d) / 365.25
t_visit   <- as.numeric(visit_d - diag_d) / 365.25

cat("Patients 832, dead at 2012 review", sum(dead_2012), "(breast cancer", sum(bcd_2012), "),",
    "dead by 2021", sum(dead_2021), "(breast cancer", sum(bcd_2021), "), new deaths", sum(dead_2021 & !dead_2012), "\n")

## ---- 1. prove the defect on the file itself ----------------------------------------------------
d_visit <- t_fu21[dead_2012] - t_visit[dead_2012]           # futime2021 vs diagnosis->2012 visit
d_eofu  <- t_fu_old[dead_2012] - t_eofu[dead_2012]          # old futime vs diagnosis->EOFU
cat(sprintf("\nAmong the %d dead at 2012: median |futime2021 - (Visitdate - diag)| = %.4f y (q90 %.3f), ",
            sum(dead_2012), median(abs(d_visit)), quantile(abs(d_visit), .9)))
cat(sprintf("median |futime - (EOFU - diag)| = %.4f y (max %.4f)\n", median(abs(d_eofu)), max(abs(d_eofu))))
stopifnot(median(abs(d_visit)) < 0.01, max(abs(d_eofu)) < 0.01)
stopifnot(all(eofu_d[dead_2012] <= visit_d[dead_2012]))
cat(sprintf("futime2021 - futime among them: median %.2f y (range %.2f to %.2f)\n",
            median(t_fu21[dead_2012] - t_fu_old[dead_2012]), min(t_fu21[dead_2012] - t_fu_old[dead_2012]),
            max(t_fu21[dead_2012] - t_fu_old[dead_2012])))
cat(sprintf("Earliest breast-cancer death as used: %.2f y, KM P(BC death) at 5 y as used: %.4f\n",
            min(t_fu21[bcd_2021]), 1 - summary(survfit(Surv(t_fu21, bcd_2021) ~ 1), times = 5, extend = TRUE)$surv))

## ---- 2. parent cross-check: the 2021 deaths have real dates --------------------------------------
pp <- rd(PARENT); mm <- match(dd$AnnUnit, pp$AnnUnit); stopifnot(!any(is.na(mm)))
stopifnot(all(pp$futime2021[mm] == t_fu21), all(pp$EOFU[mm] == dd$EOFU))
newdead <- dead_2021 & !dead_2012
# Visitdate2021, the origin of futime2021, is the later of Visitdate_2 and Visitdate, and Visitdate_2 is a
# last follow-up date, not a death date. AVDTM_2 is the 2021 register death date: present for exactly
# the 59 deaths found in 2021 and for nobody else, never before diagnosis, never before a recorded
# distant metastasis. It equals Visitdate_2 for 56 of the 59 and differs for three, so nine of the 59
# carry a futime2021 that is not the time to death.
avdtm2_d <- spss_date(pp$AVDTM_2[mm])
t_av2    <- as.numeric(avdtm2_d - diag_d) / 365.25
stopifnot(sum(!is.na(avdtm2_d)) == sum(newdead), all(!is.na(avdtm2_d[newdead])),
          all(avdtm2_d[newdead] >= diag_d[newdead]))
.bad <- which(newdead & abs(t_fu21 - t_av2) > 1e-9)
cat(sprintf("2021 deaths whose futime2021 is not the register death date: %d (%s)\n",
            length(.bad), paste(dd$AnnUnit[.bad], collapse = ", ")))
cat(sprintf("  overstated (death before the recorded date): %d, understated: %d, worst |error| %.2f y\n",
            sum(t_fu21[.bad] > t_av2[.bad]), sum(t_fu21[.bad] < t_av2[.bad]),
            max(abs(t_fu21[.bad] - t_av2[.bad]))))
cat(sprintf("Parent cross-check: Visitdate_2 present for %d of %d deaths found in 2021, Cens_2 recorded for %d of %d patients alive in 2012. No 2021 contact date for %d of the %d alive in 2021\n",
            sum(!is.na(pp$Visitdate_2[mm][newdead])), sum(newdead), sum(!is.na(pp$Cens_2[mm][!dead_2012])), sum(!dead_2012),
            sum(is.na(pp$Visitdate_2[mm][!dead_2021])), sum(!dead_2021)))
stopifnot(all(!is.na(pp$Visitdate_2[mm][newdead])))

## ---- 3. the corrected times ---------------------------------------------------------------------
# One rule for both halves of the cohort: the time to death is the death date, whichever file
# recorded it (EOFU for the 196 dead at the 2012 review, AVDTM_2 for the 59 found in 2021).
bcss_time <- t_fu21
bcss_time[dead_2012] <- t_fu_old[dead_2012]                 # EOFU - diadtm_journal_1, exactly
bcss_time[newdead]   <- t_av2[newdead]                      # AVDTM_2 - diadtm_journal_1
bcss_src  <- ifelse(dead_2012, "EOFU (2012 file)",
             ifelse(newdead,   "AVDTM_2 (2021 register)", "not dead"))
bcss_changed <- abs(bcss_time - t_fu21) > 1e-9
# DDFS: censor at death for anyone who died without a distant recurrence and whose DDFS clock
# runs past the death date. The death date, not t_fu21, is used for the 2021 deaths.
ddfs_time <- t_ddfs21
ddfs_cens_at_death <- !dr_2021 & dead_2021 & (t_ddfs21 > bcss_time + 1e-9)
ddfs_time[ddfs_cens_at_death] <- bcss_time[ddfs_cens_at_death]
cat("DDFS censored at death:", sum(ddfs_cens_at_death),
    "( 2012 deaths", sum(ddfs_cens_at_death & dead_2012),
    ", 2021 deaths", sum(ddfs_cens_at_death & newdead), ")\n")
stopifnot(sum(ddfs_cens_at_death & dead_2012) == 27L, sum(ddfs_cens_at_death & newdead) == 3L)
met_after_death <- which(dead_2021 & dr_2021 & bcd_2021 & t_ddfs21 > bcss_time + 1e-9)
cat("Breast-cancer deaths with a metastasis date after the death date (kept as the death date, listed):",
    paste(dd$AnnUnit[met_after_death], collapse = ", "), "\n")

## ---- 4. post-fix check ----------------------------------------------------------------------------
# bcss_time is not bounded above by t_fu21: for three of the 2021 deaths (9271, 9293, 9864) Visitdate_2
# is an earlier contact date, so the correction moves them later. The conditions that always hold are: the
# time is positive, no death precedes its own distant metastasis except one known case, and the DDFS
# clock never lengthens.
stopifnot(all(bcss_time > 0), all(ddfs_time <= t_ddfs21 + 1e-9))
stopifnot(all(bcss_time[dead_2012] <= t_fu21[dead_2012] + 1e-9))
stopifnot(length(met_after_death) == 1L)
cat(sprintf("BCSS time moved earlier for %d and later for %d patients\n",
            sum(bcss_time < t_fu21 - 1e-9), sum(bcss_time > t_fu21 + 1e-9)))
km5 <- function(tt, ev, at) 1 - summary(survfit(Surv(tt, ev) ~ 1), times = at, extend = TRUE)$surv
rec_to_death <- function(tt) median((tt - t_ddfs21)[bcd_2021 & dr_2021])
S <- data.table(
  quantity = c("BC deaths (n)", "DDFS events (n)",
               "P(BC death) 5 y", "P(BC death) 10 y", "P(BC death) 15 y",
               "earliest BC death (y)", "median recurrence->BC death (y)",
               "median follow-up (plain, y)", "median follow-up reverse-KM vital status (y)",
               "median follow-up reverse-KM DDFS (y)"),
  as_used   = c(sum(bcd_2021), sum(dr_2021), km5(t_fu21, bcd_2021, 5), km5(t_fu21, bcd_2021, 10), km5(t_fu21, bcd_2021, 15),
                min(t_fu21[bcd_2021]), rec_to_death(t_fu21), median(t_fu21),
                summary(survfit(Surv(t_fu21, 1 - dead_2021) ~ 1))$table["median"],
                summary(survfit(Surv(t_ddfs21, 1 - dr_2021) ~ 1))$table["median"]),
  corrected = c(sum(bcd_2021), sum(dr_2021), km5(bcss_time, bcd_2021, 5), km5(bcss_time, bcd_2021, 10), km5(bcss_time, bcd_2021, 15),
                min(bcss_time[bcd_2021]), rec_to_death(bcss_time), median(bcss_time),
                summary(survfit(Surv(bcss_time, 1 - dead_2021) ~ 1))$table["median"],
                summary(survfit(Surv(ddfs_time, 1 - dr_2021) ~ 1))$table["median"]))
print(S[, .(quantity, as_used = round(as_used, 4), corrected = round(corrected, 4))])
stopifnot(S[quantity == "P(BC death) 5 y", corrected] > 0.05, S[quantity == "P(BC death) 5 y", corrected] < 0.20,
          S[quantity == "median recurrence->BC death (y)", corrected] > 1, S[quantity == "median recurrence->BC death (y)", corrected] < 3)

## ---- 5. what it does to the published BCSS models, and to DDFS if censored at death ----------------
z <- function(v) (v - mean(v, na.rm = TRUE)) / sd(v, na.rm = TRUE)
DT <- data.table(AnnUnit = dd$AnnUnit, siaz = z(as.numeric(dd$SIA)),
                 sia_grp = factor(lv(dd$SIA_cat), levels = c("Low", "Medium", "High")),
                 age = factor(ifelse(grepl("^<", lv(dd$Age_cat_2)), "<40", ">=40"), levels = c(">=40", "<40")),
                 gr = factor(lv(dd$Elston_final_NE)), st = factor(lv(dd$Stage_TNM_44)), sy = factor(lv(dd$Syst_treat_NE)),
                 dm = factor(lv(dd$diadtm_final)), sub = lv(dd$Subtype_BCY21),
                 t_used = t_fu21, t_fix = bcss_time, bcd = as.integer(bcd_2021),
                 tddfs = t_ddfs21, tddfs_fix = ddfs_time, dr = as.integer(dr_2021))
E <- DT[sub %in% c("Lum A", "Lum B") & st %in% c("Stage I", "Stage IIa")]
E <- E[complete.cases(E[, .(siaz, sia_grp, age, gr, st, sy, dm)])]; E[, st := droplevels(st)]
stopifnot(nrow(E) == 371L, sum(E$bcd) == 50L, sum(E$dr) == 70L)
fit <- function(tt, ev, term) { m <- coxph(as.formula(sprintf("Surv(%s, %s) ~ %s + age + gr + st + sy + dm", tt, ev, term)), data = E)
  s <- summary(m)$conf.int; p <- summary(m)$coefficients[, 5]
  data.table(row = rownames(s)[seq_len(ifelse(term == "siaz", 1, 2))], HR = s[seq_len(ifelse(term == "siaz", 1, 2)), 1],
             lo = s[seq_len(ifelse(term == "siaz", 1, 2)), 3], hi = s[seq_len(ifelse(term == "siaz", 1, 2)), 4], p = p[seq_len(ifelse(term == "siaz", 1, 2))]) }
cat("\nEarly luminal 371/50 BCSS, SIA tertiles and per SD, as used vs corrected:\n")
print(rbind(cbind(when = "as used",   fit("t_used", "bcd", "sia_grp")), cbind(when = "corrected", fit("t_fix", "bcd", "sia_grp")),
            cbind(when = "as used",   fit("t_used", "bcd", "siaz")),    cbind(when = "corrected", fit("t_fix", "bcd", "siaz"))))
cat("Early luminal 371/70 DDFS, SIA per SD, DDFS time as used vs censored-at-death (not applied by default):\n")
print(rbind(cbind(when = "as used", fit("tddfs", "dr", "siaz")), cbind(when = "censored at death", fit("tddfs_fix", "dr", "siaz"))))
cat("  early-luminal patients whose DDFS censoring moves:", sum(E$tddfs != E$tddfs_fix), "\n")

## ---- 6. the alternative BCSS censoring for the 213 alive without a 2021 date (information only) -----
no21 <- !dead_2021 & is.na(pp$Visitdate_2[mm])
reg_date <- max(spss_date(pp$Visitdate_2), na.rm = TRUE)
bcss_alt <- bcss_time; bcss_alt[no21] <- as.numeric(reg_date - diag_d[no21]) / 365.25
cat(sprintf("\nFor information only: censoring the %d alive-without-2021-date patients at the register date %s instead of 2012 would give P(BC death) 10 y %.4f (vs %.4f) and early-luminal SIA per SD:\n",
            sum(no21), format(reg_date), km5(bcss_alt, bcd_2021, 10), km5(bcss_time, bcd_2021, 10)))
E[, t_alt := bcss_alt[match(AnnUnit, DT$AnnUnit)]]; print(fit("t_alt", "bcd", "siaz"))

## ---- 7. write the patch and the summary ---------------------------------------------------------------
P <- data.table(AnnUnit = dd$AnnUnit,
                futime2021_orig = t_fu21, bcss_time = bcss_time, bcss_time_changed = as.integer(bcss_changed),
                DDFStime2021_orig = t_ddfs21, ddfs_time_censored_at_death = ddfs_time, ddfs_time_changed = as.integer(ddfs_cens_at_death),
                dead_2012 = as.integer(dead_2012), dead_2021 = as.integer(dead_2021), bc_death_2021 = as.integer(bcd_2021),
                death_date_source = bcss_src,
                met_after_death = as.integer(seq_len(nrow(dd)) %in% met_after_death),
                alive_no_2021_date = as.integer(no21))
# 205 = the 196 dead at the 2012 review + the 9 of the 59 found in 2021 whose recorded time is
# not the register death date. 30 = the 27 + 3. death_date_source is what lib_bcy_endpoints.R
# keys on to decide whether the corrected value can be taken from the frame's own futime
# (EOFU rows) or must come from this table (AVDTM_2 rows, which the .sav does not carry).
stopifnot(nrow(P) == 832L, sum(P$bcss_time_changed) == 205L, sum(P$ddfs_time_changed) == 30L,
          sum(P$bcss_time_changed == 1L & P$death_date_source == "EOFU (2012 file)") == 196L,
          sum(P$bcss_time_changed == 1L & P$death_date_source == "AVDTM_2 (2021 register)") == 9L,
          sum(P$ddfs_time_changed == 1L & P$death_date_source == "EOFU (2012 file)") == 27L,
          sum(P$ddfs_time_changed == 1L & P$death_date_source == "AVDTM_2 (2021 register)") == 3L,
          all(abs(P$bcss_time[P$bcss_time_changed == 1L & P$death_date_source == "EOFU (2012 file)"] -
                  t_fu_old[P$bcss_time_changed == 1L & P$death_date_source == "EOFU (2012 file)"]) < 1e-12))
fwrite(P, "data/bcy_mif/BCY_endpoint_time_patch.tsv", sep = "\t")
fwrite(S, "output/tables/F106_endpoint_time_fix_summary.tsv", sep = "\t")
cat(sprintf("\nwrote the patch (832 rows, bcss_time changed for %d, ddfs censoring for %d)\n", sum(P$bcss_time_changed), sum(P$ddfs_time_changed)))
sink()
})

# ---- step_A10_pathexplore_tcga.R: PathExplore H&E features, TCGA-BRCA ----------------------------
local({
# PathExplore H&E features of TCGA-BRCA (Figure 2B): cell counts by tissue region and 40 um proximity
# features, as a third measurement modality after BCY mIF and RNA deconvolution. Luminal tumours:
# Q1 lymphocyte infiltration against age (full range and young subset), Q2 lymphocytes in cancer
# epithelium versus cancer stroma and survival (PFI), Q3 "engagement", the fraction of cancer cells
# within 40 um of a lymphocyte, the inverse of immune exclusion (BCY: exclusion adverse, HR 1.41 in luminal).
suppressPackageStartupMessages({ library(data.table); library(survival) })
options(width = 205)
LOG <- file("output/tables/A10_pathexplore_tcga_LOG.txt", open = "wt")
say <- function(...) { m <- paste0(...); cat(m, "\n"); cat(m, "\n", file = LOG) }
say("=== A10 :: PathExplore H&E features, TCGA-BRCA ===  ", format(Sys.time()))

CSV <- "data/pathexplore/TCGA_BRCA_HIFs.tsv"
if (!file.exists(CSV)) {
  dir.create("data/pathexplore", showWarnings = FALSE, recursive = TRUE)
  say("converting the xlsx once -> ", CSV)
  system(paste0("python3 -c \"",
    "import openpyxl,csv;",
    "wb=openpyxl.load_workbook('data/other/TCGA_BRCA_Harmonized_HIFs_20231120.xlsx',read_only=True);",
    "ws=wb[wb.sheetnames[0]];",
    "w=csv.writer(open('", CSV, "','w',newline=''),delimiter=chr(9));",
    "[w.writerow(r) for r in ws.iter_rows(values_only=True)]\""))
}
H <- fread(CSV, sep = "\t", na.strings = c("NA", "", "NaN"))
say(sprintf("HIF table: %d rows x %d cols", nrow(H), ncol(H)))

# ---- derived features -------------------------------------------------------------
gv <- function(nm) { if (!nm %in% names(H)) { say("  Missing: ", nm); return(rep(NA_real_, nrow(H))) }
                     as.numeric(H[[nm]]) }
A_can <- gv("AREA (MM2) OF [CANCER]_H & E")
A_str <- gv("AREA (MM2) OF [CANCER STROMA]_H & E")
A_tis <- gv("AREA (MM2) OF [HARMONIZED TISSUE]_H & E")
L_can <- gv("TOTAL [LYMPHOCYTE CELLS] IN [CANCER]_H & E")
L_str <- gv("TOTAL [LYMPHOCYTE CELLS] IN [CANCER STROMA]_H & E")
L_tum <- gv("TOTAL [LYMPHOCYTE CELLS] IN [HARMONIZED TUMOR]_H & E")
M_tum <- gv("TOTAL [MACROPHAGE CELLS] IN [HARMONIZED TUMOR]_H & E")
A_tum <- gv("AREA (MM2) OF [HARMONIZED TUMOR]_H & E")

D <- data.table(
  barcode   = substr(as.character(H[["TCGA BARCODE"]]), 1, 12),
  lym_cancer = L_can / pmax(A_can, 1e-6),          # lymphocytes per mm2 of cancer epithelium
  lym_stroma = L_str / pmax(A_str, 1e-6),          # lymphocytes per mm2 of cancer stroma
  lym_total  = L_tum / pmax(A_tum, 1e-6),
  mac_total  = M_tum / pmax(A_tum, 1e-6),
  stromal_area_frac = gv("AREA PROP [[CANCER STROMA] OVER [HARMONIZED TISSUE]]_H & E"),
  # Fraction of cancer cells within 40 um of a lymphocyte = "engagement"
  engaged   = gv("COUNT PROP [[[CANCER CELLS] SELECTED BY [LYMPHOCYTE_RADIUS_40]] OVER [CANCER CELLS]] IN [HARMONIZED TUMOR]_H & E"),
  lym_prop_tumor = gv("COUNT PROP [[LYMPHOCYTE CELLS] OVER [HARMONIZED ALL PREDICTED CELLS]] IN [HARMONIZED TUMOR]_H & E")
)
D[, stromal_share := lym_stroma / pmax(lym_stroma + lym_cancer, 1e-9)]
D <- D[!is.na(barcode)]
D <- D[, lapply(.SD, function(x) if (is.numeric(x)) x else x), by = barcode][, lapply(.SD, mean, na.rm = TRUE), by = barcode]
say(sprintf("unique TCGA patients with HIFs: %d", nrow(D)))

# ---- join clinical ----------------------------------------------------------------
clin <- readRDS("data/tcga_brca/TCGA_BRCA_clin.rds")
cn <- names(clin)
cb <- substr(rownames(clin), 1, 12)
C <- data.table(barcode = cb,
                age  = as.numeric(clin[["age_at_index"]]),
                pam50 = as.character(clin[["paper_BRCA_Subtype_PAM50"]]))
cdr <- fread("data/tcga_brca/TCGA_CDR_xena_sp.tsv", sep = "\t", na.strings = c("NA",""))
idc <- names(cdr)[1]
cdr[, barcode := substr(as.character(get(idc)), 1, 12)]
pfi_t <- grep("^PFI.time$|PFI_time", names(cdr), value = TRUE)[1]
pfi_e <- grep("^PFI$|PFI_event", names(cdr), value = TRUE)[1]
say(sprintf("CDR endpoint columns: time='%s' event='%s'", pfi_t, pfi_e))
C <- merge(C, unique(cdr[, .(barcode, time = as.numeric(get(pfi_t)), ev = as.integer(get(pfi_e)))]),
           by = "barcode", all.x = TRUE)
M <- merge(D, unique(C), by = "barcode")
M[, lum := pam50 %in% c("LumA", "LumB")]
say(sprintf("merged: %d patients | luminal %d | with PFI %d | luminal PFI events %d",
            nrow(M), sum(M$lum, na.rm = TRUE), sum(is.finite(M$time)),
            sum(M$ev[M$lum & is.finite(M$time)], na.rm = TRUE)))
say(sprintf("age range %.0f-%.0f, n<=40 = %d (luminal %d)",
            min(M$age, na.rm=TRUE), max(M$age, na.rm=TRUE),
            sum(M$age <= 40, na.rm=TRUE), sum(M$age <= 40 & M$lum, na.rm=TRUE)))

# =====================================================================================
say("\n\n########## Q1. AGE GRADIENT (H&E lymphocytes), luminal ##########")
L <- M[lum == TRUE]
for (v in c("lym_total", "lym_cancer", "lym_stroma", "lym_prop_tumor", "engaged", "stromal_area_frac")) {
  say(sprintf("-- %s --", v))
  for (rng in list(c("full range", -Inf, Inf), c("<=40 (as Tesch)", -Inf, 40), c("<=45", -Inf, 45), c(">40", 40, Inf))) {
    s <- is.finite(L$age) & is.finite(L[[v]]) & L$age > as.numeric(rng[2]) & L$age <= as.numeric(rng[3])
    if (sum(s) < 25) { say(sprintf("    %-16s n=%-4d (too few)", rng[1], sum(s))); next }
    ct <- suppressWarnings(cor.test(L$age[s], L[[v]][s], method = "spearman"))
    say(sprintf("    %-16s n=%-4d rho=%+.3f p=%-9.3g %s", rng[1], sum(s), ct$estimate, ct$p.value,
                ifelse(ct$p.value < 0.05, ifelse(ct$estimate < 0, "higher in YOUNG", "higher in OLD"), "")))
  }
}

# =====================================================================================
say("\n\n########## Q2/Q3. SURVIVAL (PFI), luminal ##########")
say("BCY pre-registered directions: lymphocytes in tumour epithelium protective,")
say("Engagement (cancer cells near lymphocytes) protective, exclusion adverse.\n")
z <- function(x) { x <- as.numeric(x); o <- is.finite(x); (x - mean(x[o])) / sd(x[o]) }
fit <- function(v, dat, adj = "") {
  DD <- data.table(zz = z(dat[[v]]), time = dat$time, ev = dat$ev, age = dat$age)
  DD <- DD[is.finite(zz) & is.finite(time) & !is.na(ev) & time > 0]
  if (nrow(DD) < 40 || sum(DD$ev) < 10) return(NULL)
  f <- coxph(as.formula(paste0("Surv(time, ev) ~ zz", if (nzchar(adj)) paste0(" + ", adj) else "")), data = DD)
  s <- summary(f)$coefficients
  list(HR = exp(s["zz",1]), lo = exp(s["zz",1]-1.96*s["zz",3]), hi = exp(s["zz",1]+1.96*s["zz",3]),
       p = s["zz",5], n = f$n, e = f$nevent)
}
for (v in c("lym_total", "lym_cancer", "lym_stroma", "stromal_share", "engaged", "mac_total", "stromal_area_frac")) {
  for (a in list(c("crude", ""), c("age-adj", "age"))) {
    r <- fit(v, L, a[2]); if (is.null(r)) { say(sprintf("  %-20s %-8s (not estimable)", v, a[1])); next }
    say(sprintf("  %-20s %-8s HR=%.3f (%.3f-%.3f) p=%-9.3g n=%d ev=%d",
                v, a[1], r$HR, r$lo, r$hi, r$p, r$n, r$e))
  }
}
say("\n-- whole TCGA-BRCA (all subtypes), for contrast --")
for (v in c("lym_total", "lym_cancer", "engaged")) {
  r <- fit(v, M); if (!is.null(r))
    say(sprintf("  %-20s crude    HR=%.3f (%.3f-%.3f) p=%-9.3g n=%d ev=%d",
                v, r$HR, r$lo, r$hi, r$p, r$n, r$e))
}
say("\n-- engagement adjusted for lymphocyte amount (the BCY claim) --")
DD <- data.table(eng = z(L$engaged), amt = z(L$lym_total), time = L$time, ev = L$ev)
DD <- DD[complete.cases(DD) & DD$time > 0]
say(sprintf("   rho(engagement, lymphocyte density) = %.3f", cor(DD$eng, DD$amt, method = "spearman")))
if (nrow(DD) > 60 && sum(DD$ev) > 12) {
  f <- coxph(Surv(time, ev) ~ eng + amt, data = DD); s <- summary(f)$coefficients
  say(sprintf("   joint model: engagement HR=%.3f (p=%.3g) | amount HR=%.3f (p=%.3g)  n=%d ev=%d",
              exp(s["eng",1]), s["eng",5], exp(s["amt",1]), s["amt",5], f$n, f$nevent))
}
fwrite(M, "output/tables/A10_pathexplore_tcga_features.tsv", sep = "\t", na = "NA")
say("\nWROTE output/tables/A10_pathexplore_tcga_features.tsv")
close(LOG)
})
