# 05_external_cohorts_SIA.R
# Signature of immune activation (SIA) in the three external transcriptomic cohorts (METABRIC, TCGA-BRCA, SCAN-B), with
# the study cohort (BCY) as reference: SIA = CD8A / (CD8A + mean of C1QA, C1QB, C1QC). Sections: the four-cohort forest,
# SIA within high proliferation, the uniform age + stage regime, the stage-restriction cells, the pooled external
# replication, the young-patient external analysis, and the uniform check of Figure 3C.
# Run from the repository root:  Rscript R/05_external_cohorts_SIA.R
#
# Published items: Figure 3C (adjusted HR per SD for CD8, the macrophage arm and SIA, F53, F89 forests), Figure 4D (SIA in
# the proliferation-high half, F83, F89), Supplementary Table 2 (stage windows, F89 frames, with the cells of F93 as a
# check), Supplementary Table 3 (external SIA models, prespecified vs uniform, F53, F88, F89), Supplementary Table 10
# (SIA tertiles in the proliferation-high half, F89), Supplementary Table 11 (external cohorts by age threshold, F84),
# and the pooled external estimates quoted in the text (F107: pooled HR 0.83, 4,297 patients, 457 events).
#
# Inputs (under data/): bcy_mif/BCY_workingr_832_updated_211024.sav and bcy_mif/BCY_endpoint_time_patch.tsv
#   (BCY cohort), metabric/ (expression, proliferation genes, clinical), tcga_brca/ (TPM, clinical, CDR),
#   scanb/ (GSE202203 and Mendeley clinical and expression), everything read by the loaders in R/00_functions.R.
# Outputs (under output/tables/): F53_three_cohort_forest, F53_metabric_cd8_m2_sia, F53_tcga_cd8_m2_sia,
#   F83_*, F89_* (three_cohort_forest, pooled, sia_within_proliferation, trichotomised*, frame_*, uniform_regime, ph),
#   F93_stage_panel_uniform, F107_pooled_external_replication, F84_young_external_sia, F88_uniform_check_fig3c.
#
# Original scripts merged, in this order: step_F53_metabric_cd8_m2_sia.R, step_F83_sia_within_high_proliferation.R,
#   step_F89_uniform_regime.R, step_F93_stage_panel_uniform.R, step_F107_pooled_external_replication.R,
#   step_F84_young_external_sia.R, step_F88_uniform_check_fig3c.R.

source("R/00_functions.R")

# ---- step_F53_metabric_cd8_m2_sia.R: transcriptomic SIA in METABRIC and TCGA ---------------------
local({
# Fits CD8, the macrophage arm (C1q in RNA) and SIA side by side, on the same patients and with the same model, in METABRIC
# and TCGA-BRCA, SCAN-B and the study cohort are added further down to give the forest of Figure 3C (F53_three_cohort_forest).
# SIA = CD8A / (CD8A + mean of C1QA, C1QB, C1QC) on linearised expression. The CD68/CD163 form is a sensitivity analysis only.
# METABRIC: luminal, HER2-negative by IHC/FISH, tumour stage 1-2, relapse-free survival (expression linearised with 2^x).
# TCGA-BRCA: PFI endpoint, CD68 is barely detected there, so a CD68/CD163 arm is not usable and C1q is the macrophage arm.
# Cohort, endpoint and scale follow pF() of step_F3_build_figure3.R (R/06).
suppressWarnings(suppressMessages({ library(survival); library(data.table) }))
options(warn = 1, width = 200)

mc  <- fread("data/metabric/brca_metabric_clinical_data-2.tsv", sep = "\t", na.strings = c("NA",""))
mex <- fread("data/metabric/metabric_mrna_selected_genes.tsv", sep = "\t", na.strings = c("NA",""))
icx <- grep("Patient ID", names(mc), value = TRUE)[1]
pcx <- grep("Pam50", names(mc), value = TRUE)[1]
gc2 <- names(mex)[1]; sy2 <- mex[[gc2]]; sm2 <- setdiff(names(mex), gc2)
mm2 <- match(sm2, mc[[icx]])
# lin() converts expression to the linear scale (2^x for log2 arrays) with an overflow check, so a file that is already
# linear cannot overflow.
lin <- function(x, is_log) {
  v <- if (is_log) 2^as.numeric(x) else as.numeric(x)
  stopifnot(all(is.finite(v) | is.na(v)), max(v, na.rm = TRUE) < 1e7)
  v
}
ge2 <- function(s) { i <- which(sy2 == s); lin(unlist(mex[i[1], ..sm2]), is_log = TRUE) }
vit <- as.character(mc[["Patient's Vital Status"]][mm2])

K <- data.table(
  lum     = grepl("LumA|LumB", mc[[pcx]][mm2]),
  her2neg = mc[["HER2 Status"]][mm2] %in% HER2NEG_METABRIC_VALUE,
  early   = as.character(mc[["Tumor Stage"]][mm2]) %in% c("1","2"),
  CD8A    = ge2("CD8A"),
  CD68    = ge2("CD68"), CD163 = ge2("CD163"),
  C1Q     = rowMeans(cbind(ge2("C1QA"), ge2("C1QB"), ge2("C1QC")), na.rm = TRUE),
  age     = as.numeric(mc[["Age at Diagnosis"]][mm2]),
  grade   = as.numeric(mc[["Neoplasm Histologic Grade"]][mm2]),
  stage   = as.numeric(mc[["Tumor Stage"]][mm2]),
  time    = metabric_endpoint(mc, mm2)$time,
  ev      = metabric_endpoint(mc, mm2)$ev)
K <- K[lum & her2neg & early]
K[, M2g  := rowMeans(cbind(CD68, CD163), na.rm = TRUE)]      # the mIF-matched macrophage arm
K[, SIA     := CD8A / (CD8A + C1Q)]                          # SIA, C1q is the M2 arm in RNA
K[, SIA_dp  := CD8A / (CD8A + M2g)]                          # sensitivity only: CD68/CD163 arm
K <- K[is.finite(time) & time > 0 & !is.na(ev) & is.finite(SIA) & is.finite(SIA_dp)]
cat(sprintf("METABRIC, luminal HER2-negative, stage 1-2: n = %d, %d relapse events\n\n",
            nrow(K), sum(K$ev)))

z <- function(x) { x <- as.numeric(x); o <- is.finite(x); (x - mean(x[o]))/sd(x[o]) }
K[, `:=`(cd8z = z(log2(CD8A)), m2z = z(log2(M2g)), c1qz = z(log2(C1Q)),
         siaz = z(SIA), siadpz = z(SIA_dp))]
CLIN <- "age + grade + stage"

one <- function(v, adj) {
  fm <- paste0("Surv(time, ev) ~ ", v, if (nzchar(adj)) paste0(" + ", adj) else "")
  D <- K[complete.cases(K[, c(v, "time", "ev", "age", "grade", "stage"), with = FALSE])]
  s <- summary(coxph(as.formula(fm), data = D))$coefficients
  sprintf("%.2f (%.2f-%.2f) p=%.4f", exp(s[v,1]), exp(s[v,1]-1.96*s[v,3]),
          exp(s[v,1]+1.96*s[v,3]), s[v,5])
}
VARS <- c("CD8A" = "cd8z", "M2 (C1QA/B/C)" = "c1qz", "SIA = CD8A/(CD8A+C1q)" = "siaz",
          "  [sens.] CD68/CD163" = "m2z", "  [sens.] SIA on CD68/CD163" = "siadpz")
cat(sprintf("%-24s %-30s %-30s\n", "variable (per SD)", "unadjusted", "adj. age+grade+stage"))
for (nm in names(VARS)) cat(sprintf("%-24s %-30s %-30s\n", nm, one(VARS[[nm]], ""),
                                    one(VARS[[nm]], CLIN)))

## ---- the deciding comparison: does either add over the other? ---------------------------
cat("\n=== added value of the ratio over CD8, and of CD8 over the ratio (likelihood-ratio tests) ===\n")
D <- K[complete.cases(K[, c("cd8z","siaz","m2z","time","ev","age","grade","stage"), with = FALSE])]
f <- function(rhs) coxph(as.formula(paste0("Surv(time, ev) ~ ", rhs)), data = D)
cc <- function(m) summary(m)$concordance[1]
m_cl <- f(CLIN); m_cd8 <- f(paste("cd8z", CLIN, sep=" + "))
m_sia <- f(paste("siaz", CLIN, sep=" + ")); m_both <- f(paste("cd8z + siaz", CLIN, sep=" + "))
m_cm  <- f(paste("cd8z + m2z", CLIN, sep=" + "))
cat(sprintf("  clinical only                       C = %.3f\n", cc(m_cl)))
cat(sprintf("  clinical + CD8                      C = %.3f\n", cc(m_cd8)))
cat(sprintf("  clinical + SIA                      C = %.3f\n", cc(m_sia)))
cat(sprintf("  clinical + CD8 + macrophage         C = %.3f\n", cc(m_cm)))
cat(sprintf("  add SIA to (clinical + CD8):  p = %.4f\n", anova(m_cd8, m_both)$`Pr(>|Chi|)`[2]))
cat(sprintf("  add CD8 to (clinical + SIA):  p = %.4f\n", anova(m_sia, m_both)$`Pr(>|Chi|)`[2]))

## =========================================================================================
## TCGA, endpoint PFI. C1q is the macrophage arm here too, because CD68 sits at 0.037 TPM against 19.1 for CD163, so a
## CD68/CD163 arm is not usable in this cohort.
## HER2-negative in TCGA is an ERBB2 expression proxy (below the 85th centile of the luminal subset), not IHC/FISH, so it is
## weaker than in METABRIC. It is stated wherever TCGA is reported.
## =========================================================================================
cat("\n\n=========== TCGA, endpoint PFI ===========\n")
tpm  <- readRDS("data/tcga_brca/TCGA_BRCA_TPM_symbols.rds")
clin <- readRDS("data/tcga_brca/TCGA_BRCA_clin.rds")
cdr  <- read.delim("data/tcga_brca/TCGA_CDR_xena_sp.tsv", check.names = FALSE, stringsAsFactors = FALSE)
ids  <- intersect(rownames(clin), colnames(tpm))
gT   <- function(s) as.numeric(tpm[s, ids])                      # TPM, already linear
lumT <- grepl("LumA|LumB", clin[ids, "paper_BRCA_Subtype_PAM50"])
erbb2 <- log2(gT("ERBB2") + 1)
keepT <- lumT & (erbb2 < quantile(erbb2[lumT], ERBB2_CENTILE, na.rm = TRUE))
pat  <- substr(ids, 1, 12)
ck   <- match(pat, cdr[["_PATIENT"]])
stopifnot(sum(!is.na(ck)) > 0.8 * length(ids))                   # most samples must match a patient in the CDR table
# One row per patient: `ids` is at sample level (657 samples from 648 patients, some with two or three aliquots), and
# tcga_dedup() below keeps one row per patient. Stage is a covariate, taken from paper_pathologic_stage: the ajcc column
# is missing for 8% of patients, who carry 39 of 80 events. TCGA is adjusted for age + stage, grade is not recorded in
# TCGA-BRCA.
Tt <- data.table(bar = substr(ids, 1, 12), sid = ids,
                 CD8A = gT("CD8A"),
                 C1Q  = rowMeans(cbind(gT("C1QA"), gT("C1QB"), gT("C1QC")), na.rm = TRUE),
                 age  = as.numeric(clin[ids, "age_at_index"]),
                 stage = as.character(clin[ids, TCGA_STAGE_COL]),
                 time = as.numeric(cdr$PFI.time[ck]) / 365.25,
                 ev   = as.integer(cdr$PFI[ck]))[keepT]
Tt[, SIA := CD8A / (CD8A + C1Q)]
Tt <- Tt[is.finite(time) & time > 0 & !is.na(ev) & is.finite(SIA) & is.finite(age)]
.n_samples <- nrow(Tt)
Tt <- tcga_dedup(Tt)
cat(sprintf("TCGA: %d samples -> %d patients (%d duplicate aliquots dropped)\n",
            .n_samples, nrow(Tt), .n_samples - nrow(Tt)))
# Stage has four levels (I-IV), not a I-II / III-IV split: METABRIC enters stage as 1-4, so the panel keeps one stage
# granularity in both cohorts, and four levels lose less precision. paper_pathologic_stage offers no finer cut, so TCGA can
# express stage I-II but not stage I-IIa.
Tt[, stg2 := factor(sub("^Stage_", "", stage), levels = c("I", "II", "III", "IV"))]
cat(sprintf("TCGA stage from %s: %s, missing %d (carrying %d events)\n", TCGA_STAGE_COL,
            paste(sprintf("%s=%d", levels(Tt$stg2), table(Tt$stg2)), collapse = " "),
            sum(is.na(Tt$stg2)), Tt[is.na(stg2), sum(ev)]))
Tt <- Tt[!is.na(stg2)]
cat(sprintf("TCGA luminal, ERBB2-low, staged: n = %d, %d PFI events\n\n", nrow(Tt), sum(Tt$ev)))
Tt[, `:=`(cd8z = z(log2(CD8A + 1)), c1qz = z(log2(C1Q + 1)), siaz = z(SIA))]
TCGA_ADJ <- "age + stg2"
oneT <- function(v, adj) {
  fm <- paste0("Surv(time, ev) ~ ", v, if (nzchar(adj)) paste0(" + ", adj) else "")
  s <- summary(coxph(as.formula(fm), data = Tt))$coefficients
  sprintf("%.2f (%.2f-%.2f) p=%.4f", exp(s[v,1]), exp(s[v,1]-1.96*s[v,3]),
          exp(s[v,1]+1.96*s[v,3]), s[v,5])
}
cat(sprintf("%-24s %-30s %-30s\n", "variable (per SD)", "unadjusted", "adj. age + stage"))
VT <- c("CD8A" = "cd8z", "M2 (C1QA/B/C)" = "c1qz", "SIA = CD8A/(CD8A+C1q)" = "siaz")
for (nm in names(VT))
  cat(sprintf("%-24s %-30s %-30s\n", nm, oneT(VT[[nm]], ""), oneT(VT[[nm]], TCGA_ADJ)))
fT <- function(rhs) coxph(as.formula(paste0("Surv(time, ev) ~ ", rhs)), data = Tt)
tc <- fT(paste("cd8z +", TCGA_ADJ)); ts <- fT(paste("siaz +", TCGA_ADJ))
tb <- fT(paste("cd8z + siaz +", TCGA_ADJ))
cat(sprintf("\n  add SIA to (age + CD8):  p = %.4f\n", anova(tc, tb)$`Pr(>|Chi|)`[2]))
cat(sprintf("  add CD8 to (age + SIA):  p = %.4f\n", anova(ts, tb)$`Pr(>|Chi|)`[2]))
fwrite(Tt, "output/tables/F53_tcga_cd8_m2_sia.tsv", sep = "\t")

## ---- and the same question in the mIF cohort, for side-by-side reading -------------------
cat("\nNote: for comparison, the same test in the BCY mIF cohort (early Lum A+B, DDFS) gave:\n")
cat("     add SIA to (clinical + CD8): p = 0.1164   add CD8 to (clinical + SIA): p = 0.0451\n")
fwrite(K[, .(CD8A, C1Q, M2g, SIA, SIA_dp, age, grade, stage, time, ev)],
       "output/tables/F53_metabric_cd8_m2_sia.tsv", sep = "\t")

## =========================================================================================
## One table for the figure: three cohorts x three variables, adjusted estimates.
## The cohorts do not share an endpoint or a stage restriction: TCGA has too few early-stage cancer-specific deaths to
## supply METABRIC's cell (the 12-event minimum drops it). Each row therefore carries its own endpoint and population,
## and the panel prints them. The rows are not pooled here.
## =========================================================================================
suppressWarnings(suppressMessages(library(foreign)))
bd <- suppressWarnings(read.spss("data/bcy_mif/BCY_workingr_832_updated_211024.sav",
      use.value.labels=TRUE,to.data.frame=TRUE,max.value.labels=Inf,trim.factor.names=TRUE))
bd <- bcy_apply_endpoint_fix(bd)  # DDFS is censored at death for the 27 other-cause deaths before the 2012 review
bn <- function(v) as.numeric(bd[[v]])
bd$ev <- as.integer(as.character(bd$DDFScens2021)=="Distant recurrence")
bd$time <- as.numeric(bd$DDFStime2021)
bd$age2 <- factor(ifelse(grepl("^<",as.character(bd$Age_cat_2)),"<40",">=40"),levels=c(">=40","<40"))
bd$El<-factor(as.character(bd$Elston_final_NE)); bd$St<-factor(as.character(bd$Stage_TNM_44))
bd$Sy<-factor(as.character(bd$Syst_treat_NE));   bd$Dm<-factor(as.character(bd$diadtm_final))
BSUB <- as.character(bd$Subtype_BCY21) %in% c("Lum A","Lum B") &
        as.character(bd$Stage_TNM_44) %in% c("Stage I","Stage IIa")
brow <- function(v, lab) {
  D <- data.frame(x=z(v), time=bd$time, ev=bd$ev, age2=bd$age2,
                  El=bd$El, St=bd$St, Sy=bd$Sy, Dm=bd$Dm)[BSUB,]
  D <- D[complete.cases(D),]; D <- D[D$St!="Stage missing",]; D$St<-droplevels(D$St)
  s <- summary(coxph(Surv(time,ev)~x+age2+El+St+Sy+Dm, data=D))$coefficients
  data.table(cohort="BCY (mIF)", endpoint="DDFS", pop="stage I-IIa", var=lab,
             HR=exp(s["x",1]), lo=exp(s["x",1]-1.96*s["x",3]), hi=exp(s["x",1]+1.96*s["x",3]),
             p=s["x",5], n=nrow(D), ev=sum(D$ev))
}
grow <- function(dat, v, coh, ep, pop, lab, adj) {
  s <- summary(coxph(as.formula(paste0("Surv(time,ev)~",v," + ",adj)), data=dat))$coefficients
  data.table(cohort=coh, endpoint=ep, pop=pop, var=lab,
             HR=exp(s[v,1]), lo=exp(s[v,1]-1.96*s[v,3]), hi=exp(s[v,1]+1.96*s[v,3]),
             p=s[v,5], n=nrow(dat), ev=sum(dat$ev))
}
## ---- SCAN-B, the fourth cohort ------------------------------------------------------------
## SCAN-B enters on the mature Mendeley follow-up and the prespecified DRFi endpoint, with RFi carried beside it. Neither
## row is dropped.
SB_E <- fread(SCANB_EXPR, sep = "\t")
# the lookup vector must not share a name with any column, or `..` fails without a warning
sbgene <- SB_E[[1]]; sbcols <- setdiff(names(SB_E), names(SB_E)[1])
.gv <- function(s) as.numeric(unlist(SB_E[which(sbgene == s)[1], ..sbcols]))
SB <- data.table(assay = sbcols, CD8A = .gv("CD8A"),
                 C1Q = rowMeans(cbind(.gv("C1QA"), .gv("C1QB"), .gv("C1QC"))))
SB[, SIA := ifelse((CD8A + C1Q) > 0, CD8A/(CD8A + C1Q), NA_real_)]
SB_C <- fread(SCANB_CLINICAL, sep = "\t", na.strings = c("NA", ""))
SB_C[, assay := trimws(as.character(get(SCANB_ASSAY_COL)))]
SB <- merge(SB, SB_C, by = "assay")
SB <- SB[`Follow.up.cohort` == TRUE]
# PAM50 luminal and clinically ER+/HER2-negative. Filtering on the clinical group alone leaves 12.2% non-luminal tumours
# in the cohort.
SB <- SB[get(SCANB_PAM50_COL) %in% c("LumA", "LumB") &
         grepl("^ERpHER2n", as.character(ClinGroup))]
setorder(SB, Patient, assay); SB <- SB[!duplicated(Patient)]
# AJCC stage I-IIB, the same restriction as METABRIC's stage I-II.
.nb <- nrow(SB)
SB <- SB[scanb_stage_I_IIB(pT, LN.spec)]
cat(sprintf("SCAN-B stage I-IIB (S2): %d of %d patients\n", nrow(SB), .nb))

## SCAN-B is adjusted for the same covariate set as the study cohort (age, grade, stage, systemic treatment and period of
## diagnosis) in stage I-IIB: the rule is to match the primary cohort as closely as the external data allow. The uniform
## age + stage model is fitted in the step_F89 section below.
##
## Complete cases are used (treatment is 90.4% recorded). With missingness kept as its own level, DRFi stays significant
## and RFi does not. This is stated in the Methods.
SB[, gr    := factor(as.character(NHG))]
SB[, age   := as.numeric(`Age_5y_bin_upper`)]
SB[, ptc   := factor(fifelse(pT %in% c("T1mi","T1a","T1b","T1c"), "T1",
                     fifelse(pT == "T2", "T2", "T3-4")), levels = c("T1","T2","T3-4"))]
SB[, nodes := factor(fifelse(LN.spec %in% c("N0","SubMicroMet"), "N0",
                     fifelse(LN.spec == "1to3", "N1", "N2-3")), levels = c("N0","N1","N2-3"))]
SB[, yearc := factor(fifelse(ReferenceYear <= 2012, "2010-12",
                     fifelse(ReferenceYear <= 2015, "2013-15", "2016-18")))]
# sparse levels are collapsed before fitting: Chemo n=13 and ImmuChemoEndo n=14 do not converge
SB[, treat := factor(fifelse(is.na(TreatGroup), NA_character_,
                     fifelse(as.character(TreatGroup) == "Endo", "endocrine only",
                             "chemotherapy-containing")))]
SBADJ <- "age + gr + ptc + nodes + yearc + treat"

sbrows <- function(key) {
  e <- scanb_endpoint(SB, which = key)
  d <- copy(SB)[, `:=`(time = e$time, ev = e$ev)]
  d <- d[is.finite(time) & time > 0 & is.finite(ev) & is.finite(SIA) &
         is.finite(CD8A) & is.finite(C1Q) & is.finite(age)]
  for (v in c("gr","ptc","nodes","yearc","treat")) d <- d[!is.na(d[[v]])]
  d[, `:=`(gr = droplevels(gr), ptc = droplevels(ptc), nodes = droplevels(nodes))]
  d[, `:=`(cd8z = z(log(CD8A + 1)), c1qz = z(log(C1Q + 1)), siaz = z(SIA))]
  ep <- if (key == "DRFi") SCANB_ENDPOINT_KEY else key
  rbindlist(list(grow(d, "cd8z", "SCAN-B", ep, SCANB_POP_LABEL, "CD8", SBADJ),
                 grow(d, "c1qz", "SCAN-B", ep, SCANB_POP_LABEL, "M2",  SBADJ),
                 grow(d, "siaz", "SCAN-B", ep, SCANB_POP_LABEL, "SIA", SBADJ)))
}

FG <- rbindlist(list(
  brow(log1p(bn("CD8")), "CD8"), brow(log1p(bn("M2")), "M2"), brow(bn("SIA"), "SIA"),
  grow(D,"cd8z","METABRIC",METABRIC_ENDPOINT,"stage I-II","CD8",CLIN),
  grow(D,"c1qz","METABRIC",METABRIC_ENDPOINT,"stage I-II","M2",CLIN),
  grow(D,"siaz","METABRIC",METABRIC_ENDPOINT,"stage I-II","SIA",CLIN),
  # The label stays "all stages": TCGA is not stage-restricted like the other three rows, because restricting it to stage
  # I-II leaves 41 events against 75. Stage is a covariate here, and the figure legend carries this explanation.
  grow(Tt,"cd8z","TCGA","PFI","all stages","CD8",TCGA_ADJ),
  grow(Tt,"c1qz","TCGA","PFI","all stages","M2",TCGA_ADJ),
  grow(Tt,"siaz","TCGA","PFI","all stages","SIA",TCGA_ADJ),
  sbrows("DRFi"), sbrows("RFi")))
cat("\n=== combined table for the figure (all adjusted, per SD) ===\n")
print(FG[, .(cohort, endpoint, pop, var, HR=round(HR,2),
             CI=sprintf("%.2f-%.2f",lo,hi), p=signif(p,3), n, ev)], row.names=FALSE)
fwrite(FG, "output/tables/F53_three_cohort_forest.tsv", sep="\t")
cat("wrote output/tables/F53_three_cohort_forest.tsv\n")
cat("\nwrote output/tables/F53_metabric_cd8_m2_sia.tsv\n")
})

# ---- step_F83_sia_within_high_proliferation.R: SIA within high proliferation ---------------------
local({
# SIA within the high-proliferation half of each external cohort (above the cohort's own median of the 11-gene PAM50
# proliferation score), at all ages, with the study cohort (Ki67 >14%) as the internal row, Figure 4D (prespecified models).
# Rules fixed before the analysis: a median split needs no tuning, strata with fewer than 12 events print counts and no
# estimate. The interaction test, not a significant high half beside a null low half, decides whether SIA differs by
# proliferation stratum. Each cohort keeps its own endpoint and covariate set.
# Writes output/tables/F83_sia_within_proliferation.tsv
suppressWarnings(suppressMessages({ library(data.table); library(survival) }))
options(warn = 1)

PROLIF <- c("BIRC5","CCNB1","CDC20","NUF2","CEP55","NDC80","MKI67","PTTG1","RRM2","TYMS","UBE2C")
EVENT_FLOOR <- 12L
z <- function(v) as.numeric(scale(v))
LRT <- function(m0, m1) anova(m0, m1, test = "Chisq")[2, "P(>|Chi|)"]

RES <- list()

# --- one cohort, one stratification ---------------------------------------------------
# SIA is z-scored on the full cohort before subsetting (as in step_F61): standardising after the subset changes the SD, and
# "per SD" must mean the same SD in every row of the table.
run_cohort <- function(D, cohort, endpoint, covar, rule = "median") {
  D <- D[is.finite(time) & time > 0 & !is.na(ev) & is.finite(SIA) & is.finite(prol)]
  D[, siaz := z(SIA)]
  cut <- if (rule == "median") median(D$prol) else quantile(D$prol, 1 - BCY_HIGH_FRAC)
  D[, hi := prol > cut]
  rho <- cor(D$siaz, D$prol, method = "spearman")
  out <- list()
  for (s in c(TRUE, FALSE)) {
    S <- D[hi == s]
    lab <- if (s) "high proliferation" else "low proliferation"
    nev <- sum(S$ev)
    if (nev < EVENT_FLOOR) {
      cat(sprintf("  %-18s n = %4d, %3d events, below the %d-event floor, no estimate\n",
                  lab, nrow(S), nev, EVENT_FLOOR))
      out[[lab]] <- data.table(cohort, endpoint, rule, stratum = lab, n = nrow(S), ev = nev,
                               HR = NA_real_, lo = NA_real_, hi_ci = NA_real_, p = NA_real_, rho,
                               loghr = NA_real_, se = NA_real_)
      next
    }
    f <- as.formula(paste0("Surv(time, ev) ~ siaz", covar))
    m <- coxph(f, data = S)
    ci <- summary(m)$conf.int; co <- summary(m)$coefficients
    cat(sprintf("  %-18s n = %4d, %3d events   SIA/SD %.2f (%.2f-%.2f)  p = %.4f\n",
                lab, nrow(S), nev, ci["siaz",1], ci["siaz",3], ci["siaz",4], co["siaz",5]))
    out[[lab]] <- data.table(cohort, endpoint, rule, stratum = lab, n = nrow(S), ev = nev,
                             HR = ci["siaz",1], lo = ci["siaz",3], hi_ci = ci["siaz",4],
                             p = co["siaz",5], rho,
                             loghr = co["siaz",1], se = co["siaz",3])
  }
  # interaction: does SIA behave differently by proliferation stratum?
  mi <- try(coxph(as.formula(paste0("Surv(time, ev) ~ siaz * hi", covar)), data = D), silent = TRUE)
  pint <- if (inherits(mi, "try-error")) NA_real_ else {
    cf <- summary(mi)$coefficients; cf[grep(":", rownames(cf))[1], 5] }
  cat(sprintf("  SIA x stratum interaction p = %.3f%s\n", pint,
              if (!is.na(pint) && pint >= 0.05) "   <- no evidence of a different effect" else ""))
  rbindlist(out)[, p_interaction := pint][]
}

# --- TCGA ------------------------------------------------------------------------------
cat("\n=== TCGA (PFI, stage as covariate, one row per patient) ===\n")
tpm  <- readRDS("data/tcga_brca/TCGA_BRCA_TPM_symbols.rds")
clin <- readRDS("data/tcga_brca/TCGA_BRCA_clin.rds")
cdr  <- read.delim("data/tcga_brca/TCGA_CDR_xena_sp.tsv", check.names = FALSE, stringsAsFactors = FALSE)
ids  <- intersect(rownames(clin), colnames(tpm))
gT   <- function(s) as.numeric(tpm[s, ids])
lum  <- grepl("LumA|LumB", clin[ids, "paper_BRCA_Subtype_PAM50"])
erbb2 <- log2(gT("ERBB2") + 1)
keep <- lum & (erbb2 < quantile(erbb2[lum], ERBB2_CENTILE, na.rm = TRUE))
ck <- match(substr(ids, 1, 12), cdr[["_PATIENT"]])
PS <- rowMeans(scale(t(log2(tpm[PROLIF, ids] + 1))))
TT <- data.table(bar = substr(ids, 1, 12), sid = ids, CD8A = gT("CD8A"),
                 C1Q = rowMeans(cbind(gT("C1QA"), gT("C1QB"), gT("C1QC")), na.rm = TRUE),
                 prol = PS, age = as.numeric(clin[ids, "age_at_index"]),
                 stage = as.character(clin[ids, TCGA_STAGE_COL]),
                 time = as.numeric(cdr$PFI.time[ck])/365.25, ev = as.integer(cdr$PFI[ck]))[keep]
TT[, SIA := CD8A / (CD8A + C1Q)]
TT <- tcga_dedup(TT[is.finite(SIA)])
TT[, stg2 := factor(sub("^Stage_", "", stage), levels = c("I","II","III","IV"))]
TT <- TT[!is.na(stg2)]
RES$tcga <- run_cohort(TT, "TCGA", "PFI", " + age + stg2")

# --- METABRIC ---------------------------------------------------------------------------
# Assembly as in step_F61 section 4. The immune panel and the proliferation genes are separate files and must be aligned
# by sample, and the array values are log2, so expression is un-logged with 2^.
cat("\n=== METABRIC (relapse-free, stage I-II) ===\n")
PROLF <- "data/metabric/metabric_mrna_proliferation.tsv"
MP  <- fread(PROLF)
mc  <- fread("data/metabric/brca_metabric_clinical_data-2.tsv", sep="\t", na.strings=c("NA",""))
mex <- fread("data/metabric/metabric_mrna_selected_genes.tsv", sep="\t", na.strings=c("NA",""))
icx <- grep("Patient ID", names(mc), value=TRUE)[1]; pcx <- grep("Pam50", names(mc), value=TRUE)[1]
gc2 <- names(mex)[1]; sy2 <- mex[[gc2]]; sm2 <- setdiff(names(mex), gc2)
mm2 <- match(sm2, mc[[icx]])
ge2 <- function(g){ i<-which(sy2==g); 2^as.numeric(unlist(mex[i[1], ..sm2])) }
pg  <- setdiff(names(MP), "gene")
pm  <- match(sm2, pg)
PZ  <- scale(t(as.matrix(MP[, ..pg])[, pm, drop = FALSE]))
epM <- metabric_endpoint(mc, mm2)
M <- data.table(
  lum = grepl("LumA|LumB", mc[[pcx]][mm2]),
  her2neg = mc[["HER2 Status"]][mm2] %in% HER2NEG_METABRIC_VALUE,
  early = as.character(mc[["Tumor Stage"]][mm2]) %in% c("1","2"),
  CD8A = ge2("CD8A"),
  C1Q = rowMeans(cbind(ge2("C1QA"), ge2("C1QB"), ge2("C1QC")), na.rm=TRUE),
  prol = rowMeans(PZ), age = as.numeric(mc[["Age at Diagnosis"]][mm2]),
  grade = as.numeric(mc[["Neoplasm Histologic Grade"]][mm2]),
  stage = as.numeric(mc[["Tumor Stage"]][mm2]),
  time = epM$time, ev = epM$ev)[lum & her2neg & early]
M[, SIA := CD8A/(CD8A+C1Q)]
M <- M[complete.cases(M[, .(SIA, prol, time, ev, age, grade, stage)])][time > 0]
# assert the whole-cohort estimate against Figure 3C before reporting any stratum
FG <- fread("output/tables/F53_three_cohort_forest.tsv")
chk <- summary(coxph(Surv(time, ev) ~ z(SIA) + age + grade + stage, data = M))$conf.int[1,1]
want <- FG[cohort=="METABRIC" & var=="SIA", HR]
nFG <- FG[cohort=="METABRIC" & var=="SIA", n]; eFG <- FG[cohort=="METABRIC" & var=="SIA", ev]
cat(sprintf("  whole-cohort check: SIA %.4f on n = %d / %d events\n", chk, nrow(M), sum(M$ev)))
cat(sprintf("                      Figure 3C: %.4f on n = %d / %d events\n", want, nFG, eFG))
# Exact equality is not achievable: this analysis also requires a proliferation score, so it runs on the subset of
# Figure 3C's population that has one. The check is that the estimate is unchanged to two decimals and that the population
# is not materially smaller.
stopifnot("METABRIC estimate drifted from Figure 3C" = abs(chk - want) < 0.005)
stopifnot("METABRIC population much smaller than Figure 3C" = nrow(M) >= 0.95 * nFG)
RES$metabric <- run_cohort(M, "METABRIC", "relapse-free", " + age + grade + stage")

# --- SCAN-B ------------------------------------------------------------------------------
# Assembly as in step_F61 section 5: PAM50 luminal and clinically ER+/HER2-negative,
# follow-up cohort, ONE assay per patient, then AJCC I-IIB. Same covariate set as Figure 3C.
cat("\n=== SCAN-B (DRFi, stage I-IIB) ===\n")
sbc <- fread(SCANB_CLINICAL, sep="\t", na.strings=c("NA",""))
sbe <- fread(SCANB_EXPR, sep="\t", na.strings=c("NA",""))
sgc <- names(sbe)[1]; sgs <- sbe[[sgc]]; ssm <- setdiff(names(sbe), sgc)
geS <- function(g){ i<-which(sgs==g); as.numeric(unlist(sbe[i[1], ..ssm])) }
stopifnot("proliferation genes missing from the SCAN-B extract" = all(PROLIF %in% sgs))
SPZ <- scale(do.call(cbind, lapply(PROLIF, function(g) log2(geS(g) + 1))))
sbc[, assay := trimws(as.character(get(SCANB_ASSAY_COL)))]
smm <- match(ssm, sbc[["assay"]])
ep <- scanb_endpoint(sbc, smm, which = SCANB_ENDPOINT_KEY)
S <- data.table(assay=ssm,
  lum = sbc[[SCANB_PAM50_COL]][smm] %in% c("LumA","LumB"),
  fup = sbc[["Follow.up.cohort"]][smm] %in% TRUE,
  pat = sbc[["Patient"]][smm], grp = as.character(sbc[["ClinGroup"]][smm]),
  CD8A = geS("CD8A"), C1Q = rowMeans(cbind(geS("C1QA"),geS("C1QB"),geS("C1QC")), na.rm=TRUE),
  prol = rowMeans(SPZ), age = as.numeric(sbc[["Age_5y_bin_upper"]][smm]),
  nhg = factor(as.character(sbc[["NHG"]][smm])),
  pT_raw = sbc[["pT"]][smm], ln_raw = sbc[["LN.spec"]][smm],
  # T3-4 is 8 patients with no events in the high-proliferation half (11 / 0 in the low half), which is complete separation
  # (coxph warns "coefficient may be infinite"). It is collapsed to T2+ for the stratified models, Figure 3C keeps three
  # levels because it is not stratified.
  ptc = factor(fifelse(sbc[["pT"]][smm] %in% c("T1mi","T1a","T1b","T1c"), "T1", "T2+"),
               levels=c("T1","T2+")),
  nodes = factor(fifelse(sbc[["LN.spec"]][smm] %in% c("N0","SubMicroMet"), "N0",
          fifelse(sbc[["LN.spec"]][smm] == "1to3", "N1", "N2-3")), levels=c("N0","N1","N2-3")),
  yearc = factor(fifelse(sbc[["ReferenceYear"]][smm] <= 2012, "2010-12",
          fifelse(sbc[["ReferenceYear"]][smm] <= 2015, "2013-15", "2016-18"))),
  treat = factor(fifelse(is.na(sbc[["TreatGroup"]][smm]), NA_character_,
          fifelse(as.character(sbc[["TreatGroup"]][smm]) == "Endo", "endocrine only",
                  "chemotherapy-containing"))),
  time = ep$time, ev = ep$ev)
S <- S[fup == TRUE & lum == TRUE & grepl("^ERpHER2n", grp)]
setorder(S, pat, assay); S <- S[!duplicated(pat)]
S <- S[scanb_stage_I_IIB(pT_raw, ln_raw)]
S[, SIA := CD8A/(CD8A+C1Q)]
S <- S[is.finite(time)&time>0&!is.na(ev)&is.finite(SIA)&is.finite(age)&is.finite(prol)]
for (v in c("nhg","ptc","nodes","yearc","treat")) S <- S[!is.na(S[[v]])]
S[, `:=`(nhg=droplevels(nhg), ptc=droplevels(ptc), nodes=droplevels(nodes))]
cat(sprintf("  SCAN-B S2 population: n = %d, %d %s events\n", nrow(S), sum(S$ev), SCANB_ENDPOINT_KEY))
RES$scanb <- run_cohort(S, "SCAN-B", SCANB_ENDPOINT_KEY, " + age + nhg + ptc + nodes + yearc + treat")


# =====================================================================================
# BCY, all ages, Ki67 >14%: the internal row on the same footing as the externals
# =====================================================================================
# The externals are all-ages, so the comparable study-cohort row is all-ages Ki67-high, not the young subgroup. The young
# result of Figure 4 is a slice of this stratum.
cat("\n=== BCY (DDFS, stage I-IIa, Ki67 >14%, all ages) ===\n")
suppressWarnings(suppressMessages(library(foreign)))
bd <- suppressWarnings(read.spss("data/bcy_mif/BCY_workingr_832_updated_211024.sav",
        use.value.labels=TRUE, to.data.frame=TRUE, max.value.labels=Inf, trim.factor.names=TRUE))
bd <- bcy_apply_endpoint_fix(bd)  # DDFS is censored at death for the 27 other-cause deaths before the 2012 review
bl <- c("0-1%","2-10%","11-14%","15-20%","21-30%","31-40%","41-50%","51-75%",">75%")
kb <- as.character(bd$Ki67_QUANEW_1_NE)
B <- data.table(time=as.numeric(bd$DDFStime2021),
                ev=as.integer(as.character(bd$DDFScens2021)=="Distant recurrence"),
                SIA=as.numeric(bd$SIA), sub=as.character(bd$Subtype_BCY21),
                st=as.character(bd$Stage_TNM_44), age=as.numeric(bd$Age_cat_2=="<40"),
                El=factor(as.character(bd$Elston_final_NE)),
                Sy=factor(as.character(bd$Syst_treat_NE)),
                Dm=factor(as.character(bd$diadtm_final)),
                kh=ifelse(is.na(match(kb, bl)), NA, as.integer(match(kb, bl) >= 4)))
B <- B[sub %in% c("Lum A","Lum B") & st %in% c("Stage I","Stage IIa")]
B[, siaz := z(SIA)]                       # z-scored on the whole early-luminal population
BK <- B[kh == 1 & is.finite(time) & time > 0 & !is.na(ev) & is.finite(siaz)]
BK <- BK[complete.cases(BK[, .(El, Sy, Dm)])]
BK[, `:=`(El=droplevels(El), Sy=droplevels(Sy), Dm=droplevels(Dm))]
mb <- coxph(Surv(time, ev) ~ siaz + age + El + Sy + Dm, data = BK)
cb <- summary(mb)$conf.int; ob <- summary(mb)$coefficients
cat(sprintf("  high proliferation n = %4d, %3d events   SIA/SD %.2f (%.2f-%.2f)  p = %.4f\n",
            nrow(BK), sum(BK$ev), cb["siaz",1], cb["siaz",3], cb["siaz",4], ob["siaz",5]))
RES$bcy <- data.table(cohort="BCY", endpoint="DDFS", rule="median", stratum="high proliferation",
                      n=nrow(BK), ev=sum(BK$ev), HR=cb["siaz",1], lo=cb["siaz",3],
                      hi_ci=cb["siaz",4], p=ob["siaz",5], rho=NA_real_,
                      loghr=ob["siaz",1], se=ob["siaz",3], p_interaction=NA_real_)

# =====================================================================================
# Pooled estimate across cohorts
# =====================================================================================
# Inverse-variance meta-analysis on the log hazard ratio. Both a fixed-effect and a DerSimonian-Laird random-effects
# estimate are reported, with Cochran's Q and I-squared, because one alone hides whether the cohorts agree.
#
# Pooling does not remove the differences between cohorts: the endpoints (DDFS, PFI, relapse-free, DRFi) and the
# covariate sets differ, so a pooled hazard ratio summarises direction and rough magnitude and is not a single
# well-defined parameter. It also does not turn a post hoc stratification into a prespecified analysis.
pool <- function(dt, label) {
  d <- dt[is.finite(loghr) & is.finite(se)]
  w <- 1/d$se^2
  fe <- sum(w * d$loghr)/sum(w); se_fe <- sqrt(1/sum(w))
  Q  <- sum(w * (d$loghr - fe)^2); dfQ <- nrow(d) - 1
  pQ <- pchisq(Q, dfQ, lower.tail = FALSE)
  I2 <- max(0, 100 * (Q - dfQ)/Q)
  tau2 <- max(0, (Q - dfQ)/(sum(w) - sum(w^2)/sum(w)))
  wr <- 1/(d$se^2 + tau2)
  re <- sum(wr * d$loghr)/sum(wr); se_re <- sqrt(1/sum(wr))
  f <- function(b, s) sprintf("%.2f (%.2f-%.2f), p = %.4f", exp(b), exp(b-1.96*s), exp(b+1.96*s),
                              2*pnorm(-abs(b/s)))
  cat(sprintf("\n%s  (%d cohorts, %d events)\n", label, nrow(d), sum(d$ev)))
  cat(sprintf("   fixed effect : %s\n", f(fe, se_fe)))
  cat(sprintf("   random effect: %s\n", f(re, se_re)))
  cat(sprintf("   heterogeneity: Q = %.2f on %d df, p = %.3f, I2 = %.0f%%\n", Q, dfQ, pQ, I2))
  data.table(set = label, k = nrow(d), ev = sum(d$ev),
             HR_fixed = exp(fe), lo_fixed = exp(fe-1.96*se_fe), hi_fixed = exp(fe+1.96*se_fe),
             p_fixed = 2*pnorm(-abs(fe/se_fe)),
             HR_random = exp(re), lo_random = exp(re-1.96*se_re), hi_random = exp(re+1.96*se_re),
             p_random = 2*pnorm(-abs(re/se_re)), Q = Q, p_Q = pQ, I2 = I2)
}
cat("\n=== Pooled: SIA within the high-proliferation group ===")
ALL <- rbindlist(RES, fill = TRUE)
HIGH <- ALL[stratum == "high proliferation"]
POOL <- rbind(pool(HIGH[cohort != "BCY"], "external cohorts only (TCGA, METABRIC, SCAN-B)"),
              pool(HIGH,                  "all four cohorts including BCY"))
fwrite(POOL, "output/tables/F83_pooled.tsv", sep = "\t")

# =====================================================================================
# Trichotomised SIA
# =====================================================================================
# SIA tertiles are cut on the whole cohort and then restricted to the high-proliferation half, as Figure 4 does in the
# study cohort (cohort-wide tertiles, not re-cut within).
cat("\n\n=== Trichotomised SIA within the high-proliferation half ===\n")
tri <- function(D, cohort, covar) {
  D <- copy(D)[is.finite(time) & time > 0 & !is.na(ev) & is.finite(SIA) & is.finite(prol)]
  qs <- quantile(D$SIA, c(1/3, 2/3))
  D[, ter := factor(fifelse(SIA <= qs[1], "low", fifelse(SIA <= qs[2], "medium", "high")),
                    levels = c("low","medium","high"))]
  H <- D[prol > median(prol)]
  tb <- H[, .(n = .N, ev = sum(ev)), by = ter][order(ter)]
  if (min(tb$ev) < EVENT_FLOOR) {
    cat(sprintf("  %-9s tertile events %s, below the %d-event floor, no estimate\n",
                cohort, paste(tb$ev, collapse = "/"), EVENT_FLOOR))
    # the counts row is still written (with NA estimates), so that a supplementary table can state why a cohort has no
    # estimate.
    return(data.table(cohort, n_low=tb$n[1], n_med=tb$n[2], n_high=tb$n[3],
             ev_low=tb$ev[1], ev_med=tb$ev[2], ev_high=tb$ev[3],
             HR_med=NA_real_, lo_med=NA_real_, hi_med=NA_real_, p_med=NA_real_,
             HR_high=NA_real_, lo_high=NA_real_, hi_high=NA_real_, p_high=NA_real_,
             loghr_high=NA_real_, se_high=NA_real_)) }
  m <- coxph(as.formula(paste0("Surv(time, ev) ~ ter", covar)), data = H)
  ci <- summary(m)$conf.int; co <- summary(m)$coefficients
  cat(sprintf("  %-9s n %s, events %s | medium %.2f (%.2f-%.2f) | high %.2f (%.2f-%.2f)\n",
              cohort, paste(tb$n, collapse="/"), paste(tb$ev, collapse="/"),
              ci["termedium",1], ci["termedium",3], ci["termedium",4],
              ci["terhigh",1], ci["terhigh",3], ci["terhigh",4]))
  data.table(cohort, n_low=tb$n[1], n_med=tb$n[2], n_high=tb$n[3],
             ev_low=tb$ev[1], ev_med=tb$ev[2], ev_high=tb$ev[3],
             HR_med=ci["termedium",1], lo_med=ci["termedium",3], hi_med=ci["termedium",4],
             p_med=co["termedium",5],
             HR_high=ci["terhigh",1], lo_high=ci["terhigh",3], hi_high=ci["terhigh",4],
             p_high=co["terhigh",5],
             loghr_high=co["terhigh",1], se_high=co["terhigh",3])
}
TRI <- rbindlist(list(tri(TT, "TCGA", " + age + stg2"),
                      tri(M,  "METABRIC", " + age + grade + stage"),
                      tri(S,  "SCAN-B", " + age + nhg + ptc + nodes + yearc + treat")), fill = TRUE)
if (nrow(TRI)) {
  fwrite(TRI, "output/tables/F83_trichotomised.tsv", sep = "\t")
  TP <- copy(TRI)[, `:=`(loghr = loghr_high, se = se_high, ev = ev_low + ev_med + ev_high)]
  # the pooled tertile estimate is written beside its inputs
  TERT_POOL <- pool(TP, "pooled, highest vs lowest SIA tertile, high-proliferation half")
  fwrite(TERT_POOL, "output/tables/F83_trichotomised_pooled.tsv", sep = "\t")
}

OUT <- rbindlist(RES, fill = TRUE)
fwrite(OUT, "output/tables/F83_sia_within_proliferation.tsv", sep = "\t")
cat("\nwrote output/tables/F83_sia_within_proliferation.tsv\n")
cat("\n--- summary: SIA within the high-proliferation half ---\n")
print(OUT[stratum == "high proliferation",
          .(cohort, endpoint, n, ev, SIA = sprintf("%.2f (%.2f-%.2f)", HR, lo, hi_ci),
            p = round(p, 4), p_int = round(p_interaction, 3))])
})

# ---- step_F89_uniform_regime.R: uniform age + stage regime ---------------------------------------
local({
# Uniform adjustment (age + stage) of the three external cohorts, computed in full. The study cohort keeps its own
# adjustment set. Population: every patient of the cohort's stage window who is complete on SIA, age and stage (grade,
# treatment and period are not in the model). Layers: (1) whole-cohort rows, Figure 3C, (2) high-proliferation halves,
# Figure 4D, with the median split recomputed within the population, interaction tests and pooled externals, (3) the low
# halves, (4) the tertile design, Supplementary Table 10. The prespecified full-covariate rows are in Supplementary Table 3.
# Writes output/tables/F89_uniform_regime.tsv and the producer tables below.
suppressWarnings(suppressMessages({ library(survival); library(data.table); library(foreign) }))
options(warn = 1, width = 210)
PROLIF <- c("BIRC5","CCNB1","CDC20","NUF2","CEP55","NDC80","MKI67","PTTG1","RRM2","TYMS","UBE2C")
z <- function(x) { x <- as.numeric(x); o <- is.finite(x); (x - mean(x[o])) / sd(x[o]) }

ROWS <- list()
put <- function(cohort, layer, model, n, ev, m, extra = "") {
  ci <- summary(m)$conf.int; co <- summary(m)$coefficients
  ROWS[[length(ROWS) + 1]] <<- data.table(cohort, layer, model, n, ev,
    HR = ci["siaz",1], lo = ci["siaz",3], hi = ci["siaz",4], p = co["siaz",5],
    loghr = co["siaz",1], se = co["siaz",3], note = extra)
  cat(sprintf("  %-9s %-28s %-22s n=%5d ev=%4d  %.3f (%.3f-%.3f) p=%.4f %s\n",
      cohort, layer, model, n, ev, ci["siaz",1], ci["siaz",3], ci["siaz",4], co["siaz",5], extra))
}

## ================= TCGA (uniform = published, population unchanged) =========================
cat("\n=== TCGA ===\n")
tpm  <- readRDS("data/tcga_brca/TCGA_BRCA_TPM_symbols.rds")
clin <- readRDS("data/tcga_brca/TCGA_BRCA_clin.rds")
cdr  <- read.delim("data/tcga_brca/TCGA_CDR_xena_sp.tsv", check.names = FALSE, stringsAsFactors = FALSE)
ids  <- intersect(rownames(clin), colnames(tpm))
gT   <- function(s) as.numeric(tpm[s, ids])
lum  <- grepl("LumA|LumB", clin[ids, "paper_BRCA_Subtype_PAM50"])
erbb2 <- log2(gT("ERBB2") + 1)
keep <- lum & (erbb2 < quantile(erbb2[lum], ERBB2_CENTILE, na.rm = TRUE))
ck <- match(substr(ids, 1, 12), cdr[["_PATIENT"]])
PS <- rowMeans(scale(t(log2(tpm[PROLIF, ids] + 1))))
TT <- data.table(bar = substr(ids, 1, 12), sid = ids, CD8A = gT("CD8A"),
                 C1Q = rowMeans(cbind(gT("C1QA"), gT("C1QB"), gT("C1QC")), na.rm = TRUE),
                 prol = PS, age = as.numeric(clin[ids, "age_at_index"]),
                 stage = as.character(clin[ids, TCGA_STAGE_COL]),
                 time = as.numeric(cdr$PFI.time[ck])/365.25, ev = as.integer(cdr$PFI[ck]))[keep]
TT[, SIA := CD8A / (CD8A + C1Q)]
TT <- tcga_dedup(TT[is.finite(SIA)])
TT[, stg2 := factor(sub("^Stage_", "", stage), levels = c("I","II","III","IV"))]
TT <- TT[!is.na(stg2)][is.finite(time) & time > 0 & !is.na(ev) & is.finite(age)]
TT[, siaz := z(SIA)]
put("TCGA", "whole cohort (3C layer)", "uniform age+stage", nrow(TT), sum(TT$ev),
    coxph(Surv(time, ev) ~ siaz + age + stg2, data = TT), "population unchanged")
TP <- TT[is.finite(prol)]
TP[, hi := prol > median(prol)]
for (s in c(TRUE, FALSE)) {
  D <- copy(TP[hi == s]); D[, siaz := z(SIA)]
  put("TCGA", sprintf("%s half (4D layer)", ifelse(s, "high-prolif", "low-prolif")),
      "uniform age+stage", nrow(D), sum(D$ev),
      coxph(Surv(time, ev) ~ siaz + age + stg2, data = D))
}
mi <- coxph(Surv(time, ev) ~ siaz * hi + age + stg2, data = copy(TP)[, siaz := z(SIA)])
cat(sprintf("  TCGA interaction SIA x half p = %.3f\n",
            summary(mi)$coefficients[grep(":", rownames(summary(mi)$coefficients))[1], 5]))

## ================= METABRIC (population expands: grade no longer required) ==================
cat("\n=== METABRIC ===\n")
MP  <- fread("data/metabric/metabric_mrna_proliferation.tsv")
mc  <- fread("data/metabric/brca_metabric_clinical_data-2.tsv", sep="\t", na.strings=c("NA",""))
mex <- fread("data/metabric/metabric_mrna_selected_genes.tsv", sep="\t", na.strings=c("NA",""))
icx <- grep("Patient ID", names(mc), value=TRUE)[1]; pcx <- grep("Pam50", names(mc), value=TRUE)[1]
gc2 <- names(mex)[1]; sy2 <- mex[[gc2]]; sm2 <- setdiff(names(mex), gc2)
mm2 <- match(sm2, mc[[icx]])
ge2 <- function(g){ i<-which(sy2==g); 2^as.numeric(unlist(mex[i[1], ..sm2])) }
pg  <- setdiff(names(MP), "gene"); pm <- match(sm2, pg)
PZ  <- scale(t(as.matrix(MP[, ..pg])[, pm, drop = FALSE]))
epM <- metabric_endpoint(mc, mm2)
M <- data.table(
  lum = grepl("LumA|LumB", mc[[pcx]][mm2]),
  her2neg = mc[["HER2 Status"]][mm2] %in% HER2NEG_METABRIC_VALUE,
  early = as.character(mc[["Tumor Stage"]][mm2]) %in% c("1","2"),
  CD8A = ge2("CD8A"), C1Q = rowMeans(cbind(ge2("C1QA"),ge2("C1QB"),ge2("C1QC")), na.rm=TRUE),
  prol = rowMeans(PZ), age = as.numeric(mc[["Age at Diagnosis"]][mm2]),
  stage = as.numeric(mc[["Tumor Stage"]][mm2]),
  time = epM$time, ev = epM$ev)
# the all-stage luminal HER2-negative frame is kept as well, under the same uniform rule, so that the all-stage versus
# stage I-II cells (step_F93, a check for Supplementary Table 2) are built on the regime Figure 3C uses.
MALL <- copy(M)[lum & her2neg]
MALL[, SIA := CD8A/(CD8A+C1Q)]
MALL <- MALL[is.finite(SIA) & is.finite(time) & time > 0 & !is.na(ev) & is.finite(age) & is.finite(stage)]
MALL[, siaz := z(SIA)]
fwrite(MALL[, .(CD8A, C1Q, SIA, siaz, age, stage, time, ev)],
       "output/tables/F89_frame_metabric_allstage.tsv", sep = "\t")
M <- M[lum & her2neg & early]
M[, SIA := CD8A/(CD8A+C1Q)]
M <- M[is.finite(SIA) & is.finite(time) & time > 0 & !is.na(ev) & is.finite(age) & is.finite(stage)]
M[, siaz := z(SIA)]
put("METABRIC", "whole cohort (3C layer)", "uniform age+stage", nrow(M), sum(M$ev),
    coxph(Surv(time, ev) ~ siaz + age + factor(stage), data = M),
    "grade-missing patients readmitted")
MPp <- M[is.finite(prol)]
MPp[, hi := prol > median(prol)]
for (s in c(TRUE, FALSE)) {
  D <- copy(MPp[hi == s]); D[, siaz := z(SIA)]
  put("METABRIC", sprintf("%s half (4D layer)", ifelse(s, "high-prolif", "low-prolif")),
      "uniform age+stage", nrow(D), sum(D$ev),
      coxph(Surv(time, ev) ~ siaz + age + factor(stage), data = D))
}
mi <- coxph(Surv(time, ev) ~ siaz * hi + age + factor(stage), data = copy(MPp)[, siaz := z(SIA)])
cat(sprintf("  METABRIC interaction SIA x half p = %.3f\n",
            summary(mi)$coefficients[grep(":", rownames(summary(mi)$coefficients))[1], 5]))

## ================= SCAN-B (population expands: grade/period/treatment freed) ================
cat("\n=== SCAN-B ===\n")
sbc <- fread(SCANB_CLINICAL, sep="\t", na.strings=c("NA",""))
sbe <- fread(SCANB_EXPR, sep="\t", na.strings=c("NA",""))
sgc <- names(sbe)[1]; sgs <- sbe[[sgc]]; ssm <- setdiff(names(sbe), sgc)
geS <- function(g){ i<-which(sgs==g); as.numeric(unlist(sbe[i[1], ..ssm])) }
SPZ <- scale(do.call(cbind, lapply(PROLIF, function(g) log2(geS(g) + 1))))
sbc[, assay := trimws(as.character(get(SCANB_ASSAY_COL)))]
smm <- match(ssm, sbc[["assay"]])
ep <- scanb_endpoint(sbc, smm, which = SCANB_ENDPOINT_KEY)
S <- data.table(assay=ssm,
  lum = sbc[[SCANB_PAM50_COL]][smm] %in% c("LumA","LumB"),
  fup = sbc[["Follow.up.cohort"]][smm] %in% TRUE,
  pat = sbc[["Patient"]][smm], grp = as.character(sbc[["ClinGroup"]][smm]),
  CD8A = geS("CD8A"), C1Q = rowMeans(cbind(geS("C1QA"),geS("C1QB"),geS("C1QC")), na.rm=TRUE),
  prol = rowMeans(SPZ), age = as.numeric(sbc[["Age_5y_bin_upper"]][smm]),
  pT_raw = sbc[["pT"]][smm], ln_raw = sbc[["LN.spec"]][smm],
  time = ep$time, ev = ep$ev)
S <- S[fup == TRUE & lum == TRUE & grepl("^ERpHER2n", grp)]
setorder(S, pat, assay); S <- S[!duplicated(pat)]
S <- S[scanb_stage_I_IIB(pT_raw, ln_raw)]
S[, SIA := CD8A/(CD8A+C1Q)]
S <- S[is.finite(time) & time > 0 & !is.na(ev) & is.finite(SIA) & is.finite(age)]
S[, stg3 := scanb_stage_levels(pT_raw, ln_raw)]
S[, siaz := z(SIA)]
put("SCAN-B", "whole cohort (3C layer)", "uniform age+stage", nrow(S), sum(S$ev),
    coxph(Surv(time, ev) ~ siaz + age + stg3, data = S),
    "grade/period/treatment-missing readmitted")
# RFi is reported beside DRFi
epR <- scanb_endpoint(sbc, smm, which = "RFi")
SR <- copy(S)[, `:=`(timeR = epR$time[match(assay, ssm)], evR = epR$ev[match(assay, ssm)])]
SR <- SR[is.finite(timeR) & timeR > 0 & !is.na(evR)]
mR <- coxph(Surv(timeR, evR) ~ siaz + age + stg3, data = SR)
ciR <- summary(mR)$conf.int; coR <- summary(mR)$coefficients
ROWS[[length(ROWS) + 1]] <- data.table(cohort = "SCAN-B", layer = "whole cohort, RFi",
  model = "uniform age+stage", n = nrow(SR), ev = sum(SR$evR),
  HR = ciR["siaz",1], lo = ciR["siaz",3], hi = ciR["siaz",4], p = coR["siaz",5],
  loghr = coR["siaz",1], se = coR["siaz",3], note = "both endpoints, always")
cat(sprintf("  %-9s %-28s %-22s n=%5d ev=%4d  %.3f (%.3f-%.3f) p=%.4f\n", "SCAN-B",
    "whole cohort, RFi", "uniform age+stage", nrow(SR), sum(SR$evR),
    ciR["siaz",1], ciR["siaz",3], ciR["siaz",4], coR["siaz",5]))
SP <- S[is.finite(prol)]
SP[, hi := prol > median(prol)]
for (s in c(TRUE, FALSE)) {
  D <- copy(SP[hi == s]); D[, siaz := z(SIA)]
  put("SCAN-B", sprintf("%s half (4D layer)", ifelse(s, "high-prolif", "low-prolif")),
      "uniform age+stage", nrow(D), sum(D$ev),
      coxph(Surv(time, ev) ~ siaz + age + stg3, data = D))
}
mi <- coxph(Surv(time, ev) ~ siaz * hi + age + stg3, data = copy(SP)[, siaz := z(SIA)])
cat(sprintf("  SCAN-B interaction SIA x half p = %.3f\n",
            summary(mi)$coefficients[grep(":", rownames(summary(mi)$coefficients))[1], 5]))

## ================= tertile design under uniform adjustment (Supplementary Table 10 layer) ================
cat("\n=== tertile design, uniform adjustment ===\n")
tri_u <- function(D, cohort, rhs) {
  D <- copy(D)[is.finite(prol)]
  qs <- quantile(D$SIA, c(1/3, 2/3))
  D[, ter := factor(fifelse(SIA <= qs[1], "low", fifelse(SIA <= qs[2], "medium", "high")),
                    levels = c("low","medium","high"))]
  H <- D[prol > median(prol)]
  tb <- H[, .(n = .N, ev = sum(ev)), keyby = ter]
  if (min(tb$ev) < 12) { cat(sprintf("  %-9s below floor (%s)\n", cohort,
                                     paste(tb$ev, collapse="/"))); return(NULL) }
  m <- coxph(as.formula(paste0("Surv(time, ev) ~ ter", rhs)), data = H)
  ci <- summary(m)$conf.int; co <- summary(m)$coefficients
  cat(sprintf("  %-9s high vs low %.3f (%.3f-%.3f) p=%.4f | medium %.3f (%.3f-%.3f)\n", cohort,
      ci["terhigh",1], ci["terhigh",3], ci["terhigh",4], co["terhigh",5],
      ci["termedium",1], ci["termedium",3], ci["termedium",4]))
  data.table(cohort, loghr = co["terhigh",1], se = co["terhigh",3], ev = sum(tb$ev))
}
TRIU <- rbindlist(list(tri_u(TT, "TCGA", " + age + stg2"),
                       tri_u(M, "METABRIC", " + age + factor(stage)"),
                       tri_u(S, "SCAN-B", " + age + stg3")))

## ================= pooled externals =========================================================
pool <- function(d, lab) {
  w <- 1/d$se^2; b <- sum(w*d$loghr)/sum(w); se <- sqrt(1/sum(w))
  qv <- sum(w*(d$loghr - b)^2); dfq <- nrow(d) - 1
  cat(sprintf("  %-42s %.3f (%.3f-%.3f) p=%.4f  I2=%.0f%%\n", lab, exp(b),
      exp(b-1.96*se), exp(b+1.96*se), 2*pnorm(-abs(b/se)), max(0,(qv-dfq)/qv)*100))
  data.table(cohort = "POOLED external", layer = lab, model = "uniform age+stage",
             n = sum(d$n %||% NA), ev = sum(d$ev), HR = exp(b), lo = exp(b-1.96*se),
             hi = exp(b+1.96*se), p = 2*pnorm(-abs(b/se)), loghr = b, se = se,
             note = sprintf("I2=%.0f%%", max(0,(qv-dfq)/qv)*100))
}
## ================= producer tables for the uniform regime ===================================
# These are the sources for Figure 3C, Figure 4D and the tertile table. Column layouts mirror F53 / F83.
# Marker transforms per cohort as in F53: TCGA z(log2(x+1)), METABRIC z(log2(x)), SCAN-B z(log(x+1)). The study-cohort
# rows pass through from F53 unchanged (its own model).

F53OLD <- fread("output/tables/F53_three_cohort_forest.tsv")
mkrow <- function(D, vnam, lab, coh, endp, popl, rhs) {
  m <- coxph(as.formula(paste0("Surv(time, ev) ~ ", vnam, rhs)), data = D)
  ci <- summary(m)$conf.int; co <- summary(m)$coefficients
  data.table(cohort = coh, endpoint = endp, pop = popl, var = lab,
             HR = ci[vnam, 1], lo = ci[vnam, 3], hi = ci[vnam, 4], p = co[vnam, 5],
             n = nrow(D), ev = sum(D$ev))
}
TT[, `:=`(cd8z = z(log2(CD8A + 1)), c1qz = z(log2(C1Q + 1)))]
M[,  `:=`(cd8z = z(log2(CD8A)),     c1qz = z(log2(C1Q)))]
S[,  `:=`(cd8z = z(log(CD8A + 1)),  c1qz = z(log(C1Q + 1)))]
SR[, `:=`(cd8z = z(log(CD8A + 1)),  c1qz = z(log(C1Q + 1)))]
FGNEW <- rbindlist(list(
  F53OLD[cohort == "BCY (mIF)"],
  mkrow(M,  "cd8z", "CD8", "METABRIC", "RFS", "stage I-II", " + age + factor(stage)"),
  mkrow(M,  "c1qz", "M2",  "METABRIC", "RFS", "stage I-II", " + age + factor(stage)"),
  mkrow(M,  "siaz", "SIA", "METABRIC", "RFS", "stage I-II", " + age + factor(stage)"),
  mkrow(TT, "cd8z", "CD8", "TCGA", "PFI", "all stages", " + age + stg2"),
  mkrow(TT, "c1qz", "M2",  "TCGA", "PFI", "all stages", " + age + stg2"),
  mkrow(TT, "siaz", "SIA", "TCGA", "PFI", "all stages", " + age + stg2"),
  mkrow(S,  "cd8z", "CD8", "SCAN-B", SCANB_ENDPOINT_KEY, "stage I-II", " + age + stg3"),
  mkrow(S,  "c1qz", "M2",  "SCAN-B", SCANB_ENDPOINT_KEY, "stage I-II", " + age + stg3"),
  mkrow(S,  "siaz", "SIA", "SCAN-B", SCANB_ENDPOINT_KEY, "stage I-II", " + age + stg3"),
  {SRx <- copy(SR)[, `:=`(time = timeR, ev = evR)]
   rbindlist(list(mkrow(SRx, "cd8z", "CD8", "SCAN-B", "RFi", "stage I-II", " + age + stg3"),
                  mkrow(SRx, "c1qz", "M2",  "SCAN-B", "RFi", "stage I-II", " + age + stg3"),
                  mkrow(SRx, "siaz", "SIA", "SCAN-B", "RFi", "stage I-II", " + age + stg3")))}
), use.names = TRUE, fill = TRUE)
fwrite(FGNEW, "output/tables/F89_three_cohort_forest.tsv", sep = "\t")
cat(sprintf("\nwrote F89_three_cohort_forest.tsv (%d rows, BCY passed through from F53)\n",
            nrow(FGNEW)))

# 4D layer in F83 schema, BCY row passed through from F83
F83OLD <- fread("output/tables/F83_sia_within_proliferation.tsv")
h2s <- function(coh, D, rhs) {
  o <- list()
  for (s in c(TRUE, FALSE)) {
    DD <- copy(D[hi == s]); DD[, siaz := z(SIA)]
    m <- coxph(as.formula(paste0("Surv(time, ev) ~ siaz", rhs)), data = DD)
    ci <- summary(m)$conf.int; co <- summary(m)$coefficients
    o[[length(o)+1]] <- data.table(cohort = coh,
      endpoint = F83OLD[cohort == coh, endpoint][1], rule = "median",
      stratum = ifelse(s, "high proliferation", "low proliferation"),
      n = nrow(DD), ev = sum(DD$ev), HR = ci["siaz",1], lo = ci["siaz",3],
      hi_ci = ci["siaz",4], p = co["siaz",5],
      rho = F83OLD[cohort == coh, rho][1],
      loghr = co["siaz",1], se = co["siaz",3])
  }
  mi <- coxph(as.formula(paste0("Surv(time, ev) ~ siaz * hi", rhs)),
              data = copy(D)[, siaz := z(SIA)])
  pint <- summary(mi)$coefficients[grep(":", rownames(summary(mi)$coefficients))[1], 5]
  rbindlist(o)[, p_interaction := pint][]
}
W83 <- rbindlist(list(h2s("TCGA", TP, " + age + stg2"),
                      h2s("METABRIC", MPp, " + age + factor(stage)"),
                      h2s("SCAN-B", SP, " + age + stg3"),
                      F83OLD[cohort == "BCY"]), use.names = TRUE, fill = TRUE)
fwrite(W83, "output/tables/F89_sia_within_proliferation.tsv", sep = "\t")
HP <- W83[stratum == "high proliferation" & cohort != "BCY"]
w <- 1/HP$se^2; b <- sum(w*HP$loghr)/sum(w); sep <- sqrt(1/sum(w))
qv <- sum(w*(HP$loghr-b)^2); dfq <- nrow(HP)-1
P83 <- data.table(set = "external cohorts only (TCGA, METABRIC, SCAN-B)", k = nrow(HP),
  ev = sum(HP$ev), HR_fixed = exp(b), lo_fixed = exp(b-1.96*sep), hi_fixed = exp(b+1.96*sep),
  p_fixed = 2*pnorm(-abs(b/sep)), I2 = max(0,(qv-dfq)/qv)*100, p_Q = pchisq(qv, dfq, lower.tail=FALSE))
fwrite(P83, "output/tables/F89_pooled.tsv", sep = "\t")
cat(sprintf("wrote F89_sia_within_proliferation.tsv + F89_pooled.tsv (pooled %.3f, p %.4f)\n",
            P83$HR_fixed, P83$p_fixed))

# tertile design under uniform, TCGA counts row included (below floor)
tri_full <- function(D, cohort, rhs) {
  D <- copy(D)[is.finite(prol)]
  qs <- quantile(D$SIA, c(1/3, 2/3))
  D[, ter := factor(fifelse(SIA <= qs[1], "low", fifelse(SIA <= qs[2], "medium", "high")),
                    levels = c("low","medium","high"))]
  H <- D[prol > median(prol)]
  tb <- H[, .(n = .N, ev = sum(ev)), keyby = ter]
  base <- data.table(cohort, n_low=tb$n[1], n_med=tb$n[2], n_high=tb$n[3],
                     ev_low=tb$ev[1], ev_med=tb$ev[2], ev_high=tb$ev[3])
  if (min(tb$ev) < 12) return(base[, `:=`(HR_med=NA_real_, lo_med=NA_real_, hi_med=NA_real_,
    p_med=NA_real_, HR_high=NA_real_, lo_high=NA_real_, hi_high=NA_real_, p_high=NA_real_,
    loghr_high=NA_real_, se_high=NA_real_)][])
  m <- coxph(as.formula(paste0("Surv(time, ev) ~ ter", rhs)), data = H)
  ci <- summary(m)$conf.int; co <- summary(m)$coefficients
  base[, `:=`(HR_med=ci["termedium",1], lo_med=ci["termedium",3], hi_med=ci["termedium",4],
    p_med=co["termedium",5], HR_high=ci["terhigh",1], lo_high=ci["terhigh",3],
    hi_high=ci["terhigh",4], p_high=co["terhigh",5],
    loghr_high=co["terhigh",1], se_high=co["terhigh",3])][]
}
TRI9 <- rbindlist(list(tri_full(TT, "TCGA", " + age + stg2"),
                       tri_full(M, "METABRIC", " + age + factor(stage)"),
                       tri_full(S, "SCAN-B", " + age + stg3")))
fwrite(TRI9, "output/tables/F89_trichotomised.tsv", sep = "\t")
TPd <- TRI9[is.finite(loghr_high)]
w <- 1/TPd$se_high^2; b <- sum(w*TPd$loghr_high)/sum(w); sep <- sqrt(1/sum(w))
qv <- sum(w*(TPd$loghr_high-b)^2); dfq <- nrow(TPd)-1
TP9 <- data.table(set = "pooled, highest vs lowest SIA tertile, high-proliferation half",
  k = nrow(TPd), ev = TPd[, sum(ev_low+ev_med+ev_high)],
  HR_fixed = exp(b), lo_fixed = exp(b-1.96*sep), hi_fixed = exp(b+1.96*sep),
  p_fixed = 2*pnorm(-abs(b/sep)), I2 = max(0,(qv-dfq)/qv)*100,
  p_Q = pchisq(qv, dfq, lower.tail=FALSE))
fwrite(TP9, "output/tables/F89_trichotomised_pooled.tsv", sep = "\t")
cat(sprintf("wrote F89_trichotomised(.pooled).tsv (pooled high vs low %.3f, p %.4f)\n",
            TP9$HR_fixed, TP9$p_fixed))

# proportional hazards under the uniform principal models
cat("\n=== cox.zph, uniform principal models (SIA term / global) ===\n")
PHrows <- list()
for (nm in list(list("TCGA", TT, " + age + stg2"),
                list("METABRIC", M, " + age + factor(stage)"),
                list("SCAN-B", S, " + age + stg3"))) {
  m <- coxph(as.formula(paste0("Surv(time, ev) ~ siaz", nm[[3]])), data = nm[[2]])
  zp <- cox.zph(m)$table
  PHrows[[length(PHrows)+1]] <- data.table(cohort = nm[[1]],
    p_sia = zp["siaz", "p"], p_global = zp["GLOBAL", "p"])
  cat(sprintf("  %-9s SIA p = %.3f   global p = %.3f\n", nm[[1]],
              zp["siaz","p"], zp["GLOBAL","p"]))
}
fwrite(rbindlist(PHrows), "output/tables/F89_ph.tsv", sep = "\t")

`%||%` <- function(a, b) if (is.null(a)) b else a
ALL <- rbindlist(ROWS, fill = TRUE)
cat("\n=== pooled ===\n")
PH <- ALL[grepl("high-prolif half", layer) & cohort != "BCY"]
PW <- ALL[layer == "whole cohort (3C layer)" & cohort != "BCY"]
P1 <- pool(PH, "high-proliferation half, externals")
P2 <- pool(PW, "whole cohorts, externals (not for print)")
P3 <- if (nrow(TRIU)) pool(TRIU[, .(cohort, loghr, se, ev, n = NA_integer_)],
                           "tertile high vs low, externals") else NULL
OUT <- rbindlist(list(ALL, P1, P2, P3), fill = TRUE)
fwrite(OUT, "output/tables/F89_uniform_regime.tsv", sep = "\t")
# the per-cohort frames are written out so that the test of SIA against M2 runs on exactly the populations Figure 3C
# reports.
fwrite(TT[, .(CD8A, C1Q, SIA, siaz, age, stg2, time, ev)],
       "output/tables/F89_frame_tcga.tsv", sep = "\t")
fwrite(M[,  .(CD8A, C1Q, SIA, siaz, age, stage, time, ev)],
       "output/tables/F89_frame_metabric.tsv", sep = "\t")
fwrite(S[,  .(CD8A, C1Q, SIA, siaz, age, stg3, time, ev)],
       "output/tables/F89_frame_scanb.tsv", sep = "\t")
cat("wrote output/tables/F89_frame_{tcga,metabric,scanb}.tsv\n")
cat("\nwrote output/tables/F89_uniform_regime.tsv\n")
})

# ---- step_F93_stage_panel_uniform.R: stage-restricted panel under the uniform regime -------------
local({
# Stage-restriction cells under the uniform regime: all stages versus stage I-II for CD8, M2 and SIA in METABRIC.
# Both rungs are fitted under the uniform age + stage model of Figure 3C, and the stage I-II cells are asserted against
# Figure 3C before anything is written. No stage panel is drawn in the current figures, Supplementary Table 2 (stage
# windows, built in R/09) uses these cells as a check.
# Writes output/tables/F93_stage_panel_uniform.tsv.
suppressWarnings(suppressMessages({ library(survival); library(data.table) }))
options(warn = 1, width = 190)

z <- function(x) as.numeric(scale(as.numeric(x)))
ALL <- fread("output/tables/F89_frame_metabric_allstage.tsv")
RES <- fread("output/tables/F89_frame_metabric.tsv")

cell <- function(D, pop) {
  D <- copy(D)
  D[, cd8z := z(log2(CD8A + 1))]; D[, c1qz := z(log2(C1Q + 1))]; D[, siaz := z(SIA)]
  out <- rbindlist(lapply(list(c("CD8","cd8z"), c("M2 (C1q)","c1qz"), c("SIA","siaz")), function(v) {
    m <- coxph(as.formula(sprintf("Surv(time, ev) ~ %s + age + factor(stage)", v[2])), data = D)
    s <- summary(m)$coefficients; ci <- suppressWarnings(confint(m))
    data.table(var = v[1], HR = exp(s[v[2],"coef"]), lo = exp(ci[v[2],1]), hi = exp(ci[v[2],2]),
               p = s[v[2],5], sd_raw = sd(D[[sub("z$","",v[2])]], na.rm = TRUE))
  }))
  out[, `:=`(cohort = "METABRIC", endpoint = "relapse-free", pop = pop,
             n = nrow(D), ev = sum(D$ev))]
  out[]
}
R <- rbind(cell(ALL, "all stages"), cell(RES, "stage I-II"))

# ---- the restricted cells must reproduce Figure 3C -----------------------------------------
FG <- fread("output/tables/F89_three_cohort_forest.tsv")[cohort == "METABRIC"]
for (v in c("CD8","SIA")) {
  got <- R[var == v & pop == "stage I-II", HR]
  want <- FG[var == v, HR]
  cat(sprintf("  anchor %-9s panel %.3f | Figure 3C %.3f | %s\n", v, got, want,
              ifelse(abs(got - want) < 0.005, "OK", "DRIFTED")))
  stopifnot("the stage I-II cell no longer matches Figure 3C" = abs(got - want) < 0.005)
}
got <- R[var == "M2 (C1q)" & pop == "stage I-II", HR]; want <- FG[var == "M2", HR]
cat(sprintf("  anchor %-9s panel %.3f | Figure 3C %.3f | %s\n", "M2 (C1q)", got, want,
            ifelse(abs(got - want) < 0.005, "OK", "DRIFTED")))
stopifnot(abs(got - want) < 0.005)
stopifnot("the restricted population must be the smaller one" =
            R[pop == "stage I-II", n][1] < R[pop == "all stages", n][1])

fwrite(R, "output/tables/F93_stage_panel_uniform.tsv", sep = "\t")
cat("\n"); print(R[, .(pop, var, n, ev, HR = round(HR, 3), p = signif(p, 2))], row.names = FALSE)
cat("\nwrote output/tables/F93_stage_panel_uniform.tsv\n")
})

# ---- step_F107_pooled_external_replication.R: pooled external replication ------------------------
local({
# Pooled estimate of the three external cohorts. The study cohort is not in either pool, because a replication estimate
# must not contain the discovery cohort. Its row is carried for reference only (in_pool = FALSE).
# Per-cohort rows and two pooled rows for SIA per SD (the Figure 3C layer) and for the highest versus lowest SIA tertile
# (cut within each cohort), with Q, I2, tau2 and fixed- and random-effects (REML) forms. Quoted in the text.
# The tertile contrast is post hoc, and its event base is the two extreme tertiles (300 events), not the 457 of the fitted
# models. Both are written into the table. The fixed-effect form is printed, as in Figure 4D, with k = 3 no tau2 estimator
# is reliable, so the random-effects and Knapp-Hartung forms are stored as sensitivities.
# Inputs: F89_frame_{tcga,metabric,scanb}.tsv (the Figure 3C populations), F89_uniform_regime.tsv (asserted against).
# Output: output/tables/F107_pooled_external_replication.tsv.
suppressPackageStartupMessages({library(data.table); library(survival)})
OUT <- "output/tables/F107_pooled_external_replication.tsv"

CO <- list(
  list(id = "TCGA-BRCA", file = "output/tables/F89_frame_tcga.tsv", fc = "TCGA", fe = "PFI",
       rhs = " + age + stg2",           endpoint = "progression-free interval", pop = "all stages"),
  list(id = "METABRIC",  file = "output/tables/F89_frame_metabric.tsv", fc = "METABRIC", fe = "RFS",
       rhs = " + age + factor(stage)",  endpoint = "relapse-free survival",     pop = "stage I-II"),
  list(id = "SCAN-B",    file = "output/tables/F89_frame_scanb.tsv", fc = "SCAN-B", fe = "DRFi",
       rhs = " + age + stg3",           endpoint = "distant recurrence-free interval", pop = "stage I-II"))

fit1 <- function(D, rhs, term, coefname = term) {
  m  <- coxph(as.formula(paste0("Surv(time, ev) ~ ", term, rhs)), data = D)
  s  <- summary(m)
  list(loghr = s$coefficients[coefname, 1], se = s$coefficients[coefname, 3],
       HR = s$conf.int[coefname, 1], lo = s$conf.int[coefname, 3], hi = s$conf.int[coefname, 4],
       p = s$coefficients[coefname, 5])
}

rows <- list()
for (co in CO) {
  D <- fread(co$file)
  stopifnot(all(c("siaz", "SIA", "time", "ev") %in% names(D)))

  a <- fit1(D, co$rhs, "siaz")                              # per SD, the Figure 3C layer
  rows[[length(rows) + 1]] <- data.table(
    contrast = "per SD", cohort = co$id, fc = co$fc, fe = co$fe, endpoint = co$endpoint, pop = co$pop,
    n = nrow(D), ev = sum(D$ev), n_contrast = nrow(D), ev_contrast = sum(D$ev),
    HR = a$HR, lo = a$lo, hi = a$hi, p = a$p, loghr = a$loghr, se = a$se, in_pool = TRUE)

  q <- quantile(D$SIA, c(1/3, 2/3))                         # tertiles cut within the cohort
  D[, ter := factor(fifelse(SIA <= q[1], "low", fifelse(SIA <= q[2], "medium", "high")),
                    levels = c("low", "medium", "high"))]
  b <- fit1(D, co$rhs, "ter", "terhigh")
  ex <- D[ter != "medium"]                                  # only the two extremes inform it
  rows[[length(rows) + 1]] <- data.table(
    contrast = "highest vs lowest tertile", cohort = co$id, fc = co$fc, fe = co$fe, endpoint = co$endpoint, pop = co$pop,
    n = nrow(D), ev = sum(D$ev), n_contrast = nrow(ex), ev_contrast = sum(ex$ev),
    HR = b$HR, lo = b$lo, hi = b$hi, p = b$p, loghr = b$loghr, se = b$se, in_pool = TRUE)
}
R <- rbindlist(rows)

pool <- function(d, contrast) {
  w  <- 1 / d$se^2
  b  <- sum(w * d$loghr) / sum(w); se <- sqrt(1 / sum(w))
  Q  <- sum(w * (d$loghr - b)^2); dfq <- nrow(d) - 1
  I2 <- max(0, (Q - dfq) / Q) * 100
  t2 <- max(0, (Q - dfq) / (sum(w) - sum(w^2) / sum(w)))    # DerSimonian-Laird
  wr <- 1 / (d$se^2 + t2); br <- sum(wr * d$loghr) / sum(wr); ser <- sqrt(1 / sum(wr))
  # Knapp-Hartung, stored as the conservative small-k sensitivity, not as the printed form
  kh <- sqrt(sum(wr * (d$loghr - br)^2) / (nrow(d) - 1) / sum(wr))
  tq <- qt(0.975, nrow(d) - 1)
  data.table(
    contrast = contrast, cohort = "POOLED external", endpoint = "mixed, see rows",
    pop = "mixed, see rows", n = sum(d$n), ev = sum(d$ev),
    n_contrast = sum(d$n_contrast), ev_contrast = sum(d$ev_contrast),
    HR = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se),
    p = 2 * pnorm(-abs(b / se)), loghr = b, se = se, in_pool = NA,
    k = nrow(d), Q = Q, Q_df = dfq, Q_p = pchisq(Q, dfq, lower.tail = FALSE), I2 = I2, tau2 = t2,
    HR_random = exp(br), lo_random = exp(br - 1.96 * ser), hi_random = exp(br + 1.96 * ser),
    p_random = 2 * pnorm(-abs(br / ser)),
    lo_KH = exp(br - tq * kh), hi_KH = exp(br + tq * kh),
    p_KH = 2 * pt(-abs(br / kh), nrow(d) - 1))
}

P <- rbindlist(list(pool(R[contrast == "per SD"], "per SD"),
                    pool(R[contrast == "highest vs lowest tertile"], "highest vs lowest tertile")))

# ---- assert the per-SD pool against the value step_F89 already wrote -------------------------
F89 <- fread("output/tables/F89_uniform_regime.tsv")
anchor <- F89[cohort == "POOLED external" & grepl("whole cohorts", layer)]
stopifnot("F107 must reproduce the F89 whole-cohort external pool" =
            nrow(anchor) == 1L &&
            abs(P[contrast == "per SD", HR] - anchor$HR) < 1e-9 &&
            P[contrast == "per SD", ev] == anchor$ev &&
            P[contrast == "per SD", n]  == anchor$n)
# ---- and the per-cohort rows against the published forest -----------------------------------
FG <- fread("output/tables/F89_three_cohort_forest.tsv")[var == "SIA" & cohort != "BCY (mIF)"]
for (i in seq_len(nrow(R[contrast == "per SD"]))) {
  r <- R[contrast == "per SD"][i]
  g <- FG[cohort == r$fc & endpoint == r$fe]
  stopifnot("F107 per-cohort row must equal the Figure 3C row" =
              nrow(g) == 1L && abs(r$HR - g$HR) < 1e-9 && r$ev == g$ev && r$n == g$n)
}

fwrite(rbindlist(list(R[, !c("fc", "fe")], P), fill = TRUE), OUT, sep = "\t")

cat("\n=== F107 pooled external replication (BCY excluded from both pools) ===\n")
for (cn in c("per SD", "highest vs lowest tertile")) {
  cat(sprintf("\n%s\n", toupper(cn)))
  for (i in seq_len(nrow(R[contrast == cn]))) {
    r <- R[contrast == cn][i]
    cat(sprintf("  %-10s %-34s %5d / %4d   %.3f (%.3f-%.3f)  p=%.4f\n",
                r$cohort, r$endpoint, r$n, r$ev, r$HR, r$lo, r$hi, r$p))
  }
  p <- P[contrast == cn]
  cat(sprintf("  %-10s fixed effect, k=%d              %5d / %4d   %.3f (%.3f-%.3f)  p=%.2g\n",
              "POOLED", p$k, p$n, p$ev, p$HR, p$lo, p$hi, p$p))
  cat(sprintf("             informed by the contrasted cells  %5d / %4d\n",
              p$n_contrast, p$ev_contrast))
  cat(sprintf("             Q=%.3f df=%d p=%.3f  I2=%.1f%%  tau2=%.5f\n",
              p$Q, p$Q_df, p$Q_p, p$I2, p$tau2))
  cat(sprintf("             random effects %.3f (%.3f-%.3f) p=%.4f | Knapp-Hartung (%.3f-%.3f) p=%.3f\n",
              p$HR_random, p$lo_random, p$hi_random, p$p_random, p$lo_KH, p$hi_KH, p$p_KH))
}
cat(sprintf("\n[written] %s\n", OUT))
cat("[asserted] the per-SD pool and all three per-cohort rows match F89 exactly\n")
})

# ---- step_F84_young_external_sia.R: SIA in young external patients -------------------------------
local({
# SIA per SD in the young stratum of each external cohort (age <40, SCAN-B <=40, because its age is a 5-year bin),
# unadjusted and adjusted, with the study cohort as reference rows and pooled estimates: Supplementary Table 11.
# Fixed before any estimate was read: SIA z-scored within each analysis population. Two populations per cohort (the
# published stage window, METABRIC I-II, SCAN-B I-IIB, TCGA all stages, and all stages as sensitivity), adjusted rows use
# age + stage, SCAN-B reports DRFi (primary) and RFi. Young strata carry 11-17 events, so the 12-event floor is noted per row and instability flagged.
# TCGA stage is paper_pathologic_stage, one row per patient. Writes output/tables/F84_young_external_sia.tsv.
suppressWarnings(suppressMessages({ library(foreign); library(survival); library(data.table) }))
options(warn = 1, width = 220)

MINEV <- 12
zin <- function(x) { x <- as.numeric(x); o <- is.finite(x); (x - mean(x[o])) / sd(x[o]) }

RES <- list()
fit_row <- function(coh, popl, endp, model_lab, DAT, rhs_adj) {
  DAT <- copy(DAT)
  nev <- sum(DAT$ev)
  base <- data.table(cohort = coh, population = popl, endpoint = endp, model = model_lab,
                     n = nrow(DAT), events = nev, HR = NA_real_, lo = NA_real_,
                     hi = NA_real_, p = NA_real_, logHR = NA_real_, seHR = NA_real_,
                     note = "")
  if (nev < 5 || nrow(DAT) < 20) {
    base$note <- "too few events to fit"
    RES[[length(RES) + 1]] <<- base; return(invisible())
  }
  DAT[, siaz := zin(sia_raw)]                       # z WITHIN the analysis population
  fm <- paste0("Surv(tt, ev) ~ siaz", if (nzchar(rhs_adj)) paste0(" + ", rhs_adj) else "")
  wmsg <- character(0)
  fit <- withCallingHandlers(coxph(as.formula(fm), data = DAT),
           warning = function(w) { wmsg <<- c(wmsg, conditionMessage(w)); invokeRestart("muffleWarning") })
  sm <- summary(fit)$coefficients
  sep <- any(abs(sm[, 1]) > 5) || any(sm[, 3] > 5)
  notes <- c(if (nev < MINEV) sprintf("below the %d-event floor", MINEV),
             if (sep) "Separation: some term unstable",
             if (any(grepl("infinite", wmsg))) "coxph warned: coefficient may be infinite")
  base[, `:=`(HR = exp(sm["siaz", 1]),
              lo = exp(sm["siaz", 1] - 1.96 * sm["siaz", 3]),
              hi = exp(sm["siaz", 1] + 1.96 * sm["siaz", 3]),
              p = sm["siaz", 5], logHR = sm["siaz", 1], seHR = sm["siaz", 3],
              note = paste(notes, collapse = "; "))]
  RES[[length(RES) + 1]] <<- base
  invisible()
}

## ---- TCGA -----------------------------------------------------------------------------------
tpm  <- readRDS("data/tcga_brca/TCGA_BRCA_TPM_symbols.rds")
clin <- readRDS("data/tcga_brca/TCGA_BRCA_clin.rds")
cdr  <- read.delim("data/tcga_brca/TCGA_CDR_xena_sp.tsv", check.names = FALSE, stringsAsFactors = FALSE)
ids  <- intersect(rownames(clin), colnames(tpm))
gT   <- function(s) as.numeric(tpm[s, ids])
lumT <- grepl("LumA|LumB", clin[ids, "paper_BRCA_Subtype_PAM50"])
erbv <- log2(gT("ERBB2") + 1)
keepT <- lumT & (erbv < quantile(erbv[lumT], ERBB2_CENTILE, na.rm = TRUE))
ck <- match(substr(ids, 1, 12), cdr[["_PATIENT"]])
stopifnot(sum(!is.na(ck)) > 0.8 * length(ids))
Tt <- data.table(bar = substr(ids, 1, 12), sid = ids,
  cd8 = gT("CD8A"), c1q = rowMeans(cbind(gT("C1QA"), gT("C1QB"), gT("C1QC")), na.rm = TRUE),
  agev = as.numeric(clin[ids, "age_at_index"]),
  stgc = as.character(clin[ids, TCGA_STAGE_COL]),
  tt = as.numeric(cdr$PFI.time[ck]) / 365.25,
  ev = as.integer(cdr$PFI[ck]))[keepT]
Tt[, sia_raw := cd8 / (cd8 + c1q)]
Tt <- Tt[is.finite(tt) & tt > 0 & !is.na(ev) & is.finite(sia_raw) & is.finite(agev)]
Tt <- tcga_dedup(Tt)
Tt[, stg2 := factor(sub("^Stage_", "", stgc), levels = c("I", "II", "III", "IV"))]
Tt <- Tt[!is.na(stg2)]
TY <- Tt[agev < 40]
# within the young stratum the stage III/IV cells are tiny: stage is collapsed to I-II vs III-IV for the adjusted model
# only, as prespecified, and the model label says so
TY[, stgy := factor(fifelse(stg2 %in% c("I", "II"), "I-II", "III-IV"))]
fit_row("TCGA", "all stages, age <40",  "PFI", "unadjusted", TY, "")
fit_row("TCGA", "all stages, age <40",  "PFI", "adj: age + stage(I-II/III-IV)", TY, "agev + stgy")
TY12 <- TY[stg2 %in% c("I", "II")]
fit_row("TCGA", "stage I-II, age <40",  "PFI", "unadjusted", TY12, "")
fit_row("TCGA", "stage I-II, age <40",  "PFI", "adj: age + stage(I/II)", TY12, "agev + droplevels(stg2)")
# higher age thresholds (<45 and <50) in the published windows, so that the events grow while "young-ish" remains true
for (CUT in c(45, 50)) {
  TYC2 <- Tt[agev < CUT]
  TYC2[, stgy := factor(fifelse(stg2 %in% c("I", "II"), "I-II", "III-IV"))]
  lb <- sprintf("all stages, age <%d", CUT)
  fit_row("TCGA", lb, "PFI", "unadjusted", TYC2, "")
  fit_row("TCGA", lb, "PFI", "adj: age + stage(I-II/III-IV)", TYC2, "agev + stgy")
}

## ---- METABRIC -------------------------------------------------------------------------------
mc  <- fread("data/metabric/brca_metabric_clinical_data-2.tsv", sep = "\t", na.strings = c("NA",""))
mex <- fread("data/metabric/metabric_mrna_selected_genes.tsv", sep = "\t", na.strings = c("NA",""))
icx <- grep("Patient ID", names(mc), value = TRUE)[1]
pcx <- grep("Pam50", names(mc), value = TRUE)[1]
gcx <- names(mex)[1]; syv <- mex[[gcx]]; smv <- setdiff(names(mex), gcx)
mmv <- match(smv, mc[[icx]])
geM <- function(g) { i <- which(syv == g); 2^as.numeric(unlist(mex[i[1], ..smv])) }
M <- data.table(
  lum = grepl("LumA|LumB", mc[[pcx]][mmv]),
  h2n = mc[["HER2 Status"]][mmv] %in% HER2NEG_METABRIC_VALUE,
  early = as.character(mc[["Tumor Stage"]][mmv]) %in% c("1", "2"),
  cd8 = geM("CD8A"),
  c1q = rowMeans(cbind(geM("C1QA"), geM("C1QB"), geM("C1QC")), na.rm = TRUE),
  agev = as.numeric(mc[["Age at Diagnosis"]][mmv]),
  grdv = as.numeric(mc[["Neoplasm Histologic Grade"]][mmv]),
  stgv = as.numeric(mc[["Tumor Stage"]][mmv]),
  tt = metabric_endpoint(mc, mmv)$time,
  ev = metabric_endpoint(mc, mmv)$ev)
M <- M[lum & h2n]
M[, sia_raw := cd8 / (cd8 + c1q)]
M <- M[is.finite(tt) & tt > 0 & !is.na(ev) & is.finite(sia_raw) & is.finite(agev)]
MYA <- M[agev < 40]
MYE <- M[agev < 40 & early == TRUE]
MADJ <- "agev + factor(stgv)"        # uniform regime: age + stage
fit_row("METABRIC", "stage I-II, age <40", METABRIC_ENDPOINT, "unadjusted", MYE, "")
fit_row("METABRIC", "stage I-II, age <40", METABRIC_ENDPOINT, "adj: age + stage",
        MYE[is.finite(stgv)], MADJ)
fit_row("METABRIC", "all stages, age <40", METABRIC_ENDPOINT, "unadjusted", MYA, "")
fit_row("METABRIC", "all stages, age <40", METABRIC_ENDPOINT, "adj: age + stage",
        MYA[is.finite(stgv)], MADJ)
for (CUT in c(45, 50)) {
  MYC2 <- M[agev < CUT & early == TRUE]
  lb <- sprintf("stage I-II, age <%d", CUT)
  fit_row("METABRIC", lb, METABRIC_ENDPOINT, "unadjusted", MYC2, "")
  fit_row("METABRIC", lb, METABRIC_ENDPOINT, "adj: age + stage",
          MYC2[is.finite(stgv)], MADJ)
}

## ---- SCAN-B ---------------------------------------------------------------------------------
sbc <- fread(SCANB_CLINICAL, sep = "\t", na.strings = c("NA", ""))
sbc[, assay := trimws(as.character(get(SCANB_ASSAY_COL)))]
sbe <- fread(SCANB_EXPR, sep = "\t", na.strings = c("NA", ""))
sgv <- sbe[[1]]; ssm <- setdiff(names(sbe), names(sbe)[1])
geS <- function(g) { i <- which(sgv == g); as.numeric(unlist(sbe[i[1], ..ssm])) }
smm <- match(ssm, sbc[["assay"]])
S <- data.table(assay = ssm, pat = sbc[["Patient"]][smm],
  lum = sbc[[SCANB_PAM50_COL]][smm] %in% c("LumA", "LumB"),
  fup = sbc[["Follow.up.cohort"]][smm] %in% TRUE,
  grp = as.character(sbc[["ClinGroup"]][smm]),
  cd8 = geS("CD8A"), c1q = rowMeans(cbind(geS("C1QA"), geS("C1QB"), geS("C1QC")), na.rm = TRUE),
  agev = as.numeric(sbc[["Age_5y_bin_upper"]][smm]),
  pT_raw = sbc[["pT"]][smm], ln_raw = sbc[["LN.spec"]][smm],
  grv = as.character(sbc[["NHG"]][smm]),
  refy = as.numeric(sbc[["ReferenceYear"]][smm]),
  trt_raw = as.character(sbc[["TreatGroup"]][smm]))
# endpoints must be computed against the clinical table (sbc, via smm): S carries only selected columns, and
# scanb_endpoint() reads the raw endpoint columns, which are not in S
epD <- scanb_endpoint(sbc, smm, which = "DRFi")
epR <- scanb_endpoint(sbc, smm, which = "RFi")
S[, `:=`(ttD = epD$time, evD = epD$ev, ttR = epR$time, evR = epR$ev)]
S <- S[fup == TRUE & lum == TRUE & grepl("^ERpHER2n", grp)]
setorder(S, pat, assay); S <- S[!duplicated(pat)]
S[, sia_raw := cd8 / (cd8 + c1q)]
S <- S[is.finite(sia_raw) & is.finite(agev)]
S[, early := scanb_stage_I_IIB(pT_raw, ln_raw)]
# covariate constructions as in F53, with the pT collapse (T1 vs T2+) from the start
S[, grf   := factor(grv)]
S[, ptc   := factor(fifelse(pT_raw %in% c("T1mi", "T1a", "T1b", "T1c"), "T1", "T2+"))]
S[, nodes := factor(fifelse(ln_raw %in% c("N0", "SubMicroMet"), "N0",
                    fifelse(ln_raw == "1to3", "N1", "N2-3")), levels = c("N0", "N1", "N2-3"))]
S[, yearc := factor(fifelse(refy <= 2012, "2010-12", fifelse(refy <= 2015, "2013-15", "2016-18")))]
S[, treat := factor(fifelse(is.na(trt_raw), NA_character_,
                    fifelse(trt_raw == "Endo", "endocrine only", "chemotherapy-containing")))]
S[, stgy := scanb_stage_levels(pT_raw, ln_raw)]   # uniform regime stage levels
SBADJY <- "agev + stgy"
for (epk in c("DRFi", "RFi")) {
  D0 <- copy(S)
  if (epk == "DRFi") D0[, `:=`(tt = ttD, ev = evD)] else D0[, `:=`(tt = ttR, ev = evR)]
  D0 <- D0[is.finite(tt) & tt > 0 & !is.na(ev)]
  for (window in c("published", "all")) {
    DW <- if (window == "published") D0[early == TRUE] else copy(D0)
    plab <- if (window == "published") "stage I-IIB, age <=40" else "all stages, age <=40"
    cuts <- if (window == "published") c(40, 45, 50) else 40
    for (CUT in cuts) {
      plab2 <- sub("<=40", sprintf("<=%d", CUT), plab)
      DY <- DW[agev <= CUT]
      fit_row("SCAN-B", plab2, epk, "unadjusted", DY, "")
      DYC <- copy(DY)[, stgy := droplevels(stgy)]
      fit_row("SCAN-B", plab2, epk, "adj: age + stage", DYC, SBADJY)
    }
  }
}

## ---- BCY reference rows ---------------------------------------------------------------------
bd <- suppressWarnings(read.spss("data/bcy_mif/BCY_workingr_832_updated_211024.sav",
      use.value.labels = TRUE, to.data.frame = TRUE, max.value.labels = Inf, trim.factor.names = TRUE))
bd <- bcy_apply_endpoint_fix(bd)  # DDFS is censored at death for the 27 other-cause deaths before the 2012 review
B <- data.table(sia_raw = as.numeric(bd$SIA),
                tt = as.numeric(bd$DDFStime2021),
                ev = as.integer(as.character(bd$DDFScens2021) == "Distant recurrence"),
                young = grepl("^<", as.character(bd$Age_cat_2)),
                stg = as.character(bd$Stage_TNM_44),
                sub = as.character(bd$Subtype_BCY21),
                grd = as.character(bd$Elston_final_NE),
                trt = as.character(bd$Syst_treat_NE),
                per = as.character(bd$diadtm_final))
B <- B[sub %in% c("Lum A", "Lum B") & stg %in% c("Stage I", "Stage IIa")]
B <- B[complete.cases(B[, .(sia_raw, tt, ev)]) & tt > 0]
BY <- B[young == TRUE]
fit_row("BCY (mIF)", "stage I-IIa, age <40", "DDFS", "unadjusted", BY, "")
BYC <- BY[grd != "" & trt != "" & per != "" & !is.na(grd) & !is.na(trt) & !is.na(per)]
BYC[, `:=`(grdf = factor(grd), trtf = factor(trt), perf = factor(per))]
# age category is constant inside the stratum, so the BCY set here is grade+stage+treat+period
fit_row("BCY (mIF)", "stage I-IIa, age <40", "DDFS",
        "adj: grade + stage + treat + period", BYC, "grdf + factor(stg) + trtf + perf")

## ---- pool -----------------------------------------------------------------------------------
OUT <- rbindlist(RES, use.names = TRUE)
pool_rows <- function(rows, lab_pop, lab_model) {
  rows <- rows[is.finite(logHR) & is.finite(seHR)]
  if (nrow(rows) < 2) return(NULL)
  wv <- 1 / rows$seHR^2
  bh <- sum(wv * rows$logHR) / sum(wv)
  se <- sqrt(1 / sum(wv))
  qv <- sum(wv * (rows$logHR - bh)^2)
  dfq <- nrow(rows) - 1
  i2 <- max(0, (qv - dfq) / qv) * 100
  data.table(cohort = sprintf("POOLED (%s)", paste(rows$cohort, collapse = "+")),
             population = lab_pop, endpoint = "per-cohort", model = lab_model,
             n = sum(rows$n), events = sum(rows$events),
             HR = exp(bh), lo = exp(bh - 1.96 * se), hi = exp(bh + 1.96 * se),
             p = 2 * pnorm(-abs(bh / se)), logHR = bh, seHR = se,
             note = sprintf("Q p=%.2f, I2=%.0f%%", pchisq(qv, dfq, lower.tail = FALSE), i2))
}
sel <- function(coh, popl, model_like, endp = NULL) {
  r <- OUT[cohort == coh & population == popl & grepl(model_like, model, fixed = TRUE)]
  if (!is.null(endp)) r <- r[endpoint == endp]
  r
}
PW_UN <- rbindlist(list(sel("TCGA", "all stages, age <40", "unadjusted"),
                        sel("METABRIC", "stage I-II, age <40", "unadjusted"),
                        sel("SCAN-B", "stage I-IIB, age <=40", "unadjusted", "DRFi")))
PW_AD <- rbindlist(list(sel("TCGA", "all stages, age <40", "adj:"),
                        sel("METABRIC", "stage I-II, age <40", "adj:"),
                        sel("SCAN-B", "stage I-IIB, age <=40", "adj:", "DRFi")))
AS_UN <- rbindlist(list(sel("TCGA", "all stages, age <40", "unadjusted"),
                        sel("METABRIC", "all stages, age <40", "unadjusted"),
                        sel("SCAN-B", "all stages, age <=40", "unadjusted", "DRFi")))
AS_AD <- rbindlist(list(sel("TCGA", "all stages, age <40", "adj:"),
                        sel("METABRIC", "all stages, age <40", "adj:"),
                        sel("SCAN-B", "all stages, age <=40", "adj:", "DRFi")))
CUT_POOLS <- list()
for (CUT in c(45, 50)) {
  pu <- rbindlist(list(sel("TCGA", sprintf("all stages, age <%d", CUT), "unadjusted"),
                       sel("METABRIC", sprintf("stage I-II, age <%d", CUT), "unadjusted"),
                       sel("SCAN-B", sprintf("stage I-IIB, age <=%d", CUT), "unadjusted", "DRFi")))
  pa <- rbindlist(list(sel("TCGA", sprintf("all stages, age <%d", CUT), "adj:"),
                       sel("METABRIC", sprintf("stage I-II, age <%d", CUT), "adj:"),
                       sel("SCAN-B", sprintf("stage I-IIB, age <=%d", CUT), "adj:", "DRFi")))
  CUT_POOLS <- c(CUT_POOLS,
    list(pool_rows(pu, sprintf("published windows, age <%d", CUT), "unadjusted"),
         pool_rows(pa, sprintf("published windows, age <%d", CUT), "adjusted (age + stage)")))
}
POOLS <- rbindlist(c(list(
  pool_rows(PW_UN, "published windows, young", "unadjusted"),
  pool_rows(PW_AD, "published windows, young", "adjusted (age + stage)"),
  pool_rows(AS_UN, "all stages, young", "unadjusted"),
  pool_rows(AS_AD, "all stages, young", "adjusted (age + stage)")),
  CUT_POOLS), use.names = TRUE)
FINAL <- rbindlist(list(OUT, POOLS), use.names = TRUE)
fwrite(FINAL, "output/tables/F84_young_external_sia.tsv", sep = "\t")

fmt <- function(h, l, u) if (!is.finite(h)) "            --" else sprintf("%.2f (%.2f-%.2f)", h, l, u)
pf <- function(v) if (!is.finite(v)) "   --" else sprintf("%.3f", v)
cat("\n================ SIA per SD, YOUNG stratum: external cohorts + BCY + pooled ================\n")
cat(sprintf("%-28s %-24s %-6s %-38s %5s %4s  %-16s %-7s %s\n",
            "cohort", "population", "endpt", "model", "n", "ev", "HR (95% CI)", "p", "note"))
for (i in seq_len(nrow(FINAL)))
  cat(sprintf("%-28s %-24s %-6s %-38s %5d %4d  %-16s %-7s %s\n",
      FINAL$cohort[i], FINAL$population[i], FINAL$endpoint[i], FINAL$model[i],
      FINAL$n[i], FINAL$events[i], fmt(FINAL$HR[i], FINAL$lo[i], FINAL$hi[i]),
      pf(FINAL$p[i]), FINAL$note[i]))
cat("\n  [written] output/tables/F84_young_external_sia.tsv\n")
})

# ---- step_F88_uniform_check_fig3c.R: uniform check of Figure 3C ----------------------------------
local({
# Refit of the four whole-cohort SIA rows of Figure 3C with age + stage only, on the same patients as their published rows
# (complete cases of the published covariate sets, so the comparison isolates the covariates). Published rows are refit and
# asserted against F53_three_cohort_forest.tsv first. Figure 3C itself is not changed.
# Cohort builds mirror F83/F53. SCAN-B stage is the pT/node reconstruction within its I-IIB window (levels I / IIA / IIB).
# Feeds Supplementary Table 3 (prespecified vs uniform).
# Writes output/tables/F88_uniform_check_fig3c.tsv.
suppressWarnings(suppressMessages({ library(survival); library(data.table); library(foreign) }))
options(warn = 1, width = 200)
z <- function(x) { x <- as.numeric(x); o <- is.finite(x); (x - mean(x[o])) / sd(x[o]) }

FG <- fread("output/tables/F53_three_cohort_forest.tsv")
want <- function(coh) FG[cohort == coh & var == "SIA" &
                         !(cohort == "SCAN-B" & endpoint == "RFi"), ][1]

ROWS <- list()
fit2 <- function(D, rhs_pub, rhs_uni, cohort, endpoint, pop, ref_hr) {
  for (spec in list(c("published", rhs_pub), c("uniform (age + stage)", rhs_uni))) {
    m <- coxph(as.formula(paste0("Surv(time, ev) ~ siaz", spec[2])), data = D)
    ci <- summary(m)$conf.int; co <- summary(m)$coefficients
    if (spec[1] == "published")
      stopifnot(abs(ci["siaz", 1] - ref_hr) < 0.005)
    ROWS[[length(ROWS) + 1]] <<- data.table(cohort, model = spec[1], endpoint, pop,
      n = nrow(D), ev = sum(D$ev), HR = ci["siaz",1], lo = ci["siaz",3], hi = ci["siaz",4],
      p = co["siaz",5])
    cat(sprintf("  %-9s %-24s %.3f (%.3f-%.3f) p=%.4f\n", cohort, spec[1],
                ci["siaz",1], ci["siaz",3], ci["siaz",4], co["siaz",5]))
  }
}

## ---- BCY: early luminal, DDFS, n=371 --------------------------------------------------------
bd <- suppressWarnings(read.spss("data/bcy_mif/BCY_workingr_832_updated_211024.sav",
        use.value.labels=TRUE, to.data.frame=TRUE, max.value.labels=Inf, trim.factor.names=TRUE))
bd <- bcy_apply_endpoint_fix(bd)  # DDFS is censored at death for the 27 other-cause deaths before the 2012 review
B <- data.table(time=as.numeric(bd$DDFStime2021),
                ev=as.integer(as.character(bd$DDFScens2021)=="Distant recurrence"),
                SIA=as.numeric(bd$SIA), sub=as.character(bd$Subtype_BCY21),
                st=factor(as.character(bd$Stage_TNM_44)),
                age=factor(ifelse(grepl("^<", as.character(bd$Age_cat_2)), "<40", ">=40"),
                           levels=c(">=40","<40")),
                El=factor(as.character(bd$Elston_final_NE)),
                Sy=factor(as.character(bd$Syst_treat_NE)),
                Dm=factor(as.character(bd$diadtm_final)))
# z-scoring order as in F53 brow(): SIA is standardised on the whole cohort (all 832), and only then is the early-luminal
# complete-case subset taken
B[, siaz := z(SIA)]
B <- B[sub %in% c("Lum A","Lum B") & as.character(st) %in% c("Stage I","Stage IIa")]
B <- B[complete.cases(B[, .(siaz, time, ev, age, El, st, Sy, Dm)])][time > 0]
B[, `:=`(st = droplevels(st), El = droplevels(El),
         Sy = droplevels(Sy), Dm = droplevels(Dm))]
stopifnot(nrow(B) == 371L, sum(B$ev) == 70L)
fit2(B, " + age + El + st + Sy + Dm", " + age + st", "BCY (mIF)", "DDFS", "stage I-IIa",
     want("BCY (mIF)")$HR)

## ---- TCGA -----------------------------------------------------------------------------------
tpm  <- readRDS("data/tcga_brca/TCGA_BRCA_TPM_symbols.rds")
clin <- readRDS("data/tcga_brca/TCGA_BRCA_clin.rds")
cdr  <- read.delim("data/tcga_brca/TCGA_CDR_xena_sp.tsv", check.names = FALSE, stringsAsFactors = FALSE)
ids  <- intersect(rownames(clin), colnames(tpm))
gT   <- function(s) as.numeric(tpm[s, ids])
lum  <- grepl("LumA|LumB", clin[ids, "paper_BRCA_Subtype_PAM50"])
erbb2 <- log2(gT("ERBB2") + 1)
keep <- lum & (erbb2 < quantile(erbb2[lum], ERBB2_CENTILE, na.rm = TRUE))
ck <- match(substr(ids, 1, 12), cdr[["_PATIENT"]])
TT <- data.table(bar = substr(ids, 1, 12), sid = ids, CD8A = gT("CD8A"),
                 C1Q = rowMeans(cbind(gT("C1QA"), gT("C1QB"), gT("C1QC")), na.rm = TRUE),
                 age = as.numeric(clin[ids, "age_at_index"]),
                 stage = as.character(clin[ids, TCGA_STAGE_COL]),
                 time = as.numeric(cdr$PFI.time[ck])/365.25, ev = as.integer(cdr$PFI[ck]))[keep]
TT[, SIA := CD8A / (CD8A + C1Q)]
TT <- tcga_dedup(TT[is.finite(SIA)])
TT[, stg2 := factor(sub("^Stage_", "", stage), levels = c("I","II","III","IV"))]
TT <- TT[!is.na(stg2)][is.finite(time) & time > 0 & !is.na(ev) & is.finite(age)]
TT[, siaz := z(SIA)]
stopifnot(nrow(TT) == 634L, sum(TT$ev) == 75L)
fit2(TT, " + age + stg2", " + age + stg2", "TCGA", "PFI", "all stages", want("TCGA")$HR)

## ---- METABRIC -------------------------------------------------------------------------------
mc  <- fread("data/metabric/brca_metabric_clinical_data-2.tsv", sep="\t", na.strings=c("NA",""))
mex <- fread("data/metabric/metabric_mrna_selected_genes.tsv", sep="\t", na.strings=c("NA",""))
icx <- grep("Patient ID", names(mc), value=TRUE)[1]; pcx <- grep("Pam50", names(mc), value=TRUE)[1]
gc2 <- names(mex)[1]; sy2 <- mex[[gc2]]; sm2 <- setdiff(names(mex), gc2)
mm2 <- match(sm2, mc[[icx]])
ge2 <- function(g){ i<-which(sy2==g); 2^as.numeric(unlist(mex[i[1], ..sm2])) }
epM <- metabric_endpoint(mc, mm2)
M <- data.table(
  lum = grepl("LumA|LumB", mc[[pcx]][mm2]),
  her2neg = mc[["HER2 Status"]][mm2] %in% HER2NEG_METABRIC_VALUE,
  early = as.character(mc[["Tumor Stage"]][mm2]) %in% c("1","2"),
  CD8A = ge2("CD8A"), C1Q = rowMeans(cbind(ge2("C1QA"),ge2("C1QB"),ge2("C1QC")), na.rm=TRUE),
  age = as.numeric(mc[["Age at Diagnosis"]][mm2]),
  grade = as.numeric(mc[["Neoplasm Histologic Grade"]][mm2]),
  stage = as.numeric(mc[["Tumor Stage"]][mm2]),
  time = epM$time, ev = epM$ev)[lum & her2neg & early]
M[, SIA := CD8A/(CD8A+C1Q)]
# z-scoring order as in F53: after the cohort filters, before the covariate complete cases
M <- M[is.finite(SIA) & is.finite(time) & time > 0 & !is.na(ev)]
M[, siaz := z(SIA)]
M <- M[complete.cases(M[, .(siaz, time, ev, age, grade, stage)])]
fit2(M, " + age + grade + stage", " + age + factor(stage)", "METABRIC", "RFS", "stage I-II",
     want("METABRIC")$HR)

## ---- SCAN-B ---------------------------------------------------------------------------------
sbc <- fread(SCANB_CLINICAL, sep="\t", na.strings=c("NA",""))
sbe <- fread(SCANB_EXPR, sep="\t", na.strings=c("NA",""))
sgc <- names(sbe)[1]; sgs <- sbe[[sgc]]; ssm <- setdiff(names(sbe), sgc)
geS <- function(g){ i<-which(sgs==g); as.numeric(unlist(sbe[i[1], ..ssm])) }
sbc[, assay := trimws(as.character(get(SCANB_ASSAY_COL)))]
smm <- match(ssm, sbc[["assay"]])
ep <- scanb_endpoint(sbc, smm, which = SCANB_ENDPOINT_KEY)
S <- data.table(assay=ssm,
  lum = sbc[[SCANB_PAM50_COL]][smm] %in% c("LumA","LumB"),
  fup = sbc[["Follow.up.cohort"]][smm] %in% TRUE,
  pat = sbc[["Patient"]][smm], grp = as.character(sbc[["ClinGroup"]][smm]),
  CD8A = geS("CD8A"), C1Q = rowMeans(cbind(geS("C1QA"),geS("C1QB"),geS("C1QC")), na.rm=TRUE),
  age = as.numeric(sbc[["Age_5y_bin_upper"]][smm]),
  nhg = factor(as.character(sbc[["NHG"]][smm])),
  pT_raw = sbc[["pT"]][smm], ln_raw = sbc[["LN.spec"]][smm],
  # Figure 3C keeps three pT levels (the T1/T2+ collapse is F83's, for the stratified models only), so the published refit
  # uses three levels too
  ptc = factor(fifelse(sbc[["pT"]][smm] %in% c("T1mi","T1a","T1b","T1c"), "T1",
               fifelse(sbc[["pT"]][smm] == "T2", "T2", "T3-4")), levels=c("T1","T2","T3-4")),
  nodes = factor(fifelse(sbc[["LN.spec"]][smm] %in% c("N0","SubMicroMet"), "N0",
          fifelse(sbc[["LN.spec"]][smm] == "1to3", "N1", "N2-3")), levels=c("N0","N1","N2-3")),
  yearc = factor(fifelse(sbc[["ReferenceYear"]][smm] <= 2012, "2010-12",
          fifelse(sbc[["ReferenceYear"]][smm] <= 2015, "2013-15", "2016-18"))),
  treat = factor(fifelse(is.na(sbc[["TreatGroup"]][smm]), NA_character_,
          fifelse(as.character(sbc[["TreatGroup"]][smm]) == "Endo", "endocrine only",
                  "chemotherapy-containing"))),
  time = ep$time, ev = ep$ev)
S <- S[fup == TRUE & lum == TRUE & grepl("^ERpHER2n", grp)]
setorder(S, pat, assay); S <- S[!duplicated(pat)]
S <- S[scanb_stage_I_IIB(pT_raw, ln_raw)]
S[, SIA := CD8A/(CD8A+C1Q)]
S <- S[is.finite(time)&time>0&!is.na(ev)&is.finite(SIA)&is.finite(age)]
for (v in c("nhg","ptc","nodes","yearc","treat")) S <- S[!is.na(S[[v]])]
S[, `:=`(nhg=droplevels(nhg), ptc=droplevels(ptc), nodes=droplevels(nodes))]
S[, siaz := z(SIA)]
S[, t1 := pT_raw %in% c("T1mi","T1a","T1b","T1c")]
S[, n0 := ln_raw %in% c("N0","SubMicroMet")]
S[, stg3 := factor(fifelse(t1 & n0, "I",
             fifelse((!t1 & n0 & pT_raw == "T2") | (t1 & !n0), "IIA", "IIB")),
             levels = c("I","IIA","IIB"))]
stopifnot(nrow(S) == 2568L, sum(S$ev) == 101L)
fit2(S, " + age + nhg + ptc + nodes + yearc + treat", " + age + stg3",
     "SCAN-B", "DRFi", "stage I-II", want("SCAN-B")$HR)

## ---- SCAN-B, uniform model on the expanded population --------------------------------------
# The uniform model on every stage I-IIB patient it can use: complete on SIA, age and pT/nodes (needed for the window
# itself), with grade, period and treatment missingness no longer excluding anyone. The rows above hold the population
# fixed, to isolate the covariates.
SX <- data.table(assay=ssm,
  lum = sbc[[SCANB_PAM50_COL]][smm] %in% c("LumA","LumB"),
  fup = sbc[["Follow.up.cohort"]][smm] %in% TRUE,
  pat = sbc[["Patient"]][smm], grp = as.character(sbc[["ClinGroup"]][smm]),
  CD8A = geS("CD8A"), C1Q = rowMeans(cbind(geS("C1QA"),geS("C1QB"),geS("C1QC")), na.rm=TRUE),
  age = as.numeric(sbc[["Age_5y_bin_upper"]][smm]),
  pT_raw = sbc[["pT"]][smm], ln_raw = sbc[["LN.spec"]][smm],
  time = ep$time, ev = ep$ev)
SX <- SX[fup == TRUE & lum == TRUE & grepl("^ERpHER2n", grp)]
setorder(SX, pat, assay); SX <- SX[!duplicated(pat)]
SX <- SX[scanb_stage_I_IIB(pT_raw, ln_raw)]
SX[, SIA := CD8A/(CD8A+C1Q)]
SX <- SX[is.finite(time)&time>0&!is.na(ev)&is.finite(SIA)&is.finite(age)]
SX[, siaz := z(SIA)]
SX[, t1 := pT_raw %in% c("T1mi","T1a","T1b","T1c")]
SX[, n0 := ln_raw %in% c("N0","SubMicroMet")]
SX[, stg3 := factor(fifelse(t1 & n0, "I",
              fifelse((!t1 & n0 & pT_raw == "T2") | (t1 & !n0), "IIA", "IIB")),
              levels = c("I","IIA","IIB"))]
mX <- coxph(Surv(time, ev) ~ siaz + age + stg3, data = SX)
ciX <- summary(mX)$conf.int; coX <- summary(mX)$coefficients
ROWS[[length(ROWS) + 1]] <- data.table(cohort = "SCAN-B", model = "uniform, expanded population",
  endpoint = "DRFi", pop = "stage I-II", n = nrow(SX), ev = sum(SX$ev),
  HR = ciX["siaz",1], lo = ciX["siaz",3], hi = ciX["siaz",4], p = coX["siaz",5])
cat(sprintf("  SCAN-B    uniform, expanded (n=%d, %d ev)  %.3f (%.3f-%.3f) p=%.4f\n",
            nrow(SX), sum(SX$ev), ciX["siaz",1], ciX["siaz",3], ciX["siaz",4], coX["siaz",5]))

OUT <- rbindlist(ROWS)
fwrite(OUT, "output/tables/F88_uniform_check_fig3c.tsv", sep = "\t")
cat("\nwrote output/tables/F88_uniform_check_fig3c.tsv\n")
})
