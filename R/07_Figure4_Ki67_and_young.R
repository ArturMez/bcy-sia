# =====================================================================================
# 07_Figure4_Ki67_and_young.R: Figure 4: SIA and proliferation (Ki67), the young Ki67-high
# group, the Ki67 threshold sensitivity table, and the figure itself.
#
# Published items: Figure 4 (A-D) -> output/figures/Figure_4.pdf, Supplementary Table 10 (Ki67 thresholds
# of 14%, 20% and 30%) -> output/tables/F111_ki67_threshold_sensitivity.tsv. The Ki67 numbers in the text (81% vs 54%, n = 116 / 36
# events, 20% and 30% cut-offs) -> output/tables/F61_*.tsv, F73_*.tsv.
#
# Run from the repository root:  Rscript R/07_Figure4_Ki67_and_young.R
#
# Inputs (under data/): bcy_mif/BCY_workingr_832_updated_211024.sav and
#   bcy_mif/BCY_endpoint_time_patch.tsv, tcga_brca/ (TPM, clinical, CDR), metabric/ (clinical,
#   selected genes, proliferation genes), scanb/ (clinical and expression tables read by
#   external_cohorts()). From earlier scripts (output/tables/): F89_three_cohort_forest.tsv,
#   F53_metabric_cd8_m2_sia.tsv, F89_sia_within_proliferation.tsv, F89_pooled.tsv (written by
#   R/05).
# Outputs: output/tables/F61_ki67_by_age.tsv, F61_orthogonality.tsv, F61_sia_vs_ki67.tsv,
#   F73_ki67_arms.tsv, F73_ki67_high_young_sia_tertiles.tsv, F111_ki67_threshold_sensitivity.tsv,
#   output/figures/F4_clinical_relevance.pdf (+ panels) and output/figures/Figure_4.pdf.
#
# Original scripts merged, in order: step_F61_sia_vs_proliferation.R,
#   step_F73_ki67_high_young_sia_tertiles.R, step_F111_ki67_threshold_sensitivity.R,
#   step_F4_build_figure4.R. Each section is the original code (setwd() and the sourcing of the
#   libraries now in R/00_functions.R removed, paths made relative to the repository root).
# Figure sections stop before drawing if this R build rounds letter positions (see README, Software environment).
# =====================================================================================

source("R/00_functions.R")

# ---- step_F61_sia_vs_proliferation.R: SIA vs proliferation (Ki67) by age -------------------------------
local({
# Compares SIA with Ki67 within age groups (<40 and >=40), stage I-IIa Luminal A and B disease, DDFS (Figure 4A, 4B, and 4D for BCY).
# Rule fixed before the analysis: in women <40, SIA adds information to Ki67 only if adding SIA improves fit (likelihood-ratio
# p < 0.05) and adding Ki67 changes the SIA log hazard ratio by less than 25%. Ki67's own prognostic value is reported either way.
# Ki67 is ordered-categorical in this cohort (nine bands, Ki67_QUANEW_1_NE), so it is used as the band index, z-scored (HR per SD),
# and dichotomised at >14%. Ki67 enters the definition of Luminal A and B, so models do not adjust for subtype.
# External support (TCGA, METABRIC, SCAN-B, PAM50 proliferation score) is across all ages and shows that the two axes are distinct.
suppressWarnings(suppressMessages({ library(foreign); library(survival); library(data.table) }))
options(warn = 1, width = 205)
z <- function(x) { x <- as.numeric(x); o <- is.finite(x); (x - mean(x[o]))/sd(x[o]) }
LRT <- function(a, b) anova(a, b)$`Pr(>|Chi|)`[2]
MINEV <- 12

d <- suppressWarnings(read.spss("data/bcy_mif/BCY_workingr_832_updated_211024.sav",
      use.value.labels = TRUE, to.data.frame = TRUE, max.value.labels = Inf, trim.factor.names = TRUE))
d <- bcy_apply_endpoint_fix(d)  # DDFS censored at death for the 27 other-cause deaths before the 2012 review
KI_LEVELS <- c("0-1%","2-10%","11-14%","15-20%","21-30%","31-40%","41-50%","51-75%",">75%")
kiraw <- as.character(d$Ki67_QUANEW_1_NE)
D <- data.table(
  sia  = as.numeric(d$SIA),
  ki   = match(kiraw, KI_LEVELS),                    # 1..9 band index
  kihi = as.integer(match(kiraw, KI_LEVELS) >= 4),   # >14%, the conventional clinical cut
  time = as.numeric(d$DDFStime2021),
  ev   = as.integer(as.character(d$DDFScens2021) == "Distant recurrence"),
  age2 = factor(ifelse(grepl("^<", as.character(d$Age_cat_2)), "<40", ">=40"), levels = c(">=40","<40")),
  El = factor(as.character(d$Elston_final_NE)), St = factor(as.character(d$Stage_TNM_44)),
  Sy = factor(as.character(d$Syst_treat_NE)),   Dm = factor(as.character(d$diadtm_final)),
  sub = as.character(d$Subtype_BCY21))
D[, siaz := z(sia)]                                  # standardise on the full cohort, as F53 does
D <- D[sub %in% c("Lum A","Lum B") & St %in% c("Stage I","Stage IIa")]
D <- D[complete.cases(D[, .(siaz, ki, time, ev, age2, El, St, Sy, Dm)])]
D[, St := droplevels(St)][, kiz := z(ki)]
cat(sprintf("BCY early luminal A+B with Ki67: n = %d, %d DDFS events\n", nrow(D), sum(D$ev)))

# ---- anchor -------------------------------------------------------------------------------
FG <- fread("output/tables/F89_three_cohort_forest.tsv")   # uniform regime source
.a <- summary(coxph(Surv(time, ev) ~ siaz + age2 + El + St + Sy + Dm,
                    data = D))$coefficients["siaz", 1]
cat(sprintf("SIA HR in this subset %.4f (published Figure 3C %.4f on n = 371)\n\n",
            exp(.a), FG[cohort == "BCY (mIF)" & var == "SIA", HR]))

# =====================================================================================
# 1. Does proliferation separate young patients at all?
# =====================================================================================
cat("=== 1. Ki67 distribution by age ===\n")
tab <- D[, .(n = .N, `Ki67 >14% (%)` = round(100*mean(kihi), 1),
             `median band` = KI_LEVELS[as.integer(median(ki))]), by = age2]
print(tab, row.names = FALSE)
cat(sprintf("  chi-square p = %.3g\n", chisq.test(table(D$age2, D$kihi))$p.value))

# =====================================================================================
# 2. Head to head within each age stratum
# =====================================================================================
cat("\n=== 2. SIA versus Ki67, within age strata (adjusted for grade, stage, treatment, year) ===\n")
CLIN <- "El + St + Sy + Dm"
one <- function(dat, lab) {
  if (sum(dat$ev) < MINEV) return(NULL)
  f <- function(rhs) coxph(as.formula(paste0("Surv(time,ev)~", rhs, "+", CLIN)), data = dat)
  m_k <- f("kiz"); m_s <- f("siaz"); m_b <- f("siaz + kiz")
  sk <- summary(m_k)$coefficients; ss <- summary(m_s)$coefficients
  sb <- summary(m_b)$coefficients
  # Confidence limits are stored with the estimates, so that Figure 4B can draw intervals.
  data.table(stratum = lab, n = nrow(dat), ev = sum(dat$ev),
             HR_Ki67 = exp(sk["kiz",1]),
             lo_Ki67 = exp(sk["kiz",1] - 1.96*sk["kiz",3]),
             hi_Ki67 = exp(sk["kiz",1] + 1.96*sk["kiz",3]), p_Ki67 = sk["kiz",5],
             HR_SIA = exp(ss["siaz",1]),
             lo_SIA = exp(ss["siaz",1] - 1.96*ss["siaz",3]),
             hi_SIA = exp(ss["siaz",1] + 1.96*ss["siaz",3]), p_SIA = ss["siaz",5],
             HR_SIA_adjKi67 = exp(sb["siaz",1]),
             attenuation = 100*(1 - sb["siaz",1]/ss["siaz",1]),
             sia_adds = LRT(m_k, m_b), ki_adds = LRT(m_s, m_b))
}
R <- rbindlist(list(one(D[age2 == "<40"], "age <40"),
                    one(D[age2 == ">=40"], "age >=40"),
                    one(D, "all ages")), use.names = TRUE)
print(R[, .(stratum, n, ev,
            Ki67 = sprintf("%.2f (%.2f-%.2f) p=%.3g", HR_Ki67, lo_Ki67, hi_Ki67, p_Ki67),
            SIA  = sprintf("%.2f (%.2f-%.2f) p=%.3g", HR_SIA, lo_SIA, hi_SIA, p_SIA),
            `SIA | Ki67` = round(HR_SIA_adjKi67, 2),
            `attenuation %` = round(attenuation),
            `SIA adds` = signif(sia_adds, 2), `Ki67 adds` = signif(ki_adds, 2))],
      row.names = FALSE)

# Formal test of the subgroup difference: two within-stratum p values do not license a claim of different effect by
# age, so the interaction test is reported whichever way it comes out.
i_k <- LRT(coxph(Surv(time,ev) ~ kiz + age2 + El + St + Sy + Dm, data = D),
           coxph(Surv(time,ev) ~ kiz * age2 + El + St + Sy + Dm, data = D))
i_s <- LRT(coxph(Surv(time,ev) ~ siaz + age2 + El + St + Sy + Dm, data = D),
           coxph(Surv(time,ev) ~ siaz * age2 + El + St + Sy + Dm, data = D))
cat(sprintf("\n  Ki67-by-age interaction p = %.3f   SIA-by-age interaction p = %.3f\n", i_k, i_s))
cat("  -> a small interaction p for Ki67 licenses the age-specific claim. A large one means the\n")
cat("     within-stratum difference is not established and must be worded as such.\n")

Y <- R[stratum == "age <40"]
verdict <- if (Y$sia_adds < 0.05 && abs(Y$attenuation) < 25) "Claim supported" else "Claim not supported"
cat(sprintf("\n=== Verdict in young patients, against the rule fixed in the header ===\n"))
cat(sprintf("  (i)  SIA adds over Ki67   : p = %.4g  -> %s\n", Y$sia_adds,
            ifelse(Y$sia_adds < 0.05, "PASS", "fail")))
cat(sprintf("  (ii) SIA attenuated by    : %.0f%%     -> %s\n", Y$attenuation,
            ifelse(abs(Y$attenuation) < 25, "PASS", "fail")))
cat(sprintf("  %s\n", verdict))

# =====================================================================================
# 3. External support: TCGA, PAM50 proliferation score
# =====================================================================================
cat("\n=== 3. TCGA: SIA versus the PAM50 proliferation score (all ages) ===\n")
PROLIF <- c("BIRC5","CCNB1","CDC20","NUF2","CEP55","NDC80","MKI67","PTTG1","RRM2","TYMS","UBE2C")
tpm  <- readRDS("data/tcga_brca/TCGA_BRCA_TPM_symbols.rds")
clin <- readRDS("data/tcga_brca/TCGA_BRCA_clin.rds")
cdr  <- read.delim("data/tcga_brca/TCGA_CDR_xena_sp.tsv", check.names = FALSE, stringsAsFactors = FALSE)
ids  <- intersect(rownames(clin), colnames(tpm))
gT   <- function(s) as.numeric(tpm[s, ids])
lum  <- grepl("LumA|LumB", clin[ids, "paper_BRCA_Subtype_PAM50"])
erbb2 <- log2(gT("ERBB2") + 1)
keep <- lum & (erbb2 < quantile(erbb2[lum], ERBB2_CENTILE, na.rm = TRUE))
ck <- match(substr(ids, 1, 12), cdr[["_PATIENT"]])
stopifnot(all(PROLIF %in% rownames(tpm)))
PS <- rowMeans(scale(t(log2(tpm[PROLIF, ids] + 1))))       # PAM50 proliferation score
# Same corrections as Figure 3C, taken from lib_external_cohorts.R so the two panels agree: one row per patient, and stage
# as a covariate from paper_pathologic_stage (the ajcc column has 8% missing values, carrying half the events).
TT <- data.table(bar = substr(ids, 1, 12), sid = ids,
                 CD8A = gT("CD8A"),
                 C1Q = rowMeans(cbind(gT("C1QA"), gT("C1QB"), gT("C1QC")), na.rm = TRUE),
                 prol = PS, age = as.numeric(clin[ids, "age_at_index"]),
                 stage = as.character(clin[ids, TCGA_STAGE_COL]),
                 time = as.numeric(cdr$PFI.time[ck])/365.25,
                 ev = as.integer(cdr$PFI[ck]))[keep]
TT[, SIA := CD8A / (CD8A + C1Q)]
TT <- TT[is.finite(time) & time > 0 & !is.na(ev) & is.finite(SIA) & is.finite(age) & is.finite(prol)]
TT <- tcga_dedup(TT)
TT[, stg2 := factor(sub("^Stage_", "", stage), levels = c("I", "II", "III", "IV"))]
TT <- TT[!is.na(stg2)]
TT[, `:=`(siaz = z(SIA), prz = z(prol))]
cat(sprintf("TCGA luminal ERBB2-low: n = %d, %d PFI events (%d aged <40)\n",
            nrow(TT), sum(TT$ev), sum(TT$age < 40)))
cat(sprintf("correlation between SIA and the proliferation score: rho = %.3f\n",
            cor(TT$siaz, TT$prz, method = "spearman")))
ft <- function(rhs) coxph(as.formula(paste0("Surv(time,ev)~", rhs, "+age+stg2")), data = TT)
tp <- ft("prz"); ts <- ft("siaz"); tb <- ft("siaz + prz")
sp <- summary(tp)$coefficients; ss <- summary(ts)$coefficients
cat(sprintf("  proliferation score : HR %.2f (p = %.3g)\n", exp(sp["prz",1]), sp["prz",5]))
cat(sprintf("  SIA                 : HR %.2f (p = %.3g)\n", exp(ss["siaz",1]), ss["siaz",5]))
cat(sprintf("  SIA adds over proliferation : p = %.3g\n", LRT(tp, tb)))
cat(sprintf("  proliferation adds over SIA : p = %.3g\n", LRT(ts, tb)))
cat("  Note: for all ages, TCGA has too few luminal patients under 40 to stratify\n")
ORTH <- data.table(cohort="TCGA", endpoint="PFI", n=nrow(TT), ev=sum(TT$ev),
  rho=cor(TT$siaz, TT$prz, method="spearman"),
  HR_prol=exp(sp["prz",1]), lo_prol=exp(sp["prz",1]-1.96*sp["prz",3]), hi_prol=exp(sp["prz",1]+1.96*sp["prz",3]), p_prol=sp["prz",5],
  HR_sia=exp(ss["siaz",1]),  lo_sia=exp(ss["siaz",1]-1.96*ss["siaz",3]), hi_sia=exp(ss["siaz",1]+1.96*ss["siaz",3]), p_sia=ss["siaz",5],
  HR_sia_joint=exp(summary(tb)$coefficients["siaz",1]),
  sia_adds=LRT(tp,tb), prol_adds=LRT(ts,tb))


# =====================================================================================
# 4. METABRIC: SIA versus the PAM50 proliferation score
# Proliferation genes were pulled from the cBioPortal REST API onto the same Illumina HT-12 v3 profile as the immune panel,
# so both arms share a scale. METABRIC has 194 cancer-specific deaths against TCGA's 81, so this is the better-powered
# test, but it has only 23 luminal patients under 40 and cannot address the young-patient question.
# =====================================================================================
PROLF <- "data/metabric/metabric_mrna_proliferation.tsv"
if (file.exists(PROLF)) {
  cat("\n=== 4. METABRIC: SIA versus the PAM50 proliferation score (all ages) ===\n")
  MP <- fread(PROLF)
  mk <- fread("output/tables/F53_metabric_cd8_m2_sia.tsv")
  # the stored F53 table has no sample id, so METABRIC is rebuilt here from source and the
  # all-patient SIA estimate is asserted against Figure 3C before anything is reported
  mc  <- fread("data/metabric/brca_metabric_clinical_data-2.tsv", sep="\t", na.strings=c("NA",""))
  mex <- fread("data/metabric/metabric_mrna_selected_genes.tsv", sep="\t", na.strings=c("NA",""))
  icx <- grep("Patient ID", names(mc), value=TRUE)[1]; pcx <- grep("Pam50", names(mc), value=TRUE)[1]
  gc2 <- names(mex)[1]; sy2 <- mex[[gc2]]; sm2 <- setdiff(names(mex), gc2); mm2 <- match(sm2, mc[[icx]])
  ge2 <- function(g){ i<-which(sy2==g); 2^as.numeric(unlist(mex[i[1], ..sm2])) }
  vit <- as.character(mc[["Patient\'s Vital Status"]][mm2])
  pg  <- setdiff(names(MP), "gene")
  pm  <- match(sm2, pg)                       # align the proliferation matrix to the same samples
  PZ  <- scale(t(as.matrix(MP[, ..pg])[, pm, drop = FALSE]))
  M <- data.table(
    lum=grepl("LumA|LumB", mc[[pcx]][mm2]), her2neg=mc[["HER2 Status"]][mm2] %in% HER2NEG_METABRIC_VALUE,
    early=as.character(mc[["Tumor Stage"]][mm2]) %in% c("1","2"),
    CD8A=ge2("CD8A"), CD68=ge2("CD68"), CD163=ge2("CD163"),
    C1Q=rowMeans(cbind(ge2("C1QA"),ge2("C1QB"),ge2("C1QC")),na.rm=TRUE),
    prol=rowMeans(PZ), age=as.numeric(mc[["Age at Diagnosis"]][mm2]),
    grade=as.numeric(mc[["Neoplasm Histologic Grade"]][mm2]),
    stage=as.numeric(mc[["Tumor Stage"]][mm2]),
    time=metabric_endpoint(mc, mm2)$time, ev=metabric_endpoint(mc, mm2)$ev)
  M <- M[lum & her2neg & early]
  M[, M2g := rowMeans(cbind(CD68,CD163),na.rm=TRUE)]
  M[, `:=`(SIA=CD8A/(CD8A+C1Q), SIA_dp=CD8A/(CD8A+M2g))]
  M <- M[is.finite(time)&time>0&!is.na(ev)&is.finite(SIA)&is.finite(SIA_dp)]
  M[, `:=`(siaz=z(SIA), m2gz=z(log2(M2g)), prz=z(prol))]
  # external regime: grade excludes no one and is not in the model
  MM <- M[complete.cases(M[, .(siaz,m2gz,prz,time,ev,age,stage)])]
  fm <- function(rhs) coxph(as.formula(paste0("Surv(time,ev)~",rhs,"+age+factor(stage)")), data=MM)
  chk <- summary(coxph(Surv(time,ev)~siaz+age+factor(stage),
           data=M[complete.cases(M[,.(siaz,m2gz,time,ev,age,stage)])]))$coefficients["siaz",1]
  stopifnot(abs(exp(chk) - FG[cohort=="METABRIC" & var=="SIA", HR]) < 0.005)
  cat(sprintf("anchor OK: METABRIC all-patient SIA HR %.4f reproduces Figure 3C\n", exp(chk)))
  cat(sprintf("n = %d, %d relapse events (%d aged <40)\n", nrow(MM), sum(MM$ev), sum(MM$age<40)))
  cat(sprintf("correlation between SIA and the proliferation score: rho = %.3f\n",
              cor(MM$siaz, MM$prz, method="spearman")))
  mp_ <- fm("prz"); ms_ <- fm("siaz"); mb_ <- fm("siaz + prz")
  sp_ <- summary(mp_)$coefficients; ss_ <- summary(ms_)$coefficients
  cat(sprintf("  proliferation score : HR %.2f (p = %.3g)\n", exp(sp_["prz",1]), sp_["prz",5]))
  cat(sprintf("  SIA                 : HR %.2f (p = %.3g)\n", exp(ss_["siaz",1]), ss_["siaz",5]))
  cat(sprintf("  SIA adds over proliferation : p = %.3g\n", LRT(mp_, mb_)))
  cat(sprintf("  proliferation adds over SIA : p = %.3g\n", LRT(ms_, mb_)))
  ORTH <- rbind(ORTH, data.table(cohort="METABRIC", endpoint=METABRIC_ENDPOINT, n=nrow(MM), ev=sum(MM$ev),
    rho=cor(MM$siaz, MM$prz, method="spearman"),
    HR_prol=exp(sp_["prz",1]), lo_prol=exp(sp_["prz",1]-1.96*sp_["prz",3]), hi_prol=exp(sp_["prz",1]+1.96*sp_["prz",3]), p_prol=sp_["prz",5],
    HR_sia=exp(ss_["siaz",1]),  lo_sia=exp(ss_["siaz",1]-1.96*ss_["siaz",3]), hi_sia=exp(ss_["siaz",1]+1.96*ss_["siaz",3]), p_sia=ss_["siaz",5],
    HR_sia_joint=exp(summary(mb_)$coefficients["siaz",1]),
    sia_adds=LRT(mp_, mb_), prol_adds=LRT(ms_, mb_)))
} else cat("\n(METABRIC proliferation file not present, run python/01_download_external_data.py first)\n")

# External models are age + stage, on populations complete for what the model uses. BCY keeps its clinical model.
# See lib_external_cohorts.R and step_F89.
# =====================================================================================
# 5. SCAN-B: SIA versus the PAM50 proliferation score
# Population: PAM50 luminal and clinically ER+/HER2-negative, on the Mendeley release, endpoint DRFi, all defined once
# in lib_external_cohorts.R.
# =====================================================================================
SPROLF <- SCANB_EXPR
if (file.exists(SPROLF)) {
  cat("\n=== 5. SCAN-B: SIA versus the PAM50 proliferation score (all ages) ===\n")
  sbc <- fread(SCANB_CLINICAL, sep="\t", na.strings=c("NA",""))
  sbc[, assay := trimws(as.character(get(SCANB_ASSAY_COL)))]
  sbe <- fread(SCANB_EXPR, sep="\t", na.strings=c("NA",""))
  sgs <- sbe[[1]]; ssm <- setdiff(names(sbe), names(sbe)[1])
  geS <- function(g){ i<-which(sgs==g); as.numeric(unlist(sbe[i[1], ..ssm])) }
  PROLG <- c("BIRC5","CCNB1","CDC20","NUF2","CEP55","NDC80","MKI67","PTTG1","RRM2","TYMS","UBE2C")
  stopifnot("proliferation genes missing from the SCAN-B extract" = all(PROLG %in% sgs))
  SPZ <- scale(do.call(cbind, lapply(PROLG, function(g) log2(geS(g) + 1))))
  smm <- match(ssm, sbc[["assay"]])
  ep <- scanb_endpoint(sbc, smm, which = SCANB_ENDPOINT_KEY)
  S <- data.table(assay=ssm,
    lum = sbc[[SCANB_PAM50_COL]][smm] %in% c("LumA","LumB"),
    fup = sbc[["Follow.up.cohort"]][smm] %in% TRUE,
    pat = sbc[["Patient"]][smm],
    grp=as.character(sbc[["ClinGroup"]][smm]),
    CD8A=geS("CD8A"), C1Q=rowMeans(cbind(geS("C1QA"),geS("C1QB"),geS("C1QC")),na.rm=TRUE),
    prol=rowMeans(SPZ), age=as.numeric(sbc[["Age_5y_bin_upper"]][smm]),
    nhg=factor(as.character(sbc[["NHG"]][smm])),
    pT_raw=sbc[["pT"]][smm], ln_raw=sbc[["LN.spec"]][smm],
    # the same covariate set as Figure 3C, so that both panels have the same n for SCAN-B
    ptc=factor(fifelse(sbc[["pT"]][smm] %in% c("T1mi","T1a","T1b","T1c"), "T1",
               fifelse(sbc[["pT"]][smm] == "T2", "T2", "T3-4")), levels=c("T1","T2","T3-4")),
    nodes=factor(fifelse(sbc[["LN.spec"]][smm] %in% c("N0","SubMicroMet"), "N0",
                 fifelse(sbc[["LN.spec"]][smm] == "1to3", "N1", "N2-3")),
                 levels=c("N0","N1","N2-3")),
    yearc=factor(fifelse(sbc[["ReferenceYear"]][smm] <= 2012, "2010-12",
                 fifelse(sbc[["ReferenceYear"]][smm] <= 2015, "2013-15", "2016-18"))),
    treat=factor(fifelse(is.na(sbc[["TreatGroup"]][smm]), NA_character_,
                 fifelse(as.character(sbc[["TreatGroup"]][smm]) == "Endo", "endocrine only",
                         "chemotherapy-containing"))),
    time=ep$time, ev=ep$ev)
  # population: PAM50 luminal and clinically ER+/HER2-negative, one assay per patient
  S <- S[fup == TRUE & lum == TRUE & grepl("^ERpHER2n", grp)]
  setorder(S, pat, assay); S <- S[!duplicated(pat)]
  # the same stage restriction as Figure 3C
  S <- S[scanb_stage_I_IIB(pT_raw, ln_raw)]
  S[, SIA := CD8A/(CD8A+C1Q)]
  S <- S[is.finite(time)&time>0&!is.na(ev)&is.finite(SIA)&is.finite(age)&is.finite(prol)]
  # grade, period and treatment exclude no one
  S[, stg3 := scanb_stage_levels(pT_raw, ln_raw)]
  S[, `:=`(siaz=z(SIA), prz=z(prol))]
  cat(sprintf("n = %d, %d %s events, median follow-up %.1f y  (age is a 5-year bin here)\n",
              nrow(S), sum(S$ev), SCANB_ENDPOINT_KEY, median(S$time)))
  cat(sprintf("correlation between SIA and the proliferation score: rho = %.3f\n",
              cor(S$siaz, S$prz, method="spearman")))
  SBADJ <- "age + stg3"     # same regime as Figure 3C
  fs <- function(rhs) coxph(as.formula(paste0("Surv(time,ev)~",rhs,"+",SBADJ)), data=S)
  sp2 <- fs("prz"); ss2 <- fs("siaz"); sb2 <- fs("siaz + prz")
  a <- summary(sp2)$coefficients; b <- summary(ss2)$coefficients
  cat(sprintf("  proliferation score : HR %.2f (p = %.3g)\n", exp(a["prz",1]), a["prz",5]))
  cat(sprintf("  SIA                 : HR %.2f (p = %.3g)\n", exp(b["siaz",1]), b["siaz",5]))
  cat(sprintf("  SIA adds over proliferation : p = %.3g\n", LRT(sp2, sb2)))
  cat(sprintf("  proliferation adds over SIA : p = %.3g\n", LRT(ss2, sb2)))
  cat(sprintf("  endpoint %s on the mature release, RFi is reported in the Supplement\n", SCANB_ENDPOINT_KEY))
  ORTH <- rbind(ORTH, data.table(cohort="SCAN-B", endpoint=SCANB_ENDPOINT_KEY, n=nrow(S), ev=sum(S$ev),
    rho=cor(S$siaz, S$prz, method="spearman"),
    HR_prol=exp(a["prz",1]), lo_prol=exp(a["prz",1]-1.96*a["prz",3]), hi_prol=exp(a["prz",1]+1.96*a["prz",3]), p_prol=a["prz",5],
    HR_sia=exp(b["siaz",1]),  lo_sia=exp(b["siaz",1]-1.96*b["siaz",3]), hi_sia=exp(b["siaz",1]+1.96*b["siaz",3]), p_sia=b["siaz",5],
    HR_sia_joint=exp(summary(sb2)$coefficients["siaz",1]),
    sia_adds=LRT(sp2, sb2), prol_adds=LRT(ss2, sb2)))
}
## =====================================================================================
## 6. BCY as the fourth row of Figure 4D.
##
## Panel D asks one question across four cohorts, on all ages: does SIA add over proliferation. BCY is a row so that D is
## not read as a replication of 4C, which is age-stratified. The external cohorts pool all ages (METABRIC has 23 luminal
## patients under 40, TCGA 44) and use an 11-gene RNA score rather than Ki67.
##
## BCY's proliferation is the 9-band Ki67 IHC score, not the PAM50 score. The panel labels it.
## Adjustment is BCY's own Figure 3C set, so the SIA estimate reproduces that row.
## =====================================================================================
cat("\n=== 6. BCY, all ages: SIA versus Ki67 (the fourth row of Figure 4D) ===\n")
BADJ <- "age2 + El + St + Sy + Dm"
fbcy <- function(rhs) coxph(as.formula(paste0("Surv(time,ev)~", rhs, "+", BADJ)), data = D)
b_p <- fbcy("kiz"); b_s <- fbcy("siaz"); b_both <- fbcy("siaz + kiz")
cp <- summary(b_p)$coefficients; cs <- summary(b_s)$coefficients
cat(sprintf("n = %d, %d events, rho(SIA, Ki67) = %.3f\n", nrow(D), sum(D$ev),
            cor(D$siaz, D$kiz, method = "spearman")))
cat(sprintf("  Ki67 : HR %.2f (p = %.3g)\n", exp(cp["kiz",1]), cp["kiz",5]))
cat(sprintf("  SIA  : HR %.2f (p = %.3g)\n", exp(cs["siaz",1]), cs["siaz",5]))
cat(sprintf("  SIA adds over Ki67 : p = %.3g   Ki67 adds over SIA : p = %.3g\n",
            LRT(b_p, b_both), LRT(b_s, b_both)))
# This panel requires a Ki67 value, which 2 of the 371 patients lack, so it sits on 369 and is not identical to
# Figure 3C's BCY row: SIA 0.6521 (n = 369) against 0.6519 (n = 371). The panel prints n = 369, and the legend says why.
.d3c <- FG[cohort == "BCY (mIF)" & var == "SIA", HR]
cat(sprintf("  vs Figure 3C's BCY row: %.4f here (n=%d) against %.4f there (n=371)\n",
            exp(cs["siaz",1]), nrow(D), .d3c))
stopifnot("BCY panel-D row has drifted from Figure 3C by more than rounding" =
          abs(exp(cs["siaz",1]) - .d3c) < 0.01)
ORTH <- rbind(data.table(cohort = "BCY (mIF)", endpoint = "DDFS", n = nrow(D), ev = sum(D$ev),
  rho = cor(D$siaz, D$kiz, method = "spearman"),
  HR_prol = exp(cp["kiz",1]), lo_prol = exp(cp["kiz",1]-1.96*cp["kiz",3]),
  hi_prol = exp(cp["kiz",1]+1.96*cp["kiz",3]), p_prol = cp["kiz",5],
  HR_sia = exp(cs["siaz",1]), lo_sia = exp(cs["siaz",1]-1.96*cs["siaz",3]),
  hi_sia = exp(cs["siaz",1]+1.96*cs["siaz",3]), p_sia = cs["siaz",5],
  HR_sia_joint = exp(summary(b_both)$coefficients["siaz",1]),
  sia_adds = LRT(b_p, b_both), prol_adds = LRT(b_s, b_both)), ORTH)

if (exists("ORTH")) { fwrite(ORTH, "output/tables/F61_orthogonality.tsv", sep="\t")
  cat("\nwrote output/tables/F61_orthogonality.tsv\n") }

fwrite(R, "output/tables/F61_sia_vs_ki67.tsv", sep = "\t")
fwrite(tab, "output/tables/F61_ki67_by_age.tsv", sep = "\t")
cat("\nwrote output/tables/F61_sia_vs_ki67.tsv and F61_ki67_by_age.tsv\n")
})

# ---- step_F73_ki67_high_young_sia_tertiles.R: young Ki67-high SIA tertiles -----------------------------
local({
# Ten-year distant recurrence by SIA tertile among young (<40) women whom Ki67 already calls high risk (band index >= 4,
# i.e. >14%), plus the Ki67 <=14% arm. Population as in step_F61: Lum A/B, stage I-IIa, complete on SIA, Ki67, endpoint
# and clinical covariates (369 patients, 144 aged <40). Feeds Figure 4C and the numbers in the text (43 / 17 / 17%).
# SIA tertiles are the cohort-wide SIA_cat groups, not re-cut within the subset. Ki67 defines Luminal A and B, so no model
# adjusts for subtype. Local variables are not named after data columns, which they would shadow.
# Writes F73_ki67_high_young_sia_tertiles.tsv and asserts the values quoted in the manuscript.
suppressWarnings(suppressMessages({ library(foreign); library(survival); library(data.table) }))
options(warn = 1, width = 200)

dd <- suppressWarnings(read.spss("data/bcy_mif/BCY_workingr_832_updated_211024.sav",
      use.value.labels = TRUE, to.data.frame = TRUE, max.value.labels = Inf,
      trim.factor.names = TRUE))
dd <- bcy_apply_endpoint_fix(dd)  # DDFS censored at death for the 27 other-cause deaths before the 2012 review

KI_LEVELS <- c("0-1%", "2-10%", "11-14%", "15-20%", "21-30%", "31-40%", "41-50%", "51-75%", ">75%")
kb <- match(as.character(dd$Ki67_QUANEW_1_NE), KI_LEVELS)

DT <- data.table(
  sia_num = as.numeric(dd$SIA),
  sia_grp = factor(trimws(as.character(dd$SIA_cat)), levels = c("Low", "Medium", "High")),
  ki_band = kb,
  ki_high = as.integer(kb >= 4),                       # >14%, the conventional clinical cut
  tt      = as.numeric(dd$DDFStime2021),
  evt     = as.integer(as.character(dd$DDFScens2021) == "Distant recurrence"),
  age_grp = factor(ifelse(grepl("^<", as.character(dd$Age_cat_2)), "<40", ">=40"),
                   levels = c(">=40", "<40")),
  gr_ = factor(as.character(dd$Elston_final_NE)), st_ = factor(as.character(dd$Stage_TNM_44)),
  sy_ = factor(as.character(dd$Syst_treat_NE)),   dm_ = factor(as.character(dd$diadtm_final)),
  sub_ = as.character(dd$Subtype_BCY21))

DT <- DT[sub_ %in% c("Lum A", "Lum B") & st_ %in% c("Stage I", "Stage IIa")]
DT <- DT[complete.cases(DT[, .(sia_num, sia_grp, ki_band, tt, evt, age_grp, gr_, st_, sy_, dm_)])]
DT[, st_ := droplevels(st_)]

cat(sprintf("frame: n = %d, %d DDFS events   (step_F61 reports 369 / 70)\n",
            nrow(DT), sum(DT$evt)))
stopifnot(nrow(DT) == 369L)

YOUNG <- DT[age_grp == "<40"]
cat(sprintf("young (<40): n = %d, %d events, Ki67 >14%% in %d (%.1f%%)\n",
            nrow(YOUNG), sum(YOUNG$evt), sum(YOUNG$ki_high), 100 * mean(YOUNG$ki_high)))

SUB <- YOUNG[ki_high == 1]
cat(sprintf("young AND Ki67 >14%%: n = %d, %d events\n\n", nrow(SUB), sum(SUB$evt)))

# ---- 10-year distant recurrence by SIA tertile, Kaplan-Meier ------------------------------
risk_by_tertile <- function(DAT, lab) {
  km <- survfit(Surv(tt, evt) ~ sia_grp, data = DAT)
  sm <- summary(km, times = 10, extend = TRUE)
  strata_names <- sub("^sia_grp=", "", as.character(sm$strata))
  rbindlist(lapply(seq_along(strata_names), function(i) {
    gnm <- strata_names[i]
    data.table(population = lab, sia_tertile = gnm,
               n = DAT[sia_grp == gnm, .N], events = DAT[sia_grp == gnm, sum(evt)],
               at_risk_10y = sm$n.risk[i],
               recur_10y = 100 * (1 - sm$surv[i]),
               lo_10y = 100 * (1 - sm$upper[i]), hi_10y = 100 * (1 - sm$lower[i]))
  }))
}

RES <- rbind(risk_by_tertile(SUB,   "young <40, Ki67 >14%"),
             risk_by_tertile(YOUNG, "young <40, all Ki67"),
             risk_by_tertile(DT,    "all ages, early luminal"))
RES[, sia_tertile := factor(sia_tertile, levels = c("Low", "Medium", "High"))]
setorder(RES, population, sia_tertile)

cat("=== 10-year distant recurrence by SIA tertile ===\n")
for (i in seq_len(nrow(RES)))
  cat(sprintf("  %-26s %-7s n=%3d ev=%3d  %5.1f%%  [%.1f-%.1f]\n", RES$population[i],
              as.character(RES$sia_tertile[i]), RES$n[i], RES$events[i], RES$recur_10y[i],
              RES$lo_10y[i], RES$hi_10y[i]))

# ---- is the separation formally there, in this subset? ------------------------------------
lr <- survdiff(Surv(tt, evt) ~ sia_grp, data = SUB)
lr_p <- 1 - pchisq(lr$chisq, length(lr$n) - 1)
cx <- coxph(Surv(tt, evt) ~ sia_grp, data = SUB)
sc <- summary(cx)$coefficients
cat(sprintf("\nlog-rank across tertiles, Ki67-high young: p = %.4f\n", lr_p))
for (rn in rownames(sc))
  cat(sprintf("  %-16s HR %.2f (%.2f-%.2f) p = %.4f\n", sub("^sia_grp", "", rn),
              exp(sc[rn, 1]), exp(sc[rn, 1] - 1.96 * sc[rn, 3]),
              exp(sc[rn, 1] + 1.96 * sc[rn, 3]), sc[rn, 5]))
# continuous SIA in the same subset, adjusted, so the text can say it is not a tertile artefact
DTz <- copy(SUB)[, siaz := (sia_num - mean(DT$sia_num)) / sd(DT$sia_num)]
cxa <- coxph(Surv(tt, evt) ~ siaz + gr_ + st_ + sy_ + dm_, data = DTz)
sa <- summary(cxa)$coefficients["siaz", ]
cat(sprintf("  continuous SIA per SD, adjusted: HR %.2f (%.2f-%.2f) p = %.4f\n",
            exp(sa[1]), exp(sa[1] - 1.96 * sa[3]), exp(sa[1] + 1.96 * sa[3]), sa[5]))

RES2 <- rbind(RES[, .(population, sia_tertile, n, events, at_risk_10y, recur_10y, lo_10y, hi_10y)],
              data.table(population = "Ki67-high young: log-rank / adjusted per-SD",
                         sia_tertile = NA_character_, n = nrow(SUB), events = sum(SUB$evt),
                         at_risk_10y = NA_real_, recur_10y = NA_real_,
                         lo_10y = NA_real_, hi_10y = NA_real_), fill = TRUE)
RES2[.N, `:=`(logrank_p = lr_p, sia_perSD_HR = exp(sa[1]),
              sia_perSD_lo = exp(sa[1] - 1.96 * sa[3]),
              sia_perSD_hi = exp(sa[1] + 1.96 * sa[3]), sia_perSD_p = sa[5])]

# the Ki67 <=14% arm: ten-year recurrence in the 28 young patients Ki67 does not flag, so that the panel shows whether
# Ki67's split separates anything at all
LOW <- YOUNG[ki_high == 0]
if (nrow(LOW) > 0) {
  sfl <- survfit(Surv(tt, evt) ~ 1, data = LOW)
  s10 <- summary(sfl, times = 10, extend = TRUE)
  cat(sprintf("\nKi67 <=14%%, young: n = %d, %d events, %d at risk at 10y, 10-year recurrence %.1f%% (%.1f-%.1f)\n",
              nrow(LOW), sum(LOW$evt), s10$n.risk,
              100*(1-s10$surv), 100*(1-s10$upper), 100*(1-s10$lower)))
  sfh <- survfit(Surv(tt, evt) ~ 1, data = SUB)
  h10 <- summary(sfh, times = 10, extend = TRUE)
  cat(sprintf("Ki67 >14%%,  young: n = %d, %d events, %d at risk at 10y, 10-year recurrence %.1f%% (%.1f-%.1f)\n",
              nrow(SUB), sum(SUB$evt), h10$n.risk,
              100*(1-h10$surv), 100*(1-h10$upper), 100*(1-h10$lower)))
  # stored so the cascade panel never quotes a reconstructed weighted average
  ARMS <- data.table(
    population = c("young <40, Ki67 <=14%", "young <40, Ki67 >14%"),
    sia_tertile = "all",
    n = c(nrow(LOW), nrow(SUB)), events = c(sum(LOW$evt), sum(SUB$evt)),
    at_risk_10y = c(s10$n.risk, h10$n.risk),
    recur_10y = c(100*(1-s10$surv), 100*(1-h10$surv)),
    lo_10y = c(100*(1-s10$upper), 100*(1-h10$upper)),
    hi_10y = c(100*(1-s10$lower), 100*(1-h10$lower)))
  fwrite(ARMS, "output/tables/F73_ki67_arms.tsv", sep = "\t")
  cat("  [written] output/tables/F73_ki67_arms.tsv\n")
}
fwrite(RES2, "output/tables/F73_ki67_high_young_sia_tertiles.tsv", sep = "\t")

# ---- ASSERT what the manuscript will say --------------------------------------------------
cat("\n=== Assertions ===\n")
gk <- function(gnm, cn) RES[population == "young <40, Ki67 >14%" & sia_tertile == gnm][[cn]]
chk <- function(lbl, got, want) {
  ok <- identical(got, want)
  cat(sprintf("  %-44s %-10s expected %-10s %s\n", lbl, got, want, if (ok) "OK" else "<-- DIFFERS"))
  if (!ok) stop("does not reproduce: ", lbl)
}
chk("Ki67-high young, n",            as.character(nrow(SUB)), "116")
chk("low SIA:    n",                 as.character(gk("Low", "n")), "33")
chk("low SIA:    events",            as.character(gk("Low", "events")), "16")
chk("low SIA:    10-year recurrence", sprintf("%.0f%%", gk("Low", "recur_10y")), "43%")
chk("medium SIA: n",                 as.character(gk("Medium", "n")), "35")
chk("medium SIA: events",            as.character(gk("Medium", "events")), "9")
# 17%, not 18%: the exact value is 17.460317%, which rounds to 17. The triple is 43 / 17 / 17, so low SIA carries 43%
# ten-year recurrence against 17% in both other tertiles.
chk("medium SIA: 10-year recurrence", sprintf("%.0f%%", gk("Medium", "recur_10y")), "17%")
chk("high SIA:   n",                 as.character(gk("High", "n")), "48")
chk("high SIA:   events",            as.character(gk("High", "events")), "11")
chk("high SIA:   10-year recurrence", sprintf("%.0f%%", gk("High", "recur_10y")), "17%")

cat("\n  [PASS] 43 / 17 / 17 reproduces, and is now produced by a script\n")
cat("  [written] output/tables/F73_ki67_high_young_sia_tertiles.tsv\n")
})

# ---- step_F111_ki67_threshold_sensitivity.R: Ki67 threshold sensitivity ----------------------------------
local({
# Sensitivity analysis of the Ki67 >14% cut used in Figure 4: the analyses are repeated at >14%, >20% and >30%, and the 14% column is the published one.
# Blocks: share above the cut by age (Figure 4A), SIA HR per SD in young above-cut patients, DDFS and BCSS, ten-year recurrence by SIA tertile (Figure 4C),
# Ki67 as a binary in the young, Ki67 continuous per SD, which needs no cut (Figure 4B). Estimand, population, endpoint and covariates are fixed.
# Every HR row carries det80_HR = exp(2.8016 * se), the smallest HR above 1 detectable with 80% power (two-sided 0.05), so that a null is a bound.
# Ki67 defines Luminal A and B, so no model adjusts for subtype, SIA tertiles are the cohort-wide SIA_cat groups. Anchors are asserted first.
# The script stops under BCY_FIX_DDFS=0, because the anchors assume the corrected DDFS censoring.
suppressPackageStartupMessages({library(foreign); library(survival); library(data.table)})
options(warn = 1, width = 210)

OUTDIR <- "output/tables"
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)
OUTFILE <- file.path(OUTDIR, "F111_ki67_threshold_sensitivity.tsv")

sav <- "data/bcy_mif/BCY_workingr_832_updated_211024.sav"
d <- suppressWarnings(read.spss(sav, use.value.labels = TRUE, to.data.frame = TRUE,
                                max.value.labels = Inf, trim.factor.names = TRUE))
d <- bcy_apply_endpoint_fix(d)

Z80 <- 2.8016                      # qnorm(0.975) + qnorm(0.80), the 80%-power constant
MINEV <- 12                        # the project's event floor, as in step_F61

## =====================================================================================
## FRAME. Covariate coding as in the primary BCY analysis, with the Ki67 band added, which takes the primary 371 patients
## to 369. Age_cont is not used. Only the pre-specified <40 / >=40 split is.
## =====================================================================================
num <- function(v) as.numeric(d[[v]])
z   <- function(x) { x <- as.numeric(x); o <- is.finite(x); (x - mean(x[o])) / sd(x[o]) }

d$ddfs_t <- num("DDFStime2021"); d$ddfs_e <- as.integer(as.character(d$DDFScens2021) == "Distant recurrence")
d$bcss_t <- num("futime2021");   d$bcss_e <- as.integer(as.character(d$BCcens2021)   == "Breast cancer death")
d$age2 <- factor(ifelse(grepl("^<", as.character(d$Age_cat_2)), "<40", ">=40"), levels = c(">=40","<40"))
d$El <- factor(as.character(d$Elston_final_NE)); d$St <- factor(as.character(d$Stage_TNM_44))
d$Sy <- factor(as.character(d$Syst_treat_NE));   d$Dm <- factor(as.character(d$diadtm_final))
d$siacat <- factor(trimws(as.character(d$SIA_cat)), levels = c("Low","Medium","High"))
sb <- as.character(d$Subtype_BCY21); stg <- as.character(d$Stage_TNM_44)
EARLY <- stg %in% c("Stage I","Stage IIa")

KI_LEVELS <- c("0-1%","2-10%","11-14%","15-20%","21-30%","31-40%","41-50%","51-75%",">75%")
kiraw <- as.character(d$Ki67_QUANEW_1_NE)
stopifnot("Ki67_QUANEW_1_NE carries a level this script does not know" =
          all(is.na(kiraw) | kiraw %in% KI_LEVELS))
kb <- match(kiraw, KI_LEVELS)

## ---- the dichotomy variables are the bands. Verified on all 832 ---------------------------
# Ki67_dicotome_NE, Ki67_dicotome20_NE and Ki67_dicotome30_NE map exactly to band >= 4, >= 5 and >= 6 (no discordant
# cell, identical missingness). The script re-verifies this and stops otherwise. The bands are 15-20 and 21-30, so "20%"
# and "30%" mean above 20% and above 30% (21% and 31% upwards).
CUTS <- list(`14` = list(band = 4L, var = "Ki67_dicotome_NE",   hi = "High ≥15%", lab = ">14%"),
             `20` = list(band = 5L, var = "Ki67_dicotome20_NE", hi = "High ≥21%", lab = ">20%"),
             `30` = list(band = 6L, var = "Ki67_dicotome30_NE", hi = "High ≥31%", lab = ">30%"))
cat("\n=== Ki67 dichotomy variables against the nine bands, all 832 rows ===\n")
MAP <- rbindlist(lapply(names(CUTS), function(k) {
  cu <- CUTS[[k]]
  sav_hi <- as.character(d[[cu$var]])
  band_hi <- ifelse(is.na(kb), NA_character_, ifelse(kb >= cu$band, cu$hi, "low"))
  sav_hi2 <- ifelse(is.na(sav_hi), NA_character_, ifelse(sav_hi == cu$hi, cu$hi, "low"))
  disc <- sum(!is.na(sav_hi2) & !is.na(band_hi) & sav_hi2 != band_hi)
  miss <- sum(xor(is.na(sav_hi2), is.na(band_hi)))
  cat(sprintf("  %-20s %-12s <-> band >= %d : %d high / %d low, %d discordant, %d missing-only\n",
              cu$var, cu$hi, cu$band, sum(band_hi == cu$hi, na.rm = TRUE),
              sum(band_hi == "low", na.rm = TRUE), disc, miss))
  data.table(threshold_pct = as.integer(k), sav_variable = cu$var, band_cut = cu$band,
             n_high = sum(band_hi == cu$hi, na.rm = TRUE), discordant = disc, missing_only = miss)
}))
stopifnot("a Ki67 dichotomy in the .sav does not map exactly onto the band index" =
          all(MAP$discordant == 0L) && all(MAP$missing_only == 0L))
cat("  -> exact on all three. The three thresholds are three cuts of ONE variable.\n")

## ---- the two standardisations, both named ---------------------------------------------------
# A per-SD hazard ratio refers to a named SD. The project convention z-scores SIA on the full 832 patients before
# subsetting (SD 0.2920) and is primary. step_F73 z-scores on its own 369-patient frame (SD 0.2657). Every per-SD
# row is emitted on both bases, named in the sd_basis column.
SIA_RAW  <- num("SIA")
SD_832   <- sd(SIA_RAW[is.finite(SIA_RAW)])
MU_832   <- mean(SIA_RAW[is.finite(SIA_RAW)])
d$sia832 <- (SIA_RAW - MU_832) / SD_832          # project convention: full 832, before subsetting

base <- data.frame(sia_raw = SIA_RAW, sia832 = d$sia832, siacat = d$siacat, ki = kb,
                   ddfs_t = d$ddfs_t, ddfs_e = d$ddfs_e, bcss_t = d$bcss_t, bcss_e = d$bcss_e,
                   age2 = d$age2, El = d$El, St = d$St, Sy = d$Sy, Dm = d$Dm)
FR <- base[sb %in% c("Lum A","Lum B") & EARLY, ]
FR <- FR[complete.cases(FR[, c("sia_raw","sia832","siacat","ki","ddfs_t","ddfs_e",
                               "age2","El","St","Sy","Dm")]), ]
FR$St <- droplevels(FR$St); FR$siacat <- droplevels(FR$siacat)
FR <- as.data.table(FR)
SD_369 <- sd(FR$sia_raw); MU_369 <- mean(FR$sia_raw)
FR[, sia369 := (sia_raw - MU_369) / SD_369]      # step_F73's basis, kept only to reproduce it
FR[, ki832 := (ki - mean(kb[is.finite(kb)])) / sd(kb[is.finite(kb)])]
FR[, ki369 := (ki - mean(ki)) / sd(ki)]

cat(sprintf("\nframe: n = %d, %d DDFS events, %d breast cancer deaths (step_F61/F73 report 369 / 70)\n",
            nrow(FR), sum(FR$ddfs_e), sum(FR$bcss_e)))
cat(sprintf("SIA SD, full 832 (project convention) = %.4f | SIA SD, this 369 frame (step_F73) = %.4f\n",
            SD_832, SD_369))
stopifnot(nrow(FR) == 369L, sum(FR$ddfs_e) == 70L,
          abs(SD_832 - 0.2920) < 5e-4, abs(SD_369 - 0.2657) < 5e-4)

## =====================================================================================
## HELPERS
## =====================================================================================
CLIN_Y <- c("El","St","Sy","Dm")            # within an age stratum, age is constant
CLIN_A <- c("age2","El","St","Sy","Dm")     # across ages
HUMAN  <- c(El = "grade", St = "stage", Sy = "systemic treatment", Dm = "diagnosis period",
            age2 = "age group")
say <- function(v) paste(ifelse(is.na(HUMAN[v]), v, HUMAN[v]), collapse = ", ")

usable <- function(DAT, vars) vars[vapply(vars, function(v) {
  x <- DAT[[v]]; if (is.factor(x)) nlevels(droplevels(x)) >= 2 else length(unique(x)) >= 2
}, logical(1))]

# Quasi-separation is detected and reported. At the 30% cut the young above-threshold group has 76 patients with 24 events
# against seven covariate parameters, and a grade level separates (coxph warns "coefficient may be infinite"). Affected rows
# are flagged and also carry the estimate with the offending covariate removed.
cox1 <- function(DAT, term, covs, ep, coefname = term) {
  DAT <- droplevels(as.data.frame(DAT))
  cv  <- usable(DAT, covs)
  mk  <- function(vars) suppressWarnings(coxph(as.formula(sprintf("Surv(%s_t, %s_e) ~ %s", ep, ep,
                          paste(c(term, vars), collapse = " + "))), data = DAT))
  f   <- mk(cv)
  co  <- coef(f); sa <- sqrt(diag(vcov(f)))
  bad <- names(co)[!is.finite(co) | abs(co) > 10 | !is.finite(sa) | sa > 10]
  bad <- setdiff(bad, coefname)
  badv <- unique(unlist(lapply(bad, function(b) cv[vapply(cv, function(v) startsWith(b, v), logical(1))])))
  s   <- summary(f)$coefficients[coefname, ]
  alt <- NA_real_
  if (length(badv)) { fa <- mk(setdiff(cv, badv))
                      alt <- unname(exp(coef(fa)[coefname])) }
  list(fit = f, b = s[1], se = s[3], HR = exp(s[1]),
       lo = exp(s[1] - 1.96*s[3]), hi = exp(s[1] + 1.96*s[3]), p = s[5],
       det80 = exp(Z80 * s[3]), dropped = setdiff(covs, cv),
       unstable = badv, HR_drop_unstable = alt, npar = length(co), ev = sum(DAT[[paste0(ep,"_e")]]))
}
# one sentence of source for a row's note, always the same words
flags <- function(r, base) paste(c(
  if (r$ev < MINEV) sprintf("below the %d-event floor", MINEV),
  if (length(r$dropped)) sprintf("covariate(s) dropped for a single level: %s", say(r$dropped)),
  if (length(r$unstable)) sprintf("Quasi-separation in %s (coefficient may be infinite); with it removed the estimate is %.3f",
                                  say(r$unstable), r$HR_drop_unstable),
  sprintf("%d model parameters for %d events", r$npar, r$ev), base), collapse = "; ")
lrtp <- function(a, b) anova(a, b)$`Pr(>|Chi|)`[2]

wilson <- function(k, n) {                   # Wilson score interval, 95%
  p <- k/n; zq <- 1.959964; den <- 1 + zq^2/n
  ctr <- (p + zq^2/(2*n)) / den
  hw  <- zq * sqrt(p*(1-p)/n + zq^2/(4*n^2)) / den
  c(100*(ctr - hw), 100*(ctr + hw))
}

ROWS <- list()
add <- function(block, threshold_pct, population, endpoint, quantity, sd_basis,
                n, events, estimate, lo95 = NA_real_, hi95 = NA_real_, p_value = NA_real_,
                det80_HR = NA_real_, note = "")
  ROWS[[length(ROWS) + 1]] <<- data.table(block, threshold_pct, population, endpoint, quantity,
    sd_basis, n, events, estimate, lo95, hi95, p_value, det80_HR, note)

fmt <- function(hr, lo, hi, p) sprintf("%.3f (%.3f-%.3f) p = %.4f", hr, lo, hi, p)

## =====================================================================================
## ANCHORS. Nothing new is reported until the 14% column reproduces the published values: Figure 4A 80.6% / 54.2%
## (n 144 / 225), Figure 4B SIA and Ki67 per SD, Figure 4C 43 / 17 / 17, n 33 / 35 / 48, log-rank p = 0.0313. The
## 369-frame SIA estimate 0.6888 (0.5094-0.9314), p = 0.0155. The all-ages BCY row, SIA 0.6538 and Ki67 0.8434 (Figure 4D).
## =====================================================================================
cat("\n#########################################################################\n")
cat("Anchors: the 14% column against the published tables\n")
cat("#########################################################################\n")
A_ok <- function(lbl, got, want, tol) {
  ok <- abs(got - want) <= tol
  cat(sprintf("  %-58s %-12s expected %-12s %s\n", lbl, signif(got, 6), signif(want, 6),
              if (ok) "OK" else "<-- DIFFERS"))
  ok
}
ok <- logical(0)

A1 <- fread("output/tables/F61_ki67_by_age.tsv")
FR[, hi14 := as.integer(ki >= 4L)]
p14_y <- 100*mean(FR[age2 == "<40"]$hi14);  p14_o <- 100*mean(FR[age2 == ">=40"]$hi14)
ok <- c(ok, A_ok("A1 Fig 4A  Ki67 >14%, age <40 (%)",  round(p14_y, 1),
                 A1[age2 == "<40"][["Ki67 >14% (%)"]], 0.05))
ok <- c(ok, A_ok("A1 Fig 4A  Ki67 >14%, age >=40 (%)", round(p14_o, 1),
                 A1[age2 == ">=40"][["Ki67 >14% (%)"]], 0.05))
ok <- c(ok, A_ok("A1 Fig 4A  n, age <40",  FR[age2 == "<40", .N],  A1[age2 == "<40"]$n,  0))
ok <- c(ok, A_ok("A1 Fig 4A  n, age >=40", FR[age2 == ">=40", .N], A1[age2 == ">=40"]$n, 0))

# Two all-ages models are anchored. F61_sia_vs_ki67.tsv uses one covariate set, El + St + Sy + Dm, without age (SIA 0.6446).
# Block 6 of step_F61 uses the project clinical model, age2 + El + St + Sy + Dm (SIA 0.6538), stored in
# F61_orthogonality.tsv, which reproduces the Figure 3C / 4D row.
A2 <- fread("output/tables/F61_sia_vs_ki67.tsv")
A5 <- fread("output/tables/F61_orthogonality.tsv")[cohort == "BCY (mIF)"]
a_y  <- cox1(FR[age2 == "<40"],  "sia832", CLIN_Y, "ddfs")
a_o  <- cox1(FR[age2 == ">=40"], "sia832", CLIN_Y, "ddfs")
a_n  <- cox1(FR,                 "sia832", CLIN_Y, "ddfs")   # all ages, age not in the model
a_a  <- cox1(FR,                 "sia832", CLIN_A, "ddfs")   # all ages, project clinical model
k_y  <- cox1(FR[age2 == "<40"],  "ki369",  CLIN_Y, "ddfs")   # step_F61 z-scores Ki67 on the 369
k_a  <- cox1(FR,                 "ki369",  CLIN_A, "ddfs")
ok <- c(ok, A_ok("A2 Fig 4B  SIA per SD, age <40",  a_y$HR, A2[stratum == "age <40"]$HR_SIA,  5e-4))
ok <- c(ok, A_ok("A2 Fig 4B  SIA per SD, age >=40", a_o$HR, A2[stratum == "age >=40"]$HR_SIA, 5e-4))
ok <- c(ok, A_ok("A2 Fig 4B  SIA per SD, all ages (age not adjusted)", a_n$HR,
                 A2[stratum == "all ages"]$HR_SIA, 5e-4))
ok <- c(ok, A_ok("A2 Fig 4B  Ki67 per SD, age <40", k_y$HR, A2[stratum == "age <40"]$HR_Ki67, 5e-4))
ok <- c(ok, A_ok("A5 Fig 4D  SIA per SD, all ages, clinical model", a_a$HR, A5$HR_sia,  5e-4))
ok <- c(ok, A_ok("A5 Fig 4D  Ki67 per SD, all ages, clinical model", k_a$HR, A5$HR_prol, 5e-4))

A3 <- fread("output/tables/F73_ki67_high_young_sia_tertiles.tsv")
SUB14 <- FR[age2 == "<40" & hi14 == 1]
km14  <- survfit(Surv(ddfs_t, ddfs_e) ~ siacat, data = SUB14)
sm14  <- summary(km14, times = 10, extend = TRUE)
nm14  <- sub("^siacat=", "", as.character(sm14$strata))
r14   <- setNames(100*(1 - sm14$surv), nm14)
lr14  <- survdiff(Surv(ddfs_t, ddfs_e) ~ siacat, data = SUB14)
lrp14 <- 1 - pchisq(lr14$chisq, length(lr14$n) - 1)
g3 <- function(tert, cn) A3[population == "young <40, Ki67 >14%" & sia_tertile == tert][[cn]]
ok <- c(ok, A_ok("A3 Fig 4C  n, Ki67-high young", nrow(SUB14), 116, 0))
for (tt in c("Low","Medium","High")) {
  ok <- c(ok, A_ok(sprintf("A3 Fig 4C  %s SIA: n",     tt), SUB14[siacat == tt, .N],       g3(tt,"n"), 0))
  ok <- c(ok, A_ok(sprintf("A3 Fig 4C  %s SIA: events",tt), SUB14[siacat == tt, sum(ddfs_e)], g3(tt,"events"), 0))
  ok <- c(ok, A_ok(sprintf("A3 Fig 4C  %s SIA: 10-year recurrence (%%)", tt),
                   unname(r14[tt]), g3(tt,"recur_10y"), 1e-6))
}
ok <- c(ok, A_ok("A3 Fig 4C  log-rank p across SIA tertiles", lrp14,
                 A3[!is.na(logrank_p)]$logrank_p, 1e-9))

s14_369 <- cox1(SUB14, "sia369", CLIN_Y, "ddfs")
ok <- c(ok, A_ok("A4   SIA per SD on the 369 SD (prints as 0.69)", s14_369$HR,
                 A3[!is.na(sia_perSD_HR)]$sia_perSD_HR, 5e-5))
ok <- c(ok, A_ok("A4   its lower limit", s14_369$lo, A3[!is.na(sia_perSD_lo)]$sia_perSD_lo, 5e-5))
ok <- c(ok, A_ok("A4   its upper limit", s14_369$hi, A3[!is.na(sia_perSD_hi)]$sia_perSD_hi, 5e-5))
ok <- c(ok, A_ok("A4   its p value",     s14_369$p,  A3[!is.na(sia_perSD_p)]$sia_perSD_p,   5e-6))

stopifnot("Anchors failed: the 14% column no longer reproduces the published tables, so the results below cannot be relied on." = all(ok))
cat(sprintf("\n  [PASS] all %d anchors reproduce F61_ki67_by_age.tsv, F61_sia_vs_ki67.tsv and\n", length(ok)))
cat("         F73_ki67_high_young_sia_tertiles.tsv exactly. Figures 4A, 4B and 4C are\n")
cat("         the 14% column of everything that follows.\n")

## =====================================================================================
## 1. How many patients the threshold flags, by age                              (Figure 4A)
## =====================================================================================
cat("\n#########################################################################\n")
cat("1. Proportion above threshold, by age\n")
cat("#########################################################################\n")
for (k in names(CUTS)) {
  cu <- CUTS[[k]]; th <- as.integer(k)
  FR[, hiT := as.integer(ki >= cu$band)]
  tb <- table(FR$age2, FR$hiT)
  cs  <- suppressWarnings(chisq.test(tb))              # Yates-corrected, as step_F61
  csu <- suppressWarnings(chisq.test(tb, correct = FALSE))
  cat(sprintf("\n  Ki67 %s (band >= %d)\n", cu$lab, cu$band))
  for (ag in c("<40", ">=40")) {
    kk <- FR[age2 == ag, sum(hiT)]; nn <- FR[age2 == ag, .N]
    ci <- wilson(kk, nn)
    cat(sprintf("    age %-5s %3d/%3d = %5.1f%%  (95%% CI %.1f-%.1f)\n", ag, kk, nn, 100*kk/nn, ci[1], ci[2]))
    add("1 proportion above threshold", th, sprintf("age %s, early luminal", ag), "-",
        sprintf("Ki67 %s (%%)", cu$lab), "-", nn, kk, 100*kk/nn, ci[1], ci[2],
        NA_real_, NA_real_, "Wilson 95% CI")
  }
  dpp <- 100*(FR[age2 == "<40", mean(hiT)] - FR[age2 == ">=40", mean(hiT)])
  cat(sprintf("    difference %+.1f percentage points, chi-squared p = %.3g (uncorrected %.3g)\n",
              dpp, cs$p.value, csu$p.value))
  add("1 proportion above threshold", th, "age <40 vs >=40", "-",
      sprintf("Ki67 %s, difference (percentage points)", cu$lab), "-", nrow(FR),
      FR[, sum(hiT)], dpp, NA_real_, NA_real_, cs$p.value, NA_real_,
      sprintf("Pearson chi-squared with Yates correction; uncorrected p = %.3g", csu$p.value))
}
gapline <- vapply(names(CUTS), function(k) { cu <- CUTS[[k]]
  sprintf("%.1f", 100*(FR[age2 == "<40", mean(ki >= cu$band)] - FR[age2 == ">=40", mean(ki >= cu$band)])) },
  character(1))
cat(sprintf("\n  -> the age gap survives every cut (%s percentage points) and the ratio of the two\n",
            paste(gapline, collapse = ", ")))
cat("     proportions rises with the threshold, 1.5 at 14%, 1.7 at 20% and 2.3 at 30%.\n")
cat("  Note: what changes with the threshold is the argument that nearly every young patient is flagged (see the Results). At 14%\n")
cat("     the threshold flags 81% of young patients, at 20% 72%, and at 30% only 53%. At 30% it\n")
cat("     is no longer a threshold almost every young patient crosses, and the sentence about a\n")
cat("     threshold that cannot identify the few at risk is specific to the 14% and 20% cuts.\n")

## =====================================================================================
## 2 + 4. SIA within the young, above-threshold group, DDFS and BCSS      (numbers in the text)
## =====================================================================================
cat("\n#########################################################################\n")
cat("2 + 4. Adjusted SIA per SD within young, above-threshold patients\n")
cat("       both endpoints, both standardisations. The project SD is the primary.\n")
cat("#########################################################################\n")
BASES <- list(sia832 = sprintf("full 832 (project convention, SD %.4f)", SD_832),
              sia369 = sprintf("369-patient frame (step_F73, SD %.4f)", SD_369))
for (k in names(CUTS)) {
  cu <- CUTS[[k]]; th <- as.integer(k)
  S <- FR[age2 == "<40" & ki >= cu$band]
  cat(sprintf("\n  young, Ki67 %s : n = %d, %d DDFS events, %d breast cancer deaths\n",
              cu$lab, nrow(S), sum(S$ddfs_e), sum(S$bcss_e)))
  for (ep in c("ddfs","bcss")) {
    nev <- sum(S[[paste0(ep, "_e")]])
    for (bs in names(BASES)) {
      r <- cox1(S, bs, CLIN_Y, ep)
      cat(sprintf("    %-5s  %-46s HR %s  [det80 %.2f, protective %.2f]%s\n", toupper(ep),
                  BASES[[bs]], fmt(r$HR, r$lo, r$hi, r$p), r$det80, 1/r$det80,
                  if (length(r$unstable)) sprintf("  Warning: quasi-separation in %s, %.3f without it",
                                                  say(r$unstable), r$HR_drop_unstable) else ""))
      add(sprintf("%s SIA per SD, young above threshold", if (ep == "ddfs") "2" else "4"),
          th, sprintf("age <40, Ki67 %s", cu$lab), toupper(ep), "SIA per SD, adjusted",
          BASES[[bs]], nrow(S), nev, r$HR, r$lo, r$hi, r$p, r$det80,
          flags(r, "adjusted for grade, stage, systemic treatment, diagnosis period"))
    }
  }
}

## =====================================================================================
## 3. Ten-year distant recurrence by SIA tertile, within the same group     (Figure 4C)
## =====================================================================================
cat("\n#########################################################################\n")
cat("3. Ten-year distant recurrence by SIA tertile, young and above threshold\n")
cat("   cohort-wide SIA_cat tertiles, not recut inside each subset\n")
cat("#########################################################################\n")
for (k in names(CUTS)) {
  cu <- CUTS[[k]]; th <- as.integer(k)
  S  <- FR[age2 == "<40" & ki >= cu$band]
  km <- survfit(Surv(ddfs_t, ddfs_e) ~ siacat, data = S)
  sm <- summary(km, times = 10, extend = TRUE)
  nm <- sub("^siacat=", "", as.character(sm$strata))
  lr <- survdiff(Surv(ddfs_t, ddfs_e) ~ siacat, data = S)
  lp <- 1 - pchisq(lr$chisq, length(lr$n) - 1)
  cat(sprintf("\n  Ki67 %s, age <40 (n = %d)\n", cu$lab, nrow(S)))
  for (i in seq_along(nm)) {
    tt <- nm[i]
    cat(sprintf("    SIA %-7s n = %2d, %2d events, %2d at risk at 10y : %5.1f%% (%.1f-%.1f)\n",
                tt, S[siacat == tt, .N], S[siacat == tt, sum(ddfs_e)], sm$n.risk[i],
                100*(1 - sm$surv[i]), 100*(1 - sm$upper[i]), 100*(1 - sm$lower[i])))
    add("3 ten-year recurrence by SIA tertile", th, sprintf("age <40, Ki67 %s", cu$lab), "DDFS",
        sprintf("SIA %s: ten-year distant recurrence (%%)", tt), "-",
        S[siacat == tt, .N], S[siacat == tt, sum(ddfs_e)], 100*(1 - sm$surv[i]),
        100*(1 - sm$upper[i]), 100*(1 - sm$lower[i]), NA_real_, NA_real_,
        sprintf("Kaplan-Meier, %d at risk at ten years", sm$n.risk[i]))
  }
  cat(sprintf("    rounded triple %s, log-rank p = %.4f\n",
              paste0(sprintf("%.0f", 100*(1 - sm$surv)), "%", collapse = " / "), lp))
  add("3 ten-year recurrence by SIA tertile", th, sprintf("age <40, Ki67 %s", cu$lab), "DDFS",
      "log-rank across SIA tertiles", "-", nrow(S), sum(S$ddfs_e), NA_real_, NA_real_, NA_real_,
      lp, NA_real_, sprintf("rounded triple %s",
                            paste0(sprintf("%.0f", 100*(1 - sm$surv)), "%", collapse = " / ")))
}

## =====================================================================================
## 5. Ki67 as a binary within the young: what the null is worth
## =====================================================================================
cat("\n#########################################################################\n")
cat("5. Ki67 as a binary within young patients (n = 144), with its 80%-power bound\n")
cat("   'Ki67 carried no prognostic information in the young' is this row, quantified\n")
cat("#########################################################################\n")
YG <- FR[age2 == "<40"]
for (k in names(CUTS)) {
  cu <- CUTS[[k]]; th <- as.integer(k)
  YG[, kihi := factor(ifelse(ki >= cu$band, "high", "low"), levels = c("low","high"))]
  nlo <- YG[kihi == "low", .N]; nhi <- YG[kihi == "high", .N]
  cat(sprintf("\n  Ki67 %s vs below, age <40 : %d above vs %d below\n", cu$lab, nhi, nlo))
  for (ep in c("ddfs","bcss")) {
    r <- cox1(YG, "kihi", CLIN_Y, ep, coefname = "kihihigh")
    ne <- sum(YG[[paste0(ep, "_e")]])
    elo <- YG[kihi == "low",  sum(get(paste0(ep, "_e")))]
    ehi <- YG[kihi == "high", sum(get(paste0(ep, "_e")))]
    thin <- min(elo, ehi) < 5
    cat(sprintf("    %-5s %2d events above / %2d below : HR %s   80%% power at %.2f, or %.2f protective%s\n",
                toupper(ep), ehi, elo, fmt(r$HR, r$lo, r$hi, r$p), r$det80, 1/r$det80,
                if (thin) "  Warning: one arm nearly empty of events, not an estimate" else ""))
    add("5 Ki67 as a binary in the young", th, "age <40, early luminal", toupper(ep),
        sprintf("Ki67 %s vs below, adjusted", cu$lab), "-", nrow(YG), ne,
        r$HR, r$lo, r$hi, r$p, r$det80,
        flags(r, sprintf("%d above (%d events) / %d below (%d events)%s; adjusted for %s; the 80%%-power bound is %.2f, or %.2f in the protective direction",
                         nhi, ehi, nlo, elo,
                         if (thin) sprintf(": %d events in one arm, so the interval is not an estimate and should not be quoted", min(elo, ehi)) else "",
                         say(CLIN_Y), r$det80, 1/r$det80)))
  }
}
cat("\n  -> for DDFS the Ki67 dichotomy separates young patients at no threshold, and the\n")
cat("     analysis could only have found a 2.7- to 4.0-fold effect. The null is a bound on a\n")
cat("     large effect, not evidence that Ki67 is uninformative in the young.\n")
cat("  Warning: the BCSS rows are not estimates at 14% or 20%. One breast cancer death sits below the\n")
cat("     14% cut and three below the 20% cut, so the 8.13 and 3.65 are what a Cox model returns\n")
cat("     when one arm is empty of events. They are printed for completeness and should not be quoted.\n")

## ---- and the formal age interaction on the binary, which is what licenses "in the young" ----
cat("\n  Ki67-by-age interaction on the binary (the test that licenses an age-specific claim):\n")
for (k in names(CUTS)) {
  cu <- CUTS[[k]]; th <- as.integer(k)
  FR[, kihi := factor(ifelse(ki >= cu$band, "high", "low"), levels = c("low","high"))]
  m0 <- coxph(Surv(ddfs_t, ddfs_e) ~ kihi + age2 + El + St + Sy + Dm, data = droplevels(as.data.frame(FR)))
  m1 <- coxph(Surv(ddfs_t, ddfs_e) ~ kihi * age2 + El + St + Sy + Dm, data = droplevels(as.data.frame(FR)))
  s  <- summary(m1)$coefficients
  ir <- grep(":", rownames(s), value = TRUE)[1]
  pp <- lrtp(m0, m1)
  cat(sprintf("    Ki67 %-5s ratio of hazard ratios %.2f (%.2f-%.2f), LRT p = %.3f, 80%% power at %.2f\n",
              cu$lab, exp(s[ir,1]), exp(s[ir,1] - 1.96*s[ir,3]), exp(s[ir,1] + 1.96*s[ir,3]),
              pp, exp(Z80*s[ir,3])))
  add("5 Ki67 as a binary in the young", th, "all ages, early luminal", "DDFS",
      sprintf("Ki67 %s by age, ratio of hazard ratios", cu$lab), "-", nrow(FR), sum(FR$ddfs_e),
      exp(s[ir,1]), exp(s[ir,1] - 1.96*s[ir,3]), exp(s[ir,1] + 1.96*s[ir,3]), pp, exp(Z80*s[ir,3]),
      "likelihood-ratio p for the interaction; the within-stratum difference is not established without it")
}

## =====================================================================================
## 6. Ki67 continuous per SD, no threshold at all                            (Figure 4B)
## =====================================================================================
cat("\n#########################################################################\n")
cat("6. Ki67 per SD of the band index, with and without SIA. Threshold-free.\n")
cat("#########################################################################\n")
KBASES <- list(ki832 = sprintf("full 832 (project convention, SD %.4f bands)", sd(kb[is.finite(kb)])),
               ki369 = sprintf("369-patient frame (step_F61, SD %.4f bands)", sd(FR$ki)))
STRATA <- list(`age <40`  = list(dat = FR[age2 == "<40"],  cov = CLIN_Y),
               `age >=40` = list(dat = FR[age2 == ">=40"], cov = CLIN_Y),
               `all ages` = list(dat = FR,                 cov = CLIN_A))
for (st in names(STRATA)) {
  DAT <- droplevels(as.data.frame(STRATA[[st]]$dat)); cv <- usable(DAT, STRATA[[st]]$cov)
  cat(sprintf("\n  %s (n = %d, %d DDFS events)\n", st, nrow(DAT), sum(DAT$ddfs_e)))
  for (kbs in names(KBASES)) {
    ff <- function(rhs) coxph(as.formula(sprintf("Surv(ddfs_t, ddfs_e) ~ %s + %s", rhs,
                                                 paste(cv, collapse = " + "))), data = DAT)
    m_k <- ff(kbs); m_s <- ff("sia832"); m_b <- ff(paste("sia832", kbs, sep = " + "))
    sk <- summary(m_k)$coefficients[kbs, ]; ss <- summary(m_s)$coefficients["sia832", ]
    sbj <- summary(m_b)$coefficients
    att <- 100*(1 - sbj["sia832",1]/ss[1])
    pa  <- lrtp(m_k, m_b); pb <- lrtp(m_s, m_b)
    cat(sprintf("    Ki67 per SD [%s]\n", KBASES[[kbs]]))
    cat(sprintf("      alone       HR %s  [det80 %.2f]\n",
                fmt(exp(sk[1]), exp(sk[1]-1.96*sk[3]), exp(sk[1]+1.96*sk[3]), sk[5]), exp(Z80*sk[3])))
    cat(sprintf("      with SIA    HR %.3f (%.3f-%.3f) p = %.4f, Ki67 adds over SIA p = %.4f\n",
                exp(sbj[kbs,1]), exp(sbj[kbs,1]-1.96*sbj[kbs,3]), exp(sbj[kbs,1]+1.96*sbj[kbs,3]),
                sbj[kbs,5], pb))
    add("6 Ki67 continuous per SD", NA_integer_, st, "DDFS", "Ki67 per SD, alone", KBASES[[kbs]],
        nrow(DAT), sum(DAT$ddfs_e), exp(sk[1]), exp(sk[1]-1.96*sk[3]), exp(sk[1]+1.96*sk[3]),
        sk[5], exp(Z80*sk[3]), "no threshold; band index treated as an equal-interval score")
    add("6 Ki67 continuous per SD", NA_integer_, st, "DDFS", "Ki67 per SD, with SIA in the model",
        KBASES[[kbs]], nrow(DAT), sum(DAT$ddfs_e), exp(sbj[kbs,1]), exp(sbj[kbs,1]-1.96*sbj[kbs,3]),
        exp(sbj[kbs,1]+1.96*sbj[kbs,3]), sbj[kbs,5], exp(Z80*sbj[kbs,3]),
        sprintf("likelihood-ratio p for Ki67 added to clinical + SIA = %.4f", pb))
    if (kbs == "ki832") {                       # SIA rows do not depend on Ki67's scaling
      cat(sprintf("      SIA alone   HR %s  [det80 %.2f, protective %.2f]\n",
                  fmt(exp(ss[1]), exp(ss[1]-1.96*ss[3]), exp(ss[1]+1.96*ss[3]), ss[5]),
                  exp(Z80*ss[3]), exp(-Z80*ss[3])))
      cat(sprintf("      SIA | Ki67  HR %.3f (%.3f-%.3f) p = %.4f, attenuation %+.1f%%, SIA adds over Ki67 p = %.4f\n",
                  exp(sbj["sia832",1]), exp(sbj["sia832",1]-1.96*sbj["sia832",3]),
                  exp(sbj["sia832",1]+1.96*sbj["sia832",3]), sbj["sia832",5], att, pa))
      add("6 Ki67 continuous per SD", NA_integer_, st, "DDFS", "SIA per SD, alone",
          BASES$sia832, nrow(DAT), sum(DAT$ddfs_e), exp(ss[1]), exp(ss[1]-1.96*ss[3]),
          exp(ss[1]+1.96*ss[3]), ss[5], exp(Z80*ss[3]), "the comparator, unchanged by threshold")
      add("6 Ki67 continuous per SD", NA_integer_, st, "DDFS",
          "SIA per SD, with continuous Ki67 in the model", BASES$sia832, nrow(DAT), sum(DAT$ddfs_e),
          exp(sbj["sia832",1]), exp(sbj["sia832",1]-1.96*sbj["sia832",3]),
          exp(sbj["sia832",1]+1.96*sbj["sia832",3]), sbj["sia832",5], exp(Z80*sbj["sia832",3]),
          sprintf("attenuation of the SIA log hazard ratio %+.1f%%; likelihood-ratio p for SIA added to clinical + Ki67 = %.4f",
                  att, pa))
    }
  }
}
cat("\n  -> entered continuously and threshold-free, Ki67 is null in the young at either\n")
cat("     standardisation, and adding it moves SIA's log hazard ratio by 1.6% in the young,\n")
cat("     6.7% at 40 or over and 0.1% across all ages, always away from 1, never towards it.\n")
cat("     The Figure 4 conclusion is not produced by the act of cutting.\n")

## =====================================================================================
## WRITE
## =====================================================================================
TAB <- rbindlist(ROWS)
TAB[, endpoint_regime := sprintf("BCSS corrected for 205; DDFS censored at death for 30 (fix_ddfs = %s)",
                                 isTRUE(attr(d, "bcy_endpoint_fix")$ddfs))]
setcolorder(TAB, c("block","threshold_pct","population","endpoint","quantity","sd_basis",
                   "n","events","estimate","lo95","hi95","p_value","det80_HR","note",
                   "endpoint_regime"))
fwrite(TAB, OUTFILE, sep = "\t", na = "NA")   # NA written directly: block 6 is threshold-free
fwrite(MAP, file.path(OUTDIR, "F111_ki67_scale_verification.tsv"), sep = "\t", na = "NA")

cat("\n#########################################################################\n")
cat("The three threshold columns side by side\n")
cat("#########################################################################\n")
side <- function(lbl, f) cat(sprintf("  %-46s %s\n", lbl,
  paste(sprintf("%-28s", vapply(names(CUTS), f, character(1))), collapse = "")))
cat(sprintf("  %-46s %s\n", "", paste(sprintf("%-28s", paste0("Ki67 ", vapply(CUTS, `[[`, character(1), "lab"))), collapse = "")))
side("above threshold, age <40", function(k) {
  cu <- CUTS[[k]]; s <- FR[age2 == "<40"]; sprintf("%.1f%% (%d/%d)", 100*mean(s$ki >= cu$band), sum(s$ki >= cu$band), nrow(s)) })
side("above threshold, age >=40", function(k) {
  cu <- CUTS[[k]]; s <- FR[age2 == ">=40"]; sprintf("%.1f%% (%d/%d)", 100*mean(s$ki >= cu$band), sum(s$ki >= cu$band), nrow(s)) })
side("chi-squared p", function(k) {
  cu <- CUTS[[k]]; sprintf("%.2g", suppressWarnings(chisq.test(table(FR$age2, FR$ki >= cu$band)))$p.value) })
side("young above threshold: n / DDFS events", function(k) {
  cu <- CUTS[[k]]; s <- FR[age2 == "<40" & ki >= cu$band]; sprintf("%d / %d", nrow(s), sum(s$ddfs_e)) })
side("SIA per SD, DDFS  [full-832 SD]", function(k) {
  cu <- CUTS[[k]]; r <- cox1(FR[age2 == "<40" & ki >= cu$band], "sia832", CLIN_Y, "ddfs")
  sprintf("%.3f (%.2f-%.2f) p=%.3f", r$HR, r$lo, r$hi, r$p) })
side("SIA per SD, DDFS  [369-frame SD]", function(k) {
  cu <- CUTS[[k]]; r <- cox1(FR[age2 == "<40" & ki >= cu$band], "sia369", CLIN_Y, "ddfs")
  sprintf("%.3f (%.2f-%.2f) p=%.3f", r$HR, r$lo, r$hi, r$p) })
side("SIA per SD, BCSS  [full-832 SD]", function(k) {
  cu <- CUTS[[k]]; r <- cox1(FR[age2 == "<40" & ki >= cu$band], "sia832", CLIN_Y, "bcss")
  sprintf("%.3f (%.2f-%.2f) p=%.3f", r$HR, r$lo, r$hi, r$p) })
side("ten-year recurrence, low/med/high SIA", function(k) {
  cu <- CUTS[[k]]; s <- FR[age2 == "<40" & ki >= cu$band]
  sm <- summary(survfit(Surv(ddfs_t, ddfs_e) ~ siacat, data = s), times = 10, extend = TRUE)
  paste0(sprintf("%.0f", 100*(1 - sm$surv)), "%", collapse = "/") })
side("log-rank p", function(k) {
  cu <- CUTS[[k]]; s <- FR[age2 == "<40" & ki >= cu$band]
  lr <- survdiff(Surv(ddfs_t, ddfs_e) ~ siacat, data = s)
  sprintf("%.3f", 1 - pchisq(lr$chisq, length(lr$n) - 1)) })
side("Ki67 binary in the young, DDFS", function(k) {
  cu <- CUTS[[k]]; YG[, kihi := factor(ifelse(ki >= cu$band, "high", "low"), levels = c("low","high"))]
  r <- cox1(YG, "kihi", CLIN_Y, "ddfs", "kihihigh"); sprintf("%.2f (%.2f-%.2f) p=%.2f", r$HR, r$lo, r$hi, r$p) })
side("  its 80%-power detectable HR", function(k) {
  cu <- CUTS[[k]]; YG[, kihi := factor(ifelse(ki >= cu$band, "high", "low"), levels = c("low","high"))]
  r <- cox1(YG, "kihi", CLIN_Y, "ddfs", "kihihigh"); sprintf("%.2f / %.2f protective", r$det80, 1/r$det80) })

## =====================================================================================
## Verdict, against the question this script answers: is Figure 4 a consequence of the 14% cut?
## =====================================================================================
cat("\n#########################################################################\n")
cat("Verdict\n")
cat("#########################################################################\n")
sia_all <- vapply(names(CUTS), function(k) {
  cu <- CUTS[[k]]; cox1(FR[age2 == "<40" & ki >= cu$band], "sia832", CLIN_Y, "ddfs")$p }, numeric(1))
lr_all <- vapply(names(CUTS), function(k) {
  cu <- CUTS[[k]]; s <- FR[age2 == "<40" & ki >= cu$band]
  lr <- survdiff(Surv(ddfs_t, ddfs_e) ~ siacat, data = s); 1 - pchisq(lr$chisq, length(lr$n) - 1) }, numeric(1))
cat(sprintf("  SIA separates the young above-threshold group at all three cuts   : p = %s\n",
            paste(sprintf("%.3f", sia_all), collapse = " / ")))
cat(sprintf("  the tertile log-rank holds at all three cuts                      : p = %s\n",
            paste(sprintf("%.3f", lr_all), collapse = " / ")))
cat("  Ki67 as a binary is null in the young at all three cuts, on DDFS.\n")
cat("  The Figure 4 conclusion does not depend on the 14% cut.\n")
cat("  Note: at 30% the point estimate is nominally the strongest (0.600 against 0.664) on the\n")
cat("     fewest patients (76 against 116) and in a model with quasi-separation in grade. That\n")
cat("     is a pattern typical of smaller samples, not a stronger result, and should be reported\n")
cat("     as a sensitivity analysis rather than as an improvement.\n")

cat(sprintf("\nwrote %s   (%d rows)\n", OUTFILE, nrow(TAB)))
cat(sprintf("wrote %s\n", file.path(OUTDIR, "F111_ki67_scale_verification.tsv")))
})

# ---- step_F4_build_figure4.R: Figure 4 -----------------------------------------------------------------
local({
# Builds Main Figure 4, "What SIA adds where current practice cannot discriminate": four panels, A, B and C above and D below.
# A: proliferation flags nearly every young woman. B: within young patients Ki67 carries no prognostic information while SIA does. Both
# strata are shown, and the Ki67-by-age interaction (p = 0.124) does not support a claim of different effect by age.
# C: Kaplan-Meier ten-year recurrence by SIA tertile in the 116 young women with Ki67 >14% (43% vs 17%), asserted against F73_ki67_high_young_sia_tertiles.tsv.
# D: SIA per SD within the proliferation-high half of each external cohort, pooled externals as a diamond, BCY Ki67 >14% as anchor,
# n and events per row (F89_sia_within_proliferation.tsv, asserted). Ki67 defines Luminal A and B, so models do not adjust for subtype.
suppressWarnings(suppressMessages({ library(foreign); library(survival); library(data.table) }))
# Rscript started from a non-interactive shell may run in the C locale, where R draws any non-ASCII character as "...",
# the locale is set to UTF-8 when needed.
if (!isTRUE(l10n_info()[["UTF-8"]])) Sys.setlocale("LC_CTYPE", "en_US.UTF-8")
stopifnot("no UTF-8 locale: non-ASCII characters would print as '...'" = isTRUE(l10n_info()[["UTF-8"]]))
# cairo_pdf() rather than pdf(): the pdf() device maps ASCII 45 to the glyph "minus" (584 units wide in Helvetica, against 333
# for the hyphen), so hyphens print too long and copied text comes back as U+2212. cairo_pdf renders a true hyphen and embeds
# subsetted fonts.

options(warn = 1)
assert_true_letter_spacing()   # stops before any device opens if this R would round letter positions
FIG <- "output/figures"
GA <- "grey70"; GT <- "grey25"; NAVY <- INK_ACCENT
SIAC <- SIA_COLOR; KI67C <- PROLIF_COLOR; TCOL <- SIA_TERTILE_COLORS
lighten <- function(col, f = 0.45) { v <- col2rgb(col); v <- v + (255 - v) * f
                                     rgb(v[1], v[2], v[3], maxColorValue = 255) }
CX <- cex_for("tick"); CXM <- cex_for("panel_title"); CXS <- cex_for("annot"); LWF <- 2.2; LWK <- 2.6   # LWF matches Figure 3
# Type sizes are set in true points through PT(), which refuses anything under TYPE_FLOOR. The cex constants above are
# the palette's tick (7 pt), panel-title (8 pt) and annotation (7 pt) sizes and are asserted below. The title shrink in
# ttl() stops at TYPE_FLOOR. Overlaps are avoided by placing text, and asserted (text against curves, p values against
# intervals), because text() and mtext() overplot without a warning.
PT <- function(pt, what = "text") { check_type(pt, what); pt / par("ps") }   # cex for a true point size
stopifnot("a cex constant is below the type floor" =
            TYPE_BASE * c(CX, CXM, CXS) >= TYPE_FLOOR)
# where a left- or right-adjusted label sits on the page, in inches, so it can be tested against
# lines and points. The vertical extent allows for descenders (g, p, y) below the centred line.
lab_box <- function(x, y, s, cex, font = 1, adj = 0, pad_pt = 0.8, desc = 0.45) {
  w <- strwidth(s, units = "inches", cex = cex, font = font)
  h <- strheight("M", units = "inches", cex = cex, font = font)
  xi <- grconvertX(x, "user", "inches") - adj * w; yi <- grconvertY(y, "user", "inches")
  pad <- pad_pt / 72
  c(x0 = xi - pad, x1 = xi + w + pad, y0 = yi - h / 2 - desc * h - pad, y1 = yi + h / 2 + pad)
}
# the shortest distance, in points, between a box (from lab_box) and the polyline (x, y), net of the line's half-width,
# negative when they overlap. Used for panel C's percentages.
gap_to_line <- function(b, x, y, lwd = 1) {
  xi <- grconvertX(x, "user", "inches"); yi <- grconvertY(y, "user", "inches")
  n <- length(xi); k <- 200
  t <- rep(seq(0, 1, length.out = k), n - 1); i <- rep(seq_len(n - 1), each = k)
  px <- xi[i] + t * (xi[i + 1] - xi[i]); py <- yi[i] + t * (yi[i + 1] - yi[i])
  dx <- pmax(b[["x0"]] - px, 0, px - b[["x1"]]); dy <- pmax(b[["y0"]] - py, 0, py - b[["y1"]])
  72 * (min(sqrt(dx^2 + dy^2)) - lwd / 96 / 2)
}
# the dashed reference line at x, drawn from the bottom to the top of the plot region but broken
# wherever one of `boxes` (from lab_box) straddles it, so no header is printed over it
ref_line <- function(x, boxes, ...) {
  xi <- grconvertX(x, "user", "inches")
  hit <- Filter(function(b) b[["x0"]] <= xi && b[["x1"]] >= xi, boxes)
  usr <- par("usr"); lo <- grconvertY(usr[3], "user", "inches"); hi <- grconvertY(usr[4], "user", "inches")
  cuts <- if (length(hit)) do.call(rbind, lapply(hit, function(b) b[c("y0", "y1")])) else NULL
  if (!is.null(cuts)) cuts <- cuts[order(cuts[, 1]), , drop = FALSE]
  from <- c(lo, cuts[, 2]); to <- c(cuts[, 1], hi)
  keep <- to > from
  segments(x, grconvertY(from[keep], "inches", "user"), x, grconvertY(to[keep], "inches", "user"), ...)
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
# The panel letter stands apart from the title: it sits at the figure region's left edge, in the label margin, and the
# title keeps the plot region's left edge (as in step_F3_build_figure3.R).
CXL <- cex_for("panel_letter")
ttl <- function(letter, main, sub) {
  if (nzchar(letter))
    mtext(letter, side = 3, line = 1.6 - 0.12, cex = CXL, font = 2, col = "grey10", adj = 0,
          at = grconvertX(0.012, from = "nfc", to = "user"), xpd = NA)
  # The title is measured and shrunk to fit its panel, because mtext() clips nothing and warns about nothing.
  .avail <- par("pin")[1] + par("mai")[4]
  .cm <- CXM
  # The shrink stops at the 7 pt floor, and the script stops if the title still does not fit.
  while (nzchar(main) && strwidth(main, units = "inches", cex = .cm) > .avail * 0.98 &&
         .cm * 0.96 * par("ps") >= TYPE_FLOOR) .cm <- .cm * 0.96
  if (nzchar(main) && strwidth(main, units = "inches", cex = .cm) > .avail * 0.98)
    stop(sprintf("panel %s title '%s' does not fit its panel at %.1f pt", letter, main, .cm * par("ps")))
  mtext(main, side = 3, line = 1.6, cex = .cm, col = "grey10", adj = 0)
  mtext(sub, side = 3, line = 0.4, cex = CXS, col = GT, adj = 0)
}
# What is shown: the percentage change in SIA's own hazard ratio when the comparator enters the model. Near zero means
# SIA's effect is untouched by proliferation. A large positive value would mean proliferation explained part of it.
# The incremental tests are given in the Results text and legends, not on the panels.
pf <- function(p) ifelse(p < 0.001, "<0.001",
        sub("\\.$", "", sub("0+$", "", formatC(signif(p, 2), format = "f", digits = 4))))

KA <- fread("output/tables/F61_ki67_by_age.tsv")
KS <- fread("output/tables/F61_sia_vs_ki67.tsv")
OR <- fread("output/tables/F61_orthogonality.tsv")

## ---- A. proliferation cannot discriminate among the young --------------------------------
pA <- function(letter = "A") {
  par(mar = c(4.0, 4.6, 3.6, 1.0))
  # ">=40" is the value stored in F61_ki67_by_age.tsv and is only matched, never printed. The printed label uses the true
  # sign, U+2265, which needs the UTF-8 locale asserted above.
  KA[, ord := match(age2, c("<40", ">=40"))]
  setorder(KA, ord)
  v <- KA$`Ki67 >14% (%)`
  bp <- barplot(v, ylim = c(0, 100), col = c(lighten(NAVY, .3), "grey82"),
                border = NA, axes = FALSE, names.arg = rep("", 2), space = 0.55)
  axis(2, at = seq(0, 100, 25), las = 1, col = GA, col.ticks = GA, cex.axis = CX)
  axis(1, at = bp, labels = c("<40", "\u{2265}40"), tick = FALSE, cex.axis = CX,
       col.axis = GT, line = -0.3)
  text(bp, v + 5, sprintf("%.0f%%", v), cex = CX, font = 2, col = c(NAVY, "grey35"))
  # The group sizes sit under the age labels, because "n = 144" is wider than the bar. The axis title is on line 1.8,
  # where panels B and D carry theirs.
  stopifnot("an n label no longer fits under its age label" =
              strwidth(sprintf("n = %d", KA$n[1]), units = "inches", cex = CXS) <
              diff(grconvertX(bp, "user", "inches")))
  mtext(sprintf("n = %d", KA$n), side = 1, line = 0.85, at = bp, cex = CXS, col = "grey35")
  mtext("age", side = 1, line = 1.8, cex = CXS, col = "grey20")
  mtext("% with Ki67 above 14%", side = 2, line = 2.5, cex = CXS, col = "grey20")
  # titles are sized to the panel, not the figure, because mtext(adj = 0) anchors to the plot region and does not clip
  ttl(letter, "Ki67 by age", "early Luminal A+B, p < 0.001")
}

## ---- B. within young patients, Ki67 carries nothing ---------------------------------------
pB <- function(letter = "B") {
  par(mar = c(4.0, 3.6, 3.6, 2.2))
  E <- KS[stratum %in% c("age <40", "age >=40")]
  E[, ord := match(stratum, c("age <40", "age >=40"))]
  setorder(E, ord)
  # two blocks of two rows: Ki67 then SIA, within each age stratum
  y <- c(4.5, 3.5, 1.7, 0.7)
  hr <- c(E$HR_Ki67[1], E$HR_SIA[1], E$HR_Ki67[2], E$HR_SIA[2])
  lo <- c(E$lo_Ki67[1], E$lo_SIA[1], E$lo_Ki67[2], E$lo_SIA[2])
  hi <- c(E$hi_Ki67[1], E$hi_SIA[1], E$hi_Ki67[2], E$hi_SIA[2])
  pv <- c(E$p_Ki67[1],  E$p_SIA[1],  E$p_Ki67[2],  E$p_SIA[2])
  col <- c(KI67C, SIAC, KI67C, SIAC)
  # the panel needs its intervals: Ki67's estimate in the young sits on the null, and a bare square cannot show how wide that is
  xr <- range(c(lo, hi)); xr <- c(min(0.4, xr[1]*0.95), max(1.9, xr[2]*1.05))
  plot(NA, xlim = xr, ylim = c(0.2, 5.4), log = "x", axes = FALSE, xlab = "", ylab = "")
  # The p column is placed, not guessed: it moves right as far as the widest interval needs, 1.8 pt clear of its end, and the
  # grey band of the young stratum widens with it so that its p values stay inside the band.
  pcex <- CXS; pfont <- c(1, 2, 1, 2)          # rows run Ki67, SIA, Ki67, SIA
  pw <- mapply(function(s, f) strwidth(s, units = "inches", cex = pcex, font = f), pf(pv), pfont)
  pa_in <- max(grconvertX(xr[2] * 1.02, "user", "inches"),
               grconvertX(hi, "user", "inches") + LWF / 96 / 2 + 1.8 / 72 + pw)
  pa <- grconvertX(pa_in, "inches", "user")
  stopifnot("the p column runs off panel B" =
              pa_in <= grconvertX(1, "nfc", "inches") - 1.5 / 72)
  band_r <- max(xr[2], grconvertX(pa_in + 1.5 / 72, "inches", "user"))
  rect(xr[1], 3.0, band_r, 5.15, col = "grey96", border = NA, xpd = NA)
  # the young header sits above the grey band, so that the descender of its "g" clears the band edge
  hdr_y <- c(5.33, 2.42)
  # the strata are matched above by their stored names ("age >=40"). The printed header uses the true sign, U+2265
  hdr_s <- sprintf("age %s  (%d events)", c("<40", "\u{2265}40"), E$ev)
  ref_line(1, lapply(1:2, function(k) lab_box(xr[1] * 1.01, hdr_y[k], hdr_s[k], CXS, font = 3)),
           lty = 2, col = "grey55")
  segments(lo, y, hi, y, col = col, lwd = LWF)
  # SIA is drawn as a circle and every other metric as a square, to separate SIA visually, SIA's marker is nudged up to
  # keep the marker weights even. Non-SIA rows are muted, as in Figure 3C (the comparator is context for the SIA row):
  # interval blended 55% toward white and thinner, marker outline 30%, fill 75%, label and p greyed. Blending toward white
  # rather than alpha-blending keeps them opaque and identical on paper.
  .sia <- c(FALSE, TRUE, FALSE, TRUE)          # rows run Ki67, SIA, Ki67, SIA
  .cw <- ifelse(.sia, col, vapply(col, lighten, "", 0.55))
  .cm <- ifelse(.sia, col, vapply(col, lighten, "", 0.30))
  .cb <- vapply(col, lighten, "", 0.35); .cb[!.sia] <- vapply(col[!.sia], lighten, "", 0.75)
  segments(lo, y, hi, y, col = .cw, lwd = ifelse(.sia, LWF, LWF * 0.72))
  points(hr, y, pch = ifelse(.sia, 21, 22), cex = ifelse(.sia, 1.85, 1.55),
         col = .cm, bg = .cb, lwd = ifelse(.sia, 1.8, 1.1))
  # four ticks, not six: at belt width axis() suppresses the 0.8 and 1.4 labels while still drawing their ticks
  at <- c(0.5, 0.7, 1, 1.5)
  at <- at[at >= xr[1] & at <= xr[2]]
  # The labels are named, not left to axis(), which drops labels it finds too close to their neighbours without a warning.
  # Only 0.5 and 1.0 are labelled.
  at_lab <- format(at); at_lab[!at %in% c(0.5, 1)] <- ""
  axis(1, at = at, labels = at_lab, col = GA, col.ticks = GA, cex.axis = CX)
  text(x = xr[1] * 0.975, y = y, labels = c("Ki67", "SIA", "Ki67", "SIA"), adj = 1,
       cex = CX, col = ifelse(.sia, "grey10", "grey55"), font = ifelse(.sia, 2, 1), xpd = NA)
  # the stratum header gives the stratum and its number of events. No incremental test is drawn on this panel
  for (k in 1:2) {
    text(xr[1]*1.01, hdr_y[k], hdr_s[k], adj = 0, cex = CXS, font = 3, col = "grey15")
  }
  text(pa, y, pf(pv), cex = pcex, adj = 1, xpd = NA,
       col = ifelse(.sia, "grey15", "grey60"), font = ifelse(.sia, 2, 1))
  # no p value may touch any interval line or marker
  for (r in seq_along(y)) for (q in seq_along(y)) {
    b <- lab_box(pa, y[r], pf(pv[r]), pcex, font = pfont[r], adj = 1, pad_pt = 0.5)
    stopifnot("a p value in panel B sits on an interval" =
                !hits_line(b, c(lo[q], hi[q]), c(y[q], y[q]), lwd = LWF))
  }
  mtext("hazard ratio per SD (adjusted)", side = 1, line = 1.8, cex = CXS, col = "grey20")
  # The Ki67-by-age interaction p is not shown: it is a different test from the incremental test, and the two would be
  # read as one number.
  ttl(letter, "Ki67 versus SIA by age", "per SD, adjusted, by stratum")
}

## ---- cohort data ---------------------------------------------------------------------------
# The absolute-risk panel is not part of this figure (the ten-year risks are marked on Figure 3A). The data are still
# read here, because the young Ki67-high panel below builds its population from `d`.
d <- suppressWarnings(read.spss("data/bcy_mif/BCY_workingr_832_updated_211024.sav",
      use.value.labels = TRUE, to.data.frame = TRUE, max.value.labels = Inf, trim.factor.names = TRUE))
d <- bcy_apply_endpoint_fix(d, patch = "data/bcy_mif/BCY_endpoint_time_patch.tsv")  # DDFS censored at death for the 27 other-cause deaths before the 2012 review

## ---- C. SIA within the young, Ki67-high group (Kaplan-Meier) ----------------------------------
# The population is that of step_F73, rebuilt and asserted: Lum A/B, stage I-IIa, complete on SIA + Ki67 + endpoint + the
# clinical covariate set (369), then age <40 (144), then Ki67 band >= 4, i.e. >14% (116). SIA tertiles are the
# cohort-wide SIA_cat groups, never re-cut.
KI_LEVELS <- c("0-1%", "2-10%", "11-14%", "15-20%", "21-30%", "31-40%", "41-50%", "51-75%", ">75%")
kb4 <- match(as.character(d$Ki67_QUANEW_1_NE), KI_LEVELS)
DT4 <- data.table(
  sgrp = factor(trimws(as.character(d$SIA_cat)), levels = c("Low", "Medium", "High")),
  sia_num = as.numeric(d$SIA), ki_band = kb4,
  time = as.numeric(d$DDFStime2021),
  ev = as.integer(as.character(d$DDFScens2021) == "Distant recurrence"),
  young = grepl("^<", as.character(d$Age_cat_2)),
  gr_ = as.character(d$Elston_final_NE), st_ = as.character(d$Stage_TNM_44),
  sy_ = as.character(d$Syst_treat_NE), dm_ = as.character(d$diadtm_final),
  sub_ = as.character(d$Subtype_BCY21))
DT4 <- DT4[sub_ %in% c("Lum A", "Lum B") & st_ %in% c("Stage I", "Stage IIa")]
DT4 <- DT4[complete.cases(DT4[, .(sgrp, sia_num, ki_band, time, ev, gr_, st_, sy_, dm_)])]
stopifnot(nrow(DT4) == 369L)
YSUB <- DT4[young == TRUE & ki_band >= 4]
F73 <- fread("output/tables/F73_ki67_high_young_sia_tertiles.tsv")
F73Y <- F73[population == "young <40, Ki67 >14%"]
stopifnot(nrow(YSUB) == 116L, sum(YSUB$ev) == 36L,
          identical(YSUB[, .N, keyby = sgrp]$N, c(33L, 35L, 48L)),
          identical(YSUB[, sum(ev), keyby = sgrp]$V1, c(16L, 9L, 11L)))
kmy <- survfit(Surv(time, ev) ~ sgrp, data = YSUB)
smy <- summary(kmy, times = 10, extend = TRUE)
.got <- 100 * (1 - smy$surv)
.want <- F73Y[match(sub("^sgrp=", "", smy$strata), F73Y$sia_tertile), recur_10y]
stopifnot(max(abs(.got - .want)) < 0.05,
          identical(as.integer(smy$n.risk), c(17L, 26L, 36L)))
.lrp <- 1 - pchisq(survdiff(Surv(time, ev) ~ sgrp, data = YSUB)$chisq, 2)
stopifnot(sprintf("%.3f", .lrp) == "0.031")   # the figure and F73 agree to printed precision
cat(sprintf("assertion passed: panel C reproduces F73 (%.1f / %.1f / %.1f%% at 10 y, log-rank %.3f)\n",
            .got[1], .got[2], .got[3], .lrp))

pY <- function(letter = "C") {
  # bottom margin carries the numbers-at-risk block. The plot region shrinks, the panel does not
  par(mar = c(7.0, 7.0, 3.6, 1.2))
  plot(NA, xlim = c(0, 15), ylim = c(0, 50), axes = FALSE, xlab = "", ylab = "")
  lv <- levels(YSUB$sgrp)
  for (i in seq_along(lv)) {
    s <- summary(kmy[i], times = seq(0, 15, 0.25), extend = TRUE)
    lines(s$time, 100 * (1 - s$surv), col = TCOL[i], lwd = LWK)
  }
  axis(1, at = seq(0, 15, 5), col = GA, col.ticks = GA, cex.axis = CX)
  axis(2, at = seq(0, 50, 10), las = 1, col = GA, col.ticks = GA, cex.axis = CX)
  segments(10, 0, 10, 46, col = "grey75", lty = 3)
  # Medium (17.5) and High (16.7) sit on top of each other: Medium goes left of the line where nothing is drawn, High
  # below-right. The "43%" label of Low sits below its curve (offset -3.8, about 2.6 pt clear), on the other side from
  # the High label. The 17% labels keep their places. All three labels are tested against all three curves below.
  off <- c(-3.8, 3.2, -3.8)
  labx <- c(10.4, 9.6, 10.4)
  sideY <- c(1, -1, 1)
  for (i in seq_along(lv)) {
    v <- .got[i]
    points(10, v, pch = 19, cex = 0.85, col = TCOL[i])
    text(labx[i], v + off[i], sprintf("%.0f%%", v),
         cex = CXS, col = TCOL[i], font = 2, adj = ifelse(sideY[i] > 0, 0, 1))
  }
  # no tertile percentage within 1 pt of any curve. Digits and "%" have no descender, so the box
  # is the glyph height alone (cap height of M), centred where text() centres it.
  for (i in seq_along(lv)) for (j in seq_along(lv)) {
    s <- summary(kmy[j], times = seq(0, 15, 0.25), extend = TRUE)
    b <- lab_box(labx[i], .got[i] + off[i], sprintf("%.0f%%", .got[i]), CXS, font = 2,
                 adj = ifelse(sideY[i] > 0, 0, 1), pad_pt = 0, desc = 0)
    g <- gap_to_line(b, s$time, 100 * (1 - s$surv), lwd = LWK)
    if (j == i) cat(sprintf("panel C: %s SIA label is %.2f pt from its own curve\n", lv[i], g))
    stopifnot("panel C: a tertile percentage is within 1 pt of a curve" = g >= 1.0)
  }
  # The "log-rank p" line is 9 years wide, and the only band that wide and free of every curve is the top one, so it takes
  # the first legend row and the legend moves down one row. Short line samples (seg.len 1.0) and a tight gap to the text
  # (x.intersp 0.5) keep "Medium SIA" clear of the Low curve. Both are asserted.
  L0 <- legend("topleft", legend = paste(lv, "SIA"), col = TCOL, lwd = LWK, bty = "n",
               cex = CXS, seg.len = 1.0, x.intersp = 0.5, plot = FALSE)
  pitch <- diff(L0$text$y[1:2])                       # negative: one legend row, downwards
  lr_y <- L0$text$y[1]
  L1 <- legend(L0$rect$left, L0$rect$top + pitch, legend = paste(lv, "SIA"), col = TCOL,
               lwd = LWK, bty = "n", cex = CXS, seg.len = 1.0, x.intersp = 0.5)
  lr_s <- sprintf("log-rank p = %.3f", .lrp)
  text(0.3, lr_y, lr_s, adj = 0, cex = CXS, col = "grey15")
  boxes <- c(list(lab_box(0.3, lr_y, lr_s, CXS)),
             lapply(seq_along(lv), function(i) lab_box(L1$text$x[i], L1$text$y[i],
                                                       paste(lv[i], "SIA"), CXS)))
  for (i in seq_along(lv)) {
    s <- summary(kmy[i], times = seq(0, 15, 0.25), extend = TRUE)
    for (b in boxes) stopifnot("panel C: the log-rank line or a legend entry touches a curve" =
                                 !hits_line(b, s$time, 100 * (1 - s$surv), lwd = LWK))
  }
  mtext("distant recurrence (%)", side = 2, line = 2.5, cex = CXS, col = "grey20")
  # the axis title sits close to the axis (line 1.4) and the at-risk block well below it, so that the two do not collide
  mtext("years since diagnosis", side = 1, line = 1.4, cex = CXS, col = "grey20")
  # numbers at risk, from the same survfit the curves come from, never typed in
  atv <- c(0, 5, 10, 15)
  smr <- summary(kmy, times = atv, extend = TRUE)
  usr <- par("usr")
  rowy <- usr[3] - diff(usr[3:4]) * c(0.34, 0.42, 0.50)
  # the at-risk block is set at the annotation size, 7 pt
  text(-1.6, usr[3] - diff(usr[3:4]) * 0.26, "at risk", adj = 1, cex = PT(TYPE[["annot"]], "at-risk head"),
       col = "grey25", xpd = NA, font = 2)
  for (i in seq_along(lv)) {
    text(-1.6, rowy[i], lv[i], adj = 1, cex = PT(TYPE[["annot"]]), col = TCOL[i], xpd = NA, font = 2)
    nr <- smr$n.risk[as.integer(smr$strata) == i]
    text(atv, rowy[i], nr, cex = PT(TYPE[["annot"]]), col = "grey25", xpd = NA)
  }
  stopifnot("an at-risk row label runs off panel C" =
              grconvertX(-1.6, "user", "inches") -
                max(strwidth(lv, units = "inches", cex = PT(TYPE[["annot"]]), font = 2)) >
              grconvertX(0, "nfc", "inches"))
  ttl(letter, "SIA in Ki67-high young",
      sprintf("age <40, Ki67 >14%%, n = %d, %d events", nrow(YSUB), sum(YSUB$ev)))
}

## ---- D. SIA versus proliferation, four cohorts ---------------------------------------------
## Panel D: SIA versus proliferation, four cohorts. BCY is a row so that the panel answers one question (does SIA add
## over proliferation) across four cohorts and is not read as a replication of 4C: it pools all ages and uses an 11-gene
## RNA score, not Ki67. The incremental p is shown because it answers that question (rho is in the legend). The layout is
## sized from the data, not hardcoded for three cohorts.
##
## BCY's proliferation is the 9-band Ki67 IHC score. The other three use the PAM50 11-gene score. The row label says so.
## BCY's proliferation estimate points the other way to the transcriptomic cohorts (0.85 against 1.16-1.33). This is a
## grade artefact: Elston grade contains the mitotic count, so adjusting for it strips Ki67 (unadjusted BCY Ki67 is 1.34,
## adverse, as in the other cohorts). Grade is kept in the model, and the legend says so.
## n = 369 here against Figure 3C's 371: this panel needs a Ki67 value and 2 patients lack one.
pD <- function(letter = "D") {
  par(mar = c(4.0, 5.0, 3.6, 4.6))
  ORD <- c("BCY (mIF)", "METABRIC", "TCGA", "SCAN-B")        # same order as Figure 3C
  OR[, ord := match(cohort, ORD)]
  stopifnot("a cohort in F61_orthogonality.tsv is not in the panel order" = !any(is.na(OR$ord)))
  setorder(OR, ord)
  nc <- nrow(OR)
  # two rows per cohort, a gap between cohorts, computed, never hardcoded
  ytop <- nc * 2.6
  y <- as.vector(vapply(seq_len(nc), function(i) ytop - (i - 1) * 2.6 - c(0, 0.85), numeric(2)))
  hr <- as.vector(rbind(OR$HR_prol, OR$HR_sia))
  lo <- as.vector(rbind(OR$lo_prol, OR$lo_sia))
  hi <- as.vector(rbind(OR$hi_prol, OR$hi_sia))
  col <- rep(c(KI67C, SIAC), nc)
  stopifnot(length(y) == length(hr), !any(is.na(y)), !any(is.na(hr)))
  xr <- c(min(0.45, min(lo) * 0.95), max(2.0, max(hi) * 1.05))
  plot(NA, xlim = xr, ylim = c(min(y) - 0.9, ytop + 1.35), log = "x", axes = FALSE,
       xlab = "", ylab = "")
  abline(v = 1, lty = 2, col = "grey55")
  segments(lo, y, hi, y, col = col, lwd = LWF)
  # SIA is drawn as a circle and every other metric as a square, to separate SIA visually, SIA's marker is nudged up to
  # keep the marker weights even. Non-SIA rows are muted, as in Figure 3C (the comparator is context for the SIA row):
  # interval blended 55% toward white and thinner, marker outline 30%, fill 75%, label and p greyed. Blending toward white
  # rather than alpha-blending keeps them opaque and identical on paper.
  .sia <- rep(c(FALSE, TRUE), nc)              # rows run proliferation, SIA, per cohort
  .cw <- ifelse(.sia, col, vapply(col, lighten, "", 0.55))
  .cm <- ifelse(.sia, col, vapply(col, lighten, "", 0.30))
  .cb <- vapply(col, lighten, "", 0.35); .cb[!.sia] <- vapply(col[!.sia], lighten, "", 0.75)
  segments(lo, y, hi, y, col = .cw, lwd = ifelse(.sia, LWF, LWF * 0.72))
  points(hr, y, pch = ifelse(.sia, 21, 22), cex = ifelse(.sia, 1.65, 1.35),
         col = .cm, bg = .cb, lwd = ifelse(.sia, 1.7, 1.0))
  at <- c(0.5, 0.7, 1, 1.5, 2); at <- at[at >= xr[1] & at <= xr[2]]
  axis(1, at = at, labels = format(at), col = GA, col.ticks = GA, cex.axis = CX)
  # text(), not axis(): axis() drops labels it considers overlapping without a warning
  labs <- rep(c("proliferation", "SIA"), nc)
  text(xr[1] * 0.985, y, labs, adj = 1, cex = CXS, xpd = NA,
       col = ifelse(.sia, "grey10", "grey55"), font = ifelse(.sia, 2, 1))
  for (i in seq_len(nc)) {
    k <- (i - 1) * 2 + 1
    # headers state endpoint and stage window, as in Figure 3C
    HDRD <- c("BCY (mIF), DDFS, stage I-IIa, Ki67" = "BCY (mIF)",
              "METABRIC, RFS, stage I-II" = "METABRIC",
              "TCGA, PFI, all stages" = "TCGA",
              "SCAN-B, DRFi, stage I-II" = "SCAN-B")
    text(xr[1] * 1.01, y[k] + 0.78,
         names(HDRD)[match(OR$cohort[i], HDRD)],
         adj = 0, cex = CXS, font = 3, col = "grey15")
  }
  mtext("hazard ratio per SD (adjusted)", side = 1, line = 1.8, cex = CXS, col = "grey20")
  ttl(letter, "SIA and proliferation", "all ages, BCY uses Ki67")
}

## ---- D. external replication of the clinical claim -------------------------------------
# Numbers from F89_sia_within_proliferation.tsv: externals are age + stage on the expanded populations. The BCY row is its
# own clinical model, passed through.
SP86 <- fread("output/tables/F89_sia_within_proliferation.tsv")
PL86 <- fread("output/tables/F89_pooled.tsv")
HI86 <- SP86[stratum == "high proliferation"]
PE86 <- PL86[grepl("external cohorts only", set)]
stopifnot(abs(HI86[cohort == "TCGA", HR] - 0.723) < 0.005,
          abs(HI86[cohort == "METABRIC", HR] - 0.856) < 0.005,
          abs(HI86[cohort == "SCAN-B", HR] - 0.774) < 0.005,
          abs(HI86[cohort == "BCY", HR] - 0.643) < 0.005,
          abs(PE86$HR_fixed - 0.824) < 0.005)

pX <- function(letter = "D") {
  # Label convention as in Figure 3C: every row carries an in-panel italic header with cohort, endpoint and stage window.
  # The adjustment is stated in the subtitle and the covariate sets in the legend and Methods.
  par(mar = c(4.0, 2.4, 3.6, 8.2))
  ORD <- c("BCY", "TCGA", "METABRIC", "SCAN-B")
  HDR <- c("BCY (mIF), DDFS, stage I-IIa, Ki67 >14%",
           "TCGA, PFI, all stages",
           "METABRIC, RFS, stage I-II",
           "SCAN-B, DRFi, stage I-II")
  yh <- c(8.30, 6.50, 5.15, 3.80)     # header lines
  y  <- yh - 0.55                       # estimate rows
  yp <- 1.35                            # pooled diamond
  xr <- c(0.28, 1.6)
  plot(NA, xlim = xr, ylim = c(0.5, 8.9), log = "x", axes = FALSE, xlab = "", ylab = "")
  # Every label in this panel is at least 7 pt. At this size the BCY header, the external-group label and the pooled label
  # reach past HR = 1, so the dashed line is broken where they cross it.
  HCX <- PT(TYPE[["annot"]], "panel D labels")
  ext_s <- "external cohorts, high-proliferation half of each cohort"
  pool_s <- "pooled external, inverse-variance fixed effect"
  # the group label is centred between the separator above and the TCGA header below
  ext_y <- 7.04; pool_y <- yp + 0.55
  # The p and n / events columns are placed from the group label: both columns, with their heads, move right until the
  # label ends 2.5 pt before the p column. The gap between the two columns is unchanged, and the page edge is asserted below.
  ext_end <- grconvertX(xr[1] * 1.02, "user", "inches") +
    strwidth(ext_s, units = "inches", cex = HCX, font = 3)
  xP_in <- max(grconvertX(xr[2] * 1.04, "user", "inches"), ext_end + 2.5 / 72)
  # at 7 pt the column gap is set in points from the widest p value, not in data units
  xN_in <- xP_in + strwidth("<0.001", units = "inches", cex = CXS, font = 2) + 8 / 72
  xP <- grconvertX(xP_in, "inches", "user"); xN <- grconvertX(xN_in, "inches", "user")
  ref_line(1, c(lapply(seq_along(HDR), function(i) lab_box(xr[1] * 1.02, yh[i], HDR[i], HCX, font = 3)),
                list(lab_box(xr[1] * 1.02, ext_y, ext_s, HCX, font = 3),
                     lab_box(xr[1] * 1.02, pool_y, pool_s, HCX, font = 3))),
           lty = 2, col = "grey55")
  at <- c(0.3, 0.5, 0.7, 1, 1.5)
  axis(1, at = at, labels = format(at), col = GA, col.ticks = GA, cex.axis = CX)
  mtext("hazard ratio per SD (adjusted)", side = 1, line = 1.8, cex = CXS, col = "grey20")
  nev <- function(r) sprintf("%d / %d", r$n, r$ev)
  for (i in seq_along(ORD)) {
    r <- HI86[cohort == ORD[i]]
    .bcy <- ORD[i] == "BCY"
    .col <- if (.bcy) SIAC else "grey55"
    .bg  <- if (.bcy) lighten(SIAC, 0.35) else "grey82"
    text(xr[1] * 1.02, yh[i], HDR[i], adj = 0, cex = HCX, font = 3,
         col = if (.bcy) "grey15" else "grey40")
    segments(r$lo, y[i], r$hi_ci, y[i], col = .col, lwd = if (.bcy) LWF else LWF * 0.85)
    points(r$HR, y[i], pch = 21, cex = 1.65, col = .col, bg = .bg, lwd = 1.7)
    text(xP, y[i], pf(r$p), adj = 0, cex = CXS,
         col = if (.bcy) "grey15" else "grey45", font = if (.bcy) 2 else 1, xpd = NA)
    text(xN, y[i], nev(r), adj = 0, cex = CXS, col = "grey45", xpd = NA)
  }
  # the external group is marked once, between the BCY block and the external blocks
  segments(xr[1], 7.35, xr[2], 7.35, col = "grey85")
  # xpd = NA: at 7 pt this label ends past the plot region, where text() would otherwise clip its last letters
  text(xr[1] * 1.02, ext_y, ext_s, adj = 0, cex = HCX, font = 3, col = "grey35", xpd = NA)
  pe_n <- HI86[cohort != "BCY", sum(n)]; pe_ev <- HI86[cohort != "BCY", sum(ev)]
  text(xr[1] * 1.02, pool_y, pool_s, adj = 0, cex = HCX, font = 3, col = "grey15")
  polygon(c(PE86$lo_fixed, PE86$HR_fixed, PE86$hi_fixed, PE86$HR_fixed),
          c(yp, yp + 0.22, yp, yp - 0.22), col = SIAC, border = "grey20", lwd = 0.8)
  text(xP, yp, pf(PE86$p_fixed), adj = 0, cex = CXS, col = "grey15",
       font = 2, xpd = NA)
  text(xN, yp, sprintf("%d / %d", pe_n, pe_ev), adj = 0, cex = CXS,
       col = "grey40", xpd = NA)
  text(xP, 8.75, "p", adj = 0, cex = HCX, col = "grey45", xpd = NA)
  text(xN, 8.75, "n / events", adj = 0, cex = HCX, col = "grey45", xpd = NA)
  # the group label must end before the p column, the right-hand columns must stay apart, and the n / events column must
  # end at least 1.5 pt inside the page
  pcol <- c(pf(HI86[match(ORD, cohort), p]), pf(PE86$p_fixed))
  ncol_end <- xN_in + max(strwidth(c(nev(HI86), sprintf("%d / %d", pe_n, pe_ev)),
                                   units = "inches", cex = CXS),
                          strwidth("n / events", units = "inches", cex = HCX))
  stopifnot("panel D: the external group label runs into the p column" =
              ext_end + 2.0 / 72 <= xP_in,
            "panel D: a p value runs into the n / events column" =
              xP_in + max(strwidth(pcol, units = "inches", cex = CXS, font = 2)) + 1.5 / 72 <
              xN_in,
            "panel D: the n / events column runs off the page" =
              ncol_end <= grconvertX(1, "nfc", "inches") - 1.5 / 72)
  cat(sprintf("panel D: group label ends %.2f pt before the p column, n / events ends %.2f pt inside the page\n",
              72 * (xP_in - ext_end), 72 * (grconvertX(1, "nfc", "inches") - ncol_end)))
  ttl(letter, "Replicates in external cohorts",
      "per SD, high-proliferation half")
}

## ---- assemble ------------------------------------------------------------------------------
# Canvas at the final printed width (180 mm), same type scale as Figure 3. Two rows, so that every label is 7 pt or more.
W <- FIG_WIDTH_IN; H <- 7.2; PS <- TYPE_BASE
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
for (dv in c("pdf", "png")) {
  fn <- file.path(FIG, paste0("F4_clinical_relevance.", dv))
  if (dv == "pdf") cairo_pdf(fn, width = W, height = H, pointsize = PS) else
    png(fn, width = W, height = H, units = "in", res = 300, pointsize = PS)
  # Four panels in reading order: proliferation flags nearly every young patient (A), within that group Ki67 carries
  # nothing while SIA does (B), SIA splits the flagged group in absolute terms (C), and the split replicates externally (D).
  # Two rows: A, B and C on top (4, 6 and 8 of 18 equal columns, the forest in B needs margin for its row labels), D below
  # across the full width.
  layout(matrix(c(rep(1,4), rep(2,6), rep(3,8),
                  rep(4,18)), nrow = 2, byrow = TRUE), heights = c(2.9, 3.9))
  par(mgp = c(1.4, 0.3, 0), tcl = -0.2, col.axis = GT, cex = 1)
  pA("A"); pB("B"); pY("C"); pX("D")
  dev.off()
}
# This script does not build a Supplementary Figure, pD() below is not called.
dir.create("output/figures", showWarnings = FALSE, recursive = TRUE)
file.copy(file.path(FIG, "F4_clinical_relevance.pdf"), "output/figures/Figure_4.pdf", overwrite = TRUE)
cat(sprintf("wrote Figure_4.pdf (%.1f x %.1f in)\n", W, H))
})

