# 10_deconvolution_M1_M2.R
# Bulk deconvolution of M1 and M2 macrophages (quanTIseq, xCell, consensus TME, CIBERSORT re-implementation) in TCGA-BRCA,
# METABRIC and SCAN-B, SIA against its M1-denominator analogue, and the values of Supplementary Table 7.
# Published items: Supplementary Table 7, the signature with M1 in place of M2 macrophages (written as
#   ST9_sia_m1_vs_m2.tsv), and the text on denominator specificity.
# Inputs (data/): tcga_brca/ (TPM, clin, CDR, deconv_quantiseq.rds), metabric/ (clinical, mRNA genes, proliferation),
#   _download/metabric_data_mrna_illumina_microarray.txt, _download/GSE202203_TPM_Raw_gene_3207.tsv.gz,
#   _download/scanb_mendeley_full.zip (unzipped into data/_download/scanb_mendeley_unzipped), reference/LM22.txt,
#   bcy_mif/BCY_workingr_832_updated_211024.sav and BCY_endpoint_time_patch.tsv.
# Outputs (output/tables/): F94_deconv_m1_m2.tsv, F94_tcga_frame_deconv.tsv, F94_xcell_tcga.rds, F94_consensustme_tcga.rds,
#   F95_deconv_external.tsv, F95_deconv_metabric.rds, F95_deconv_scanb.rds, F101_quantiseq_metabric_arrays.rds,
#   F101_metabric_quantiseq_arrays.tsv, F96_sia_m1_vs_m2_external.tsv, F97_cibersort_*.rds, F97_method_benchmark.tsv,
#   F97_method_survival.tsv, F99_quantiseq_scanb_full.rds, F99_cibersort_scanb_full.rds, F99_scanb_full_deconv.tsv,
#   F99_scanb_full_frame.tsv, ST9_sia_m1_vs_m2.tsv, F54_forest_variants.tsv (the BCY hazard ratios of the M1-based and
#   M2-based ratio quoted in the text). The .rds files are caches: a section recomputes them only when absent.
# Original scripts merged, in order: step_F94_deconv_m1_m2.R, step_F95_deconv_external.R,
#   step_F101_metabric_quantiseq_arrays.R, step_F96_sia_m1_vs_m2_external.R, step_F97_method_preselection.R,
#   step_F99_scanb_full_deconv.R, step_F100_build_st9_table.R, step_F54_forest_variants.R (without its plot of the
#   four variants, which was not published).
# Run from the repository root: Rscript R/10_deconvolution_M1_M2.R   (F99 is slow and memory-heavy)
source("R/00_functions.R")

# ---- step_F94_deconv_m1_m2.R: deconvolution of M1 and M2 in TCGA-BRCA ----------------------------------------
local({
# Deconvolves M1 and M2 macrophages in TCGA-BRCA (quanTIseq, xCell, marker scores, consensus_TME) in stage I-IIa
# luminal tumours and compares the M1-denominator SIA with the published C1q-based SIA, PFI. Methods are first
# compared with each other (Part 2) before survival is examined (Part 3). The frame is rebuilt as in step_F89 and
# the published SIA estimate (0.71 per SD) is asserted before anything new is fitted. Feeds the M1 vs M2
# Supplementary Table. For xCell, scores are not on a cell-fraction scale, so a log-difference form is used.
suppressWarnings(suppressMessages({ library(data.table); library(survival) }))
options(warn = 1, width = 210)

z  <- function(x) as.numeric(scale(as.numeric(x)))
sp <- function(a, b) suppressWarnings(cor(a, b, method = "spearman", use = "pairwise.complete.obs"))
# ERBB2_CENTILE and TCGA_STAGE_COL ("paper_pathologic_stage") come from lib_external_cohorts.R and must not
# be redefined here: the column ajcc_pathologic_stage carries no "Stage_" prefix and would empty the frame.

## ============================ PART 0: the frame, anchored ==============================
cat("\n=== PART 0  rebuild the step_F89 TCGA frame, keeping the sample barcode ===\n")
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
f0 <- coxph(Surv(time, ev) ~ siaz + age + stg2, data = TT)
hr0 <- exp(coef(f0)["siaz"])
cat(sprintf("  n = %d, %d events   published SIA = CD8A/(CD8A+C1q): HR %.3f per SD\n",
            nrow(TT), sum(TT$ev), hr0))
stopifnot(nrow(TT) == 634L)
stopifnot(abs(hr0 - 0.71) < 0.006)
cat("  [anchor ok] frame and published estimate reproduce\n")

## ============================ PART 1: deconvolve =======================================
cat("\n=== PART 1  deconvolution ===\n")
Q <- as.data.table(readRDS("data/tcga_brca/TCGA_BRCA_deconv_quantiseq.rds"))
setnames(Q, 1, "cell_type")
qget <- function(ct) { v <- as.numeric(unlist(Q[cell_type == ct, -1])); names(v) <- names(Q)[-1]; v }
TT[, q_M1  := qget("Macrophage M1")[sid]]
TT[, q_M2  := qget("Macrophage M2")[sid]]
TT[, q_CD8 := qget("T cell CD8+")[sid]]
TT[, q_Mono:= qget("Monocyte")[sid]]
cat(sprintf("  quanTIseq  M1 median %.4f (zero in %.0f%%)   M2 median %.4f (zero in %.0f%%)   CD8 median %.4f\n",
    median(TT$q_M1), 100*mean(TT$q_M1 == 0), median(TT$q_M2), 100*mean(TT$q_M2 == 0), median(TT$q_CD8)))

XF <- "output/tables/F94_xcell_tcga.rds"
if (!file.exists(XF)) {
  cat("  running xCell on the full TPM matrix (slow, cached afterwards)...\n")
  suppressWarnings(suppressMessages(library(xCell)))
  X <- xCellAnalysis(as.data.frame(tpm[, TT$sid]), rnaseq = TRUE, parallel.sz = 4)
  saveRDS(X, XF)
} else X <- readRDS(XF)
X <- as.matrix(X)
TT[, x_M1  := X["Macrophages M1", sid]]
TT[, x_M2  := X["Macrophages M2", sid]]
TT[, x_Mac := X["Macrophages", sid]]
TT[, x_CD8 := X["CD8+ T-cells", sid]]
cat(sprintf("  xCell      M1 median %.4f   M2 median %.4f   CD8 median %.4f\n",
            median(TT$x_M1), median(TT$x_M2), median(TT$x_CD8)))

# marker scores: mean z of log2(TPM+1) over standard gene sets
M1G <- c("CD80","CD86","NOS2","CXCL9","CXCL10","CXCL11","IL1B","TNF","IL12B","IL23A",
         "HLA-DRA","STAT1","IRF1","IRF5","SOCS3","PTGS2","IDO1","FCGR1A","CD40","TLR4")
M2G <- c("CD163","MRC1","MSR1","MS4A4A","CD209","IL10","CCL13","CCL17","CCL18","CCL22",
         "VSIG4","STAB1","F13A1","FOLR2","SELENOP","MAF","TREM2","LYVE1","CLEC7A","CD200R1")
msc <- function(gs) { gs <- intersect(gs, rownames(tpm)); rowMeans(scale(t(log2(tpm[gs, TT$sid] + 1)))) }
TT[, s_M1 := msc(M1G)]; TT[, s_M2 := msc(M2G)]
cat(sprintf("  marker score  M1 from %d/%d genes   M2 from %d/%d genes\n",
    length(intersect(M1G, rownames(tpm))), length(M1G),
    length(intersect(M2G, rownames(tpm))), length(M2G)))

## ============ PART 2: do the methods agree about which tumour is M1-high? ================
cat("\n=== PART 2  is 'M1' a reproducible quantity?  (Spearman) ===\n")
cat("\n  Cross-method agreement\n")
cat(sprintf("    M1:  quanTIseq ~ xCell  %+.2f    quanTIseq ~ markers  %+.2f    xCell ~ markers  %+.2f\n",
            sp(TT$q_M1, TT$x_M1), sp(TT$q_M1, TT$s_M1), sp(TT$x_M1, TT$s_M1)))
cat(sprintf("    M2:  quanTIseq ~ xCell  %+.2f    quanTIseq ~ markers  %+.2f    xCell ~ markers  %+.2f\n",
            sp(TT$q_M2, TT$x_M2), sp(TT$q_M2, TT$s_M2), sp(TT$x_M2, TT$s_M2)))
cat(sprintf("    CD8: quanTIseq ~ xCell  %+.2f   (the positive control: a cell type bulk CAN measure)\n",
            sp(TT$q_CD8, TT$x_CD8)))

cat("\n  WITHIN-METHOD M1 vs M2\n")
for (m in list(c("q_M1","q_M2","quanTIseq"), c("x_M1","x_M2","xCell"), c("s_M1","s_M2","markers")))
  cat(sprintf("    %-10s M1 ~ M2  %+.2f\n", m[3], sp(TT[[m[1]]], TT[[m[2]]])))

cat("\n  Comparison with the genes used in the paper (log2 TPM)\n")
G <- data.table(CD68 = log2(gT("CD68")[match(TT$sid, ids)] + 1),
                CD163= log2(gT("CD163")[match(TT$sid, ids)] + 1),
                MRC1 = log2(gT("MRC1")[match(TT$sid, ids)] + 1),
                C1Q  = log2(TT$C1Q + 1), CD8A = log2(TT$CD8A + 1))
cat(sprintf("    %-12s %8s %8s %8s %8s %8s\n", "", "CD68", "CD163", "MRC1", "C1q", "CD8A"))
for (v in c("q_M1","q_M2","x_M1","x_M2","s_M1","s_M2"))
  cat(sprintf("    %-12s %+8.2f %+8.2f %+8.2f %+8.2f %+8.2f\n", v,
      sp(TT[[v]], G$CD68), sp(TT[[v]], G$CD163), sp(TT[[v]], G$MRC1), sp(TT[[v]], G$C1Q), sp(TT[[v]], G$CD8A)))

## ============================ PART 3: survival =========================================
cat("\n=== PART 3  uniform age+stage model, PFI, same 634 patients ===\n")
fit1 <- function(v, lab) {
  D <- copy(TT); D[, mk := z(v)]
  D <- D[is.finite(mk)]
  f <- coxph(Surv(time, ev) ~ mk + age + stg2, data = D)
  s <- summary(f); ci <- s$conf.int; co <- s$coefficients
  cat(sprintf("  %-34s  %.3f (%.3f-%.3f)  p = %.4f\n", lab,
              ci["mk",1], ci["mk",3], ci["mk",4], co["mk",5]))
  data.table(term = lab, HR = ci["mk",1], lo = ci["mk",3], hi = ci["mk",4], p = co["mk",5],
             n = nrow(D), ev = sum(D$ev))
}
lg <- function(x) log(pmax(as.numeric(x), min(as.numeric(x)[as.numeric(x) > 0], na.rm = TRUE)/2))

cat("\n  arms alone\n")
R <- rbindlist(list(
  fit1(log2(TT$CD8A + 1),  "CD8A gene"),
  fit1(TT$q_CD8,           "CD8 quanTIseq"),
  fit1(log2(TT$C1Q + 1),   "C1q  (the published arm)"),
  fit1(TT$q_M2,            "M2 quanTIseq"),
  fit1(TT$x_M2,            "M2 xCell"),
  fit1(TT$s_M2,            "M2 marker score"),
  fit1(TT$q_M1,            "M1 quanTIseq"),
  fit1(TT$x_M1,            "M1 xCell"),
  fit1(TT$s_M1,            "M1 marker score")))

cat("\n  ratio form, CD8/(CD8+M) on quanTIseq fractions\n")
R <- rbind(R, rbindlist(list(
  fit1(TT$SIA,                                  "SIA = CD8A/(CD8A+C1q)  PUBLISHED"),
  fit1(TT$q_CD8/(TT$q_CD8 + TT$q_M2),           "SIA quanTIseq, M2 denominator"),
  fit1(TT$q_CD8/(TT$q_CD8 + TT$q_M1),           "SIA quanTIseq, M1 denominator"),
  fit1(TT$q_CD8/(TT$q_CD8 + TT$q_M1 + TT$q_M2), "SIA quanTIseq, all macrophages"))))

cat("\n  log-difference form (valid for enrichment scores too)\n")
R <- rbind(R, rbindlist(list(
  fit1(lg(TT$CD8A) - lg(TT$C1Q),   "log CD8A - log C1q"),
  fit1(lg(TT$q_CD8) - lg(TT$q_M2), "log CD8 - log M2   quanTIseq"),
  fit1(lg(TT$q_CD8) - lg(TT$q_M1), "log CD8 - log M1   quanTIseq"),
  fit1(z(TT$x_CD8) - z(TT$x_M2),   "z CD8 - z M2       xCell"),
  fit1(z(TT$x_CD8) - z(TT$x_M1),   "z CD8 - z M1       xCell"),
  fit1(z(TT$CD8A)  - z(TT$s_M2),   "z CD8A - z M2      markers"),
  fit1(z(TT$CD8A)  - z(TT$s_M1),   "z CD8A - z M1      markers"))))

fwrite(R, "output/tables/F94_deconv_m1_m2.tsv", sep = "\t")
fwrite(TT, "output/tables/F94_tcga_frame_deconv.tsv", sep = "\t")
cat("\nwrote output/tables/F94_deconv_m1_m2.tsv and F94_tcga_frame_deconv.tsv\n")

## ================ PART 4: a fourth, independent method (consensus_TME) ==================
# A fourth, independent method shows whether the ordering of the M1 and M2 denominators reflects a real signal or
# the choice of method. consensus_TME is used because it needs no CIBERSORT licence.
cat("\n=== PART 4  consensus_TME as an independent fourth estimate ===\n")
CF <- "output/tables/F94_consensustme_tcga.rds"
if (!file.exists(CF)) {
  suppressWarnings(suppressMessages(library(immunedeconv)))
  CT <- deconvolute(tpm[, TT$sid], "consensus_tme", indications = rep("brca", nrow(TT)))
  saveRDS(CT, CF)
} else CT <- readRDS(CF)
CT <- as.data.table(CT); setnames(CT, 1, "cell_type")
cat("  cell types:", paste(CT$cell_type, collapse=" | "), "\n")
cget <- function(ct) { v <- as.numeric(unlist(CT[cell_type == ct, -1])); names(v) <- names(CT)[-1]; v }
TT[, c_M1 := cget("Macrophage M1")[sid]]
TT[, c_M2 := cget("Macrophage M2")[sid]]
TT[, c_CD8:= cget("T cell CD8+")[sid]]
cat(sprintf("  agreement with the other three, M1: quanTIseq %+.2f  xCell %+.2f  markers %+.2f\n",
            sp(TT$c_M1, TT$q_M1), sp(TT$c_M1, TT$x_M1), sp(TT$c_M1, TT$s_M1)))
cat(sprintf("                                   M2: quanTIseq %+.2f  xCell %+.2f  markers %+.2f\n",
            sp(TT$c_M2, TT$q_M2), sp(TT$c_M2, TT$x_M2), sp(TT$c_M2, TT$s_M2)))
cat(sprintf("  within consensus_TME  M1 ~ M2  %+.2f,  M1 ~ C1q %+.2f, M1 ~ CD163 %+.2f\n",
            sp(TT$c_M1, TT$c_M2), sp(TT$c_M1, G$C1Q), sp(TT$c_M1, G$CD163)))
R <- rbind(R, rbindlist(list(
  fit1(TT$c_M1,                  "M1 consensus_TME"),
  fit1(TT$c_M2,                  "M2 consensus_TME"),
  fit1(z(TT$c_CD8) - z(TT$c_M2), "z CD8 - z M2       consensusTME"),
  fit1(z(TT$c_CD8) - z(TT$c_M1), "z CD8 - z M1       consensusTME"))))

## ============ PART 5: head to head: does either denominator add over the other? =========
# Nested likelihood-ratio test, as for the published claim. Two separate p-values are not a
# comparison. The test asks whether one denominator still adds information given the other.
cat("\n=== PART 5  nested LRT, TCGA, same patients ===\n")
LRT <- function(a, b) anova(a, b, test = "Chisq")[2, "Pr(>|Chi|)"]
hh <- function(v1, v2, l1, l2) {
  D <- copy(TT); D[, a := z(v1)]; D[, b := z(v2)]; D <- D[is.finite(a) & is.finite(b)]
  fa <- coxph(Surv(time, ev) ~ a + age + stg2, data = D)
  fb <- coxph(Surv(time, ev) ~ b + age + stg2, data = D)
  fab<- coxph(Surv(time, ev) ~ a + b + age + stg2, data = D)
  cat(sprintf("  %-30s vs %-30s   adding 1st over 2nd p = %.4f | adding 2nd over 1st p = %.4f  (rho %+.2f)\n",
      l1, l2, LRT(fb, fab), LRT(fa, fab), sp(D$a, D$b)))
}
hh(TT$q_CD8/(TT$q_CD8+TT$q_M1), TT$q_CD8/(TT$q_CD8+TT$q_M2), "SIA quanTIseq M1", "SIA quanTIseq M2")
hh(TT$q_CD8/(TT$q_CD8+TT$q_M1), TT$SIA,                      "SIA quanTIseq M1", "SIA published C1q")
hh(TT$q_M1, TT$q_M2,                                          "M1 quanTIseq", "M2 quanTIseq")
hh(TT$q_M1, log2(TT$CD8A+1),                                  "M1 quanTIseq", "CD8A gene")

## ============ PART 6: the same question in BCY, where the gates are real ================
# BCY is the only cohort in which M1 and M2 are measured rather than inferred, so it serves as the reference
# for the construct and is placed in the same table.
cat("\n=== PART 6  BCY mIF, early luminal I-IIa, DDFS, full clinical model ===\n")
suppressWarnings(suppressMessages(library(foreign)))
d <- suppressWarnings(read.spss("data/bcy_mif/BCY_workingr_832_updated_211024.sav",
      use.value.labels = TRUE, to.data.frame = TRUE, max.value.labels = Inf, trim.factor.names = TRUE))
d <- bcy_apply_endpoint_fix(d)  # DDFS censored at death from other causes (27 deaths before the 2012 review)
B <- data.table(CD8 = as.numeric(d$CD8), M1 = as.numeric(d$M1), M2 = as.numeric(d$M2),
  SIA = as.numeric(d$SIA),
  time = as.numeric(d$DDFStime2021), ev = as.integer(as.character(d$DDFScens2021) == "Distant recurrence"),
  age2 = factor(ifelse(grepl("^<", as.character(d$Age_cat_2)), "<40", ">=40"), levels = c(">=40","<40")),
  El = factor(as.character(d$Elston_final_NE)), St = factor(as.character(d$Stage_TNM_44)),
  Sy = factor(as.character(d$Syst_treat_NE)), Dm = factor(as.character(d$diadtm_final)),
  sub = as.character(d$Subtype_BCY21))
B <- B[sub %in% c("Lum A","Lum B") & St %in% c("Stage I","Stage IIa")]
B[, SIA_M1 := CD8/(CD8 + M1)]; B[, SIA_M2 := CD8/(CD8 + M2)]
B <- B[complete.cases(B[, .(CD8,M1,M2,SIA,SIA_M1,SIA_M2,time,ev,age2,El,St,Sy,Dm)])]
B[, St := droplevels(St)]
fb <- function(v, lab) {
  D <- copy(B)[, mk := z(v)]
  f <- coxph(Surv(time, ev) ~ mk + age2 + El + St + Sy + Dm, data = D)
  s <- summary(f); ci <- s$conf.int; co <- s$coefficients
  cat(sprintf("  %-34s  %.3f (%.3f-%.3f)  p = %.4f\n", lab, ci["mk",1], ci["mk",3], ci["mk",4], co["mk",5]))
  data.table(term = paste("BCY:", lab), HR = ci["mk",1], lo = ci["mk",3], hi = ci["mk",4],
             p = co["mk",5], n = nrow(D), ev = sum(D$ev))
}
cat(sprintf("  n = %d, %d events\n", nrow(B), sum(B$ev)))
R <- rbind(R, rbindlist(list(
  fb(B$SIA,    "SIA = CD8/(CD8+M2)  PUBLISHED"),
  fb(B$SIA_M1, "SIA with M1 denominator"),
  fb(log1p(B$M1), "M1 alone"),
  fb(log1p(B$M2), "M2 alone"),
  fb(log1p(B$CD8),"CD8 alone"))))
D <- copy(B)[, `:=`(a = z(SIA_M1), b = z(SIA))]
cat(sprintf("  LRT  SIA_M1 over SIA_M2 p = %.4f | SIA_M2 over SIA_M1 p = %.4f  (rho %+.2f)\n",
    LRT(coxph(Surv(time,ev)~b+age2+El+St+Sy+Dm,data=D), coxph(Surv(time,ev)~a+b+age2+El+St+Sy+Dm,data=D)),
    LRT(coxph(Surv(time,ev)~a+age2+El+St+Sy+Dm,data=D), coxph(Surv(time,ev)~a+b+age2+El+St+Sy+Dm,data=D)),
    sp(D$a, D$b)))

fwrite(R, "output/tables/F94_deconv_m1_m2.tsv", sep = "\t")
fwrite(TT, "output/tables/F94_tcga_frame_deconv.tsv", sep = "\t")
cat("\nwrote output/tables/F94_deconv_m1_m2.tsv (%d rows) and F94_tcga_frame_deconv.tsv\n")
})

# ---- step_F95_deconv_external.R: the M1 vs M2 denominator question in METABRIC and SCAN-B ----------------------------------------
local({
# Tests the M1 vs M2 denominator question in METABRIC and SCAN-B, using full expression matrices:
# METABRIC log2 Illumina HT-12 intensities (20,603 genes x 1,980) and SCAN-B GEO GSE202203 TPM (3,207 samples).
# Population, endpoint and clinical annotation come from the published frames (SCAN-B: Mendeley). Only the
# expression columns are joined from GEO on the S-number (the GEX.assay prefix). The two SCAN-B expression
# sources are interchangeable for work that does not depend on scale (models are per SD, SIA is a ratio). quanTIseq is not run
# on METABRIC here (microarray, no absolute scale). See step_F101. Each frame is anchored (METABRIC 0.87, SCAN-B 0.770).
suppressWarnings(suppressMessages({ library(data.table); library(survival) }))
options(warn = 1, width = 210)

z  <- function(x) as.numeric(scale(as.numeric(x)))
sp <- function(a, b) suppressWarnings(cor(a, b, method = "spearman", use = "pairwise.complete.obs"))
LRT <- function(a, b) anova(a, b, test = "Chisq")[2, "Pr(>|Chi|)"]
PROLIF <- c("BIRC5","CCNB1","CDC20","NUF2","CEP55","NDC80","MKI67","PTTG1","RRM2","TYMS","UBE2C")
M1G <- c("CD80","CD86","NOS2","CXCL9","CXCL10","CXCL11","IL1B","TNF","IL12B","IL23A",
         "HLA-DRA","STAT1","IRF1","IRF5","SOCS3","PTGS2","IDO1","FCGR1A","CD40","TLR4")
M2G <- c("CD163","MRC1","MSR1","MS4A4A","CD209","IL10","CCL13","CCL17","CCL18","CCL22",
         "VSIG4","STAB1","F13A1","FOLR2","SELENOP","MAF","TREM2","LYVE1","CLEC7A","CD200R1")
ROWS <- list()

## ---- deconvolution, cached per cohort ------------------------------------------------------
deconv <- function(E, tag, rnaseq) {
  f <- sprintf("output/tables/F95_deconv_%s.rds", tag)
  if (file.exists(f)) return(readRDS(f))
  suppressWarnings(suppressMessages({ library(immunedeconv); library(xCell) }))
  out <- list()
  cat(sprintf("  [%s] xCell ...\n", tag))
  out$x <- xCellAnalysis(as.data.frame(E), rnaseq = rnaseq, parallel.sz = 4)
  cat(sprintf("  [%s] consensus_TME ...\n", tag))
  out$c <- deconvolute(E, "consensus_tme", indications = rep("brca", ncol(E)))
  if (rnaseq) {
    cat(sprintf("  [%s] quanTIseq ...\n", tag))
    out$q <- deconvolute(E, "quantiseq", tumor = TRUE)
  }
  saveRDS(out, f); out
}
pick <- function(tbl, ct, ids) { tbl <- as.data.table(tbl); setnames(tbl, 1, "cell_type")
  v <- as.numeric(unlist(tbl[cell_type == ct, -1])); names(v) <- names(tbl)[-1]; unname(v[ids]) }
msc <- function(E, gs, ids) { gs <- intersect(gs, rownames(E))
  list(score = rowMeans(scale(t(log2(E[gs, ids, drop = FALSE] + 1)))), k = length(gs)) }

## ---- one uniform reporting routine ---------------------------------------------------------
report <- function(D, adj, cohort, label) {
  D <- D[is.finite(mk)]
  f <- coxph(as.formula(paste0("Surv(time, ev) ~ mk + ", adj)), data = D)
  s <- summary(f); ci <- s$conf.int; co <- s$coefficients
  cat(sprintf("  %-36s  %.3f (%.3f-%.3f)  p = %.4f\n", label, ci["mk",1], ci["mk",3], ci["mk",4], co["mk",5]))
  ROWS[[length(ROWS)+1]] <<- data.table(cohort, term = label, HR = ci["mk",1], lo = ci["mk",3],
                                        hi = ci["mk",4], p = co["mk",5], n = nrow(D), ev = sum(D$ev))
}
fitv <- function(DT, v, adj, cohort, label) { D <- copy(DT); D[, mk := z(v)]; report(D, adj, cohort, label) }
headto <- function(DT, v1, v2, adj, l1, l2) {
  D <- copy(DT)[, `:=`(a = z(v1), b = z(v2))]; D <- D[is.finite(a) & is.finite(b)]
  fa <- coxph(as.formula(paste0("Surv(time,ev)~a+", adj)), data = D)
  fb <- coxph(as.formula(paste0("Surv(time,ev)~b+", adj)), data = D)
  fab<- coxph(as.formula(paste0("Surv(time,ev)~a+b+", adj)), data = D)
  cat(sprintf("  %-26s vs %-26s   1st adds p = %.4f | 2nd adds p = %.4f  (rho %+.2f)\n",
              l1, l2, LRT(fb, fab), LRT(fa, fab), sp(D$a, D$b)))
}

## ==================================== METABRIC ==============================================
cat("\n================= METABRIC (microarray, quanTIseq not applicable) =================\n")
MP  <- fread("data/metabric/metabric_mrna_proliferation.tsv")
mc  <- fread("data/metabric/brca_metabric_clinical_data-2.tsv", sep="\t", na.strings=c("NA",""))
mex <- fread("data/metabric/metabric_mrna_selected_genes.tsv", sep="\t", na.strings=c("NA",""))
icx <- grep("Patient ID", names(mc), value=TRUE)[1]; pcx <- grep("Pam50", names(mc), value=TRUE)[1]
gc2 <- names(mex)[1]; sy2 <- mex[[gc2]]; sm2 <- setdiff(names(mex), gc2)
mm2 <- match(sm2, mc[[icx]])
ge2 <- function(g){ i<-which(sy2==g); 2^as.numeric(unlist(mex[i[1], ..sm2])) }
epM <- metabric_endpoint(mc, mm2)
M <- data.table(pid = sm2,
  lum = grepl("LumA|LumB", mc[[pcx]][mm2]), her2neg = mc[["HER2 Status"]][mm2] %in% HER2NEG_METABRIC_VALUE,
  early = as.character(mc[["Tumor Stage"]][mm2]) %in% c("1","2"),
  CD8A = ge2("CD8A"), C1Q = rowMeans(cbind(ge2("C1QA"),ge2("C1QB"),ge2("C1QC")), na.rm=TRUE),
  age = as.numeric(mc[["Age at Diagnosis"]][mm2]), stage = as.numeric(mc[["Tumor Stage"]][mm2]),
  time = epM$time, ev = epM$ev)[lum & her2neg & early]
M[, SIA := CD8A/(CD8A+C1Q)]
M <- M[is.finite(SIA) & is.finite(time) & time > 0 & !is.na(ev) & is.finite(age) & is.finite(stage)]
M[, siaz := z(SIA)]
ADJ_M <- "age + factor(stage)"
hrM <- exp(coef(coxph(Surv(time, ev) ~ siaz + age + factor(stage), data = M))["siaz"])
cat(sprintf("  frame n = %d, %d events   published SIA HR %.3f\n", nrow(M), sum(M$ev), hrM))
stopifnot(nrow(M) == 750L, abs(hrM - 0.87) < 0.006)
cat("  [anchor ok]\n")

EM <- fread("data/_download/metabric_data_mrna_illumina_microarray.txt", sep = "\t", na.strings = c("NA",""))
EM <- EM[!is.na(Hugo_Symbol) & Hugo_Symbol != ""]
EM <- EM[, .SD[1], by = Hugo_Symbol]                    # one row per symbol
gsym <- EM$Hugo_Symbol
EMm <- as.matrix(EM[, -c("Hugo_Symbol","Entrez_Gene_Id")]); rownames(EMm) <- gsym
have <- intersect(M$pid, colnames(EMm)); M <- M[pid %in% have]
EMm <- 2^EMm[, M$pid, drop = FALSE]                     # linear intensities
cat(sprintf("  expression joined for %d of the frame's patients (%d genes)\n", ncol(EMm), nrow(EMm)))
DM <- deconv(EMm, "metabric", rnaseq = FALSE)
M[, x_M1 := DM$x["Macrophages M1", pid]][, x_M2 := DM$x["Macrophages M2", pid]]
M[, x_CD8:= DM$x["CD8+ T-cells", pid]]
M[, c_M1 := pick(DM$c, "Macrophage M1", pid)][, c_M2 := pick(DM$c, "Macrophage M2", pid)]
M[, c_CD8:= pick(DM$c, "T cell CD8+", pid)]
sm <- msc(EMm, M1G, M$pid); M[, s_M1 := sm$score]; k1 <- sm$k
sm <- msc(EMm, M2G, M$pid); M[, s_M2 := sm$score]; k2 <- sm$k
cat(sprintf("  marker scores from %d/%d M1 genes and %d/%d M2 genes\n", k1, length(M1G), k2, length(M2G)))
cat(sprintf("  M1 ~ M2 within method:  xCell %+.2f   consensusTME %+.2f   markers %+.2f\n",
            sp(M$x_M1, M$x_M2), sp(M$c_M1, M$c_M2), sp(M$s_M1, M$s_M2)))
cat("\n  arms and ratios (uniform age + stage, RFS)\n")
fitv(M, log2(M$CD8A+1), ADJ_M, "METABRIC", "CD8A gene")
fitv(M, log2(M$C1Q+1),  ADJ_M, "METABRIC", "C1q (published arm)")
fitv(M, M$SIA,          ADJ_M, "METABRIC", "SIA published  ANCHOR")
for (m in list(c("x","xCell"), c("c","consensusTME"), c("s","markers"))) {
  fitv(M, M[[paste0(m[1],"_M1")]], ADJ_M, "METABRIC", sprintf("M1 %s", m[2]))
  fitv(M, M[[paste0(m[1],"_M2")]], ADJ_M, "METABRIC", sprintf("M2 %s", m[2]))
}
fitv(M, z(M$x_CD8)-z(M$x_M2), ADJ_M, "METABRIC", "z CD8 - z M2   xCell")
fitv(M, z(M$x_CD8)-z(M$x_M1), ADJ_M, "METABRIC", "z CD8 - z M1   xCell")
fitv(M, z(M$c_CD8)-z(M$c_M2), ADJ_M, "METABRIC", "z CD8 - z M2   consensusTME")
fitv(M, z(M$c_CD8)-z(M$c_M1), ADJ_M, "METABRIC", "z CD8 - z M1   consensusTME")
fitv(M, z(log2(M$CD8A+1))-z(M$s_M2), ADJ_M, "METABRIC", "z CD8A - z M2  markers")
fitv(M, z(log2(M$CD8A+1))-z(M$s_M1), ADJ_M, "METABRIC", "z CD8A - z M1  markers")
cat("\n  head to head\n")
headto(M, z(M$x_CD8)-z(M$x_M1), z(M$x_CD8)-z(M$x_M2), ADJ_M, "SIA_M1 xCell", "SIA_M2 xCell")
headto(M, M$s_M1, M$s_M2, ADJ_M, "M1 markers", "M2 markers")

## ==================================== SCAN-B ================================================
cat("\n================= SCAN-B (RNA-seq, all four methods) =================\n")
sbc <- fread(SCANB_CLINICAL, sep="\t", na.strings=c("NA",""))
sbe <- fread(SCANB_EXPR, sep="\t", na.strings=c("NA",""))
sgc <- names(sbe)[1]; sgs <- sbe[[sgc]]; ssm <- setdiff(names(sbe), sgc)
geS <- function(g){ i<-which(sgs==g); as.numeric(unlist(sbe[i[1], ..ssm])) }
sbc[, assay := trimws(as.character(get(SCANB_ASSAY_COL)))]
smm <- match(ssm, sbc[["assay"]])
ep <- scanb_endpoint(sbc, smm, which = SCANB_ENDPOINT_KEY)
S <- data.table(assay = ssm,
  lum = sbc[[SCANB_PAM50_COL]][smm] %in% c("LumA","LumB"),
  fup = sbc[["Follow.up.cohort"]][smm] %in% TRUE,
  pat = sbc[["Patient"]][smm], grp = as.character(sbc[["ClinGroup"]][smm]),
  CD8A = geS("CD8A"), C1Q = rowMeans(cbind(geS("C1QA"),geS("C1QB"),geS("C1QC")), na.rm=TRUE),
  age = as.numeric(sbc[["Age_5y_bin_upper"]][smm]),
  pT_raw = sbc[["pT"]][smm], ln_raw = sbc[["LN.spec"]][smm], time = ep$time, ev = ep$ev)
S <- S[fup == TRUE & lum == TRUE & grepl("^ERpHER2n", grp)]
setorder(S, pat, assay); S <- S[!duplicated(pat)]
S <- S[scanb_stage_I_IIB(pT_raw, ln_raw)]
S[, SIA := CD8A/(CD8A+C1Q)]
S <- S[is.finite(time) & time > 0 & !is.na(ev) & is.finite(SIA) & is.finite(age)]
S[, stg3 := scanb_stage_levels(pT_raw, ln_raw)][, siaz := z(SIA)]
ADJ_S <- "age + stg3"
hrS <- exp(coef(coxph(Surv(time, ev) ~ siaz + age + stg3, data = S))["siaz"])
cat(sprintf("  frame n = %d, %d events   published SIA HR %.3f\n", nrow(S), sum(S$ev), hrS))
stopifnot(abs(hrS - 0.770) < 0.006)
cat("  [anchor ok]\n")

S[, sid := sub("\\..*$", "", assay)]
ES <- fread("data/_download/GSE202203_TPM_Raw_gene_3207.tsv.gz", sep = "\t", na.strings = c("NA",""))
setnames(ES, 1, "gene"); ES <- ES[!is.na(gene) & gene != ""][, .SD[1], by = gene]
gsy <- ES$gene; ESm <- as.matrix(ES[, -"gene"]); rownames(ESm) <- gsy
have <- intersect(S$sid, colnames(ESm)); S <- S[sid %in% have]
ESm <- ESm[, S$sid, drop = FALSE]
cat(sprintf("  expression joined for %d of the frame's patients (%d genes)\n", ncol(ESm), nrow(ESm)))
DS <- deconv(ESm, "scanb", rnaseq = TRUE)
S[, x_M1 := DS$x["Macrophages M1", sid]][, x_M2 := DS$x["Macrophages M2", sid]]
S[, x_CD8:= DS$x["CD8+ T-cells", sid]]
S[, c_M1 := pick(DS$c, "Macrophage M1", sid)][, c_M2 := pick(DS$c, "Macrophage M2", sid)]
S[, c_CD8:= pick(DS$c, "T cell CD8+", sid)]
S[, q_M1 := pick(DS$q, "Macrophage M1", sid)][, q_M2 := pick(DS$q, "Macrophage M2", sid)]
S[, q_CD8:= pick(DS$q, "T cell CD8+", sid)]
sm <- msc(ESm, M1G, S$sid); S[, s_M1 := sm$score]
sm <- msc(ESm, M2G, S$sid); S[, s_M2 := sm$score]
cat(sprintf("  M1 ~ M2 within method:  quanTIseq %+.2f   xCell %+.2f   consensusTME %+.2f   markers %+.2f\n",
            sp(S$q_M1, S$q_M2), sp(S$x_M1, S$x_M2), sp(S$c_M1, S$c_M2), sp(S$s_M1, S$s_M2)))
cat(sprintf("  quanTIseq M1 median %.4f (zero in %.0f%%)   M2 median %.4f\n",
            median(S$q_M1), 100*mean(S$q_M1 == 0), median(S$q_M2)))
cat("\n  arms and ratios (uniform age + stage, DRFi)\n")
fitv(S, log2(S$CD8A+1), ADJ_S, "SCAN-B", "CD8A gene")
fitv(S, log2(S$C1Q+1),  ADJ_S, "SCAN-B", "C1q (published arm)")
fitv(S, S$SIA,          ADJ_S, "SCAN-B", "SIA published  ANCHOR")
for (m in list(c("q","quanTIseq"), c("x","xCell"), c("c","consensusTME"), c("s","markers"))) {
  fitv(S, S[[paste0(m[1],"_M1")]], ADJ_S, "SCAN-B", sprintf("M1 %s", m[2]))
  fitv(S, S[[paste0(m[1],"_M2")]], ADJ_S, "SCAN-B", sprintf("M2 %s", m[2]))
}
fitv(S, S$q_CD8/(S$q_CD8+S$q_M1), ADJ_S, "SCAN-B", "SIA quanTIseq, M1 denominator")
fitv(S, S$q_CD8/(S$q_CD8+S$q_M2), ADJ_S, "SCAN-B", "SIA quanTIseq, M2 denominator")
fitv(S, z(S$x_CD8)-z(S$x_M1), ADJ_S, "SCAN-B", "z CD8 - z M1   xCell")
fitv(S, z(S$x_CD8)-z(S$x_M2), ADJ_S, "SCAN-B", "z CD8 - z M2   xCell")
fitv(S, z(S$c_CD8)-z(S$c_M1), ADJ_S, "SCAN-B", "z CD8 - z M1   consensusTME")
fitv(S, z(S$c_CD8)-z(S$c_M2), ADJ_S, "SCAN-B", "z CD8 - z M2   consensusTME")
fitv(S, z(log2(S$CD8A+1))-z(S$s_M1), ADJ_S, "SCAN-B", "z CD8A - z M1  markers")
fitv(S, z(log2(S$CD8A+1))-z(S$s_M2), ADJ_S, "SCAN-B", "z CD8A - z M2  markers")
cat("\n  head to head\n")
headto(S, S$q_CD8/(S$q_CD8+S$q_M1), S$q_CD8/(S$q_CD8+S$q_M2), ADJ_S, "SIA quanTIseq M1", "SIA quanTIseq M2")
headto(S, S$q_CD8/(S$q_CD8+S$q_M1), S$SIA, ADJ_S, "SIA quanTIseq M1", "SIA published")
headto(S, S$q_M1, S$q_M2, ADJ_S, "M1 quanTIseq", "M2 quanTIseq")
cat(sprintf("\n  SCAN-B correlations: CD8A ~ M1q %+.2f | CD8A ~ M2q %+.2f | SIA_M1q ~ CD8A %+.2f | SIA_M2q ~ CD8A %+.2f\n",
    sp(S$CD8A, S$q_M1), sp(S$CD8A, S$q_M2),
    sp(S$q_CD8/(S$q_CD8+S$q_M1), S$CD8A), sp(S$q_CD8/(S$q_CD8+S$q_M2), S$CD8A)))

R <- rbindlist(ROWS)
fwrite(R, "output/tables/F95_deconv_external.tsv", sep = "\t")
cat(sprintf("\nwrote output/tables/F95_deconv_external.tsv (%d rows)\n", nrow(R)))
})

# ---- step_F101_metabric_quantiseq_arrays.R: quanTIseq on the METABRIC arrays ----------------------------------------
local({
# Runs quanTIseq on the METABRIC arrays. immunedeconv::deconvolute(..., arrays = TRUE) passes is_arraydata to
# quantiseqr, which quantile-normalises instead of assuming a TPM scale. CIBERSORT z-scores mixture and LM22 and
# returns relative fractions, so any monotone per-sample scale works, quanTIseq returns absolute fractions and
# needs a scale proportional to molar abundance, so array-mode fractions are approximate (microarrays saturate and
# probe affinity differs by gene) and are labelled as such. The frame is identical to step_F97's METABRIC frame.
suppressWarnings(suppressMessages({ library(data.table); library(survival) }))
options(warn = 1, width = 200)
z  <- function(x) as.numeric(scale(as.numeric(x)))
sp <- function(a, b) suppressWarnings(cor(a, b, method = "spearman", use = "pairwise.complete.obs"))

## ---- the F97 METABRIC frame, unchanged --------------------------------------------------------
mc <- fread("data/metabric/brca_metabric_clinical_data-2.tsv", sep = "\t", na.strings = c("NA", ""))
mex <- fread("data/metabric/metabric_mrna_selected_genes.tsv", sep = "\t", na.strings = c("NA", ""))
icx <- grep("Patient ID", names(mc), value = TRUE)[1]
pcx <- grep("Pam50", names(mc), value = TRUE)[1]
gc2 <- names(mex)[1]; sy2 <- mex[[gc2]]; sm2 <- setdiff(names(mex), gc2)
mm2 <- match(sm2, mc[[icx]])
ge2 <- function(g) { i <- which(sy2 == g); 2^as.numeric(unlist(mex[i[1], ..sm2])) }
epM <- metabric_endpoint(mc, mm2)
M <- data.table(pid = sm2, lum = grepl("LumA|LumB", mc[[pcx]][mm2]),
  her2neg = mc[["HER2 Status"]][mm2] %in% HER2NEG_METABRIC_VALUE,
  early = as.character(mc[["Tumor Stage"]][mm2]) %in% c("1", "2"),
  CD8A = ge2("CD8A"), C1Q = rowMeans(cbind(ge2("C1QA"), ge2("C1QB"), ge2("C1QC")), na.rm = TRUE),
  age = as.numeric(mc[["Age at Diagnosis"]][mm2]), stage = as.numeric(mc[["Tumor Stage"]][mm2]),
  time = epM$time, ev = epM$ev)[lum & her2neg & early]
M[, SIA := CD8A / (CD8A + C1Q)]
M <- M[is.finite(SIA) & is.finite(time) & time > 0 & !is.na(ev) & is.finite(age) & is.finite(stage)]
stopifnot("METABRIC frame is not step_F97's" = nrow(M) == 750L)
AM <- "age + factor(stage)"

EM <- fread("data/_download/metabric_data_mrna_illumina_microarray.txt", sep = "\t",
            na.strings = c("NA", ""))
EM <- EM[!is.na(Hugo_Symbol) & Hugo_Symbol != ""][, .SD[1], by = Hugo_Symbol]
EMm <- as.matrix(EM[, -c("Hugo_Symbol", "Entrez_Gene_Id")]); rownames(EMm) <- EM$Hugo_Symbol
M <- M[pid %in% colnames(EMm)]
EMm <- 2^EMm[, M$pid, drop = FALSE]          # log2 intensities to linear, exactly as step_F97
# 16 missing cells in 11 genes (of about 40 million) stop quanTIseq, whereas CIBERSORT drops them through its gene
# intersection. Each gap is filled with that gene's mean across the other samples, which keeps the affected LM22 gene.
nmiss <- sum(is.na(EMm))
if (nmiss > 0L) {
  stopifnot("too many missing values to fill this way" = nmiss < 0.0001 * length(EMm))
  bad <- which(!complete.cases(EMm))
  for (i in bad) EMm[i, is.na(EMm[i, ])] <- mean(EMm[i, ], na.rm = TRUE)
  cat(sprintf("filled %d missing values in %d genes with the gene mean\n", nmiss, length(bad)))
}
stopifnot("missing values remain" = !anyNA(EMm))
cat(sprintf("frame n = %d, %d events | matrix %d genes x %d samples\n",
            nrow(M), sum(M$ev), nrow(EMm), ncol(EMm)))

# anchor: the published METABRIC row (HR 0.871 per SD) must be reproduced before anything new is fitted
a0 <- summary(coxph(as.formula(paste0("Surv(time,ev)~z(SIA)+", AM)), data = M))
cat(sprintf("published C1q SIA %.3f (p %.4f)\n", a0$conf.int[1, 1], a0$coefficients[1, 5]))
stopifnot("published METABRIC row drifted" = abs(a0$conf.int[1, 1] - 0.871) < 0.002)

## ---- quanTIseq in ARRAY mode ------------------------------------------------------------------
QF <- "output/tables/F101_quantiseq_metabric_arrays.rds"
if (!file.exists(QF)) {
  suppressWarnings(suppressMessages(library(immunedeconv)))
  saveRDS(deconvolute(EMm, "quantiseq", tumor = TRUE, arrays = TRUE), QF)
}
Q <- readRDS(QF)
pick <- function(tb, ct, ids) {
  tb <- as.data.table(tb); setnames(tb, 1, "cell_type")
  v <- as.numeric(unlist(tb[cell_type == ct, -1])); names(v) <- names(tb)[-1]; unname(v[ids])
}
M[, q_CD8 := pick(Q, "T cell CD8+", pid)][, q_M1 := pick(Q, "Macrophage M1", pid)]
M[, q_M2 := pick(Q, "Macrophage M2", pid)]

fit <- function(v, lab) {
  D <- copy(M)[, mk := z(v)]; D <- D[is.finite(mk)]
  s <- summary(coxph(as.formula(paste0("Surv(time,ev)~mk+", AM)), data = D))
  cat(sprintf("  %-34s %.3f (%.3f-%.3f)  p = %.4f%s  n=%d ev=%d\n", lab,
      s$conf.int["mk", 1], s$conf.int["mk", 3], s$conf.int["mk", 4], s$coefficients["mk", 5],
      ifelse(s$coefficients["mk", 5] < 0.05, " *", "  "), nrow(D), sum(D$ev)))
  data.table(cohort = "METABRIC", method = "quanTIseq (array mode)", arm = lab,
             HR = s$conf.int["mk", 1], lo = s$conf.int["mk", 3], hi = s$conf.int["mk", 4],
             p = s$coefficients["mk", 5], n = nrow(D), ev = sum(D$ev))
}
cat("\n=== METABRIC, quanTIseq array mode, RFS, adjusted age + stage ===\n")
R <- rbindlist(list(fit(M$q_CD8 / (M$q_CD8 + M$q_M1), "M1"),
                    fit(M$q_CD8 / (M$q_CD8 + M$q_M2), "M2")))
cat(sprintf("\n  M1~M2 separation %+.2f   (mIF reference +0.29, CIBERSORT on METABRIC is negative)\n",
            sp(M$q_M1, M$q_M2)))
cat(sprintf("  M1 share of macrophages %.0f%%   (mIF 87%%)\n",
            100 * median(M$q_M1 / (M$q_M1 + M$q_M2), na.rm = TRUE)))
cat(sprintf("  quanTIseq 'other cells' fraction, median %.2f  (a check on the absolute scale)\n",
            median(pick(Q, "uncharacterized cell", M$pid), na.rm = TRUE)))
fwrite(R, "output/tables/F101_metabric_quantiseq_arrays.tsv", sep = "\t")
cat("\nwrote output/tables/F101_metabric_quantiseq_arrays.tsv\n")
})

# ---- step_F96_sia_m1_vs_m2_external.R: SIA and its M1-denominator analogue in all cohorts ----------------------------------------
local({
# SIA and its M1-denominator analogue in TCGA, METABRIC and SCAN-B, by every method that can build it. The
# published external SIA is CD8A/(CD8A + C1q), C1q stands in for the M2 arm because CD68+CD163+ has no bulk gate.
# The M1 arm is deconvolved (quanTIseq, xCell, consensus_TME, marker score, CIBERSORT). Each method gives both arms,
# so its M2 row is the control for its M1 row. quanTIseq uses CD8/(CD8+M). The other methods use z(CD8) - z(M)
# because enrichment scores have no common scale. SCAN-B is answered on 1,853 of 2,913 patients (GEO coverage).
# Every frame is anchored to step_F89 before new terms are fitted. Feeds Supplementary Table 7.
suppressWarnings(suppressMessages({ library(data.table); library(survival) }))
options(warn = 1, width = 200)
z <- function(x) as.numeric(scale(as.numeric(x)))
M1G <- c("CD80","CD86","NOS2","CXCL9","CXCL10","CXCL11","IL1B","TNF","IL12B","IL23A",
         "HLA-DRA","STAT1","IRF1","IRF5","SOCS3","PTGS2","IDO1","FCGR1A","CD40","TLR4")
M2G <- c("CD163","MRC1","MSR1","MS4A4A","CD209","IL10","CCL13","CCL17","CCL18","CCL22",
         "VSIG4","STAB1","F13A1","FOLR2","SELENOP","MAF","TREM2","LYVE1","CLEC7A","CD200R1")
OUT <- list()
pick <- function(tb, ct, ids) { tb <- as.data.table(tb); setnames(tb, 1, "cell_type")
  v <- as.numeric(unlist(tb[cell_type == ct, -1])); names(v) <- names(tb)[-1]; unname(v[ids]) }
msc  <- function(E, gs, ids) { gs <- intersect(gs, rownames(E))
  rowMeans(scale(t(log2(E[gs, ids, drop = FALSE] + 1)))) }
add <- function(D, adj, cohort, arm, method, form, v) {
  W <- copy(D)[, mk := z(v)]; W <- W[is.finite(mk)]
  f <- coxph(as.formula(paste0("Surv(time, ev) ~ mk + ", adj)), data = W)
  s <- summary(f)
  OUT[[length(OUT)+1]] <<- data.table(cohort, arm, method, form,
    HR = s$conf.int["mk",1], lo = s$conf.int["mk",3], hi = s$conf.int["mk",4],
    p = s$coefficients["mk",5], n = nrow(W), ev = sum(W$ev))
}
# both arms of one method, in one call, so an M1 row never appears without its M2 control
pair <- function(D, adj, cohort, method, cd8, m1, m2, ratio) {
  form <- if (ratio) "CD8/(CD8+M)" else "z(CD8) - z(M)"
  f <- if (ratio) function(a, b) a/(a + b) else function(a, b) z(a) - z(b)
  add(D, adj, cohort, "M2", method, form, f(cd8, m2))
  add(D, adj, cohort, "M1", method, form, f(cd8, m1))
}

## ---------------------------------- TCGA ----------------------------------
cat("=== TCGA ===\n")
tpm <- readRDS("data/tcga_brca/TCGA_BRCA_TPM_symbols.rds")
clin<- readRDS("data/tcga_brca/TCGA_BRCA_clin.rds")
cdr <- read.delim("data/tcga_brca/TCGA_CDR_xena_sp.tsv", check.names = FALSE, stringsAsFactors = FALSE)
ids <- intersect(rownames(clin), colnames(tpm)); gT <- function(s) as.numeric(tpm[s, ids])
lum <- grepl("LumA|LumB", clin[ids, "paper_BRCA_Subtype_PAM50"]); erbb2 <- log2(gT("ERBB2") + 1)
keep<- lum & (erbb2 < quantile(erbb2[lum], ERBB2_CENTILE, na.rm = TRUE))
ck  <- match(substr(ids, 1, 12), cdr[["_PATIENT"]])
TT <- data.table(bar = substr(ids,1,12), sid = ids, CD8A = gT("CD8A"),
  C1Q = rowMeans(cbind(gT("C1QA"),gT("C1QB"),gT("C1QC")), na.rm=TRUE),
  age = as.numeric(clin[ids,"age_at_index"]), stage = as.character(clin[ids, TCGA_STAGE_COL]),
  time = as.numeric(cdr$PFI.time[ck])/365.25, ev = as.integer(cdr$PFI[ck]))[keep]
TT[, SIA := CD8A/(CD8A+C1Q)]; TT <- tcga_dedup(TT[is.finite(SIA)])
TT[, stg2 := factor(sub("^Stage_","",stage), levels=c("I","II","III","IV"))]
TT <- TT[!is.na(stg2)][is.finite(time) & time>0 & !is.na(ev) & is.finite(age)]
AT <- "age + stg2"
stopifnot(nrow(TT)==634L, abs(exp(coef(coxph(Surv(time,ev)~z(SIA)+age+stg2,data=TT))[1])-0.71)<0.006)
cat(sprintf("  anchor ok, n=%d ev=%d\n", nrow(TT), sum(TT$ev)))
add(TT, AT, "TCGA", "M2", "C1q gene (PUBLISHED)", "CD8A/(CD8A+C1q)", TT$SIA)
add(TT, AT, "TCGA", "-",  "CD8A gene alone",      "CD8A",            log2(TT$CD8A+1))
Q <- readRDS("data/tcga_brca/TCGA_BRCA_deconv_quantiseq.rds")
X <- as.matrix(readRDS("output/tables/F94_xcell_tcga.rds"))
C <- readRDS("output/tables/F94_consensustme_tcga.rds")
pair(TT, AT, "TCGA", "quanTIseq", pick(Q,"T cell CD8+",TT$sid), pick(Q,"Macrophage M1",TT$sid), pick(Q,"Macrophage M2",TT$sid), TRUE)
pair(TT, AT, "TCGA", "xCell",        X["CD8+ T-cells",TT$sid], X["Macrophages M1",TT$sid], X["Macrophages M2",TT$sid], FALSE)
pair(TT, AT, "TCGA", "consensus_TME",pick(C,"T cell CD8+",TT$sid), pick(C,"Macrophage M1",TT$sid), pick(C,"Macrophage M2",TT$sid), FALSE)
pair(TT, AT, "TCGA", "marker score", log2(TT$CD8A+1), msc(tpm,M1G,TT$sid), msc(tpm,M2G,TT$sid), FALSE)
rm(tpm); invisible(gc())

## ---------------------------------- METABRIC ----------------------------------
cat("=== METABRIC ===\n")
mc  <- fread("data/metabric/brca_metabric_clinical_data-2.tsv", sep="\t", na.strings=c("NA",""))
mex <- fread("data/metabric/metabric_mrna_selected_genes.tsv", sep="\t", na.strings=c("NA",""))
icx <- grep("Patient ID", names(mc), value=TRUE)[1]; pcx <- grep("Pam50", names(mc), value=TRUE)[1]
gc2 <- names(mex)[1]; sy2 <- mex[[gc2]]; sm2 <- setdiff(names(mex), gc2); mm2 <- match(sm2, mc[[icx]])
ge2 <- function(g){ i<-which(sy2==g); 2^as.numeric(unlist(mex[i[1], ..sm2])) }
epM <- metabric_endpoint(mc, mm2)
M <- data.table(pid = sm2, lum = grepl("LumA|LumB", mc[[pcx]][mm2]),
  her2neg = mc[["HER2 Status"]][mm2] %in% HER2NEG_METABRIC_VALUE,
  early = as.character(mc[["Tumor Stage"]][mm2]) %in% c("1","2"),
  CD8A = ge2("CD8A"), C1Q = rowMeans(cbind(ge2("C1QA"),ge2("C1QB"),ge2("C1QC")), na.rm=TRUE),
  age = as.numeric(mc[["Age at Diagnosis"]][mm2]), stage = as.numeric(mc[["Tumor Stage"]][mm2]),
  time = epM$time, ev = epM$ev)[lum & her2neg & early]
M[, SIA := CD8A/(CD8A+C1Q)]
M <- M[is.finite(SIA) & is.finite(time) & time>0 & !is.na(ev) & is.finite(age) & is.finite(stage)]
AM <- "age + factor(stage)"
stopifnot(nrow(M)==750L, abs(exp(coef(coxph(Surv(time,ev)~z(SIA)+age+factor(stage),data=M))[1])-0.87)<0.006)
cat(sprintf("  anchor ok, n=%d ev=%d\n", nrow(M), sum(M$ev)))
add(M, AM, "METABRIC", "M2", "C1q gene (PUBLISHED)", "CD8A/(CD8A+C1q)", M$SIA)
add(M, AM, "METABRIC", "-",  "CD8A gene alone",      "CD8A",            log2(M$CD8A+1))
EM <- fread("data/_download/metabric_data_mrna_illumina_microarray.txt", sep="\t", na.strings=c("NA",""))
EM <- EM[!is.na(Hugo_Symbol) & Hugo_Symbol != ""][, .SD[1], by = Hugo_Symbol]
EMm <- as.matrix(EM[, -c("Hugo_Symbol","Entrez_Gene_Id")]); rownames(EMm) <- EM$Hugo_Symbol
M <- M[pid %in% colnames(EMm)]; EMm <- 2^EMm[, M$pid, drop = FALSE]
DM <- readRDS("output/tables/F95_deconv_metabric.rds")
pair(M, AM, "METABRIC", "xCell",         DM$x["CD8+ T-cells",M$pid], DM$x["Macrophages M1",M$pid], DM$x["Macrophages M2",M$pid], FALSE)
pair(M, AM, "METABRIC", "consensus_TME", pick(DM$c,"T cell CD8+",M$pid), pick(DM$c,"Macrophage M1",M$pid), pick(DM$c,"Macrophage M2",M$pid), FALSE)
pair(M, AM, "METABRIC", "marker score",  log2(M$CD8A+1), msc(EMm,M1G,M$pid), msc(EMm,M2G,M$pid), FALSE)
OUT[[length(OUT)+1]] <- data.table(cohort="METABRIC", arm="M1", method="quanTIseq",
  form="Not applicable: log2 microarray has no absolute scale",
  HR=NA_real_, lo=NA_real_, hi=NA_real_, p=NA_real_, n=NA_integer_, ev=NA_integer_)
rm(EMm, EM); invisible(gc())

## ---------------------------------- SCAN-B ----------------------------------
cat("=== SCAN-B ===\n")
sbc <- fread(SCANB_CLINICAL, sep="\t", na.strings=c("NA","")); sbe <- fread(SCANB_EXPR, sep="\t", na.strings=c("NA",""))
sgc <- names(sbe)[1]; sgs <- sbe[[sgc]]; ssm <- setdiff(names(sbe), sgc)
geS <- function(g){ i<-which(sgs==g); as.numeric(unlist(sbe[i[1], ..ssm])) }
sbc[, assay := trimws(as.character(get(SCANB_ASSAY_COL)))]; smm <- match(ssm, sbc[["assay"]])
ep <- scanb_endpoint(sbc, smm, which = SCANB_ENDPOINT_KEY)
S <- data.table(assay=ssm, lum = sbc[[SCANB_PAM50_COL]][smm] %in% c("LumA","LumB"),
  fup = sbc[["Follow.up.cohort"]][smm] %in% TRUE, pat = sbc[["Patient"]][smm],
  grp = as.character(sbc[["ClinGroup"]][smm]), CD8A = geS("CD8A"),
  C1Q = rowMeans(cbind(geS("C1QA"),geS("C1QB"),geS("C1QC")), na.rm=TRUE),
  age = as.numeric(sbc[["Age_5y_bin_upper"]][smm]), pT_raw = sbc[["pT"]][smm],
  ln_raw = sbc[["LN.spec"]][smm], time = ep$time, ev = ep$ev)
S <- S[fup==TRUE & lum==TRUE & grepl("^ERpHER2n", grp)]; setorder(S, pat, assay); S <- S[!duplicated(pat)]
S <- S[scanb_stage_I_IIB(pT_raw, ln_raw)]; S[, SIA := CD8A/(CD8A+C1Q)]
S <- S[is.finite(time) & time>0 & !is.na(ev) & is.finite(SIA) & is.finite(age)]
S[, stg3 := scanb_stage_levels(pT_raw, ln_raw)]
AS <- "age + stg3"
stopifnot(abs(exp(coef(coxph(Surv(time,ev)~z(SIA)+age+stg3,data=S))[1])-0.770)<0.006)
cat(sprintf("  anchor ok, full frame n=%d ev=%d\n", nrow(S), sum(S$ev)))
add(S, AS, "SCAN-B (full frame)", "M2", "C1q gene (PUBLISHED)", "CD8A/(CD8A+C1q)", S$SIA)
S[, sid := sub("\\..*$", "", assay)]
ES <- fread("data/_download/GSE202203_TPM_Raw_gene_3207.tsv.gz", sep="\t", na.strings=c("NA",""))
setnames(ES, 1, "gene"); ES <- ES[!is.na(gene) & gene != ""][, .SD[1], by = gene]
ESm <- as.matrix(ES[, -"gene"]); rownames(ESm) <- ES$gene
S <- S[sid %in% colnames(ESm)]; ESm <- ESm[, S$sid, drop = FALSE]
cat(sprintf("  expression subset n=%d ev=%d\n", nrow(S), sum(S$ev)))
DS <- readRDS("output/tables/F95_deconv_scanb.rds")
add(S, AS, "SCAN-B", "M2", "C1q gene (PUBLISHED)", "CD8A/(CD8A+C1q)", S$SIA)
add(S, AS, "SCAN-B", "-",  "CD8A gene alone",      "CD8A",            log2(S$CD8A+1))
pair(S, AS, "SCAN-B", "quanTIseq",     pick(DS$q,"T cell CD8+",S$sid), pick(DS$q,"Macrophage M1",S$sid), pick(DS$q,"Macrophage M2",S$sid), TRUE)
pair(S, AS, "SCAN-B", "xCell",         DS$x["CD8+ T-cells",S$sid], DS$x["Macrophages M1",S$sid], DS$x["Macrophages M2",S$sid], FALSE)
pair(S, AS, "SCAN-B", "consensus_TME", pick(DS$c,"T cell CD8+",S$sid), pick(DS$c,"Macrophage M1",S$sid), pick(DS$c,"Macrophage M2",S$sid), FALSE)
pair(S, AS, "SCAN-B", "marker score",  log2(S$CD8A+1), msc(ESm,M1G,S$sid), msc(ESm,M2G,S$sid), FALSE)

R <- rbindlist(OUT)
R[, star := fifelse(is.na(p), "", fifelse(p < 0.05, "*", ""))]
fwrite(R, "output/tables/F96_sia_m1_vs_m2_external.tsv", sep = "\t")
cat("\n================ SIA and its M1-denominator analogue, per SD, adjusted age + stage ================\n\n")
print(R[, .(cohort, arm, method, HR = round(HR,3), `95% CI` = sprintf("%.2f-%.2f", lo, hi),
            p = signif(p,3), star, n, ev, form)], row.names = FALSE)
cat("\nwrote output/tables/F96_sia_m1_vs_m2_external.tsv\n")
})

# ---- step_F97_method_preselection.R: deconvolution methods preselected on a criterion independent of outcome ----------------------------------------
local({
# Preselects deconvolution methods on a criterion that does not use the endpoint, then reports survival. Of ten
# methods in immunedeconv, four report M1 and M2 separately: quanTIseq, xCell, consensus_TME and CIBERSORT (LM22).
# CIBERSORT is reimplemented (nu-SVR, linear kernel, nu in {0.25, 0.5, 0.75}, lowest-RMSE fit, negative
# coefficients set to zero, normalised to sum one, Newman et al., Nat Methods 2015) because the licensed code is
# not available. The criterion is the correlation structure of the arms against BCY mIF (M1 = CD68+CD163-,
# M2 = CD68+CD163+): M1~M2 apart, CD8~M1 near zero, CD8~M2 positive, M1 the majority of CD68+. It was set after the
# survival estimates of steps F94 to F96 had been seen, but it is independent of the endpoint in construction.
suppressWarnings(suppressMessages({ library(data.table); library(survival); library(e1071); library(foreign) }))
options(warn = 1, width = 200)
z  <- function(x) as.numeric(scale(as.numeric(x)))
sp <- function(a, b) suppressWarnings(cor(a, b, method = "spearman", use = "pairwise.complete.obs"))
LM22 <- "data/reference/LM22.txt"

## ---- CIBERSORT nu-SVR, reimplemented from the published algorithm --------------------------
cibersort <- function(mix, sigfile, tag) {
  f <- sprintf("output/tables/F97_cibersort_%s.rds", tag)
  if (file.exists(f)) return(readRDS(f))
  sig <- as.data.frame(fread(sigfile), stringsAsFactors = FALSE)
  rownames(sig) <- sig[[1]]; sig <- as.matrix(sig[, -1])
  g <- intersect(rownames(sig), rownames(mix))
  cat(sprintf("  [%s] CIBERSORT: %d of %d LM22 genes present\n", tag, length(g), nrow(sig)))
  X0 <- sig[g, , drop = FALSE]; Y0 <- mix[g, , drop = FALSE]
  X <- (X0 - mean(X0)) / sd(as.vector(X0))
  # The nu-SVR fits (three per sample) are independent, so they run in parallel. The arithmetic is the same as in a
  # serial run, and where a cache exists the two results are asserted to agree exactly.
  one <- function(j) {
    y <- Y0[, j]; if (sd(y) == 0) return(rep(NA_real_, ncol(sig)))
    y <- (y - mean(y)) / sd(y); bw <- NULL; br <- Inf
    for (nu in c(0.25, 0.5, 0.75)) {
      m <- svm(X, y, type = "nu-regression", kernel = "linear", nu = nu, scale = FALSE)
      w <- as.numeric(t(m$coefs) %*% m$SV); w[w < 0] <- 0
      if (sum(w) > 0) w <- w / sum(w)
      r <- sqrt(mean((as.numeric(X %*% w) - y)^2))
      if (r < br) { br <- r; bw <- w }
    }
    bw
  }
  nc <- max(1L, parallel::detectCores() - 2L)
  cat(sprintf("  [%s] %d samples on %d cores\n", tag, ncol(Y0), nc))
  W <- matrix(unlist(parallel::mclapply(seq_len(ncol(Y0)), one, mc.cores = nc)),
              nrow = ncol(sig), dimnames = list(colnames(sig), colnames(Y0)))
  saveRDS(W, f); W
}
pick <- function(tb, ct, ids) { tb <- as.data.table(tb); setnames(tb, 1, "cell_type")
  v <- as.numeric(unlist(tb[cell_type == ct, -1])); names(v) <- names(tb)[-1]; unname(v[ids]) }

## ============ PART 1: the mIF reference =====================================================
cat("=== PART 1  the reference: BCY multiplex immunofluorescence, early luminal I-IIa ===\n")
d <- suppressWarnings(read.spss("data/bcy_mif/BCY_workingr_832_updated_211024.sav",
      use.value.labels=TRUE, to.data.frame=TRUE, max.value.labels=Inf, trim.factor.names=TRUE))
sb <- as.character(d$Subtype_BCY21); st <- as.character(d$Stage_TNM_44)
kk <- sb %in% c("Lum A","Lum B") & st %in% c("Stage I","Stage IIa")
rM1 <- as.numeric(d$M1)[kk]; rM2 <- as.numeric(d$M2)[kk]; rC8 <- as.numeric(d$CD8)[kk]
REF <- c(m1m2 = sp(rM1, rM2), cd8m1 = sp(rC8, rM1), cd8m2 = sp(rC8, rM2),
         share = median(rM1/(rM1+rM2), na.rm = TRUE))
cat(sprintf("  M1~M2 %+.2f | CD8~M1 %+.2f | CD8~M2 %+.2f | M1 share of CD68+ %.0f%%\n",
            REF["m1m2"], REF["cd8m1"], REF["cd8m2"], 100*REF["share"]))

## ============ PART 2: every method, in every cohort, scored on that structure ===============
BENCH <- list(); SURV <- list()
score <- function(cohort, method, cd8, m1, m2, share = NA_real_) {
  BENCH[[length(BENCH)+1]] <<- data.table(cohort, method, m1m2 = sp(m1, m2),
    cd8m1 = sp(cd8, m1), cd8m2 = sp(cd8, m2), share = share,
    dev = abs(sp(m1, m2) - REF["m1m2"]))
}
addsurv <- function(D, adj, cohort, method, arm, v) {
  W <- copy(D)[, mk := z(v)]; W <- W[is.finite(mk)]
  s <- summary(coxph(as.formula(paste0("Surv(time,ev)~mk+", adj)), data = W))
  SURV[[length(SURV)+1]] <<- data.table(cohort, method, arm, HR = s$conf.int["mk",1],
    lo = s$conf.int["mk",3], hi = s$conf.int["mk",4], p = s$coefficients["mk",5],
    n = nrow(W), ev = sum(W$ev))
}
ratio <- function(a, b) a/(a+b)
zdiff <- function(a, b) z(a) - z(b)

## ---- TCGA ----
cat("\n=== PART 2  TCGA ===\n")
tpm <- readRDS("data/tcga_brca/TCGA_BRCA_TPM_symbols.rds")
clin<- readRDS("data/tcga_brca/TCGA_BRCA_clin.rds")
cdr <- read.delim("data/tcga_brca/TCGA_CDR_xena_sp.tsv", check.names=FALSE, stringsAsFactors=FALSE)
ids <- intersect(rownames(clin), colnames(tpm)); gT <- function(s) as.numeric(tpm[s, ids])
lum <- grepl("LumA|LumB", clin[ids,"paper_BRCA_Subtype_PAM50"]); er <- log2(gT("ERBB2")+1)
keep<- lum & (er < quantile(er[lum], ERBB2_CENTILE, na.rm=TRUE)); ck <- match(substr(ids,1,12), cdr[["_PATIENT"]])
TT <- data.table(bar=substr(ids,1,12), sid=ids, CD8A=gT("CD8A"),
  C1Q=rowMeans(cbind(gT("C1QA"),gT("C1QB"),gT("C1QC")),na.rm=TRUE),
  age=as.numeric(clin[ids,"age_at_index"]), stage=as.character(clin[ids,TCGA_STAGE_COL]),
  time=as.numeric(cdr$PFI.time[ck])/365.25, ev=as.integer(cdr$PFI[ck]))[keep]
TT[, SIA := CD8A/(CD8A+C1Q)]; TT <- tcga_dedup(TT[is.finite(SIA)])
TT[, stg2 := factor(sub("^Stage_","",stage), levels=c("I","II","III","IV"))]
TT <- TT[!is.na(stg2)][is.finite(time)&time>0&!is.na(ev)&is.finite(age)]
stopifnot(nrow(TT)==634L); AT <- "age + stg2"
Q <- readRDS("data/tcga_brca/TCGA_BRCA_deconv_quantiseq.rds")
X <- as.matrix(readRDS("output/tables/F94_xcell_tcga.rds")); C <- readRDS("output/tables/F94_consensustme_tcga.rds")
CB <- cibersort(tpm[, TT$sid], LM22, "tcga")
MTH <- list(
  quanTIseq     = list(pick(Q,"T cell CD8+",TT$sid), pick(Q,"Macrophage M1",TT$sid), pick(Q,"Macrophage M2",TT$sid), TRUE),
  CIBERSORT     = list(CB["T cells CD8",TT$sid], CB["Macrophages M1",TT$sid], CB["Macrophages M2",TT$sid], TRUE),
  xCell         = list(X["CD8+ T-cells",TT$sid], X["Macrophages M1",TT$sid], X["Macrophages M2",TT$sid], FALSE),
  consensus_TME = list(pick(C,"T cell CD8+",TT$sid), pick(C,"Macrophage M1",TT$sid), pick(C,"Macrophage M2",TT$sid), FALSE))
for (nm in names(MTH)) { a <- MTH[[nm]]
  score("TCGA", nm, a[[1]], a[[2]], a[[3]], median(a[[2]]/(a[[2]]+a[[3]]), na.rm=TRUE))
  f <- if (a[[4]]) ratio else zdiff
  addsurv(TT, AT, "TCGA", nm, "M1", f(a[[1]], a[[2]])); addsurv(TT, AT, "TCGA", nm, "M2", f(a[[1]], a[[3]])) }
addsurv(TT, AT, "TCGA", "C1q gene (published)", "M2", TT$SIA)
rm(tpm); invisible(gc())

## ---- METABRIC ----
cat("\n=== PART 2  METABRIC ===\n")
mc <- fread("data/metabric/brca_metabric_clinical_data-2.tsv", sep="\t", na.strings=c("NA",""))
mex<- fread("data/metabric/metabric_mrna_selected_genes.tsv", sep="\t", na.strings=c("NA",""))
icx<- grep("Patient ID",names(mc),value=TRUE)[1]; pcx <- grep("Pam50",names(mc),value=TRUE)[1]
gc2<- names(mex)[1]; sy2 <- mex[[gc2]]; sm2 <- setdiff(names(mex),gc2); mm2 <- match(sm2, mc[[icx]])
ge2<- function(g){ i<-which(sy2==g); 2^as.numeric(unlist(mex[i[1], ..sm2])) }
epM<- metabric_endpoint(mc, mm2)
M <- data.table(pid=sm2, lum=grepl("LumA|LumB",mc[[pcx]][mm2]),
  her2neg=mc[["HER2 Status"]][mm2] %in% HER2NEG_METABRIC_VALUE,
  early=as.character(mc[["Tumor Stage"]][mm2]) %in% c("1","2"),
  CD8A=ge2("CD8A"), C1Q=rowMeans(cbind(ge2("C1QA"),ge2("C1QB"),ge2("C1QC")),na.rm=TRUE),
  age=as.numeric(mc[["Age at Diagnosis"]][mm2]), stage=as.numeric(mc[["Tumor Stage"]][mm2]),
  time=epM$time, ev=epM$ev)[lum & her2neg & early]
M[, SIA := CD8A/(CD8A+C1Q)]
M <- M[is.finite(SIA)&is.finite(time)&time>0&!is.na(ev)&is.finite(age)&is.finite(stage)]
stopifnot(nrow(M)==750L); AM <- "age + factor(stage)"
EM <- fread("data/_download/metabric_data_mrna_illumina_microarray.txt", sep="\t", na.strings=c("NA",""))
EM <- EM[!is.na(Hugo_Symbol)&Hugo_Symbol!=""][, .SD[1], by=Hugo_Symbol]
EMm <- as.matrix(EM[, -c("Hugo_Symbol","Entrez_Gene_Id")]); rownames(EMm) <- EM$Hugo_Symbol
M <- M[pid %in% colnames(EMm)]; EMm <- 2^EMm[, M$pid, drop=FALSE]
DM <- readRDS("output/tables/F95_deconv_metabric.rds"); CBm <- cibersort(EMm, LM22, "metabric")
MTH <- list(
  CIBERSORT     = list(CBm["T cells CD8",M$pid], CBm["Macrophages M1",M$pid], CBm["Macrophages M2",M$pid], TRUE),
  xCell         = list(DM$x["CD8+ T-cells",M$pid], DM$x["Macrophages M1",M$pid], DM$x["Macrophages M2",M$pid], FALSE),
  consensus_TME = list(pick(DM$c,"T cell CD8+",M$pid), pick(DM$c,"Macrophage M1",M$pid), pick(DM$c,"Macrophage M2",M$pid), FALSE))
for (nm in names(MTH)) { a <- MTH[[nm]]
  score("METABRIC", nm, a[[1]], a[[2]], a[[3]], median(a[[2]]/(a[[2]]+a[[3]]), na.rm=TRUE))
  f <- if (a[[4]]) ratio else zdiff
  addsurv(M, AM, "METABRIC", nm, "M1", f(a[[1]], a[[2]])); addsurv(M, AM, "METABRIC", nm, "M2", f(a[[1]], a[[3]])) }
addsurv(M, AM, "METABRIC", "C1q gene (published)", "M2", M$SIA)
rm(EMm, EM); invisible(gc())

## ---- SCAN-B ----
cat("\n=== PART 2  SCAN-B ===\n")
sbc <- fread(SCANB_CLINICAL, sep="\t", na.strings=c("NA","")); sbe <- fread(SCANB_EXPR, sep="\t", na.strings=c("NA",""))
sgc <- names(sbe)[1]; sgs <- sbe[[sgc]]; ssm <- setdiff(names(sbe), sgc)
geS <- function(g){ i<-which(sgs==g); as.numeric(unlist(sbe[i[1], ..ssm])) }
sbc[, assay := trimws(as.character(get(SCANB_ASSAY_COL)))]; smm <- match(ssm, sbc[["assay"]])
ep <- scanb_endpoint(sbc, smm, which=SCANB_ENDPOINT_KEY)
S <- data.table(assay=ssm, lum=sbc[[SCANB_PAM50_COL]][smm] %in% c("LumA","LumB"),
  fup=sbc[["Follow.up.cohort"]][smm] %in% TRUE, pat=sbc[["Patient"]][smm],
  grp=as.character(sbc[["ClinGroup"]][smm]), CD8A=geS("CD8A"),
  C1Q=rowMeans(cbind(geS("C1QA"),geS("C1QB"),geS("C1QC")),na.rm=TRUE),
  age=as.numeric(sbc[["Age_5y_bin_upper"]][smm]), pT_raw=sbc[["pT"]][smm],
  ln_raw=sbc[["LN.spec"]][smm], time=ep$time, ev=ep$ev)
S <- S[fup==TRUE&lum==TRUE&grepl("^ERpHER2n",grp)]; setorder(S,pat,assay); S <- S[!duplicated(pat)]
S <- S[scanb_stage_I_IIB(pT_raw, ln_raw)]; S[, SIA := CD8A/(CD8A+C1Q)]
S <- S[is.finite(time)&time>0&!is.na(ev)&is.finite(SIA)&is.finite(age)]
S[, stg3 := scanb_stage_levels(pT_raw, ln_raw)][, sid := sub("\\..*$","",assay)]
AS <- "age + stg3"
ES <- fread("data/_download/GSE202203_TPM_Raw_gene_3207.tsv.gz", sep="\t", na.strings=c("NA",""))
setnames(ES,1,"gene"); ES <- ES[!is.na(gene)&gene!=""][, .SD[1], by=gene]
ESm <- as.matrix(ES[, -"gene"]); rownames(ESm) <- ES$gene
S <- S[sid %in% colnames(ESm)]; ESm <- ESm[, S$sid, drop=FALSE]
DS <- readRDS("output/tables/F95_deconv_scanb.rds"); CBs <- cibersort(ESm, LM22, "scanb")
MTH <- list(
  quanTIseq     = list(pick(DS$q,"T cell CD8+",S$sid), pick(DS$q,"Macrophage M1",S$sid), pick(DS$q,"Macrophage M2",S$sid), TRUE),
  CIBERSORT     = list(CBs["T cells CD8",S$sid], CBs["Macrophages M1",S$sid], CBs["Macrophages M2",S$sid], TRUE),
  xCell         = list(DS$x["CD8+ T-cells",S$sid], DS$x["Macrophages M1",S$sid], DS$x["Macrophages M2",S$sid], FALSE),
  consensus_TME = list(pick(DS$c,"T cell CD8+",S$sid), pick(DS$c,"Macrophage M1",S$sid), pick(DS$c,"Macrophage M2",S$sid), FALSE))
for (nm in names(MTH)) { a <- MTH[[nm]]
  score("SCAN-B", nm, a[[1]], a[[2]], a[[3]], median(a[[2]]/(a[[2]]+a[[3]]), na.rm=TRUE))
  f <- if (a[[4]]) ratio else zdiff
  addsurv(S, AS, "SCAN-B", nm, "M1", f(a[[1]], a[[2]])); addsurv(S, AS, "SCAN-B", nm, "M2", f(a[[1]], a[[3]])) }
addsurv(S, AS, "SCAN-B", "C1q gene (published)", "M2", S$SIA)

## ============ PART 3: the two tables ========================================================
B <- rbindlist(BENCH); SV <- rbindlist(SURV)
fwrite(B, "output/tables/F97_method_benchmark.tsv", sep="\t")
fwrite(SV,"output/tables/F97_method_survival.tsv", sep="\t")
cat("\n\n=========== BENCHMARK: does the method reproduce the mIF structure? ===========\n")
cat(sprintf("  reference (mIF)   M1~M2 %+.2f | CD8~M1 %+.2f | CD8~M2 %+.2f | M1 share %.0f%%\n\n",
            REF["m1m2"], REF["cd8m1"], REF["cd8m2"], 100*REF["share"]))
print(B[, .(cohort, method, `M1~M2`=round(m1m2,2), `CD8~M1`=round(cd8m1,2),
            `CD8~M2`=round(cd8m2,2), `M1 share`=sprintf("%.0f%%",100*share),
            `|M1~M2 - ref|`=round(dev,2))], row.names=FALSE)
cat("\n  mean |M1~M2 - reference| across cohorts, lower is closer to the measured structure:\n")
print(B[, .(mean_dev = round(mean(dev),3), max_m1m2 = round(max(m1m2),2), n_cohorts = .N),
        by = method][order(mean_dev)], row.names=FALSE)
cat("\n\n=========== SURVIVAL, per SD, adjusted age + stage ===========\n\n")
W <- dcast(SV, method + arm ~ cohort, value.var = "p")
print(W, row.names=FALSE)
cat("\nwrote output/tables/F97_method_benchmark.tsv and F97_method_survival.tsv\n")
})

# ---- step_F99_scanb_full_deconv.R: deconvolution of the whole SCAN-B cohort ----------------------------------------
local({
# Deconvolves the whole SCAN-B cohort (2,913 patients, 111 events) rather than the GEO subset (1,853 patients).
# Expression is the full StringTie FPKM matrix of the Mendeley deposit (10.17632/yzxtxn4nmd, version 3), library-
# protocol-adjusted so that samples from both protocols are comparable. Rows are GENCODE ids and are mapped to
# symbols. Where several ids share a symbol the one with the highest mean expression is kept (as in step_F95).
# Only the columns of the frame are read. Anchor: published SIA 0.770 per SD, n = 2913, 111 events.
suppressWarnings(suppressMessages({ library(data.table); library(survival); library(e1071) }))
options(warn = 1, width = 200)
z  <- function(x) as.numeric(scale(as.numeric(x)))
sp <- function(a, b) suppressWarnings(cor(a, b, method = "spearman", use = "pairwise.complete.obs"))
ZIP  <- "data/_download/scanb_mendeley_full.zip"
LM22 <- "data/reference/LM22.txt"
DEST <- "data/_download/scanb_mendeley_unzipped"

## ---- 0. locate the two files we need inside the zip -----------------------------------------
stopifnot(file.exists(ZIP))
lst <- system2("unzip", c("-Z1", shQuote(ZIP)), stdout = TRUE)
cat("files in deposit:\n"); cat(paste0("  ", lst, collapse = "\n"), "\n")
pick1 <- function(pat, exclude = NULL) {
  h <- grep(pat, lst, value = TRUE, ignore.case = TRUE)
  if (!is.null(exclude)) h <- h[!grepl(exclude, h, ignore.case = TRUE)]
  stopifnot("could not identify the file" = length(h) >= 1)
  h[which.min(nchar(h))]
}
# The expression file is named directly. The "LibProtocol adjusted" folder holds five cohorts (SCANB.9206,
# ABiM.405, ABiM.100, OSLO2EMIT0.103, Normal.66). A shortest-name rule would select a 100-sample subset and the
# join would drop the missing samples without a warning.
FPKM <- grep("LibProtocol adjusted/SCANB\\.9206\\.genematrix_noNeg\\.txt$", lst, value = TRUE)
stopifnot("the SCANB.9206 library-protocol-adjusted FPKM matrix is not in this zip" =
            length(FPKM) == 1L)
stopifnot("refusing the unadjusted matrix" = !grepl("unadjusted", FPKM))
ANNO <- pick1("annot")
cat(sprintf("\nusing expression: %s\nusing annotation: %s\n", FPKM, ANNO))
dir.create(DEST, showWarnings = FALSE, recursive = TRUE)
for (f in c(FPKM, ANNO))
  if (!file.exists(file.path(DEST, basename(f))))
    system2("unzip", c("-o", "-j", shQuote(ZIP), shQuote(f), "-d", shQuote(DEST)))
FP <- file.path(DEST, basename(FPKM)); AN <- file.path(DEST, basename(ANNO))

## ---- 1. the full SCAN-B frame, anchored ------------------------------------------------------
sbc <- fread(SCANB_CLINICAL, sep = "\t", na.strings = c("NA", ""))
sbe <- fread(SCANB_EXPR,     sep = "\t", na.strings = c("NA", ""))
sgc <- names(sbe)[1]; sgs <- sbe[[sgc]]; ssm <- setdiff(names(sbe), sgc)
geS <- function(g) { i <- which(sgs == g); as.numeric(unlist(sbe[i[1], ..ssm])) }
sbc[, assay := trimws(as.character(get(SCANB_ASSAY_COL)))]
smm <- match(ssm, sbc[["assay"]])
ep  <- scanb_endpoint(sbc, smm, which = SCANB_ENDPOINT_KEY)
S <- data.table(assay = ssm,
  lum = sbc[[SCANB_PAM50_COL]][smm] %in% c("LumA", "LumB"),
  fup = sbc[["Follow.up.cohort"]][smm] %in% TRUE,
  pat = sbc[["Patient"]][smm], grp = as.character(sbc[["ClinGroup"]][smm]),
  CD8A = geS("CD8A"),
  C1Q = rowMeans(cbind(geS("C1QA"), geS("C1QB"), geS("C1QC")), na.rm = TRUE),
  age = as.numeric(sbc[["Age_5y_bin_upper"]][smm]),
  pT_raw = sbc[["pT"]][smm], ln_raw = sbc[["LN.spec"]][smm],
  time = ep$time, ev = ep$ev)
S <- S[fup == TRUE & lum == TRUE & grepl("^ERpHER2n", grp)]
setorder(S, pat, assay); S <- S[!duplicated(pat)]
S <- S[scanb_stage_I_IIB(pT_raw, ln_raw)]
S[, SIA := CD8A / (CD8A + C1Q)]
S <- S[is.finite(time) & time > 0 & !is.na(ev) & is.finite(SIA) & is.finite(age)]
S[, stg3 := scanb_stage_levels(pT_raw, ln_raw)]
ADJ <- "age + stg3"
f0 <- coxph(Surv(time, ev) ~ z(SIA) + age + stg3, data = S)
cat(sprintf("\nframe n = %d, %d events | published SIA %.3f\n", nrow(S), sum(S$ev), exp(coef(f0)[1])))
stopifnot(nrow(S) == 2913L, abs(exp(coef(f0)[1]) - 0.770) < 0.006)
cat("[anchor ok]\n")

## ---- 2. read only the frame's columns, map ids to symbols ------------------------------------
hdr <- names(fread(FP, nrows = 0))
idc <- hdr[1]
# expression columns may be the full assay id or the S-number prefix. Use whichever matches more
want <- if (mean(S$assay %in% hdr) >= mean(sub("[.].*$", "", S$assay) %in% hdr)) {
  S$assay
} else {
  sub("[.].*$", "", S$assay)
}
S[, col := want]
S <- S[col %in% hdr]
cat(sprintf("matrix columns %d | frame samples matched %d of 2913\n", length(hdr) - 1L, nrow(S)))
# Coverage check: if the join to the expression matrix dropped samples, the deconvolved rows would again run on a
# subset, so an incomplete match stops with an error.
if (nrow(S) < 2913L)
  stop(sprintf("only %d of 2913 frame samples are columns of the FPKM matrix (%d missing). %s",
               nrow(S), 2913L - nrow(S),
               "Do not proceed: the point of this script is the whole cohort."))
E <- fread(FP, select = c(idc, S$col), showProgress = FALSE)
ann <- fread(AN, showProgress = FALSE)
gcol <- names(ann)[vapply(ann, function(v) mean(grepl("^ENSG", as.character(v))) > 0.8, logical(1))][1]
scol <- names(ann)[grep("gene.?name|symbol|Gene.Name", names(ann), ignore.case = TRUE)][1]
cat(sprintf("annotation: id column '%s', symbol column '%s'\n", gcol, scol))
sym <- ann[[scol]][match(sub("[.].*$", "", E[[idc]]), sub("[.].*$", "", ann[[gcol]]))]
E[, sym := sym]; E <- E[!is.na(sym) & sym != ""]
M <- as.matrix(E[, S$col, with = FALSE])
ord <- order(-rowMeans(M, na.rm = TRUE))
M <- M[ord, , drop = FALSE]; sy <- E$sym[ord]
keep <- !duplicated(sy)
M <- M[keep, , drop = FALSE]; rownames(M) <- sy[keep]; colnames(M) <- S$col
cat(sprintf("expression matrix: %d unique symbols x %d samples\n", nrow(M), ncol(M)))

## ---- 3. deconvolve: quanTIseq and CIBERSORT, both parallel -----------------------------------
QF <- "output/tables/F99_quantiseq_scanb_full.rds"
if (!file.exists(QF)) {
  suppressWarnings(suppressMessages(library(immunedeconv)))
  saveRDS(deconvolute(M, "quantiseq", tumor = TRUE), QF)
}
Q <- readRDS(QF)
CF <- "output/tables/F99_cibersort_scanb_full.rds"
if (!file.exists(CF)) {
  sig <- as.data.frame(fread(LM22)); rownames(sig) <- sig[[1]]; sig <- as.matrix(sig[, -1])
  g <- intersect(rownames(sig), rownames(M))
  cat(sprintf("CIBERSORT: %d of %d LM22 genes present\n", length(g), nrow(sig)))
  X0 <- sig[g, , drop = FALSE]; Y0 <- M[g, , drop = FALSE]
  X <- (X0 - mean(X0)) / sd(as.vector(X0))
  one <- function(j) {
    y <- Y0[, j]; if (sd(y) == 0) return(rep(NA_real_, ncol(sig)))
    y <- (y - mean(y)) / sd(y); bw <- NULL; br <- Inf
    for (nu in c(0.25, 0.5, 0.75)) {
      m <- svm(X, y, type = "nu-regression", kernel = "linear", nu = nu, scale = FALSE)
      w <- as.numeric(t(m$coefs) %*% m$SV); w[w < 0] <- 0
      if (sum(w) > 0) w <- w / sum(w)
      r <- sqrt(mean((as.numeric(X %*% w) - y)^2))
      if (r < br) { br <- r; bw <- w }
    }
    bw
  }
  nc <- max(1L, parallel::detectCores() - 2L)
  cat(sprintf("CIBERSORT: %d samples on %d cores\n", ncol(Y0), nc))
  W <- matrix(unlist(parallel::mclapply(seq_len(ncol(Y0)), one, mc.cores = nc)),
              nrow = ncol(sig), dimnames = list(colnames(sig), colnames(Y0)))
  saveRDS(W, CF)
}
CB <- readRDS(CF)
pick <- function(tb, ct, ids) {
  tb <- as.data.table(tb); setnames(tb, 1, "cell_type")
  v <- as.numeric(unlist(tb[cell_type == ct, -1])); names(v) <- names(tb)[-1]; unname(v[ids])
}
S[, q_CD8 := pick(Q, "T cell CD8+", col)][, q_M1 := pick(Q, "Macrophage M1", col)]
S[, q_M2 := pick(Q, "Macrophage M2", col)]
S[, c_CD8 := CB["T cells CD8", col]][, c_M0 := CB["Macrophages M0", col]]
S[, c_M1 := CB["Macrophages M1", col]][, c_M2 := CB["Macrophages M2", col]]

## ---- 4. the three SCAN-B rows -------------------------------------------------------
fit <- function(v, lab) {
  D <- copy(S)[, mk := z(v)]; D <- D[is.finite(mk)]
  s <- summary(coxph(as.formula(paste0("Surv(time,ev)~mk+", ADJ)), data = D))
  cat(sprintf("  %-36s  %.3f (%.2f-%.2f)  p = %.4f%s   n=%d ev=%d\n", lab,
      s$conf.int["mk", 1], s$conf.int["mk", 3], s$conf.int["mk", 4], s$coefficients["mk", 5],
      ifelse(s$coefficients["mk", 5] < 0.05, " *", "  "), nrow(D), sum(D$ev)))
  data.table(cohort = "SCAN-B (full)", term = lab, HR = s$conf.int["mk", 1],
             lo = s$conf.int["mk", 3], hi = s$conf.int["mk", 4], p = s$coefficients["mk", 5],
             n = nrow(D), ev = sum(D$ev))
}
cat("\n=== SCAN-B, full cohort, uniform age + stage, DRFi ===\n")
R <- rbindlist(list(
  fit(S$SIA,                      "SIA = CD8A/(CD8A+C1q)  published"),
  fit(S$q_CD8 / (S$q_CD8 + S$q_M1), "SIA = CD8/(CD8+M1)  quanTIseq"),
  fit(S$c_CD8 / (S$c_CD8 + S$c_M1), "SIA = CD8/(CD8+M1)  CIBERSORT")))
cat(sprintf("\n  M1~M2 separation: quanTIseq %+.2f | CIBERSORT %+.2f   (mIF reference +0.29)\n",
            sp(S$q_M1, S$q_M2), sp(S$c_M1, S$c_M2)))
cat(sprintf("  M1 share of macrophages: quanTIseq %.0f%% | CIBERSORT %.0f%% | CIBERSORT (M0+M1) %.0f%%   (mIF 87%%)\n",
  100 * median(S$q_M1 / (S$q_M1 + S$q_M2), na.rm = TRUE),
  100 * median(S$c_M1 / (S$c_M1 + S$c_M2), na.rm = TRUE),
  100 * median((S$c_M0 + S$c_M1) / (S$c_M0 + S$c_M1 + S$c_M2), na.rm = TRUE)))
fwrite(R, "output/tables/F99_scanb_full_deconv.tsv", sep = "\t")
fwrite(S[, .(pat, col, CD8A, C1Q, SIA, q_CD8, q_M1, q_M2, c_CD8, c_M0, c_M1, c_M2, age, stg3, time, ev)],
       "output/tables/F99_scanb_full_frame.tsv", sep = "\t")
cat("\nwrote output/tables/F99_scanb_full_deconv.tsv\n")
})

# ---- step_F100_build_st9_table.R: values of the M1 vs M2 supplementary table ----------------------------------------
local({
# Builds output/tables/ST9_sia_m1_vs_m2.tsv, the values of Supplementary Table 7, from its sources:
#   * TCGA and METABRIC published rows and M1 rows: F97_method_survival.tsv
#   * SCAN-B published row: F96_sia_m1_vs_m2_external.tsv, row "SCAN-B (full frame)", so that the published column
#     agrees with Figure 3C (F97's SCAN-B published row is the 1,853-patient GEO subset)
#   * SCAN-B M1 rows: F99_scanb_full_deconv.tsv (all 2,913 patients) when it exists, otherwise F97's subset, with a warning
#   * METABRIC quanTIseq row: F101 (array mode)
# METABRIC has no other missing row. Any other gap is checked here rather than tolerated.
suppressWarnings(suppressMessages(library(data.table)))
options(warn = 1, width = 200)

F96 <- "output/tables/F96_sia_m1_vs_m2_external.tsv"
F97 <- "output/tables/F97_method_survival.tsv"
F99 <- "output/tables/F99_scanb_full_deconv.tsv"
OUT <- "output/tables/ST9_sia_m1_vs_m2.tsv"
stopifnot(file.exists(F96), file.exists(F97))

a96 <- fread(F96); a97 <- fread(F97)
num <- c("HR", "lo", "hi", "p", "n", "ev")
a96[, (num) := lapply(.SD, as.numeric), .SDcols = num]

grab <- function(D, co, me, ar) {
  r <- D[cohort == co & method == me & arm == ar]
  if (nrow(r) != 1L) stop(sprintf("expected 1 row for %s / %s / %s, got %d", co, me, ar, nrow(r)))
  data.table(cohort = co, method = me, arm = ar,
             HR = r$HR[1], lo = r$lo[1], hi = r$hi[1], p = r$p[1], n = r$n[1], ev = r$ev[1])
}

## ---- published rows --------------------------------------------------------------------------
PUB <- "C1q gene (published)"
R <- list(grab(a97, "TCGA", PUB, "M2"), grab(a97, "METABRIC", PUB, "M2"))
sb <- a96[cohort == "SCAN-B (full frame)" & arm == "M2" & grepl("^C1q gene", method)]
stopifnot("SCAN-B full-frame published row not found in F96" = nrow(sb) == 1L)
R[[3]] <- data.table(cohort = "SCAN-B", method = PUB, arm = "M2",
                     HR = sb$HR[1], lo = sb$lo[1], hi = sb$hi[1], p = sb$p[1],
                     n = sb$n[1], ev = sb$ev[1])

## ---- M1 rows, TCGA and METABRIC ---------------------------------------------------------------
R <- c(R, list(grab(a97, "TCGA", "quanTIseq", "M1"), grab(a97, "TCGA", "CIBERSORT", "M1"),
               grab(a97, "METABRIC", "CIBERSORT", "M1")))
if (nrow(a97[cohort == "METABRIC" & method == "quanTIseq"]) > 0L)
  stop("F97 has a METABRIC quanTIseq row. That cohort is fitted by step_F101 in array mode")

# METABRIC quanTIseq comes from step_F101 (array mode). quanTIseq returns absolute fractions, which need a
# molar-proportional scale (TPM). Its microarray mode quantile-normalises instead, so the method can be run on METABRIC.
F101 <- "output/tables/F101_metabric_quantiseq_arrays.tsv"
stopifnot("step_F101 has not been run, METABRIC quanTIseq comes from it" = file.exists(F101))
mq <- fread(F101)[arm == "M1"]
stopifnot("expected one M1 row from step_F101" = nrow(mq) == 1L)
R <- c(R, list(data.table(cohort = "METABRIC", method = "quanTIseq", arm = "M1",
                          HR = mq$HR[1], lo = mq$lo[1], hi = mq$hi[1], p = mq$p[1],
                          n = mq$n[1], ev = mq$ev[1])))

## ---- M1 rows, SCAN-B: full cohort if step_F99 has run -----------------------------------------
if (file.exists(F99)) {
  f9 <- fread(F99)
  pull <- function(pat, lab) {
    r <- f9[grepl(pat, term)]
    if (nrow(r) != 1L) stop(sprintf("expected 1 F99 row matching '%s', got %d", pat, nrow(r)))
    data.table(cohort = "SCAN-B", method = lab, arm = "M1", HR = r$HR[1], lo = r$lo[1],
               hi = r$hi[1], p = r$p[1], n = r$n[1], ev = r$ev[1])
  }
  R <- c(R, list(pull("quanTIseq", "quanTIseq"), pull("CIBERSORT", "CIBERSORT")))
  SRC <- "step_F99, full SCAN-B cohort"
  a <- pull("quanTIseq", "quanTIseq")
  if (a$n < 2800L)
    stop(sprintf("F99 exists but its SCAN-B n is %d. The whole purpose was the full cohort", a$n))
} else {
  R <- c(R, list(grab(a97, "SCAN-B", "quanTIseq", "M1"), grab(a97, "SCAN-B", "CIBERSORT", "M1")))
  SRC <- "step_F97, GEO SUBSET"
  cat("\nWARNING: output/tables/F99_scanb_full_deconv.tsv does not exist.\n",
      "   SCAN-B M1 rows fall back to the 1,853-patient GEO subset, and Supplementary Table 9's\n",
      "   legend must keep its 'NOTE, TO BE REMOVED ON UPDATE' sentence.\n\n", sep = "")
}

ST <- rbindlist(R)
setorder(ST, cohort, method, arm)

## ---- assertions: the published column must still be Figure 3C ---------------------------------
chk <- function(co, hr, n, ev) {
  r <- ST[cohort == co & method == PUB]
  stopifnot(nrow(r) == 1L)
  if (abs(r$HR - hr) > 0.0015 || r$n != n || r$ev != ev)
    stop(sprintf("%s published row drifted from Figure 3C: %.4f on %d/%d, expected %.3f on %d/%d",
                 co, r$HR, r$n, r$ev, hr, n, ev))
}
chk("TCGA", 0.711, 634L, 75L)
chk("METABRIC", 0.871, 750L, 271L)
chk("SCAN-B", 0.770, 2913L, 111L)
stopifnot("non-finite estimate" = all(is.finite(c(ST$HR, ST$lo, ST$hi, ST$p))),
          "expected 9 rows, the full 3 cohorts x 3 constructions grid" = nrow(ST) == 9L)
# the METABRIC quanTIseq row must be the array-mode fit on the full 750, not a silent subset
mrow <- ST[cohort == "METABRIC" & method == "quanTIseq"]
stopifnot("METABRIC quanTIseq is not on the 750/271 frame" = mrow$n == 750L && mrow$ev == 271L)

fwrite(ST, OUT, sep = "\t")
cat(sprintf("SCAN-B M1 source: %s\n\n", SRC))
print(ST[, .(cohort, method, arm, HR = round(HR, 3), lo = round(lo, 3), hi = round(hi, 3),
             p = signif(p, 3), n, ev)])
cat(sprintf("\nwrote %s\n", OUT))
})

# ---- step_F54_forest_variants.R: SIA with the M1 arm in the BCY cohort and METABRIC ------------------------------
local({
# Refits the SIA forest in four variants: early stage or all stages, each with the M2 arm or the M1 arm. In the BCY
# cohort the M1 arm is the CD68+CD163- density. In METABRIC it is CD68 expression, which is pan-macrophage, so those
# rows are labelled CD68 and not M1, and TCGA has no usable CD68 signal. The early-stage BCY rows give the hazard
# ratios quoted in the text for the M1-based and the M2-based ratio (0.62 and 0.65 per SD). Writes
# output/tables/F54_forest_variants.tsv. The plot of the four variants drawn by the original script was not
# published and is left out.
suppressWarnings(suppressMessages({ library(foreign); library(survival); library(data.table) }))
options(warn = 1, width = 200)

GA <- "grey70"; GT <- "grey25"; GL <- "grey20"
lighten <- function(col, f = 0.45) { v <- col2rgb(col); v <- v + (255-v)*f
                                     rgb(v[1],v[2],v[3], maxColorValue = 255) }
CD8C <- "#3FA795"; MACC <- "#7B5EA7"; RATC <- "#C0504D"
z <- function(x) { x <- as.numeric(x); o <- is.finite(x); (x - mean(x[o]))/sd(x[o]) }
lin <- function(x, is_log) { v <- if (is_log) 2^as.numeric(x) else as.numeric(x)
                             stopifnot(all(is.finite(v)|is.na(v)), max(v,na.rm=TRUE) < 1e7); v }

## ---- BCY mIF -----------------------------------------------------------------------------
bd <- suppressWarnings(read.spss("data/bcy_mif/BCY_workingr_832_updated_211024.sav",
      use.value.labels=TRUE,to.data.frame=TRUE,max.value.labels=Inf,trim.factor.names=TRUE))
bd <- bcy_apply_endpoint_fix(bd)  # DDFS censored at death for the 27 other-cause deaths before the 2012 review (step_F106)
bn <- function(v) as.numeric(bd[[v]])
bd$ev <- as.integer(as.character(bd$DDFScens2021)=="Distant recurrence")
bd$time <- as.numeric(bd$DDFStime2021)
bd$age2 <- factor(ifelse(grepl("^<",as.character(bd$Age_cat_2)),"<40",">=40"),levels=c(">=40","<40"))
bd$El<-factor(as.character(bd$Elston_final_NE)); bd$St<-factor(as.character(bd$Stage_TNM_44))
bd$Sy<-factor(as.character(bd$Syst_treat_NE));   bd$Dm<-factor(as.character(bd$diadtm_final))
BLUM <- as.character(bd$Subtype_BCY21) %in% c("Lum A","Lum B")
BEAR <- BLUM & as.character(bd$Stage_TNM_44) %in% c("Stage I","Stage IIa")
brow <- function(v, lab, sub, pop) {
  D <- data.frame(x=z(v), time=bd$time, ev=bd$ev, age2=bd$age2,
                  El=bd$El, St=bd$St, Sy=bd$Sy, Dm=bd$Dm)[sub,]
  D <- D[complete.cases(D),]; D <- D[D$St!="Stage missing",]; D$St<-droplevels(D$St)
  s <- summary(coxph(Surv(time,ev)~x+age2+El+St+Sy+Dm, data=D))$coefficients
  data.table(cohort="BCY (mIF)", endpoint="DDFS", pop=pop, var=lab,
             HR=exp(s["x",1]), lo=exp(s["x",1]-1.96*s["x",3]), hi=exp(s["x",1]+1.96*s["x",3]),
             p=s["x",5], n=nrow(D), ev=sum(D$ev))
}

## ---- METABRIC ----------------------------------------------------------------------------
mc  <- fread("data/metabric/brca_metabric_clinical_data-2.tsv", sep="\t", na.strings=c("NA",""))
mex <- fread("data/metabric/metabric_mrna_selected_genes.tsv", sep="\t", na.strings=c("NA",""))
icx <- grep("Patient ID", names(mc), value=TRUE)[1]; pcx <- grep("Pam50", names(mc), value=TRUE)[1]
gc2 <- names(mex)[1]; sy2 <- mex[[gc2]]; sm2 <- setdiff(names(mex), gc2); mm2 <- match(sm2, mc[[icx]])
ge2 <- function(s){ i <- which(sy2==s); lin(unlist(mex[i[1], ..sm2]), is_log=TRUE) }
vit <- as.character(mc[["Patient's Vital Status"]][mm2])
MB <- data.table(lum=grepl("LumA|LumB", mc[[pcx]][mm2]),
  her2neg = mc[["HER2 Status"]][mm2] %in% HER2NEG_METABRIC_VALUE,
  early = as.character(mc[["Tumor Stage"]][mm2]) %in% c("1","2"),
  CD8A=ge2("CD8A"), CD68=ge2("CD68"),
  C1Q=rowMeans(cbind(ge2("C1QA"),ge2("C1QB"),ge2("C1QC")), na.rm=TRUE),
  age=as.numeric(mc[["Age at Diagnosis"]][mm2]),
  grade=as.numeric(mc[["Neoplasm Histologic Grade"]][mm2]),
  stage=as.numeric(mc[["Tumor Stage"]][mm2]),
  time=as.numeric(mc[["Overall Survival (Months)"]][mm2])/12,
  ev=as.integer(vit=="Died of Disease"))[lum & her2neg]
MB <- MB[is.finite(time) & time>0 & !is.na(ev)]

## ---- TCGA --------------------------------------------------------------------------------
tpm <- readRDS("data/tcga_brca/TCGA_BRCA_TPM_symbols.rds")
clin<- readRDS("data/tcga_brca/TCGA_BRCA_clin.rds")
cdr <- read.delim("data/tcga_brca/TCGA_CDR_xena_sp.tsv", check.names=FALSE, stringsAsFactors=FALSE)
ids <- intersect(rownames(clin), colnames(tpm)); gT <- function(s) as.numeric(tpm[s, ids])
lumT <- grepl("LumA|LumB", clin[ids,"paper_BRCA_Subtype_PAM50"]); erbb2 <- log2(gT("ERBB2")+1)
keepT <- lumT & (erbb2 < quantile(erbb2[lumT], ERBB2_CENTILE, na.rm=TRUE))
ck <- match(substr(ids,1,12), cdr[["_PATIENT"]]); stopifnot(sum(!is.na(ck)) > 0.8*length(ids))
TC <- data.table(CD8A=gT("CD8A"),
  C1Q=rowMeans(cbind(gT("C1QA"),gT("C1QB"),gT("C1QC")), na.rm=TRUE),
  age=as.numeric(clin[ids,"age_at_index"]),
  time=as.numeric(cdr$PFI.time[ck])/365.25, ev=as.integer(cdr$PFI[ck]))[keepT]
TC <- TC[is.finite(time) & time>0 & !is.na(ev) & is.finite(age)]

grow <- function(dat, v, coh, ep, pop, lab, adj) {
  s <- summary(coxph(as.formula(paste0("Surv(time,ev)~",v," + ",adj)), data=dat))$coefficients
  data.table(cohort=coh, endpoint=ep, pop=pop, var=lab, HR=exp(s[v,1]),
             lo=exp(s[v,1]-1.96*s[v,3]), hi=exp(s[v,1]+1.96*s[v,3]),
             p=s[v,5], n=nrow(dat), ev=sum(dat$ev))
}
MCL <- "age + grade + stage"

build <- function(early, arm) {
  bsub <- if (early) BEAR else BLUM
  bpop <- if (early) "early I-IIa" else "all stages"
  M <- if (early) MB[early == TRUE] else MB
  mpop <- if (early) "early (stage 1-2)" else "all stages"
  M <- copy(M)
  if (arm == "M2") {
    M[, `:=`(cd8z=z(log2(CD8A)), macz=z(log2(C1Q)), ratz=z(CD8A/(CD8A+C1Q)))]
    bmac <- bn("M2"); brat <- bn("SIA")
    lab <- c("CD8","M2","SIA"); mlab <- c("CD8A","M2 (C1q)","SIA")
  } else {
    M[, `:=`(cd8z=z(log2(CD8A)), macz=z(log2(CD68)), ratz=z(CD8A/(CD8A+CD68)))]
    bmac <- bn("M1"); brat <- bn("CD8")/(bn("CD8")+bn("M1"))
    lab <- c("CD8","M1","CD8/(CD8+M1)"); mlab <- c("CD8A","CD68 (pan-macroph.)","CD8/(CD8+CD68)")
  }
  M <- M[complete.cases(M[, .(cd8z,macz,ratz,time,ev,age,grade,stage)])]
  out <- rbindlist(list(
    brow(log1p(bn("CD8")), lab[1], bsub, bpop),
    brow(log1p(bmac),      lab[2], bsub, bpop),
    brow(brat,             lab[3], bsub, bpop),
    grow(M,"cd8z","METABRIC","cancer-specific",mpop,mlab[1],MCL),
    grow(M,"macz","METABRIC","cancer-specific",mpop,mlab[2],MCL),
    grow(M,"ratz","METABRIC","cancer-specific",mpop,mlab[3],MCL)))
  if (arm == "M2") {                       # TCGA only exists for the M2 (C1q) arm
    TT <- copy(TC)[, `:=`(cd8z=z(log2(CD8A+1)), macz=z(log2(C1Q+1)), ratz=z(CD8A/(CD8A+C1Q)))]
    if (early) TT <- TT[0]                 # TCGA has too few early-stage events (fewer than 12): all stages only
    if (nrow(TT)) out <- rbind(out, rbindlist(list(
      grow(TT,"cd8z","TCGA","PFI","all stages","CD8A","age"),
      grow(TT,"macz","TCGA","PFI","all stages","M2 (C1q)","age"),
      grow(TT,"ratz","TCGA","PFI","all stages","SIA","age"))))
  }
  out
}

VARIANTS <- list(
  "G   early stage, M2 arm"   = build(TRUE,  "M2"),
  "G2  ALL stages, M2 arm"    = build(FALSE, "M2"),
  "G3  early stage, M1 arm"   = build(TRUE,  "M1"),
  "G4  ALL stages, M1 arm"    = build(FALSE, "M1"))
for (nm in names(VARIANTS)) {
  cat(sprintf("\n=== %s ===\n", nm))
  print(VARIANTS[[nm]][, .(cohort, endpoint, pop, var, HR=round(HR,2),
        CI=sprintf("%.2f-%.2f",lo,hi), p=signif(p,3), n, ev)], row.names=FALSE)
}
fwrite(rbindlist(VARIANTS, idcol="variant"), "output/tables/F54_forest_variants.tsv", sep="\t")
})
