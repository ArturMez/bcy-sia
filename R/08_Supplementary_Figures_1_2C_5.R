# =====================================================================================
# 08_Supplementary_Figures_1_2C_5.R: myeloid two-endpoint table, Supplementary Figure 5,
# Supplementary Figure 1, and Supplementary Figure 2 panel C.
#
# Published items: Supplementary Figure 5 (A-D) -> output/figures/Supplementary_Figure_5.pdf,
# Supplementary Figure 1 (A flow, B cohorts) -> output/figures/Supplementary_Figure_1.pdf,
# Supplementary Figure 2 panel C (BCSS by subtype) -> output/figures/FS1_panels/Supp2C_overlay.pdf
# (the page assembly of Supplementary Figure 2 is not in the repository).
# The script names step_FS2 and step_FS5 are historical: step_FS2 builds Supplementary Figure 5
# and step_FS5 builds Supplementary Figure 1.
#
# Run from the repository root:  Rscript R/08_Supplementary_Figures_1_2C_5.R
#
# Inputs (under data/): bcy_mif/BCY_workingr_832_updated_211024.sav and
#   bcy_mif/BCY_endpoint_time_patch.tsv, bcy_mif/Tissue_category_areas.txt,
#   spatial_factory/DEN_per_roi.tsv, tcga_brca/, metabric/, scanb/ (external_cohorts()).
#   From earlier scripts (output/tables/): F2_visual_vs_digital.tsv (R/03), F89_three_cohort_forest.tsv
#   and F2B_age_gradient_forest.tsv (R/02-R/06).
# Outputs: output/tables/F2C_draft_myeloid_log.tsv, F105_myeloid_two_endpoints_log.tsv,
#   FS2_bcss_measures.tsv, FS2_bcss_age.tsv, FS1b_supp2C_bcss_by_subtype.tsv, figures as above
#   plus panels under output/figures/.
#
# Original scripts merged, in order: step_F2C_draft_myeloid.R (its command-line argument is set
#   to "log"), step_F105_myeloid_two_endpoints.R, step_FS2_build_supp_figure2.R,
#   step_FS5_build_supp_figure5.R, step_FS1b_supp2_panelC_bcss_subtype.R.
#   Each section is the original code with setwd() and the library sourcing removed and paths
#   made relative to the repository root.
# In step_FS2 the line that copied the figure to a delivery folder is dropped: figures are
#   written directly to output/figures, and file.copy() refuses to copy a file onto itself.
# Figure sections stop before drawing if this R build rounds letter positions (see README,
#   Software environment).
# =====================================================================================

source("R/00_functions.R")

# ---- step_F2C_draft_myeloid.R: Figure 2C with myeloid rows, log scale ----------------------------------
local({
# Cox hazard ratios for the Figure 2C measures plus the three myeloid populations (M1, M2, Myeloid), in
# early stage I-IIa Luminal A and B disease, DDFS, full clinical model. Population, transform and model are
# those of Figure 2C: digital measures as z of log1p density (per SD), the visual score as its 1-3 grade
# (per category). The five published rows are asserted against output/tables/F2_visual_vs_digital.tsv
# before anything is drawn. Output: output/tables/F2C_draft_myeloid_log.tsv, the reference for step_F105.
suppressWarnings(suppressMessages({ library(foreign); library(survival); library(data.table) }))
options(warn = 1)
OUT <- "output/figures/F2C_draft"; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

d <- suppressWarnings(read.spss("data/bcy_mif/BCY_workingr_832_updated_211024.sav",
      use.value.labels = TRUE, to.data.frame = TRUE, max.value.labels = Inf, trim.factor.names = TRUE))
d <- bcy_apply_endpoint_fix(d)  # DDFS censored at death for the 27 other-cause deaths before the 2012 review
n_ <- function(v) as.numeric(d[[v]])
z  <- function(x) { x <- as.numeric(x); o <- is.finite(x); (x - mean(x[o])) / sd(x[o]) }
# The scale is an argument ("raw", "log" or "median"). This script sets it to "log".
# A median cut does not depend on the transform (log1p is monotone), so there is one median version.
SCALE <- { a <- "log"; if (length(a) && a[1] %in% c("raw","log","median")) a[1] else "raw" }
XF <- if (SCALE == "log") log1p else identity
UNIT <- if (SCALE == "median") "above vs below median" else
        sprintf("per SD of %s density", ifelse(SCALE == "log", "log1p", "untransformed"))
cat(sprintf("marker scale: %s (%s)\n", SCALE, UNIT))
d$time <- n_("DDFStime2021")
d$ev   <- as.integer(as.character(d$DDFScens2021) == "Distant recurrence")
d$age2 <- factor(ifelse(grepl("^<", as.character(d$Age_cat_2)), "<40", ">=40"), levels = c(">=40","<40"))
d$El <- factor(as.character(d$Elston_final_NE)); d$St <- factor(as.character(d$Stage_TNM_44))
d$Sy <- factor(as.character(d$Syst_treat_NE));   d$Dm <- factor(as.character(d$diadtm_final))
d$mTIL <- as.numeric(factor(as.character(d$Re_Inflammatory_1),
                            levels = c("None or mild","Moderate","Strong")))
d$LYM <- n_("CD4") + n_("CD8") + n_("CD20")
LUM   <- d$Subtype_BCY21 %in% c("Lum A","Lum B")
EARLY <- as.character(d$Stage_TNM_44) %in% c("Stage I","Stage IIa")
OUTPOP <- LUM & EARLY
FULL <- "age2 + El + St + Sy + Dm"
cox <- function(vec, adj = "", sub = OUTPOP) {
  D <- data.frame(zz = vec, time = d$time, ev = d$ev, age2 = d$age2,
                  El = d$El, St = d$St, Sy = d$Sy, Dm = d$Dm)[sub, ]
  D <- D[complete.cases(D), ]; D <- D[D$St != "Stage missing", ]; D$St <- droplevels(D$St)
  f <- coxph(as.formula(paste0("Surv(time, ev) ~ zz", if (nzchar(adj)) paste0(" + ", adj) else "")), data = D)
  s <- summary(f)$coefficients
  list(HR = exp(s["zz",1]), lo = exp(s["zz",1]-1.96*s["zz",3]), hi = exp(s["zz",1]+1.96*s["zz",3]),
       p = s["zz",5], n = f$n, e = f$nevent)
}
MEAS <- list(c("visual mTIL","mTIL","vis"), c("digital TILs","LYM","dig"),
             c("CD8","CD8","dig"), c("CD4","CD4","dig"), c("B cells","CD20","dig"),
             c("M1","M1","mye"), c("M2","M2","mye"), c("Myeloid","Myeloid","mye"))
CE <- rbindlist(lapply(MEAS, function(m) {
  v <- if (SCALE == "median") {
         x <- if (m[2] == "mTIL") as.numeric(d$mTIL) else as.numeric(n_(m[2]))
         as.numeric(x > median(x, na.rm = TRUE))
       } else if (m[2] == "mTIL") d$mTIL else z(XF(n_(m[2])))
  a <- cox(v); b <- cox(v, FULL)
  data.table(lab = m[1], kind = m[3], HR = a$HR, lo = a$lo, hi = a$hi, p = a$p,
             aHR = b$HR, alo = b$lo, ahi = b$hi, ap = b$p, n = a$n, ev = a$e)
}))
# ---- the five published rows must reproduce the published panel exactly ------------------
# Figure 2C is built on log1p density, so this check can only hold with SCALE = "log". On the raw
# scale the five published rows change. That is printed rather than asserted away.
PUB <- fread("output/tables/F2_visual_vs_digital.tsv")
if (SCALE == "log") {
  for (l in PUB$lab) {
    g <- CE[lab == l]; w <- PUB[lab == l]
    stopifnot("a published row has drifted in this draft" =
                abs(g$HR - w$HR) < 1e-9 && abs(g$aHR - w$aHR) < 1e-9)
  }
  cat(sprintf("anchors OK: the %d published rows reproduce exactly | n = %d, %d events\n\n",
              nrow(PUB), CE$n[2], CE$ev[2]))
} else {
  cat(sprintf("Scale = %s: the delivered panel is continuous log1p, so the published rows change\n", SCALE))
  cat(sprintf("    %-14s %9s %9s   %9s %9s\n", "row", "pub aHR", "raw aHR", "pub HR", "raw HR"))
  for (l in PUB$lab) {
    g <- CE[lab == l]; w <- PUB[lab == l]
    cat(sprintf("    %-14s %9.3f %9.3f   %9.3f %9.3f\n", l, w$aHR, g$aHR, w$HR, g$HR))
  }
  cat(sprintf("    n = %d, %d events\n\n", CE$n[2], CE$ev[2]))
}
print(CE[, .(lab, HR = round(HR,2), p = signif(p,2), aHR = round(aHR,2), ap = signif(ap,2))],
      row.names = FALSE)
fwrite(CE, sprintf("output/tables/F2C_draft_myeloid_%s.tsv", SCALE), sep = "\t")

# ---- the panel, geometry and typography copied from pF() ----------------------------------
# In Figure 2C the first colour of the set is M1's colour, so the TIL rows and M1 share it. The myeloid
# rows therefore take M2's colour, so that they stay distinguishable from the TIL rows.
VIS <- IMMUNE_COLORS[["M1"]]; CELL <- "grey55"; MYE <- IMMUNE_COLORS[["M2"]]
pan <- function(letter = "C") {
  TOP <- CE[lab %in% c("visual mTIL","digital TILs")]
  U <- data.table(lab = TOP$lab, kind = TOP$kind, h = TOP$HR, l = TOP$lo, u = TOP$hi,
                  pp = TOP$p, blk = 1L)
  A <- data.table(lab = CE$lab, kind = CE$kind, h = CE$aHR, l = CE$alo, u = CE$ahi,
                  pp = CE$ap, blk = 2L)
  D <- rbind(U, A)
  # The block label needs a slot of its own: at a gap of 0.55 the label "full clinical model" would print
  # through the first adjusted row, so the gap is a full row and a half.
  nA <- sum(D$blk == 2L); nU <- sum(D$blk == 1L)
  y <- c(rev(seq_len(nU)) + nA + 1.9, rev(seq_len(nA)))
  is_vis <- grepl("visual", D$lab); is_til <- is_vis | grepl("digital TILs", D$lab)
  cols <- ifelse(is_til, VIS, ifelse(D$kind == "mye", MYE, CELL))
  shp  <- ifelse(is_vis, 22, 21)
  par(mar = c(1.9, 4.2, 2.2, 0.4))
  xlim <- c(0.42, 2.15)
  plot(NA, xlim = xlim, ylim = c(0.4, max(y) + 1.0), axes = FALSE, xlab = "", ylab = "", log = "x")
  abline(v = 1, col = "grey45", lwd = 1.2, lty = 2)
  segments(pmax(D$l, xlim[1]), y, pmin(D$u, xlim[2]), y, col = cols, lwd = 2.4, lend = 1)
  points(D$h, y, pch = shp, bg = cols, col = "white", cex = 1.15, lwd = 0.7)
  ybar <- nA + 0.95
  segments(xlim[1], ybar, xlim[2], ybar, col = "grey70", lwd = 1.1)
  at <- c(0.5, 0.7, 1, 1.4, 2)
  axis(1, at = at, labels = FALSE, col = GREY_AXIS, col.ticks = GREY_AXIS)
  mtext(format(at), side = 1, at = at, line = 0.20, cex = 0.66, col = GREY_TEXT)
  mtext(D$lab, side = 2, at = y, las = 1, adj = 1, line = 0.25, cex = 0.70, col = GREY_TEXT)
  text(xlim[2], y, ifelse(D$pp < 0.001, "<0.001", formatC(signif(D$pp,3), format = "fg")),
       adj = 1, cex = 0.60, col = GREY_TEXT)
  text(xlim[1], max(y) + 0.62, "unadjusted", adj = 0, cex = 0.58, col = GREY_SUB, font = 3)
  text(xlim[1], nA + 0.45, "full clinical model", adj = 0, cex = 0.58, col = GREY_SUB, font = 3)
  text(xlim[2], max(y) + 0.62, "p", adj = 1, cex = 0.60, col = GREY_TEXT, font = 3)
  title(main = letter, cex.main = 0.52, font.main = 1, col.main = "grey15", adj = 0, line = 1.4)
  mtext(sprintf("early stage I-IIa | adjusted | %s", UNIT), side = 3, line = 0.35,
        cex = 0.66, col = GREY_TEXT, adj = 0)
}
for (dv in c("pdf","png")) {
  fn <- file.path(OUT, paste0("F2C_with_myeloid_", SCALE, ".", dv))
  if (dv == "pdf") cairo_pdf(fn, width = 2.9, height = 3.6, pointsize = TYPE_BASE) else
    png(fn, width = 2.9, height = 3.6, units = "in", res = 300, pointsize = TYPE_BASE)
  par(cex = 1.85); pan("C"); dev.off()
}
cat(sprintf("\nwrote %s/F2C_with_myeloid_%s.{pdf,png}\n", OUT, SCALE))
})

# ---- step_F105_myeloid_two_endpoints.R: myeloid, two endpoints -----------------------------------------
local({
# Cox hazard ratios (unadjusted and full clinical model) for M1, M2 and CD68-CD163+ (Myeloid), on DDFS and
# BCSS, in two populations: early stage I-IIa Luminal A/B and the whole cohort (n = 832). The early luminal
# estimates feed Supplementary Figure 5C. Digital densities are z of log1p density, as in Figure 2C and
# Supplementary Figure 5B. Model and complete-case handling are those of cox() in step_FS2: full clinical
# model, complete cases per row, "Stage missing" dropped. BCSS = Surv(futime2021, BCcens2021 == "Breast
# cancer death"). There is no BCSStime2021. The early luminal DDFS cells must reproduce F2C_draft_myeloid_log.tsv.
suppressWarnings(suppressMessages({ library(foreign); library(survival); library(data.table) }))
options(warn = 1)

SCALE <- { a <- "log"; if (length(a) && a[1] %in% c("raw","log","median")) a[1] else "log" }
XF <- if (SCALE == "log") log1p else identity
UNIT <- if (SCALE == "median") "above vs below median" else
        sprintf("per SD of %s density", ifelse(SCALE == "log", "log1p", "untransformed"))
cat(sprintf("marker scale: %s (%s)\n\n", SCALE, UNIT))

d <- suppressWarnings(read.spss("data/bcy_mif/BCY_workingr_832_updated_211024.sav",
      use.value.labels = TRUE, to.data.frame = TRUE, max.value.labels = Inf, trim.factor.names = TRUE))
d <- bcy_apply_endpoint_fix(d)   # BCSS time is the date of death

n_ <- function(v) as.numeric(d[[v]])
z  <- function(x) { x <- as.numeric(x); o <- is.finite(x); (x - mean(x[o])) / sd(x[o]) }

d$dtime <- n_("DDFStime2021")
d$dev   <- as.integer(as.character(d$DDFScens2021) == "Distant recurrence")
d$btime <- n_("futime2021")
d$bev   <- as.integer(as.character(d$BCcens2021) == "Breast cancer death")
d$age2 <- factor(ifelse(grepl("^<", as.character(d$Age_cat_2)), "<40", ">=40"), levels = c(">=40","<40"))
d$El <- factor(as.character(d$Elston_final_NE)); d$St <- factor(as.character(d$Stage_TNM_44))
d$Sy <- factor(as.character(d$Syst_treat_NE));   d$Dm <- factor(as.character(d$diadtm_final))

LUM   <- d$Subtype_BCY21 %in% c("Lum A", "Lum B")
EARLY <- as.character(d$Stage_TNM_44) %in% c("Stage I", "Stage IIa")
POPS  <- list("early luminal" = LUM & EARLY, "whole cohort" = rep(TRUE, nrow(d)))
FULL  <- "age2 + El + St + Sy + Dm"
EPS   <- list(DDFS = c("dtime", "dev"), BCSS = c("btime", "bev"))
# M1 = CD68+CD163-, M2 = CD68+CD163+, Myeloid = CD68-CD163+
MARK <- list(c("M1", "M1"), c("M2", "M2"), c("CD68-CD163+", "Myeloid"))

cox <- function(vec, tcol, ecol, sub, adj = "") {
  D <- data.frame(zz = vec, time = d[[tcol]], ev = d[[ecol]], age2 = d$age2,
                  El = d$El, St = d$St, Sy = d$Sy, Dm = d$Dm)[sub, ]
  D <- D[complete.cases(D), ]; D <- D[D$St != "Stage missing", ]; D$St <- droplevels(D$St)
  f <- coxph(as.formula(paste0("Surv(time, ev) ~ zz",
                               if (nzchar(adj)) paste0(" + ", adj) else "")), data = D)
  s <- summary(f)$coefficients
  list(HR = exp(s["zz", 1]), lo = exp(s["zz", 1] - 1.96 * s["zz", 3]),
       hi = exp(s["zz", 1] + 1.96 * s["zz", 3]), p = s["zz", 5], n = f$n, e = f$nevent)
}

R <- rbindlist(lapply(names(POPS), function(pn) rbindlist(lapply(names(EPS), function(en)
  rbindlist(lapply(MARK, function(mk) {
    x <- n_(mk[2])
    v <- if (SCALE == "median") as.numeric(x > median(x, na.rm = TRUE)) else z(XF(x))
    a <- cox(v, EPS[[en]][1], EPS[[en]][2], POPS[[pn]])
    b <- cox(v, EPS[[en]][1], EPS[[en]][2], POPS[[pn]], FULL)
    data.table(pop = pn, endpoint = en, lab = mk[1], var = mk[2],
               HR = a$HR, lo = a$lo, hi = a$hi, p = a$p,
               aHR = b$HR, alo = b$lo, ahi = b$hi, ap = b$p, n = b$n, ev = b$e)
  }))))))

# ---- ANCHOR: the early-luminal DDFS cells must reproduce F2C_draft_myeloid_log.tsv ------
if (SCALE == "log") {
  A <- fread("output/tables/F2C_draft_myeloid_log.tsv")[lab %in% c("M1", "M2", "Myeloid")]
  G <- R[pop == "early luminal" & endpoint == "DDFS"]
  for (i in seq_len(nrow(A))) {
    g <- G[var == A$lab[i]]
    stopifnot("anchor row missing" = nrow(g) == 1L,
              "early-luminal DDFS no longer reproduces F2C_draft_myeloid_log" =
                abs(g$aHR - A$aHR[i]) < 1e-9 && abs(g$HR - A$HR[i]) < 1e-9 &&
                g$n == A$n[i] && g$ev == A$ev[i])
  }
  cat("assertion passed: the early-luminal DDFS cells reproduce F2C_draft_myeloid_log.tsv exactly\n\n")
}

fwrite(R, sprintf("output/tables/F105_myeloid_two_endpoints_%s.tsv", SCALE), sep = "\t")
fmt <- function(D) D[, .(lab, n, ev,
  unadjusted = sprintf("%.2f (%.2f-%.2f) p %.3g", HR, lo, hi, p),
  adjusted   = sprintf("%.2f (%.2f-%.2f) p %.3g", aHR, alo, ahi, ap))]
for (pn in names(POPS)) for (en in names(EPS)) {
  cat(sprintf("--- %s | %s ---\n", pn, en))
  print(fmt(R[pop == pn & endpoint == en]), row.names = FALSE)
  cat("\n")
}
cat(sprintf("wrote output/tables/F105_myeloid_two_endpoints_%s.tsv\n", SCALE))
})

# ---- step_FS2_build_supp_figure2.R: Supplementary Figure 5 ---------------------------------------------
local({
# Supplementary Figure 5 (the script name FS2 is historical):
#   A  mTIL composition by age, luminal A+B, all stages and early stage I-IIa
#   B  adjusted BCSS hazard ratios of the immune measures
#   C  myeloid populations on DDFS and BCSS
#   D  BCSS by age (<40 vs >=40), crude and adjusted
# Population: luminal A+B (IHC, HER2-negative by definition). BCSS = Surv(futime2021, BCcens2021 ==
# "Breast cancer death"). There is no BCSStime2021. All panels are computed from the current analysis.
# The panels built further down as individual files under output/figures/F2_panels are not part of
# the published figure.
suppressWarnings(suppressMessages({ library(foreign); library(survival); library(data.table) }))
# A UTF-8 locale is needed for non-ASCII characters, in the "C" locale R draws them as "...".
if (!isTRUE(l10n_info()[["UTF-8"]])) Sys.setlocale("LC_CTYPE", "en_US.UTF-8")
stopifnot("no UTF-8 locale: non-ASCII characters would print as '...'" = isTRUE(l10n_info()[["UTF-8"]]))
# cairo_pdf() is used instead of pdf(): R's pdf() device maps ASCII 45 to the glyph "minus", which is 584
# units wide in Helvetica against 333 for "hyphen", so every hyphen would print 75% too long and copied
# text would contain U+2212. A custom .enc file does not fix this. cairo_pdf renders a true hyphen and
# embeds a subset of the font.

options(warn = 1)
assert_true_letter_spacing()        # stops here, before any device opens, if this R rounds letter positions
# The device pointsize is 8: R's cairo devices take an integer pointsize, so a fractional value is
# truncated without a warning. Every string in the four published panels (A-D) is sized in true points through
# PT()/PTm(), which refuse anything under TYPE_FLOOR. The panels written as individual files further
# down use raw cex.
SUPP2_PS <- 8
PT  <- function(pt, what = "text") { check_type(pt, what); pt / (par("ps") * par("cex")) }  # text(), axis(), legend(), strwidth()
PTm <- function(pt, what = "text") { check_type(pt, what); pt / par("ps") }   # mtext() is not multiplied by par("cex")
# one type scale for the published figure, in printed points. Every string is at least TYPE_FLOOR (7 pt),
# panel titles 8 pt.
SZ <- c(title = TYPE[["panel_title"]], sub = TYPE[["subtitle"]], lab = TYPE[["tick"]], tick = TYPE[["tick"]],
        axis = TYPE[["axis_title"]], endpoint = TYPE[["annot"]], ann = TYPE[["annot"]])
LN <- 1.2 * SUPP2_PS                 # one margin line, in points, at cex 1
SET3 <- unname(IMMUNE_COLORS[c("M1", "Myeloid", "CD4", "M2", "CD20")])
GA <- "grey70"; GT <- "grey25"; GL <- "grey20"
lighten <- function(col, f = 0.45) { v <- col2rgb(col); v <- v + (255 - v) * f
                                     rgb(v[1], v[2], v[3], maxColorValue = 255) }
VIS <- SET3[1]; DIG <- SET3[4]
VIS_F <- lighten(VIS); DIG_F <- lighten(DIG)
SET3_F <- vapply(SET3[1:4], lighten, character(1), USE.NAMES = FALSE)
COMP <- c(lighten("#D9D9D9", 0.15), lighten(SET3[2], 0.25), lighten(SET3[1], 0.15))

d <- suppressWarnings(read.spss("data/bcy_mif/BCY_workingr_832_updated_211024.sav",
      use.value.labels = TRUE, to.data.frame = TRUE, max.value.labels = Inf, trim.factor.names = TRUE))
d <- bcy_apply_endpoint_fix(d, patch = "data/bcy_mif/BCY_endpoint_time_patch.tsv")   # BCSS time is the date of death

d$bev  <- as.integer(as.character(d$BCcens2021) == "Breast cancer death")
d$btime<- as.numeric(d$futime2021)
d$age2 <- factor(ifelse(grepl("^<", as.character(d$Age_cat_2)), "<40", ">=40"), levels = c(">=40","<40"))
d$band <- factor(as.character(d$Age_cat), levels = c("<35","35-39","40-49","50-69"))
d$mTILf<- factor(as.character(d$Re_Inflammatory_1), levels = c("None or mild","Moderate","Strong"))
d$mTIL <- as.integer(d$mTILf)
d$El <- factor(as.character(d$Elston_final_NE)); d$St <- factor(as.character(d$Stage_TNM_44))
d$Sy <- factor(as.character(d$Syst_treat_NE)); d$Dm <- factor(as.character(d$diadtm_final))
n_ <- function(v) as.numeric(d[[v]])
d$LYM   <- n_("CD8") + n_("CD4") + n_("CD20")
d$LYM_T <- n_("CD8_T") + n_("CD4_T") + n_("CD20_T")
d$LYM_S <- n_("CD8_S") + n_("CD4_S") + n_("CD20_S")
# Pathologist-defined tissue areas, restricted to the exact 1,730 cores used by
# the digital-density analysis. Stromal tissue fraction is Stroma area divided
# by Stroma plus Tumor area across all available cores for each case.
ta <- fread("data/bcy_mif/Tissue_category_areas.txt")
setnames(ta, c("Sample Name", "Tissue Category", "Region.Area..mm2."),
         c("AnnUnit", "tissue", "area_mm2"))
ta[, AnnUnit := as.character(AnnUnit)]
den_roi <- fread("data/spatial_factory/DEN_per_roi.tsv",
                 select = c("Sample.Name", "Core.ID"))
setnames(den_roi, "Sample.Name", "AnnUnit")
den_roi[, AnnUnit := as.character(AnnUnit)]
stopifnot(uniqueN(den_roi$Core.ID) == 1730L)
ta <- merge(ta, unique(den_roi), by = c("AnnUnit", "Core.ID"))
stroma_case <- dcast(ta[, .(area_mm2 = sum(area_mm2)), by = .(AnnUnit, tissue)],
                     AnnUnit ~ tissue, value.var = "area_mm2", fill = 0)
stroma_case[, stroma_area_fraction := Stroma / (Stroma + Tumor)]
d$stfrac <- stroma_case$stroma_area_fraction[
  match(as.character(d$AnnUnit), stroma_case$AnnUnit)]
LUM   <- d$Subtype_BCY21 %in% c("Lum A","Lum B")
EARLY <- LUM & d$Stage_TNM_44 %in% c("Stage I","Stage IIa")
z <- function(x) { x <- as.numeric(x); o <- is.finite(x); (x - mean(x[o]))/sd(x[o]) }
FULL <- "age2 + El + St + Sy + Dm"

cox <- function(vec, adj = "") {
  D <- data.frame(zz = vec, time = d$btime, ev = d$bev, age2 = d$age2,
                  El = d$El, St = d$St, Sy = d$Sy, Dm = d$Dm)[EARLY, ]
  D <- D[complete.cases(D), ]; D <- D[D$St != "Stage missing", ]; D$St <- droplevels(D$St)
  f <- coxph(as.formula(paste0("Surv(time, ev) ~ zz", if (nzchar(adj)) paste0(" + ", adj) else "")), data = D)
  s <- summary(f)$coefficients
  list(HR = exp(s["zz",1]), lo = exp(s["zz",1]-1.96*s["zz",3]), hi = exp(s["zz",1]+1.96*s["zz",3]),
       p = s["zz",5], n = f$n, e = f$nevent)
}
MEAS <- list(c("visual mTIL","mTIL","vis"), c("digital TILs","LYM","dig"),
             c("digital TILs, tumour","LYM_T","dig"), c("digital TILs, stroma","LYM_S","dig"),
             c("CD8","CD8","dig"), c("CD8, tumour","CD8_T","dig"), c("CD8, stroma","CD8_S","dig"),
             c("CD4","CD4","dig"), c("B cells (CD20)","CD20","dig"))
CE <- rbindlist(lapply(MEAS, function(m) {
  v <- if (m[2] == "mTIL") d$mTIL else z(log1p(n_(m[2])))
  b <- cox(v, FULL)
  data.table(lab = m[1], kind = m[3], aHR = b$HR, alo = b$lo, ahi = b$hi, ap = b$p, n = b$n, ev = b$e)
}))
cat("--- panel F: BCSS, full clinical model ---\n")
print(CE[, .(lab, aHR = round(aHR,3), CI = sprintf("%.2f-%.2f", alo, ahi), ap = signif(ap,3))], row.names = FALSE)

## BCSS by age (Supplementary Figure 5D): crude and adjusted, one common analysis set
# Early stage I-IIa (EARLY), not all stages: panels B and D are the BCSS counterparts of Figure 2C and 2D,
# which use early stage I-IIa.
DE <- data.frame(time = d$btime, ev = d$bev, age2 = d$age2, El = d$El, St = d$St,
                 Sy = d$Sy, Dm = d$Dm)[EARLY, ]
DE <- DE[complete.cases(DE), ]; DE <- DE[DE$St != "Stage missing", ]; DE$St <- droplevels(DE$St)
gr <- function(f) { s <- summary(f)$coefficients["age2<40", ]
  data.table(HR = exp(s[1]), lo = exp(s[1]-1.96*s[3]), hi = exp(s[1]+1.96*s[3]), p = s[5],
             n = f$n, ev = f$nevent) }
AG <- rbindlist(list(
  cbind(lab = "crude",              gr(coxph(Surv(time, ev) ~ age2, data = DE))),
  cbind(lab = "+ clinical factors", gr(coxph(as.formula(paste0("Surv(time, ev) ~ age2 + ", FULL)), data = DE)))))
cat("\n--- panel G: BCSS, age <40 vs >=40 ---\n")
print(AG[, .(lab, HR = round(HR,3), CI = sprintf("%.2f-%.2f", lo, hi), p = signif(p,3), n, ev)], row.names = FALSE)
fwrite(CE, "output/tables/FS2_bcss_measures.tsv", sep = "\t")
fwrite(AG, "output/tables/FS2_bcss_age.tsv", sep = "\t")

# =====================================================================================
jt <- function(x, band) {
  ok <- !is.na(x) & !is.na(band); x <- x[ok]; b <- band[ok]
  lv <- sort(unique(b)); U <- 0; nn <- table(b)
  for (i in seq_along(lv)[-length(lv)]) for (j in (i+1):length(lv)) {
    a <- x[b == lv[i]]; zz <- x[b == lv[j]]
    U <- U + sum(outer(a, zz, "<")) + 0.5*sum(outer(a, zz, "=="))
  }
  N <- length(x); EU <- (N^2 - sum(nn^2))/4; VU <- (N^2*(2*N+3) - sum(nn^2*(2*nn+3)))/72
  2*pnorm(-abs((U - EU)/sqrt(VU)))
}
# Titles do not clip, they run off the page: title(adj = 0) and mtext(adj = 0) anchor at the left of the
# plot region and draw as far right as the string needs, through the panel border and off the page,
# and R gives no warning. ttl_fit measures the string and shrinks it until it fits the plot region
# plus its right margin.
ttl_fit <- function(txt, line = 1.4, cex0 = 0.92, col = "grey15", font = 1) {
  avail <- par("pin")[1] + par("mai")[4]
  cx <- cex0
  while (strwidth(txt, units = "inches", cex = cx) > avail * 0.98 && cx > 0.45) cx <- cx * 0.96
  mtext(txt, side = 3, line = line, adj = 0, cex = cx, col = col, font = font)
}
# Subtitles can overrun in the same way, sub_fit does the same measure-and-shrink at the subtitle's size.
sub_fit <- function(txt, line = 0.35, cex0 = 0.60, col = GT, font = 1) {
  avail <- par("pin")[1] + par("mai")[4]
  cx <- cex0
  while (strwidth(txt, units = "inches", cex = cx) > avail * 0.98 && cx > 0.40) cx <- cx * 0.96
  mtext(txt, side = 3, line = line, adj = 0, cex = cx, col = col, font = font)
}

# Placement helpers for the published panels. ttl_fit()/sub_fit() above shrink a title until it fits. The
# published panels do not shrink anything. Each title and subtitle is drawn at its fixed size from the
# left edge of its column (so the four letters share one baseline and one inset), and the script stops
# if a string does not fit its column. ttl_fit()/sub_fit() are used only for the panels written as
# individual files. Positions are in printed points, converted through grconvertX/Y, because text() and
# mtext() overplot and run off the page without a warning.
TITLE_X    <- 6      # points from the left edge of the column to the panel letter
TITLE_BASE <- 11     # baseline of the title, points below the top of the column
SUB_BASE   <- 21.5   # baseline of the subtitle
GAP_LAB    <- 4      # points between a forest's row labels and its plot region
GAP_P      <- 4      # points between a forest's plot region and its p column
wpt    <- function(s, pt, font = 1) strwidth(s, units = "inches", cex = PT(pt), font = font) * 72
fig_x  <- function(pt) grconvertX(pt / (par("fin")[1] * 72), "nfc", "user")       # from the column's left
fig_y  <- function(pt) grconvertY(1 - pt / (par("fin")[2] * 72), "nfc", "user")   # from the column's top
left_x <- function(pt) grconvertX(-pt / (par("pin")[1] * 72), "npc", "user")      # left of the plot region
right_x<- function(pt) grconvertX(1 + pt / (par("pin")[1] * 72), "npc", "user")   # right of the plot region
top_y  <- function(pt) grconvertY(1 + pt / (par("pin")[2] * 72), "npc", "user")   # above the plot region
bot_y  <- function(pt) grconvertY(-pt / (par("pin")[2] * 72), "npc", "user")      # below the plot region
up_y   <- function(y, pt) grconvertY(grconvertY(y, "user", "inches") + pt / 72, "inches", "user")

panel_heading <- function(ttl, sub) {
  room <- par("fin")[1] * 72 - TITLE_X - 6
  LET_W <- 14   # points reserved for the bold panel letter (9 pt)
  # the panel letter is its own bold 9 pt string (palette panel_letter), the title starts
  # LET_W points to its right. Titles written "A   text" are split here. A title without a letter is unchanged.
  lt <- if (grepl("^[A-D]   ", ttl)) substr(ttl, 1, 1) else ""
  if (nzchar(lt)) {
    ttl <- sub("^[A-D]   ", "", ttl)
    text(fig_x(TITLE_X), fig_y(TITLE_BASE), lt, adj = c(0, 0), cex = PT(TYPE[["panel_letter"]]),
         col = "grey10", font = 2, xpd = NA)
  }
  for (k in 1:2) {
    s <- c(ttl, sub)[k]; if (!nzchar(s)) next
    pt <- SZ[[c("title", "sub")[k]]]
    x0 <- if (k == 1 && nzchar(lt)) TITLE_X + LET_W else TITLE_X
    if (wpt(s, pt) > room - (x0 - TITLE_X)) stop(sprintf("'%s' is %.1f pt wide at %.1f pt. Its column leaves %.1f pt",
                                        s, wpt(s, pt), pt, room - (x0 - TITLE_X)))
    text(fig_x(x0), fig_y(c(TITLE_BASE, SUB_BASE)[k]), s, adj = c(0, 0), cex = PT(pt),
         col = c("grey15", GT)[k], xpd = NA)
  }
}
# forest row labels, right-aligned GAP_LAB points left of the plot region
row_labels <- function(y, lab) {
  if (GAP_LAB + max(wpt(lab, SZ[["lab"]])) > par("mai")[2] * 72 - 1)
    stop("forest row labels do not fit the left margin: ", paste(lab, collapse = ", "))
  text(left_x(GAP_LAB), y, lab, adj = c(1, 0.5), cex = PT(SZ[["lab"]]), col = GT, xpd = NA)
}
# The p column sits in the right margin, outside the plot region, so it cannot touch an interval
# whatever the data do. `wref` is every string the column must hold: panel C passes both halves' p
# values, so its DDFS and BCSS columns share one right edge. Returns that right edge (user x).
p_column <- function(y, ptxt, header = TRUE, wref = ptxt) {
  pw <- max(wpt(wref, SZ[["ann"]]))
  if (GAP_P + pw > par("mai")[4] * 72 - 1)
    stop(sprintf("p column needs %.1f pt. The right margin has %.1f pt", GAP_P + pw, par("mai")[4] * 72))
  xr <- right_x(GAP_P + pw)
  text(xr, y, ptxt, adj = c(1, 0.5), cex = PT(SZ[["ann"]]), col = GT, xpd = NA)
  if (header) text(xr, up_y(max(y), 12), "p", adj = c(1, 0.5), cex = PT(SZ[["ann"]]), col = GT, xpd = NA)
  invisible(xr)
}
# x axis with its tick labels, stops if two labels come closer than 2 pt
ticks_below <- function(at) {
  axis(1, at = at, labels = FALSE, col = GA, col.ticks = GA)
  lab <- format(at, trim = TRUE)
  xc <- grconvertX(at, "user", "inches") * 72; w <- wpt(lab, SZ[["tick"]])
  stopifnot("x tick labels touch" = all(diff(xc) - (head(w, -1) + w[-1]) / 2 >= 2))
  mtext(lab, side = 1, at = at, line = 0.30, cex = PTm(SZ[["tick"]]), col = GT)
}
# margins (inches) for a forest: row labels on the left, p column on the right, each measured
forest_mai <- function(lab, ptxt, inset_l, inset_r, bottom, top) {
  f <- tempfile(fileext = ".pdf"); cur <- dev.cur()
  cairo_pdf(f, width = 4, height = 4, pointsize = SUPP2_PS)
  on.exit({ dev.off(); unlink(f); if (cur > 1) dev.set(cur) }, add = TRUE)
  par(mar = c(0, 0, 0, 0), cex = 1); plot.new()
  c(bottom, inset_l + max(wpt(lab, SZ[["lab"]])) + GAP_LAB,
    top, GAP_P + max(wpt(ptxt, SZ[["ann"]])) + inset_r) / 72
}
# R's "M" metric cache crosses devices. Vertically centred text (adj y > 0) is offset by the height of
# "M", which the graphics engine caches keyed on the device pointer, face, cex and pointsize, but not on
# resolution. A 300 dpi PNG and a following PDF can share a pointer, and the PDF then centres its
# first strings with the PNG's metrics, in pixels. With a cairo PNG the key matches. A query on a
# throwaway device with a cex no figure uses leaves nothing stale. Call before every device opens.
reset_metric_cache <- function() {
  f <- tempfile(fileext = ".pdf"); cur <- dev.cur()
  cairo_pdf(f, width = 2, height = 2, pointsize = SUPP2_PS)
  par(mar = c(0, 0, 0, 0)); plot.new(); invisible(strheight("M", cex = 0.4321))
  dev.off(); unlink(f); if (cur > 1) dev.set(cur)
  invisible(TRUE)
}
fmt_p3  <- function(p) sprintf("%.3g", p)                         # p format for panels B and D
fmt_pfg <- function(p) formatC(signif(p, 3), format = "fg")       # p format for panel C

pA <- function(sub, ttl, note) {
  # side margins 4.2 and 0.6 lines, to give the bars room for the n= counts
  par(mar = c(4.6, 4.2, if (nzchar(ttl)) 3.4 else 3.9, 0.6))   # lower panel: taller top margin holds the colour key
  m <- d$mTILf; m[!sub] <- NA
  tb <- table(m, d$band); pr <- prop.table(tb, 2)*100; nn <- colSums(tb)
  # The axis titles are drawn with mtext, not passed to barplot, which renders them at cex.lab, wider than
  # the plot region. Both are set at the figure's axis-title size. The x title is at line 2.1 so that it
  # shares a baseline with the forests' "hazard ratio" titles.
  bp <- barplot(pr, col = COMP, border = "grey55", lwd = 0.7, ylim = c(0, 114),
                ylab = "", xlab = "", axes = FALSE, axisnames = FALSE)
  mtext("% of tumours", side = 2, line = par("mgp")[1], cex = PTm(SZ[["axis"]]), col = GL)
  mtext("age at diagnosis (years)", side = 1, line = 3.2, cex = PTm(SZ[["axis"]]), col = GL)
  # 2.3 pt under the plot region, not at y = -7 data units: in data units the labels sank onto the
  # axis title whenever the panel was drawn taller (the standalone panel file)
  text(bp, bot_y(2.3), c("<35", "35-\n39", "40-\n49", "50-\n69"), adj = c(0.5, 1), xpd = NA,
       cex = PT(SZ[["tick"]]), col = GT)
  axis(2, at = seq(0,100,25), col = GA, col.ticks = GA, cex.axis = PT(SZ[["tick"]]))
  cum <- apply(pr, 2, cumsum); mid <- cum - pr/2
  for (i in 1:3) for (j in 1:4) if (pr[i,j] >= 7)
    text(bp[j], mid[i,j], sprintf("%.0f", pr[i,j]), cex = PT(SZ[["ann"]]), col = "grey20")
  # the four counts would run together ("n=133n=73n=107n=167"), text() overlaps in silence, so
  # the gap between neighbours is measured and must stay at least 2 pt
  nlab <- sprintf("n=%d", nn)
  xc <- grconvertX(bp, "user", "inches") * 72; w <- wpt(nlab, SZ[["ann"]])
  stopifnot("panel A: the n= counts above the bars touch" = all(diff(xc) - (head(w, -1) + w[-1]) / 2 >= 2))
  text(bp, 108.5, nlab, cex = PT(SZ[["ann"]]), col = "grey40")
  panel_heading(ttl, sprintf("%s, trend p = %.2g", note, jt(as.integer(m), d$band)))
  # colour key for the three mTIL grades, drawn once, in the empty title row of the lower panel (between
  # the two panels), and asserted to fit between its subtitle and the top of its figure region
  if (ttl == "") {
    lv <- c("none or mild", "moderate", "strong")
    lin <- par("mai")[3] / par("mar")[3]                              # inches per margin line
    top_in <- grconvertY(par("usr")[4], "user", "inches")
    yk <- grconvertY(top_in + 2.85 * lin, "inches", "user")   # title row, above the 7 pt subtitle
    kargs <- list(x = mean(par("usr")[1:2]), y = yk, legend = lv, fill = COMP, border = "grey55",
                  horiz = TRUE, xjust = 0.5, yjust = 0.5, bty = "n", cex = PT(SZ[["ann"]]),
                  text.col = GT, xpd = NA, x.intersp = 0.4,
                  text.width = strwidth(lv, cex = PT(SZ[["ann"]])))   # each entry its own width
    lg <- do.call(legend, c(kargs, plot = FALSE))
    k_bot <- (grconvertY(lg$rect$top - lg$rect$h, "user", "inches") - top_in) / lin
    k_top <- (grconvertY(lg$rect$top, "user", "inches") - top_in) / lin
    stopifnot("panel A: the colour key is wider than the panel" =
                lg$rect$w <= diff(grconvertX(c(0, 1), "nfc", "user")),
              "panel A: the colour key touches the subtitle" = k_bot >= 1.75,
              "panel A: the colour key leaves its figure region" = k_top <= par("mar")[3] - 0.1)
    do.call(legend, kargs)
  }
}
FD <- data.frame(mTIL = d$mTIL, dens = log1p(d$LYM_S), stfrac = d$stfrac, age2 = d$age2)[LUM, ]
FD <- FD[complete.cases(FD), ]; FD$delta <- resid(lm(mTIL ~ dens, data = FD))
ctb <- suppressWarnings(cor.test(FD$delta, FD$stfrac, method = "spearman"))
pwb <- wilcox.test(FD$delta[FD$age2 == "<40"], FD$delta[FD$age2 == ">=40"])$p.value
pws <- wilcox.test(FD$stfrac[FD$age2 == "<40"], FD$stfrac[FD$age2 == ">=40"])$p.value
pB <- function() {
  par(mar = c(4.0, 4.2, 3.0, 0.6))
  q <- cut(FD$stfrac, quantile(FD$stfrac, seq(0,1,0.25), na.rm = TRUE), include.lowest = TRUE,
           labels = c("Q1\nleast","Q2","Q3","Q4\nmost"))
  boxplot(FD$delta ~ q, col = SET3_F, border = "grey50", outline = FALSE, axes = FALSE,
          xlab = "stromal tissue area fraction (quartile)", ylab = "visual minus digital-predicted")
  axis(1, at = 1:4, labels = levels(q), col = GA, col.ticks = GA, cex.axis = 0.68, padj = 0.4)
  axis(2, col = GA, col.ticks = GA); abline(h = 0, col = "grey60", lty = 2)
  ttl_fit("B   Visual scoring tracks tissue composition")
  mtext("over-scoring is greatest in stroma-poor tumours", side = 3, line = 0.35, cex = 0.6, col = GT, adj = 0)
  legend("topright", bty = "n", cex = 0.64, text.col = GT,
         legend = sprintf("rho = %.3f, p = %.1g", ctb$estimate, ctb$p.value))
}

# ---- stroma and over-scoring panels (individual files) ------------------------------
# Same population and definitions as pB above (LUM, all stages, over-scoring = residual of the visual
# score on log stromal lymphocyte density), so that C cannot drift from B. The values are asserted below.
FD$mz <- z(FD$mTIL); FD$dz <- z(FD$dens); FD$sz <- z(FD$stfrac)
FD$yng <- as.integer(FD$age2 == "<40")
g_vis <- coef(lm(mz ~ yng, data = FD))[2]              # visual score, age difference in SD
g_dig <- coef(lm(dz ~ yng, data = FD))[2]              # digital TILs, age difference in SD
g_adj <- coef(lm(mz ~ yng + sz, data = FD))[2]         # visual, adjusted for stromal fraction
g_rem <- 100 * (1 - g_adj / g_vis)                     # % of the visual gradient stroma removes
stopifnot(abs(ctb$estimate - (-0.199)) < 0.002, abs(pwb - 0.00094) < 2e-4,
          abs(pws - 0.001609) < 1e-4,
          abs(g_rem - 18.5) < 1.5)
cat(sprintf("\n--- panels C/D: stroma by age p = %.2g | over-scoring by age p = %.2g | visual %+.3f, digital %+.3f, "
            , pws, pwb, g_vis, g_dig))
cat(sprintf("visual adj. for stroma %+.3f (%.0f%% removed) ---\n", g_adj, g_rem))

age_box <- function(v, ylab, ttl, sub, letter = "") {
  par(mar = c(4.0, 4.7, 3.0, 0.5))
  vals <- list(v[FD$age2 == "<40"], v[FD$age2 == ">=40"])
  cols <- c(VIS, DIG)
  yl <- range(unlist(vals), finite = TRUE)
  pad <- max(diff(yl) * 0.06, 0.01)
  plot(NA, xlim = c(0.45, 2.55), ylim = yl + c(-pad, pad), axes = FALSE,
       xlab = "age at diagnosis (years)", ylab = ylab)
  for (i in 1:2) {
    set.seed(10 + i)
    points(jitter(rep(i, length(vals[[i]])), amount = 0.16), vals[[i]],
           pch = 16, cex = 0.40, col = paste0(lighten(cols[i], 0.35), "88"))
    bx <- boxplot(vals[[i]], plot = FALSE)$stats
    rect(i - 0.23, bx[2], i + 0.23, bx[4], border = cols[i], lwd = 1.6)
    segments(i - 0.29, bx[3], i + 0.29, bx[3], lwd = 3, col = cols[i])
  }
  axis(1, at = 1:2, labels = c("<40", "\u226540"), col = GA, col.ticks = GA, cex.axis = 0.72)
  axis(2, col = GA, col.ticks = GA)
  ttl_fit(paste0(letter, ttl), cex0 = 0.88)
  mtext(sub, side = 3, line = 0.35, cex = 0.60, col = GT, adj = 0)
}

pCstroma <- function() {
  age_box(100 * FD$stfrac, "stromal tissue area (%)", "Stromal tissue by age",
          sprintf("median %.1f%% vs %.1f%%, p = %.2g",
                  100 * median(FD$stfrac[FD$age2 == "<40"]),
                  100 * median(FD$stfrac[FD$age2 == ">=40"]), pws),
          letter = "C   ")
}

pCover <- function() {
  age_box(FD$delta, "visual minus digital-predicted", "Visual over-scoring by age",
          sprintf("greater below age 40, p = %.2g", pwb))
  abline(h = 0, col = "grey60", lty = 2)
}

pDstroma <- function() {
  par(mar = c(4.0, 8.6, 3.0, 2.2))
  v <- c(g_vis, g_adj, g_dig); y <- 3:1
  lab <- c("visual score", "visual, adjusted\nfor stromal tissue area", "digital TILs")
  plot(NA, xlim = c(0, max(v) * 1.28), ylim = c(0.5, 3.5), axes = FALSE, xlab = "", ylab = "")
  rect(0, y - 0.24, v, y + 0.24, lwd = 1.4,
       col = c(VIS_F, lighten(VIS, 0.75), DIG_F), border = c(VIS, VIS, DIG))
  axis(1, col = GA, col.ticks = GA, cex.axis = 0.72)
  axis(2, at = y, labels = lab, las = 1, tick = FALSE, col.axis = GT, cex.axis = 0.7, line = -0.4)
  text(v + max(v) * 0.02, y, sprintf("%+.2f", v), adj = 0, cex = 0.62, col = GT)
  ttl_fit("D   Stromal area explains part of the visual age gradient")
  mtext(sprintf("age difference per score, stromal area removes %.0f%%", g_rem),
        side = 3, line = 0.35, cex = 0.6, col = GT, adj = 0)
  mtext("age difference (SD of each score)", side = 1, line = 2.1, cex = 0.62, col = GL)
}

# ---- the per-cohort bars of the age gradient in the external series --------------------
EXTC <- external_cohorts(verbose = FALSE)
CBANDS <- c(-Inf, 40, 50, 70, Inf); CLAB <- c("<40","40-49","50-69",">=70")
# colours keyed to the age range so 40-49 and 50-69 match panel A, not to bar position
CBANDCOL <- c("<40" = SET3[1], "40-49" = SET3[3], "50-69" = SET3[4], ">=70" = SET3[5])
CSHORT <- c("TCGA - bulk RNA" = "TCGA-BRCA", "METABRIC - bulk RNA" = "METABRIC",
            "SCAN-B - bulk RNA" = "SCAN-B", "TCGA - H&E morphology" = "TCGA H&E")
CSUB <- c("TCGA - bulk RNA" = "bulk RNA", "METABRIC - bulk RNA" = "bulk RNA",
          "SCAN-B - bulk RNA" = "bulk RNA", "TCGA - H&E morphology" = "H&E morphology")
HIF_C <- 0.342                       # BCY luminal moderate-to-strong mTIL fraction
pC1 <- function(k, first = FALSE) {
  par(mar = c(3.9, if (first) 4.2 else 2.6, 3.0, 0.5))
  co <- EXTC[[k]]
  ok <- is.finite(co$age) & is.finite(co$til); a <- co$age[ok]; t <- co$til[ok]
  b  <- cut(a, CBANDS, labels = CLAB, right = FALSE)
  hi <- as.integer(t >= quantile(t, 1 - HIF_C, na.rm = TRUE))
  pc <- 100 * tapply(hi, b, mean, na.rm = TRUE)
  nn <- tapply(hi, b, function(q) sum(!is.na(q)))
  keep <- !is.na(nn) & nn >= 25       # <25 in a band is noise, not a data point
  pt <- suppressWarnings(prop.trend.test(tapply(hi, b, sum, na.rm = TRUE)[keep], nn[keep]))
  ct <- suppressWarnings(cor.test(a, t, method = "spearman"))
  bp <- barplot(pc[keep], names.arg = CLAB[keep], ylim = c(0, 62),
                col = vapply(CBANDCOL[CLAB[keep]], lighten, character(1), USE.NAMES = FALSE),
                border = unname(CBANDCOL[CLAB[keep]]), lwd = 0.8,
                ylab = if (first) "% 'high' (top 34%)" else "", xlab = "", axes = FALSE, cex.names = 0.66)
  axis(2, at = seq(0,60,20), col = GA, col.ticks = GA, cex.axis = 0.7)
  text(bp, pc[keep] + 2.6, sprintf("%.0f", pc[keep]), cex = 0.6, col = "grey25")
  text(bp, 2.4, sprintf("n=%d", nn[keep]), cex = 0.60, col = "grey40")
  title(main = paste0(if (first) "E   " else "", CSHORT[[k]]), cex.main = 0.9, font.main = 1,
        col.main = "grey15", adj = 0, line = 1.4)
  mtext(sprintf("%s, trend p = %.2g", CSUB[[k]], pt$p.value), side = 3, line = 0.35,
        cex = 0.60, col = GT, adj = 0)
  legend("topright", bty = "n", cex = 0.60, text.col = GT,
         legend = sprintf("rho = %+.3f", ct$estimate))
}

forest <- function(D, hr, lo, hi, cols, ttl, sub, xlim, at, showp, padbottom = 0) {
  # padbottom reserves blank rows under the lowest estimate so that a legend can sit there without
  # landing on the bottom label
  y <- rev(seq_len(nrow(D)))
  plot(NA, xlim = xlim, ylim = c(0.4 - padbottom, nrow(D)+0.6), axes = FALSE, xlab = "", ylab = "", log = "x")
  abline(v = 1, col = "grey60", lty = 2)
  # segments() clips at the plot region in silence. Every interval must lie inside it
  stopifnot("a confidence interval is clipped by the x range" =
              all(D[[lo]] >= 10^par("usr")[1] & D[[hi]] <= 10^par("usr")[2]))
  segments(D[[lo]], y, D[[hi]], y, col = cols, lwd = 2.3)
  points(D[[hr]], y, pch = 21, bg = vapply(cols, lighten, character(1), USE.NAMES = FALSE),
         col = cols, lwd = 1.2, cex = 1.25)
  ticks_below(at)
  row_labels(y, D$lab)
  panel_heading(ttl, sub)
  mtext("hazard ratio (BCSS)", side = 1, line = 2.1, cex = PTm(SZ[["axis"]]), col = GL)
  p_column(y, fmt_p3(D[[showp]]))          # returns the p column's right edge
}
pD <- function() { par(mai = FOREST_MAI$B)
  xr <- forest(CE, "aHR","alo","ahi", ifelse(CE$kind == "vis", VIS, DIG),
         "B   BCSS: after adjustment", "early stage I-IIa, full clinical model",
         # x range c(0.40, 2.1): the p column is in the margin, so the upper bound only has to hold the widest
         # interval. The lower bound is set so that the CD8-stroma interval, which starts at 0.416, is not clipped.
         c(0.40, 2.1), c(0.5, 1, 2), "ap", padbottom = 0.9)
  # Keep legend strings short: legend() clips nothing and warns about nothing. The legend is at the bottom
  # right, right-aligned with the p column in the blank space under it, at "bottomleft" the dashed HR = 1
  # line runs through "visual mTIL" and "cell density", and this plot region is too narrow to hold the
  # legend beside the line.
  lg <- legend(xr, grconvertY(0, "npc", "user"), xjust = 1, yjust = 0, xpd = NA, bty = "n",
               cex = PT(SZ[["ann"]]), text.col = GT, pch = 21, pt.bg = c(VIS_F, DIG_F),
               col = c(VIS, DIG), legend = c("visual mTIL","cell density"))
  # legend() returns its box in log10 units on a log axis
  stopifnot("panel B legend reaches the HR = 1 line" = 10^lg$rect$left > 1,
            "panel B legend reaches the lowest row" =
              lg$rect$top < grconvertY(grconvertY(1, "user", "inches") - 8 / 72, "inches", "user")) }
# =====================================================================================
# PANEL C: the myeloid populations (M1, M2, CD68-CD163+) on both endpoints, DDFS (upper) and BCSS
# (lower), adjusted, as two stacked sub-panels, each with its own title, labels and estimates.
# Population: early stage I-IIa Luminal A/B. Figure 2C and panel B list nine measures, none of them
# myeloid, so this panel gives the macrophage compartment (the denominator of SIA) in the same population.
# The whole-cohort estimates differ from the early luminal ones. Both sets are in
# output/tables/F105_myeloid_two_endpoints_log.tsv.
# The numbers come from the step_F105 section above, which asserts its early luminal DDFS cells against
# F2C_draft_myeloid_log.tsv before writing. That section must run first.
# =====================================================================================
MYE_F <- "output/tables/F105_myeloid_two_endpoints_log.tsv"
stopifnot("run scripts/step_F105_myeloid_two_endpoints.R first" = file.exists(MYE_F))
MYE <- fread(MYE_F)[pop == "early luminal"]
MYE_ORD <- c("M1", "M2", "CD68-CD163+")
MYE[, i := match(lab, MYE_ORD)]
stopifnot("expected 3 markers x 2 endpoints" = nrow(MYE) == 6L, !anyNA(MYE$i))
MYE_COL <- c(M1 = IMMUNE_COLORS[["M1"]], M2 = IMMUNE_COLORS[["M2"]],
             `CD68-CD163+` = IMMUNE_COLORS[["Myeloid"]])
# The upper bound only has to hold the widest interval (1.81) and the 2.0 tick, because the p values
# are in the right margin (p_column()). ticks_below() stops the script if the tick labels "0.7" and
# "1.0" touch.
MYE_XLIM <- c(0.62, 2.1); MYE_AT <- c(0.7, 1, 2)

mye_panel <- function(en, letter = "") {
  E <- MYE[endpoint == en][order(i)]
  first <- nzchar(letter)
  par(mai = if (first) FOREST_MAI$C1 else FOREST_MAI$C2)
  y <- rev(seq_len(3))
  plot(NA, xlim = MYE_XLIM, ylim = c(0.4, 3.6), axes = FALSE, xlab = "", ylab = "", log = "x")
  abline(v = 1, col = "grey60", lty = 2)
  stopifnot("a myeloid interval is clipped by the x range" =
              all(E$alo >= 10^par("usr")[1] & E$ahi <= 10^par("usr")[2]))
  cols <- MYE_COL[E$lab]
  segments(E$alo, y, E$ahi, y, col = cols, lwd = 2.3, lend = 1)
  points(E$aHR, y, pch = 21, bg = vapply(cols, lighten, character(1), USE.NAMES = FALSE),
         col = cols, lwd = 1.2, cex = 1.25)
  row_labels(y, E$lab)
  p_column(y, fmt_pfg(E$ap), header = first, wref = fmt_pfg(MYE$ap))
  # the title starts at the column's left edge like every other panel's
  if (first) panel_heading(paste0(letter, "   Myeloid populations"), "early stage I-IIa, full clinical model")
  # endpoint label: 4 pt above the plot region, starting at its left edge
  text(grconvertX(0, "npc", "user"), top_y(4), sprintf("%s, %d events", en, E$ev[1]),
       adj = c(0, 0), cex = PT(SZ[["endpoint"]]), col = GT, font = 3, xpd = NA)
  if (first) axis(1, at = MYE_AT, labels = FALSE, col = GA, col.ticks = GA) else {
    ticks_below(MYE_AT)
    mtext("hazard ratio", side = 1, line = 2.1, cex = PTm(SZ[["axis"]]), col = GL)
  }
}

pE <- function() { par(mai = FOREST_MAI$D)
  forest(AG, "HR","lo","hi", c(VIS, VIS), "D   BCSS by age",
         # xlim holds the crude CI of the age effect, which reaches 3.82 in early stage disease
         "age <40 vs \u226540, stage I-IIa", c(0.75, 4.8), c(1, 2, 4), "p") }

# ---- column plan for the published figure, in printed points ---------------------
# Each forest's margins are measured from its own row labels and p values (forest_mai), plus an
# inset from the column edge, so no label can reach a neighbouring panel. The inset is the gutter: it
# shows which panel a number belongs to.
# Two columns over four rows: on the left the two halves of A above the two halves of C, on the right
# B above D, each spanning two rows, so that every label is at least 7 pt. Widths sum to the 510 pt
# (180 mm) page width.
COLW <- c(A = 215, B = 295, C = 215, D = 295)
ROWH <- c(167, 172, 125, 127)                       # pt, four rows, total 586 pt = 207 mm
# gutters: B's p column to C's labels 11 + 11 pt, C's p column to D's labels 10 + 10 pt
FOREST_MAI <- list(
  B  = forest_mai(CE$lab,  fmt_p3(CE$ap),  inset_l = 10, inset_r = 11, bottom = 4.0 * LN, top = 3.4 * LN),
  C1 = forest_mai(MYE$lab, fmt_pfg(MYE$ap), inset_l = 11, inset_r = 10, bottom = 1.6 * LN, top = 40),
  C2 = forest_mai(MYE$lab, fmt_pfg(MYE$ap), inset_l = 11, inset_r = 10, bottom = 4.0 * LN, top = 2.0 * LN),
  D  = forest_mai(AG$lab,  fmt_p3(AG$p),   inset_l = 10, inset_r = 6, bottom = 4.0 * LN, top = 3.4 * LN))
local({
  pw <- c(B = COLW[["B"]], C = COLW[["C"]], D = COLW[["D"]]) -
        72 * c(sum(FOREST_MAI$B[c(2, 4)]), sum(FOREST_MAI$C1[c(2, 4)]), sum(FOREST_MAI$D[c(2, 4)]))
  cat(sprintf("forest plot widths (pt): B %.1f | C %.1f | D %.1f\n", pw[["B"]], pw[["C"]], pw[["D"]]))
  stopifnot("a forest's plot region is under 40 pt wide" = all(pw >= 40))
})

# Figures are written straight into output/figures, so there is no separate copy step and the
# published file cannot be a stale copy of the built one.
FIGDIR <- "output/figures"; PANDIR <- "output/figures/F2_panels"
dir.create(FIGDIR, showWarnings = FALSE, recursive = TRUE)
for (dv in c("pdf","png")) {
  fn <- file.path(FIGDIR, paste0("Supplementary_Figure_5.", dv))
  # Supplementary Figure 5: A = mTIL composition by age, B = BCSS after adjustment, C = myeloid
  # populations on both endpoints, D = BCSS by age. Other panels are built below as individual files.
  # Layout: two columns over four rows. Panel A (all stages and early stage) and panel C (DDFS and BCSS)
  # are each two stacked sub-panels in the left column, which also aligns their y axes. B and D each
  # span the same two rows in the right column.
  # par(cex = 1) must stay after layout(): on a grid larger than 2x2, layout() rescales every
  # panel's cex to 0.66 without a warning.
  SUPP3_H <- sum(ROWH) / 72
  # the PNG preview is drawn by cairo too (type = "cairo"), so it has the PDF's font metrics. R's
  # default PNG device on macOS (Quartz) measures Helvetica differently.
  reset_metric_cache()               # see reset_metric_cache(): a cairo PNG and PDF can share a stale "M"
  if (dv == "pdf") cairo_pdf(fn, width = FIG_WIDTH_IN, height = SUPP3_H, pointsize = SUPP2_PS) else png(fn, width = FIG_WIDTH_IN, height = SUPP3_H, units = "in", res = 300, pointsize = SUPP2_PS, type = "cairo")
  layout(matrix(c(1, 3,
                  2, 3,
                  4, 6,
                  5, 6), nrow = 4, byrow = TRUE),
         heights = ROWH / 72,
         # widths in points (COLW, above). The forests' margins are measured.
         widths = COLW)
  par(mgp = c(2.4, 0.5, 0), tcl = -0.22, cex.axis = 0.8, cex.lab = 0.84,
      col.axis = GT, col.lab = GL, family = "", cex = 1)
  pA(LUM,   "A   mTIL composition by age", "Luminal A+B, all stages")
  pA(EARLY, "",                            "Luminal A+B, early stage I-IIa")
  pD()
  mye_panel("DDFS", "C"); mye_panel("BCSS")
  pE()
  dev.off()
  dir.create("output/figures", showWarnings = FALSE, recursive = TRUE)
}
for (pp in list(list("FS2_A1_composition_all", function() pA(LUM, "A   mTIL composition by age", "Luminal A+B, all stages"), 4.8, 4.2),
                list("FS2_A2_composition_early", function() pA(EARLY, "", "Luminal A+B, early stage I-IIa"), 4.8, 4.2),
                list("FS2_B_observer_bias", pB, 5.0, 4.4),
                list("FS2_C_stroma_and_overscoring_by_age", function() {
                  par(mfrow = c(1,2)); pCstroma(); pCover()
                }, 7.4, 4.4),
                list("FS2_D_stroma_decomposition", pDstroma, 5.6, 3.2),
                list("FS2_E_external_bars", function() { par(mfrow = c(1,4)); nm <- names(EXTC)
       for (i in seq_along(nm)) pC1(nm[i], first = (i == 1)) }, 12.0, 3.6),
                list("FS2_B_bcss_measures", pD, 6.2, 4.6),
                list("FS2_C_myeloid_two_endpoints", function() {
                  par(mfrow = c(2, 1)); mye_panel("DDFS", "C"); mye_panel("BCSS")
                }, 2.6, 4.2),
                list("FS2_D_bcss_age", pE, 5.6, 3.0)))
  for (dv in c("pdf","png")) {
    fn <- file.path(PANDIR, paste0(pp[[1]], ".", dv))
    reset_metric_cache()
    if (dv == "pdf") cairo_pdf(fn, width = pp[[3]], height = pp[[4]], pointsize = SUPP2_PS) else png(fn, width = pp[[3]], height = pp[[4]], units = "in", res = 300, pointsize = SUPP2_PS, type = "cairo")
    par(mgp = c(2.4, 0.55, 0), tcl = -0.25, cex.axis = 0.85, cex.lab = 0.9,
        col.axis = GT, col.lab = GL, family = "")
    pp[[2]](); dev.off()
  }
cat(sprintf("\nwrote %s/Supplementary_Figure_5.{pdf,png} (A, B, C, D) + the retired panels as files\n", FIGDIR))
})

# ---- step_FS5_build_supp_figure5.R: Supplementary Figure 1 ---------------------------------------------
local({
# Supplementary Figure 1 (the script name FS5 is historical): how the study population and each
# external cohort were defined.
#   A  patient flow, registry to analysis populations
#   B  the four cohorts side by side: modality, eligibility, stage rule, endpoint, n and events
# The paper uses four cohorts, four endpoints and three stage rules. This figure lets a reader check
# the population of any claim in one place. Every n and event count is read from a stored table, never
# typed, so the figure changes with the upstream analysis. METABRIC has one recurrence endpoint,
# relapse-free survival, defined in lib_external_cohorts.R.
suppressWarnings(suppressMessages(library(data.table)))
# The figure prints "≤", which needs a UTF-8 locale. In the "C" locale R draws "..." in its place.
if (!isTRUE(l10n_info()[["UTF-8"]])) Sys.setlocale("LC_CTYPE", "en_US.UTF-8")
stopifnot("no UTF-8 locale: non-ASCII characters would print as '...'" = isTRUE(l10n_info()[["UTF-8"]]))
# cairo_pdf() is used instead of pdf(): R's pdf() device maps ASCII 45 to the glyph "minus", which is 584
# units wide in Helvetica against 333 for "hyphen", so every hyphen would print 75% too long and copied
# text would contain U+2212. A custom .enc file does not fix this. cairo_pdf renders a true hyphen and
# embeds a subset of the font.

options(warn = 1)

GT <- "grey25"; GB <- "grey45"; ACC <- SIA_COLOR
BOXF <- "grey97"; BOXB <- "grey60"

## ---- numbers, read not typed ---------------------------------------------------------------
# Uniform external regime: F89 is the forest source (externals adjusted for age + stage on expanded
# populations, BCY rows passed through unchanged).
FG <- fread("output/tables/F89_three_cohort_forest.tsv")
nev <- function(co) { r <- FG[cohort %like% co][1]; c(r$n, r$ev) }
bcy <- nev("BCY"); met <- nev("METABRIC"); tcg <- nev("TCGA")
# SCAN-B's counts come from the same table as every other cohort's, so one cohort has one number in
# every figure.
scb <- as.numeric(FG[cohort %like% "SCAN-B" & endpoint == SCANB_ENDPOINT_KEY][1, .(n, ev)])
stopifnot("SCAN-B row missing from the forest table" = all(is.finite(scb)))
stopifnot(all(is.finite(c(bcy, met, tcg, scb))))

## ---- A. patient flow -------------------------------------------------------------------
# Sizes and spacing. Every string is sized in true points through PT() and asserted to fit its box,
# nothing is shrunk below the 7 pt floor, the script stops instead.
# Letter spacing: a cairo build with Pango rounds every glyph position to a whole point, which at 4-5 pt
# type moves letters by up to an eighth of their size. A cairo + FreeType build places them exactly, and
# assert_true_letter_spacing() in figure_palette.R refuses to draw with the wrong build.
# The age line gives each band in italic followed by its count, so bands and counts do not run together.
PT <- function(pt, what = "text") { check_type(pt, what); pt / par("ps") }   # cex for a true point size
GS <- "grey30"                 # small running text
SPINE <- list(
  list("Swedish population-based registry", "22,017", "invasive breast cancer 1992-2005, age ≤69"),
  list("Age-stratified sampling frame", "1,171",
       expression(paste(italic("<35"), ": 471, ", italic("35-39"), ": 200, ",
                        italic("40-49"), ": 200, ", italic("50-69"), ": 300"))),
  list("Complete clinical data", "1,120", "patient, tumour, treatment, follow-up to 2020"),
  list("Tumour tissue arrayed", "983", "tissue microarrays, centrally evaluated"),
  list("Study cohort", "832", "complete multiplex immune counts, stage I-III"))
DROP <- c("", "sampling, oversampling young women", "51 incomplete (4%)",
          "137 tissue not retrievable (12%)", "151 incomplete immune counts")
BRANCH <- list(list("Luminal A+B, all stages", "485", "125 distant recurrences"),
               list("Luminal A+B, stage I-IIa", sprintf("%d", bcy[1]),
                    sprintf("%d distant recurrences", bcy[2])))

# Panel A is drawn in point coordinates (1 user unit = 1 pt), so a box width is a number of points and
# strwidth() answers in points. Every string is measured against the box it goes in, in the face it is
# drawn in: text() overplots in silence.
box <- function(xl, yc, w, h, title, n = "", sub = NULL, fill = BOXF, border = BOXB, lwd = 1.1,
                tpt = TYPE[["annot"]]) {
  rect(xl, yc - h/2, xl + w, yc + h/2, col = fill, border = border, lwd = lwd)
  pad <- 5; inner <- w - 2*pad
  nlab <- if (nzchar(n)) sprintf("n = %s", n) else ""
  # title and count share one line and must fit together with a visible gap between them
  fits <- function(pt) strwidth(title, cex = PT(pt), font = 2) +
    (if (nzchar(nlab)) strwidth(nlab, cex = PT(pt), font = 2) + 6 else 0) <= inner
  while (!fits(tpt) && tpt - 0.1 >= TYPE_FLOOR) tpt <- tpt - 0.1
  if (!fits(tpt)) stop(sprintf("box title '%s' does not fit its box at %.1f pt", title, tpt))
  yt <- yc + h/2 - pad - 2.4
  text(xl + pad, yt, title, adj = 0, cex = PT(tpt), font = 2, col = "grey12")
  if (nzchar(nlab)) text(xl + w - pad, yt, nlab, adj = 1, cex = PT(tpt), font = 2, col = ACC)
  for (k in seq_along(sub)) {                       # caption lines, bottom-aligned, 7 pt
    s <- sub[k]
    if (strwidth(s, cex = PT(TYPE[["annot"]])) > inner) stop("caption does not fit its box at 7 pt: ", deparse(s)[1])
    text(xl + pad, yc - h/2 + pad + 2.2 + (length(sub) - k) * 9.2, s, adj = 0,
         cex = PT(TYPE[["annot"]]), col = GS)
  }
}
arrow <- function(x, y0, y1) arrows(x, y0, x, y1, length = 0.07, angle = 22, col = GB, lwd = 1.1)

pA <- function() {
  par(mar = c(0.2, 0.8, 2.2, 0.8)); plot.new()   # 6 pt clear of the page edge
  W <- par("pin")[1] * 72; H <- par("pin")[2] * 72
  plot.window(xlim = c(0, W), ylim = c(0, H), xaxs = "i", yaxs = "i")
  n <- length(SPINE); BW <- 340; BH <- 30; XL <- (W - BW) / 2; CX <- XL + BW/2   # wider boxes, flow centred on the page
  BHb <- 40; tail <- 9 + 9 + BHb + 14                 # connector, branch boxes, their label
  gapy <- (H - 8 - n*BH - tail) / (n - 1)
  stopifnot("panel A is too short for its arrows and drop-out notes" = gapy >= 20)
  ys <- H - 8 - BH/2 - (seq_len(n) - 1) * (BH + gapy)
  for (i in seq_len(n)) {
    s <- SPINE[[i]]; last <- i == n
    box(XL, ys[i], BW, BH, s[[1]], s[[2]], s[[3]],
        fill = if (last) "#FDF2F0" else BOXF, border = if (last) ACC else BOXB,
        lwd = if (last) 1.6 else 1.1)
    if (!last) {
      arrow(CX, ys[i] - BH/2, ys[i+1] + BH/2)
      if (nzchar(DROP[i+1])) {
        ym <- (ys[i] - BH/2 + ys[i+1] + BH/2)/2
        segments(CX, ym, CX + 9, ym, col = GB, lwd = 0.9, lty = 3)
        stopifnot("a drop-out note runs off panel A" = CX + 11 + strwidth(DROP[i+1], cex = PT(TYPE[["annot"]])) <= W)
        text(CX + 11, ym, DROP[i+1], adj = 0, cex = PT(TYPE[["annot"]]), col = GS)
      }
    }
  }
  # the two analysis populations. Their boxes share the panel width, so each caption takes two
  # lines ("n = 485" / "125 distant recurrences"): on one line it needed 3.6 pt type to fit.
  BWb <- (BW - 6) / 2                               # the two branch boxes span the same width as the spine boxes
  xl <- c(XL, XL + BWb + 6); xc <- xl + BWb/2
  ybar <- ys[n] - BH/2 - 9; yb <- ybar - 9 - BHb/2
  stopifnot("the spine must sit between the two branch boxes" = xc[1] < CX && CX < xc[2])
  segments(CX, ys[n] - BH/2, CX, ybar, col = GB, lwd = 1.1)
  segments(xc[1], ybar, xc[2], ybar, col = GB, lwd = 1.1)
  for (k in 1:2) {
    arrow(xc[k], ybar, yb + BHb/2)
    b <- BRANCH[[k]]
    box(xl[k], yb, BWb, BHb, b[[1]], "", c(sprintf("n = %s", b[[2]]), b[[3]]))
  }
  text(mean(xc), yb - BHb/2 - 9, "analysis populations", cex = PT(TYPE[["annot"]]), col = GT, font = 3)
  mtext("A   Patient flow", side = 3, line = 0.4, cex = cex_for("panel_title"), font = 2, col = "grey10", adj = 0)
}

## ---- B. the four cohorts, side by side ---------------------------------------------------
# read, not typed: the same file Figure 2B draws from
.hn <- fread("output/tables/F2B_age_gradient_forest.tsv", sep = "\t")
hne <- .hn[grepl("H&E", cohort), n][1]
stopifnot("no H&E row in the Figure 2B table" = is.finite(hne))
# Each cohort's data source is printed as a second line under its name (element 8), and TCGA-BRCA
# appears twice because it contributes two independent modalities. The H&E lane is age-gradient only
# and enters no survival model. The lane says so because Figure 2B is the only place it is used.
LANES <- list(
  # "Study cohort (BCY)": panel A of this figure already says "Study cohort" at n = 832. The "(mIF)" used
  # in the Figure 3 and 4 forests is redundant here because this table has its own modality column.
  list("Study cohort (BCY)", "multiplex immunofluorescence", "Luminal A+B",
       "stage I-IIa", "DDFS", sprintf("%d / %d", bcy[1], bcy[2]), TRUE,
       "this study, Swedish population-based cohort, 1992-2005"),
  list("METABRIC", "Illumina HT-12 microarray", "luminal, HER2- by IHC/FISH",
       "stage I-II", "RFS", sprintf("%d / %d", met[1], met[2]), FALSE,
       "cBioPortal release of the METABRIC study"),
  # "all stages" is deliberate: TCGA is stage-adjusted, not stage-restricted, because restricting it
  # to stage I-II leaves 41 of 75 events. The legend explains it.
  list("TCGA-BRCA", "RNA-seq (TPM)", "luminal, ERBB2-low proxy",
       "all stages", "PFI", sprintf("%d / %d", tcg[1], tcg[2]), FALSE,
       "GDC expression, Pan-Cancer Clinical Data Resource for outcome"),
  # The stage rule is taken from SCANB_POP_LABEL, so it cannot drift from the analysis.
  list("SCAN-B", "RNA-seq (FPKM)", "luminal, ER+/HER2-",
       SCANB_POP_LABEL, SCANB_ENDPOINT_KEY, sprintf("%d / %d", scb[1], scb[2]), FALSE,
       "Mendeley 10.17632/yzxtxn4nmd, age from GEO GSE202203"),
  # n here is the Figure 2B population, not a survival population, because this modality is never
  # entered into a survival model. The "-" in the events column says so.
  list("TCGA-BRCA (H&E)", "H&E morphology, deep learning", "luminal, ERBB2-low proxy",
       "all stages", "age gradient only", sprintf("%d / -", hne), FALSE,
       "PathAI PathExplore harmonised features, 20 Nov 2023"))
HDR <- c("cohort", "modality", "eligibility", "stage rule", "endpoint", "n / events")

pB <- function() {
  par(mar = c(0.2, 0.8, 2.2, 0.8))   # 6 pt clear of the page edge
  # ylim runs below zero to leave room for the five cohort lanes and the four footer lines.
  plot(NA, xlim = c(0, 100), ylim = c(-2.9, 12), axes = FALSE, xlab = "", ylab = "")
  # Column positions are measured, not fixed: widths come from strwidth() on the actual strings, headers
  # included, in the face each column is drawn in, with the slack spread evenly and the last column
  # right-aligned. All cells are drawn at the annotation size (7 pt). If a string does not fit, the
  # script stops and says so. An assertion below refuses to draw a panel whose columns touch, because
  # text() overplots in silence.
  CEXH <- PT(TYPE[["annot"]]); CEXC <- rep(PT(TYPE[["annot"]]), 6); BOLD <- c(TRUE, FALSE, FALSE, TRUE, FALSE, TRUE)
  colw <- function(j, cx) max(strwidth(HDR[j], cex = CEXH, font = 3),
                              strwidth(vapply(LANES, function(L) as.character(L[[j]]), ""), cex = cx,
                                       font = if (BOLD[j]) 2 else 1))
  SHRINK <- 1.0
  repeat {
    wc <- vapply(seq_along(HDR), function(j) colw(j, CEXC[j] * SHRINK), numeric(1))
    need <- sum(wc[1:5]) + 1.6 * 4                       # 1.6 units is the minimum gutter
    avail <- 100 - wc[6] - 2.0
    if (need <= avail || min(CEXC) * SHRINK * 0.99 < PT(TYPE_FLOOR)) break
    SHRINK <- SHRINK * 0.99
  }
  stopifnot("panel B columns do not fit at the annotation size: shorten a string or widen the panel" = need <= avail)
  CEXC <- CEXC * SHRINK
  gut <- 1.6 + (avail - need) / 4
  xs <- numeric(6); xs[1] <- 1
  for (j in 2:5) xs[j] <- xs[j - 1] + wc[j - 1] + gut
  xs[6] <- 100                                            # right-aligned
  stopifnot("panel B columns still overlap" =
              all(xs[2:5] >= xs[1:4] + wc[1:4]) && (100 - wc[6]) >= xs[5] + wc[5])
  ytop <- 11.3
  for (j in seq_along(HDR))
    text(xs[j], ytop + 0.8, HDR[j], adj = if (j == 6) 1 else 0, cex = CEXH, font = 3, col = GS)
  segments(0, ytop + 0.35, 100, ytop + 0.35, col = "grey70", lwd = 1)
  # row pitch 2.05 and ytop raised, to open four clear lines at the foot of the panel
  for (i in seq_along(LANES)) {
    L <- LANES[[i]]; y <- ytop - (i - 1) * 1.92 - 0.85
    if (L[[7]]) rect(0, y - 0.88, 100, y + 0.98, col = "#FDF2F0", border = NA)
    text(xs[1], y + 0.28, L[[1]], adj = 0, cex = CEXC[1], font = 2,
         col = if (L[[7]]) ACC else "grey12")
    text(xs[2], y + 0.28, L[[2]], adj = 0, cex = CEXC[2], col = GT)
    text(xs[3], y + 0.28, L[[3]], adj = 0, cex = CEXC[3], col = GT)
    # the stage rule is the thing readers most often mis-attribute, so it is emphasised
    text(xs[4], y + 0.28, L[[4]], adj = 0, cex = CEXC[4], font = 2,
         col = if (grepl("unrestricted", L[[4]])) "grey45" else "grey12")
    text(xs[5], y + 0.28, L[[5]], adj = 0, cex = CEXC[5], col = GT)
    text(xs[6], y + 0.28, L[[6]], adj = 1, cex = CEXC[6], font = 2, col = ACC)
    # the data source, second line under the cohort name
    stopifnot("a data-source line runs off panel B" = xs[1] + strwidth(L[[8]], cex = PT(TYPE[["annot"]])) <= 99)
    text(xs[1], y - 0.50, L[[8]], adj = 0, cex = PT(TYPE[["annot"]]), col = GS)
    segments(0, y - 0.98, 100, y - 0.98, col = "grey88", lwd = 0.7)
  }
  # The footer must agree with the table row above it on the stage rule. Every SCAN-B row here is the
  # distant relapse-free interval (DRFi), RFi is the broader endpoint, reported separately in the
  # Supplement, and the two must not be conflated. The footer is wrapped by measurement at 7 pt, not
  # broken by hand and shrunk, so that it keeps one size and no line is clipped. Clauses are separated
  # by full stops.
  FOOT_TXT <- c(
    paste("DDFS (distant disease-free survival), RFS (relapse-free survival),",
          "PFI (progression-free interval) and DRFi (distant recurrence-free interval).",
          "All four are recurrence endpoints. In SCAN-B the broader relapse-free interval",
          "(RFi) is reported beside DRFi in the Supplement."),
    sprintf(paste("Stage rules differ because each cohort records stage differently.",
                  "METABRIC stops at I-II. TCGA retains too few events under the exact cut and carries",
                  "stage as a covariate instead. SCAN-B is restricted to %s, reconstructed from tumour",
                  "size and node status."), SCANB_POP_LABEL))
  wrap <- function(s, cex, maxw) {
    out <- character(); cur <- ""
    for (w in strsplit(s, " ", fixed = TRUE)[[1]]) {
      nxt <- if (nzchar(cur)) paste(cur, w) else w
      if (strwidth(nxt, cex = cex) <= maxw) cur <- nxt else { out <- c(out, cur); cur <- w }
    }
    c(out, cur)
  }
  FOOT_L <- lapply(FOOT_TXT, wrap, cex = PT(TYPE[["annot"]]), maxw = 96); FOOT <- unlist(FOOT_L)
  pitch <- 9.4 / (par("pin")[2] * 72 / diff(par("usr")[3:4]))      # 9.4 pt between baselines
  para  <- rep(seq_along(FOOT_L), lengths(FOOT_L))                 # half a line between the two notes
  yfoot <- 1.0 - (seq_along(FOOT) - 1) * pitch - (para - 1) * pitch * 0.5
  stopifnot("footer lines do not fit the panel at the annotation size" = max(strwidth(FOOT, cex = PT(TYPE[["annot"]]))) <= 97,
            "the footer runs off the bottom of panel B" = min(yfoot) - pitch/2 >= par("usr")[3],
            "the footer still calls SCAN-B unrestricted while its row says otherwise" =
              !grepl("unrestricted", SCANB_POP_LABEL))
  text(2, yfoot, FOOT, adj = 0, cex = PT(TYPE[["annot"]]), col = GT)
  stopifnot("the last cohort row now overlaps the footer" =
              (ytop - (length(LANES) - 1) * 1.92 - 0.85 - 0.98) > 1.0 + 0.30)
  mtext("B   Cohorts, sources, eligibility and endpoints", side = 3, line = 0.4, cex = cex_for("panel_title"),
        font = 2, col = "grey10", adj = 0)
}


# =====================================================================================
# Alternative panel B ("B v2"), the lanes design. Both versions are built. The standard version is
# Supplementary Figure 1. The lanes alternative is written only to output/figures and is not a
# submission file. The lanes panel needs the full filter chain, not only the final counts, so the
# chains are defined here.
# =====================================================================================
# per-cohort colours for the lanes panel
COH <- c(BCY = SIA_COLOR, METABRIC = IMMUNE_COLORS[["M2"]], TCGA = "#B3DE69", `SCAN-B` = "#BC80BD")
lighten <- function(col, f) { v <- col2rgb(col); v <- v + (255 - v) * f
                              rgb(v[1], v[2], v[3], maxColorValue = 255) }
CH <- list(
  BCY = list(cols = COH[["BCY"]], endpoint = "DDFS", ev = 70,
             step = c("registry", "sampled", "clinical data", "tissue arrayed",
                      "immune counts", "Luminal A+B", "stage I-IIa"),
             n = c(22017, 1171, 1120, 983, 832, 485, 371)),
  METABRIC = list(cols = COH[["METABRIC"]], endpoint = "RFS", ev = 261,
             step = c("profiled", "luminal", "HER2-negative", "stage I-II", "analysed"),
             n = c(1980, 1140, 1077, 750, 724)),
  TCGA = list(cols = COH[["TCGA"]], endpoint = "PFI", ev = 81,
             step = c("profiled", "luminal", "ERBB2-low", "analysed"),
             n = c(1111, 780, 663, 657)),
  # the mature Mendeley release, full cohort, DRFi
  `SCAN-B` = list(cols = COH[["SCAN-B"]], endpoint = SCANB_ENDPOINT_KEY, ev = scb[2],
             step = c("profiled", "ER+/HER2-", "PAM50 luminal", "analysed"),
             n = c(9206, 4924, 4323, scb[1])))
FIN <- vapply(CH, function(c) tail(c$n, 1), numeric(1))
stopifnot(FIN[["BCY"]] == 371, FIN[["METABRIC"]] == 724, FIN[["TCGA"]] == 657)


fmt <- function(n) formatC(n, big.mark = ",", format = "d")

pB_v2 <- function() {
  par(mar = c(1.0, 7.6, 3.0, 1.0))
  plot(NA, xlim = c(0, 100), ylim = c(0.3, 4.9), axes = FALSE, xlab = "", ylab = "")
  for (i in seq_along(CH)) {
    C <- CH[[i]]; y <- length(CH) - i + 1; K <- length(C$n)
    segments(2, y, 88, y, col = "grey85", lwd = 7, lend = 1)
    xs <- seq(4, 84, length.out = K)
    for (k in seq_len(K)) {
      last <- k == K
      points(xs[k], y, pch = 21, cex = if (last) 2.3 else 1.7,
             bg = if (last) C$cols else "white", col = C$cols, lwd = 1.6)
      text(xs[k], y + 0.30, fmt(C$n[k]), cex = 0.60, font = 2, col = "grey12")
      text(xs[k], y - 0.30, C$step[k], cex = 0.52, col = GB, srt = 0)
    }
    rect(90, y - 0.20, 100, y + 0.20, col = lighten(C$cols, 0.8), border = NA)
    text(95, y, C$endpoint, cex = 0.66, font = 2, col = "grey15")
    text(-1, y, names(CH)[i], adj = 1, cex = 0.88, font = 2, col = C$cols, xpd = NA)
    text(-1, y - 0.26, sprintf("%d events", C$ev), adj = 1, cex = 0.60, col = GB, xpd = NA)
  }
  text(95, length(CH) + 0.62, "endpoint", cex = 0.60, font = 3, col = GB)
  mtext("B   How each cohort was cut", side = 3, line = 1.5, cex = 1.0, font = 2,
        col = "grey10", adj = 0)
  mtext("one lane per cohort; each marker is a filter, the filled marker is the analysed set",
        side = 3, line = 0.4, cex = 0.66, col = GT, adj = 0)
}



dir.create("output/figures", showWarnings = FALSE, recursive = TRUE)
FS5_H <- 7.55   # inches (180 mm wide x 192 mm)
assert_true_letter_spacing()        # stops here if this R would round letter positions
for (dv in c("pdf", "png")) {
  fn <- file.path("output/figures", paste0("FS5_cohorts_and_flow.", dv))
  if (dv == "pdf") cairo_pdf(fn, width = FIG_WIDTH_IN, height = FS5_H, pointsize = TYPE_BASE) else
    png(fn, width = FIG_WIDTH_IN, height = FS5_H, units = "in", res = 300, pointsize = TYPE_BASE)
  # panel A above panel B, heights in inches of the 180 mm wide page
  layout(matrix(1:2, ncol = 1), heights = c(4.65, 2.9))   # stacked so every label is 7 pt or more
  pA(); pB(); dev.off()
}
dir.create("output/figures", showWarnings = FALSE, recursive = TRUE)
# Published as Supplementary Figure 1 (the name FS5 is historical).
file.copy("output/figures/FS5_cohorts_and_flow.pdf",
          "output/figures/Supplementary_Figure_1.pdf", overwrite = TRUE)
# ---- the alternative, panel B replaced by the lanes design --------------------------------
for (dv in if (identical(Sys.getenv("BCY_BV2"), "1")) c("pdf", "png") else character()) {   # built only on request (BCY_BV2=1), it is not a submission file
  fn <- file.path("output/figures", paste0("FS5_cohorts_and_flow_Bv2.", dv))
  if (dv == "pdf") cairo_pdf(fn, width = 13.4, height = 5.6, pointsize = 10) else
    png(fn, width = 13.4, height = 5.6, units = "in", res = 300, pointsize = 10)
  layout(matrix(1:2, nrow = 1), widths = c(1, 1.5))
  pA(); pB_v2(); dev.off()
}
# The alternative panel is written only to output/figures, and only when BCY_BV2=1. It is not a
# submission file.
cat("wrote output/figures/FS5_cohorts_and_flow.{pdf,png}\n")
cat("  -> output/figures/FS5_cohorts_and_flow_Bv2.pdf  (alternative panel B, lanes design,\n")
cat("     not copied into output/figures. It is an option, not a submission file)\n")
cat("  -> output/figures/Supplementary_Figure_1.pdf\n")
cat(sprintf("  counts read from tables: BCY %d/%d | METABRIC %d/%d | TCGA %d/%d | SCAN-B %d/%d\n",
            bcy[1], bcy[2], met[1], met[2], tcg[1], tcg[2], scb[1], scb[2]))
})

# ---- step_FS1b_supp2_panelC_bcss_subtype.R: Supplementary Figure 2, panel C ----------------------------
local({
# Supplementary Figure 2 panel C: Kaplan-Meier breast cancer-specific survival by surrogate subtype
# (Subtype_BCY21), whole cohort, unclassified tumours not shown, on the corrected times to death.
# Drawn in the figure palette (SUBTYPE_COLORS) at the type sizes of figure_palette.R.
# Writes output/figures/FS1_panels/Supp2C_bcss_by_subtype.pdf/.png (standalone panel), Supp2C_overlay.pdf
# (transparent 510 x 335 pt page, 180 mm wide, with the panel and the panel letters B and C) and
# output/tables/FS1b_supp2C_bcss_by_subtype.tsv (n, events, 10- and 20-y BCSS per subtype).
suppressWarnings(suppressMessages({ library(foreign); library(survival); library(data.table) }))
d <- suppressWarnings(read.spss("data/bcy_mif/BCY_workingr_832_updated_211024.sav",
      use.value.labels = TRUE, to.data.frame = TRUE, max.value.labels = Inf, trim.factor.names = TRUE))
d <- bcy_apply_endpoint_fix(d, patch = "data/bcy_mif/BCY_endpoint_time_patch.tsv")          # BCSS time is the date of death
lv <- function(x) trimws(as.character(x))
K <- data.table(sub = lv(d$Subtype_BCY21), t = as.numeric(d$futime2021),
                e = as.integer(lv(d$BCcens2021) == "Breast cancer death"))
K <- K[sub %in% SUBTYPE_ORDER[SUBTYPE_ORDER != "Unclassified"]]
K[, sub := factor(sub, levels = SUBTYPE_ORDER[1:5])]
stopifnot(nrow(K) == 776L)                                  # 832 - 56 unclassified
LAB <- c("Lum A" = "Lum A", "Lum B" = "Lum B", "Lum Her2" = "Lum-HER2+", "Her2 exp" = "non-Lum HER2+", "Triple neg" = "TNBC")
sf <- survfit(Surv(t, e) ~ sub, data = K)
lr <- survdiff(Surv(t, e) ~ sub, data = K); lr_p <- pchisq(lr$chisq, df = 4, lower.tail = FALSE)
s10 <- summary(sf, times = c(10, 20), extend = TRUE)
TAB <- data.table(subtype = sub("^sub=", "", as.character(s10$strata)), time = s10$time, n_risk = s10$n.risk,
                  surv = s10$surv, lo = s10$lower, hi = s10$upper)
TAB <- merge(TAB, K[, .(n = .N, events = sum(e)), by = .(subtype = as.character(sub))], by = "subtype")
fwrite(TAB[order(match(subtype, SUBTYPE_ORDER), time)], "output/tables/FS1b_supp2C_bcss_by_subtype.tsv", sep = "\t")
cat("BCSS by subtype, corrected times: log-rank p =", signif(lr_p, 3), "\n")
print(TAB[time == 10, .(subtype, n, events, bcss10 = round(surv, 3))])
stopifnot(min(K[e == 1, t]) < 2)                             # at least one death before year 2

XM <- 30
draw_km <- function(cx_tick, cx_lab, cx_leg, lwk, pt_cex) {
  plot(NA, xlim = c(0, XM), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "", xaxs = "i", yaxs = "i")
  for (i in seq_along(levels(K$sub))) {
    # summary() drops censoring times by default, which would make every curve stop at its last death
    # instead of its last follow-up, censored = TRUE is required.
    L <- levels(K$sub)[i]; s <- summary(sf[i], censored = TRUE)
    lines(c(0, s$time), c(1, s$surv), type = "s", col = SUBTYPE_COLORS[[L]], lwd = lwk)
    cen <- s$n.censor > 0
    if (any(cen)) points(s$time[cen], s$surv[cen], pch = 3, cex = pt_cex, col = SUBTYPE_COLORS[[L]], lwd = lwk * 0.35)
  }
  axis(1, at = seq(0, XM, 10), cex.axis = cx_tick, col = "grey40", col.ticks = "grey40", lwd = 0.8)
  axis(2, at = seq(0, 1, 0.25), labels = sprintf("%.2f", seq(0, 1, 0.25)), las = 1, cex.axis = cx_tick,
       col = "grey40", col.ticks = "grey40", lwd = 0.8)
  mtext("BCSS", side = 2, line = 3.0, cex = cx_lab)
  mtext("Time (years)", side = 1, line = 2.2, cex = cx_lab)
  legend("bottomleft", inset = c(0.02, 0.02), bty = "n", cex = cx_leg, lwd = lwk, seg.len = 1.2, ncol = 2,
         x.intersp = 0.6, y.intersp = 1.0, col = SUBTYPE_COLORS[levels(K$sub)], legend = LAB[levels(K$sub)])
}

dir.create("output/figures/FS1_panels", showWarnings = FALSE, recursive = TRUE)
# ---- standalone panel, at print size of the box it fills (225 x 165 pt on the 510 x 335 pt page) ------------
W_IN <- 225 / 72; H_IN <- 165 / 72
for (dev in c("pdf", "png")) {
  fn <- sprintf("output/figures/FS1_panels/Supp2C_bcss_by_subtype.%s", dev)
  if (dev == "pdf") cairo_pdf(fn, width = W_IN, height = H_IN, pointsize = TYPE_BASE) else
    png(fn, width = W_IN, height = H_IN, units = "in", res = 300, pointsize = TYPE_BASE)
  par(mar = c(3.4, 4.2, 0.6, 0.6), mgp = c(2.2, 0.6, 0))
  draw_km(cex_for("tick"), cex_for("axis_title"), cex_for("annot"), 1.6, 0.45)
  dev.off()
}
# ---- overlay page, transparent, 510 x 335 pt = 180 mm wide, 1:1 with the printed page ----------------
# The page is drawn at its final printed size, so sizes here are the palette's true points.
PW <- 510; PH <- 335
cairo_pdf("output/figures/FS1_panels/Supp2C_overlay.pdf", width = PW / 72, height = PH / 72,
          pointsize = TYPE_BASE, bg = "transparent")
par(fig = c(0, 1, 0, 1), mar = c(0, 0, 0, 0))
plot(NA, xlim = c(0, PW), ylim = c(0, PH), xaxs = "i", yaxs = "i", axes = FALSE, xlab = "", ylab = "")
par(fig = c(272 / PW, 497 / PW, 20 / PH, 185 / PH), new = TRUE, mar = c(3.4, 4.2, 0.6, 0.6), mgp = c(2.2, 0.6, 0))
draw_km(cex_for("tick"), cex_for("axis_title"), cex_for("annot"), 1.6, 0.45)
# panel letters B (the matrix) and C: bold 9 pt like the other figures
par(fig = c(0, 1, 0, 1), new = TRUE, mar = c(0, 0, 0, 0))
plot(NA, xlim = c(0, PW), ylim = c(0, PH), xaxs = "i", yaxs = "i", axes = FALSE, xlab = "", ylab = "")
text(c(6, 262), 178, c("B", "C"), adj = c(0, 0), font = 2, cex = cex_for("panel_letter"), col = "grey10")
dev.off()
cat("wrote output/figures/FS1_panels/Supp2C_bcss_by_subtype.{pdf,png} and Supp2C_overlay.pdf\n")
})

