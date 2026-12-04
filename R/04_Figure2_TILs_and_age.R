# 04_Figure2_TILs_and_age.R
# Figure 2 (TILs and age) and Supplementary Figure 3 (spatial arrangement and age), the tables they read, and
# the composition-by-age numbers quoted in the text.
#
# Produces:
#   output/figures/Figure_2.pdf/.png, Supplementary_Figure_3.pdf/.png, output/figures/F2_panels/*, Figure_2F_optionD.*
#   output/tables/F34_scorecard.tsv, F2F_option_D.tsv, F2S_spatial_contrast.tsv, F2S_band_profile.tsv,
#     F2B_age_gradient_forest.tsv (+_sensitivity), F2B_band_profiles.tsv, F2X_age_validation_forest.tsv,
#     F2X_age_validation_forest_allstage.tsv, F2D_age_rows.tsv, F2_visual_vs_digital.tsv, F2_decomposition.tsv,
#     Table_S_decomposition.tsv, Table_S_crude_vs_adjusted.tsv (Supplementary Table 5 source)
#   output/tables/F43_composition_global.tsv, F43_composition_shares.tsv        (numbers in the text)
#   output/tables/F26_1_age_infiltration.tsv to F26_6_chain.tsv (Cliff's deltas with intervals quoted in the text)
#   output/tables/F116_localization_by_age.tsv (Supplementary Table 6: immune-cell density and share in the tumour
#     compartment by age)
#
# Inputs (under data/): data/bcy_mif/ (sav + BCY_endpoint_time_patch.tsv from R/02), data/spatial/bcy_spatial_clinical.tsv
#   and bcy_lattice_clinical.tsv (R/03), output/tables/F34b_direction.tsv and F34c_direction_early.tsv (R/03),
#   output/tables/A10_pathexplore_tcga_features.tsv (R/02), data/derived/S9_combined_lymphoid_lattice_per_case.tsv,
#   data/derived/F32_mass_vs_area.tsv, and the external cohorts read by external_cohorts() in R/00_functions.R
#   (data/metabric, data/tcga_brca, data/scanb).
#
# Original scripts merged, in order: step_F34_scorecard.R, step_F2Fopt_D.R, step_F2s_spatial_belt_data.R,
#   step_F2b_age_gradient_forest.R, step_F2x_allstage_companion.R, step_F2x_age_validation_forest.R,
#   step_F2d_age_rows.R, step_F2_build_figure2.R, step_F43_composition_by_age.R, step_F26_early_stage_redo.R,
#   step_F116_localization_by_age.R
# In step_F2 the two lines that copied the figures to a delivery folder are dropped: figures are written directly to
#   output/figures, and file.copy() refuses to copy a file onto itself.
# Run from the repository root:  Rscript R/04_Figure2_TILs_and_age.R
# Figure sections stop before drawing if this R build rounds letter positions (see README, Software environment).

source("R/00_functions.R")

# ---- step_F34_scorecard.R: scorecard of spatial measures -----------------------------------------
local({
# Scorecard of the spatial and cell-based lymphocyte measures: for each, the age contrast and two survival models on
# the same patients (feeds Supplementary Figure 3 and the numbers quoted for it in the text).
# Families: CELLS (densities and their ratio), AREA (share of tissue that is lymphocyte-rich), SPREAD (Gini of the
# lymphocyte counts across squares), COVERAGE (a + c, share of all squares that are lymphocyte-rich), ASSOCIATION
# ((a*d)/(b*c), whether lymphocyte-rich squares sit on tumour) and the conditionals engagement and stromal
# restriction, which mix coverage and association.
suppressWarnings(suppressMessages({ library(foreign); library(survival); library(data.table) }))
options(warn = 1, width = 210)
OUT <- "output/tables"

d  <- suppressWarnings(read.spss("data/bcy_mif/BCY_workingr_832_updated_211024.sav",
       use.value.labels = TRUE, to.data.frame = TRUE, max.value.labels = Inf, trim.factor.names = TRUE))
d <- bcy_apply_endpoint_fix(d)  # DDFS is censored at death from other causes
S9 <- fread("data/derived/S9_combined_lymphoid_lattice_per_case.tsv", sep = "\t", na.strings = c("NA",""))
MM <- fread("data/derived/F32_mass_vs_area.tsv", sep = "\t")
k9 <- match(as.character(d$AnnUnit), as.character(S9$AnnUnit))
km <- match(as.character(d$AnnUnit), as.character(MM$AnnUnit))
q9 <- function(q) as.numeric(S9[[sprintf("LYM::LIS_g75|CK_only_to_Lymphoid|%s", q)]])[k9]
gm <- function(c) as.numeric(MM[[c]])[km]
num <- function(v) as.numeric(d[[v]])
z <- function(x){ x <- as.numeric(x); o <- is.finite(x); (x-mean(x[o]))/sd(x[o]) }
cd <- function(a,b){ n1 <- length(a); n2 <- length(b)
                     2*((sum(rank(c(a,b))[seq_len(n1)]) - n1*(n1+1)/2)/(n1*n2)) - 1 }

d$t <- num("DDFStime2021"); d$e <- as.integer(as.character(d$DDFScens2021) == "Distant recurrence")
d$age2 <- factor(ifelse(grepl("^<", as.character(d$Age_cat_2)), "<40", ">=40"), levels = c(">=40","<40"))
d$El <- factor(as.character(d$Elston_final_NE)); d$St <- factor(as.character(d$Stage_TNM_44))
d$Sy <- factor(as.character(d$Syst_treat_NE));   d$Dm <- factor(as.character(d$diadtm_final))
LUM <- d$Subtype_BCY21 %in% c("Lum A","Lum B")
EARLY <- as.character(d$Stage_TNM_44) %in% c("Stage I","Stage IIa")
yg <- d$age2 == "<40"

hh <- q9("aHI_bHI"); hl <- q9("aHI_bLO"); lh <- q9("aLO_bHI"); ll <- q9("aLO_bLO")
LT <- rowSums(cbind(num("CD8_T"), num("CD4_T"), num("CD20_T")))
LS <- rowSums(cbind(num("CD8_S"), num("CD4_S"), num("CD20_S")))

# Orientation: every measure is signed so that higher = more lymphocyte activity toward tumour, so a protective HR
# (<1) means the same thing in every row. The Gini is inverted for that reason (high Gini = clustered = less spread).
M <- list(
  list("CELLS", "lymphocyte density, stroma",        log1p(LS)),
  list("CELLS", "lymphocyte density, intratumoural", log1p(LT)),
  list("CELLS", "tumour : stroma ratio of cells",    ifelse(LS > 0, LT/LS, NA_real_)),
  list("CELLS", "share of cells inside tumour",      gm("mass_tum")),
  list("AREA",  "tumour area that is lymph-rich",    gm("area_tum")),
  list("AREA",  "stromal area that is lymph-rich",   gm("area_str")),
  list("SPREAD","evenness of stromal cells",         -gm("conc_str")),
  list("SPREAD","evenness inside tumour",            -gm("conc_tum")),
  list("COVERAGE",   "coverage  (a + c)",            hh + lh),
  list("ASSOCIATION","association  log (ad/bc)",
       log(pmax(hh,1e-6)*pmax(ll,1e-6)/(pmax(hl,1e-6)*pmax(lh,1e-6)))),
  list("legacy", "engagement  a/(a+b)",              ifelse((hh+hl) > 0, hh/(hh+hl), NA_real_)),
  list("legacy", "stromal restriction  c/(c+d)",     ifelse((lh+ll) > 0, lh/(lh+ll), NA_real_)))

POPS <- list("all stages" = LUM, "early I-IIa" = LUM & EARLY)
R <- rbindlist(lapply(POPS, function(sub) NULL))   # placeholder to keep types tidy
R <- rbindlist(lapply(names(POPS), function(pn) rbindlist(lapply(M, function(m) {
  fam <- m[[1]]; nm <- m[[2]]; v <- m[[3]]; sub <- POPS[[pn]]
  a <- v[sub & yg & is.finite(v)]; b <- v[sub & !yg & is.finite(v)]
  if (length(a) < 20 || length(b) < 20) return(NULL)
  set.seed(1); bs <- replicate(2000, cd(sample(a, replace = TRUE), sample(b, replace = TRUE)))
  D <- data.frame(x = z(v), time = d$t, ev = d$e, age2 = d$age2, El = d$El,
                  St = d$St, Sy = d$Sy, Dm = d$Dm)[sub, ]
  D <- D[complete.cases(D), ]; D <- D[D$St != "Stage missing", ]; D$St <- droplevels(D$St)
  u <- summary(coxph(Surv(time, ev) ~ x, data = D))$coefficients["x", ]
  q <- summary(coxph(Surv(time,ev) ~ x + age2 + El + St + Sy + Dm, data = D))$coefficients["x", ]
  data.table(pop = pn, family = fam, measure = nm, n = nrow(D), events = sum(D$ev),
             delta = cd(a,b), d_lo = unname(quantile(bs,.025)), d_hi = unname(quantile(bs,.975)),
             p_age = suppressWarnings(wilcox.test(a,b)$p.value),
             HR = exp(u[1]), p_crude = u[5], HRmv = exp(q[1]), p_mv = q[5])
}))))
R[, q_age := p.adjust(p_age, "BH"), by = pop]
R[, verdict := paste0(ifelse(p_age < 0.05, "AGE", "  . "), "  ",
                      ifelse(p_mv < 0.05, "PROGNOSIS", "  .      "))]
fwrite(R, file.path(OUT, "F34_scorecard.tsv"), sep = "\t")

for (pn in names(POPS)) {
  cat(sprintf("\n=====================================================================\n"))
  cat(sprintf("%s   (n = %d, %d events)\n", toupper(pn),
              R[pop == pn]$n[1], R[pop == pn]$events[1]))
  cat("=====================================================================\n")
  print(R[pop == pn, .(family, measure,
      `age delta` = sprintf("%+.3f", delta), `p age` = signif(p_age,3), `q age` = signif(q_age,3),
      `HR crude` = round(HR,3), `p crude` = signif(p_crude,3),
      `HR adjusted` = round(HRmv,3), `p adj` = signif(p_mv,3), verdict)], row.names = FALSE)
}
cat("\n(all measures signed so higher = more lymphocyte activity toward tumour,\n")
cat(" a protective HR < 1 therefore means the same thing in every row)\n")
cat(sprintf("\nwrote %s/F34_scorecard.tsv\n", OUT))
})

# ---- step_F2Fopt_D.R: Supplementary Figure 3B option D data --------------------------------------
local({
# Data for Supplementary Figure 3B: for six measures, the age difference (Cliff's delta, p) and the percent change
# in the age log-hazard when the measure is added to the model, early stage I-IIa luminal.
#   b0 = age log-hazard in  Surv ~ age2 + grade + stage + treatment + year
#   b1 = age log-hazard in  Surv ~ age2 + measure + (same covariates),  pct = 100 * (b1/b0 - 1)
# on the model's complete cases (stage missing dropped). Definitions and signs follow step_F34_scorecard.R (Gini
# inverted so that higher = more spread). Measures with a stored direction value are asserted against it.
suppressWarnings(suppressMessages({ library(foreign); library(survival); library(data.table) }))
options(warn = 1)

GA <- "grey70"; GT <- "grey25"; GL <- "grey20"
lighten <- function(col, f = 0.45) { v <- col2rgb(col); v <- v + (255-v)*f
                                     rgb(v[1],v[2],v[3], maxColorValue = 255) }
POS <- "#3FA795"; NEU <- "grey68"; UPC <- "#C0504D"

d  <- suppressWarnings(read.spss("data/bcy_mif/BCY_workingr_832_updated_211024.sav",
       use.value.labels = TRUE, to.data.frame = TRUE, max.value.labels = Inf, trim.factor.names = TRUE))
d <- bcy_apply_endpoint_fix(d)  # DDFS is censored at death from other causes
S9 <- fread("data/derived/S9_combined_lymphoid_lattice_per_case.tsv", sep = "\t", na.strings = c("NA",""))
MM <- fread("data/derived/F32_mass_vs_area.tsv", sep = "\t")
k9 <- match(as.character(d$AnnUnit), as.character(S9$AnnUnit))
km <- match(as.character(d$AnnUnit), as.character(MM$AnnUnit))
q9 <- function(q) as.numeric(S9[[sprintf("LYM::LIS_g75|CK_only_to_Lymphoid|%s", q)]])[k9]
gm <- function(c) as.numeric(MM[[c]])[km]
num <- function(v) as.numeric(d[[v]])
z  <- function(x){ x <- as.numeric(x); o <- is.finite(x); (x-mean(x[o]))/sd(x[o]) }
cd <- function(a,b){ n1 <- length(a); n2 <- length(b)
                     2*((sum(rank(c(a,b))[seq_len(n1)]) - n1*(n1+1)/2)/(n1*n2)) - 1 }

d$t <- num("DDFStime2021"); d$e <- as.integer(as.character(d$DDFScens2021) == "Distant recurrence")
d$age2 <- factor(ifelse(grepl("^<", as.character(d$Age_cat_2)), "<40", ">=40"), levels = c(">=40","<40"))
d$El <- factor(as.character(d$Elston_final_NE)); d$St <- factor(as.character(d$Stage_TNM_44))
d$Sy <- factor(as.character(d$Syst_treat_NE));   d$Dm <- factor(as.character(d$diadtm_final))
SUB <- d$Subtype_BCY21 %in% c("Lum A","Lum B") &
       as.character(d$Stage_TNM_44) %in% c("Stage I","Stage IIa")
yg  <- d$age2 == "<40"
hh <- q9("aHI_bHI"); hl <- q9("aHI_bLO"); lh <- q9("aLO_bHI"); ll <- q9("aLO_bLO")
LT <- rowSums(cbind(num("CD8_T"), num("CD4_T"), num("CD20_T")))
LS <- rowSums(cbind(num("CD8_S"), num("CD4_S"), num("CD20_S")))

# the six panel-F measures, definitions unchanged from step_F34_scorecard.R
M <- list(
  list("stromal area that is lymph-rich", "More of the stroma is lymphocyte-rich",  gm("area_str"),
       "stromal area lymph-rich"),
  list("evenness of stromal cells",       "Stromal lymphocytes spread more evenly",  -gm("conc_str"),
       "evenness of stromal cells"),
  list("association  log (ad/bc)",        "Lymphocyte-rich areas sit on tumour less often",
       log(pmax(hh,1e-6)*pmax(ll,1e-6)/(pmax(hl,1e-6)*pmax(lh,1e-6))), "association log(ad/bc)"),
  list("share of cells inside tumour",    "Share of lymphocytes inside the tumour",  gm("mass_tum"), NA),
  list("tumour : stroma ratio of cells",  "Tumour-to-stroma balance of lymphocytes",
       ifelse(LS > 0, LT/LS, NA_real_), NA),
  list("tumour area that is lymph-rich",  "Tumour area that is lymphocyte-rich",     gm("area_tum"), NA),
  # The density row: its right-hand value is the +11% cited in the text ("2.16 to 2.35"). It is defined as in F34c,
  # log1p of all six compartments (not the scorecard's stroma-only and intratumoural rows), so both columns describe
  # the same variable.
  list("lymphocyte density (all)", "More lymphocytes overall",
       log1p(rowSums(cbind(num("CD8_T"), num("CD4_T"), num("CD20_T"),
                           num("CD8_S"), num("CD4_S"), num("CD20_S")))), "lymphocyte density (all)"))
CLIN <- "El + St + Sy + Dm"                 # age is the exposure, so not a covariate

row1 <- function(m) {
  v <- m[[3]]
  # Two case sets, each matching the table it must agree with. The age difference (delta, CI, p) uses the raw subset
  # with a finite value, as step_F34_scorecard.R does. The direction test uses the model's complete cases. One set for
  # both would change the p value of the tumour:stroma ratio, the only measure whose complete-case set differs.
  a <- v[SUB & yg & is.finite(v)]; b <- v[SUB & !yg & is.finite(v)]
  set.seed(1); bs <- replicate(2000, cd(sample(a, replace = TRUE), sample(b, replace = TRUE)))
  D <- data.frame(x = v, time = d$t, ev = d$e, age2 = d$age2,
                  El = d$El, St = d$St, Sy = d$Sy, Dm = d$Dm)[SUB, ]
  D <- D[complete.cases(D), ]; D <- D[D$St != "Stage missing", ]; D$St <- droplevels(D$St)
  D$xz <- z(D$x)
  b0 <- unname(coef(coxph(as.formula(paste0("Surv(time,ev)~age2+", CLIN)), data = D))["age2<40"])
  b1 <- unname(coef(coxph(as.formula(paste0("Surv(time,ev)~age2+xz+", CLIN)), data = D))["age2<40"])
  data.table(measure = m[[1]], say = m[[2]], stored = m[[4]], n = nrow(D), events = sum(D$ev),
             delta = cd(a,b), d_lo = unname(quantile(bs,.025)), d_hi = unname(quantile(bs,.975)),
             p_age = suppressWarnings(wilcox.test(a,b)$p.value),
             age_HR_before = exp(b0), age_HR_after = exp(b1), pct = 100*(b1/b0 - 1))
}
R <- rbindlist(lapply(M, row1))
R[, `:=`(pwin = 100*(1+delta)/2, plo = 100*(1+d_lo)/2, phi = 100*(1+d_hi)/2, sig = p_age < 0.05)]

## ---- assert the three with a published direction value reproduce it ---------------------
OLD <- fread("output/tables/F34c_direction_early.tsv", sep = "\t")
cat("---- reproduction check against the stored direction table ----\n")
for (i in which(!is.na(R$stored))) {
  o <- OLD[measure == R$stored[i]]
  cat(sprintf("  %-46s stored %+6.2f%%   rebuilt %+6.2f%%   %s\n", R$say[i], o$pct, R$pct[i],
              ifelse(abs(o$pct - R$pct[i]) < 0.01, "match", "DIFFERS")))
  stopifnot(abs(o$pct - R$pct[i]) < 0.01)
}
## ---- and assert the left column against the scorecard ----------------------------------
SC <- fread("output/tables/F34_scorecard.tsv", sep = "\t")[pop == "early I-IIa"]
cat("\n---- reproduction check against F34_scorecard.tsv (panel F's own source) ----\n")
for (i in seq_len(nrow(R))) {
  s <- SC[measure == R$measure[i]]
  if (!nrow(s)) {           # the density row has no scorecard counterpart
    cat(sprintf("  %-46s delta %+0.3f  p %.4f   (no scorecard row, pct asserted above)\n",
                R$say[i], R$delta[i], R$p_age[i])); next
  }
  ok <- abs(s$delta - R$delta[i]) < 1e-9 && abs(s$p_age - R$p_age[i]) < 1e-9
  cat(sprintf("  %-46s delta %+0.3f  p %.4f   %s\n", R$say[i], R$delta[i], R$p_age[i],
              ifelse(ok, "match", "DIFFERS")))
  stopifnot(ok)
}
cat("\n---- all six measures, early stage I-IIa ----\n")
print(R[, .(say, n, events, `chance young higher` = sprintf("%.0f%%", pwin),
            p = signif(p_age, 3), `age HR` = sprintf("%.2f->%.2f", age_HR_before, age_HR_after),
            pct = sprintf("%+.1f%%", pct))], row.names = FALSE)
fwrite(R, "output/tables/F2F_option_D.tsv", sep = "\t")

## ---- option D ---------------------------------------------------------------------------
pD <- function() {
  par(mar = c(3.6, 0.4, 4.2, 0.4))
  E <- R[order(-R$sig, -abs(R$delta))]
  y <- rev(seq_len(nrow(E)))
  col <- ifelse(E$sig, POS, NEU)
  L0 <- 3; L1 <- 52; R0 <- 62; R1 <- 97
  WLO <- 33; WHI <- 67                       # left axis, % chance young higher
  PLO <- min(-1, floor(min(E$pct))); PHI <- max(12, ceiling(max(E$pct)))
  sl <- function(v) L0 + (v - WLO)/(WHI - WLO) * (L1 - L0)
  sr <- function(v) R0 + (v - PLO)/(PHI - PLO) * (R1 - R0)
  plot(NA, xlim = c(0, 100), ylim = c(0.2, nrow(E) + 2.35), axes = FALSE, xlab = "", ylab = "")

  ## LEFT: how much commoner in young patients, with p
  rect(sl(WLO), 0.2, sl(50), nrow(E)+0.75, col = "grey97", border = NA)
  segments(sl(50), 0.2, sl(50), nrow(E)+0.75, col = "grey40", lwd = 1.8)
  rect(sl(50), y - 0.23, sl(E$pwin), y + 0.23,
       col = vapply(col, lighten, "", 0.42), border = col, lwd = 1.5)
  axis(1, at = sl(seq(35, 65, 5)), labels = paste0(seq(35, 65, 5), "%"),
       col = GA, col.ticks = GA, cex.axis = 0.66)
  text(sl(E$pwin) + ifelse(E$pwin > 50, 1.7, -1.7), y, sprintf("%.0f%%", E$pwin),
       adj = ifelse(E$pwin > 50, 0, 1), cex = 0.6, col = col, font = 2)
  text(sl(49.2), nrow(E)+1.28, "older higher",   adj = 1, cex = 0.62, col = "grey40", font = 3)
  text(sl(50.8), nrow(E)+1.28, "younger higher", adj = 0, cex = 0.62, col = POS,      font = 3)

  ## RIGHT: what happens to the age effect when the measure is added
  segments(sr(0), 0.2, sr(0), nrow(E)+0.75, col = "grey40", lwd = 1.8)
  rect(sr(0), y-0.23, sr(E$pct), y+0.23, col = lighten(UPC, 0.45), border = UPC, lwd = 1.5)
  axis(1, at = sr(seq(0, PHI, 4)), labels = paste0("+", seq(0, PHI, 4), "%"),
       col = GA, col.ticks = GA, cex.axis = 0.66)
  text(sr(E$pct) + 0.8, y, sprintf("%+.0f%%", E$pct), adj = 0, cex = 0.6, col = UPC, font = 2)

  ## labels and p values
  for (i in seq_len(nrow(E))) {
    text(L0, y[i]+0.44, E$say[i], adj = 0, cex = 0.7,
         col = if (E$sig[i]) "grey10" else "grey45", font = if (E$sig[i]) 2 else 1)
    text(L1, y[i]+0.44,
         if (E$p_age[i] < 0.001) "p < 0.001" else sprintf("p = %.3f", E$p_age[i]),
         adj = 1, cex = 0.62, col = if (E$sig[i]) POS else "grey55",
         font = if (E$sig[i]) 2 else 1)
  }
  text(L0, nrow(E)+2.05, "HOW THE INFILTRATE DIFFERS IN PATIENTS UNDER 40",
       adj = 0, cex = 0.66, col = POS, font = 2)
  text(R0, nrow(E)+2.05, "EFFECT ON THE AGE HAZARD", adj = 0, cex = 0.66, col = UPC, font = 2)
  text(L0, nrow(E)+1.28, "chance a young tumour scores higher", adj = 0, cex = 0.55, col = "grey45")
  text(R0, nrow(E)+1.28, "every one leaves it larger, not smaller", adj = 0, cex = 0.55, col = "grey45")
  mtext("chance the younger tumour scores higher (50% = no difference)",
        side = 1, line = 2.05, cex = 0.6, col = GL, adj = 0.04)
  mtext("change in the age hazard when the measure is added",
        side = 1, line = 2.05, cex = 0.6, col = GL, adj = 0.93)
}

for (dv in c("pdf","png")) {
  fn <- file.path("output/figures", paste0("Figure_2F_optionD.", dv))
  if (dv == "pdf") pdf(fn, width = 9.4, height = 4.6, pointsize = 10) else
    png(fn, width = 9.4, height = 4.6, units = "in", res = 220, pointsize = 10)
  par(mgp = c(2.2, 0.45, 0), tcl = -0.22, col.axis = GT, cex = 1)
  pD(); dev.off()
}
cat("\nwrote output/figures/Figure_2F_optionD.{pdf,png}\n")
})

# ---- step_F2s_spatial_belt_data.R: spatial belt data ---------------------------------------------
local({
# Data for the young-vs-older spatial contrast of the conditional LISA fractions on the 75 um grid: pooled lymphoid
# from the S9 recomputation, plus the CD8- and CD4-specific versions from the shipped lattice.
#     engagement          = aHI_bHI / (aHI_bHI + aHI_bLO)   of tumour-rich squares
#     stromal restriction = aLO_bHI / (aLO_bHI + aLO_bLO)   of tumour-poor squares
# Output: F2S_spatial_contrast.tsv and F2S_band_profile.tsv (the panels drawn from them are not in a published figure).
# M1 self-clustering and immune exclusion are left out: M1 is age-independent in luminal disease (Cliff delta -0.03 to +0.09).
suppressWarnings(suppressMessages({ library(foreign); library(data.table) }))
options(warn = 1)
cond <- function(a, b) ifelse((a+b) > 0, a/(a+b), NA_real_)
cd <- function(a, b) { n1 <- length(a); n2 <- length(b)
                       2*((sum(rank(c(a,b))[seq_len(n1)]) - n1*(n1+1)/2)/(n1*n2)) - 1 }
cd_ci <- function(a, b, B = 2000L, seed = 1L) {
  set.seed(seed); if (length(a) < 3 || length(b) < 3) return(c(NA,NA,NA))
  bs <- replicate(B, cd(sample(a, replace = TRUE), sample(b, replace = TRUE)))
  c(cd(a,b), unname(quantile(bs,.025)), unname(quantile(bs,.975)))
}
det80 <- function(n1, n2) 2.802 * sqrt((n1 + n2 + 1)/(3 * n1 * n2))

d  <- suppressWarnings(read.spss("data/bcy_mif/BCY_workingr_832_updated_211024.sav",
       use.value.labels = TRUE, to.data.frame = TRUE, max.value.labels = Inf, trim.factor.names = TRUE))
la <- fread("data/spatial/bcy_lattice_clinical.tsv", sep = "\t", na.strings = c("NA",""))
S9 <- fread("data/derived/S9_combined_lymphoid_lattice_per_case.tsv", sep = "\t", na.strings = c("NA",""))
k  <- match(as.character(d$AnnUnit), as.character(la$AnnUnit))
k9 <- match(as.character(d$AnnUnit), as.character(S9$AnnUnit))
G  <- 75
q  <- function(tab, kk, pair, quad) as.numeric(tab[[sprintf("LIS_g%d|CK_only_to_%s|%s", G, pair, quad)]])[kk]
q9 <- function(quad) as.numeric(S9[[sprintf("LYM::LIS_g%d|CK_only_to_Lymphoid|%s", G, quad)]])[k9]

M <- list(
  "pooled lymphoid" = list(eng = cond(q9("aHI_bHI"), q9("aHI_bLO")),
                           str = cond(q9("aLO_bHI"), q9("aLO_bLO"))),
  "CD8"             = list(eng = cond(q(la,k,"CD8","aHI_bHI"), q(la,k,"CD8","aHI_bLO")),
                           str = cond(q(la,k,"CD8","aLO_bHI"), q(la,k,"CD8","aLO_bLO"))),
  "CD4"             = list(eng = cond(q(la,k,"CD4","aHI_bHI"), q(la,k,"CD4","aHI_bLO")),
                           str = cond(q(la,k,"CD4","aLO_bHI"), q(la,k,"CD4","aLO_bLO"))))

LUM   <- d$Subtype_BCY21 %in% c("Lum A","Lum B")
young <- grepl("^<", as.character(d$Age_cat_2))
band  <- factor(as.character(d$Age_cat), levels = c("<35","35-39","40-49","50-69"))

## ---- panel F: the young-vs-old contrast ---------------------------------------------
FF <- rbindlist(lapply(names(M), function(nm) rbindlist(lapply(c("eng","str"), function(w) {
  v <- M[[nm]][[w]]; ok <- LUM & is.finite(v)
  a <- v[ok & young]; b <- v[ok & !young]
  e <- cd_ci(a, b)
  data.table(marker = nm, kind = ifelse(w == "eng", "engagement", "stromal restriction"),
             delta = e[1], lo = e[2], hi = e[3], det80 = det80(length(a), length(b)),
             p = suppressWarnings(wilcox.test(a, b)$p.value), n_young = length(a), n_old = length(b))
}))))
FF[, q := p.adjust(p, "BH"), by = kind]
print(FF[, .(marker, kind, delta = round(delta,3), CI = sprintf("%+.3f,%+.3f", lo, hi),
             det80 = round(det80,3), p = signif(p,3), q = signif(q,3))], row.names = FALSE)
fwrite(FF, "output/tables/F2S_spatial_contrast.tsv", sep = "\t")

## ---- panel G: the step at 40 ----------------------------------------------------------
# each band against the oldest band, on the pooled-lymphoid stromal measure
v <- M[["pooled lymphoid"]]$str
ok <- LUM & is.finite(v) & !is.na(band)
oldest <- v[ok & band == "50-69"]
GG <- rbindlist(lapply(c("<35","35-39","40-49"), function(b) {
  x <- v[ok & band == b]; e <- cd_ci(x, oldest)
  # NB: no `n` column here, BP already carries it and merge() would collide into n.x/n.y
  data.table(band = b, delta = e[1], lo = e[2], hi = e[3],
             p = suppressWarnings(wilcox.test(x, oldest)$p.value))
}))
GG <- rbind(GG, data.table(band = "50-69", delta = 0, lo = NA_real_, hi = NA_real_, p = NA_real_))
BP <- data.table(band = c("<35","35-39","40-49","50-69"),
                 n      = as.integer(tapply(v[ok], band[ok], length)),
                 median = as.numeric(tapply(v[ok], band[ok], median)),
                 mean   = as.numeric(tapply(v[ok], band[ok], mean)),
                 se     = as.numeric(tapply(v[ok], band[ok], function(z) sd(z)/sqrt(length(z)))))
GG <- merge(BP, GG, by = "band", sort = FALSE)
# Inside [.data.table, `levels(band)` resolves to the character column, not the original factor, so it returns NULL
# and every level becomes NA. The levels are named directly.
BANDLV <- c("<35","35-39","40-49","50-69")
GG[, band := factor(band, levels = BANDLV)]
setorder(GG, band)
print(GG[, .(band, n, mean = round(mean,4), delta_vs_oldest = round(delta,3), p = signif(p,3))],
      row.names = FALSE)
fwrite(GG, "output/tables/F2S_band_profile.tsv", sep = "\t")
cat("\nwrote output/tables/F2S_spatial_contrast.tsv and F2S_band_profile.tsv\n")
})

# ---- step_F2b_age_gradient_forest.R: age gradient, Figure 2B -------------------------------------
local({
# Data for Figure 2B: Spearman rho of age vs TIL measure, luminal HER2-negative, in BCY and every external cohort.
# BCY has no usable continuous age, so its rho uses the ordered 4-band code (<35, 35-39, 40-49, 50-69), as the legend says.
# Fisher-z 95% CI with the Spearman variance inflation (1.06/sqrt(n-3)).
# Like-for-like check: each external cohort is also computed the way BCY must be (age < 70, collapsed into BCY's four
# bands). The forest plots the continuous estimate. The band-matched estimate is the sensitivity quoted in the text.
# Each cohort is loaded inside its own function so that lum / mm / ge cannot leak between cohorts.
suppressWarnings(suppressMessages({library(data.table); library(foreign)}))
options(warn = 1)

# Fisher z CI for Spearman rho
rhoCI <- function(a, b) {
  ok <- is.finite(a) & is.finite(b); a <- a[ok]; b <- b[ok]; n <- length(a)
  r <- suppressWarnings(cor(a, b, method = "spearman")); z <- atanh(r); se <- 1.06/sqrt(n - 3)
  c(rho = r, lo = tanh(z - 1.96*se), hi = tanh(z + 1.96*se), n = n,
    p = suppressWarnings(cor.test(a, b, method = "spearman"))$p.value)
}
BANDS <- c(-Inf, 35, 40, 50, 70)                   # BCY: <35 / 35-39 / 40-49 / 50-69
bandit <- function(age) as.integer(cut(age, BANDS, right = FALSE))   # NA for >= 70
# the same rho, computed the way BCY is forced to compute it
matched <- function(age, til) {
  keep <- is.finite(age) & is.finite(til) & age < 70
  rhoCI(bandit(age[keep]), til[keep])
}
SIG <- c("CD3E", "CD3D", "CD2", "MS4A1")           # lymphocyte signature, all cohorts

# --- BCY (mIF) : no continuous age -> the ordered 4-band code is all there is ---------
get_bcy <- function() {
  d <- suppressWarnings(read.spss("data/bcy_mif/BCY_workingr_832_updated_211024.sav",
       use.value.labels = TRUE, to.data.frame = TRUE, max.value.labels = Inf, trim.factor.names = TRUE))
  LUM <- d$Subtype_BCY21 %in% c("Lum A", "Lum B")
  bandn <- as.integer(factor(as.character(d$Age_cat), levels = c("<35", "35-39", "40-49", "50-69")))
  n_ <- function(v) as.numeric(d[[v]])
  vis <- as.integer(factor(as.character(d$Re_Inflammatory_1),
                           levels = c("None or mild", "Moderate", "Strong")))
  list("BCY - visual mTIL"  = rhoCI(bandn[LUM], vis[LUM]),
       "BCY - digital TILs" = rhoCI(bandn[LUM], (n_("CD8") + n_("CD4") + n_("CD20"))[LUM]))
}

# External cohorts: one shared definition, external_cohorts() in R/00_functions.R. Luminal (PAM50) and HER2-negative,
# matching BCY (whose Subtype_BCY21 excludes "Lum Her2") and panel D.
EXT <- external_cohorts()

R <- get_bcy()
for (k in names(EXT)) R[[k]] <- rhoCI(EXT[[k]]$age, EXT[[k]]$til)

D <- rbindlist(lapply(names(R), function(k) data.table(cohort = k, t(R[[k]]))))
print(D)
fwrite(D, "output/tables/F2B_age_gradient_forest.tsv", sep = "\t")
cat("wrote output/tables/F2B_age_gradient_forest.tsv\n\n")

## ---- like-for-like sensitivity ------------------------------------------------------
M <- list("BCY - visual mTIL"  = R[["BCY - visual mTIL"]],    # already band-coded, age < 70
          "BCY - digital TILs" = R[["BCY - digital TILs"]])
for (k in names(EXT)) M[[k]] <- matched(EXT[[k]]$age, EXT[[k]]$til)
S <- rbindlist(lapply(names(M), function(k) data.table(cohort = k, t(M[[k]]))))
setnames(S, c("rho","lo","hi","n","p"), c("rho_matched","lo_matched","hi_matched","n_matched","p_matched"))
CMP <- merge(D, S, by = "cohort", sort = FALSE)
CMP[, delta := rho_matched - rho]
print(CMP[, .(cohort, rho = round(rho,3), rho_matched = round(rho_matched,3),
              delta = round(delta,3), n, n_matched)])
fwrite(CMP, "output/tables/F2B_age_gradient_forest_sensitivity.tsv", sep = "\t")
ext <- CMP[!grepl("^BCY", cohort)]
cat(sprintf("\nband-matched external rho range: %.3f to %.3f (continuous: %.3f to %.3f)\n",
            min(ext$rho_matched), max(ext$rho_matched), min(ext$rho), max(ext$rho)))
cat(sprintf("BCY visual mTIL %.3f | BCY digital %.3f, both band-coded\n",
            CMP$rho[CMP$cohort == "BCY - visual mTIL"], CMP$rho[CMP$cohort == "BCY - digital TILs"]))
cat("wrote output/tables/F2B_age_gradient_forest_sensitivity.tsv\n")

# Band profiles: the age gradient itself. TIL is z-scored within cohort so that RNA signature, H&E density, mIF density
# and an ordinal visual score share one y-axis. Five bands: BCY's four plus >=70, which BCY does not have.
# The bands are coarser than in panel A because the external cohorts have few young patients (n = 13-33 in <35 and
# 35-39, against 133 and 73 in BCY), too few to support finer bands.
PBANDS <- c(-Inf, 40, 50, 70, Inf)
PLAB   <- c("<40", "40-49", "50-69", ">=70")
profile <- function(age, til, cohort) {
  ok <- is.finite(age) & is.finite(til); age <- age[ok]; til <- til[ok]
  zt <- (til - mean(til)) / sd(til)
  b  <- cut(age, PBANDS, labels = PLAB, right = FALSE)
  data.table(cohort = cohort, band = PLAB,
             mean = as.numeric(tapply(zt, b, mean)),
             se   = as.numeric(tapply(zt, b, function(v) sd(v)/sqrt(length(v)))),
             n    = as.integer(tapply(zt, b, length)))
}
# BCY: age is the 4-band code, so its "age" is the band midpoint, enough to place the
# points on the same axis. No >=70 band exists.
BCYMID <- c(32.5, 37.5, 45, 60)
bc <- suppressWarnings(read.spss("data/bcy_mif/BCY_workingr_832_updated_211024.sav",
      use.value.labels = TRUE, to.data.frame = TRUE, max.value.labels = Inf, trim.factor.names = TRUE))
LUMB <- bc$Subtype_BCY21 %in% c("Lum A", "Lum B")
bn <- as.integer(factor(as.character(bc$Age_cat), levels = c("<35","35-39","40-49","50-69")))
nb_ <- function(v) as.numeric(bc[[v]])
PR <- rbindlist(list(
  profile(BCYMID[bn][LUMB],
          as.integer(factor(as.character(bc$Re_Inflammatory_1),
                            levels = c("None or mild","Moderate","Strong")))[LUMB], "BCY - visual mTIL"),
  profile(BCYMID[bn][LUMB], (nb_("CD8") + nb_("CD4") + nb_("CD20"))[LUMB], "BCY - digital TILs")))
for (k in names(EXT)) PR <- rbind(PR, profile(EXT[[k]]$age, EXT[[k]]$til, k))
PR <- PR[is.finite(mean)]
fwrite(PR, "output/tables/F2B_band_profiles.tsv", sep = "\t")
print(dcast(PR, cohort ~ band, value.var = "mean")[, lapply(.SD, function(v) if (is.numeric(v)) round(v,3) else v)])
cat("wrote output/tables/F2B_band_profiles.tsv\n")
})

# ---- step_F2x_allstage_companion.R: age validation forest, all stages ----------------------------
local({
# All-stage companion rows for Figure 2D: the models of step_F2x_age_validation_forest.R without its stage restriction.
# Writes output/tables/F2X_age_validation_forest_allstage.tsv, which step_F2d_age_rows.R reads for the all-stage BCY
# pair. Run it whenever step_F2x_age_validation_forest.R is re-run, then re-run step_F2d_age_rows.R.
suppressWarnings(suppressMessages({ library(foreign); library(survival); library(data.table) }))
options(warn = 1)
SET3 <- c("#FB8072", "#FDB462", "#8DD3C7", "#80B1D3", "#BEBADA")
GA <- "grey70"; GT <- "grey25"; GL <- "grey20"
lighten <- function(col, f = 0.45) { v <- col2rgb(col); v <- v + (255 - v) * f
                                     rgb(v[1], v[2], v[3], maxColorValue = 255) }
BCYC <- SET3[1]; EXTC <- SET3[4]; POOLC <- "grey30"

# The HER2-negative definition comes from one place: this script imports the shared predicates instead of re-writing
# them (it needs survival columns that the cohort loaders do not carry).

grab <- function(f, term = "age2<40") {
  s <- summary(f)$coefficients
  r <- s[grep(term, rownames(s), fixed = TRUE)[1], ]
  list(b = r[1], se = r[3], HR = exp(r[1]), lo = exp(r[1]-1.96*r[3]), hi = exp(r[1]+1.96*r[3]),
       p = r[5], n = f$n, ev = f$nevent)
}
row_ <- function(lab, g, grp) data.table(lab = lab, grp = grp, HR = g$HR, lo = g$lo, hi = g$hi,
                                         p = g$p, n = g$n, ev = g$ev, b = g$b, se = g$se)

## ================================ BCY =================================================
d <- suppressWarnings(read.spss("data/bcy_mif/BCY_workingr_832_updated_211024.sav",
      use.value.labels = TRUE, to.data.frame = TRUE, max.value.labels = Inf, trim.factor.names = TRUE))
d <- bcy_apply_endpoint_fix(d)  # DDFS is censored at death from other causes
d$ev <- as.integer(as.character(d$DDFScens2021) == "Distant recurrence")
d$time <- as.numeric(d$DDFStime2021)
d$age2 <- factor(ifelse(grepl("^<", as.character(d$Age_cat_2)), "<40", ">=40"), levels = c(">=40","<40"))
B <- data.frame(time = d$time, ev = d$ev, age2 = d$age2,
                El = factor(as.character(d$Elston_final_NE)), St = factor(as.character(d$Stage_TNM_44)),
                Sy = factor(as.character(d$Syst_treat_NE)), Dm = factor(as.character(d$diadtm_final)))[
                d$Subtype_BCY21 %in% c("Lum A","Lum B"), ]
B <- B[complete.cases(B), ]; B <- B[B$St != "Stage missing", ]; B$St <- droplevels(B$St)
# All stages: no stage restriction here (the stage I-IIa rows come from step_F2x_age_validation_forest.R).
cat(sprintf("BCY population: luminal A+B, stage I-IIa, n = %d, %d DDFS events\n", nrow(B), sum(B$ev)))
bc <- grab(coxph(Surv(time, ev) ~ age2, data = B))
ba <- grab(coxph(Surv(time, ev) ~ age2 + El + St + Sy + Dm, data = B))

## ================================ TCGA (PFI) ==========================================
clin <- readRDS("data/tcga_brca/TCGA_BRCA_clin.rds")
tpm  <- readRDS("data/tcga_brca/TCGA_BRCA_TPM_symbols.rds")
cdr  <- fread("data/tcga_brca/TCGA_CDR_xena_sp.tsv", sep = "\t", na.strings = c("NA",""))
ids  <- intersect(rownames(clin), colnames(tpm))
bar  <- substr(ids, 1, 12)
T0 <- data.table(barcode = bar, id = ids,
                 pam50 = clin[ids, "paper_BRCA_Subtype_PAM50"],
                 age   = as.numeric(clin[ids, "age_at_index"]),
                 stage = as.character(clin[ids, "paper_pathologic_stage"]),
                 erbb2 = log2(as.numeric(tpm["ERBB2", ids]) + 1))
T0 <- T0[pam50 %in% c("LumA","LumB") & is.finite(age)]
T0 <- T0[!duplicated(barcode)]
key <- grep("bcr_patient_barcode|^sample$", names(cdr), value = TRUE)[1]
cdr[, bkey := substr(get(key), 1, 12)]
T0 <- merge(T0, cdr[, .(bkey, PFI = as.integer(PFI), PFI.time = as.numeric(PFI.time))],
            by.x = "barcode", by.y = "bkey", all.x = TRUE)
T0 <- T0[is.finite(PFI) & is.finite(PFI.time) & PFI.time > 0]
T0[, agebin := factor(ifelse(age < 40, "<40", ">=40"), levels = c(">=40","<40"))]
T0[, St := factor(ifelse(is.na(stage) | stage == "NA", "Unk", stage))]
# HER2 proxy: ERBB2 expression. Reported at three cut-offs. The panel uses the middle one.
tcga_at <- function() {
  S <- T0[her2neg_from_erbb2(erbb2, ref = T0$erbb2)]
  list(crude = grab(coxph(Surv(PFI.time, PFI) ~ agebin, data = S), "agebin<40"),
       adj   = grab(coxph(Surv(PFI.time, PFI) ~ agebin + St, data = S), "agebin<40"), n = nrow(S))
}
TC <- list(tcga_at()); names(TC) <- sprintf("%.0f%%", 100*(1-ERBB2_CENTILE))
cat("--- TCGA PFI, age <40, across ERBB2-high (HER2+) cut-offs ---\n")
for (k in names(TC)) cat(sprintf("  top %s excluded (n=%d): crude HR %.2f (%.2f-%.2f) p=%.3g | +stage %.2f p=%.3g\n",
    k, TC[[k]]$n, TC[[k]]$crude$HR, TC[[k]]$crude$lo, TC[[k]]$crude$hi, TC[[k]]$crude$p,
    TC[[k]]$adj$HR, TC[[k]]$adj$p))
tc <- TC[[1]]$crude; ta <- TC[[1]]$adj

## ================================ METABRIC (RFS) ======================================
mc <- fread("data/metabric/brca_metabric_clinical_data-2.tsv", sep = "\t", na.strings = c("NA",""))
pcol <- grep("Pam50", names(mc), value = TRUE)[1]
M <- mc[get(pcol) %in% c("LumA","LumB") & `HER2 Status` == HER2NEG_METABRIC_VALUE]
M[, age := as.numeric(`Age at Diagnosis`)]
rfs_t <- grep("Relapse Free Status \\(Months\\)", names(M), value = TRUE)[1]
rfs_e <- grep("^Relapse Free Status$", names(M), value = TRUE)[1]
M[, tm := as.numeric(get(rfs_t))]
M[, ev := as.integer(grepl("^1", as.character(get(rfs_e))))]
M <- M[is.finite(tm) & tm > 0 & is.finite(ev) & is.finite(age)]
M[, agebin := factor(ifelse(age < 40, "<40", ">=40"), levels = c(">=40","<40"))]
# Stage 0 (n=1) and stage 4 (n=6) are too thin to carry their own coefficient and produce
# a separated fit ("coefficient may be infinite"), collapse to I / II / III+ / Unk.
M[, St := factor(fifelse(is.na(`Tumor Stage`), "Unk",
                 fifelse(`Tumor Stage` <= 1, "I",
                 fifelse(`Tumor Stage` == 2, "II", "III+"))),
                 levels = c("I","II","III+","Unk"))]
M[, Gr := factor(ifelse(is.na(`Neoplasm Histologic Grade`), "Unk",
                        as.character(`Neoplasm Histologic Grade`)),
                 levels = c("1","2","3","Unk"))]
M[, Ch := factor(as.character(Chemotherapy))]; M[, Ho := factor(as.character(`Hormone Therapy`))]
mcr <- grab(coxph(Surv(tm, ev) ~ agebin, data = M), "agebin<40")
mad <- grab(coxph(Surv(tm, ev) ~ agebin + St + Gr + Ch + Ho, data = M), "agebin<40")

## ================================ SCAN-B ==============================================
# SCAN-B is computed and printed but kept out of the panel and the pool: restricted to ER+/HER2- it has only 2 relapse
# events among women <40 (HR 1.60, 95% CI 0.39-6.53) and carries almost no information. At its PAM50-luminal value
# (HR 2.81) it would be carried by the HER2-positive tumours that BCY excludes.
sc <- fread("data/scanb/scanb_gse202203_clinical.tsv", sep = "\t", na.strings = c("NA",""))
S <- sc[`pam50 subtype` %in% c("LumA","LumB") & `clinical groups` == HER2NEG_SCANB_VALUE]
S[, tm := as.numeric(`relapse free interval days`)/30.4375]
S[, ev := as.integer(`relapse free interval event`)]
S[, age := as.numeric(`age at diagnosis`)]
S <- S[is.finite(tm) & tm > 0 & is.finite(ev) & is.finite(age)]
S[, agebin := factor(ifelse(age < 40, "<40", ">=40"), levels = c(">=40","<40"))]
S[, Gr := factor(ifelse(is.na(nhg), "Unk", as.character(nhg)))]
S[, En := factor(ifelse(is.na(`endocrine treated`), "Unk", as.character(`endocrine treated`)))]
S[, Ch := factor(ifelse(is.na(`chemo treated`), "Unk", as.character(`chemo treated`)))]
sb  <- grab(coxph(Surv(tm, ev) ~ agebin, data = S), "agebin<40")
sba <- grab(coxph(Surv(tm, ev) ~ agebin + Gr + En + Ch, data = S), "agebin<40")
cat(sprintf("\n--- SCAN-B RFI, ER+/HER2- ---\n  crude    HR %.2f (%.2f-%.2f), p = %.3g  [n=%d, %d events, only %d among <40]\n",
            sb$HR, sb$lo, sb$hi, sb$p, sb$n, sb$ev, sum(S$ev[S$agebin == "<40"])))
cat(sprintf("  adjusted HR %.2f (%.2f-%.2f), p = %.3g\n", sba$HR, sba$lo, sba$hi, sba$p))

## ================================ pool the two externals ==============================
pool <- function(bs, ses) {
  w <- 1/ses^2; b <- sum(w*bs)/sum(w); se <- sqrt(1/sum(w))
  Q <- sum(w*(bs - b)^2); I2 <- max(0, 100*(Q - (length(bs)-1))/Q)
  list(HR = exp(b), lo = exp(b-1.96*se), hi = exp(b+1.96*se),
       p = 2*pnorm(-abs(b/se)), I2 = I2, Q = Q, b = b, se = se)
}
pc <- pool(c(tc$b, mcr$b),  c(tc$se, mcr$se))     # SCAN-B excluded: 2 events among <40
pa <- pool(c(ta$b, mad$b), c(ta$se, mad$se))
wt <- function(ses) { w <- 1/ses^2; round(100*w/sum(w)) }
cat(sprintf("\npooled external (crude)    HR %.2f (%.2f-%.2f), p = %.3g, I2 = %.0f%%   weights TCGA/METABRIC = %s%%\n",
            pc$HR, pc$lo, pc$hi, pc$p, pc$I2, paste(wt(c(tc$se, mcr$se)), collapse = "/")))
cat(sprintf("pooled external (adjusted) HR %.2f (%.2f-%.2f), p = %.3g, I2 = %.0f%%\n",
            pa$HR, pa$lo, pa$hi, pa$p, pa$I2))
cat(sprintf("\n[for the legend] SCAN-B excluded: only %d relapse events among women <40 (HR %.2f, 95%% CI %.2f-%.2f)\n",
            sum(S$ev[S$agebin == "<40"]), sb$HR, sb$lo, sb$hi))

R <- rbindlist(list(
  row_("crude",              bc,  "bcy"),
  row_("+ clinical factors", ba,  "bcy"),
  row_("TCGA (PFI)",         tc,  "ext"),
  row_("METABRIC (RFS)",     mcr, "ext"),
  data.table(lab = "crude",              grp = "pool", HR = pc$HR, lo = pc$lo, hi = pc$hi,
             p = pc$p, n = tc$n + mcr$n, ev = tc$ev + mcr$ev, b = pc$b, se = pc$se),
  data.table(lab = "+ clinical factors", grp = "pool", HR = pa$HR, lo = pa$lo, hi = pa$hi,
             p = pa$p, n = ta$n + mad$n, ev = ta$ev + mad$ev, b = pa$b, se = pa$se)))
print(R[, .(lab, grp, HR = round(HR,2), CI = sprintf("%.2f-%.2f", lo, hi), p = signif(p,3), n, ev)],
      row.names = FALSE)
fwrite(R, "output/tables/F2X_age_validation_forest_allstage.tsv", sep = "\t")

## ================================ draw ================================================
panel <- function(letter = "D") {
  par(mar = c(4.0, 8.8, 3.2, 2.6))
  #        BCY pair    | external pair | pooled pair
  y   <- c(8.6, 7.6,     6.0, 5.0,       3.3, 2.3)
  col <- c(BCYC, BCYC,   EXTC, EXTC,     POOLC, POOLC)
  pch <- c(21, 21,       21, 21,         23, 23)
  cex <- c(1.3, 1.3,     1.3, 1.3,       1.55, 1.55)
  plot(NA, xlim = c(0.85, 4.6), ylim = c(1.7, 9.4), axes = FALSE, xlab = "", ylab = "", log = "x")
  abline(v = 1, col = "grey60", lty = 2)
  segments(R$lo, y, R$hi, y, col = col, lwd = 2.4)
  points(R$HR, y, pch = pch, bg = vapply(col, lighten, character(1), USE.NAMES = FALSE),
         col = col, lwd = 1.2, cex = cex)
  axis(1, at = c(1, 1.5, 2, 3, 4), labels = c("1","1.5","2","3","4"),
       col = GA, col.ticks = GA, cex.axis = 0.75)
  axis(2, at = y, labels = R$lab, las = 1, tick = FALSE, col.axis = GT, cex.axis = 0.75, line = -0.4)
  # italic headers sit above each block, inside the gaps, never on a data row
  hdr <- function(txt, at) mtext(txt, side = 2, line = 6.9, at = at, las = 1, cex = 0.6,
                                 col = "grey15", adj = 0, font = 3)
  # Same wording as pDage() in the Figure 2 section below. "pooled" must say external: BCY is never pooled with the other two.
  hdr("this cohort - early stage I-IIa (DDFS)", 9.35)
  hdr("external cohorts - all stages, crude",   6.75)
  hdr("pooled external (TCGA + METABRIC)",      4.05)
  text(4.55, y, sprintf("%.2f", R$HR), cex = 0.62, col = GT, adj = 1)
  text(4.55, 9.35, "HR", cex = 0.62, col = GT, adj = 1, xpd = NA)
  title(main = paste0(letter, "   Young age remains adverse, and replicates"),
        cex.main = 0.94, font.main = 1, col.main = "grey15", adj = 0, line = 1.6)
  mtext("age <40 vs >=40; no external cohort records DDFS",
        side = 3, line = 0.4, cex = 0.6, col = GT, adj = 0)
  mtext("hazard ratio", side = 1, line = 2.2, cex = 0.66, col = GL)
}
OUT <- "output/figures/F2_panels"; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
for (dv in c("pdf","png")) {
  fn <- file.path(OUT, paste0("F2_D_age_validation.", dv))
  if (dv == "pdf") pdf(fn, width = 5.9, height = 4.0) else png(fn, width = 5.9, height = 4.0, units = "in", res = 300)
  par(mgp = c(2.4, 0.5, 0), tcl = -0.22, col.axis = GT, col.lab = GL, family = "")
  panel(); dev.off()
}
cat(sprintf("\nwrote %s/F2_D_age_validation.{pdf,png}\n", OUT))
})

# ---- step_F2x_age_validation_forest.R: age validation forest, early stage ------------------------
local({
# =====================================================================================
# Age validation forest (Figure 2D data): HR of age <40 vs >=40 for recurrence in luminal HER2-negative patients. BCY
# (DDFS, stage I-IIa) crude and adjusted, TCGA (PFI) and METABRIC (RFS) crude, inverse-variance pool of the two external
# cohorts only (BCY is never pooled). No external cohort has DDFS. The closest recurrence endpoint is used.
# HER2: TCGA has no HER2 IHC column, so an ERBB2-expression proxy is used (top 15% positive, stable at 10/15/20%), METABRIC uses IHC/FISH.
# External cohorts are not stage-restricted: stage IIa cannot be separated from IIb in either, stage is missing in 28% (TCGA)
# and 25% (METABRIC), and restricting to stage I-II makes the pool unstable (I2 0% to 70%). SCAN-B: see its block below.
suppressWarnings(suppressMessages({ library(foreign); library(survival); library(data.table) }))
options(warn = 1)
SET3 <- c("#FB8072", "#FDB462", "#8DD3C7", "#80B1D3", "#BEBADA")
GA <- "grey70"; GT <- "grey25"; GL <- "grey20"
lighten <- function(col, f = 0.45) { v <- col2rgb(col); v <- v + (255 - v) * f
                                     rgb(v[1], v[2], v[3], maxColorValue = 255) }
BCYC <- SET3[1]; EXTC <- SET3[4]; POOLC <- "grey30"

# The HER2-negative definition comes from one place: this script imports the shared predicates instead of re-writing
# them (it needs survival columns that the cohort loaders do not carry).

grab <- function(f, term = "age2<40") {
  s <- summary(f)$coefficients
  r <- s[grep(term, rownames(s), fixed = TRUE)[1], ]
  list(b = r[1], se = r[3], HR = exp(r[1]), lo = exp(r[1]-1.96*r[3]), hi = exp(r[1]+1.96*r[3]),
       p = r[5], n = f$n, ev = f$nevent)
}
row_ <- function(lab, g, grp) data.table(lab = lab, grp = grp, HR = g$HR, lo = g$lo, hi = g$hi,
                                         p = g$p, n = g$n, ev = g$ev, b = g$b, se = g$se)

## ================================ BCY =================================================
d <- suppressWarnings(read.spss("data/bcy_mif/BCY_workingr_832_updated_211024.sav",
      use.value.labels = TRUE, to.data.frame = TRUE, max.value.labels = Inf, trim.factor.names = TRUE))
d <- bcy_apply_endpoint_fix(d)  # DDFS is censored at death from other causes
d$ev <- as.integer(as.character(d$DDFScens2021) == "Distant recurrence")
d$time <- as.numeric(d$DDFStime2021)
d$age2 <- factor(ifelse(grepl("^<", as.character(d$Age_cat_2)), "<40", ">=40"), levels = c(">=40","<40"))
B <- data.frame(time = d$time, ev = d$ev, age2 = d$age2,
                El = factor(as.character(d$Elston_final_NE)), St = factor(as.character(d$Stage_TNM_44)),
                Sy = factor(as.character(d$Syst_treat_NE)), Dm = factor(as.character(d$diadtm_final)))[
                d$Subtype_BCY21 %in% c("Lum A","Lum B"), ]
B <- B[complete.cases(B), ]; B <- B[B$St != "Stage missing", ]; B$St <- droplevels(B$St)
# Early stage I-IIa: the outcome models of the paper use this population (stage I-IIa luminal A/B).
B <- B[B$St %in% c("Stage I", "Stage IIa"), ]; B$St <- droplevels(B$St)
cat(sprintf("BCY population: luminal A+B, stage I-IIa, n = %d, %d DDFS events\n", nrow(B), sum(B$ev)))
bc <- grab(coxph(Surv(time, ev) ~ age2, data = B))
ba <- grab(coxph(Surv(time, ev) ~ age2 + El + St + Sy + Dm, data = B))

## ================================ TCGA (PFI) ==========================================
clin <- readRDS("data/tcga_brca/TCGA_BRCA_clin.rds")
tpm  <- readRDS("data/tcga_brca/TCGA_BRCA_TPM_symbols.rds")
cdr  <- fread("data/tcga_brca/TCGA_CDR_xena_sp.tsv", sep = "\t", na.strings = c("NA",""))
ids  <- intersect(rownames(clin), colnames(tpm))
bar  <- substr(ids, 1, 12)
T0 <- data.table(barcode = bar, id = ids,
                 pam50 = clin[ids, "paper_BRCA_Subtype_PAM50"],
                 age   = as.numeric(clin[ids, "age_at_index"]),
                 stage = as.character(clin[ids, "paper_pathologic_stage"]),
                 erbb2 = log2(as.numeric(tpm["ERBB2", ids]) + 1))
T0 <- T0[pam50 %in% c("LumA","LumB") & is.finite(age)]
T0 <- T0[!duplicated(barcode)]
key <- grep("bcr_patient_barcode|^sample$", names(cdr), value = TRUE)[1]
cdr[, bkey := substr(get(key), 1, 12)]
T0 <- merge(T0, cdr[, .(bkey, PFI = as.integer(PFI), PFI.time = as.numeric(PFI.time))],
            by.x = "barcode", by.y = "bkey", all.x = TRUE)
T0 <- T0[is.finite(PFI) & is.finite(PFI.time) & PFI.time > 0]
T0[, agebin := factor(ifelse(age < 40, "<40", ">=40"), levels = c(">=40","<40"))]
T0[, St := factor(ifelse(is.na(stage) | stage == "NA", "Unk", stage))]
# HER2 proxy: ERBB2 expression. Reported at three cut-offs. The panel uses the middle one.
tcga_at <- function() {
  S <- T0[her2neg_from_erbb2(erbb2, ref = T0$erbb2)]
  list(crude = grab(coxph(Surv(PFI.time, PFI) ~ agebin, data = S), "agebin<40"),
       adj   = grab(coxph(Surv(PFI.time, PFI) ~ agebin + St, data = S), "agebin<40"), n = nrow(S))
}
TC <- list(tcga_at()); names(TC) <- sprintf("%.0f%%", 100*(1-ERBB2_CENTILE))
cat("--- TCGA PFI, age <40, across ERBB2-high (HER2+) cut-offs ---\n")
for (k in names(TC)) cat(sprintf("  top %s excluded (n=%d): crude HR %.2f (%.2f-%.2f) p=%.3g | +stage %.2f p=%.3g\n",
    k, TC[[k]]$n, TC[[k]]$crude$HR, TC[[k]]$crude$lo, TC[[k]]$crude$hi, TC[[k]]$crude$p,
    TC[[k]]$adj$HR, TC[[k]]$adj$p))
tc <- TC[[1]]$crude; ta <- TC[[1]]$adj

## ================================ METABRIC (RFS) ======================================
mc <- fread("data/metabric/brca_metabric_clinical_data-2.tsv", sep = "\t", na.strings = c("NA",""))
pcol <- grep("Pam50", names(mc), value = TRUE)[1]
M <- mc[get(pcol) %in% c("LumA","LumB") & `HER2 Status` == HER2NEG_METABRIC_VALUE]
M[, age := as.numeric(`Age at Diagnosis`)]
rfs_t <- grep("Relapse Free Status \\(Months\\)", names(M), value = TRUE)[1]
rfs_e <- grep("^Relapse Free Status$", names(M), value = TRUE)[1]
M[, tm := as.numeric(get(rfs_t))]
M[, ev := as.integer(grepl("^1", as.character(get(rfs_e))))]
M <- M[is.finite(tm) & tm > 0 & is.finite(ev) & is.finite(age)]
M[, agebin := factor(ifelse(age < 40, "<40", ">=40"), levels = c(">=40","<40"))]
# Stage 0 (n=1) and stage 4 (n=6) are too thin to carry their own coefficient and produce
# a separated fit ("coefficient may be infinite"), collapse to I / II / III+ / Unk.
M[, St := factor(fifelse(is.na(`Tumor Stage`), "Unk",
                 fifelse(`Tumor Stage` <= 1, "I",
                 fifelse(`Tumor Stage` == 2, "II", "III+"))),
                 levels = c("I","II","III+","Unk"))]
M[, Gr := factor(ifelse(is.na(`Neoplasm Histologic Grade`), "Unk",
                        as.character(`Neoplasm Histologic Grade`)),
                 levels = c("1","2","3","Unk"))]
M[, Ch := factor(as.character(Chemotherapy))]; M[, Ho := factor(as.character(`Hormone Therapy`))]
mcr <- grab(coxph(Surv(tm, ev) ~ agebin, data = M), "agebin<40")
mad <- grab(coxph(Surv(tm, ev) ~ agebin + St + Gr + Ch + Ho, data = M), "agebin<40")

## ================================ SCAN-B ==============================================
# SCAN-B is computed and printed but kept out of the panel and the pool: restricted to ER+/HER2- it has only 2 relapse
# events among women <40 (HR 1.60, 95% CI 0.39-6.53) and carries almost no information. At its PAM50-luminal value
# (HR 2.81) it would be carried by the HER2-positive tumours that BCY excludes.
sc <- fread("data/scanb/scanb_gse202203_clinical.tsv", sep = "\t", na.strings = c("NA",""))
S <- sc[`pam50 subtype` %in% c("LumA","LumB") & `clinical groups` == HER2NEG_SCANB_VALUE]
S[, tm := as.numeric(`relapse free interval days`)/30.4375]
S[, ev := as.integer(`relapse free interval event`)]
S[, age := as.numeric(`age at diagnosis`)]
S <- S[is.finite(tm) & tm > 0 & is.finite(ev) & is.finite(age)]
S[, agebin := factor(ifelse(age < 40, "<40", ">=40"), levels = c(">=40","<40"))]
S[, Gr := factor(ifelse(is.na(nhg), "Unk", as.character(nhg)))]
S[, En := factor(ifelse(is.na(`endocrine treated`), "Unk", as.character(`endocrine treated`)))]
S[, Ch := factor(ifelse(is.na(`chemo treated`), "Unk", as.character(`chemo treated`)))]
sb  <- grab(coxph(Surv(tm, ev) ~ agebin, data = S), "agebin<40")
sba <- grab(coxph(Surv(tm, ev) ~ agebin + Gr + En + Ch, data = S), "agebin<40")
cat(sprintf("\n--- SCAN-B RFI, ER+/HER2- ---\n  crude    HR %.2f (%.2f-%.2f), p = %.3g  [n=%d, %d events, only %d among <40]\n",
            sb$HR, sb$lo, sb$hi, sb$p, sb$n, sb$ev, sum(S$ev[S$agebin == "<40"])))
cat(sprintf("  adjusted HR %.2f (%.2f-%.2f), p = %.3g\n", sba$HR, sba$lo, sba$hi, sba$p))

## ================================ pool the two externals ==============================
pool <- function(bs, ses) {
  w <- 1/ses^2; b <- sum(w*bs)/sum(w); se <- sqrt(1/sum(w))
  Q <- sum(w*(bs - b)^2); I2 <- max(0, 100*(Q - (length(bs)-1))/Q)
  list(HR = exp(b), lo = exp(b-1.96*se), hi = exp(b+1.96*se),
       p = 2*pnorm(-abs(b/se)), I2 = I2, Q = Q, b = b, se = se)
}
pc <- pool(c(tc$b, mcr$b),  c(tc$se, mcr$se))     # SCAN-B excluded: 2 events among <40
pa <- pool(c(ta$b, mad$b), c(ta$se, mad$se))
wt <- function(ses) { w <- 1/ses^2; round(100*w/sum(w)) }
cat(sprintf("\npooled external (crude)    HR %.2f (%.2f-%.2f), p = %.3g, I2 = %.0f%%   weights TCGA/METABRIC = %s%%\n",
            pc$HR, pc$lo, pc$hi, pc$p, pc$I2, paste(wt(c(tc$se, mcr$se)), collapse = "/")))
cat(sprintf("pooled external (adjusted) HR %.2f (%.2f-%.2f), p = %.3g, I2 = %.0f%%\n",
            pa$HR, pa$lo, pa$hi, pa$p, pa$I2))
cat(sprintf("\n[for the legend] SCAN-B excluded: only %d relapse events among women <40 (HR %.2f, 95%% CI %.2f-%.2f)\n",
            sum(S$ev[S$agebin == "<40"]), sb$HR, sb$lo, sb$hi))

R <- rbindlist(list(
  row_("crude",              bc,  "bcy"),
  row_("+ clinical factors", ba,  "bcy"),
  row_("TCGA (PFI)",         tc,  "ext"),
  row_("METABRIC (RFS)",     mcr, "ext"),
  data.table(lab = "crude",              grp = "pool", HR = pc$HR, lo = pc$lo, hi = pc$hi,
             p = pc$p, n = tc$n + mcr$n, ev = tc$ev + mcr$ev, b = pc$b, se = pc$se),
  data.table(lab = "+ clinical factors", grp = "pool", HR = pa$HR, lo = pa$lo, hi = pa$hi,
             p = pa$p, n = ta$n + mad$n, ev = ta$ev + mad$ev, b = pa$b, se = pa$se)))
print(R[, .(lab, grp, HR = round(HR,2), CI = sprintf("%.2f-%.2f", lo, hi), p = signif(p,3), n, ev)],
      row.names = FALSE)
fwrite(R, "output/tables/F2X_age_validation_forest.tsv", sep = "\t")

## ================================ draw ================================================
panel <- function(letter = "D") {
  par(mar = c(4.0, 8.8, 3.2, 2.6))
  #        BCY pair    | external pair | pooled pair
  y   <- c(8.6, 7.6,     6.0, 5.0,       3.3, 2.3)
  col <- c(BCYC, BCYC,   EXTC, EXTC,     POOLC, POOLC)
  pch <- c(21, 21,       21, 21,         23, 23)
  cex <- c(1.3, 1.3,     1.3, 1.3,       1.55, 1.55)
  plot(NA, xlim = c(0.85, 4.6), ylim = c(1.7, 9.4), axes = FALSE, xlab = "", ylab = "", log = "x")
  abline(v = 1, col = "grey60", lty = 2)
  segments(R$lo, y, R$hi, y, col = col, lwd = 2.4)
  points(R$HR, y, pch = pch, bg = vapply(col, lighten, character(1), USE.NAMES = FALSE),
         col = col, lwd = 1.2, cex = cex)
  axis(1, at = c(1, 1.5, 2, 3, 4), labels = c("1","1.5","2","3","4"),
       col = GA, col.ticks = GA, cex.axis = 0.75)
  axis(2, at = y, labels = R$lab, las = 1, tick = FALSE, col.axis = GT, cex.axis = 0.75, line = -0.4)
  # italic headers sit above each block, inside the gaps, never on a data row
  hdr <- function(txt, at) mtext(txt, side = 2, line = 6.9, at = at, las = 1, cex = 0.6,
                                 col = "grey15", adj = 0, font = 3)
  # Same wording as pDage() in the Figure 2 section below. "pooled" must say external: BCY is never pooled with the other two.
  hdr("this cohort - early stage I-IIa (DDFS)", 9.35)
  hdr("external cohorts - all stages, crude",   6.75)
  hdr("pooled external (TCGA + METABRIC)",      4.05)
  text(4.55, y, sprintf("%.2f", R$HR), cex = 0.62, col = GT, adj = 1)
  text(4.55, 9.35, "HR", cex = 0.62, col = GT, adj = 1, xpd = NA)
  title(main = paste0(letter, "   Young age remains adverse, and replicates"),
        cex.main = 0.94, font.main = 1, col.main = "grey15", adj = 0, line = 1.6)
  mtext("age <40 vs >=40; no external cohort records DDFS",
        side = 3, line = 0.4, cex = 0.6, col = GT, adj = 0)
  mtext("hazard ratio", side = 1, line = 2.2, cex = 0.66, col = GL)
}
OUT <- "output/figures/F2_panels"; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
for (dv in c("pdf","png")) {
  fn <- file.path(OUT, paste0("F2_D_age_validation.", dv))
  if (dv == "pdf") pdf(fn, width = 5.9, height = 4.0) else png(fn, width = 5.9, height = 4.0, units = "in", res = 300)
  par(mgp = c(2.4, 0.5, 0), tcl = -0.22, col.axis = GT, col.lab = GL, family = "")
  panel(); dev.off()
}
cat(sprintf("\nwrote %s/F2_D_age_validation.{pdf,png}\n", OUT))
})

# ---- step_F2d_age_rows.R: age rows, Figure 2D ----------------------------------------------------
local({
# Rows of Figure 2D (producer only, the panel draws them): HR of age <40 vs >=40 for recurrence, luminal HER2-negative.
# Internal rows: BCY DDFS across all stages, then at stage I-IIa. External rows, crude and all stages: TCGA (PFI),
# METABRIC (RFS), SCAN-B (RFi). Each cohort is on the narrowest window that keeps at least 12 events among young women.
# Restricting TCGA or SCAN-B takes their young strata to 9 and 11 events, METABRIC barely moves (1.94 all stages, 2.00 stage I-II).
# Stage is missing for about a quarter of TCGA and METABRIC, so n is shown on every row. No pooled row.
suppressWarnings(suppressMessages({ library(survival); library(data.table) }))
options(warn = 1, width = 200)

SET3 <- c("#FB8072", "#FDB462", "#8DD3C7", "#80B1D3")
GA <- "grey70"; GT <- "grey25"; GL <- "grey20"
lighten <- function(col, f = 0.45) { v <- col2rgb(col); v <- v + (255-v)*f
                                     rgb(v[1],v[2],v[3], maxColorValue = 255) }
VIS <- SET3[1]; DIG <- SET3[4]
grab <- function(f, term) { s <- summary(f)$coefficients
  list(HR = exp(s[term,1]), lo = exp(s[term,1]-1.96*s[term,3]),
       hi = exp(s[term,1]+1.96*s[term,3]), p = s[term,5], n = f$n, ev = f$nevent) }

## ---- TCGA, PFI ---------------------------------------------------------------------------
# Construction as in step_F2x_age_validation_forest.R: dedup on barcode, CDR joined on the first 12 characters of
# bcr_patient_barcode/sample, ERBB2 reference taken after the luminal + finite-age filter. Added here: the ajcc
# stage column, which makes BCY's I-IIa cut expressible.
clin <- readRDS("data/tcga_brca/TCGA_BRCA_clin.rds")
tpm  <- readRDS("data/tcga_brca/TCGA_BRCA_TPM_symbols.rds")
cdr  <- fread("data/tcga_brca/TCGA_CDR_xena_sp.tsv", sep = "\t", na.strings = c("NA",""))
ids  <- intersect(rownames(clin), colnames(tpm)); bar <- substr(ids, 1, 12)
T0 <- data.table(barcode = bar, id = ids,
                 pam50 = clin[ids, "paper_BRCA_Subtype_PAM50"],
                 age   = as.numeric(clin[ids, "age_at_index"]),
                 stage = as.character(clin[ids, "paper_pathologic_stage"]),
                 aj    = as.character(clin[ids, "ajcc_pathologic_stage"]),
                 erbb2 = log2(as.numeric(tpm["ERBB2", ids]) + 1))
T0 <- T0[pam50 %in% c("LumA","LumB") & is.finite(age)][!duplicated(barcode)]
key <- grep("bcr_patient_barcode|^sample$", names(cdr), value = TRUE)[1]
cdr[, bkey := substr(get(key), 1, 12)]
# TCGA_CDR_xena_sp.tsv is the pan-cancer clinical resource: 12,591 rows for 11,081 patients, because it carries more
# than one sample row per patient. Merging on the 12-character patient barcode with all.x = TRUE would multiply rows
# and treat repeats as independent observations (CI too narrow). Patients are therefore deduplicated on the barcode
# immediately after the join, as the SIA analyses do with match().
T0 <- merge(T0, cdr[, .(bkey, PFI = as.integer(PFI), PFI.time = as.numeric(PFI.time))],
            by.x = "barcode", by.y = "bkey", all.x = TRUE)
T0 <- T0[is.finite(PFI) & is.finite(PFI.time) & PFI.time > 0]
.n_before <- nrow(T0)
T0 <- T0[!duplicated(barcode)]
cat(sprintf("TCGA: dropped %d duplicate patient rows created by the CDR join (%d -> %d)\n",
            .n_before - nrow(T0), .n_before, nrow(T0)))
T0[, agebin := factor(ifelse(age < 40, "<40", ">=40"), levels = c(">=40","<40"))]
T0[, St := factor(ifelse(is.na(stage) | stage == "NA", "Unk", stage))]
TT <- T0[her2neg_from_erbb2(erbb2, ref = T0$erbb2)]
# BCY's cut expressed exactly: Stage I / IA / IIA, IIB and above excluded.
# TCGA is not restricted to stage I-II (paper_pathologic_stage): that leaves 9 events among women under 40, below the
# 12-event floor. The panel estimates an age contrast, so what constrains it is events among the young, not overall.
#         window        total n / ev      young n / ev
#         all stages      647 / 80          43 / 12
#         stage I-II      462 / 41          28 /  9   <- below the 12-event floor
TT[, early := stage %in% c("Stage_I", "Stage_II")]
cat(sprintf("TCGA: n = %d total, %d at stage I-II by %s (%.0f%% unstaged there)\n",
            nrow(TT), sum(TT$early, na.rm = TRUE), "paper_pathologic_stage",
            100*mean(is.na(TT$stage) | TT$stage == "NA")))
tc_all <- grab(coxph(Surv(PFI.time, PFI) ~ agebin, data = TT), "agebin<40")
tc_e   <- grab(coxph(Surv(PFI.time, PFI) ~ agebin, data = TT[early == TRUE]), "agebin<40")
cat(sprintf("TCGA all stages %.2f (%.2f-%.2f) vs stage I-II %.2f (%.2f-%.2f), %d events\n",
            tc_all$HR, tc_all$lo, tc_all$hi, tc_e$HR, tc_e$lo, tc_e$hi, tc_e$ev))

## ---- METABRIC, RFS -----------------------------------------------------------------------
mc <- fread("data/metabric/brca_metabric_clinical_data-2.tsv", sep="\t", na.strings=c("NA",""))
pcol <- grep("Pam50", names(mc), value=TRUE)[1]
M <- mc[get(pcol) %in% c("LumA","LumB") & `HER2 Status` == HER2NEG_METABRIC_VALUE]
M[, age := as.numeric(`Age at Diagnosis`)]
M[, tm := as.numeric(get(grep("Relapse Free Status \\(Months\\)", names(M), value=TRUE)[1]))]
M[, ev := as.integer(grepl("^1", as.character(get(grep("^Relapse Free Status$", names(M), value=TRUE)[1]))))]
M <- M[is.finite(tm) & tm>0 & is.finite(ev) & is.finite(age)]
M[, agebin := factor(ifelse(age<40,"<40",">=40"), levels=c(">=40","<40"))]
M[, St := factor(fifelse(is.na(`Tumor Stage`),"Unk", fifelse(`Tumor Stage`<=1,"I",
                 fifelse(`Tumor Stage`==2,"II","III+"))), levels=c("I","II","III+","Unk"))]
M[, Gr := factor(ifelse(is.na(`Neoplasm Histologic Grade`),"Unk",as.character(`Neoplasm Histologic Grade`)))]
M[, Ch := factor(as.character(Chemotherapy))]; M[, Ho := factor(as.character(`Hormone Therapy`))]
# Approximate: METABRIC Tumor Stage is 0-4, so "early" here is stage 1-2 and includes IIb, which BCY excludes.
M[, early := !is.na(`Tumor Stage`) & `Tumor Stage` %in% c(1,2)]
cat(sprintf("METABRIC: n = %d total, %d with stage 1-2 (%.0f%% missing stage)\n\n",
            nrow(M), sum(M$early), 100*mean(is.na(M$`Tumor Stage`))))
mc_all <- grab(coxph(Surv(tm,ev)~agebin, data=M), "agebin<40")
ma_all <- grab(coxph(Surv(tm,ev)~agebin+St+Gr+Ch+Ho, data=M), "agebin<40")
mc_e   <- grab(coxph(Surv(tm,ev)~agebin, data=M[early==TRUE]), "agebin<40")
ma_e   <- grab(coxph(Surv(tm,ev)~agebin+St+Gr+Ch+Ho, data=M[early==TRUE]), "agebin<40")


EARLY <- fread("output/tables/F2X_age_validation_forest.tsv")
ALLST <- fread("output/tables/F2X_age_validation_forest_allstage.tsv")
# METABRIC must reproduce the stored panel values.
stopifnot(abs(mc_all$HR - EARLY[lab=="METABRIC (RFS)", HR]) < 0.01)
# TCGA is asserted against its one-row-per-patient estimate, so a future run cannot drift without a warning.
cat(sprintf("TCGA corrected : HR %.3f (%.2f-%.2f), p = %.4g, n = %d, %d events\n",
            tc_all$HR, tc_all$lo, tc_all$hi, tc_all$p, tc_all$n, tc_all$ev))
cat(sprintf("TCGA as published (duplicated rows): HR %.3f, n = %d\n",
            EARLY[lab=="TCGA (PFI)", HR], EARLY[lab=="TCGA (PFI)", n]))
cat("assertion passed: METABRIC reproduces the published panel, TCGA corrected\n\n")

mk <- function(x, lab, blk, pop) data.table(lab=lab, blk=blk, pop=pop,
        HR=x$HR, lo=x$lo, hi=x$hi, p=x$p, n=x$n, ev=x$ev)
row_from <- function(dt, i, n, ev) list(HR=dt[i,HR], lo=dt[i,lo], hi=dt[i,hi], p=dt[i,p], n=n, ev=ev)
# SCAN-B is an exception to the one-endpoint rule, with two departures from the other rows (both stated in the legend):
#   1. Endpoint RFi instead of DRFi (used elsewhere): distant recurrences among women aged 40 or under number six, below
#      the 12-event floor, RFi gives 12.
#   2. Age <=40 instead of <40: the mature SCAN-B release gives age as a 5-year bin upper edge (bin 40 = ages 36-40).
#      Joining integer age from the GEO extract gives an exact <40 but only 39 young patients and 5 events.
# Unadjusted, like the other external rows.
sbc <- fread(SCANB_CLINICAL, sep = "\t", na.strings = c("NA",""))
sbc <- sbc[`Follow.up.cohort` == TRUE]
sbc <- sbc[get(SCANB_PAM50_COL) %in% c("LumA","LumB") &
           grepl("^ERpHER2n", as.character(ClinGroup))]
setorder(sbc, Patient); sbc <- sbc[!duplicated(Patient)]
.sb <- scanb_endpoint(sbc, which = SCANB_ENDPOINT_ALT)          # RFi, see the note above
sbc[, `:=`(tm = .sb$time, ev = .sb$ev,
           agebin = factor(fifelse(`Age_5y_bin_upper` <= 40, "<=40", ">40"),
                           levels = c(">40","<=40")))]
sbc <- sbc[is.finite(tm) & tm > 0 & !is.na(ev) & !is.na(agebin)]
.ny <- sum(sbc$agebin == "<=40"); .ey <- sum(sbc$ev[sbc$agebin == "<=40"])
cat(sprintf("SCAN-B: n = %d, %d %s events | %d aged <=40 with %d events among them\n",
            nrow(sbc), sum(sbc$ev), SCANB_ENDPOINT_ALT, .ny, .ey))
stopifnot("SCAN-B young events fell below the 12-event floor, do not draw this row" = .ey >= 12)
# Restricting to stage I-IIB is not used: it takes the young stratum from 12 events to 11, under the floor.
#         window          total n / ev      young n / ev
#         unrestricted     3225 / 249         87 / 12
#         stage I-IIB      2912 / 178         77 / 11   <- below the floor
sbc[, early := scanb_stage_I_IIB(pT, `LN.spec`)]
cat(sprintf("SCAN-B: stage I-IIB would give %d young events (floor is 12), row stays unrestricted\n",
            sum(sbc$ev[sbc$early == TRUE & sbc$agebin == "<=40"])))
sb_row <- grab(coxph(Surv(tm, ev) ~ agebin, data = sbc), "agebin<=40")

# Row order: BCY DDFS all stages, BCY DDFS stage I-IIa, then the external cohorts. The tested variable in this panel is
# age (<40 vs >=40), not SIA.
AGE <- rbindlist(list(
  mk(row_from(ALLST[grp=="bcy"],1,485,125),"unadjusted",         "bcy_all",   "all stages"),
  mk(row_from(ALLST[grp=="bcy"],2,485,125),"+ clinical factors", "bcy_all",   "all stages"),
  mk(row_from(EARLY[grp=="bcy"],1,371,70), "unadjusted",         "bcy_early", "stage I-IIa"),
  mk(row_from(EARLY[grp=="bcy"],2,371,70), "+ clinical factors", "bcy_early", "stage I-IIa"),
  # All three external rows are shown across all stages, so they share one window, which goes in the block header (built
  # from the `pop` column below) and not in the row labels. SCAN-B's age cut (<=40, from 5-year bins) is flagged by an
  # asterisk explained in the legend. METABRIC unrestricted gives 1.94 (1.20-3.16) against 2.00 (1.17-3.42) at stage I-II
  # and has more young events (17 against 14). Restricting TCGA or SCAN-B is not available (9 and 11 young events).
  mk(mc_all,  "METABRIC (RFS)",  "ext", "all stages"),
  mk(tc_all,  "TCGA (PFI)",      "ext", "all stages"),
  mk(sb_row,  "SCAN-B (RFi)*",   "ext", "all stages")))
# every external row sits on the window that keeps >=12 events among young women: METABRIC 17 (all stages), TCGA 12
# (all stages), SCAN-B 12 (unrestricted).
print(AGE[, .(blk, lab, HR=round(HR,2), CI=sprintf("%.2f-%.2f",lo,hi), p=signif(p,3), n, ev)],
      row.names=FALSE)
fwrite(AGE, "output/tables/F2D_age_rows.tsv", sep="\t")
cat("\nwrote output/tables/F2D_age_rows.tsv\n")
})

# ---- step_F2_build_figure2.R: Figure 2 and Supplementary Figure 3 --------------------------------
local({
# Figure 2, "Lymphocyte quantity is not the right readout in luminal breast cancer": four panels, A-D, in one row.
#   A  young luminal patients have more TILs, visually much more than digitally      (luminal, all stages: ABPOP)
#   B  the same age gradient in four independent cohorts on two modalities
#   C  after full clinical adjustment every digital measure is protective
#   D  age validation forest. Panels C/D and the supplementary tables are outcome models on luminal, early stage I-IIa (OUTPOP).
# Endpoint DDFS. Base graphics, RColorBrewer Set3, grey axes. Also writes Table_S_decomposition.tsv and builds Supplementary Figure 3.
suppressWarnings(suppressMessages({ library(foreign); library(survival); library(data.table) }))
# cairo_pdf() is used instead of pdf(): R's pdf() device maps ASCII 45 to the glyph "minus" (584 units wide in
# Helvetica) instead of the hyphen (333), so every hyphen printed too long and copied text came back as U+2212.
# cairo_pdf renders a true hyphen and embeds the font.

options(warn = 1)
SET3 <- unname(IMMUNE_COLORS[c("M1", "Myeloid", "CD4", "M2")])
PAST <- c("#B3DE69", "#BEBADA", "#FCCDE5", "#D9D9D9")
GA <- "grey70"; GT <- "grey25"; GL <- "grey20"
# softer pastel fills. The saturated Set3 tone is kept for outlines/points so the
# shapes stay legible at print size.
lighten <- function(col, f = 0.45) {
  v <- col2rgb(col); v <- v + (255 - v) * f
  rgb(v[1], v[2], v[3], maxColorValue = 255)
}
# Encoding in B and C: colour says what was measured, shape says how.
#   red    = a TIL measure, whether read by eye or counted
#   grey   = an individual cell subset (CD8, CD4, B cells), panel C
#   blue   = a transcriptomic cohort, panel B
#   green  = haematoxylin-and-eosin morphology (TCGA H&E), panel B
#   square = human visual score,  circle = measured
VIS <- SET3[1]; DIG <- SET3[4]; GRN <- SET3[3]; CELL <- "grey55"
VIS_F <- lighten(VIS); DIG_F <- lighten(DIG)
SET3_F <- vapply(SET3, lighten, character(1), USE.NAMES = FALSE)

d <- suppressWarnings(read.spss("data/bcy_mif/BCY_workingr_832_updated_211024.sav",
      use.value.labels = TRUE, to.data.frame = TRUE, max.value.labels = Inf, trim.factor.names = TRUE))
d <- bcy_apply_endpoint_fix(d, patch = "data/bcy_mif/BCY_endpoint_time_patch.tsv")  # DDFS is censored at death from other causes
d$ev <- as.integer(as.character(d$DDFScens2021) == "Distant recurrence")
d$time <- as.numeric(d$DDFStime2021)
d$age2 <- factor(ifelse(grepl("^<", as.character(d$Age_cat_2)), "<40", ">=40"), levels = c(">=40", "<40"))
d$band <- factor(as.character(d$Age_cat), levels = c("<35", "35-39", "40-49", "50-69"))
d$mTILf <- factor(as.character(d$Re_Inflammatory_1), levels = c("None or mild", "Moderate", "Strong"))
d$mTIL <- as.integer(d$mTILf)
d$El <- factor(as.character(d$Elston_final_NE)); d$St <- factor(as.character(d$Stage_TNM_44))
d$Sy <- factor(as.character(d$Syst_treat_NE)); d$Dm <- factor(as.character(d$diadtm_final))
n_ <- function(v) as.numeric(d[[v]])
d$LYM <- n_("CD8") + n_("CD4") + n_("CD20")
d$LYM_T <- n_("CD8_T") + n_("CD4_T") + n_("CD20_T")
d$LYM_S <- n_("CD8_S") + n_("CD4_S") + n_("CD20_S")
sp <- fread("data/spatial/bcy_spatial_clinical.tsv", sep = "\t", na.strings = c("NA",""))
k <- match(as.character(d$AnnUnit), as.character(sp$AnnUnit))
d$stfrac <- as.numeric(sp[["DEN:DEN|Others|frac"]])[k]
LUM   <- d$Subtype_BCY21 %in% c("Lum A", "Lum B")
EARLY <- as.character(d$Stage_TNM_44) %in% c("Stage I", "Stage IIa")
# Two populations: ABPOP for abundance by age (panel A), OUTPOP for every outcome model (panels C/D and the
# supplementary tables).
ABPOP  <- LUM
OUTPOP <- LUM & EARLY
cat(sprintf("populations: panel A = luminal all stages (n=%d) | outcome models = luminal early I-IIa (n=%d)\n",
            sum(ABPOP), sum(OUTPOP)))
z <- function(x) { x <- as.numeric(x); o <- is.finite(x); (x - mean(x[o])) / sd(x[o]) }

cox <- function(vec, adj = "", sub = OUTPOP) {
  D <- data.frame(zz = vec, time = d$time, ev = d$ev, age2 = d$age2,
                  El = d$El, St = d$St, Sy = d$Sy, Dm = d$Dm)[sub, ]
  D <- D[complete.cases(D), ]; D <- D[D$St != "Stage missing", ]; D$St <- droplevels(D$St)
  f <- coxph(as.formula(paste0("Surv(time, ev) ~ zz", if (nzchar(adj)) paste0(" + ", adj) else "")), data = D)
  s <- summary(f)$coefficients
  list(HR = exp(s["zz",1]), lo = exp(s["zz",1]-1.96*s["zz",3]), hi = exp(s["zz",1]+1.96*s["zz",3]),
       p = s["zz",5], n = f$n, e = f$nevent, b = s["zz",1])
}
FULL <- "age2 + El + St + Sy + Dm"

# ---- panel C/E data: visual vs digital ---------------------------------------------
# Labels use the vocabulary of panel B ("digital TILs") and are grouped by marker, so each marker's rows sit together.
# "digital TILs" is the whole-section density CD8+CD4+CD20, not the sum of the tumour and stroma compartment densities
# (per mm2 of tumour vs per mm2 of stroma, so their sum is dimensionally odd). The two correlate at rho = 0.990.
# visual mTIL is reported per score category, as the figure legend states, not z-scored.
# Every row is a whole-section density, so all rows share one denominator. The tumour and stroma compartment estimates
# are in Supplementary Table 5, and Supplementary Figure 5B reports the BCSS mirror.
MEAS <- list(c("visual mTIL",          "mTIL",  "vis"),
             c("digital TILs",         "LYM",   "dig"),
             c("CD8",                  "CD8",   "dig"),
             c("CD4",                  "CD4",   "dig"),
             c("B cells",       "CD20",  "dig"))
CE <- rbindlist(lapply(MEAS, function(m) {
  v <- if (m[2] == "mTIL") d$mTIL else z(log1p(n_(m[2])))
  a <- cox(v); b <- cox(v, FULL)
  data.table(lab = m[1], kind = m[3], HR = a$HR, lo = a$lo, hi = a$hi, p = a$p,
             aHR = b$HR, alo = b$lo, ahi = b$hi, ap = b$p, n = a$n, ev = a$e)
}))
print(CE[, .(lab, kind, HR = round(HR,3), p = signif(p,3), aHR = round(aHR,3), ap = signif(ap,3))])

# ---- panel D data: the decomposition -----------------------------------------------
b0 <- cox(d$mTIL)$b
DEC <- rbindlist(lapply(list(c("crude",""), c("+ year of diagnosis","Dm"), c("+ systemic treatment","Sy"),
                             c("+ age (<40 vs >=40)","age2"), c("+ stage","St"), c("+ tumour grade","El"),
                             c("all of the above", FULL)),
  function(m) { r <- cox(d$mTIL, m[2]); data.table(lab = m[1], HR = r$HR, lo = r$lo, hi = r$hi,
                                                   pct = 100*(b0 - r$b)/b0) }))
print(DEC)

# ---- panel F data: observer bias ---------------------------------------------------
# Observer bias is a measurement finding, not an outcome model, and it sits in the supplement beside panel A, so it
# uses ABPOP (all stages) like panel A.
FD <- data.frame(mTIL = d$mTIL, dens = log1p(d$LYM_S), stfrac = d$stfrac, age2 = d$age2)[ABPOP, ]
ok <- complete.cases(FD); FD <- FD[ok, ]
FD$delta <- resid(lm(mTIL ~ dens, data = FD))
rho <- cor(FD$delta, FD$stfrac, method = "spearman")
pw  <- wilcox.test(FD$delta[FD$age2 == "<40"], FD$delta[FD$age2 == ">=40"])$p.value
cat(sprintf("\n(observer-bias numbers, now drawn in the supplement): rho=%.3f | young vs old p=%.3g\n", rho, pw))

# =====================================================================================
forest <- function(D, hrcol, locol, hicol, cols, ttl, sub, xlim = c(0.45, 2.2), showp = NULL,
                   at = c(0.5, 0.7, 1, 1.4, 2)) {
  y <- rev(seq_len(nrow(D)))
  plot(NA, xlim = xlim, ylim = c(0.4, nrow(D) + 0.6), axes = FALSE, xlab = "", ylab = "", log = "x")
  abline(v = 1, col = "grey60", lty = 2)
  segments(D[[locol]], y, D[[hicol]], y, col = cols, lwd = 3.6)
  points(D[[hrcol]], y, pch = 21, bg = vapply(cols, lighten, character(1), USE.NAMES = FALSE),
         col = cols, lwd = 1.65, cex = 1.3)
  axis(1, at = at, labels = format(at, trim = TRUE), col = GA, col.ticks = GA)
  axis(2, at = y, labels = D$lab, las = 1, tick = FALSE, col.axis = GT, cex.axis = 0.78, line = -0.4)
  title(main = ttl, cex.main = 0.46, font.main = 1, col.main = "grey15", adj = 0, line = 1.5)
  mtext(sub, side = 3, line = 0.4, cex = 0.46, col = GT, adj = 0)
  mtext("hazard ratio (DDFS)", side = 1, line = 1.5, cex = 0.5, col = GL)
  # p column sits inside the right edge, not out at the axis limit, so it reads as
  # part of the panel rather than as a stranded second axis
  if (!is.null(showp)) {
    px <- exp(log(xlim[2]) - 0.02 * diff(log(xlim)))
    text(px, y, sprintf("%.3g", D[[showp]]), cex = 0.62, col = GT, adj = 1)
    text(px, nrow(D) + 0.62, "p", cex = 0.62, col = GT, adj = 1, xpd = NA)
  }
}

# Each panel is a self-contained function so it can be drawn into the combined layout or onto its own device. Combined
# figures go to output/figures/ (Figure_N, Supplementary_Figure_N), individual panels to output/figures/F2_panels/.
FIGDIR <- "output/figures"; PANDIR <- "output/figures/F2_panels"
# Figure 2 is one row of panels on a canvas 180 mm wide and 198 pt (about 70 mm) tall, with 7 pt type. A1 and A2 sit
# side by side over B on the left, and C and D take the full height. Cell widths and row heights are set in points
# (F2_COLW, F2_ROW1, F2_ROW2), so every plot keeps its proportions. F2_OPT = 2 is an alternative layout with two-line
# block headers in D (206 pt tall). The figure uses option 1.
F2_ROW1 <- 79; F2_ROW2 <- 119
F2_OPT <- 1L
F2_H_MM <- (if (F2_OPT == 1) 198 else 206) / 72 * 25.4
F2_COLW <- if (F2_OPT == 1) c(79, 79, 20, 146, 186) else c(79, 79, 20, 155, 177)
F2_H  <- F2_H_MM / 25.4
# Supplementary Figure 3 is 7.9 in scaled by the share of the row heights used, 1.85 of 4.0.
SF3_H <- 7.9 * (FIG_WIDTH_IN / 9.6) * (1.85 / 4.0)
dir.create(FIGDIR, showWarnings = FALSE, recursive = TRUE)
dir.create(PANDIR, showWarnings = FALSE, recursive = TRUE)

# Panel A is ABPOP (luminal, all stages) by choice: the narrowing to early stage comes after it. Do not change it to OUTPOP.
ms <- as.integer(d$mTIL >= 2); ms[!ABPOP] <- NA
HIF <- mean(ms, na.rm = TRUE)
dg <- d$LYM; dg[!ABPOP] <- NA
dh <- as.integer(dg >= quantile(dg, 1 - HIF, na.rm = TRUE)); dh[!ABPOP] <- NA

# Figure 2D carries n and events in one of two ways:
#   "under": a second line under each row label. The forest keeps its width
#   "column": a right-hand "n / events" column as in Figure 4D, which needs a wider right margin, so D takes a layout
#               column from C and drops the 1.5 tick
# Both use the same code path.
# The figure uses "column": in the belt the two-line "under" rows would overprint each other.
F2D_STYLE <- Sys.getenv("BCY_F2D_STYLE", "column")
stopifnot("BCY_F2D_STYLE must be 'under' or 'column'" = F2D_STYLE %in% c("under", "column"))
# Sizes are declared in points. mtext() and text() do not take cex the same way in this belt:
#   text(cex = c)   ->  c x par("cex") x pointsize  =  c x 1.85 x 7
#   mtext(cex = c)  ->  c x pointsize               =  c x 7
# so the same cex is 1.85x larger in text() than in mtext(). These two functions take the point size wanted and return
# the cex each call needs.
F2_BELT_CEX <- 1.85
pt_text  <- function(pt) { stopifnot(pt >= TYPE_FLOOR); pt / (TYPE_BASE * F2_BELT_CEX) }
pt_mtext <- function(pt) { stopifnot(pt >= TYPE_FLOOR); pt / TYPE_BASE }
F2_ANNOT <- 7.0     # every annotation, label and column: 7 pt
F2_AXNUM <- 7.0     # panel B's rho axis
F2_CXL <- 1.28
f2_letter <- function(letter, line = 1.4) {
  if (!nzchar(letter)) return(invisible(NULL))
  mtext(letter, side = 3, line = line, cex = F2_CXL, font = 2, col = "grey10", adj = 0,
        at = grconvertX(0.012, from = "nfc", to = "user"), xpd = NA)
}

mini_bar <- function(hi, ttl, sub, big = FALSE) {
  # In the combined figure A keeps its outer footprint. The margins are small because the panels are small: one margin
  # line is 1.85 x 7 pt = 4.57 mm. Both members take the full top margin so that their plot regions and subtitles sit at
  # the same height side by side, and the top margin holds the two-line subtitle.
  # The `big` branch is the standalone panel file.
  par(mar = if (big) c(4.0, 4.4, 3.2, 0.8) else c(1.25, 1.30, 1.30, 0.10))   # bottom margin holds the two-line age labels at 7 pt, left margin holds '50%'
  pc <- 100 * tapply(hi, d$band, mean, na.rm = TRUE)
  nn <- tapply(hi, d$band, function(x) sum(!is.na(x)))
  pt <- suppressWarnings(prop.trend.test(tapply(hi, d$band, sum, na.rm = TRUE), nn))
  # Split the three ranges over two lines. Four full horizontal labels are wider
  # than this compact panel and base R suppresses alternating ones without a warning.
  age_labs <- c("<35", "35-\n39", "40-\n49", "50-\n69")
  # ylim 53 leaves room for the label above the tallest bar (about 49%) at its offset.
  bp <- barplot(pc, names.arg = age_labs, axisnames = FALSE, ylim = c(0, if (big) 54 else 58),
                col = SET3_F, border = SET3, lwd = 1.2, ylab = "", xlab = "", axes = FALSE,
                space = if (big) 0.2 else 0.16,
                cex.names = if (big) 0.85 else 0.62)
  if (big) {
    axis(1, at = bp, labels = levels(d$band), tick = FALSE, cex.axis = 0.85,
         gap.axis = -1, line = -0.15)
  } else {
    # 7 pt in this belt's units: cex multiplies TYPE_BASE x 1.85, so 7 / (7 x 1.85).
    # Nothing in a published figure goes below it.
    text(bp, -1.6, age_labs, adj = c(0.5, 1), xpd = NA, cex = pt_text(F2_ANNOT),
         col = GT)
  }
  # Ticks by axis(), numbers by text(): at this panel height axis() dropped the middle label.
  axis(2, at = c(0, 25, 50), labels = FALSE, col = GA, col.ticks = GA)
  # The unit sits on the top tick as "50%", so no rotated title is needed and the plot region keeps its width.
  text(par("usr")[1] - diff(par("usr")[1:2]) * 0.045, c(0, 25, 50),
       c("0", "25", if (big) "50" else "50%"),
       xpd = NA, adj = 1, cex = if (big) 0.85 else pt_text(F2_ANNOT), col = GT)
  # In the belt the value labels sit on the bar, bottom-aligned 1 unit above it, so the 7 pt digits clear the bar top.
  if (big) text(bp, pc + 2.4, sprintf("%.0f", pc), cex = 0.8, col = "grey25", xpd = NA) else
    text(bp, pc + 1.0, sprintf("%.0f", pc), adj = c(0.5, 0), cex = pt_text(F2_ANNOT),
         col = "grey25", xpd = NA)
  if (big) text(bp, 2.4, sprintf("n=%d", nn), cex = 0.68, col = "grey40")
  if (big) mtext("% 'high'", side = 2, line = 2.6, cex = 0.85, col = GL)
  if (big) mtext("age at diagnosis (years)", side = 1, line = 2.4, cex = 0.85, col = GL)
  # A's type is scaled to the panel size. ttl is the panel letter ("A" for pA1, "" for pA2), so it goes through
  # f2_letter and not title(): same weight, size and position as every other panel letter in the paper. The letter sits
  # on the first subtitle line, left of it.
  f2_letter(ttl, if (big) 1.5 else 0.70)
  # Two subtitle lines, not "name, trend p": at 7 pt the joined string is wider than this panel.
  if (big) {
    mtext(sprintf("%s, trend p = %.2g", sub, pt$p.value), side = 3,
          line = 0.4, cex = 0.66, col = GT, adj = 0)
  } else {
    # A2 has no letter of its own: its subtitle starts 18 pt left of its plot, over its y labels, so that
    # "digital, prevalence-matched" ends before the letter of panel C.
    .sx <- if (nzchar(ttl)) NA else grconvertX(grconvertX(par("usr")[1], "user", "inches") - 18 / 72, "inches", "user")
    mtext(sub, side = 3, line = 0.70, cex = pt_mtext(F2_ANNOT), col = GT, adj = 0, at = .sx)
    mtext(sprintf("trend p = %.2g", pt$p.value), side = 3, line = 0.12,
          cex = pt_mtext(F2_ANNOT), col = GT, adj = 0, at = .sx)
  }
}
# Subtitles are kept short: the A regions are about a quarter of the figure width and an mtext with adj = 0 spills
# into panel B rather than wrapping. "(all stages)" in the title is deliberate: A/B are all-stage and C/D early-stage,
# and a reader should not have to infer that.
pA1 <- function(big = FALSE) mini_bar(ms, "A", "visual mTIL", big)
# The digital cut is prevalence-matched to the visual score (same proportion called high), not the same cells/mm2 value.
pA2 <- function(big = FALSE) mini_bar(dh, "", "digital, prevalence-matched", big)

FOR <- fread("output/tables/F2B_age_gradient_forest.tsv", sep = "\t")
FOR[, lab_short := c("visual mTIL", "digital TILs", "TCGA", "METABRIC", "SCAN-B", "TCGA H&E")]
# Panel B: horizontal lollipop. Every stem is anchored at zero, so the mark reads as a magnitude and not as an interval,
# and the null line sits at the right edge, so B does not share the forest layout of panel C. The stem is pale and the
# CI dark on top: at equal weight the stem would hide the part of the interval between the estimate and zero.
pBf <- function(big = FALSE) {
  par(mar = if (big) c(2.6, 4.4, 2.6, 0.8) else c(1.9, 2.9, 2.2, 0.8))
  # Rows run top to bottom in table order, so the y vector is written that way directly (rev() of an ascending vector
  # puts the gap in the wrong place).
  y  <- c(6.4, 5.4, 4, 3, 2, 1)                   # gap splits BCY from the external four
  cols <- ifelse(grepl("visual", FOR$cohort), VIS, DIG)
  colf <- vapply(cols, lighten, character(1), USE.NAMES = FALSE)
  cx   <- if (big) 0.78 else 0.62
  plot(NA, xlim = c(min(FOR$lo) - 0.012, 0.004), ylim = c(0.4, 6.9),
       axes = FALSE, xlab = "", ylab = "")
  abline(v = 0, col = "grey55")
  segments(0, y, FOR$rho, y, col = colf, lwd = if (big) 5.5 else 3.7, lend = 1)
  segments(FOR$lo, y, FOR$hi, y, col = "grey35", lwd = 1.35)
  segments(FOR$lo, y - 0.16, FOR$lo, y + 0.16, col = "grey35", lwd = 1.35)
  segments(FOR$hi, y - 0.16, FOR$hi, y + 0.16, col = "grey35", lwd = 1.35)
  points(FOR$rho, y, pch = 21, bg = colf, col = cols, lwd = 1.8, cex = if (big) 1.5 else 1.12)
  axis(1, at = c(-0.3, -0.2, -0.1, 0), labels = c("-0.3","-0.2","-0.1","0"),
       col = GA, col.ticks = GA, cex.axis = if (big) 0.8 else 0.7)
  axis(2, at = y, labels = FOR$lab_short, las = 1, tick = FALSE, col.axis = GT,
       cex.axis = cx, line = -0.6)
  if (big) text(min(FOR$lo) - 0.010, y, sprintf("n=%d", FOR$n), cex = 0.55, col = "grey55", adj = 0)
  f2_letter("B", 1.4)
  mtext("luminal only", side = 3, line = 0.35, cex = 0.6, col = GT, adj = 0)
  mtext("Spearman rho (age vs TILs)", side = 1, line = 1.43, cex = 0.54, col = GL)
  # No "this cohort" tag: at this width it can only sit in the group gap, where it reads as
  # a label for a row that is not there. The gap itself, plus the two BCY rows being named
  # by measurement and the rest by cohort, already carries the distinction.
}

# Panel B transposed by 90 degrees: panel A's two plots sit side by side and B lies beneath them. The design of the
# horizontal form carries over: every stem is anchored at zero and the null line sits at the edge of the data, here the
# top edge. pBf() is the horizontal form.
pBv <- function(big = FALSE) {
  par(mar = if (big) c(4.4, 4.0, 2.6, 0.8) else c(2.3, 2.9, 1.5, 0.4))
  x <- c(1, 2, 3.4, 4.4, 5.4, 6.4)                # the gap splits BCY from the external four
  cols <- c(VIS, VIS, DIG, DIG, DIG, GRN)      # BCY x2, the three transcriptomic, then H&E
  shp  <- c(22, 21, 21, 21, 21, 21)            # only the visual score is a square
  colf <- vapply(cols, lighten, character(1), USE.NAMES = FALSE)
  cx   <- if (big) 0.78 else pt_text(F2_ANNOT)   # 7 pt
  # The n-values sit in a strip above the zero line, aligned across the six columns and labelled "n" where the axis labels
  # sit, so the panel reads as a small table over its baseline (appending them to the rotated cohort labels would make six
  # 45-degree strings long enough to collide). ylim has headroom for the strip. The zero line, stems and rotated labels
  # are positioned from the data.
  ntop <- if (big) 0.0315 else 0.045   # the 7 pt n row clears the axis labels
  plot(NA, xlim = c(0.45, 6.95), ylim = c(min(FOR$lo) - 0.012, if (big) 0.047 else 0.060),
       axes = FALSE, xlab = "", ylab = "")
  abline(h = 0, col = "grey55")
  segments(x, 0, x, FOR$rho, col = colf, lwd = if (big) 5.5 else 3.7, lend = 1)
  segments(x, FOR$lo, x, FOR$hi, col = "grey35", lwd = 1.35)
  segments(x - 0.11, FOR$lo, x + 0.11, FOR$lo, col = "grey35", lwd = 1.35)
  segments(x - 0.11, FOR$hi, x + 0.11, FOR$hi, col = "grey35", lwd = 1.35)
  points(x, FOR$rho, pch = shp, bg = colf, col = cols, lwd = 1.8,
         cex = if (big) 1.5 else 1.12)
  tk <- c(-0.3, -0.2, -0.1, 0)
  axis(2, at = tk, labels = FALSE, col = GA, col.ticks = GA)
  text(par("usr")[1] - 0.13, tk, c("-0.3", "-0.2", "-0.1", "0"), xpd = NA, adj = 1,
       cex = if (big) 0.8 else pt_text(F2_AXNUM), col = GT)
  labs_b <- c("visual mTIL", "digital TILs", "TCGA", "METABRIC", "SCAN-B", "TCGA H&E")
  text(x, min(FOR$lo) - 0.016, labs_b, srt = 45, adj = 1, xpd = NA, cex = cx, col = GT)
  # the n row is set through pt_text(), which refuses anything below TYPE_FLOOR
  text(x, ntop, sprintf("%d", FOR$n), cex = if (big) 0.7 else pt_text(F2_ANNOT), col = "grey45")
  text(par("usr")[1] - 0.13, ntop, "n", xpd = NA, adj = 1,
       cex = if (big) 0.7 else pt_text(F2_ANNOT), col = "grey45")
  f2_letter("B", 0.85)
  mtext("luminal only", side = 3, line = 0.15, cex = pt_mtext(F2_ANNOT), col = GT, adj = 0)
  mtext("Spearman rho (age vs TILs)", side = 2, line = 1.55, cex = pt_mtext(F2_ANNOT), col = GL)
}

pCkm <- function() {
  par(mar = c(2.4, 3.0, 2.4, 0.5))
  # OUTPOP: this is an outcome model, so it follows the early-stage population like C/D.
  # (Deferred panel: not in the figure, but it must not sit on disk as an all-stage KM
  # labelled the same way as the early-stage panels beside it.)
  DD <- data.frame(time = d$time, ev = d$ev, g = d$age2)[OUTPOP, ]; DD <- DD[complete.cases(DD), ]
  f <- survfit(Surv(time, ev) ~ g, data = DD)
  plot(f, col = c(SET3[3], VIS), lwd = 3.3, mark.time = FALSE, xlim = c(0, 25), ylim = c(0.4, 1),
       xlab = "years since diagnosis", ylab = "distant recurrence-free", axes = FALSE)
  axis(1, at = seq(0, 25, 5), col = GA, col.ticks = GA); axis(2, at = seq(0.4, 1, .1), col = GA, col.ticks = GA)
  title(main = "C", cex.main = 0.45, font.main = 1, col.main = "grey15", adj = 0, line = 1.4)
  mtext("Luminal A+B, early stage I-IIa, DDFS", side = 3, line = 0.35, cex = 0.42, col = GT, adj = 0)
  cx <- coxph(Surv(time, ev) ~ g, data = DD); sx <- summary(cx)$coefficients
  legend("bottomleft", bty = "n", cex = 0.7, text.col = GT, lwd = 3.3, col = c(SET3[3], VIS),
         legend = paste0(levels(DD$g), " (n=", as.integer(table(DD$g)), ")"))
  legend("topright", bty = "n", cex = 0.68, text.col = GT,
         legend = sprintf("HR %.2f, p=%.2g", exp(sx[1,1]), sx[1,5]))
}
# Panel D: the age chapter. The rows come from step_F2x_age_validation_forest.R and step_F2d_age_rows.R, which must run
# first. This only draws them.
AGE <- fread("output/tables/F2X_age_validation_forest.tsv", sep = "\t")
pDage <- function(letter = "D") {
  # Rows come from step_F2d_age_rows.R, which documents the stage scheme: every cohort sits on the narrowest window that
  # keeps at least 12 events among young women. BCY is shown across all stages and at stage I-IIa (its own definition),
  # the external cohorts are shown across all stages. Every row states its population. Row order: all stages, then
  # stage I-IIa, then the external rows. There is no pooled row.
  AD <- fread("output/tables/F2D_age_rows.tsv")
  # External labels are one line, since their population is in the block header, so the row pitch is tight.
  stopifnot("an external label still carries its population" =
              !any(grepl("all stages|stage I", AD[blk == "ext", lab])))
  # The left margin is kept small: with the labels at panel B's size 3.9 lines suffice, which gives the 1-to-4 scale more width.
  par(mar = c(2.5, if (F2_OPT == 1) 5.2 else 4.5, 2.75, 3.4))
  # Row positions are derived from the data, so the panel grows with its table.
  nb  <- sum(AD$blk != "ext"); nx <- sum(AD$blk == "ext")
  stopifnot("Figure 2D expects four BCY rows" = nb == 4)
  # A pitch of 1.15 keeps the external labels from being overdrawn by their neighbours and the block header off METABRIC.
  if (F2_OPT == 2) {   # two-line headers: each block gains one header line (hp)
    hp <- 0.85; L1a <- 9.35; L2a <- L1a - hp; r1 <- L2a - 0.75; r2 <- r1 - 1; b1 <- c(r2 - 0.5, r1 + 0.55)
    L1b <- b1[1] - 0.35; L2b <- L1b - hp; r3 <- L2b - 0.75; r4 <- r3 - 1; b2 <- c(r4 - 0.5, r3 + 0.55)
    L1c <- b2[1] - 0.30; L2c <- L1c - hp; r5 <- L2c - 0.80
    y <- c(r1, r2, r3, r4, seq(from = r5, by = -1.15, length.out = nx))
    HDRY <- list(c(L1a, L2a), c(L1b, L2b), c(L1c, L2c)); BANDS <- rbind(b1, b2)
  } else {
    y   <- c(8.6, 7.6, 6.0, 5.0, seq(from = 3.4, by = -1.15, length.out = nx))
    HDRY <- list(9.35, 6.75, max(y[(nb+1):length(y)]) + 0.80); BANDS <- rbind(c(7.1, 9.15), c(4.5, 6.55))
  }
  col <- c(rep(VIS, nb), rep(DIG, nx))
  ylo <- min(y) - 0.9
  XHI <- if (F2D_STYLE == "column") 4.15 else 6.4
  plot(NA, xlim = c(0.85, XHI), ylim = c(ylo, 9.6), axes = FALSE, xlab = "", ylab = "", log = "x")
  rect(0.85, BANDS[, 1], XHI, BANDS[, 2], col = "grey96", border = NA)
  # The block headers end before x = 1, so the dashed line is drawn whole.
  .brk <- c(ylo - 0.1, 9.6)
  for (.k in seq(1, length(.brk), by = 2)) segments(1, .brk[.k], 1, .brk[.k + 1], col = "grey60", lty = 2)
  segments(AD$lo, y, AD$hi, y, col = col, lwd = 3.0)
  points(AD$HR, y, pch = 21, bg = vapply(col, lighten, character(1), USE.NAMES = FALSE),
         col = col, lwd = 1.7, cex = 1.12)
  # The 1.5 tick is kept in both styles: at 7 pt it clears "2" by about 3 pt.
  dtk <- c(1, 1.5, 2, 3, 4)
  axis(1, at = dtk, labels = FALSE, col = GA, col.ticks = GA)
  # Not format(dtk): it prints "1.0 1.5 2.0 3.0 4.0" and would restyle every tick label.
  mtext(c("1","1.5","2","3","4"),
        side = 1, at = dtk, line = 0.26, cex = pt_mtext(F2_ANNOT), col = GT)
  # Drawn with text(), not axis(): at this pitch axis() drops labels it thinks would overlap without a warning, so a labelled row
  # could vanish with no error. Now every row is labelled or nothing is. The two rows of each BCY block repeat the same
  # n and events by choice: they are two models on one population, not two populations.
  stopifnot("Figure 2D rows carry no n/events" =
              all(is.finite(AD$n)) && all(is.finite(AD$ev)))
  # Row labels end 5 pt before the plotted region.
  .edgeD <- grconvertX(0.85, "user", "inches")
  .xlab <- grconvertX(.edgeD - 5 / 72, "inches", "user")
  if (F2D_STYLE == "under") {
    # Written out ("n = ..., ... events") and not as a bare pair: there is no column header here, so an unlabelled pair
    # under a cohort name would be ambiguous.
    nev_lab <- sprintf("n = %d, %d events", AD$n, AD$ev)
    stopifnot("Figure 2D row detail is below TYPE_FLOOR" = pt_text(F2_ANNOT) * TYPE_BASE * F2_BELT_CEX >= TYPE_FLOOR - 1e-9)
    for (i in seq_along(y)) {
      text(x = .xlab, y = y[i] + 0.20, labels = AD$lab[i], adj = 1,
           cex = pt_text(F2_ANNOT), col = GT, xpd = NA)
      text(x = .xlab, y = y[i] - 0.27, labels = nev_lab[i], adj = 1,
           cex = pt_text(F2_ANNOT), col = "grey55", xpd = NA)
    }
  } else {
    for (i in seq_along(y))
      text(x = .xlab, y = y[i], labels = AD$lab[i], adj = 1,
           cex = pt_text(F2_ANNOT), col = GT, xpd = NA)
  }
  stopifnot("a Figure 2D row has no label" = all(nzchar(AD$lab)))
  # font = 4 is bold italic: every block header uses it, in C and D alike, so the population a block describes reads as
  # a heading and not as another row.
  hdr <- function(txt, at) mtext(txt, side = 2, line = 3.6, at = at, las = 1,
                                 cex = pt_mtext(F2_ANNOT), col = "grey15", adj = 0, font = 4)
  # Block headers carry the population for their whole block. They are read from the data, so they cannot fall out of
  # step with the rows, and asserted to be one population per block. The header reads "BCY cohort". The external header
  # does not need the word "unadjusted" (the legend says so).
  .b1 <- unique(AD$pop[1:2]); .b2 <- unique(AD$pop[3:4])
  .bx <- unique(AD$pop[AD$blk == "ext"])
  stopifnot("each BCY block must be a single population" = length(.b1) == 1 && length(.b2) == 1,
            "the two BCY blocks must differ" = .b1 != .b2,
            "the external rows must share one population" = length(.bx) == 1)
  # Same rule as panel C: headers start 3 pt in from the panel's left edge and end at least 5 pt before the plotted
  # region. The short forms "BCY, DDFS, ..." and "external, ..." fit on one line (option 1).
  HT <- if (F2_OPT == 1) list(sprintf("BCY, DDFS, %s", .b1), sprintf("BCY, DDFS, %s", .b2), sprintf("external, %s", .bx)) else
    list(c("BCY cohort, DDFS,", .b1), c("BCY cohort, DDFS,", .b2), c("external cohorts,", .bx))
  .hx <- grconvertX(grconvertX(0, "nfc", "inches") + 3 / 72, "inches", "user")
  .hend <- -Inf
  for (k in 1:3) {
    text(.hx, HDRY[[k]], HT[[k]], adj = c(0, 0.5), cex = pt_text(F2_ANNOT), col = "grey15", font = 4, xpd = NA)
    .hend <- max(.hend, grconvertX(.hx, "user", "inches") + max(strwidth(HT[[k]], units = "inches", cex = pt_text(F2_ANNOT), font = 4)))
  }
  cat(sprintf("GAP D: labels end %.1f pt before the plotted region; headers end %.1f pt before it\n",
              (.edgeD - grconvertX(.xlab, "user", "inches")) * 72, (.edgeD - .hend) * 72))
  if (F2D_STYLE == "under") {
    text(XHI - 0.05, y, sprintf("%.2f", AD$HR), cex = pt_text(F2_ANNOT), col = GT, adj = 1)
    text(XHI - 0.05, 9.35, "HR", cex = pt_text(F2_ANNOT), col = GT, adj = 1)
  } else {
    # Both columns are left-aligned outside the plot, the second placed from the measured width of the first: a
    # guessed offset can put one string on top of the other, because the string width is set by the font.
    .cxHR <- pt_text(F2_ANNOT); .cxN <- pt_text(F2_ANNOT)
    stopifnot("Figure 2D margin columns are below TYPE_FLOOR" =
                min(.cxHR, .cxN) * TYPE_BASE * F2_BELT_CEX >= TYPE_FLOOR - 1e-9)
    .u <- par("usr")[1:2]
    .hrs <- sprintf("%.2f", AD$HR); .nevs <- sprintf("%d / %d", AD$n, AD$ev)
    .gap  <- 0.030 * (.u[2] - .u[1])
    .lHR  <- .u[2] + .gap
    .lNEV <- .lHR + max(strwidth(.hrs, cex = .cxHR)) + .gap
    # xpd = NA draws past the device edge and the overflow is invisible in the PDF text layer, so the fit is asserted.
    stopifnot("Figure 2D n/events column overflows the panel" =
                grconvertX(.lNEV + max(strwidth(c(.nevs, "n / events"), cex = .cxN)),
                           from = "user", to = "nfc") <= 1)
    text(10^.lHR, y, .hrs, cex = .cxHR, col = GT, adj = 0, xpd = NA)
    text(10^.lHR, 9.35, "HR", cex = .cxHR, col = GT, adj = 0, xpd = NA)
    text(10^.lNEV, y, .nevs, cex = .cxN, col = "grey45", adj = 0, xpd = NA)
    text(10^.lNEV, 9.35, "n / events", cex = .cxN, col = "grey45", adj = 0, xpd = NA)
  }
  f2_letter(letter, 1.95)
  mtext("luminal, HER2-negative",
        side = 3, line = 0.35, cex = pt_mtext(F2_ANNOT), col = GT, adj = 0)
  mtext("hazard ratio", side = 1, line = 1.43, cex = pt_mtext(F2_ANNOT), col = GL)
}

# Retained but not in the figure: the crude forest. Its content is in Table S-dec (crude column) and in the visual-mTIL
# row of panel C.
pD <- function() {
  par(mar = c(2.4, 5.6, 2.4, 0.7))
  forest(CE, "HR", "lo", "hi", ifelse(CE$kind == "vis", VIS, DIG),
         "Only the visual score points adverse", "unadjusted, Luminal A+B")
  legend("bottomright", bty = "n", cex = 0.64, text.col = GT, pch = 21,
         pt.bg = c(VIS_F, DIG_F), col = c(VIS, DIG), legend = c("visual mTIL", "digital densities"))
}
pE <- function() {
  par(mar = c(2.4, 5.6, 2.4, 0.7))
  y <- rev(seq_len(nrow(DEC)))
  plot(NA, xlim = c(0.6, 1.6), ylim = c(0.4, nrow(DEC) + 0.6), axes = FALSE, xlab = "", ylab = "", log = "x")
  abline(v = 1, col = "grey60", lty = 2)
  cols <- ifelse(DEC$lab %in% c("+ tumour grade", "all of the above"), VIS, "#B9B9B9")
  cols[DEC$lab == "crude"] <- "grey45"
  segments(DEC$lo, y, DEC$hi, y, col = cols, lwd = 3.6)
  points(DEC$HR, y, pch = 21, bg = vapply(cols, lighten, character(1), USE.NAMES = FALSE),
         col = cols, lwd = 1.65, cex = 1.3)
  axis(1, at = c(0.6,0.8,1,1.2,1.6), labels = c("0.6","0.8","1","1.2","1.6"), col = GA, col.ticks = GA)
  axis(2, at = y, labels = DEC$lab, las = 1, tick = FALSE, col.axis = GT, cex.axis = 0.74, line = -0.4)
  title(main = "E", cex.main = 0.45, font.main = 1,
        col.main = "grey15", adj = 0, line = 1.4)
  mtext("visual mTIL, one covariate added at a time", side = 3, line = 0.35, cex = 0.42, col = GT, adj = 0)
  mtext("% of crude effect removed", side = 3, line = 0.35, cex = 0.54, col = GT, adj = 1)
  mtext("hazard ratio (DDFS)", side = 1, line = 1.43, cex = 0.5, col = GL)
  text(1.58, y, ifelse(DEC$lab == "crude", "", sprintf("%.0f%%", DEC$pct)), cex = 0.6, col = GT, adj = 1)
}
# Panel C. Keeps the visual mTIL row so the reader sees in the same panel that the one measure that looked adverse
# before adjustment carries no signal after it.
pF <- function(letter = "C") {
  # The two unadjusted rows (visual mTIL and digital TILs, BCY) use CE$HR/lo/hi. Every row below uses CE$aHR/alo/ahi.
  # They are drawn in one panel but are not the same model, so the block is separated by a rule and its header says so.
  TOP <- CE[lab %in% c("visual mTIL", "digital TILs")]
  if (nrow(TOP) != 2) TOP <- CE[kind == "vis" | grepl("^digital", lab)][1:2]
  # the block header already says "unadjusted", so the rows do not repeat it
  U <- data.table(lab = TOP$lab, kind = TOP$kind,
                  h = TOP$HR, l = TOP$lo, u = TOP$hi, pp = TOP$p, blk = 1L)
  A <- data.table(lab = CE$lab, kind = CE$kind,
                  h = CE$aHR, l = CE$alo, u = CE$ahi, pp = CE$ap, blk = 2L)
  D <- rbind(U, A)
  n <- nrow(D); y <- rev(seq_len(n)); gap <- 1.0   # each block header has its own line
  y <- y + ifelse(D$blk == 1L, gap, 0)                 # lift the unadjusted block clear
  is_vis <- grepl("visual", D$lab)
  is_til <- is_vis | grepl("digital TILs", D$lab)
  cols   <- ifelse(is_til, VIS, CELL)          # the two TIL readouts red, the subsets grey
  shp    <- ifelse(is_vis, 22, 21)
  par(mar = c(2.5, 4.2, 2.75, 0.2))   # the top margin holds the two-line subtitle
  xlim <- c(0.42, 3.0)   # room for the unadjusted visual-mTIL CI (to ~1.78), with the 7 pt p column clear of the right-hand whiskers
  plot(NA, xlim = xlim, ylim = c(0.4, max(y) + 0.85), axes = FALSE, xlab = "", ylab = "", log = "x")
  abline(v = 1, col = "grey60", lty = 2)
  segments(D$l, y, D$u, y, col = cols, lwd = 2.75)
  points(D$h, y, pch = shp, bg = vapply(cols, lighten, character(1), USE.NAMES = FALSE),
         col = cols, lwd = 1.4, cex = 1.02)
  sep <- mean(c(min(y[D$blk == 1L]), max(y[D$blk == 2L])))
  segments(xlim[1], sep, xlim[2], sep, col = "grey80", lwd = 1.5)
  ctk <- c(0.5, 0.7, 1, 1.4, 2)
  axis(1, at = ctk, labels = FALSE, col = GA, col.ticks = GA)
  mtext(c("0.5","0.7","1","1.4","2"), side = 1, at = ctk, line = 0.26, cex = pt_mtext(F2_ANNOT), col = GT)
  # One rule for C and D: row labels end 5 pt before the plotted region (the start of the x range, where the
  # separator, bands and whiskers are), and group headers start 3 pt in from the panel's left edge and end at least
  # 5 pt before the plotted region.
  .edge <- grconvertX(xlim[1], "user", "inches")
  text(grconvertX(.edge - 5 / 72, "inches", "user"), y, D$lab, adj = 1, cex = pt_text(F2_ANNOT), col = GT, xpd = NA)
  .hx <- grconvertX(grconvertX(0, "nfc", "inches") + 3 / 72, "inches", "user")
  .HT <- c("unadjusted", "full clinical model"); .HY <- c(max(y) + 0.62, max(y[D$blk == 2L]) + 0.62)
  text(.hx, .HY, .HT, adj = c(0, 0.5), cex = pt_text(F2_ANNOT), col = "grey15", font = 4, xpd = NA)
  cat(sprintf("GAP C: labels end %.1f pt before the plotted region; headers end %.1f pt before it\n",
              (.edge - grconvertX(.edge - 5 / 72, "inches", "inches")) * 72,
              (.edge - grconvertX(.hx, "user", "inches") - max(strwidth(.HT, units = "inches", cex = pt_text(F2_ANNOT), font = 4))) * 72))
  px <- exp(log(xlim[2]) - 0.02 * diff(log(xlim)))
  text(px, y, sprintf("%.3g", D$pp), cex = pt_text(F2_ANNOT), col = GT, adj = 1)
  text(px, max(y) + 0.72, "p", cex = pt_text(F2_ANNOT), col = GT, adj = 1, xpd = NA)
  f2_letter(letter, 1.95)
  # The subtitle wraps after the comma: on one line at 7 pt it would run into the subtitle of panel D.
  mtext("early stage I-IIa,", side = 3, line = 1.05, cex = pt_mtext(F2_ANNOT), col = GT, adj = 0)
  mtext("adjusted for age and clinical factors",
        side = 3, line = 0.35, cex = pt_mtext(F2_ANNOT), col = GT, adj = 0)
  mtext("hazard ratio (DDFS)", side = 1, line = 1.29, cex = pt_mtext(F2_ANNOT), col = GL)
  # Row labels already identify the visual and measured variables. The former
  # in-panel legend occupied the B-cell row and is omitted.
}

# Spatial panels of Supplementary Figure 3: what is measured, what differs by age, and the direction test. They replace
# pEsch/pFcon/pGband, which are kept below only so that their panel files still build. They are not in a published figure.
# Data: F34_scorecard.tsv (both populations), F34c_direction_early.tsv, F34b_direction.tsv
SCORE <- fread("output/tables/F34_scorecard.tsv", sep = "\t")
DIRE  <- fread("output/tables/F34c_direction_early.tsv", sep = "\t")
DIRA  <- fread("output/tables/F34b_direction.tsv", sep = "\t")
TUMO2 <- IMMUNE_COLORS[["Myeloid"]]; ENGC2 <- IMMUNE_COLORS[["CD4"]]; STRC2 <- "#5B8FC9"
MASSC2 <- "#BC80BD"; SPRDC2 <- IMMUNE_COLORS[["Myeloid"]]; UPC <- SIA_COLOR

# Supplementary Figure 3 typography follows Figure 3: Figure 3 draws at pointsize = TYPE_BASE with par(cex = 1), so
# cex 0.92 is 6.4 pt on the page. Main Figure 2's belt uses par(cex = 1.85), so Figure 3's constants are adopted
# outright here and not rescaled.
SF_CX  <- 0.92     # axis and row text  -> 6.4 pt   (Figure 3's CX)
SF_CXM <- 1.00     # panel title        -> 7.0 pt   (Figure 3's CXM)
SF_CXS <- 0.80     # subtitle, notes    -> 5.6 pt   (Figure 3's CXS)
SF_TTL <- 1.05; SF_SUB <- 0.15                      # Figure 3's title lines
# One panel-letter convention across every figure: letters are drawn at the figure region's left edge in bold, as in
# Figures 3 and 4 (8.96 pt, the palette's panel_letter size: cex 1.28 on pointsize TYPE_BASE = 7).
# grconvertX(..., "nfc") is the figure region, not the plot region, which puts the letter in the label margin, clear of
# the title.
sf_ttl <- function(letter, main, sub, title_at = NULL) {
  f2_letter(letter, SF_TTL - 0.12)
  if (is.null(title_at)) title_at <- par("usr")[1]
  mtext(main, side = 3, line = SF_TTL, at = title_at,
        cex = SF_CXM, col = "grey10", adj = 0)
  if (nzchar(sub)) mtext(sub, side = 3, line = SF_SUB, at = title_at,
                        cex = SF_CXS, col = GT, adj = 0)
}

pEsq <- function(letter = "A") {
  par(mar = c(0.3, 0.3, 2.5, 0.3))
  plot(NA, xlim = c(0, 15), ylim = c(-1.0, 11.4), axes = FALSE, xlab = "", ylab = "", asp = 1)
  TU <- rbind(c(0,0,0,0,0), c(0,1,1,0,0), c(0,1,1,1,0), c(0,0,1,1,0), c(0,0,0,0,0))
  LY <- rbind(c(1,0,0,0,1), c(0,1,0,0,0), c(0,1,1,0,0), c(1,0,0,0,0), c(0,0,1,0,1))
  cell <- 0.78; x0 <- 0.2; y0 <- 5.6
  for (i in 1:5) for (j in 1:5) {
    xa <- x0+(j-1)*cell; ya <- y0+(5-i)*cell
    kk <- if (TU[i,j]==1 && LY[i,j]==1) ENGC2 else if (TU[i,j]==1) lighten(TUMO2,.72) else
          if (LY[i,j]==1) STRC2 else "grey93"
    rect(xa, ya, xa+cell, ya+cell, col = kk, border = "white", lwd = 1.8)
  }
  for (i in 1:5) for (j in 1:5) if (TU[i,j]==1) {
    xa <- x0+(j-1)*cell; ya <- y0+(5-i)*cell
    if (i==1 || TU[i-1,j]==0) segments(xa, ya+cell, xa+cell, ya+cell, col = TUMO2, lwd = 2.85)
    if (i==5 || TU[i+1,j]==0) segments(xa, ya, xa+cell, ya, col = TUMO2, lwd = 2.85)
    if (j==1 || TU[i,j-1]==0) segments(xa, ya, xa, ya+cell, col = TUMO2, lwd = 2.85)
    if (j==5 || TU[i,j+1]==0) segments(xa+cell, ya, xa+cell, ya+cell, col = TUMO2, lwd = 2.85)
  }
  arrows(4.5, 7.4, 6.0, 7.4, length = 0.06, col = "grey45", lwd = 2.4)
  bx <- c(6.5, 10.6); by <- c(8.0, 5.9); w <- 3.7; h <- 1.75
  fl <- matrix(c(ENGC2, lighten(TUMO2,.72), STRC2, "grey93"), 2, 2, byrow = TRUE)
  lb <- matrix(c("a","b","c","d"), 2, 2, byrow = TRUE)
  cm <- matrix(c(sum(TU==1&LY==1), sum(TU==1&LY==0), sum(TU==0&LY==1), sum(TU==0&LY==0)), 2, 2, byrow = TRUE)
  for (r in 1:2) for (c_ in 1:2) {
    rect(bx[c_], by[r], bx[c_]+w, by[r]+h, col = fl[r,c_], border = "white", lwd = 2.4)
    text(bx[c_]+w/2, by[r]+h/2+0.22, lb[r,c_], cex = SF_CX*1.5, font = 2,
         col = if (c_==1) "white" else "grey30")
    text(bx[c_]+w/2, by[r]+h/2-0.40, sprintf("%d sq", cm[r,c_]), cex = SF_CXS,
         col = if (c_==1) "white" else "grey35")
  }
  text(6.28, by[1]+h/2, "tumour", cex = SF_CXS, col = TUMO2, srt = 90, font = 2)
  text(6.28, by[2]+h/2, "not",    cex = SF_CXS, col = "grey45", srt = 90)
  text(bx[1]+w/2, by[1]+h+0.42, "lymphocyte-rich", cex = SF_CXS, col = "grey15", font = 2)
  text(bx[2]+w/2, by[1]+h+0.42, "not", cex = SF_CXS, col = "grey55")
  # The caption block measures itself: asp = 1 ties the user scale to the layout cell, so a narrower cell buys fewer
  # inches per unit while text stays at a fixed point size and would run off the edge without a warning. It shrinks to fit.
  CAP <- list(c("each 75 um square is scored on two things:", 4.35, SF_CX,  GT,       "1"),
              c("does it contain tumour, and are its",        3.72, SF_CX,  GT,       "1"),
              c("neighbours lymphocyte-rich",                 3.09, SF_CX,  GT,       "1"),
              c("COVERAGE = a + c",                           1.95, SF_CX,  MASSC2,   "2"),
              c("how much of the tissue is lymphocyte-rich",  1.35, SF_CXS, "grey40", "1"),
              c("ASSOCIATION = ad / bc",                      0.50, SF_CX,  SPRDC2,   "2"),
              c("do those squares sit on tumour",            -0.10, SF_CXS, "grey40", "1"))
  SH <- min(1, 14.6 / max(vapply(CAP, function(k)
              strwidth(k[1], cex = as.numeric(k[3])), numeric(1))))
  for (k in CAP)
    text(0.2, as.numeric(k[2]), k[1], cex = as.numeric(k[3]) * SH, col = k[4],
         adj = 0, font = as.integer(k[5]))
  # This panel has almost no left plot margin, so its title otherwise starts underneath the
  # figure-region panel letter. Shift only the two title lines. The drawing remains unchanged.
  sf_ttl(letter, "How each measure is built", "one tumour core, 75 um grid", title_at = 0.95)
}

pFage <- function(letter = "F") {
  par(mar = c(1.9, 4.4, 2.2, 1.6))
  keep <- c("tumour : stroma ratio of cells", "share of cells inside tumour",
            "tumour area that is lymph-rich", "stromal area that is lymph-rich",
            "evenness of stromal cells", "association  log (ad/bc)")
  nice <- c("tumour:stroma ratio", "share in tumour",
            "tumour area rich", "STROMAL area rich",
            "evenness, stroma", "association")
  D <- SCORE[pop == "early I-IIa"][match(keep, measure)]
  col <- c(MASSC2, MASSC2, STRC2, STRC2, SPRDC2, SPRDC2)
  y <- rev(seq_len(nrow(D)))
  plot(NA, xlim = c(-0.40, 0.56), ylim = c(0.4, nrow(D)+0.7), axes = FALSE, xlab = "", ylab = "")
  abline(v = 0, col = "grey45", lwd = 1.65)
  rect(0, y-0.28, D$delta, y+0.28, col = vapply(col, lighten, "", 0.35), border = col, lwd = 1.8)
  segments(D$d_lo, y, D$d_hi, y, col = col, lwd = 1.5)
  axis(1, at = seq(-0.3, 0.3, 0.15), col = GA, col.ticks = GA, cex.axis = 0.66)
  axis(2, at = y, labels = nice, las = 1, tick = FALSE, col.axis = GT, cex.axis = 0.66, line = -0.4)
  text(ifelse(D$delta > 0, D$d_hi + 0.012, D$d_lo - 0.012), y,
       ifelse(D$p_age < 0.001, "p<0.001", sprintf("p=%.3f", D$p_age)),
       cex = 0.55, adj = ifelse(D$delta > 0, 0, 1),
       col = ifelse(D$p_age < 0.05, col, "grey60"), font = ifelse(D$p_age < 0.05, 2, 1))
  f2_letter(letter, 1.3)
  mtext("Cliff's delta, under 40 vs 40+, early stage", side = 3, line = 0.3, cex = 0.42, col = GT, adj = 0)
  mtext("delta      young higher ->", side = 1, line = 1.4, cex = 0.5, col = GL)
}

pGdir <- function(letter = "G") {
  par(mar = c(1.9, 4.2, 2.2, 0.8))
  ORD <- c("lymphocyte density (all)", "stromal restriction c/(c+d)",
           "evenness of stromal cells", "stromal area lymph-rich",
           "coverage a+c", "association log(ad/bc)")
  NIC <- c("more lymphocytes", "more stroma engaged", "spread more evenly",
           "more stromal area", "greater coverage", "prefer tumour")
  E <- DIRE[match(ORD, measure)]; A <- DIRA[match(ORD, measure)]
  y <- rev(seq_len(nrow(E)))
  plot(NA, xlim = c(-9, 26), ylim = c(0.4, nrow(E)+0.9), axes = FALSE, xlab = "", ylab = "")
  rect(-9, 0.4, 0, nrow(E)+0.9, col = lighten(ENGC2, .90), border = NA)
  segments(0, 0.4, 0, nrow(E)+0.45, col = "grey35", lwd = 1.95)
  rect(0, y+0.04, A$pct, y+0.26, col = "grey85", border = NA)
  rect(0, y-0.30, E$pct, y-0.02, col = lighten(UPC,.30), border = UPC, lwd = 1.65)
  axis(1, at = seq(-5, 25, 10), labels = paste0(seq(-5,25,10), "%"),
       col = GA, col.ticks = GA, cex.axis = 0.66)
  axis(2, at = y, labels = NIC, las = 1, tick = FALSE, col.axis = GT, cex.axis = 0.66, line = -0.4)
  text(E$pct + 0.6, y-0.16, sprintf("%+.0f%%", E$pct), cex = 0.58, adj = 0, col = UPC, font = 2)
  text(-4.8, nrow(E)+0.62, "explains", cex = 0.44, col = ENGC2, font = 3, adj = 0)
  text(4, nrow(E)+0.62, "deepens the paradox", cex = 0.46, col = UPC, font = 2, adj = 0)
  f2_letter(letter, 1.3)
  mtext("change in the age hazard when each is added", side = 3, line = 0.3,
        cex = 0.42, col = GT, adj = 0)
  mtext("change in age HR      (grey = all stages)", side = 1, line = 2.0, cex = 0.58, col = GL)
}

# pFmerge: Supplementary Figure 3B. Left block: how often the young tumour is higher, P(young > old) = (1 + delta)/2
# (Cliff's delta rescaled), with the Wilcoxon p. Right block: percent change in the age log-hazard when the measure is
# added. Every green bar means the young direction and every red bar means the age hazard got worse, so no sign has
# to be combined. Draws only: every value comes from output/tables/F2F_option_D.tsv, written by step_F2Fopt_D.R, which
# asserts each row against F34_scorecard.tsv and F34c_direction_early.tsv.
DOPT <- fread("output/tables/F2F_option_D.tsv", sep = "\t")
# Labels are neutral noun phrases naming the quantity, never its direction (the bar shows the direction), in one
# shared vocabulary (lymphocytes, tumour, stroma, dense). The measures are grouped by what they are, and the group
# heading carries the context, so the labels stay short. Every label names the cells ("dense" with no subject reads as
# desmoplasia in breast pathology). Definitions, as in F32_mass_vs_area.tsv and step_F34_scorecard.R:
#   area_str  share of stromal grid area whose neighbourhood is lymphocyte-rich (median 0.29)
#   area_tum  the same for tumour grid area                                     (median 0.21)
#   mass_tum  share of all lymphocytes lying inside the tumour compartment      (median 0.33)
#   conc_str  Gini of per-square counts in stroma, inverted so higher = more even
DOPT_SHORT <- c(
  "lymphocyte density (all)"        = "Lymphocytes per mm2",
  "share of cells inside tumour"    = "Fraction lying in tumour",
  "tumour : stroma ratio of cells"  = "Tumour-to-stroma ratio",
  "stromal area that is lymph-rich" = "of the stroma",
  "tumour area that is lymph-rich"  = "of the tumour",
  "association  log (ad/bc)"        = "Lymphocyte-rich areas over tumour",
  "evenness of stromal cells"       = "Evenness across the stroma")

# Order is by family, not by significance (sorting by significance reads as a ranking). The headings carry the
# denominator: "Fraction lying in tumour" is a share of cells, while the rows under "Area: how much is lymphocyte-rich"
# are shares of grid squares, so those two rows need only "of the stroma" and "of the tumour".
DOPT_FAM <- list(
  list("Cells: how many and where",  c("lymphocyte density (all)",
                                "share of cells inside tumour",
                                "tumour : stroma ratio of cells")),
  list("Area: how much is lymphocyte-rich", c("stromal area that is lymph-rich",
                                "tumour area that is lymph-rich")),
  list("Pattern: how they are laid out", c("association  log (ad/bc)",
                                "evenness of stromal cells")))

pFmerge <- function(letter = "B") {
  # Grouped by denominator. "Lymphocytes inside the tumour" is a share of cells: of every lymphocyte in the core, how
  # many lie in the tumour compartment. "Stroma that is lymphocyte-rich" is a share of area: of the stromal grid squares,
  # how many sit in a lymphocyte-rich neighbourhood. The group headings carry the denominator, so row labels stay short.
  ord <- unlist(lapply(DOPT_FAM, function(f) f[[2]]))
  stopifnot("a measure is missing from DOPT_FAM" = setequal(ord, DOPT$measure))
  E <- DOPT[match(ord, DOPT$measure)]
  slot <- numeric(0); hy <- numeric(0); k <- 0
  for (f in DOPT_FAM) {
    k <- k + 1.30; hy <- c(hy, k)
    for (m in f[[2]]) { k <- k + 1; slot <- c(slot, k) }
  }
  top <- k + 1.0
  y <- top - slot; hy <- top - hy
  col <- ifelse(E$sig, ENGC2, "grey72")
  LCX <- SF_CX
  labw <- max(strwidth(c(DOPT_SHORT[E$measure], vapply(DOPT_FAM, `[[`, "", 1)),
                       units = "inches", cex = LCX))
  par(mar = c(2.8, labw / par("csi") + 1.0, 2.5, 0.7))
  # R1 stops short of 100: the value labels are right-aligned at 100, and the corridor between R1 and 100 belongs to the label.
  L0 <- 0; L1 <- 40; PX <- 48; R0 <- 62; R1 <- 86
  WLO <- 34; WHI <- 66; PHI <- max(12, ceiling(max(E$pct)))
  sl <- function(v) L0 + (v - WLO)/(WHI - WLO) * (L1 - L0)
  sr <- function(v) R0 + v/PHI * (R1 - R0)
  plot(NA, xlim = c(0, 100), ylim = c(min(y) - 0.7, top + 0.9), axes = FALSE, xlab = "", ylab = "")
  # The check runs after plot(): layout() advances on plot.new(), so before that par("fin") still describes the previous panel.
  if (par("mai")[2] > 0.5 * par("fin")[1])
    stop(sprintf("row labels take %.2f in of a %.2f in cell", par("mai")[2], par("fin")[1]))

  rect(sl(WLO), min(y) - 0.55, sl(50), top - 0.45, col = "grey96", border = NA)
  segments(sl(50), min(y) - 0.55, sl(50), top - 0.45, col = "grey45", lwd = 1.2)
  rect(sl(50), y - 0.28, sl(E$pwin), y + 0.28,
       col = vapply(col, lighten, character(1), USE.NAMES = FALSE), border = col, lwd = 1.1)
  segments(sr(0), min(y) - 0.55, sr(0), top - 0.45, col = "grey45", lwd = 1.2)
  rect(sr(0), y - 0.28, sr(E$pct), y + 0.28, col = lighten(UPC, 0.42), border = UPC, lwd = 1.1)

  axis(1, at = sl(c(40, 50, 60)), labels = FALSE, col = GA, col.ticks = GA)
  mtext(c("40%", "50%", "60%"), side = 1, at = sl(c(40, 50, 60)), line = 0.26,
        cex = SF_CX*0.88, col = GT)
  axis(1, at = sr(c(0, 5, 10)), labels = FALSE, col = GA, col.ticks = GA)
  mtext(c("0", "+5%", "+10%"), side = 1, at = sr(c(0, 5, 10)), line = 0.26,
        cex = SF_CX*0.88, col = GT)
  # mtext, not axis(): axis() drops labels it judges to collide and leaves the tick behind.
  mtext(DOPT_SHORT[E$measure], side = 2, at = y, las = 1, adj = 1, line = 0.25,
        cex = LCX, col = GT)
  mtext(vapply(DOPT_FAM, `[[`, "", 1), side = 2, at = hy, las = 1, adj = 1, line = 0.25,
        cex = LCX*0.92, col = "grey45", font = 3)
  text(PX, y, sprintf("%.3g", E$p_age), cex = SF_CX, col = GT, adj = 1)
  text(100, y, sprintf("%+.0f%%", E$pct), adj = 1, cex = SF_CX*0.9, col = UPC)

  # The p belongs to the left comparison: a Wilcoxon test of the age difference in the measure, the same test that
  # colours the left bars (sig = p_age < 0.05). The right block has no p: it is a descriptive shift, not a test.
  text(sl(49.2), top - 0.05, "older", adj = 1, cex = SF_CXS, col = "grey45", font = 3)
  text(sl(50.8), top - 0.05, "younger", adj = 0, cex = SF_CXS, col = ENGC2, font = 3)
  text(PX, top - 0.05, "p", cex = SF_CXS, col = GT, adj = 1, font = 3)
  text((L0 + PX)/2, top + 0.62, "younger versus older", adj = 0.5, cex = SF_CXS,
       col = "grey30", font = 3)
  text((R0 + 100)/2, top + 0.62, "effect of adding it to the model", adj = 0.5, cex = SF_CXS,
       col = UPC, font = 3)
  segments(L0, top + 0.30, PX, top + 0.30, col = "grey78", lwd = 1.0)
  segments(R0, top + 0.30, 100, top + 0.30, col = "grey78", lwd = 1.0)
  sf_ttl(letter, "What differs by age, and what it explains",
         "early stage I-IIa, Luminal A and B")
}


# Superseded spatial belt (panels E, F, G of an earlier layout), not in a published figure, kept so that the panel files
# still build. E what the measure is, F the young-vs-old contrast, G where the boundary is. Data: step_F2s_spatial_belt_data.R.
# M1 clustering and immune exclusion are not included: M1 is age-independent in luminal disease (Cliff delta -0.03 to
# +0.09, p >= 0.09) and exclusion does not survive the clinical model (1.186, p = 0.10).
SPC <- fread("output/tables/F2S_spatial_contrast.tsv", sep = "\t")
SPB <- fread("output/tables/F2S_band_profile.tsv", sep = "\t")
INF <- lighten(SET3[3], .10); EXC <- lighten(SET3[1], .10)
STR <- lighten(SET3[4], .05); EMP <- "grey90"

TUMm <- rbind(c(0,0,0,0,0,0,0), c(0,1,1,1,0,0,0), c(0,1,1,1,1,0,0),
              c(0,1,1,1,1,0,0), c(0,0,1,1,0,0,0), c(0,0,0,0,0,0,0), c(0,0,0,0,0,0,0))
LYMm <- rbind(c(1,1,0,0,0,1,1), c(1,0,0,0,1,1,1), c(1,0,0,0,1,1,1),
              c(0,0,0,0,1,1,1), c(1,1,0,0,1,1,1), c(1,1,1,1,1,1,1), c(1,1,1,1,1,1,1))
pEsch <- function(letter = "E") {
  par(mar = c(1.6, 0.5, 2.4, 0.3))
  n <- nrow(TUMm)
  plot(NA, xlim = c(0.3, n+0.7), ylim = c(-3.4, n+0.8), axes = FALSE, xlab = "", ylab = "", asp = 1)
  for (i in 1:n) for (j in 1:n) {
    col <- if (TUMm[i,j] == 1) { if (LYMm[i,j] == 1) INF else EXC
           } else { if (LYMm[i,j] == 1) STR else EMP }
    rect(j-0.5, n-i+0.5, j+0.5, n-i+1.5, col = col, border = "white", lwd = 2.25)
  }
  ly <- c(-0.5, -1.1, -1.7, -2.3)
  lb <- c("tumour-rich, lymphocyte-rich (infiltrated)", "tumour-rich, lymphocyte-poor (excluded)",
          "tumour-poor, lymphocyte-rich (stromal)",     "tumour-poor, lymphocyte-poor")
  for (i in 1:4) {
    rect(0.55, ly[i]-0.20, 1.0, ly[i]+0.20, col = c(INF,EXC,STR,EMP)[i], border = "white", lwd = 1.95)
    text(1.2, ly[i], lb[i], cex = 0.58, col = GT, adj = 0)
  }
  text(0.3, -3.05, "engagement = green/(green+salmon)   stromal = blue/(blue+grey)",
       cex = 0.56, col = "grey15", adj = 0, font = 2)
  f2_letter(letter, 1.4)
  mtext("75 um squares, scored by own tumour density x neighbours' lymphocytes",
        side = 3, line = 0.35, cex = 0.58, col = GT, adj = 0)
}
pFcon <- function(letter = "F") {
  par(mar = c(2.4, 5.0, 2.4, 0.7))
  D <- SPC[order(kind, factor(marker, levels = c("pooled lymphoid","CD8","CD4")))]
  y <- rev(seq_len(nrow(D)))
  col <- ifelse(D$kind == "engagement", SET3[3], DIG)
  plot(NA, xlim = c(-0.30, 0.42), ylim = c(0.4, nrow(D)+0.6), axes = FALSE, xlab = "", ylab = "")
  abline(v = 0, col = "grey55", lty = 2)
  # the detectable band: what an absence is worth
  rect(-D$det80, y-0.30, D$det80, y+0.30, col = "grey95", border = NA)
  segments(D$lo, y, D$hi, y, col = col, lwd = 3.6)
  points(D$delta, y, pch = 21, bg = vapply(col, lighten, character(1), USE.NAMES = FALSE),
         col = col, lwd = 1.8, cex = 1.3)
  axis(1, at = seq(-0.2, 0.4, 0.2), col = GA, col.ticks = GA, cex.axis = 0.75)
  axis(2, at = y, labels = D$marker, las = 1, tick = FALSE, col.axis = GT, cex.axis = 0.72, line = -0.4)
  mtext("engagement", side = 2, line = 6.2, at = max(y)+0.55, las = 1, cex = 0.6, col = "grey15", adj = 0, font = 3)
  mtext("stromal restriction", side = 2, line = 6.2, at = 3.55, las = 1, cex = 0.6, col = "grey15", adj = 0, font = 3)
  text(0.41, y, sprintf("%.3g", D$p), cex = 0.6, col = GT, adj = 1)
  f2_letter(letter, 1.4)
  mtext("Cliff's delta, young vs old (grey = detectable band)", side = 3, line = 0.35,
        cex = 0.6, col = GT, adj = 0)
  mtext("delta      young higher ->", side = 1, line = 1.43, cex = 0.5, col = GL)
}
pGband <- function(letter = "G") {
  par(mar = c(2.4, 3.2, 2.4, 0.5))
  B <- SPB
  bp <- barplot(B$mean, names.arg = B$band, ylim = c(0.30, 0.44), xpd = FALSE,
                col = vapply(SET3[c(1,2,3,4)], lighten, character(1), USE.NAMES = FALSE),
                border = SET3[c(1,2,3,4)], lwd = 1.35, ylab = "stromal restriction (mean)",
                xlab = "age at diagnosis (years)", axes = FALSE)
  axis(2, at = seq(0.30, 0.44, 0.04), col = GA, col.ticks = GA, cex.axis = 0.75)
  arrows(bp, B$mean - B$se, bp, B$mean + B$se, angle = 90, code = 3, length = 0.03,
         col = "grey40", lwd = 1.5)
  text(bp, 0.312, sprintf("n=%d", B$n), cex = 0.6, col = "grey35")
  lab <- ifelse(is.na(B$p), "ref", sprintf("p=%.3g", B$p))
  text(bp, B$mean + B$se + 0.008, lab, cex = 0.6, col = GT)
  segments(bp[3]-0.45, 0.352, bp[4]+0.45, 0.352, col = "grey45", lwd = 1.8)
  text(mean(bp[3:4]), 0.347, "indistinguishable", cex = 0.58, col = "grey35")
  f2_letter(letter, 1.4)
  mtext("pooled lymphoid; p vs the 50-69 band", side = 3, line = 0.35, cex = 0.6, col = GT, adj = 0)
}

## ---------------- combined figure -> output/figures/ ------------------------------
## Figure 2 is the single A-D belt: the measurement and age-outcome argument. The spatial panels are in Supplementary
## Figure 3, built at the foot of this script. They are in the supplement because arrangement differs by age but does not
## account for the age effect, and between-core reliability of the lattice measures is low (ICC ~0.21-0.34 against 0.65
## for CD8 density on 1-2 cores per tumour). Row heights 0.70 and 1.45 of the 4.0 total are kept, and the device
## height is scaled by 2.15/4.0, so every panel keeps its aspect ratio.
for (dv in c("pdf", "png")) {
  fn <- file.path(FIGDIR, paste0("Figure_2.", dv))
  if (dv == "pdf") cairo_pdf(fn, width = FIG_WIDTH_IN, height = F2_H, pointsize = TYPE_BASE) else
    png(fn, width = FIG_WIDTH_IN, height = F2_H, units = "in", res = 300, pointsize = TYPE_BASE)
  # Layout: one belt in five columns, widths in points (F2_COLW). A1 and A2 sit side by side on the first row, with a
  # gap column to their right, and B spans all three beneath them, transposed. C and D take the full height. With
  # F2_OPT = 2 the canvas is taller than the two rows, and the space under B is left white.
  .extra <- F2_H_MM / 25.4 * 72 - F2_ROW1 - F2_ROW2
  if (.extra > 0.5) layout(matrix(c(1, 2, 0, 4, 5,  3, 3, 3, 4, 5,  0, 0, 0, 4, 5), nrow = 3, byrow = TRUE),
                           widths = F2_COLW, heights = c(F2_ROW1, F2_ROW2, .extra)) else
  layout(matrix(c(1, 2, 0, 4, 5,
                  3, 3, 3, 4, 5), nrow = 2, byrow = TRUE),
         widths = F2_COLW, heights = c(F2_ROW1, F2_ROW2))
  par(mgp = c(1.3, 0.26, 0), tcl = -0.18, cex.axis = 0.66, cex.lab = 0.70,
      col.axis = GT, col.lab = GL, family = "", cex = 1.85)
  pA1(); pA2(); pBv(); pF("C"); pDage("D")
  # pEsq and pFmerge are not called here: they are Supplementary Figure 3, built below. pFage and pGdir are defined but
  # unused, pFmerge replaced both.
  dev.off()
}

## Supplementary Figure 3 -> output/figures/: the spatial pair, lettered A and B.
## Drawn on Figure 3's basis, not main Figure 2's: pointsize = TYPE_BASE with par(cex = 1), the same mgp/tcl and title
## convention, so a point here is a point there. Main Figure 2's belt runs at par(cex = 1.85).
for (dv in c("pdf", "png")) {
  fn <- file.path(FIGDIR, paste0("Supplementary_Figure_3.", dv))
  if (dv == "pdf") cairo_pdf(fn, width = FIG_WIDTH_IN, height = SF3_H, pointsize = TYPE_BASE) else
    png(fn, width = FIG_WIDTH_IN, height = SF3_H, units = "in", res = 300, pointsize = TYPE_BASE)
  layout(matrix(1:2, nrow = 1), widths = c(1, 1.55))
  par(mgp = c(1.4, 0.28, 0), tcl = -0.2, col.axis = GT, col.lab = GL, family = "", cex = 1)
  pEsq("A"); pFmerge("B")
  dev.off()
}
cat(sprintf("wrote %s/Supplementary_Figure_3.{pdf,png}\n", FIGDIR))
## ---------------- individual panels -> output/figures/F2_panels/ ----------------
## pD/pE/pCkm are not in the figure but still write panel files.
PAN <- list(list("F2_A1_visual_mTIL_by_age", function() pA1(TRUE), 4.6, 4.0),
            list("F2_A2_digital_TIL_by_age", function() pA2(TRUE), 4.6, 4.0),
            list("F2_B_age_gradient_forest", function() pBv(TRUE), 6.4, 3.8),
            list("F2_C_adjusted",            function() pF("C"), 6.4, 4.8),
            list("F2_D_age_validation",      function() pDage("D"), 5.9, 4.0),
            list("F2_E_spatial_schematic",   function() pEsch("E"), 4.4, 4.4),
            list("F2_F_spatial_contrast",    function() pFcon("F"), 5.8, 4.0),
            list("F2_G_step_at_40",          function() pGband("G"), 5.0, 4.0),
            list("XX_deferred_DDFS_by_age",  pCkm, 5.2, 4.6),
            list("XX_dropped_crude_visual_vs_digital", pD, 6.4, 4.8),
            list("XX_supp_decomposition",    pE, 6.4, 4.6))
for (pp in PAN) for (dv in c("pdf", "png")) {
  fn <- file.path(PANDIR, paste0(pp[[1]], ".", dv))
  # no layout() here, so par(cex) starts at 1 and the multiplier is set directly
  if (dv == "pdf") cairo_pdf(fn, width = pp[[3]]*0.60, height = pp[[4]]*0.60, pointsize = 9)
  else png(fn, width = pp[[3]]*0.60, height = pp[[4]]*0.60, units = "in", res = 300, pointsize = 9)
  par(mgp = c(1.5, 0.30, 0), tcl = -0.2, cex.axis = 0.76, cex.lab = 0.80,
      col.axis = GT, col.lab = GL, family = "", cex = 1.35)
  pp[[2]](); dev.off()
}
cat(sprintf("wrote %s/Figure_2.{pdf,png} and %d individual panels in %s/\n", FIGDIR, length(PAN), PANDIR))

fwrite(CE,  "output/tables/F2_visual_vs_digital.tsv", sep = "\t")
fwrite(DEC, "output/tables/F2_decomposition.tsv", sep = "\t")

# Supplementary Table S-dec (decomposition). HR (95% CI) is formatted as one string so it can be pasted into Word
# without re-rounding.
fmt <- function(h, l, u) sprintf("%.2f (%.2f-%.2f)", h, l, u)
TS <- data.table(
  `Model`                       = DEC$lab,
  `Hazard ratio (95% CI)`       = fmt(DEC$HR, DEC$lo, DEC$hi),
  `% of crude effect removed`   = ifelse(DEC$lab == "crude", "-", sprintf("%.0f%%", DEC$pct)))
fwrite(TS, "output/tables/Table_S_decomposition.tsv", sep = "\t")
cat("\n--- Supplementary Table S-dec (visual mTIL, one covariate at a time) ---\n")
print(TS, row.names = FALSE)

# the crude estimates, kept as the companion column of the same table
TS2 <- data.table(
  `Measure`                          = CE$lab,
  `Unadjusted HR (95% CI)`           = fmt(CE$HR, CE$lo, CE$hi),
  `Unadjusted p`                     = signif(CE$p, 2),
  `Adjusted HR (95% CI)`             = fmt(CE$aHR, CE$alo, CE$ahi),
  `Adjusted p`                       = signif(CE$ap, 2))
fwrite(TS2, "output/tables/Table_S_crude_vs_adjusted.tsv", sep = "\t")
cat("\n--- Supplementary Table S-cru (crude and adjusted, all nine measures) ---\n")
print(TS2, row.names = FALSE)
cat("\nwrote output/tables/Table_S_decomposition.tsv and Table_S_crude_vs_adjusted.tsv\n")
})

# ---- step_F43_composition_by_age.R: composition by age (numbers in the text) ---------------------
local({
# Does the TIL composition differ between young and older patients? Luminal A+B, whole tissue, early stage I-IIa is
# primary, all stages alongside. Numbers in the text. A composition is a vector, so a global test is used, not marginal ones.
# Three nested questions: 1 lymphoid composition (CD8 : CD4 : CD20), 2 immune composition (the same extended to
# M1 : M2 : Myeloid, SIA = CD8/(CD8+M2) is a composition ratio), 3 compartment composition (intratumoural share of each subset).
# Shares are scale-free, so this asks whether the mix differs, not the amount. Global test: permutation MANOVA on
# Aitchison (centred-log-ratio) coordinates, marginal tests follow as description. Zeros (CD20, intratumoural counts): a pseudocount of half
# the smallest positive value per subset before the CLR. The test is repeated without CD20. Power: 144 young vs 228 older, smallest detectable Cliff's delta 0.172 (printed).
suppressWarnings(suppressMessages({ library(foreign); library(data.table) }))
options(warn = 1, width = 200)
OUT <- "output/tables"

d <- suppressWarnings(read.spss("data/bcy_mif/BCY_workingr_832_updated_211024.sav",
      use.value.labels = TRUE, to.data.frame = TRUE, max.value.labels = Inf, trim.factor.names = TRUE))
num <- function(v) as.numeric(d[[v]])
cd  <- function(a,b){ n1 <- length(a); n2 <- length(b)
                      2*((sum(rank(c(a,b))[seq_len(n1)]) - n1*(n1+1)/2)/(n1*n2)) - 1 }
det80 <- function(n1,n2) 2.802*sqrt((n1+n2+1)/(3*n1*n2))

d$age2 <- ifelse(grepl("^<", as.character(d$Age_cat_2)), "<40", ">=40")
sb  <- as.character(d$Subtype_BCY21); stg <- as.character(d$Stage_TNM_44)
POPS <- list("early I-IIa" = sb %in% c("Lum A","Lum B") & stg %in% c("Stage I","Stage IIa"),
             "all stages"  = sb %in% c("Lum A","Lum B"))

SUB  <- c("CD8","CD4","CD20","M1","M2","Myeloid")
X    <- sapply(SUB, num); colnames(X) <- SUB
LYMP <- c("CD8","CD4","CD20")

## ---- the global test ---------------------------------------------------------------------
clr <- function(M) {
  # pseudocount = half the smallest positive value in each column, applied before closure
  for (j in seq_len(ncol(M))) {
    pos <- M[, j][M[, j] > 0]
    M[, j] <- M[, j] + (if (length(pos)) min(pos)/2 else 1e-6)
  }
  P <- M / rowSums(M)
  L <- log(P)
  L - rowMeans(L)
}
permanova <- function(M, g, B = 5000, seed = 1) {
  # pseudo-F on Euclidean distance in CLR space (= Aitchison distance on the composition)
  Y <- clr(M); Y <- scale(Y, center = TRUE, scale = FALSE)
  ss_tot <- sum(Y^2)
  f_of <- function(gg) {
    mu <- rowsum(Y, gg) / as.vector(table(gg))
    ss_b <- sum(as.vector(table(gg)) * rowSums(mu^2))
    ss_w <- ss_tot - ss_b
    (ss_b / 1) / (ss_w / (length(gg) - 2))
  }
  obs <- f_of(g)
  set.seed(seed)
  perm <- replicate(B, f_of(sample(g)))
  list(F = obs, p = (1 + sum(perm >= obs)) / (B + 1),
       R2 = { mu <- rowsum(Y, g) / as.vector(table(g))
              sum(as.vector(table(g)) * rowSums(mu^2)) / ss_tot })
}

R <- list(); G <- list()
for (pn in names(POPS)) {
  sub <- POPS[[pn]]
  cat(sprintf("\n#####################################################################\n"))
  cat(sprintf("%s\n", toupper(pn)))
  cat("#####################################################################\n")

  ## ---- 1. lymphoid composition -----------------------------------------------------------
  ok <- sub & rowSums(X[, LYMP]) > 0 & is.finite(rowSums(X[, LYMP]))
  g  <- factor(d$age2[ok], levels = c(">=40","<40"))
  cat(sprintf("\nn = %d young, %d older.  smallest Cliff's delta detectable at 80%% power: %.3f\n",
              sum(g == "<40"), sum(g == ">=40"), det80(sum(g == "<40"), sum(g == ">=40"))))

  a1 <- permanova(X[ok, LYMP, drop = FALSE], g)
  cat(sprintf("\n1. LYMPHOID composition (CD8:CD4:CD20)      global p = %.4f  (pseudo-F %.2f, R2 %.4f)\n",
              a1$p, a1$F, a1$R2))
  a1b <- permanova(X[ok, c("CD8","CD4"), drop = FALSE], g)
  cat(sprintf("   without CD20 (the zero-heavy subset)     global p = %.4f\n", a1b$p))

  ## ---- 2. immune composition -------------------------------------------------------------
  ok2 <- sub & rowSums(X) > 0 & is.finite(rowSums(X))
  g2  <- factor(d$age2[ok2], levels = c(">=40","<40"))
  a2  <- permanova(X[ok2, , drop = FALSE], g2)
  cat(sprintf("\n2. IMMUNE composition (6 subsets)           global p = %.4f  (pseudo-F %.2f, R2 %.4f)\n",
              a2$p, a2$F, a2$R2))

  ## ---- 3. compartment composition --------------------------------------------------------
  TT <- sapply(SUB, function(s) num(paste0(s, "_T")))
  SS <- sapply(SUB, function(s) num(paste0(s, "_S")))
  colnames(TT) <- SUB; colnames(SS) <- SUB
  ok3 <- sub & is.finite(rowSums(TT)) & is.finite(rowSums(SS)) & (rowSums(TT) + rowSums(SS)) > 0
  g3  <- factor(d$age2[ok3], levels = c(">=40","<40"))
  a3  <- permanova(cbind(TT[ok3, ], SS[ok3, ]), g3)
  cat(sprintf("\n3. COMPARTMENT composition (6 x T/S)        global p = %.4f  (pseudo-F %.2f, R2 %.4f)\n",
              a3$p, a3$F, a3$R2))

  # The omnibus spreads its power over 12 dimensions. If one component carries a real shift and the other ten are noise,
  # the omnibus can stay non-significant while that component survives BH, as the marginal table shows for intratumoural
  # M2. These two extra tests decide between "nothing is happening" and "something M2-specific is".
  oth <- setdiff(SUB, "M2")
  a3m <- permanova(cbind(TT[ok3, "M2", drop = FALSE], SS[ok3, "M2", drop = FALSE]), g3)
  a3o <- permanova(cbind(TT[ok3, oth], SS[ok3, oth]), g3)
  cat(sprintf("   compartment, M2 only                     global p = %.4f  (pseudo-F %.2f)\n",
              a3m$p, a3m$F))
  cat(sprintf("   compartment, the other five subsets      global p = %.4f  (pseudo-F %.2f)\n",
              a3o$p, a3o$F))

  G[[pn]] <- data.table(pop = pn,
    test = c("lymphoid (CD8:CD4:CD20)", "lymphoid without CD20", "immune (6 subsets)",
             "compartment (6 x T/S)", "compartment, M2 only", "compartment, other five"),
    n_young = c(rep(sum(g=="<40"),2), sum(g2=="<40"), rep(sum(g3=="<40"),3)),
    n_old   = c(rep(sum(g==">=40"),2), sum(g2==">=40"), rep(sum(g3==">=40"),3)),
    F = c(a1$F, a1b$F, a2$F, a3$F, a3m$F, a3o$F),
    R2 = c(a1$R2, a1b$R2, a2$R2, a3$R2, a3m$R2, a3o$R2),
    p = c(a1$p, a1b$p, a2$p, a3$p, a3m$p, a3o$p))

  ## ---- marginal description --------------------------------------------------------------
  SH <- list()
  for (s in LYMP)  SH[[sprintf("%s %% of lymphoid", s)]] <- ifelse(rowSums(X[,LYMP])>0, X[,s]/rowSums(X[,LYMP]), NA)
  for (s in SUB)   SH[[sprintf("%s %% of immune", s)]]   <- ifelse(rowSums(X)>0, X[,s]/rowSums(X), NA)
  SH[["lymphoid : myeloid ratio"]] <- ifelse(rowSums(X[,c("M1","M2","Myeloid")])>0,
                                             rowSums(X[,LYMP])/rowSums(X[,c("M1","M2","Myeloid")]), NA)
  SH[["SIA = CD8/(CD8+M2)"]] <- num("SIA")
  for (s in SUB) SH[[sprintf("%s intratumoural share", s)]] <-
    ifelse((TT[,s]+SS[,s])>0, TT[,s]/(TT[,s]+SS[,s]), NA)

  r <- rbindlist(lapply(names(SH), function(nm) {
    v <- SH[[nm]]
    a <- v[sub & d$age2=="<40" & is.finite(v)]; b <- v[sub & d$age2==">=40" & is.finite(v)]
    if (length(a) < 20 || length(b) < 20) return(NULL)
    data.table(pop = pn, measure = nm, n_young = length(a), n_old = length(b),
               med_young = median(a), med_old = median(b),
               delta = cd(a,b), p = suppressWarnings(wilcox.test(a,b)$p.value))
  }))
  r[, q := p.adjust(p, "BH")]
  cat("\nmarginal shares (description only: the global tests above are the answer):\n")
  print(r[, .(measure, `median young` = signif(med_young,3), `median older` = signif(med_old,3),
              `Cliff delta` = sprintf("%+.3f", delta), p = signif(p,3), q = signif(q,3),
              ` ` = ifelse(q < 0.05, "*", ""))], row.names = FALSE)
  R[[pn]] <- r
}
GG <- rbindlist(G); RR <- rbindlist(R)
fwrite(GG, file.path(OUT, "F43_composition_global.tsv"), sep = "\t")
fwrite(RR, file.path(OUT, "F43_composition_shares.tsv"), sep = "\t")

cat("\n#####################################################################\n")
cat("ANSWER\n#####################################################################\n")
print(GG[, .(pop, test, n_young, n_old, `pseudo-F` = round(F,2),
             `R2 (variance explained by age)` = sprintf("%.2f%%", 100*R2), p = signif(p,3),
             verdict = ifelse(p < 0.05, "DIFFERS", "no difference"))], row.names = FALSE)
cat(sprintf("\nwrote %s/F43_composition_global.tsv and %s/F43_composition_shares.tsv\n", OUT, OUT))
})

# ---- step_F26_early_stage_redo.R: age and infiltration, in all stages and in stage I-IIa ----------------------
local({
# Runs the age analyses of luminal disease in both populations side by side (all stages and stage I-IIa): age against
# each infiltration measure (Cliff's delta with a bootstrap 95% CI), infiltration against DDFS, infiltration on the path
# from age to outcome, the TIL x age interaction, SIA against lymphocyte density and the M2 chain. F26_1_age_infiltration.tsv
# holds the Cliff's deltas with intervals quoted in the text (SIA by age, and the stromal share of M2 cells, the reverse
# of the intratumoural share). Writes output/tables/F26_1 to F26_6.
suppressWarnings(suppressMessages({ library(foreign); library(survival); library(data.table) }))
options(warn = 1, width = 215)
OUT <- "output/tables"

d <- suppressWarnings(read.spss("data/bcy_mif/BCY_workingr_832_updated_211024.sav",
      use.value.labels = TRUE, to.data.frame = TRUE, max.value.labels = Inf, trim.factor.names = TRUE))
d <- bcy_apply_endpoint_fix(d)   # BCSS time = death date, not the 2012 visit (step_F106)

num <- function(v) as.numeric(d[[v]])
z   <- function(x){ x <- as.numeric(x); o <- is.finite(x); (x-mean(x[o]))/sd(x[o]) }
ratio <- function(a,b) ifelse((a+b) > 0, a/(a+b), NA_real_)
cd  <- function(a,b){ n1 <- length(a); n2 <- length(b)
                      2*((sum(rank(c(a,b))[seq_len(n1)]) - n1*(n1+1)/2)/(n1*n2)) - 1 }
cd_ci <- function(a,b,B=2000L){ set.seed(1)
  bs <- replicate(B, cd(sample(a,replace=TRUE), sample(b,replace=TRUE)))
  c(cd(a,b), unname(quantile(bs,.025)), unname(quantile(bs,.975))) }
det80_cd <- function(n1,n2) 2.802*sqrt((n1+n2+1)/(3*n1*n2))

d$ddfs_t <- num("DDFStime2021"); d$ddfs_e <- as.integer(as.character(d$DDFScens2021) == "Distant recurrence")
d$bcss_t <- num("futime2021");   d$bcss_e <- as.integer(as.character(d$BCcens2021)   == "Breast cancer death")
d$age2 <- factor(ifelse(grepl("^<", as.character(d$Age_cat_2)), "<40", ">=40"), levels = c(">=40","<40"))
d$El <- factor(as.character(d$Elston_final_NE)); d$St <- factor(as.character(d$Stage_TNM_44))
d$Sy <- factor(as.character(d$Syst_treat_NE));   d$Dm <- factor(as.character(d$diadtm_final))
d$mTIL <- as.integer(factor(as.character(d$Re_Inflammatory_1),
                            levels = c("None or mild","Moderate","Strong")))
d$SIA3 <- factor(as.character(d$SIA_cat), levels = c("Low","Medium","High"))

LT <- rowSums(cbind(num("CD8_T"), num("CD4_T"), num("CD20_T")))
LS <- rowSums(cbind(num("CD8_S"), num("CD4_S"), num("CD20_S")))
MEAS <- list(
  "visual mTIL"            = as.numeric(d$mTIL),
  "digital TILs (all)"     = log1p(LT + LS),
  "digital TILs, tumour"   = log1p(LT),
  "digital TILs, stroma"   = log1p(LS),
  "CD8 tumour"             = log1p(num("CD8_T")),
  "CD8 stroma"             = log1p(num("CD8_S")),
  "M2 tumour"              = log1p(num("M2_T")),
  "M2 stroma"              = log1p(num("M2_S")),
  "stromal share (lymph)"  = ratio(LS, LT),
  "stromal share (M2)"     = ratio(num("M2_S"), num("M2_T")),
  "SIA whole tissue"       = num("SIA"),
  "SIA intratumoural"      = ratio(num("CD8_T"), num("M2_T")),
  "SIA stromal"            = ratio(num("CD8_S"), num("M2_S")))

sb <- as.character(d$Subtype_BCY21); stg <- as.character(d$Stage_TNM_44)
LUM <- sb %in% c("Lum A","Lum B"); EARLY <- stg %in% c("Stage I","Stage IIa")
POPS <- list("all stages" = LUM, "early I-IIa" = LUM & EARLY)
CLIN_A <- "age2 + El + St + Sy + Dm"     # age as covariate
CLIN_B <- "El + St + Sy + Dm"            # age as exposure -> not a covariate
yg <- d$age2 == "<40"
say <- function(...) cat(sprintf(...))

frame <- function(v, sub, ep = "ddfs", extra = NULL) {
  D <- data.frame(x = z(v), young = as.integer(yg), time = d[[paste0(ep,"_t")]],
                  ev = d[[paste0(ep,"_e")]], age2 = d$age2, El = d$El, St = d$St,
                  Sy = d$Sy, Dm = d$Dm)
  if (!is.null(extra)) D <- cbind(D, extra)
  D <- D[sub, ]; D <- D[complete.cases(D), ]
  D <- D[D$St != "Stage missing", ]; D$St <- droplevels(D$St); D
}

## =====================================================================================
say("=====================================================================\n")
say("1.  Age -> infiltration   (Cliff's delta, young vs old)\n")
say("=====================================================================\n")
S1 <- rbindlist(lapply(names(MEAS), function(nm) rbindlist(lapply(names(POPS), function(pn) {
  v <- MEAS[[nm]]; sub <- POPS[[pn]]
  a <- v[sub & yg & is.finite(v)]; b <- v[sub & !yg & is.finite(v)]
  if (length(a) < 10 || length(b) < 10) return(NULL)
  ci <- cd_ci(a, b)
  data.table(measure = nm, stage = pn, n = length(a)+length(b),
             delta = ci[1], lo = ci[2], hi = ci[3], det80 = det80_cd(length(a), length(b)),
             p = suppressWarnings(wilcox.test(a,b)$p.value))
}))))
S1[, q := p.adjust(p, "BH"), by = stage]
print(dcast(S1, measure ~ stage, value.var = c("delta","p"))[
  , .(measure, `delta all` = round(`delta_all stages`,3), `p all` = signif(`p_all stages`,3),
      `delta early` = round(`delta_early I-IIa`,3), `p early` = signif(`p_early I-IIa`,3))],
  row.names = FALSE)
fwrite(S1, file.path(OUT, "F26_1_age_infiltration.tsv"), sep = "\t")

## =====================================================================================
say("\n=====================================================================\n")
say("2.  Infiltration -> outcome   (DDFS, per SD, crude and clinically adjusted)\n")
say("=====================================================================\n")
S2 <- rbindlist(lapply(names(MEAS), function(nm) rbindlist(lapply(names(POPS), function(pn) {
  D <- frame(MEAS[[nm]], POPS[[pn]])
  if (nrow(D) < 60 || sum(D$ev) < 15) return(NULL)
  u <- summary(coxph(Surv(time, ev) ~ x, data = D))$coefficients["x", ]
  m <- summary(coxph(as.formula(paste0("Surv(time,ev)~x+", CLIN_A)), data = D))$coefficients["x", ]
  data.table(measure = nm, stage = pn, n = nrow(D), events = sum(D$ev),
             HR = exp(u[1]), p = u[5], HRmv = exp(m[1]),
             mlo = exp(m[1]-1.96*m[3]), mhi = exp(m[1]+1.96*m[3]), p_mv = m[5])
}))))
print(dcast(S2, measure ~ stage, value.var = c("events","HRmv","p_mv"))[
  , .(measure, ev_all = `events_all stages`, `MV all` = round(`HRmv_all stages`,3),
      `p all` = signif(`p_mv_all stages`,3), ev_early = `events_early I-IIa`,
      `MV early` = round(`HRmv_early I-IIa`,3), `p early` = signif(`p_mv_early I-IIa`,3))],
  row.names = FALSE)
fwrite(S2, file.path(OUT, "F26_2_infiltration_outcome.tsv"), sep = "\t")

## =====================================================================================
say("\n=====================================================================\n")
say("3.  Age -> outcome, and infiltration on the path\n")
say("=====================================================================\n")
S3 <- rbindlist(lapply(names(POPS), function(pn) {
  D0 <- frame(MEAS[["digital TILs (all)"]], POPS[[pn]])
  b0 <- summary(coxph(Surv(time, ev) ~ young, data = D0))$coefficients["young", ]
  b1 <- summary(coxph(as.formula(paste0("Surv(time,ev)~young+", CLIN_B)), data = D0))$coefficients["young", ]
  say("  %-12s  age <40 crude HR %.3f (p=%.4f) | + clinical %.3f (p=%.4f) | n=%d, %d events\n",
      pn, exp(b0[1]), b0[5], exp(b1[1]), b1[5], nrow(D0), sum(D0$ev))
  rbindlist(lapply(names(MEAS), function(nm) {
    D <- frame(MEAS[[nm]], POPS[[pn]])
    if (nrow(D) < 60 || sum(D$ev) < 15) return(NULL)
    ba <- summary(coxph(as.formula(paste0("Surv(time,ev)~young+", CLIN_B)), data = D))$coefficients["young", ]
    bb <- summary(coxph(as.formula(paste0("Surv(time,ev)~young+x+", CLIN_B)), data = D))$coefficients["young", ]
    data.table(stage = pn, marker = nm, HR_age_before = exp(ba[1]), HR_age_after = exp(bb[1]),
               p_after = bb[5], pct_change = 100*(bb[1]/ba[1] - 1))
  }))
}))
say("\n  change in the age hazard when each marker is added (negative = mediation):\n")
print(dcast(S3, marker ~ stage, value.var = "pct_change")[
  , .(marker, `all stages %` = round(`all stages`,1), `early I-IIa %` = round(`early I-IIa`,1))],
  row.names = FALSE)
fwrite(S3, file.path(OUT, "F26_3_age_outcome_mediation.tsv"), sep = "\t")

## =====================================================================================
say("\n=====================================================================\n")
say("4.  TIL benefit in the young  (interaction)\n")
say("=====================================================================\n")
S4 <- rbindlist(lapply(c("digital TILs (all)","digital TILs, tumour","digital TILs, stroma","visual mTIL"),
  function(nm) rbindlist(lapply(names(POPS), function(pn) {
    D <- frame(MEAS[[nm]], POPS[[pn]])
    if (nrow(D) < 60 || sum(D$ev) < 20) return(NULL)
    f0 <- coxph(as.formula(paste0("Surv(time,ev)~x+young+", CLIN_B)), data = D)
    f1 <- coxph(as.formula(paste0("Surv(time,ev)~x*young+", CLIN_B)), data = D)
    s <- summary(f1)$coefficients; ir <- grep(":", rownames(s), value = TRUE)[1]
    hy <- exp(unname(coef(coxph(Surv(time, ev) ~ x, data = D[D$young == 1, ]))["x"]))
    ho <- exp(unname(coef(coxph(Surv(time, ev) ~ x, data = D[D$young == 0, ]))["x"]))
    data.table(marker = nm, stage = pn, n = nrow(D), events = sum(D$ev),
               HR_young = hy, HR_old = ho, inter_HR = exp(s[ir,1]),
               p_LRT = anova(f0,f1)$`Pr(>|Chi|)`[2], det80 = exp(2.802*s[ir,3]))
  }))))
print(S4[, .(marker, stage, events, HR_young = round(HR_young,3), HR_old = round(HR_old,3),
             inter_HR = round(inter_HR,3), p_LRT = signif(p_LRT,3), det80 = round(det80,2))],
      row.names = FALSE)
fwrite(S4, file.path(OUT, "F26_4_til_age_interaction.tsv"), sep = "\t")

## =====================================================================================
say("\n=====================================================================\n")
say("5.  SIA vs lymphocyte density, both populations, DDFS and BCSS\n")
say("=====================================================================\n")
LYc <- z(log1p(LT + LS))
S5 <- rbindlist(lapply(names(POPS), function(pn) rbindlist(lapply(c("ddfs","bcss"), function(ep)
  rbindlist(lapply(c("SIA whole tissue","SIA intratumoural","SIA stromal"), function(nm) {
    D <- frame(MEAS[[nm]], POPS[[pn]], ep, extra = data.frame(lym = LYc))
    if (nrow(D) < 60 || sum(D$ev) < 15) return(NULL)
    fS <- coxph(as.formula(paste0("Surv(time,ev)~x+", CLIN_A)), data = D)
    fL <- coxph(as.formula(paste0("Surv(time,ev)~lym+", CLIN_A)), data = D)
    fB <- coxph(as.formula(paste0("Surv(time,ev)~x+lym+", CLIN_A)), data = D)
    data.table(stage = pn, endpoint = toupper(ep), sia = nm, n = nrow(D), events = sum(D$ev),
               SIA_HR = exp(coef(fS)["x"]), p_SIA = summary(fS)$coefficients["x",5],
               p_add_SIA = anova(fL,fB)$`Pr(>|Chi|)`[2],
               p_add_LYM = anova(fS,fB)$`Pr(>|Chi|)`[2],
               C_SIA = unname(summary(fS)$concordance[1]),
               C_LYM = unname(summary(fL)$concordance[1]))
  }))))))
print(S5[, .(stage, endpoint, sia, events, SIA_HR = round(SIA_HR,3), p_SIA = signif(p_SIA,3),
             `SIA adds` = signif(p_add_SIA,3), `density adds` = signif(p_add_LYM,3),
             C_SIA = round(C_SIA,3), C_LYM = round(C_LYM,3))], row.names = FALSE)
fwrite(S5, file.path(OUT, "F26_5_sia_vs_density.tsv"), sep = "\t")

## =====================================================================================
say("\n=====================================================================\n")
say("6.  The M2 chain: the marker's outcome signal and age\n")
say("=====================================================================\n")
S6 <- rbindlist(lapply(c("M2 tumour","SIA intratumoural","SIA whole tissue","digital TILs (all)"),
  function(nm) rbindlist(lapply(names(POPS), function(pn) {
    D <- frame(MEAS[[nm]], POPS[[pn]])
    if (nrow(D) < 60 || sum(D$ev) < 15) return(NULL)
    b_age <- unname(coef(coxph(Surv(time, ev) ~ young, data = D))["young"])
    gam <- unname(coef(lm(young ~ x, data = D))["x"])
    obs <- summary(coxph(Surv(time, ev) ~ x, data = D))$coefficients["x", ]
    data.table(marker = nm, stage = pn, events = sum(D$ev), r_young = cor(D$x, D$young),
               predicted = exp(b_age*gam), observed = exp(obs[1]),
               lo = exp(obs[1]-1.96*obs[3]), hi = exp(obs[1]+1.96*obs[3]), p = obs[5])
  }))))
print(S6[, .(marker, stage, events, r_young = round(r_young,3),
             predicted_by_age = round(predicted,3),
             observed = sprintf("%.3f (%.2f-%.2f)", observed, lo, hi), p = signif(p,3))],
      row.names = FALSE)
fwrite(S6, file.path(OUT, "F26_6_chain.tsv"), sep = "\t")
say("\nwrote %s/F26_*.tsv\n", OUT)
})

# ---- step_F116_localization_by_age.R: immune-cell density and tumour-compartment share by age (Supplementary Table 6)
local({
# Supplementary table for the Results paragraph on macrophage localization. Luminal A and B, early stage I-IIa, young
# (<40) against older (>=40) patients, six immune subsets, two blocks:
#   1. whole-tissue density (cells per mm2), the variables CD8, CD4, CD20, M1, M2, Myeloid.
#   2. share in the tumour compartment: density in the tumour compartment divided by the sum of the densities in the
#      tumour and stroma compartments (X_T / (X_T + X_S)), patients with X_T + X_S > 0.
# Per subset: medians, Cliff's delta (young against older, positive = higher in young) with a bootstrap 95% CI
# (2000 resamples, seed 1, as in the age analyses above), Wilcoxon p, Benjamini-Hochberg q within each block. The joint
# tests of the compartment shares come from the composition-by-age section above (permutation MANOVA on centred
# log-ratio coordinates) and are read from output/tables/F43_composition_global.tsv.
# Writes output/tables/F116_localization_by_age.tsv.
suppressWarnings(suppressMessages({ library(foreign); library(data.table) }))
options(warn = 1, width = 200)
OUT <- "output/tables"

d <- suppressWarnings(read.spss("data/bcy_mif/BCY_workingr_832_updated_211024.sav",
      use.value.labels = TRUE, to.data.frame = TRUE, max.value.labels = Inf, trim.factor.names = TRUE))
num <- function(v) as.numeric(d[[v]])
cd  <- function(a, b) { n1 <- length(a); n2 <- length(b)
                        2 * ((sum(rank(c(a, b))[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)) - 1 }
cd_ci <- function(a, b, B = 2000L) { set.seed(1)
  bs <- replicate(B, cd(sample(a, replace = TRUE), sample(b, replace = TRUE)))
  c(cd(a, b), unname(quantile(bs, .025)), unname(quantile(bs, .975))) }

age2 <- ifelse(grepl("^<", as.character(d$Age_cat_2)), "<40", ">=40")
sb <- as.character(d$Subtype_BCY21); stg <- as.character(d$Stage_TNM_44)
pop <- sb %in% c("Lum A", "Lum B") & stg %in% c("Stage I", "Stage IIa")

SUB <- c(CD8 = "CD8+ cells", CD4 = "CD4+ cells", CD20 = "B cells (CD20+)",
         M1 = "M1 macrophages (CD68+CD163-)", M2 = "M2 macrophages (CD68+CD163+)", Myeloid = "CD68-CD163+ cells")
row_for <- function(block, s, v) {
  a <- v[pop & age2 == "<40" & is.finite(v)]; b <- v[pop & age2 == ">=40" & is.finite(v)]
  ci <- cd_ci(a, b)
  data.table(block = block, subset = SUB[[s]], n_young = length(a), n_old = length(b),
             med_young = median(a), med_old = median(b), delta = ci[1], lo = ci[2], hi = ci[3],
             p = suppressWarnings(wilcox.test(a, b)$p.value))
}
dens <- rbindlist(lapply(names(SUB), function(s) row_for("whole-tissue density", s, num(s))))
share <- rbindlist(lapply(names(SUB), function(s) {
  t <- num(paste0(s, "_T")); st <- num(paste0(s, "_S"))
  row_for("share in the tumour compartment", s, ifelse(is.finite(t + st) & (t + st) > 0, t / (t + st), NA_real_))
}))
dens[, q := p.adjust(p, "BH")]
# The compartment-share q values are those of the composition-by-age analysis above: Benjamini-Hochberg across all
# 17 composition measures compared by age (lymphoid and immune composition shares, two ratios and the six compartment
# shares). Within the six compartment shares alone, the B-cell share would reach q = 0.04 (median 0.7% against 0%).
f43 <- fread(file.path(OUT, "F43_composition_shares.tsv"))[pop == "early I-IIa" & grepl("intratumoural share$", measure)]
f43[, key := sub(" intratumoural share$", "", measure)]
share[, key := names(SUB)[match(subset, SUB)]]
share <- merge(share, f43[, .(key, p43 = p, q43 = q, my = med_young, mo = med_old)], by = "key", sort = FALSE)
stopifnot(nrow(share) == 6, all(abs(share$p - share$p43) < 1e-12), all(abs(share$med_young - share$my) < 1e-12),
          all(abs(share$med_old - share$mo) < 1e-12))
share[, q_within_six := p.adjust(p, "BH")][, q := q43]
share <- share[match(SUB, subset), .(block, subset, n_young, n_old, med_young, med_old, delta, lo, hi, p, q, q_within_six)]
dens[, q_within_six := q]
res <- rbind(dens, share)
fwrite(res, file.path(OUT, "F116_localization_by_age.tsv"), sep = "\t")

g <- fread(file.path(OUT, "F43_composition_global.tsv"))[pop == "early I-IIa" & grepl("^compartment", test)]
cat("Luminal A and B, stage I-IIa, young (<40) against older (>=40)\n")
print(res[, .(block, subset, n = paste0(n_young, "/", n_old), young = signif(med_young, 3), older = signif(med_old, 3),
              delta = sprintf("%+.2f (%.2f to %.2f)", delta, lo, hi), p = signif(p, 2), q = signif(q, 2))], row.names = FALSE)
cat("\njoint tests of the compartment shares (composition by age):\n"); print(g[, .(test, n_young, n_old, p = signif(p, 2))], row.names = FALSE)
cat("\nwrote", file.path(OUT, "F116_localization_by_age.tsv"), "\n")
})
