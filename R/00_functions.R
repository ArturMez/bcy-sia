# 00_functions.R
# Shared functions and constants, sourced by every other script: the figure palette and type-size rules,
# the BCY endpoint definitions (distant disease-free survival and breast cancer-specific survival, with the
# corrected event times), and the loaders for the three external transcriptomic cohorts (METABRIC, TCGA-BRCA,
# SCAN-B). All scripts run from the repository root, read inputs from ./data/ and write to ./output/.
# Merged from three files: figure_palette.R, lib_bcy_endpoints.R and lib_external_cohorts.R (see the
# section banners below). Default file paths are relative to the repository root.

# ====================================================================================================
# from figure_palette.R
# ====================================================================================================
# Figure palette and type scale for the manuscript figures.
#
# Every figure script sources this file. Colours and sizes are defined here only.
# Figure 1 panels C, D and F use IMMUNE_COLORS, SUBTYPE_COLORS gives one subtype palette to all panels.

# --- immune markers -------------------------------------------------------------
# These are the fills used in Figure 1 panels C, D and F.
IMMUNE_COLORS <- c(
  CD4     = "#8DD3C7",
  CD8     = "#FFFFB3",
  CD20    = "#BEBADA",
  M1      = "#FB8072",
  M2      = "#80B1D3",
  Myeloid = "#FDB462"
)

# Darker companions, for when a pale fill will not read as a line, point outline,
# text label or confidence interval.
IMMUNE_COLORS_DARK <- c(
  CD4     = "#2E9D89",
  CD8     = "#C49A00",
  CD20    = "#7568A8",
  M1      = "#C95549",
  M2      = "#4F88B6",
  Myeloid = "#C77820"
)

# --- molecular subtypes ---------------------------------------------------------
# One pastel palette. IMMUNE_COLORS above are ColorBrewer Set3 slots 1-6, subtypes are Set3 slots 7-12,
# the same family and lightness. Markers and subtypes never share a panel, so near hues across the two
# sets cannot be confused. Names match Subtype_BCY21 in data/spatial/bcy_spatial_clinical.tsv exactly.
SUBTYPE_COLORS <- c(
  "Lum A"        = "#B3DE69",   # Set3 7  light green
  "Lum B"        = "#BC80BD",   # Set3 10 light violet
  "Lum Her2"     = "#CCEBC5",   # Set3 11 mint
  "Her2 exp"     = "#FCCDE5",   # Set3 8  pink
  "Triple neg"   = "#FFED6F",   # Set3 12 light yellow
  "Unclassified" = "#D9D9D9"    # Set3 9  grey
)

# Plot order: luminal first, then non-luminal, unclassified last. Use for legends,
# pie slice order and KM strata order so every panel lists subtypes identically.
SUBTYPE_ORDER <- c("Lum A", "Lum B", "Lum Her2", "Her2 exp", "Triple neg", "Unclassified")

# --- immune clusters (Figure 1 G/H) ---------------------------------------------
# Keys are the labels the published figure prints, which are hierarchical: the dendrogram splits 443/389
# at k=2, the 389 arm is cluster "2", and the 443 arm subdivides into 1.1, 1.2 and 1.3. The text refers
# to them by these labels, so they must not be renumbered. Produced by R/11_Figure1_clusters_and_numbers.R.
# Pastel and semantic: each cluster takes the hue of what defines it. Set3 1-6 are free here because
# panel G names its markers as row labels, not by colour.
CLUSTER_COLORS <- c(
  "1.2" = "#8DD3C7",   # immune inflamed     lymphoid teal,  n = 126, best DDFS
  "1.1" = "#BEBADA",   # mixed               violet,         n = 192
  "1.3" = "#FDB462",   # macrophage/myeloid  myeloid orange, n = 125, worst DDFS
  "2"   = "#F0F0F0"    # immune desert       near-white,     n = 389
)
CLUSTER_NAMES <- c(
  "1.1" = "Mixed", "1.2" = "Immune inflamed",
  "1.3" = "Macrophage/myeloid", "2" = "Immune desert"
)
# Plot order follows the published panel H legend: best to worst DDFS.
CLUSTER_ORDER <- c("1.2", "1.1", "2", "1.3")

# --- SIA ------------------------------------------------------------------------
# Pastel, in the Set3 register like everything else. SIA must differ from all six
# markers because Figure 1F plots SIA and M1 in the same volcano, violet is the one
# Set3 hue no marker uses. Tertiles read salmon -> orange -> teal, worst to best.
SIA_COLOR <- "#BC80BD"
SIA_TERTILE_COLORS <- c(
  Low    = "#FB8072",
  Medium = "#FDB462",
  High   = "#8DD3C7"
)
# Proliferation / Ki67, wherever it is plotted against SIA (Figure 4C, 4D).
PROLIF_COLOR <- "#B3DE69"
# Ink for callout text and reference points. Not a data colour.
INK_ACCENT <- "#4A4A6A"

# --- diverging ramp (Figure 1 G heatmap) ----------------------------------------
# Anchored on the two subtype endpoints rather than pure blue and pure red, so the
# heatmap belongs to the same family. Midpoint is off-white, never a hue.
HEATMAP_LOW  <- "#6A6AF5"   # Figure 1 panel G ramp
HEATMAP_MID  <- "#FFFFFF"
HEATMAP_HIGH <- "#FF7575"   # Figure 1 panel G ramp
heatmap_ramp <- function(n = 101) {
  grDevices::colorRampPalette(c(HEATMAP_LOW, HEATMAP_MID, HEATMAP_HIGH))(n)
}

# --- neutrals -------------------------------------------------------------------
GREY_AXIS <- "grey70"   # axis lines, ticks, gridlines
GREY_TEXT <- "grey25"   # labels and titles
GREY_SUB  <- "grey45"   # subtitle line under a panel title
GREY_FILL <- "#D9D9D9"  # "other"/reference fill

# --- canvas ---------------------------------------------------------------------
# Every figure is drawn at its final printed width, so nothing is scaled at submission and a point is
# a point. 180 mm is the standard double-column width.
FIG_WIDTH_IN  <- 180 / 25.4   # 7.087 in  = 180 mm, double column
FIG_WIDTH_1C  <-  88 / 25.4   # 3.465 in  =  88 mm, single column

# --- type scale -----------------------------------------------------------------
# True printed sizes at FIG_WIDTH_IN. Nothing below TYPE_FLOOR is used.
# Elsevier's lettering rule: at final printed size normal text is at least 7 pt, and true subscripts and
# superscripts at least 6 pt. Canvases are drawn at final width (FIG_WIDTH_IN), so a point here is a printed point.
TYPE <- c(
  panel_letter = 9.0,
  panel_title  = 8.0,
  subtitle     = 7.0,
  axis_title   = 7.0,
  tick         = 7.0,
  annot        = 7.0
)
TYPE_FLOOR <- 7.0
TYPE_FLOOR_SCRIPT <- 6.0   # true sub/superscripts only (Elsevier: 6 pt)

# Open the device with pointsize = TYPE_BASE, cex_for() then returns the multiplier
# that lands on the requested point size.
# TYPE_BASE must be a real point size, not 1. par(mar) is measured in lines of text, so a pointsize
# of 1 collapses every margin to about 1 pt and panels do not get a usable plot region.
TYPE_BASE <- 7
cex_for <- function(role) {
  if (!role %in% names(TYPE)) stop("unknown type role: ", role)
  s <- unname(TYPE[[role]])
  if (s < TYPE_FLOOR) stop("type role ", role, " is below TYPE_FLOOR")
  s / TYPE_BASE
}

# --- letter-spacing check --------------------------------------------------------------
# Some R builds place every glyph at a position rounded to a whole point (cairo with Pango). Then 5 pt
# text comes out 5-6% too wide, and letters collide or drift apart. Builds with cairo and FreeType
# without Pango place letters exactly. The check does not look at library names. It asks the graphics
# device itself: a string measured at 5 pt must be one tenth as wide as the same string at 50 pt.
# Figure sections stop before drawing if this R build rounds letter positions (see README, Software
# environment).
assert_true_letter_spacing <- function() {
  f <- tempfile(fileext = ".pdf"); cur <- grDevices::dev.cur()
  grDevices::cairo_pdf(f, width = 4, height = 2, pointsize = TYPE_BASE)
  on.exit({ grDevices::dev.off(); unlink(f); if (cur > 1) grDevices::dev.set(cur) }, add = TRUE)
  graphics::par(mar = c(0, 0, 0, 0)); graphics::plot.new()
  s <- "immunofluorescence distant disease-free illness"
  small <- graphics::strwidth(s, units = "inches", cex = 5 / TYPE_BASE)
  big   <- graphics::strwidth(s, units = "inches", cex = 50 / TYPE_BASE) / 10
  if (abs(small / big - 1) > 0.02)
    stop(sprintf(paste0("this R rounds letter positions (5 pt text is %.1f%% off its true width). ",
                        "Run the figure scripts with /opt/homebrew/bin/Rscript."), 100 * (small / big - 1)))
  invisible(TRUE)
}

# Check: a figure script that sets a size by hand should still not go under the
# floor. Call from a script when computing a size dynamically.
check_type <- function(pt, what = "text") {
  if (pt < TYPE_FLOOR) stop(sprintf("%s at %.1fpt is below the %.1fpt floor", what, pt, TYPE_FLOOR))
  invisible(pt)
}

# ====================================================================================================
# from lib_bcy_endpoints.R
# ====================================================================================================
# bcy_apply_endpoint_fix(): applies the corrected endpoint times to the BCY working frame. Call it
# right after read.spss() of BCY_workingr_832_updated_211024.sav, or read the cohort with
# bcy_read_sav() below, which does both:
#     source("R/00_functions.R")
#     d <- bcy_apply_endpoint_fix(d)
# What it does (the evidence is in R/02_endpoints_and_tcga_hne.R):
#   * Replaces futime2021 by the corrected time to death for the patients whose futime2021 is not
#     the time to death: the 196 dead at the 2012 review (their futime2021 ran from diagnosis to
#     the 2012 visit. The death date is EOFU) and 9 of the 59 deaths found in 2021. All other
#     patients are unchanged. The original is kept in futime2021_orig.
#   * Also censors DDFS at death for the 27 patients who died of other causes before 2012 and were
#     censored at the 2012 visit. This is on by default, set BCY_FIX_DDFS=0 in the environment to
#     turn it off. It changes censoring time only, no event time and no event count.
# A script that reads the .sav without calling this function gets the uncorrected times, so scripts
# read the cohort through bcy_read_sav().
# The patch is keyed by AnnUnit, which is unique in the 832 file. The function stops unless the frame
# is exactly the 832-patient frame with every AnnUnit matched, and it prints one banner line so every
# log shows whether the DDFS correction was active.
# Resolve the DDFS regime: TRUE unless the environment turns it off. An explicit
# argument at the call site always wins over both.
bcy_fix_ddfs_default <- function() {
  v <- tolower(trimws(Sys.getenv("BCY_FIX_DDFS", unset = "")))
  if (v %in% c("0", "false", "off", "no")) FALSE else TRUE
}

bcy_apply_endpoint_fix <- function(d, fix_ddfs = bcy_fix_ddfs_default(),
                                   patch = "data/bcy_mif/BCY_endpoint_time_patch.tsv") {
  P <- utils::read.delim(patch, check.names = FALSE)
  if (nrow(d) != 832L || !"AnnUnit" %in% names(d)) stop("bcy_apply_endpoint_fix: expected the 832-patient BCY frame with AnnUnit")
  if (nrow(P) != 832L || any(duplicated(P$AnnUnit))) stop("bcy_apply_endpoint_fix: patch table is not 832 unique AnnUnit rows")
  m <- match(as.numeric(d$AnnUnit), P$AnnUnit)
  if (any(is.na(m))) stop("bcy_apply_endpoint_fix: AnnUnit not found in patch for ", sum(is.na(m)), " rows")
  if (max(abs(as.numeric(d$futime2021) - P$futime2021_orig[m])) > 1e-6)
    stop("bcy_apply_endpoint_fix: futime2021 in the frame does not match the patch's recorded original")
  if (!"death_date_source" %in% names(P) || !any(P$death_date_source == "AVDTM_2 (2021 register)"))
    stop("bcy_apply_endpoint_fix: this library needs the 2026-08-23 patch table (AVDTM_2 rows). Re-run scripts/step_F106_endpoint_time_fix.R")
  d$futime2021_orig <- as.numeric(d$futime2021)
  # Two sources of death date, keyed on death_date_source.
  #   EOFU (2012 file): the 196 dead at the 2012 review. The corrected time is already in
  #                              the frame, as the old `futime`, so take it from there: unchanged
  #                              rows stay bit-identical and no TSV round-off enters.
  #   AVDTM_2 (2021 register): the 9 of the 59 deaths found in 2021 whose futime2021 is not the
  #                              time to death (Visitdate2021 is pmax(Visitdate_2, Visitdate), and
  #                              Visitdate_2 is a last-follow-up date). The .sav carries no 2021
  #                              death date at all, so for these the patch value IS the source.
  chg   <- P$bcss_time_changed[m] == 1L
  chg_e <- chg & P$death_date_source[m] == "EOFU (2012 file)"
  chg_a <- chg & P$death_date_source[m] == "AVDTM_2 (2021 register)"
  if (sum(chg_e) + sum(chg_a) != sum(chg))
    stop("bcy_apply_endpoint_fix: a flagged BCSS row has no recognised death_date_source")
  if (max(abs(P$bcss_time[m][chg_e] - as.numeric(d$futime)[chg_e])) > 1e-6)
    stop("bcy_apply_endpoint_fix: patch bcss_time disagrees with the frame's futime on the EOFU rows")
  if (any(P$bcss_time[m][chg_a] <= 0) ||
      max(abs(P$bcss_time[m][chg_a] - P$futime2021_orig[m][chg_a])) > 20)
    stop("bcy_apply_endpoint_fix: an AVDTM_2 corrected time is not plausible")
  d$futime2021[chg_e] <- as.numeric(d$futime)[chg_e]
  d$futime2021[chg_a] <- P$bcss_time[m][chg_a]
  nb <- sum(chg)
  nd <- 0L
  if (isTRUE(fix_ddfs)) {
    if (max(abs(as.numeric(d$DDFStime2021) - P$DDFStime2021_orig[m])) > 1e-6)
      stop("bcy_apply_endpoint_fix: DDFStime2021 in the frame does not match the patch's recorded original")
    d$DDFStime2021_orig <- as.numeric(d$DDFStime2021)
    chd   <- P$ddfs_time_changed[m] == 1L
    chd_e <- chd & P$death_date_source[m] == "EOFU (2012 file)"
    chd_a <- chd & P$death_date_source[m] == "AVDTM_2 (2021 register)"
    if (sum(chd_e) + sum(chd_a) != sum(chd))
      stop("bcy_apply_endpoint_fix: a flagged DDFS row has no recognised death_date_source")
    if (max(abs(P$ddfs_time_censored_at_death[m][chd_e] - as.numeric(d$futime)[chd_e])) > 1e-6)
      stop("bcy_apply_endpoint_fix: patch ddfs time disagrees with the frame's futime on the EOFU rows")
    if (any(P$ddfs_time_censored_at_death[m][chd_a] >= P$DDFStime2021_orig[m][chd_a]))
      stop("bcy_apply_endpoint_fix: an AVDTM_2 DDFS censoring time does not shorten the clock")
    d$DDFStime2021[chd_e] <- as.numeric(d$futime)[chd_e]
    d$DDFStime2021[chd_a] <- P$ddfs_time_censored_at_death[m][chd_a]
    nd <- sum(chd)
  }
  src <- if (!missing(fix_ddfs)) "explicit argument"
         else if (nzchar(Sys.getenv("BCY_FIX_DDFS", unset = ""))) "BCY_FIX_DDFS"
         else "default"
  cat(sprintf("[bcy_apply_endpoint_fix] BCSS time corrected for %d patients (death date instead of 2012 visit)%s [%s]\n",
              nb,
              if (isTRUE(fix_ddfs)) sprintf(", DDFS censored at death for %d", nd) else ", DDFS times unchanged",
              src))
  # Stamp the frame so a producer can write the regime into its table and a stale output is
  # detectable later. attributes survive subsetting of rows but not of columns. That is fine,
  # the stamp is for the producer to read immediately after loading.
  attr(d, "bcy_endpoint_fix") <- list(bcss = TRUE, ddfs = isTRUE(fix_ddfs), source = src)
  d
}


# =====================================================================================
# bcy_read_sav(): reads the .sav and applies the endpoint fix in one call, so the cohort cannot be
# read without the correction. Use it instead of read.spss() on the 832 file.
# =====================================================================================
bcy_read_sav <- function(path = "data/bcy_mif/BCY_workingr_832_updated_211024.sav",
                         fix_ddfs = bcy_fix_ddfs_default()) {
  d <- suppressWarnings(foreign::read.spss(path, use.value.labels = TRUE, to.data.frame = TRUE,
                                           max.value.labels = Inf, trim.factor.names = TRUE))
  bcy_apply_endpoint_fix(d, fix_ddfs = fix_ddfs)
}

# ====================================================================================================
# from lib_external_cohorts.R
# ====================================================================================================
# lib_external_cohorts.R: one definition of the external analysis population.
#
# Population: PAM50 luminal (LumA or LumB) and HER2-negative. This matches BCY, where Subtype_BCY21
# keeps "Lum Her2" as a separate level that the luminal analyses exclude, 71% of those 62 patients
# are <40, so including HER2-positive luminal tumours externally is not neutral.
#
# How HER2 status is obtained (the sources differ and are stated in the Methods):
#   METABRIC     "HER2 Status" == "Negative", IHC/FISH
#   SCAN-B       "clinical groups" == "ERpHER2n", clinical assignment
#   TCGA         ERBB2 TPM below the 85th centile, expression proxy. TCGA carries no HER2 IHC
#                                                      column. Stable at the 80th, 85th and 90th centile.
#   PathExplore  inherits TCGA's ERBB2 proxy via the patient barcode.
#
# Each loader returns a list(age, til, n_all, n_kept, label). Set HER2NEG <- FALSE before sourcing to
# get a HER2-mixed population for sensitivity comparisons.
# =====================================================================================
suppressWarnings(suppressMessages({ library(data.table) }))
if (!exists("HER2NEG")) HER2NEG <- TRUE

# =====================================================================================
# METABRIC endpoint: one definition, used everywhere
# =====================================================================================
# One recurrence endpoint per cohort, defined once here so that every script uses the same one:
#     BCY       DDFS  distant disease-free survival
#     METABRIC  RFS   relapse-free survival
#     TCGA      PFI   progression-free interval
#     SCAN-B    RFI   relapse-free interval
# METABRIC uses relapse-free survival, a recurrence endpoint like the other cohorts. The test of
# whether SIA adds information over M2 is inconclusive in METABRIC with this endpoint (p 0.145), so
# the falsification claim rests on BCY alone (p < 0.001).
METABRIC_TIME_COL  <- "Relapse Free Status (Months)"
METABRIC_EVENT_COL <- "Relapse Free Status"
METABRIC_ENDPOINT  <- "relapse-free"

# Returns years-to-event and a 0/1 indicator from a METABRIC clinical table, aligned to `idx`.
metabric_endpoint <- function(mc, idx) {
  tm <- as.numeric(mc[[METABRIC_TIME_COL]][idx]) / 12
  ev <- as.integer(grepl("^1", as.character(mc[[METABRIC_EVENT_COL]][idx])))
  list(time = tm, ev = ev)
}

# ---------------------------------------------------------------------------------------
# SCAN-B: the endpoint and the source file, defined once.
#
# Source file: the Mendeley release (10.17632/yzxtxn4nmd, same Staaf et al. paper) rather than the
# GEO GSE202203 relapse annotation. In the luminal ER+/HER2-negative population the GEO annotation
# is frozen early (70 events at median 2.53 y, while the same patients have 6.21 y of mortality
# follow-up). The Mendeley annotation of the same samples is mature: 249 RFi events at 5.31 y, plus
# DRFi, plus pT, node and NHG.
#
# Endpoint: DRFi, distant recurrence-free interval, the analogue of BCY's DDFS, which is the primary
# endpoint of the paper. The match of definitions does not depend on any result. DRFi drops 29% of
# the relapse events (72 of 249 are locoregional or contralateral).
#
# Both endpoints are reported: RFi is carried beside DRFi in every SCAN-B table, figure row and
# supplementary cell. The primary label is a presentation convention. It selects nothing.
#
# Age in the Mendeley release is the upper edge of a 5-year bin (40 means 36-40), not integer age as
# in GEO. This is adequate as a covariate, for any analysis of the age <40 contrast, integer age must
# be joined back from GSE202203 on the S-number.
# Expression is FPKM here and TPM in the GEO extract. Every model is per SD and SIA is a ratio, so
# both are independent of the scale.
SCANB_CLINICAL     <- "data/scanb/scanb_mendeley_clinical.tsv"
SCANB_EXPR         <- "data/scanb/scanb_mendeley_fpkm_selected_genes.tsv"
SCANB_ASSAY_COL    <- "GEX.assay"
SCANB_PAM50_COL    <- "NCN.PAM50"          # 92.7% agreement with the call used in the paper
SCANB_ENDPOINT     <- "distant recurrence-free interval"
SCANB_ENDPOINT_KEY <- "DRFi"               # primary
SCANB_ENDPOINT_ALT <- "RFi"                # reported beside it, never instead of it

# Returns years-to-event and a 0/1 indicator for either SCAN-B endpoint. `which` must be
# "DRFi" or "RFi". Anything else is a typo and must stop with an error rather than pick one without a warning.
scanb_endpoint <- function(sc, idx = seq_len(nrow(sc)), which = SCANB_ENDPOINT_KEY) {
  stopifnot(which %in% c("DRFi", "RFi"))
  tm <- as.numeric(sc[[paste0(which, "_days")]][idx]) / 365.25
  ev <- as.integer(sc[[paste0(which, "_event")]][idx])
  list(time = tm, ev = ev, key = which)
}

# ---------------------------------------------------------------------------------------
# SCAN-B: the analysis population, defined once.
#
# Specification S2: AJCC 7th-edition stage I to IIB, the same stage I-II restriction as METABRIC, so
# the two stage-restricted external cohorts share one definition.
#
#     stage I    T1 N0
#     stage IIA  T0-1 N1  or  T2 N0
#     stage IIB  T2 N1    or  T3 N0
#   so I-IIB  =  ((T1 or T2) and (N0 or N1))  or  (T3 and N0)
#
# S3 (stage I-IIA, BCY's own population) leaves 73 events and does not reach significance (0.752,
# p 0.077). It is kept as a supplementary sensitivity analysis and is not the primary. Adding
# covariates does not rescue it: the additions that crossed 0.05 did so only by dropping patients
# through their own missingness (the base model refitted on the Ki67-complete subset gives HR 0.530
# without Ki67 and 0.531 with it).
#
# With S2, DRFi is significant (0.766, p 0.047) and RFi is not (0.866, p 0.144). Both endpoints are
# reported.
#
# SubMicroMet is ambiguous under AJCC (N0(i+) if isolated tumour cells, N1mi if larger). It is counted
# as N0 here, counting it as N1 moves the estimate by 0.002.
# =====================================================================================
# Uniform external adjustment: every external principal model is adjusted for age and stage only:
#   TCGA      age (years) + stage I/II/III/IV (paper_pathologic_stage)
#   METABRIC  age (years) + stage 1 vs 2 within its I-II window
#   SCAN-B    age (bin upper) + scanb_stage_levels() below
# and each external population includes every stage-window patient complete on what the model uses
# (SIA, age, stage). BCY keeps its own clinical model and population, chosen for its background.
#
# This replaces the full BCY covariate set in the external cohorts. The deviation is disclosed in the
# Methods. The estimates with the full set (0.766 on 2,568/101, and 0.733 in the same patients with
# the uniform model) are in the Supplement via F88_uniform_check_fig3c.tsv. The numbers of this
# regime are produced by step_F89_uniform_regime.R.
# =====================================================================================
scanb_stage_levels <- function(pT, LN) {
  t1 <- pT %in% c("T1mi", "T1a", "T1b", "T1c")
  n0 <- LN %in% c("N0", "SubMicroMet")
  factor(fifelse(t1 & n0, "I",
         fifelse((!t1 & n0 & pT == "T2") | (t1 & !n0), "IIA", "IIB")),
         levels = c("I", "IIA", "IIB"))
}

# Display label only: the stage letter is omitted, as for METABRIC ("stage I-II"). The analysis
# population is AJCC stage I-IIB via scanb_stage_I_IIB(), the same clinical window as METABRIC's
# coarse single-digit "stage I-II". Legends state the AJCC rule once.
SCANB_POP_LABEL <- "stage I-II"

scanb_stage_I_IIB <- function(pT, LN.spec) {
  T1 <- pT %in% c("T1mi", "T1a", "T1b", "T1c")
  T2 <- pT == "T2"
  T3 <- pT == "T3"
  N0 <- LN.spec %in% c("N0", "SubMicroMet")
  N1 <- LN.spec == "1to3"
  out <- ((T1 | T2) & (N0 | N1)) | (T3 & N0)
  out & !is.na(pT) & !is.na(LN.spec)
}

ERBB2_CENTILE <- 0.85                      # TCGA: above this centile is called HER2-positive
SIG <- c("CD3E", "CD3D", "CD2", "MS4A1")   # lymphocyte signature, identical in all RNA cohorts

# ---------------------------------------------------------------------------------------
# TCGA stage: use paper_pathologic_stage, not ajcc_pathologic_stage.
#
# ajcc_pathologic_stage is missing for 8% of patients in the luminal HER2-negative analysis
# population, but those patients carry 39 of the 80 PFI events (75% event rate against 6.8% in the
# rest). paper_pathologic_stage and the Xena CDR both record them as stage II-IV. Adjusting or
# restricting on the ajcc column would discard half of the outcome information.
#
#     stage column              n     events   SIA per SD, adj. age + stage
#     ajcc_pathologic_stage    588      41     0.787 (0.540-1.146)  p 0.21
#     paper_pathologic_stage   634      75     0.711 (0.527-0.959)  p 0.026
#     Xena CDR stage           634      75     0.711 (0.527-0.959)  p 0.026
# The last two agree exactly, paper_pathologic_stage is the citable one, so it is used.
# It is coarse (Stage_I to Stage_IV), so TCGA can express "stage I-II" but not the I-IIa cut, as for
# METABRIC. TCGA has no grade (tumor_grade and paper_Tumor_Grade are all "Not Reported"), so TCGA
# models adjust for age and stage, not for age, grade and stage as for METABRIC.
# ---------------------------------------------------------------------------------------
TCGA_STAGE_COL <- "paper_pathologic_stage"
TCGA_EARLY_VALUES <- c("Stage_I", "Stage_II")

# One row per patient. `ids` is sample-level: the luminal HER2-negative set holds 657 samples from
# 648 patients, six of whom contribute two or three aliquots. Unhandled, the Cox model treats those
# repeats as independent observations. Samples are sorted by sample id first, so the retained aliquot
# is deterministic and does not depend on the order of the expression matrix.
# The arguments are not named `bar`/`sid`: naming them after the columns they point at makes
# `DT[[bar]]` resolve to the column inside data.table's i-scope instead of to the argument. For the
# same reason the index is computed outside the i-expression.
tcga_dedup <- function(DT, patient_col = "bar", sample_col = "sid") {
  stopifnot(all(c(patient_col, sample_col) %in% names(DT)))
  setorderv(DT, c(patient_col, sample_col))
  keep_idx <- which(!duplicated(DT[[patient_col]]))
  DT[keep_idx]
}

# ---------------------------------------------------------------------------------------
# The three HER2-negative predicates, exported so that scripts which cannot use the loaders above
# (they need survival columns this file does not carry, e.g. step_F2x_age_validation_forest.R) take
# the definition from one place.
# ---------------------------------------------------------------------------------------
HER2NEG_METABRIC_VALUE <- "Negative"       # column: "HER2 Status"          (IHC/FISH)
HER2NEG_SCANB_VALUE    <- "ERpHER2n"       # column: "clinical groups"      (clinical)
# Expression proxy, not IHC. `ref` is the vector the centile is taken over: pass the luminal subset
# so the threshold does not shift with the analysis set.
her2neg_from_erbb2 <- function(erbb2, ref = erbb2) {
  erbb2 < quantile(ref, ERBB2_CENTILE, na.rm = TRUE)
}

.ext_tcga <- function() {
  tpm  <- readRDS("data/tcga_brca/TCGA_BRCA_TPM_symbols.rds")
  clin <- readRDS("data/tcga_brca/TCGA_BRCA_clin.rds")
  ids  <- intersect(rownames(clin), colnames(tpm))
  lum  <- grepl("LumA|LumB", clin[ids, "paper_BRCA_Subtype_PAM50"])
  g    <- function(s) log2(as.numeric(tpm[s, ids]) + 1)
  erbb2 <- g("ERBB2")
  keep <- lum
  if (HER2NEG) keep <- keep & (erbb2 < quantile(erbb2[lum], ERBB2_CENTILE, na.rm = TRUE))
  list(age = as.numeric(clin[ids, "age_at_index"])[keep],
       til = rowMeans(do.call(cbind, lapply(SIG, g)))[keep],
       n_all = sum(lum), n_kept = sum(keep), label = "TCGA - bulk RNA")
}

.ext_metabric <- function() {
  mc <- fread("data/metabric/brca_metabric_clinical_data-2.tsv", sep = "\t", na.strings = c("NA",""))
  me <- fread("data/metabric/metabric_mrna_selected_genes.tsv", sep = "\t", na.strings = c("NA",""))
  ic <- grep("Patient ID", names(mc), value = TRUE)[1]
  pc <- grep("Pam50", names(mc), value = TRUE)[1]
  gcol <- names(me)[1]; sy <- me[[gcol]]; sm <- setdiff(names(me), gcol)
  mm <- match(sm, mc[[ic]])
  lum <- grepl("LumA|LumB", mc[[pc]][mm])
  keep <- lum
  if (HER2NEG) keep <- keep & (mc[["HER2 Status"]][mm] %in% "Negative")
  ge <- function(s) { i <- which(sy == s); as.numeric(unlist(me[i[1], ..sm])) }
  list(age = as.numeric(mc[["Age at Diagnosis"]][mm])[keep],
       til = rowMeans(do.call(cbind, lapply(SIG, ge)), na.rm = TRUE)[keep],
       n_all = sum(lum, na.rm = TRUE), n_kept = sum(keep, na.rm = TRUE), label = "METABRIC - bulk RNA")
}

.ext_scanb <- function() {
  sc <- fread("data/scanb/scanb_gse202203_clinical.tsv", sep = "\t", na.strings = c("NA",""))
  se <- fread("data/scanb/scanb_gse202203_expr_selected_genes.tsv", sep = "\t", na.strings = c("NA",""))
  gcol <- names(se)[1]; sy <- se[[gcol]]; sm <- setdiff(names(se), gcol)
  mm <- match(sm, sc[["sample"]])
  lum <- grepl("LumA|LumB", sc[["pam50 subtype"]][mm], ignore.case = TRUE)
  keep <- lum
  if (HER2NEG) keep <- keep & (sc[["clinical groups"]][mm] %in% "ERpHER2n")
  ge <- function(s) { i <- which(sy == s); as.numeric(unlist(se[i[1], ..sm])) }
  list(age = as.numeric(sc[["age at diagnosis"]][mm])[keep],
       til = rowMeans(do.call(cbind, lapply(SIG, ge)), na.rm = TRUE)[keep],
       n_all = sum(lum, na.rm = TRUE), n_kept = sum(keep, na.rm = TRUE), label = "SCAN-B - bulk RNA")
}

.ext_pathexplore <- function() {
  P <- fread("output/tables/A10_pathexplore_tcga_features.tsv", sep = "\t", na.strings = c("NA",""))
  P <- P[lum == TRUE]
  keep <- rep(TRUE, nrow(P))
  if (HER2NEG) {
    # same ERBB2 proxy as TCGA, joined on the 12-character patient barcode
    tpm  <- readRDS("data/tcga_brca/TCGA_BRCA_TPM_symbols.rds")
    clin <- readRDS("data/tcga_brca/TCGA_BRCA_clin.rds")
    ids  <- intersect(rownames(clin), colnames(tpm))
    eb <- data.table(barcode = substr(ids, 1, 12), erbb2 = log2(as.numeric(tpm["ERBB2", ids]) + 1))
    eb <- eb[!duplicated(barcode)]
    P <- merge(P, eb, by = "barcode", all.x = TRUE, sort = FALSE)
    keep <- is.finite(P$erbb2) & P$erbb2 < quantile(P$erbb2, ERBB2_CENTILE, na.rm = TRUE)
  }
  list(age = as.numeric(P$age)[keep], til = as.numeric(P$lym_total)[keep],
       n_all = nrow(P), n_kept = sum(keep), label = "TCGA - H&E morphology")
}

external_cohorts <- function(verbose = TRUE) {
  E <- list("TCGA - bulk RNA"       = .ext_tcga(),
            "METABRIC - bulk RNA"   = .ext_metabric(),
            "SCAN-B - bulk RNA"     = .ext_scanb(),
            "TCGA - H&E morphology" = .ext_pathexplore())
  if (verbose) {
    cat(sprintf("external cohorts | population = %s\n",
                if (HER2NEG) "PAM50 luminal AND HER2-negative" else "PAM50 luminal (HER2-mixed)"))
    for (k in names(E)) cat(sprintf("  %-24s n = %4d of %4d luminal (%.0f%% retained)\n",
                                    k, E[[k]]$n_kept, E[[k]]$n_all, 100*E[[k]]$n_kept/E[[k]]$n_all))
  }
  E
}
