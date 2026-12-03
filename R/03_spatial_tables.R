# 03_spatial_tables.R
# Per-case spatial and lattice clinical tables of BCY, and the direction tables of the spatial measures.
#
# Produces (inputs to Figure 2 and Supplementary Figure 3):
#   data/spatial/bcy_spatial_clinical.tsv, bcy_spatial_clinical_curated.tsv, bcy_spatial_feature_manifest.tsv (S1)
#   data/spatial/bcy_lattice_clinical.tsv, bcy_lattice_feature_manifest.tsv                                   (S2)
#   output/tables/F34b_direction.tsv, F34c_direction_early.tsv                                                (F110)
#
# Inputs (under data/):
#   data/bcy_mif/ (BCY_workingr_832_updated_211024.sav, BCY_endpoint_time_patch.tsv from R/02, matching_reference.txt,
#       BYC_cores_curation.txt, Tissue_category_areas.txt)
#   data/spatial_factory/ (DEN_per_roi.tsv, spatial_metrics_per_case.tsv, <family>_per_roi.tsv)   per-case/per-ROI output of the spatial factory
#   data/lattice_factory/ (lattice_per_case.tsv, lattice_per_roi.tsv)                              per-case/per-ROI output of the lattice factory
#   data/derived/S9_combined_lymphoid_lattice_per_case.tsv and data/derived/F32_mass_vs_area.tsv (computed
#       from cell positions by scripts that read cell-level data
#       and are not part of the repository), and the stored direction tables
#       data/derived/F34b_direction.tsv and F34c_direction_early.tsv, which F110 must reproduce
#       (higher_in_young, asserted) before it writes its own to output/tables.
#
# Original scripts merged, in order: step_S1_build_spatial_clinical.R, step_S2_build_lattice_clinical.R,
#   step_F110_direction_tables.R
# Run from the repository root:  Rscript R/03_spatial_tables.R

source("R/00_functions.R")

# ---- step_S1_build_spatial_clinical.R: spatial factory output joined to clinical data ------------
local({
# Builds and checks the per-case table that joins the spatial factory output to the clinical data of the
# 832 women: the primary table, a curated sensitivity table (tissue-adequacy gated) and a feature manifest.
# Per-case values are NA-aware area-weighted means over cores. The weight is the tissue area
# (Tumor + Stroma) in Tissue_category_areas.txt. Checks at runtime stop the script on failure: case equals
# AnnUnit one to one for all 832 rows. The column Sample.Name holds the numeric case id (the string
# "BCY1_[1,A]" is Core.ID, per ROI only), Age_cont is not used (it agrees with Age_cat_2 in only ~54%).

suppressMessages({
  library(foreign)
  library(data.table)
  library(survival)
})

options(stringsAsFactors = FALSE, width = 200)
set.seed(42)

BCY   <- "."
EXT   <- "."
SPOUT <- file.path("data", "spatial_factory")
MIF   <- file.path(EXT, "data", "bcy_mif")
OUTD  <- file.path(EXT, "data", "spatial")
dir.create(OUTD, showWarnings = FALSE, recursive = TRUE)

LOG <- file.path(OUTD, "bcy_spatial_clinical_BUILD_LOG.txt")
con <- file(LOG, open = "wt"); sink(con, split = TRUE)
on.exit({ sink(); close(con) }, add = TRUE)

say <- function(...) cat(..., "\n", sep = "")
hdr <- function(x) { cat("\n", strrep("=", 78), "\n", x, "\n", strrep("=", 78), "\n", sep = "") }

CELLTYPES <- c("B_cells", "CD4", "CD8", "M1", "M2", "Myeloid", "CK_only", "Others")

say("step_S1_build_spatial_clinical.R   run: ", format(Sys.time()))
say("R ", as.character(getRversion()), " | data.table ", as.character(packageVersion("data.table")))

###############################################################################
hdr("1. Core-level scaffold: tissue areas, core<->case map, curation flags")
###############################################################################

## --- the aggregation weight -------------------------------------------------
ta <- fread("data/bcy_mif/Tissue_category_areas.txt")
setnames(ta, c("Sample Name", "Region.Area..mm2."), c("case_ta", "area_mm2"))
say("Tissue_category_areas.txt: ", nrow(ta), " rows, categories = ",
    paste(sort(unique(ta$`Tissue Category`)), collapse = ", "))
core_area <- ta[, .(area_mm2 = sum(area_mm2)), by = Core.ID]
say("per-core tissue area (Tumor+Stroma): ", nrow(core_area), " cores, ",
    "median ", round(median(core_area$area_mm2), 3), " mm2, range ",
    round(min(core_area$area_mm2), 3), "-", round(max(core_area$area_mm2), 3))

## --- core -> case, as the factory itself used it ----------------------------
roi_key <- fread(file.path(SPOUT, "DEN_per_roi.tsv"), select = c("Sample.Name", "Core.ID"))
setnames(roi_key, "Sample.Name", "case")
say("factory cores (DEN_per_roi): ", nrow(roi_key), " cores / ", uniqueN(roi_key$case), " cases")

## --- verify the factory already applied matching_reference ------------------
mref <- fread(file.path(MIF, "matching_reference.txt"))          # Sample.Name = "BCY1_[1,A]", case = numeric
setnames(mref, "Sample.Name", "Core.ID")
chk <- merge(roi_key, mref, by = "Core.ID", all.x = TRUE, suffixes = c("", "_ref"))
stopifnot(!any(is.na(chk$case_ref)))
n_agree <- sum(chk$case == chk$case_ref)
say("matching_reference.txt: ", nrow(mref), " cores / ", uniqueN(mref$case), " cases")
say("Verify core->case agreement factory vs matching_reference: ",
    n_agree, "/", nrow(chk), " (", round(100 * n_agree / nrow(chk), 2), "%)")
stopifnot(n_agree == nrow(chk))

stopifnot(all(roi_key$Core.ID %in% core_area$Core.ID))
cores <- merge(roi_key, core_area, by = "Core.ID")

## --- curation flags ---------------------------------------------------------
cur <- fread(file.path(MIF, "BYC_cores_curation.txt"))
setnames(cur, "Sample.Name", "Core.ID")
FLAG_ALL <- setdiff(names(cur), "Core.ID")
say("BYC_cores_curation.txt: ", nrow(cur), " cores, flags = ", paste(FLAG_ALL, collapse = ", "))

cores <- merge(cores, cur, by = "Core.ID", all.x = TRUE)
stopifnot(nrow(cores) == nrow(roi_key))

say("\nflag prevalence among the ", nrow(cores), " cores the factory processed:")
for (f in FLAG_ALL) say(sprintf("   %-24s flagged = %4d", f, sum(cores[[f]] == 1, na.rm = TRUE)))

# "Excluded core" carries no information at all -> gating on it is a no-op.
n_excl <- sum(cores[["Excluded core"]] == 1, na.rm = TRUE)
say("\nSo 'Excluded core' flags ", n_excl, " cores. It is 0/NA only and is not useful as a gate.")

###############################################################################
hdr("2. CURATION GATING DECISION (documented)")
###############################################################################
# Two families of core flag, which are not interchangeable:
#   Tissue adequacy: the measurement itself is untrustworthy.
#       Uncertain if cancer, Scarce cancer, Scarce tissue, Necrosis
#   Biology: the core is a real, measurable tumour that looks a certain way. Excluding these removes
#       part of the phenotype distribution instead of cleaning data.
#       Inflammatory, DCIS, Normal breast glands, Cancer+normal
# "Inflammatory" is the largest flag (108/1730 cores) and marks immune-rich tissue. Gating on it would
# truncate the immune-high tail of every feature and of SIA, so it is not used for gating.
# Decision:
#   Primary table: no curation gating. The factory per-case table is used as it is. Per-case curation
#       summary columns are attached, so any gate is a one-line filter.
#   Sensitivity table: re-aggregated from per-ROI, dropping only tissue-adequacy cores. This is possible
#       because the aggregation rule was reproduced exactly (section 9).

FLAG_ADEQ <- c("Uncertain if cancer", "Scarce cancer", "Scarce tissue", "Necrosis")
FLAG_BIOL <- c("Inflammatory", "DCIS", "Normal breast glands", "Cancer+normal")
stopifnot(setequal(c(FLAG_ADEQ, FLAG_BIOL, "Excluded core"), FLAG_ALL))

flagmat <- function(dt, fl) Reduce(`|`, lapply(fl, function(f) !is.na(dt[[f]]) & dt[[f]] == 1))
cores[, flag_adequacy := flagmat(.SD, FLAG_ADEQ)]
cores[, flag_biology  := flagmat(.SD, FLAG_BIOL)]
cores[, flag_any      := flag_adequacy | flag_biology]

say("cores failing tissue adequacy : ", sum(cores$flag_adequacy),
    " (", round(100 * mean(cores$flag_adequacy), 1), "%)")
say("cores carrying a biology flag : ", sum(cores$flag_biology),
    " (", round(100 * mean(cores$flag_biology), 1), "%)  <- not gated")
say("cores with any flag           : ", sum(cores$flag_any))

impact <- cores[, .(n = .N, bad = sum(flag_adequacy)), by = case][
  , .(cases = .N,
      all_clean       = sum(bad == 0),
      partial         = sum(bad > 0 & bad < n),
      wholly_flagged  = sum(bad == n))]
say("\nadequacy gate impact at CASE level: ", impact$cases, " cases -> ",
    impact$all_clean, " untouched, ", impact$partial, " lose >=1 core, ",
    impact$wholly_flagged, " lose ALL cores (become NA / dropped)")

impact_any <- cores[, .(n = .N, bad = sum(flag_any)), by = case][
  , .(wholly = sum(bad == n))]
say("(for contrast, gating on ANY flag would wholly remove ", impact_any$wholly,
    " cases: another reason not to)")

## per-case curation summary, area-weighted
cur_case <- cores[, .(
  n_cores                 = .N,
  tissue_area_mm2_total   = sum(area_mm2),
  cur_frac_area_adequacy  = sum(area_mm2 * flag_adequacy) / sum(area_mm2),
  cur_frac_area_biology   = sum(area_mm2 * flag_biology)  / sum(area_mm2),
  cur_frac_area_inflam    = sum(area_mm2 * (!is.na(Inflammatory) & Inflammatory == 1)) / sum(area_mm2),
  cur_n_cores_adequacy    = sum(flag_adequacy),
  cur_n_cores_any         = sum(flag_any),
  cur_clean               = as.integer(sum(flag_any) == 0)
), by = case]
setnames(cur_case, "case", "AnnUnit")

###############################################################################
hdr("3. Clinical data")
###############################################################################
clin <- read.spss(file.path(MIF, "BCY_workingr_832_updated_211024.sav"),
                  use.value.labels = TRUE, to.data.frame = TRUE,
                  max.value.labels = Inf, trim.factor.names = TRUE,
                  trim_values = TRUE, reencode = NA)
clin <- bcy_apply_endpoint_fix(clin)   # BCSS time = death date, from the endpoint patch (R/02)

say("clinical: ", nrow(clin), " rows x ", ncol(clin), " cols")
stopifnot(nrow(clin) == 832)
stopifnot(!any(is.na(clin$AnnUnit)), uniqueN(clin$AnnUnit) == 832)
say("AnnUnit: 832/832 non-missing, 832 unique, range ",
    min(clin$AnnUnit), "-", max(clin$AnnUnit))

###############################################################################
hdr("4. AGE: confirm Age_cont corruption, select the correct variable")
###############################################################################
a2  <- clin$Age_cat_2
lv2 <- levels(a2)
is_young <- a2 == lv2[1]                       # first level is "<40"
agree <- mean((clin$Age_cont < 40) == is_young)
say("agreement  (Age_cont<40) vs Age_cat_2=='<40' : ", round(agree, 4))
rng <- tapply(clin$Age_cont, a2, function(x) sprintf("n=%d min=%g median=%g max=%g",
                                                     length(x), min(x), median(x), max(x)))
say("Age_cont within Age_cat_2 levels:")
say("   <40  : ", rng[[1]])
say("   >=40 : ", rng[[2]])
say("   -> the two ranges overlap completely. Under any valid encoding they cannot.")
say("mean Age_cont by Age_cat (should be ~monotone 31/37/45/58):")
print(round(tapply(clin$Age_cont, clin$Age_cat, mean), 2))
say("Age_cat nests inside Age_cat_2 with zero off-diagonal:")
print(table(clin$Age_cat, a2))
stopifnot(agree < 0.65)                        # corruption assertion
say("\nVerdict: Age_cont is corrupted. Renaming to Age_cont_CORRUPTED_DO_NOT_USE.")
say("         Analysis age variable = Age_cat_2 (<40 / >=40), Age_cat kept for 4-level.")

# ASCII-safe recode: the shipped level is UTF-8 U+2265 ">=" which mangles in TSV
clin$Age_cat_2 <- factor(ifelse(is_young, "<40", ">=40"), levels = c("<40", ">=40"))
names(clin)[names(clin) == "Age_cont"] <- "Age_cont_CORRUPTED_DO_NOT_USE"

###############################################################################
hdr("5. Survival objects (house convention)")
###############################################################################
# Survival objects, with an explicit check against a breast-cancer death being coded as a DDFS event.
clin$status_DDFS <- ifelse(clin$DDFScens2021 == "Distant recurrence",
                           "DDFScens2021", as.character(clin$BCcens2021))
n_leak <- sum(clin$status_DDFS == "Breast cancer death")
say("check: BC deaths without distant recurrence (censored without a warning by the default endpoint coding): ", n_leak)
stopifnot(n_leak == 0)
say("   so composite 'recurrence OR BC death' == 'recurrence' on this cohort. The default endpoint coding is safe here.")

clin$DDFS_time  <- as.numeric(clin$DDFStime2021)
clin$DDFS_event <- as.integer(clin$status_DDFS == "DDFScens2021")
clin$BCSS_time  <- as.numeric(clin$futime2021)
clin$BCSS_event <- as.integer(clin$BCcens2021 == "Breast cancer death")

say("DDFS: ", sum(clin$DDFS_event), " events / ", nrow(clin),
    ", median follow-up ", round(median(clin$DDFS_time), 2), " y",
    " (range ", round(min(clin$DDFS_time), 2), "-", round(max(clin$DDFS_time), 2), ")")
say("BCSS: ", sum(clin$BCSS_event), " events / ", nrow(clin))
stopifnot(!any(is.na(clin$DDFS_time)), !any(is.na(clin$DDFS_event)))

###############################################################################
hdr("6. Spatial per-case metrics")
###############################################################################
sp <- fread(file.path(SPOUT, "spatial_metrics_per_case.tsv"))
say("spatial_metrics_per_case.tsv: ", nrow(sp), " rows x ", ncol(sp), " cols")
stopifnot(names(sp)[1] == "Sample.Name")

# The column called Sample.Name holds the numeric case id.
say("class of 'Sample.Name' column: ", class(sp$Sample.Name),
    ", first values: ", paste(head(sp$Sample.Name, 3), collapse = ", "))
stopifnot(is.numeric(sp$Sample.Name))
setnames(sp, "Sample.Name", "AnnUnit")
stopifnot(uniqueN(sp$AnnUnit) == nrow(sp))
SPCOLS <- setdiff(names(sp), "AnnUnit")
say("spatial feature columns: ", length(SPCOLS))
say("case ids in per-case file match the per-ROI case ids: ",
    setequal(sp$AnnUnit, roi_key$case))
stopifnot(setequal(sp$AnnUnit, roi_key$case))

###############################################################################
hdr("7. Key verification: case <-> AnnUnit")
###############################################################################
ov  <- intersect(sp$AnnUnit, clin$AnnUnit)
say("spatial cases           : ", nrow(sp))
say("clinical rows           : ", nrow(clin))
say("overlap                 : ", length(ov))
say("clinical with no spatial: ", sum(!clin$AnnUnit %in% sp$AnnUnit))
say("spatial with no clinical: ", sum(!sp$AnnUnit %in% clin$AnnUnit))
stopifnot(sum(!clin$AnnUnit %in% sp$AnnUnit) == 0)

###############################################################################
hdr("8. Join check: spatial DEN vs clinical mIF densities")
###############################################################################
den_pairs <- list(
  c("CD8",     "DEN:DEN|CD8|per_mm2"),
  c("M2",      "DEN:DEN|M2|per_mm2"),
  c("Myeloid", "DEN:DEN|Myeloid|per_mm2"),
  c("CD4",     "DEN:DEN|CD4|per_mm2"),
  c("CD20",    "DEN:DEN|B_cells|per_mm2"),
  c("M1",      "DEN:DEN|M1|per_mm2")
)
mm <- merge(as.data.table(clin)[, .(AnnUnit)], sp, by = "AnnUnit")
mm <- merge(mm, as.data.table(clin)[, c("AnnUnit", sapply(den_pairs, `[`, 1)), with = FALSE],
            by = "AnnUnit")
say("join used for the check: ", nrow(mm), " patients\n")

sanity <- rbindlist(lapply(den_pairs, function(p) {
  x <- mm[[p[1]]]; y <- mm[[p[2]]]
  ok <- is.finite(x) & is.finite(y)
  data.table(clinical = p[1], spatial = p[2], n = sum(ok),
             spearman = cor(x[ok], y[ok], method = "spearman"),
             pearson_log1p = cor(log1p(x[ok]), log1p(y[ok])),
             median_clin = median(x[ok]), median_spat = median(y[ok]),
             ratio_clin_over_spat = median(x[ok]) / median(y[ok]))
}))
print(sanity[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 4) else z)])

# SIA rebuilt from spatial densities
mm[, SIA_spatial := `DEN:DEN|CD8|per_mm2` / (`DEN:DEN|CD8|per_mm2` + `DEN:DEN|M2|per_mm2`)]
sia_clin <- clin$SIA[match(mm$AnnUnit, clin$AnnUnit)]
ok <- is.finite(sia_clin) & is.finite(mm$SIA_spatial)
say("\nSIA  clinical vs spatial-derived CD8/(CD8+M2): n=", sum(ok),
    "  spearman=", round(cor(sia_clin[ok], mm$SIA_spatial[ok], method = "spearman"), 4),
    "  pearson=",  round(cor(sia_clin[ok], mm$SIA_spatial[ok]), 4))

## --- negative controls ------------------------------------------------------
say("\n--- negative controls (a correct join must beat these by a mile) ---")
xc <- mm$CD8; yc <- mm[["DEN:DEN|CD8|per_mm2"]]
perm <- replicate(1000, cor(xc, sample(yc), method = "spearman"))
say("1000 permuted joins, CD8: mean rho = ", round(mean(perm), 4),
    ", sd = ", round(sd(perm), 4), ", max|rho| = ", round(max(abs(perm)), 4))
off <- merge(as.data.table(clin)[, .(AnnUnit, CD8)],
             sp[, .(AnnUnit = AnnUnit + 1, spat = `DEN:DEN|CD8|per_mm2`)], by = "AnnUnit")
say("off-by-one join (case+1), CD8: n = ", nrow(off),
    ", rho = ", round(cor(off$CD8, off$spat, method = "spearman"), 4))

## --- HARD GATE --------------------------------------------------------------
min_rho <- min(sanity$spearman)
say("\nminimum Spearman across the ", nrow(sanity), " density pairs: ", round(min_rho, 4))
if (min_rho < 0.5) {
  say("\nJoin failed: density correlation below 0.5. The join is wrong. Aborting.")
  stop("join check failed")
}
say("Join check passed (all rho > 0.5, and >", round(max(abs(perm)), 3),
    " permutation ceiling).")

###############################################################################
hdr("9. Validate the aggregation rule by rebuilding per-case from per-ROI")
###############################################################################
# Read every per-ROI family file, collapse LFEk/LFEr, and re-derive the per-case
# table. If this reproduces the factory file exactly, the rule is proven and the
# curated re-aggregation in section 10 is trustworthy.

roi_files <- c("DEN", "GIN", "GCT", "PCF", "RLE", "CN", "TLS", "LFEk", "LFEr")
read_roi <- function(fam) {
  d <- fread(file.path(SPOUT, paste0(fam, "_per_roi.tsv")))
  setnames(d, "Sample.Name", "case")
  if (nrow(d) > uniqueN(d$Core.ID)) {
    # LFEk (4 rows/core) and LFEr (3 rows/core): k/r is encoded only by which column block is non-NA.
    # Each (core, column) has at most one non-NA value, so a skipna-first collapse is without loss.
    vals <- setdiff(names(d), c("case", "Core.ID"))
    mx <- d[, lapply(.SD, function(z) sum(!is.na(z))), by = Core.ID, .SDcols = vals]
    stopifnot(max(as.matrix(mx[, -1, with = FALSE])) <= 1)
    d <- d[, lapply(.SD, function(z) { z <- z[!is.na(z)]; if (length(z)) z[1] else NA_real_ }),
           by = .(case, Core.ID), .SDcols = vals]
    say("   ", fam, ": collapsed to ", nrow(d), " cores (without loss, verified)")
  }
  d
}
roi_list <- lapply(roi_files, read_roi)
names(roi_list) <- roi_files
roi <- Reduce(function(a, b) merge(a, b, by = c("case", "Core.ID")), roi_list)
say("merged per-ROI: ", nrow(roi), " cores x ", ncol(roi), " cols")
stopifnot(nrow(roi) == 1730)

# NA-aware area-weighted mean, weights renormalised over the non-NA cores.
agg_area_weighted <- function(M, grp, w) {
  num <- rowsum(M * w, grp, na.rm = TRUE)
  den <- rowsum((!is.na(M)) * w, grp, na.rm = TRUE)
  out <- num / den
  out[den == 0] <- NA_real_
  out
}

roi <- merge(roi, cores[, .(Core.ID, area_mm2, flag_adequacy)], by = "Core.ID")
vcols <- setdiff(names(roi), c("case", "Core.ID", "area_mm2", "flag_adequacy"))
vcols <- intersect(SPCOLS, vcols)                 # same order/set as the factory file
say("value columns re-aggregated: ", length(vcols), " (factory has ", length(SPCOLS), ")")

M  <- as.matrix(roi[, ..vcols])
re <- agg_area_weighted(M, as.character(roi$case), roi$area_mm2)
re <- re[order(as.numeric(rownames(re))), , drop = FALSE]

fac <- as.matrix(sp[order(AnnUnit)][, ..vcols])
stopifnot(identical(dim(re), dim(fac)))
d_abs   <- abs(re - fac)
na_same <- all(is.na(re) == is.na(fac))
say("REPRODUCTION vs factory per-case file:")
say("   max|diff| over all ", format(length(re), big.mark = ","), " cells : ",
    format(max(d_abs, na.rm = TRUE), scientific = TRUE, digits = 3))
say("   cells differing by >1e-9                    : ", sum(d_abs > 1e-9, na.rm = TRUE))
say("   NA pattern identical                        : ", na_same)
stopifnot(max(d_abs, na.rm = TRUE) < 1e-8, na_same)
say("So aggregation rule verified: NA-aware area-weighted mean, weight = per-core")
say("   tissue area (Tumor+Stroma) from Tissue_category_areas.txt.")

###############################################################################
hdr("10. Curated (tissue-adequacy gated) re-aggregation: sensitivity table")
###############################################################################
roi_ok <- roi[flag_adequacy == FALSE]
say("cores retained: ", nrow(roi_ok), "/", nrow(roi),
    "   cases retained: ", uniqueN(roi_ok$case), "/", uniqueN(roi$case))
Mk  <- as.matrix(roi_ok[, ..vcols])
cur_sp <- agg_area_weighted(Mk, as.character(roi_ok$case), roi_ok$area_mm2)
cur_sp <- data.table(AnnUnit = as.numeric(rownames(cur_sp)), as.data.table(cur_sp))
say("curated spatial table: ", nrow(cur_sp), " cases x ", ncol(cur_sp) - 1, " features")

###############################################################################
hdr("11. Assemble and write")
###############################################################################
CLIN_KEEP <- c(
  "AnnUnit",
  "DDFS_time", "DDFS_event", "BCSS_time", "BCSS_event",
  "DDFStime2021", "DDFScens2021", "BCcens2021", "futime2021", "DDFStime", "DDFScens",
  "Subtype_BCY21", "Stage_TNM_44", "Stage_TNM_33",
  "Age_cat_2", "Age_cat", "Age_cat_3", "Age_cont_CORRUPTED_DO_NOT_USE",
  "diadtm_final", "Elston_final_NE", "Elston_final", "Syst_treat_NE",
  "Tumstl_all_div2", "Stage_lgll_tab1", "Re_Inflammatory_1",
  "SIA", "SIA_cat", "CD4", "CD8", "CD20", "M1", "M2", "Myeloid", "CD8_T",
  "CD4_cat", "CD8_cat", "CD20_cat", "M1_cat", "M2_cat", "Myeloid_cat"
)
stopifnot(all(CLIN_KEEP %in% names(clin)))
cl <- as.data.table(clin)[, ..CLIN_KEEP]

# derived, labelled
cl[, TIL_clin := CD4 + CD8 + CD20]

build <- function(spatial_tbl, label) {
  out <- merge(cl, spatial_tbl, by = "AnnUnit", all.x = TRUE)
  out <- merge(out, cur_case, by = "AnnUnit", all.x = TRUE)
  out[, SIA_spatial_DEN := `DEN:DEN|CD8|per_mm2` /
        (`DEN:DEN|CD8|per_mm2` + `DEN:DEN|M2|per_mm2`)]
  stopifnot(nrow(out) == 832, uniqueN(out$AnnUnit) == 832)
  say(label, ": ", nrow(out), " rows x ", ncol(out), " cols")
  out
}
primary <- build(sp,     "PRIMARY  (factory per-case, ungated)")
curated <- build(cur_sp, "CURATED  (tissue-adequacy gated)")

# check: no embedded tab/newline in any character/factor column
badchar <- function(dt) {
  cc <- names(dt)[sapply(dt, function(z) is.character(z) || is.factor(z))]
  sum(sapply(cc, function(c) sum(grepl("[\t\r\n]", as.character(dt[[c]])), na.rm = TRUE)))
}
n_cur_cov <- sum(!is.na(curated[["DEN:DEN|CD8|per_mm2"]]))
say("curated table coverage: ", n_cur_cov, "/832 patients retain >=1 adequate core, ",
    832 - n_cur_cov, " become all-NA (every core failed tissue adequacy), ",
    "DDFS events retained = ", sum(curated$DDFS_event[!is.na(curated[["DEN:DEN|CD8|per_mm2"]])]))

say("cells containing tab/newline (must be 0): primary=", badchar(primary),
    " curated=", badchar(curated))
stopifnot(badchar(primary) == 0, badchar(curated) == 0)

f_primary <- file.path(OUTD, "bcy_spatial_clinical.tsv")
f_curated <- file.path(OUTD, "bcy_spatial_clinical_curated.tsv")
fwrite(primary, f_primary, sep = "\t", na = "NA", quote = FALSE)
fwrite(curated, f_curated, sep = "\t", na = "NA", quote = FALSE)
say("wrote ", f_primary, "  (", round(file.size(f_primary) / 1e6, 1), " MB)")
say("wrote ", f_curated, "  (", round(file.size(f_curated) / 1e6, 1), " MB)")

###############################################################################
hdr("12. Cohort description")
###############################################################################
say("Final n = ", nrow(primary), "   DDFS events = ", sum(primary$DDFS_event),
    "   with complete DDFS = ", sum(!is.na(primary$DDFS_time) & !is.na(primary$DDFS_event)))
say("BCSS events = ", sum(primary$BCSS_event))

brk <- function(v, nm) {
  t1 <- table(primary[[v]], useNA = "ifany")
  ev <- tapply(primary$DDFS_event, primary[[v]], sum)
  say("\n", nm, ":")
  for (l in names(t1)) say(sprintf("   %-16s n = %4d   DDFS events = %4d (%.1f%%)",
                                   l, t1[[l]], ev[[l]], 100 * ev[[l]] / t1[[l]]))
}
brk("Subtype_BCY21", "Subtype_BCY21")
brk("Stage_TNM_44",  "Stage_TNM_44")
brk("Age_cat_2",     "Age_cat_2 (correct age variable)")
brk("Age_cat",       "Age_cat (4-level)")

say("\nhouse analysis subsets (DDFS events):")
show_subset <- function(expr, nm) {
  d <- primary[eval(expr, primary)]
  say(sprintf("   %-46s n = %4d  events = %3d", nm, nrow(d), sum(d$DDFS_event)))
}
show_subset(quote(rep(TRUE, .N)),                                      "full cohort")
show_subset(quote(Subtype_BCY21 != "Unclassified"),                    "excl. Unclassified")
show_subset(quote(Subtype_BCY21 != "Unclassified" & Stage_TNM_44 %in% c("Stage I", "Stage IIa")),
    "excl. Uncl. + Stage I/IIa")
show_subset(quote(Subtype_BCY21 %in% c("Lum A", "Lum B") & Stage_TNM_44 %in% c("Stage I", "Stage IIa")),
    "Lum A/B + Stage I/IIa")
show_subset(quote(Subtype_BCY21 == "Lum B" & Stage_TNM_44 %in% c("Stage I", "Stage IIa")),
    "Lum B + Stage I/IIa (SIA paper set)")
show_subset(quote(cur_clean == 1),                                     "curation-clean cases only")

###############################################################################
hdr("13. Feature manifest + usability")
###############################################################################
parse_col <- function(nm) {
  fam  <- sub(":.*$", "", nm)
  rest <- sub("^[^:]*:", "", nm)
  ff   <- strsplit(rest, "|", fixed = TRUE)[[1]]
  scope <- ff[1]
  rad <- if (grepl("_r\\d", scope)) as.numeric(sub("^.*_r(\\d+).*$", "\\1", scope)) else NA_real_
  kk  <- if (grepl("_k\\d", scope)) as.numeric(sub("^.*_k(\\d+).*$", "\\1", scope)) else NA_real_
  anchor <- target <- NA_character_; stat <- NA_character_
  pairfield <- ff[grepl("_to_", ff)]
  if (length(pairfield)) {
    ab <- strsplit(pairfield[1], "_to_", fixed = TRUE)[[1]]
    anchor <- ab[1]; target <- ab[2]
    if (length(ff) > which(ff == pairfield[1])) stat <- ff[length(ff)]
  } else if (fam == "RLE" && length(ff) == 4) {
    anchor <- ff[2]; target <- ff[4]
    rad <- as.numeric(sub("ring", "", ff[3]))
  } else {
    stat <- paste(ff[-1], collapse = "|")
  }
  list(family = fam, scope = scope, radius_um = rad, k = kk,
       anchor = anchor, target = target, stat = stat)
}
mani <- rbindlist(lapply(SPCOLS, function(nm) c(list(column = nm), parse_col(nm))))
mani[, is_pair      := !is.na(anchor) & !is.na(target)]
mani[, is_self_pair := is_pair & anchor == target]
mani[, is_radius    := !is.na(stat) & stat %in% c("peak_r", "cross_r")]
mani[, is_support   := !is.na(stat) & stat %in% c("n_interior", "nA", "anchors", "valid", "obs", "Lc")]

## reliability, straight from the README rules
mani[, reliability := "OK"]
mani[family == "GCT",                        reliability := "DEMOTED_read_as_abundance"]
mani[family == "TLS",                        reliability := "NOT_a_TLS_score"]
mani[is_self_pair == TRUE & family %in% c("LFEk", "LFEr", "GCT", "RLE"),
     reliability := "SELF_PAIR_~1/density_DROP"]
mani[is_pair == TRUE & target == "B_cells" & family == "GIN",
     reliability := "RARE_TARGET_GIN_unreliable_use_PCF_LFEr"]
mani[is_radius == TRUE,                      reliability := "RADIUS_sign_inverts"]
mani[is_radius == TRUE & stat == "cross_r",  reliability := "RADIUS_sign_inverts_AND_high_NA"]

## missingness in the 832 analysis set
nn <- sapply(SPCOLS, function(c) sum(!is.na(primary[[c]])))
mani[, n_nonNA_832 := nn[column]]
mani[, pct_NA_832  := round(100 * (1 - n_nonNA_832 / 832), 2)]
ev <- sapply(SPCOLS, function(c) sum(primary$DDFS_event[!is.na(primary[[c]])]))
mani[, n_DDFS_events := ev[column]]
nnc <- sapply(SPCOLS, function(c) sum(!is.na(curated[[c]])))
mani[, n_nonNA_curated := nnc[column]]

f_mani <- file.path(OUTD, "bcy_spatial_feature_manifest.tsv")
fwrite(mani, f_mani, sep = "\t", na = "NA", quote = FALSE)
say("wrote ", f_mani, "  (", nrow(mani), " features)")

say("\nUsable features (non-NA in >= X% of the 832 patients):")
for (thr in c(50, 60, 70, 80, 90, 95, 100)) {
  say(sprintf("   >=%3d%%  : %5d / %d features", thr,
              sum(mani$n_nonNA_832 >= thr / 100 * 832), nrow(mani)))
}
say("\nby family, features non-NA in >=80% of patients:")
tb <- mani[, .(total = .N, usable80 = sum(n_nonNA_832 >= 0.8 * 832),
               median_pctNA = round(median(pct_NA_832), 1)), by = family][order(-total)]
print(tb)

say("\nreliability tally over all ", nrow(mani), " features:")
print(mani[, .N, by = reliability][order(-N)])

say("\nAnalysis-grade set (reliability OK, not a support column, non-NA in >=80%):")
ag <- mani[reliability == "OK" & !is_support & n_nonNA_832 >= 0.8 * 832]
say("   ", nrow(ag), " features")
print(ag[, .N, by = family][order(-N)])

###############################################################################
hdr("14. SIA-relevant CD8<->M2 columns in the joined data")
###############################################################################
foc <- c("PCF:PCF_r50|CD8_to_M2", "PCF:PCF_r20|CD8_to_M2",
         "GIN:GIN_r50|CD8_to_M2", "GIN:GIN_r20|CD8_to_M2",
         "GIN:GINshape|CD8_to_M2|peak_log2", "LFEk:LFEk_k25|CD8_to_M2",
         "RLE:RLE|CD8|ring20|M2",
         "GIN:GIN_r20|CD8_to_CK_only", "PCF:PCF_r20|CD8_to_CK_only",
         "RLE:RLE|CK_only|ring20|CD8")
sia_d <- primary$SIA_spatial_DEN
res <- rbindlist(lapply(foc, function(c) {
  v <- primary[[c]]; ok <- !is.na(v)
  data.table(column = c, n = sum(ok), DDFS_events = sum(primary$DDFS_event[ok]),
             rho_vs_SIAden = round(cor(v[ok], sia_d[ok], method = "spearman", use = "pairwise"), 3),
             rho_vs_CD8den = round(cor(v[ok], primary[["DEN:DEN|CD8|per_mm2"]][ok], method = "spearman"), 3),
             rho_vs_M2den  = round(cor(v[ok], primary[["DEN:DEN|M2|per_mm2"]][ok],  method = "spearman"), 3))
}))
print(res)

say("\nDONE ", format(Sys.time()))
})

# ---- step_S2_build_lattice_clinical.R: lattice factory output joined to clinical data ------------
local({
###############################################################################
# Builds and checks the per-case table that joins the lattice factory output to the clinical data of the
# 832 women. It mirrors step_S1 for the point-process measures. The two lineages stay in separate files.
# Inputs: lattice_per_case.tsv, lattice_per_roi.tsv (aggregation check), Tissue_category_areas.txt (weight),
# the clinical .sav, matching_reference.txt and BYC_cores_curation.txt. Outputs: bcy_lattice_clinical.tsv
# (primary table, 832 rows), bcy_lattice_feature_manifest.tsv (tier and missingness) and a build log.
# The column naming grammar is described above parse_lat() in section 6.

suppressMessages({
  library(foreign)
  library(data.table)
  library(survival)
})

options(stringsAsFactors = FALSE, width = 210)
set.seed(42)

BCY   <- "."
EXT   <- "."
SPOUT <- file.path("data", "spatial_factory")
LTOUT <- file.path("data", "lattice_factory")
MIF   <- file.path(EXT, "data", "bcy_mif")
OUTD  <- file.path(EXT, "data", "spatial")
dir.create(OUTD, showWarnings = FALSE, recursive = TRUE)

LOG <- file.path(OUTD, "bcy_lattice_clinical_BUILD_LOG.txt")
con <- file(LOG, open = "wt"); sink(con, split = TRUE)
on.exit({ sink(); close(con) }, add = TRUE)

say <- function(...) cat(..., "\n", sep = "")
hdr <- function(x) { cat("\n", strrep("=", 78), "\n", x, "\n", strrep("=", 78), "\n", sep = "") }

CELLTYPES <- c("B_cells", "CD4", "CD8", "M1", "M2", "Myeloid", "CK_only", "Others")

say("step_S2_build_lattice_clinical.R   run: ", format(Sys.time()))
say("R ", as.character(getRversion()), " | data.table ", as.character(packageVersion("data.table")))

###############################################################################
hdr("1. Core-level scaffold (identical construction to step_S1)")
###############################################################################
ta <- fread("data/bcy_mif/Tissue_category_areas.txt")
setnames(ta, c("Sample Name", "Region.Area..mm2."), c("case_ta", "area_mm2"))
core_area <- ta[, .(area_mm2 = sum(area_mm2)), by = Core.ID]
say("per-core tissue area (Tumor+Stroma): ", nrow(core_area), " cores")

## the lattice lineage's own core->case scaffold
lroi_key <- fread(file.path(LTOUT, "lattice_per_roi.tsv"), select = c("Sample.Name", "Core.ID"))
setnames(lroi_key, "Sample.Name", "case")
say("lattice cores (lattice_per_roi): ", nrow(lroi_key), " cores / ",
    uniqueN(lroi_key$case), " cases")

## cross-check against the point-process lineage's scaffold: must be identical
sroi_key <- fread(file.path(SPOUT, "DEN_per_roi.tsv"), select = c("Sample.Name", "Core.ID"))
setnames(sroi_key, "Sample.Name", "case")
say("Verify lattice core->case == point-process core->case: ",
    identical(setkey(copy(lroi_key), Core.ID), setkey(copy(sroi_key), Core.ID)))
stopifnot(identical(setkey(copy(lroi_key), Core.ID), setkey(copy(sroi_key), Core.ID)))

## and against matching_reference.txt
mref <- fread(file.path(MIF, "matching_reference.txt"))
setnames(mref, "Sample.Name", "Core.ID")
chk <- merge(lroi_key, mref, by = "Core.ID", all.x = TRUE, suffixes = c("", "_ref"))
stopifnot(!any(is.na(chk$case_ref)))
say("Verify core->case agreement lattice vs matching_reference: ",
    sum(chk$case == chk$case_ref), "/", nrow(chk),
    " (", round(100 * mean(chk$case == chk$case_ref), 2), "%)")
stopifnot(all(chk$case == chk$case_ref))

cores <- merge(lroi_key, core_area, by = "Core.ID")
cur   <- fread(file.path(MIF, "BYC_cores_curation.txt"))
setnames(cur, "Sample.Name", "Core.ID")
FLAG_ALL  <- setdiff(names(cur), "Core.ID")
FLAG_ADEQ <- c("Uncertain if cancer", "Scarce cancer", "Scarce tissue", "Necrosis")
FLAG_BIOL <- c("Inflammatory", "DCIS", "Normal breast glands", "Cancer+normal")
stopifnot(setequal(c(FLAG_ADEQ, FLAG_BIOL, "Excluded core"), FLAG_ALL))
cores <- merge(cores, cur, by = "Core.ID", all.x = TRUE)
flagmat <- function(dt, fl) Reduce(`|`, lapply(fl, function(f) !is.na(dt[[f]]) & dt[[f]] == 1))
cores[, flag_adequacy := flagmat(.SD, FLAG_ADEQ)]
cores[, flag_biology  := flagmat(.SD, FLAG_BIOL)]
cores[, flag_any      := flag_adequacy | flag_biology]
say("cores failing tissue adequacy: ", sum(cores$flag_adequacy),
    " | carrying a biology flag: ", sum(cores$flag_biology),
    "  (biology flags not gated, same decision as step_S1)")

cur_case <- cores[, .(
  n_cores                 = .N,
  tissue_area_mm2_total   = sum(area_mm2),
  cur_frac_area_adequacy  = sum(area_mm2 * flag_adequacy) / sum(area_mm2),
  cur_frac_area_biology   = sum(area_mm2 * flag_biology)  / sum(area_mm2),
  cur_frac_area_inflam    = sum(area_mm2 * (!is.na(Inflammatory) & Inflammatory == 1)) / sum(area_mm2),
  cur_n_cores_adequacy    = sum(flag_adequacy),
  cur_n_cores_any         = sum(flag_any),
  cur_clean               = as.integer(sum(flag_any) == 0)
), by = case]
setnames(cur_case, "case", "AnnUnit")

###############################################################################
hdr("2. Clinical data (identical prep to step_S1)")
###############################################################################
clin <- read.spss(file.path(MIF, "BCY_workingr_832_updated_211024.sav"),
                  use.value.labels = TRUE, to.data.frame = TRUE,
                  max.value.labels = Inf, trim.factor.names = TRUE,
                  trim_values = TRUE, reencode = NA)
clin <- bcy_apply_endpoint_fix(clin)   # BCSS time = death date, from the endpoint patch (R/02)

say("clinical: ", nrow(clin), " rows x ", ncol(clin), " cols")
stopifnot(nrow(clin) == 832, uniqueN(clin$AnnUnit) == 832)

a2  <- clin$Age_cat_2; lv2 <- levels(a2); is_young <- a2 == lv2[1]
agree <- mean((clin$Age_cont < 40) == is_young)
say("Age_cont vs Age_cat_2 agreement: ", round(agree, 4),
    "  -> corrupted, renamed Age_cont_CORRUPTED_DO_NOT_USE")
stopifnot(agree < 0.65)
clin$Age_cat_2 <- factor(ifelse(is_young, "<40", ">=40"), levels = c("<40", ">=40"))
names(clin)[names(clin) == "Age_cont"] <- "Age_cont_CORRUPTED_DO_NOT_USE"

clin$status_DDFS <- ifelse(clin$DDFScens2021 == "Distant recurrence",
                           "DDFScens2021", as.character(clin$BCcens2021))
stopifnot(sum(clin$status_DDFS == "Breast cancer death") == 0)
clin$DDFS_time  <- as.numeric(clin$DDFStime2021)
clin$DDFS_event <- as.integer(clin$status_DDFS == "DDFScens2021")
clin$BCSS_time  <- as.numeric(clin$futime2021)
clin$BCSS_event <- as.integer(clin$BCcens2021 == "Breast cancer death")
say("DDFS: ", sum(clin$DDFS_event), " events / ", nrow(clin),
    ", median FU ", round(median(clin$DDFS_time), 2), " y | BCSS: ",
    sum(clin$BCSS_event), " events")

###############################################################################
hdr("3. Lattice per-case metrics + the ID convention")
###############################################################################
lat <- fread(file.path(LTOUT, "lattice_per_case.tsv"))
say("lattice_per_case.tsv: ", nrow(lat), " rows x ", ncol(lat), " cols")
stopifnot(names(lat)[1] == "Sample.Name")
say("class of 'Sample.Name': ", class(lat$Sample.Name),
    ", first values: ", paste(head(lat$Sample.Name, 3), collapse = ", "))
say("  -> Same issue as in the point-process file: the column named 'Sample.Name'",
    " holds the numeric case id.")
say("  -> the 'BCY1_[1,A]' string lives in Core.ID, per-ROI only.")
stopifnot(is.numeric(lat$Sample.Name))
setnames(lat, "Sample.Name", "AnnUnit")
stopifnot(uniqueN(lat$AnnUnit) == nrow(lat))
LTCOLS <- setdiff(names(lat), "AnnUnit")
say("lattice feature columns: ", length(LTCOLS))
say("case ids in per-case file match the per-ROI case ids: ",
    setequal(lat$AnnUnit, lroi_key$case))
stopifnot(setequal(lat$AnnUnit, lroi_key$case))

ov <- intersect(lat$AnnUnit, clin$AnnUnit)
say("lattice cases ", nrow(lat), " | clinical rows ", nrow(clin),
    " | overlap ", length(ov),
    " | clinical with no lattice ", sum(!clin$AnnUnit %in% lat$AnnUnit),
    " | lattice with no clinical ", sum(!lat$AnnUnit %in% clin$AnnUnit))
stopifnot(sum(!clin$AnnUnit %in% lat$AnnUnit) == 0)

###############################################################################
hdr("4. JOIN VERIFICATION")
###############################################################################
# The lattice lineage has no density family, so the step_S1 check (DEN against mIF) is unavailable.
# The anchor is the LISA self-pair "infiltrated" quadrant LIS_g50|X_to_X|aHI_bHI, the fraction of squares
# where type X is high and its neighbours are high. For a self-pair this is a spatially smoothed
# abundance statistic and must track the clinical mIF density of X. The manifest flags LIS self-pairs
# as abundance proxies, not as measures of organisation.

den_pairs <- list(
  c("CD8",     "LIS_g50|CD8_to_CD8|aHI_bHI"),
  c("M2",      "LIS_g50|M2_to_M2|aHI_bHI"),
  c("Myeloid", "LIS_g50|Myeloid_to_Myeloid|aHI_bHI"),
  c("CD4",     "LIS_g50|CD4_to_CD4|aHI_bHI"),
  c("CD20",    "LIS_g50|B_cells_to_B_cells|aHI_bHI"),
  c("M1",      "LIS_g50|M1_to_M1|aHI_bHI")
)
cldt <- as.data.table(clin)
mm <- merge(cldt[, c("AnnUnit", sapply(den_pairs, `[`, 1)), with = FALSE],
            lat, by = "AnnUnit")
say("join used for the check: ", nrow(mm), " patients\n")

sanity <- rbindlist(lapply(den_pairs, function(p) {
  x <- mm[[p[1]]]; y <- mm[[p[2]]]
  ok <- is.finite(x) & is.finite(y)
  data.table(clinical_mIF = p[1], lattice = p[2], n = sum(ok),
             spearman = cor(x[ok], y[ok], method = "spearman"),
             pearson  = cor(x[ok], y[ok]))
}))
print(sanity[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 4) else z)])

## --- specificity: the diagonal of the type x type rho matrix must dominate ---
say("\nSpecificity matrix: rho( clinical mIF density , LIS_g50|X_to_X|aHI_bHI )")
clv <- c("CD8", "M2", "Myeloid", "CD4", "CD20", "M1")
ltv <- c("CD8", "M2", "Myeloid", "CD4", "B_cells", "M1")
spec <- matrix(NA_real_, 6, 6, dimnames = list(paste0("clin_", clv), paste0("lat_", ltv)))
for (i in 1:6) for (j in 1:6) {
  x <- mm[[clv[i]]]; y <- mm[[paste0("LIS_g50|", ltv[j], "_to_", ltv[j], "|aHI_bHI")]]
  ok <- is.finite(x) & is.finite(y)
  spec[i, j] <- cor(x[ok], y[ok], method = "spearman")
}
print(round(spec, 3))
diag_wins <- sum(sapply(1:6, function(i) which.max(spec[i, ]) == i))
say("rows whose maximum rho is on the diagonal: ", diag_wins, "/6")

## --- structural check: occupied squares vs per-core tissue area --------------
say("\nStructural check: LAT_g*|n_squares (area-weighted mean per core) vs",
    " mean per-core tissue area")
mm2 <- merge(mm[, .(AnnUnit)], lat, by = "AnnUnit")
mm2 <- merge(mm2, cur_case[, .(AnnUnit, mean_core_area = tissue_area_mm2_total / n_cores)],
             by = "AnnUnit")
for (g in c(50, 75, 100, 150)) {
  v <- mm2[[paste0("LAT_g", g, "|n_squares")]]
  ok <- is.finite(v) & is.finite(mm2$mean_core_area)
  say(sprintf("   g%-4d n=%4d  rho = %.4f   (expected: n_squares ~ area / (g/1000)^2)",
              g, sum(ok), cor(v[ok], mm2$mean_core_area[ok], method = "spearman")))
}

## --- negative controls ------------------------------------------------------
say("\n--- negative controls (a correct join must beat these by a mile) ---")
xc <- mm$CD8; yc <- mm[["LIS_g50|CD8_to_CD8|aHI_bHI"]]
okc <- is.finite(xc) & is.finite(yc)
perm <- replicate(1000, cor(xc[okc], sample(yc[okc]), method = "spearman"))
say("1000 permuted joins, CD8 anchor: mean rho = ", round(mean(perm), 4),
    ", sd = ", round(sd(perm), 4), ", max|rho| = ", round(max(abs(perm)), 4))

off <- merge(cldt[, .(AnnUnit, CD8)],
             lat[, .(AnnUnit = AnnUnit + 1, latv = `LIS_g50|CD8_to_CD8|aHI_bHI`)],
             by = "AnnUnit")
oko <- is.finite(off$CD8) & is.finite(off$latv)
say("off-by-one join (case+1), CD8 anchor: n = ", sum(oko),
    ", rho = ", round(cor(off$CD8[oko], off$latv[oko], method = "spearman"), 4))

off2 <- merge(cldt[, .(AnnUnit, CD8)],
              lat[, .(AnnUnit = AnnUnit + 12, latv = `LIS_g50|CD8_to_CD8|aHI_bHI`)],
              by = "AnnUnit")
ok2 <- is.finite(off2$CD8) & is.finite(off2$latv)
say("off-by-twelve join (case+12, one TMA row), CD8 anchor: n = ", sum(ok2),
    ", rho = ", round(cor(off2$CD8[ok2], off2$latv[ok2], method = "spearman"), 4))

## --- HARD GATE --------------------------------------------------------------
min_rho <- min(sanity$spearman)
say("\nminimum Spearman across the ", nrow(sanity), " abundance-anchor pairs: ",
    round(min_rho, 4))
if (min_rho < 0.5 || diag_wins < 6) {
  say("\nJoin failed. The lattice<->clinical join is wrong. Aborting.")
  stop("lattice join verification failed")
}
say("Join verification passed (all rho > 0.5, diagonal dominant 6/6, and > ",
    round(max(abs(perm)), 3), " permutation ceiling).")

###############################################################################
hdr("5. Source: rebuild per-case from per-ROI with the S1 aggregation rule")
###############################################################################
lroi <- fread(file.path(LTOUT, "lattice_per_roi.tsv"))
setnames(lroi, "Sample.Name", "case")
stopifnot(nrow(lroi) == 1730)
lroi <- merge(lroi, cores[, .(Core.ID, area_mm2)], by = "Core.ID")
vcols <- intersect(LTCOLS, names(lroi))
say("per-ROI: ", nrow(lroi), " cores, value columns re-aggregated: ", length(vcols),
    " (per-case file has ", length(LTCOLS), ")")

agg_area_weighted <- function(M, grp, w) {
  num <- rowsum(M * w, grp, na.rm = TRUE)
  den <- rowsum((!is.na(M)) * w, grp, na.rm = TRUE)
  out <- num / den
  out[den == 0] <- NA_real_
  out
}
M  <- as.matrix(lroi[, ..vcols])
re <- agg_area_weighted(M, as.character(lroi$case), lroi$area_mm2)
re <- re[order(as.numeric(rownames(re))), , drop = FALSE]
fac <- as.matrix(lat[order(AnnUnit)][, ..vcols])
d_abs   <- abs(re - fac)
na_same <- all(is.na(re) == is.na(fac))
say("REPRODUCTION vs factory per-case file:")
say("   max|diff| over all ", format(length(re), big.mark = ","), " cells : ",
    format(max(d_abs, na.rm = TRUE), scientific = TRUE, digits = 3))
say("   cells differing by >1e-9 : ", sum(d_abs > 1e-9, na.rm = TRUE))
say("   NA pattern identical     : ", na_same)
say("So the same NA-aware area-weighted rule as the point-process lineage",
    if (max(d_abs, na.rm = TRUE) < 1e-8 && na_same) ": confirmed." else ": mismatch, see numbers above.")
rm(M, re, fac, d_abs); invisible(gc())

###############################################################################
hdr("6. Feature manifest: parse the naming grammar")
###############################################################################
# Column grammar:  <FAM>_g<GRID>|<field2>[|<field3>]
#   LAT_g50|n_squares                  support: mean occupied squares per core
#   MOR_g50|CD8_to_M2                  bivariate Moran's I, ordered (I(a,b) differs from I(b,a))
#   LIS_g50|CD8_to_M2|aHI_bHI          LISA quadrant fraction. A = this square, b = neighbour-lagged,
#                                      the 4 quadrants sum to 1
#   LEE_g50|CD8_to_M2                  Lee's L, exactly symmetric
#   LEE_g50|CD8_to_M2|pearson          aspatial Pearson companion, also symmetric
#   GIS_g50|CD8|hot_frac               Gi* hotspot fraction, single type
#   GIS_g50|CD8_to_M2|jaccard          Gi* hotspot Jaccard, unordered pair
parse_lat <- function(nm) {
  fam  <- sub("_g[0-9]+\\|.*$", "", nm)
  grid <- as.numeric(sub("^[A-Z]+_g([0-9]+)\\|.*$", "\\1", nm))
  ff   <- strsplit(sub("^[A-Z]+_g[0-9]+\\|", "", nm), "|", fixed = TRUE)[[1]]
  f2   <- ff[1]; f3 <- if (length(ff) > 1) ff[2] else NA_character_
  anchor <- target <- NA_character_
  if (grepl("_to_", f2, fixed = TRUE)) {
    ab <- strsplit(f2, "_to_", fixed = TRUE)[[1]]
    anchor <- ab[1]; target <- ab[2]
  } else if (f2 %in% CELLTYPES) {
    anchor <- f2
  }
  quadrant <- if (fam == "LIS") f3 else NA_character_
  stat <- if (fam == "LIS") "quadrant_fraction"
          else if (fam == "MOR") "morans_I_bivariate"
          else if (fam == "LEE") (if (is.na(f3)) "lees_L" else "pearson_aspatial")
          else if (fam == "GIS") f3
          else f2
  list(family = fam, grid_um = grid, pair_field = f2,
       anchor = anchor, target = target, quadrant = quadrant, stat = stat)
}
mani <- rbindlist(lapply(LTCOLS, function(nm) c(list(column = nm), parse_lat(nm))))

QMEAN <- c(aHI_bHI = "INFILTRATED_anchor_hi_target_hi",
           aHI_bLO = "EXCLUDED_anchor_hi_target_lo",
           aLO_bHI = "target_hi_without_anchor",
           aLO_bLO = "EMPTY_both_lo")
mani[, quadrant_meaning := ifelse(is.na(quadrant), NA_character_, QMEAN[quadrant])]
mani[, is_pair      := !is.na(anchor) & !is.na(target)]
mani[, is_self_pair := is_pair & anchor == target]

## compositional closure: the 4 LIS quadrants of one (grid, pair) sum to 1
mani[, compositional_set := ifelse(family == "LIS",
                                   paste0("LIS_g", grid_um, "|", pair_field), NA_character_)]

# LEE is exactly symmetric (checked below): keep only the alphabetically standard direction. The
# reverse column is a bit-identical duplicate.
mani[, canonical_column := column]
mani[, symmetric_duplicate := FALSE]
lee_idx <- which(mani$family == "LEE" & mani$is_pair)
for (i in lee_idx) {
  a <- mani$anchor[i]; b <- mani$target[i]
  if (a > b) {
    mani$symmetric_duplicate[i] <- TRUE
    mani$canonical_column[i] <- sub(paste0(a, "_to_", b), paste0(b, "_to_", a),
                                    mani$column[i], fixed = TRUE)
  }
}
## verify the symmetry claim numerically before acting on it
dupmax <- 0; dupna <- TRUE
for (i in which(mani$symmetric_duplicate)) {
  x <- lat[[mani$column[i]]]; y <- lat[[mani$canonical_column[i]]]
  ok <- !is.na(x) & !is.na(y)
  dupmax <- max(dupmax, if (any(ok)) max(abs(x[ok] - y[ok])) else 0)
  dupna  <- dupna && all(is.na(x) == is.na(y))
}
say("LEE symmetry check over ", sum(mani$symmetric_duplicate),
    " reverse-direction columns: max|diff| = ", format(dupmax, digits = 3),
    ", NA patterns identical = ", dupna)
stopifnot(dupmax == 0, dupna)
say("  -> Lee's L and its Pearson companion are undirected. ",
    sum(mani$symmetric_duplicate), " of ", sum(mani$family == "LEE"),
    " LEE columns are exact duplicates and are marked ineligible")
say("     (keeping them would double the FDR burden and fake a replication).")

## MOR by contrast IS directional
mordiff <- 0
for (g in c(50, 75, 100, 150)) for (a in CELLTYPES) for (b in CELLTYPES) if (a < b) {
  x <- lat[[paste0("MOR_g", g, "|", a, "_to_", b)]]
  y <- lat[[paste0("MOR_g", g, "|", b, "_to_", a)]]
  ok <- !is.na(x) & !is.na(y)
  if (any(ok)) mordiff <- max(mordiff, max(abs(x[ok] - y[ok])))
}
say("MOR directionality check: max|I(a,b) - I(b,a)| = ", round(mordiff, 4),
    "  -> MOR IS directional, both directions retained")

## GIS jaccard is unordered, because only one direction is present
say("GIS: ", sum(mani$family == "GIS" & mani$stat == "hot_frac"), " hot_frac (single type) + ",
    sum(mani$family == "GIS" & mani$stat == "jaccard"), " jaccard (unordered pairs)")

## LEE self-pairs: the factory already omitted them, assert, do not assume
n_lee_self <- sum(mani$family == "LEE" & mani$is_self_pair)
say("LEE self-pairs present in the file: ", n_lee_self,
    "  (README says degenerate/excluded: confirmed, one direction only)")
stopifnot(n_lee_self == 0)

###############################################################################
hdr("7. Tiers, eligibility, missingness")
###############################################################################
mani[, tier := fcase(family == "LIS", "trusted",
                     family == "MOR", "provisional",
                     family == "LEE", "provisional",
                     family == "GIS", "exploratory",
                     family == "LAT", "support",
                     default = "unknown")]
mani[, tier_reason := fcase(
  family == "LIS", "LISA quadrant fractions: passed all 4 ENCIMA thinning scenarios",
  family == "MOR", "bivariate Moran's I: failed 2 of 4 thinning scenarios",
  family == "LEE", "Lee's L: failed 1 of 4; self-pairs degenerate (absent)",
  family == "GIS", "Getis-Ord Gi* Jaccard: failed 1 of 4; 27% exact zeros, zero-inflated",
  family == "LAT", "grid-support column, not a spatial feature",
  default = "")]

mani[, exclude_reason := NA_character_]
mani[family == "LAT",              exclude_reason := "support_column_not_a_feature"]
mani[symmetric_duplicate == TRUE,  exclude_reason := "LEE_symmetric_duplicate_of_canonical"]
mani[family == "LEE" & is_self_pair == TRUE, exclude_reason := "LEE_self_pair_degenerate"]
mani[, eligible := is.na(exclude_reason)]

## missingness over the 832 analysis set
prim0 <- merge(cldt[, .(AnnUnit, DDFS_event)], lat, by = "AnnUnit")
stopifnot(nrow(prim0) == 832)
nn <- sapply(LTCOLS, function(c) sum(!is.na(prim0[[c]])))
ev <- sapply(LTCOLS, function(c) sum(prim0$DDFS_event[!is.na(prim0[[c]])]))
mani[, n_nonNA_832  := nn[column]]
mani[, pct_NA_832   := round(100 * (1 - n_nonNA_832 / 832), 2)]
mani[, n_DDFS_events := ev[column]]

## degeneracy: exact-zero share (matters for GIS) and near-constant columns
zf <- sapply(LTCOLS, function(c) { v <- prim0[[c]]; v <- v[!is.na(v)]
                                   if (!length(v)) NA_real_ else mean(v == 0) })
mv <- sapply(LTCOLS, function(c) { v <- prim0[[c]]; v <- v[!is.na(v)]
                                   if (!length(v)) NA_real_ else max(table(v)) / length(v) })
mani[, frac_exact_zero_832 := round(zf[column], 4)]
mani[, frac_modal_value_832 := round(mv[column], 4)]

## abundance-proxy screen: Spearman vs the six clinical mIF densities
DENV <- c("CD8", "M2", "CD4", "CD20", "M1", "Myeloid")
rhomat <- matrix(NA_real_, length(LTCOLS), length(DENV),
                 dimnames = list(LTCOLS, DENV))
for (d in DENV) {
  y <- prim0[[d]] <- cldt[[d]][match(prim0$AnnUnit, cldt$AnnUnit)]
  for (c in LTCOLS) {
    x <- prim0[[c]]; ok <- is.finite(x) & is.finite(y)
    if (sum(ok) >= 30 && length(unique(x[ok])) > 1) rhomat[c, d] <- cor(x[ok], y[ok], method = "spearman")
  }
}
for (d in DENV) mani[, (paste0("rho_", d)) := round(rhomat[column, d], 3)]
mani[, max_abs_rho_density := round(apply(abs(rhomat[column, , drop = FALSE]), 1,
                                          function(z) if (all(is.na(z))) NA_real_ else max(z, na.rm = TRUE)), 3)]
mani[, which_density := DENV[apply(abs(rhomat[column, , drop = FALSE]), 1,
                                   function(z) if (all(is.na(z))) NA_integer_ else which.max(z))]]
mani[, abundance_driven := !is.na(max_abs_rho_density) & max_abs_rho_density > 0.5]

# flag for macrophage-T cell measures, which are reported in the companion MF-proximity manuscript
MAC <- c("M1", "M2"); TC <- c("CD4", "CD8")
mani[, prior_claim_MF := is_pair &
       ((anchor %in% MAC & target %in% TC) | (anchor %in% TC & target %in% MAC))]

# Analysis-grade set (eligible and at least 80% non-missing) and two relaxed sets. The relaxed sets
# exist because the 80% rule removes all B_cells and Myeloid features (see section 9).
mani[, analysis_grade           := eligible & n_nonNA_832 >= 0.8 * 832]
mani[, analysis_grade_relaxed70 := eligible & n_nonNA_832 >= 0.7 * 832]
mani[, analysis_grade_relaxed50 := eligible & n_nonNA_832 >= 0.5 * 832]

f_mani <- file.path(OUTD, "bcy_lattice_feature_manifest.tsv")
fwrite(mani, f_mani, sep = "\t", na = "NA", quote = FALSE)
say("wrote ", f_mani, "  (", nrow(mani), " features x ", ncol(mani), " cols)")

###############################################################################
hdr("8. Assemble and write the merged table")
###############################################################################
CLIN_KEEP <- c(
  "AnnUnit",
  "DDFS_time", "DDFS_event", "BCSS_time", "BCSS_event",
  "DDFStime2021", "DDFScens2021", "BCcens2021", "futime2021", "DDFStime", "DDFScens",
  "Subtype_BCY21", "Stage_TNM_44", "Stage_TNM_33",
  "Age_cat_2", "Age_cat", "Age_cat_3", "Age_cont_CORRUPTED_DO_NOT_USE",
  "diadtm_final", "Elston_final_NE", "Elston_final", "Syst_treat_NE",
  "Tumstl_all_div2", "Stage_lgll_tab1", "Re_Inflammatory_1",
  "SIA", "SIA_cat", "CD4", "CD8", "CD20", "M1", "M2", "Myeloid", "CD8_T",
  "CD4_cat", "CD8_cat", "CD20_cat", "M1_cat", "M2_cat", "Myeloid_cat"
)
stopifnot(all(CLIN_KEEP %in% names(clin)))
cl <- as.data.table(clin)[, ..CLIN_KEEP]
cl[, TIL_clin := CD4 + CD8 + CD20]

primary <- merge(cl, lat, by = "AnnUnit", all.x = TRUE)
primary <- merge(primary, cur_case, by = "AnnUnit", all.x = TRUE)
stopifnot(nrow(primary) == 832, uniqueN(primary$AnnUnit) == 832)

badchar <- function(dt) {
  cc <- names(dt)[sapply(dt, function(z) is.character(z) || is.factor(z))]
  sum(sapply(cc, function(c) sum(grepl("[\t\r\n]", as.character(dt[[c]])), na.rm = TRUE)))
}
say("cells containing tab/newline (must be 0): ", badchar(primary))
stopifnot(badchar(primary) == 0)

f_out <- file.path(OUTD, "bcy_lattice_clinical.tsv")
fwrite(primary, f_out, sep = "\t", na = "NA", quote = FALSE)
say("wrote ", f_out, "   ", nrow(primary), " rows x ", ncol(primary), " cols  (",
    round(file.size(f_out) / 1e6, 1), " MB)")

###############################################################################
hdr("9. Cohort + feature summary")
###############################################################################
say("Final n = ", nrow(primary), "   DDFS events = ", sum(primary$DDFS_event),
    "   BCSS events = ", sum(primary$BCSS_event),
    "   median FU ", round(median(primary$DDFS_time), 2), " y")

brk <- function(v, nm) {
  t1 <- table(primary[[v]], useNA = "ifany")
  ev <- tapply(primary$DDFS_event, primary[[v]], sum)
  say("\n", nm, ":")
  for (l in names(t1)) say(sprintf("   %-16s n = %4d   DDFS events = %4d (%.1f%%)",
                                   l, t1[[l]], ev[[l]], 100 * ev[[l]] / t1[[l]]))
}
brk("Subtype_BCY21", "Subtype_BCY21")
brk("Stage_TNM_44",  "Stage_TNM_44")
brk("Age_cat_2",     "Age_cat_2")
brk("Age_cat",       "Age_cat (4-level)")

say("\nfeatures by family x grid (all 1876):")
print(dcast(mani, family ~ grid_um, value.var = "column", fun.aggregate = length))

say("\nmissingness ladder over the 832:")
for (thr in c(50, 60, 70, 80, 90, 95, 100))
  say(sprintf("   non-NA in >=%3d%% : %5d / %d features", thr,
              sum(mani$n_nonNA_832 >= thr / 100 * 832), nrow(mani)))

say("\ntier tally:")
print(mani[, .(features = .N, eligible = sum(eligible),
               median_pctNA = round(median(pct_NA_832), 1)), by = .(tier)][order(-features)])

say("\nexclusions:")
print(mani[!is.na(exclude_reason), .N, by = exclude_reason])

say("\nAnalysis-grade (eligible and non-NA in >=80% of the 832): ",
    sum(mani$analysis_grade), " features")
say("\n   by family x grid:")
print(dcast(mani[analysis_grade == TRUE], family ~ grid_um,
            value.var = "column", fun.aggregate = length))
say("\n   by tier:")
print(mani[analysis_grade == TRUE, .N, by = tier][order(-N)])
say("\n   by family, with median usable n and events:")
print(mani[analysis_grade == TRUE,
           .(N = .N, median_n = median(n_nonNA_832), median_events = median(n_DDFS_events),
             n_selfpair = sum(is_self_pair), n_abundance_driven = sum(abundance_driven),
             n_priorclaim_MF = sum(prior_claim_MF)), by = family][order(-N)])

say("\nCompositional closure (LIS): ", uniqueN(mani[family == "LIS"]$compositional_set),
    " sets of 4 quadrants. Each set sums to exactly 1.0 per row.")
q <- c("aHI_bHI", "aHI_bLO", "aLO_bHI", "aLO_bLO")
devmax <- 0; nchk <- 0
for (g in c(50, 75, 100, 150)) for (p in c("CD8_to_CK_only", "M2_to_CD8", "B_cells_to_CK_only")) {
  s <- Reduce(`+`, lapply(q, function(x) primary[[paste0("LIS_g", g, "|", p, "|", x)]]))
  ok <- !is.na(s); nchk <- nchk + sum(ok)
  devmax <- max(devmax, max(abs(s[ok] - 1)))
}
say("   verified on ", nchk, " rows: max |sum-1| = ", format(devmax, digits = 3),
    "  -> do not test all four quadrants as independent features.")

say("\nAbundance-proxy warning (|rho| > 0.5 vs a clinical mIF density), analysis-grade only:")
print(mani[analysis_grade == TRUE, .(N = .N, abundance_driven = sum(abundance_driven),
                                     pct = round(100 * mean(abundance_driven), 1)),
           by = .(family, is_self_pair)][order(family, is_self_pair)])

say("\nMissingness is driven by cell-type availability, not by grid size")
say("median %NA by the cell type appearing as ANCHOR (min_cells_per_type = 10 per core):")
print(mani[family != "LAT", .(features = .N, median_pctNA = round(median(pct_NA_832), 1),
                              analysis_grade = sum(analysis_grade)), by = anchor][order(median_pctNA)])
say("\nSo at the >=80% rule, B_cells (median ",
    round(mani[anchor == "B_cells" & family != "LAT", median(pct_NA_832)], 1),
    "% NA) and Myeloid (median ",
    round(mani[anchor == "Myeloid" & family != "LAT", median(pct_NA_832)], 1),
    "% NA) are removed entirely.")
bmax <- mani[anchor == "B_cells" | target == "B_cells", max(n_nonNA_832)]
bev  <- mani[(anchor == "B_cells" | target == "B_cells") & n_nonNA_832 == bmax, max(n_DDFS_events)]
say("\n   B_cells hard limit: the single best B_cells feature is measurable in only ",
    bmax, "/832 patients (", bev, " events).")
say("   Cause: min_cells_per_type = 10 per core, but median B_cell density is ~4.7/mm2 on",
    " ~0.95 mm2 cores (~4-5 cells).")
say("   so the lattice lineage cannot address B cells. Any B_cells lattice result is",
    " computed on a B-cell-high selected half of the cohort, which is selection on the exposure.")
say("   Use the point-process lineage (PCF / LFEr) for B cells instead.")
say("   B_cells is precisely the un-claimed territory the study wants. Two relaxed sets")
say("   are therefore also flagged in the manifest, to be used only with the reduced n stated:")
for (nm in c("analysis_grade_relaxed70", "analysis_grade_relaxed50")) {
  s <- mani[get(nm) == TRUE]
  say(sprintf("   %-26s %4d features | types = %s",
              nm, nrow(s), paste(sort(unique(na.omit(c(s$anchor, s$target)))), collapse = ",")))
}
print(mani[analysis_grade_relaxed50 == TRUE & analysis_grade == FALSE,
           .(N = .N, median_n = median(n_nonNA_832), median_events = median(n_DDFS_events)),
           by = .(family, anchor)][order(-N)])

say("\nPrior-claim (MF-proximity: macrophage<->T-cell) among analysis-grade: ",
    sum(mani[analysis_grade == TRUE]$prior_claim_MF), " features",
    ", report as consistent with prior work, not as new.")

say("\nUnclaimed territory among analysis-grade (CK_only / B_cells / Myeloid involved):")
UNCL <- c("CK_only", "B_cells", "Myeloid")
say("   ", sum(mani[analysis_grade == TRUE & !prior_claim_MF][
       anchor %in% UNCL | target %in% UNCL, .N]), " features")

say("\nDONE ", format(Sys.time()))
})

# ---- step_F110_direction_tables.R: direction tables of the spatial measures ----------------------
local({
# Producer of the direction tables F34b_direction.tsv and F34c_direction_early.tsv, which anchor
# Supplementary Figure 3B. higher_in_young is the age gap in the measure in SD of the full 832 cohort
# (z on the full 832 before subsetting), not of the analysis frame, HR_measure is the HR per full-832 SD.
# p_measure, age_HR_before, age_HR_after and pct do not depend on this choice. higher_in_young does not
# depend on the endpoint, and is checked against the stored tables below.
# Run order: this script, then step_F2Fopt_D.R, then step_F2_build_figure2.R.
suppressWarnings(suppressMessages({ library(foreign); library(survival); library(data.table) }))
options(warn = 1, width = 250, digits = 15)
SCR <- "output/tables"

d <- suppressWarnings(read.spss("data/bcy_mif/BCY_workingr_832_updated_211024.sav",
     use.value.labels = TRUE, to.data.frame = TRUE, max.value.labels = Inf, trim.factor.names = TRUE))
d <- bcy_apply_endpoint_fix(d)
S9 <- fread("data/derived/S9_combined_lymphoid_lattice_per_case.tsv", sep = "\t", na.strings = c("NA",""))
MM <- fread("data/derived/F32_mass_vs_area.tsv", sep = "\t")
k9 <- match(as.character(d$AnnUnit), as.character(S9$AnnUnit))
km <- match(as.character(d$AnnUnit), as.character(MM$AnnUnit))
q9 <- function(q) as.numeric(S9[[sprintf("LYM::LIS_g75|CK_only_to_Lymphoid|%s", q)]])[k9]
gm <- function(c) as.numeric(MM[[c]])[km]
num <- function(v) as.numeric(d[[v]])
z <- function(x){ x <- as.numeric(x); o <- is.finite(x); (x - mean(x[o]))/sd(x[o]) }

d$t <- num("DDFStime2021"); d$e <- as.integer(as.character(d$DDFScens2021) == "Distant recurrence")
d$age2 <- factor(ifelse(grepl("^<", as.character(d$Age_cat_2)), "<40", ">=40"), levels = c(">=40","<40"))
d$El <- factor(as.character(d$Elston_final_NE)); d$St <- factor(as.character(d$Stage_TNM_44))
d$Sy <- factor(as.character(d$Syst_treat_NE));   d$Dm <- factor(as.character(d$diadtm_final))
LUM   <- d$Subtype_BCY21 %in% c("Lum A","Lum B")
EARLY <- as.character(d$Stage_TNM_44) %in% c("Stage I","Stage IIa")

hh <- q9("aHI_bHI"); hl <- q9("aHI_bLO"); lh <- q9("aLO_bHI"); ll <- q9("aLO_bLO")
M <- list(
  "lymphocyte density (all)"    = log1p(rowSums(cbind(num("CD8_T"),num("CD4_T"),num("CD20_T"),
                                                      num("CD8_S"),num("CD4_S"),num("CD20_S")))),
  "evenness of stromal cells"   = -gm("conc_str"),
  "stromal area lymph-rich"     = gm("area_str"),
  "stromal restriction c/(c+d)" = ifelse((lh+ll) > 0, lh/(lh+ll), NA_real_),
  "coverage a+c"                = hh + lh,
  "association log(ad/bc)"      = log(pmax(hh,1e-6)*pmax(ll,1e-6)/(pmax(hl,1e-6)*pmax(lh,1e-6))))

CLIN <- "El + St + Sy + Dm"
row1 <- function(nm, sub) {
  v  <- M[[nm]]
  vz <- z(v)                       # z-scored on the full 832, before subsetting
  D <- data.frame(x = v, xF = vz, time = d$t, ev = d$e, age2 = d$age2,
                  El = d$El, St = d$St, Sy = d$Sy, Dm = d$Dm)[sub, ]
  D <- D[complete.cases(D), ]; D <- D[D$St != "Stage missing", ]; D$St <- droplevels(D$St)
  D$xz <- z(D$x)                   # within-frame z for the Cox model
  m  <- summary(coxph(Surv(time,ev) ~ xF + age2 + El + St + Sy + Dm, data = D))$coefficients["xF", ]
  b0 <- unname(coef(coxph(as.formula(paste0("Surv(time,ev)~age2+",CLIN)), data = D))["age2<40"])
  b1 <- unname(coef(coxph(as.formula(paste0("Surv(time,ev)~age2+xz+",CLIN)), data = D))["age2<40"])
  data.table(measure = nm,
             higher_in_young = mean(D$xF[D$age2 == "<40"]) - mean(D$xF[D$age2 != "<40"]),
             HR_measure = exp(m[1]), p_measure = m[5],
             age_HR_before = exp(b0), age_HR_after = exp(b1), pct = 100*(b1/b0 - 1),
             n = nrow(D), events = sum(D$ev))
}
build <- function(sub) rbindlist(lapply(names(M), row1, sub = sub))

E <- build(LUM & EARLY)
A <- build(LUM)

cmp <- function(NEW, path, tag) {
  OLD <- fread(path, sep = "\t")
  setkey(OLD, measure)
  cat("\n#### ", tag, "  (", path, ")\n", sep = "")
  cols <- c("higher_in_young","HR_measure","p_measure","age_HR_before","age_HR_after","pct")
  for (cc in cols) {
    dd <- max(abs(NEW[[cc]] - OLD[match(NEW$measure, OLD$measure)][[cc]]))
    rel <- max(abs((NEW[[cc]] - OLD[match(NEW$measure, OLD$measure)][[cc]]) /
                   pmax(abs(OLD[match(NEW$measure, OLD$measure)][[cc]]), 1e-12)))
    cat(sprintf("   %-16s  max abs diff %.3e   max rel diff %.3e\n", cc, dd, rel))
  }
}
cat("\nregime BCY_FIX_DDFS = ", Sys.getenv("BCY_FIX_DDFS", unset = "(default=on)"), "\n", sep="")
cmp(E, "data/derived/F34c_direction_early.tsv", "EARLY I-IIa")
cmp(A, "data/derived/F34b_direction.tsv",       "ALL STAGES")

# ---- Check: higher_in_young must reproduce the stored direction tables exactly ---------------
# higher_in_young does not depend on the endpoint, so it checks that this script uses the same
# definition as the stored table. A difference above 1e-9 means the definition is wrong.
for (pr in list(list(E, "data/derived/F34c_direction_early.tsv"),
                list(A, "data/derived/F34b_direction.tsv"))) {
  NEW <- pr[[1]]; OLD <- fread(pr[[2]], sep = "\t")
  m <- match(NEW$measure, OLD$measure)
  stopifnot("higher_in_young does not reproduce the stored table. The definition is wrong" =
              all(!is.na(m)) &&
              max(abs(NEW$higher_in_young - OLD$higher_in_young[m])) < 1e-9)
}
cat("\n[asserted] higher_in_young reproduces both stored tables exactly (endpoint-independent)\n")

COLS <- c("measure","higher_in_young","HR_measure","p_measure","age_HR_before","age_HR_after","pct")
fwrite(E[, ..COLS], file.path(SCR, "F34c_direction_early.tsv"), sep = "\t")
fwrite(A[, ..COLS], file.path(SCR, "F34b_direction.tsv"), sep = "\t")
cat("\n--- EARLY I-IIa ---\n"); print(E[, ..COLS], row.names = FALSE)
cat("\n--- ALL STAGES ---\n");  print(A[, ..COLS], row.names = FALSE)
cat("\n[written] output/tables/F34c_direction_early.tsv and F34b_direction.tsv\n")
})
