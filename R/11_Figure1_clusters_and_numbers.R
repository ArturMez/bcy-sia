# =====================================================================================
# 11_Figure1_clusters_and_numbers.R: Figure 1: the four immune clusters (panels F and G)
# and two Figure 1 results that no other table stores.
#
# Published items: Figure 1 F/G clusters -> output/tables/F1G_cluster_assignment.tsv and
# F1G_cluster_profiles.tsv. Text of the Figure 1 paragraph: subtype distribution of the 832 women
# and the Spearman correlations of Figure 1C -> output/tables/Figure1_numbers.tsv.
# (The Figure 1 PDF itself is an Illustrator assembly and is not produced by code.)
#
# Run from the repository root:  Rscript R/11_Figure1_clusters_and_numbers.R
#
# Inputs (under data/): spatial/bcy_spatial_clinical.tsv (written by step_S1, per-case table with
#   densities and Subtype_BCY21), bcy_mif/BCY_workingr_832_updated_211024.sav (digital densities
#   and visual TIL grade, for the correlations).
# Outputs: output/tables/F1G_cluster_assignment.tsv, F1G_cluster_profiles.tsv, Figure1_numbers.tsv.
#
# Original script merged: step_F1G_clusters.R, followed by one new section (no original script) that
# computes two results of the Figure 1 text:
#   (a) subtype distribution of the 832 women: Subtype_BCY21 counts and percentages, HER2-positive
#       = "Lum Her2" + "Her2 exp", "Unclassified" = the 56 tumours with no subtype.
#   (b) Spearman correlation (cor.test, method "spearman", exact = FALSE) between the digital
#       density of CD4, CD8 and CD20 (whole tissue and stroma only, the two bar charts of Figure
#       1C) and the visual mTIL grade (Re_Inflammatory_1: None or mild = 1, Moderate = 2,
#       Strong = 3, "Missing" excluded).
# =====================================================================================

source("R/00_functions.R")

# ---- step_F1G_clusters.R: four immune clusters (Figure 1 F and G) --------------------------------------
local({
# Four immune clusters of all 832 women (Figure 1F and G). Six densities -> square root ->
# patient-by-patient distance (1 - Pearson correlation) -> ward.D2 -> cutree(4), densities are not
# scaled. Unclassified tumours are included. The k = 2 arm that forms one whole k = 4 cluster is
# cluster "2", which gives the labels 1.1, 1.2, 1.3 and 2. Stage I + IIa = 378 + 232 = 610 women.
suppressWarnings(suppressMessages({ library(survival); library(data.table) }))
MK <- c("CD4","CD8","CD20","M1","M2","Myeloid")

P <- fread("data/spatial/bcy_spatial_clinical.tsv",
           select = c("AnnUnit", MK, "DDFS_time","DDFS_event","BCSS_time","BCSS_event",
                      "Subtype_BCY21","Stage_TNM_44"))
P <- P[complete.cases(P[, ..MK])]
stopifnot(nrow(P) == 832)

d <- as.data.frame(P[, ..MK]); rownames(d) <- P$AnnUnit
d <- d^(1/2); d[d == 0] <- 1e-9
df <- data.matrix(d)
hc <- hclust(as.dist(1 - cor(t(df))), method = "ward.D2")
k2 <- cutree(hc, 2); k4 <- cutree(hc, 4)

# the k=2 arm that is a whole k=4 cluster is published cluster "2"
lone <- as.integer(names(which(table(k4[k2 == which.min(table(k2))]) > 0)))
stopifnot(length(lone) == 1)

prof <- aggregate(df, by = list(k4 = k4), mean)
lymph <- prof$CD4 + prof$CD8 + prof$CD20
myelo <- prof$M2 + prof$Myeloid
branch1 <- setdiff(prof$k4, lone)
inflamed <- branch1[which.max(lymph[branch1])]                 # most lymphocytes
macro    <- branch1[which.max(myelo[branch1])]                 # most macrophage/myeloid
mixed    <- setdiff(branch1, c(inflamed, macro))               # the remainder
stopifnot(length(mixed) == 1)

LAB <- setNames(rep(NA_character_, 4), as.character(1:4))
LAB[as.character(lone)]     <- "2"
LAB[as.character(mixed)]    <- "1.1"
LAB[as.character(inflamed)] <- "1.2"
LAB[as.character(macro)]    <- "1.3"
NAME <- c("1.1" = "Mixed", "1.2" = "Immune inflamed",
          "1.3" = "Macrophage/myeloid", "2" = "Immune desert")

P[, cluster := LAB[as.character(k4)]]
P[, cluster_name := NAME[cluster]]
P[, early_stage := Stage_TNM_44 %in% c("Stage I", "Stage IIa")]
stopifnot(sum(P$early_stage) == 610)

cat("cluster sizes and profiles:\n")
out <- P[, .(n = .N), by = .(cluster, cluster_name)][order(cluster)]
pr  <- as.data.table(prof)[, k4 := LAB[as.character(k4)]]
print(merge(out, pr, by.x = "cluster", by.y = "k4"))

for (sub in list(list("all 832", rep(TRUE, nrow(P))), list("early stage", P$early_stage))) {
  q <- P[sub[[2]]][is.finite(DDFS_time) & !is.na(DDFS_event)]
  cat(sprintf("\n--- %s: n = %d, %d events ---\n", sub[[1]], nrow(q), sum(q$DDFS_event)))
  cx <- coxph(Surv(DDFS_time, DDFS_event) ~ relevel(factor(cluster), ref = "1.2"), data = q)
  s <- summary(cx)$coefficients
  for (i in seq_len(nrow(s)))
    cat(sprintf("   %-28s HR %.2f  p = %.4g\n",
                sub("^relevel.*ref = \"1.2\"\\)", "vs 1.2: ", rownames(s)[i]), s[i,2], s[i,5]))
}

fwrite(P[, .(AnnUnit, cluster, cluster_name, early_stage)],
       "output/tables/F1G_cluster_assignment.tsv", sep = "\t")
fwrite(merge(out, pr, by.x = "cluster", by.y = "k4"),
       "output/tables/F1G_cluster_profiles.tsv", sep = "\t")
cat("\nwrote output/tables/F1G_cluster_assignment.tsv and F1G_cluster_profiles.tsv\n")
})

# ---- NEW section (no original script): Figure 1 numbers that no table stores -------------------
local({
  suppressWarnings(suppressMessages({ library(foreign); library(data.table) }))
  dir.create("output/tables", showWarnings = FALSE, recursive = TRUE)
  ROWS <- list()
  add <- function(...) ROWS[[length(ROWS) + 1]] <<- data.table(...)

  # (a) subtype distribution of the 832 women (Figure 1A)
  P <- fread("data/spatial/bcy_spatial_clinical.tsv", select = c("AnnUnit", "Subtype_BCY21"))
  stopifnot(nrow(P) == 832, !anyNA(P$Subtype_BCY21))
  N <- nrow(P)
  grp <- c("Lum A" = "Luminal A-like", "Lum B" = "Luminal B-like", "Triple neg" = "Triple-negative",
           "Lum Her2" = "HER2-positive", "Her2 exp" = "HER2-positive", "Unclassified" = "Unclassified")
  stopifnot(all(P$Subtype_BCY21 %in% names(grp)))
  P[, group := grp[Subtype_BCY21]]
  for (g in c("Luminal A-like", "Luminal B-like", "Triple-negative", "HER2-positive", "Unclassified")) {
    n <- P[group == g, .N]
    add(analysis = "subtype_distribution", item = g, n = n, n_total = N,
        value = round(100 * n / N, 1), p_value = NA_real_, note = "percent of the 832 women")
  }
  for (s in c("Lum A", "Lum B", "Triple neg", "Lum Her2", "Her2 exp", "Unclassified")) {
    n <- P[Subtype_BCY21 == s, .N]
    add(analysis = "subtype_distribution_detail", item = s, n = n, n_total = N,
        value = round(100 * n / N, 1), p_value = NA_real_, note = "Subtype_BCY21 level")
  }

  # (b) Spearman: digital densities vs visual mTIL grade (Figure 1C)
  sav <- suppressWarnings(read.spss("data/bcy_mif/BCY_workingr_832_updated_211024.sav",
           use.value.labels = TRUE, to.data.frame = TRUE, max.value.labels = Inf, trim.factor.names = TRUE))
  D <- as.data.table(sav)
  stopifnot(nrow(D) == 832)
  grade <- c("None or mild" = 1, "Moderate" = 2, "Strong" = 3)
  v <- unname(grade[as.character(D$Re_Inflammatory_1)])
  for (suf in c("", "_S")) for (k in c("CD4", "CD8", "CD20")) {
    x <- suppressWarnings(as.numeric(D[[paste0(k, suf)]]))
    ok <- is.finite(x) & is.finite(v)
    ct <- suppressWarnings(cor.test(x[ok], v[ok], method = "spearman", exact = FALSE))
    add(analysis = "spearman_density_vs_visual_mTIL", item = paste0(k, if (suf == "") " whole tissue" else " stroma only"),
        n = sum(ok), n_total = 832L, value = unname(ct$estimate), p_value = ct$p.value,
        note = "Spearman rho; visual grade 1-3")
  }
  OUTT <- rbindlist(ROWS)
  fwrite(OUTT, "output/tables/Figure1_numbers.tsv", sep = "\t")
  rr <- OUTT[analysis == "spearman_density_vs_visual_mTIL"]
  cat("\nFigure 1 numbers\n"); print(OUTT[analysis != "subtype_distribution_detail"], digits = 4)
  cat(sprintf("Spearman rho range %.2f-%.2f, largest p = %.2g\n", min(rr$value), max(rr$value), max(rr$p_value)))
  cat("wrote output/tables/Figure1_numbers.tsv\n")
})
