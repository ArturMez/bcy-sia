# Signature of immune activation (SIA) in early luminal breast cancer

Analysis code for the manuscript *Immune balance refines recurrence-risk stratification beyond Ki67 in early luminal breast cancer: a population-based cohort enriched for young women, with external validation*.

Version 1.1.2 (4 December 2026) accompanies the manuscript. Version 1.0.0 was shared with the co-authors on 1 December 2026, and `CHANGELOG.md` lists the changes.

## Overview

This repository contains the scripts that compute the results reported in the manuscript: the numbers in the text, the figures and the values of the supplementary tables. The analysis starts from per-patient tables. For the BCY cohort (832 women) these are the clinical data, the cell densities from multiplex immunofluorescence (mIF) and the spatial measures per tissue core and per patient. For the three transcriptomic cohorts (METABRIC, TCGA-BRCA and SCAN-B) they are public expression and clinical data. The steps that compute spatial measures from cell positions are not part of this repository, and their per-core and per-patient results are inputs here (see Input data files). Side analyses and checks that produce no published result are not included.

The scripts were merged from the original analysis scripts, and the analysis itself is unchanged. File paths were made relative to the repository root, and each original script became one section of a merged script, wrapped in `local()` and headed by the name of the original script. A few lines that only copied files between folders were removed, and a comment marks every other change made for this layout.

## The signature of immune activation (SIA)

In tissue, SIA is the density of CD8+ cells divided by the sum of the densities of CD8+ cells and CD68+CD163+ (M2-like) macrophages. It is standardized, untransformed, across all 832 women and divided into cohort-wide tertiles (cut-points 0.600 and 0.876). In the transcriptomic cohorts, SIA is CD8A / (CD8A + C1q), where C1q is the mean of C1QA, C1QB and C1QC. The ratio is formed on linear expression values, and METABRIC log2 intensities are back-transformed first. Hazard ratios are given per standard deviation within each cohort. The primary analysis is SIA and distant disease-free survival (DDFS) in stage I-IIa Luminal A-like and B-like disease.

## Repository structure

```
|-- python/
|   `-- 01_download_external_data.py      # METABRIC and SCAN-B expression and clinical data
|-- R/
|   |-- 00_functions.R                     # shared functions, sourced by every script
|   |-- 02_endpoints_and_tcga_hne.R        # corrected endpoint times, TCGA-BRCA H&E features
|   |-- 03_spatial_tables.R                # per-patient spatial tables of the BCY cohort
|   |-- 04_Figure2_TILs_and_age.R          # Figure 2, Supplementary Figure 3, Supplementary Table 6
|   |-- 05_external_cohorts_SIA.R          # SIA in METABRIC, TCGA-BRCA and SCAN-B
|   |-- 06_Figure3_SIA_and_outcome.R       # Figure 3, Supplementary Figure 4
|   |-- 07_Figure4_Ki67_and_young.R        # Figure 4, Supplementary Table 10
|   |-- 08_Supplementary_Figures_1_2C_5.R  # Supplementary Figures 1, 2C and 5
|   |-- 09_Supplementary_Table_values.R    # Supplementary Tables 1-5, 7, 9, 11 and 12
|   |-- 10_deconvolution_M1_M2.R           # Supplementary Table 8
|   `-- 11_Figure1_clusters_and_numbers.R  # Figure 1: clusters and numbers
|-- CHANGELOG.md
|-- CITATION.cff
|-- LICENSE
`-- README.md
```

All scripts are run from the repository root. They read inputs from `./data/` and write results to `./output/tables/` and `./output/figures/`. Two scripts also write tables under `./data/`: script 02 writes `data/bcy_mif/BCY_endpoint_time_patch.tsv` and script 03 writes the per-patient spatial tables in `data/spatial/`.

## Script descriptions and output mapping

### 00 - Shared functions (R)

**Script:** `R/00_functions.R`

Sourced by every script. It holds the figure style (palette, type sizes in points at the printed width of 180 mm, with a floor of 5 pt, and a check of the PDF device, see Software environment), the correction of the BCY endpoint times (`bcy_apply_endpoint_fix()`, applied right after the clinical file is read) and the loaders of the external cohorts (`external_cohorts()` and the TCGA-BRCA H&E feature table).

---

### 01 - Public data of METABRIC and SCAN-B (Python)

**Script:** `python/01_download_external_data.py`

Downloads the expression of the SIA genes, the proliferation genes and the MCP-counter markers for METABRIC (cBioPortal) and SCAN-B (GEO GSE202203 and Mendeley Data), with the clinical data of SCAN-B, and writes them to `data/metabric/` and `data/scanb/`. The whole expression matrices used by script 10 and the TCGA-BRCA files are not downloaded by this script (see Input data files).

**Dependencies:** Python 3.8+, pandas

---

### 02 - Endpoint times and TCGA-BRCA H&E features (R)

**Script:** `R/02_endpoints_and_tcga_hne.R`

Builds the corrected endpoint times of the BCY cohort. In the working file the follow-up time does not always end at death for patients who died, and the corrected time to death is the recorded date of death minus the date of diagnosis. The table is read by every survival analysis of the BCY cohort. The script also prepares the H&E-derived features of TCGA-BRCA used for Figure 2B.

| Output | Description |
|-------|-------------|
| `data/bcy_mif/BCY_endpoint_time_patch.tsv` | Corrected BCSS and DDFS times of the 832 women |
| `A10_pathexplore_tcga_features.tsv` | TCGA-BRCA H&E features, luminal tumours (Figure 2B) |

**Dependencies:** R, data.table, foreign, survival

---

### 03 - Per-patient spatial tables (R)

**Script:** `R/03_spatial_tables.R`

Joins the per-core spatial and lattice measures to the clinical data, applies the core curation and writes one table per patient (`data/spatial/bcy_spatial_clinical.tsv`, `bcy_spatial_clinical_curated.tsv`, `bcy_lattice_clinical.tsv`, with feature manifests and build logs). It then writes the age-direction tables of the spatial measures (`F34b_direction.tsv`, `F34c_direction_early.tsv`) and checks them against the stored reference tables in `data/derived/`. These are the inputs of Figure 2 and Supplementary Figure 3.

**Dependencies:** R, data.table, foreign, survival

---

### 04 - Figure 2, Supplementary Figure 3 and Supplementary Table 6 (R)

**Script:** `R/04_Figure2_TILs_and_age.R`

| Output | Description |
|-------|-------------|
| **Figure 2** | Immune infiltration, age and the measurement of TILs in Luminal A and B disease (A-D), `output/figures/Figure_2.pdf` |
| **Suppl. Fig. 3** | Spatial organization of the lymphocyte infiltrate and age (A, B), `output/figures/Supplementary_Figure_3.pdf` |
| **Suppl. Table 6** | Immune-cell density and share in the tumour compartment by age, young against older women in Luminal A and B disease of stage I-IIa (`F116_localization_by_age.tsv`) |
| Text | Immune composition by age (`F43_composition_global.tsv`, `F43_composition_shares.tsv`), and age against each infiltration measure as Cliff's delta with a bootstrap 95% CI, in all stages and in stage I-IIa (`F26_1_age_infiltration.tsv`) |

The tables behind the panels are written to `output/tables/` (`F2B_age_gradient_forest.tsv`, `F2X_age_validation_forest.tsv`, `F2D_age_rows.tsv`, `F2_visual_vs_digital.tsv` and others named in the script header).

**Dependencies:** R, data.table, foreign, survival

---

### 05 - SIA in the external cohorts (R)

**Script:** `R/05_external_cohorts_SIA.R`

Transcriptomic SIA in METABRIC, TCGA-BRCA and SCAN-B under one adjustment regime (age and stage), its components, SIA within the proliferation-high half of each cohort, the stage windows, the young patients and the fixed-effect pooled estimates.

| Output | Description |
|-------|-------------|
| **Fig. 3C** (external rows) | `F89_three_cohort_forest.tsv`, `F53_metabric_cd8_m2_sia.tsv` |
| **Fig. 4D** | `F89_sia_within_proliferation.tsv` |
| Text | Pooled HR across the three cohorts, 4,297 patients and 457 events (`F107_pooled_external_replication.tsv`) |
| Suppl. Tables | Values used by script 09 for Supplementary Tables 1, 2, 3, 11 and 12 (`F84`, `F88`, `F89`, `F93` and `F107` tables) |

**Dependencies:** R, data.table, foreign, survival

---

### 06 - Figure 3 and Supplementary Figure 4 (R)

**Script:** `R/06_Figure3_SIA_and_outcome.R`

| Output | Description |
|-------|-------------|
| **Figure 3** | SIA and distant recurrence in early-stage Luminal A and B disease, and across cohorts (A-D), `output/figures/Figure_3.pdf` |
| **Suppl. Fig. 4** | CD8 within tertiles of M2 macrophages (A), and C1q in the single-cell atlas of Wu et al. by marker gate (B) and per tumour (C), `output/figures/Supplementary_Figure_4.pdf` |
| Text | Numbers of the SIA section of the Results (`F44_*.tsv`), optimism-corrected C-index and the paired gain (`F54_bootstrap_corrected_c.tsv`, `F54_bootstrap_corrected_gain.tsv`), absolute risks and SIA by age and by treatment (`F59_*.tsv`) |

The C-index section runs 1,000 bootstrap resamples and an outer bootstrap of 500 resamples with 100 inner resamples each, on 8 cores (about 12 minutes). The single-cell section extracts marker counts from the count matrix with `awk` when `output/tables/F102_scrna_marker_counts.tsv` does not exist yet (about 3 minutes).

**Dependencies:** R, data.table, foreign, survival, parallel, and awk

---

### 07 - Figure 4 and Supplementary Table 10 (R)

**Script:** `R/07_Figure4_Ki67_and_young.R`

| Output | Description |
|-------|-------------|
| **Figure 4** | What SIA adds where Ki67 does not discriminate (A-D), `output/figures/Figure_4.pdf` |
| **Suppl. Table 10** | Figure 4 recomputed at Ki67 thresholds of 14%, 20% and 30% (`F111_ki67_threshold_sensitivity.tsv`) |
| Text | Ki67 by age, SIA against Ki67 and the young Ki67-high group (`F61_*.tsv`, `F73_*.tsv`) |

**Dependencies:** R, data.table, foreign, survival

---

### 08 - Supplementary Figures 1, 2C and 5 (R)

**Script:** `R/08_Supplementary_Figures_1_2C_5.R`

| Output | Description |
|-------|-------------|
| **Suppl. Fig. 1** | Construction of the study population and definition of every cohort (A, B), `output/figures/Supplementary_Figure_1.pdf` |
| **Suppl. Fig. 2C** | Breast cancer-specific survival by surrogate subtype, `output/figures/FS1_panels/Supp2C_overlay.pdf` |
| **Suppl. Fig. 5** | Immune infiltration and age (A-D), `output/figures/Supplementary_Figure_5.pdf`, with the myeloid models of panel C (`F2C_draft_myeloid_log.tsv`, `F105_myeloid_two_endpoints_log.tsv`) |

The original script names do not follow today's figure numbers: `step_FS5` draws Supplementary Figure 1 and `step_FS2` draws Supplementary Figure 5.

**Dependencies:** R, data.table, foreign, survival

---

### 09 - Values of the supplementary tables (R)

**Script:** `R/09_Supplementary_Table_values.R`

Writes the values of the supplementary tables as TSV files. The Word file of the supplementary tables was typeset from these files. The file names follow an older numbering:

| Supplementary Table | Content | File |
|-------|-------------|------|
| **1** | Models quoted in the text and shown in no figure | `Supplementary_Table_5.tsv` |
| **2** | Stage windows and their sensitivities | `Supplementary_Table_7.tsv` |
| **3** | External SIA models as prespecified and as published | `Supplementary_Table_10.tsv` |
| **4** | Patient and tumour characteristics by age group | `Supplementary_Table_1.tsv` |
| **5** | Visual mTIL score and digital measures against DDFS | `Supplementary_Table_3.tsv` |
| **6** | Immune-cell density and share in the tumour compartment by age | written by script 04 (`F116_localization_by_age.tsv`) |
| **7** | Late recurrence: five-year landmark and time-varying effect | `F112_landmark.tsv` (with `F55_ph_timevarying.tsv`) |
| **8** | SIA with CD68+CD163- macrophages in the denominator | written by script 10 |
| **9** | Proliferation and SIA compared in both directions | `Supplementary_Table_6.tsv` |
| **10** | Ki67 thresholds of 14%, 20% and 30% | written by script 07 |
| **11** | SIA tertiles in the proliferation-high half of the external cohorts | `Supplementary_Table_9.tsv` |
| **12** | SIA in the external cohorts by age threshold | `Supplementary_Table_8.tsv` |

The script also refits the numbers quoted in the Abstract (`F71_abstract_number_audit.tsv`), tests proportional hazards (`F55_ph_timevarying.tsv`) and writes the follow-up completeness analysis of the Discussion (`F114_followup_completeness.tsv`). Two sections compute numbers of the text that no table above holds: the BCY estimates of the Results and the Discussion such as the stage contrasts, the ratios of hazard ratios by age and by stage group and the ten-year risks by age (`F109_ddfs_round_manuscript_numbers.tsv`), and the analysis of SIA and chemotherapy in the Discussion (`F91_chemo_interaction_scope_LOG.txt`).

**Dependencies:** R, data.table, foreign, survival

---

### 10 - M1-like macrophages in place of M2-like macrophages (R)

**Script:** `R/10_deconvolution_M1_M2.R`

Deconvolution of M1-like and M2-like macrophages in the three transcriptomic cohorts (quanTIseq, xCell, consensusTME and a re-implementation of CIBERSORT with the LM22 matrix), and SIA with the M1 arm in place of the M2 arm, in these cohorts and in the BCY cohort.

| Output | Description |
|-------|-------------|
| **Suppl. Table 8** | The signature with CD68+CD163- macrophages in place of CD68+CD163+ cells (`ST9_sia_m1_vs_m2.tsv`) |
| Text | Denominator specificity: the M1-based and M2-based ratio in the BCY cohort (`F54_forest_variants.tsv`) and in the transcriptomic cohorts (`F96_sia_m1_vs_m2_external.tsv`) |

The deconvolution results are cached in `output/tables/*.rds` and computed only when a cache file is absent. Computing them needs the immunedeconv and xCell packages. The section on the whole SCAN-B cohort is slow and needs several GB of memory.

**Dependencies:** R, data.table, foreign, survival, e1071, parallel, and immunedeconv and xCell for the caches

---

### 11 - Figure 1: clusters and numbers (R)

**Script:** `R/11_Figure1_clusters_and_numbers.R`

| Output | Description |
|-------|-------------|
| **Fig. 1F, 1G** | Four immune clusters from the six cell densities (square root, 1 - Pearson distance, Ward linkage), all 832 women (`F1G_cluster_assignment.tsv`, `F1G_cluster_profiles.tsv`) |
| **Fig. 1A, 1C** (numbers in the text) | Subtype distribution of the 832 women, and Spearman correlations of the CD4, CD8 and CD20 densities with the visual mTIL grade (`Figure1_numbers.tsv`) |

**Dependencies:** R, data.table, foreign, survival

---

### Figure pages

Figures 2, 3 and 4 and Supplementary Figures 1, 3, 4 and 5 are drawn as complete pages by scripts 04, 06, 07 and 08, in the layouts of the manuscript. Figure 2 is a single row of panels set at 7 pt, 180 mm wide and about 70 mm tall. Two pages were assembled outside this repository:

- **Figure 1** was assembled by hand from panels made with an earlier version of the analysis. Script 11 recomputes its clusters (panels F and G) and the numbers quoted for panels A and C.
- **Supplementary Figure 2**: panels A and B are image montages (image processing and the marker combinations that define the cell types), and the page was assembled by a layout script that is not included. Panel C is drawn by script 08.

The patient-flow counts of Supplementary Figure 1A come from the assembly of the cohort and are entered as numbers in script 08.

## Data availability

The clinical and mIF data of the BCY cohort are not publicly available because of patient privacy regulations. Requests for data access should be directed to the corresponding author. The external data are public: METABRIC through cBioPortal, SCAN-B through GEO (GSE202203) and Mendeley Data (doi:10.17632/yzxtxn4nmd), TCGA-BRCA through the Genomic Data Commons and the TCGA Pan-Cancer Clinical Data Resource, and the single-cell atlas of Wu et al. (Nat Genet 2021) through GEO (GSE176078).

## Input data files (not included)

**`data/bcy_mif/`** - BCY cohort
- `BCY_workingr_832_updated_211024.sav` - clinical data, endpoints and cell densities of the 832 women (SPSS)
- `Tissue_category_areas.txt` - tissue areas per core and compartment
- `matching_reference.txt` - core-to-patient map
- `BYC_cores_curation.txt` - core quality flags
- `BCY_endpoint_time_patch.tsv` is written by script 02

**`data/other/BCY_cleanfile_notpnr_1158_211024_merged.sav`** - parent clinical database of the BCY series (read by scripts 02 and 09)

**`data/spatial_factory/`** and **`data/lattice_factory/`** - spatial and lattice measures per core and per patient, computed from cell positions outside this repository (`*_per_roi.tsv`, `*_per_case.tsv`, `lattice_factory_meta.json`)

**`data/derived/`** - four tables from steps outside this repository
- `S9_combined_lymphoid_lattice_per_case.tsv` and `F32_mass_vs_area.tsv` - per-patient measures computed from cell positions
- `F34b_direction.tsv` and `F34c_direction_early.tsv` - stored reference tables that script 03 checks its own direction tables against

**`data/metabric/`**
- `brca_metabric_clinical_data-2.tsv` - METABRIC clinical data (cBioPortal)
- `metabric_mrna_selected_genes.tsv`, `metabric_mrna_proliferation.tsv` - written by `python/01`

**`data/scanb/`**
- `scanb_gse202203_clinical.tsv`, `scanb_gse202203_expr_selected_genes.tsv`, `scanb_mendeley_clinical.tsv`, `scanb_mendeley_fpkm_selected_genes.tsv` - written by `python/01`

**`data/tcga_brca/`**
- `TCGA_BRCA_TPM_symbols.rds` - RNA-seq TPM with gene symbols
- `TCGA_BRCA_clin.rds` - clinical data with PAM50 subtype, age and stage
- `TCGA_BRCA_deconv_quantiseq.rds` - quanTIseq fractions of the same samples
- `TCGA_CDR_xena_sp.tsv` - endpoints of the TCGA Pan-Cancer Clinical Data Resource (UCSC Xena)

**`data/pathexplore/TCGA_BRCA_HIFs.tsv`** - H&E-derived features of TCGA-BRCA (PathExplore)

**`data/scrna_breast/Wu_etal_2021_BRCA_scRNASeq/`** - count matrix, genes, barcodes and metadata of GSE176078

**`data/_download/`** - whole expression matrices for script 10
- `GSE202203_TPM_Raw_gene_3207.tsv.gz` (GEO GSE202203)
- `metabric_data_mrna_illumina_microarray.txt` (METABRIC microarray data of the cBioPortal study)
- `scanb_mendeley_full.zip` (Mendeley Data yzxtxn4nmd), unzipped by script 10 into `scanb_mendeley_unzipped/`

**`data/reference/LM22.txt`** - CIBERSORT LM22 signature matrix (Newman et al., Nat Methods 2015)

**`data/other/`** - read by `python/01` only: `mcp_counter_genes.txt` (MCP-counter marker genes) and `SupplTable1_2023-01-13.xlsx` (SCAN-B clinical table, Mendeley Data)

## Execution order

1. `python3 python/01_download_external_data.py`, and place the other input files listed above.
2. The R scripts in numerical order, `Rscript R/02_endpoints_and_tcga_hne.R` to `Rscript R/11_Figure1_clusters_and_numbers.R`. Each script reads tables written by earlier ones: 03 needs 02, 04 needs 02 and 03, 06 and 07 need 05, 08 needs 04 and 05, 09 needs 04 to 07, 10 needs 05 and 11 needs 03.

From an empty `output/` folder the R scripts take about 15 minutes in all on a recent Mac: script 06 about 11 minutes and script 10 about 2 minutes with its caches present, the others less than a minute each.

## Software environment

Tested with R 4.5.1 (Homebrew build for macOS, cairo 1.18 with FreeType) and Python 3.13. Run R with `LANG=en_US.UTF-8`. PDF output uses `cairo_pdf`. Before any figure is drawn, `assert_true_letter_spacing()` in `R/00_functions.R` checks that the PDF device places letters at their exact positions. Some R builds whose cairo uses Pango round each letter position to a whole point, which makes small text too wide, and on such a build the figure sections stop with a message. The tables do not depend on this.

## License and citation

The code is released under the MIT license (`LICENSE`).

When you use this code, please cite the article (citation to be added on publication). The code is at
https://github.com/ArturMez/bcy-sia, and Zenodo archives every version under the DOI 10.5281/zenodo.24785896
(https://doi.org/10.5281/zenodo.24785896). `CITATION.cff` gives the citation of the code in machine-readable form,
and `CHANGELOG.md` lists the versions.
