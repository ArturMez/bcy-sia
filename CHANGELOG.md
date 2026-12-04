# Changelog

## 1.1.2 (2026-12-04)

- Figures as in the manuscript. Figure 2 is drawn as a single row of panels with its text at 7 pt, 180 mm wide and
  about 70 mm tall (`R/04_Figure2_TILs_and_age.R`). This replaces the two-row layout of 1.1.0 and the equal-width
  charts of 1.1.1.
- Figures 3 and 4, Supplementary Figures 1, 3, 4 and 5 and the panel C overlay of Supplementary Figure 2 are drawn
  in their approved layouts again, with the page and type sizes they had before 1.1.0 (`R/00_functions.R`: type
  floor 5 pt). The taller pages of 1.1.0 are withdrawn.
- Comments reworded. Analyses and table values are unchanged.

## 1.1.1 (2026-12-03)

- Figure 2A: the two bar charts now have equal width.
- New Supplementary Table 6 (immune-cell density and share in the tumour compartment by age), written by a new
  section of `R/04_Figure2_TILs_and_age.R` (`output/tables/F116_localization_by_age.tsv`).
- The later supplementary tables are renumbered 7 to 12.
- Other analyses and table values are unchanged.

## 1.1.0 (2026-12-03)

- First public version, with the code for the article.
- Archive: Zenodo, DOI 10.5281/zenodo.24785896 (all versions).
- Figures redrawn so that all text is at least 7 pt at the printed width of 180 mm (`R/00_functions.R`: subtitle,
  tick and annotation sizes 7 pt, type floor 7 pt). Figures 2, 3 and 4 and Supplementary Figures 1, 3, 4 and 5 have
  new layouts on taller pages, and the panel C overlay of Supplementary Figure 2 is drawn at its printed size.
- Commas instead of bar separators in figure text, and the sign "≥" in place of ">=" in age labels.
- Analyses and table values are unchanged.

## 1.0.0 (2026-12-01)

- First version, for the manuscript shared with the co-authors on 2026-12-01. It holds only the scripts that produce
  the results, figures and tables reported in the manuscript, merged into a small number of scripts. Side analyses
  and tests are not included.
- Checked by a full run of all scripts from an empty `output/` folder: every table of values equals the output of the
  original scripts (identical or within 1e-9), and every figure page is pixel-identical.
