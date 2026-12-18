# Egyptian *Acinetobacter baumannii* Vaccine & Epidemiology Compendium (v5.0.3 Data Package)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24214866.svg)](https://doi.org/10.5281/zenodo.24214866)
[![PROSPERO](https://img.shields.io/badge/PROSPERO-CRD420261572661-0F766E.svg)](https://www.crd.york.ac.uk/prospero/display_record.php?ID=CRD420261572661)
[![License: CC BY 4.0](https://img.shields.io/badge/License-CC_BY_4.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

Companion repository for the systematic review and meta-analysis submitted to *Frontiers in Immunology* (**Diab AA, Seddek MN**, Benha University, Egypt).  
**PROSPERO:** `CRD420261572661` | **Zenodo v5.0.3 DOI:** [10.5281/zenodo.25372311](https://doi.org/10.5281/zenodo.25372311) | **Zenodo Concept DOI (latest version):** [10.5281/zenodo.24214866](https://doi.org/10.5281/zenodo.24214866)

---

## What Changed in v5.0.3 (December 18, 2026)
- **Track 1 Arm-Level Correction (`Track1_50_arms_verified.csv`):** Corrected rows 49–50 arm-level outcome assignment for **Zhu et al. (2025)** (`DCpep-NM-PLGA-rOmpW`: `5/6` [`83.33%`], `arm_RR = 20.43 [1.31–318.08]`; `rOmpW + Freund's`: `4/6` [`66.67%`], `arm_RR = 16.71 [1.04–267.67]`). Pooled `k = 23` experiment-level and platform-level synthesis metrics (`RR = 3.79`, `RD = +63.0 pp`) remain completely unchanged.
- **Archival & Cross-Verification Sync:** Synchronized `R_v5_Forest_and_LOO_Verification.png` (`code/generate_figures_in_R.R`), `docs/PRISMA_2020_CHECKLIST.md`, `docs/Supplementary_Material_Checklist_S1_Tables_S1_S2.pdf`, `CITATION.cff`, `.zenodo.json`, `data/meta_analysis_results.json`, and `code/compute_track1_v5.py` to Zenodo `v5.0.3` (`10.5281/zenodo.25372311`) with full alignment to the companion dual-volume Benha University graduation thesis compendium.

---

---

## What Changed in v5.0.2 (November 29, 2026)
- **Track 3 Clinical Epidemiology (`Track3_17_cohorts_verified.csv`, `Figure_8`):** Verified ICU mortality range **`40.4%–75.2%`** including Itani et al. (2023) **`79/105` (`75.2%`)** complete 30-day follow-up (`71.2%` overall including 6 lost to follow-up), added class-level imipenem/meropenem sensitivity documentation for Hafiz et al. (`~98%`), and annotated 7-WGS-isolate sample overlap between Fam et al. and Gamal et al. in Cairo/Giza.
- **Track 2 *In Silico* Rubric Transparency (`Track2_22_insilico_rubric_verified.csv`, `Figure_7`):** Preserved original 7-domain rubric scores (`mean = 4.91 ± 2.00 / 14`, median `5.0`, range `2–8`) alongside explicit borderline-decision audit notes and GRCh38 short $k$-mer / extracellular loop / HLA checks.
- **Track 1, Clinical Benchmark & Publication Figures (`Figure_1`, `Figure_3`, `Figure_6`, `Figure_9`):** Rebuilt Figures 1, 3, 6, 8, and 9 (`180 mm`, `600 DPI` TIFF & PNG) with exact F1–F12 consistency, verified Phase II/III IC43 (`Adlbrecht et al. 2020`, `799` patients, `~70%` timing-of-infection subgroup; `Westritschnig et al. 2014`, `163` healthy adults), and expanded the manuscript bibliography to `129` sequential references across `56` unique publications.
- **Reproducible Scripts & Checklists:** Updated `code/generate_figures_in_R.R` (`R 4.6.2` cross-verification plot `figures/R_v5_Forest_and_LOO_Verification.png`), `docs/PRISMA_2020_CHECKLIST.md`, `docs/Table_S1_PICOS_Framework.md`, and `docs/Supplementary_Material_Checklist_S1_Tables_S1_S2.pdf` to cite Zenodo `v5.0.2` (`10.5281/zenodo.24655513`).

---

## What Changed in v5.0.0 / v5.0.1 (November 27–28, 2026)
- **Track 1 Preclinical Survival Meta-Analysis:** Now pools **`k = 23` independent murine challenge experiments from `21` publications (`50` active arms, `31` platform units, `N = 598` mice)**. Added **Zhu et al. (2025)** (*Eur J Immunol* 55(7):e70019; intratracheal pneumonia challenge), previously set aside during screening when only a preprint was accessible.
- **Updated Pooled Effect Estimates (`k = 23`):** Raw pooled survival **`71.9%` (`289/402`)** vs. **`6.6%` (`13/196`)** in controls; DerSimonian–Laird `RR = 3.79` (`95% CI: 2.69–5.34`; `HKSJ 95% CI: 2.64–5.45`, `p = 1.32e-07`, `95% PI: 2.63–5.45`, `I² = 0.0%`); additive `RD = +63.0` percentage points (`HKSJ 95% CI: 54.3–71.7`; `95% PI: +31.1 to +95.0 pp`, `I²_RD = 55.7%`).
- **Platform Subgroups & Sensitivity Analyses:** `31` experiment-by-platform units (`Q_between = 1.87, df = 3, p = 0.60`); sensitivity subsets for primary-search publications (`15` pubs / `16` expts), follow-up >= 7 days (`k = 20`), and inferred controls omitted (`k = 21`).
- **Full Verified CSV Matrices & SYRCLE Matrix:** Added top-level `Track1_23_experiments_verified.csv`, `Track1_50_arms_verified.csv`, `Track1_31_platform_units_verified.csv`, `Track1_21_leave_one_out_verified.csv`, `Track1_21_SYRCLE_verified.csv` (21 publications including Zhu 2025), `Table_S2_76_excluded_studies_verified.csv` (`n = 76` exclusions), `meta_analysis_results.json`, `code/compute_track1_v5.py`, and updated `code/generate_figures_in_R.R` (verified on R 4.6.2).
- **Publication Figures:** All 9 figures (`Figure_1`–`Figure_9`) rebuilt to *Frontiers in Immunology* specification (`180 mm` width, `600 DPI`, RGB TIFF & PNG).
- **Track 3 Correction:** Alotaibi et al. (2021) crude cohort mortality corrected in text, dataset, and Figure 8 to **`40.4%` (`80/198`)** (abstract printed `40.81%`).

---

## Quick-Start Reproduction
```bash
cd code
python dump.py                # reproduces all k=22 & k=23 pooled estimates and sensitivity analyses
python compute_track1_v5.py   # standalone k=23 verification (requires numpy, scipy)
Rscript generate_figures_in_R.R  # independent R 4.6.2 cross-verification (base R only)
python export_all.py          # rebuilds Figure_1..Figure_9 as 600-DPI TIFF and PNG
```

---

## Repository Contents
| Path | Description |
|---|---|
| `data/Track1_23_experiments_verified.csv` | Rich experiment-level extraction & meta-analysis table (`k = 23`, 48 columns). |
| `data/Track1_50_arms_verified.csv` | Rich arm-level extraction table (`50` active immunization arms). |
| `data/Track1_31_platform_units_verified.csv` | Experiment-by-platform units (`31` units) for subgroup comparison. |
| `data/Track1_21_leave_one_out_verified.csv` | Leave-one-publication-out sensitivity table (`21` publications). |
| `data/Track1_21_SYRCLE_verified.csv` | Complete SYRCLE risk-of-bias & reporting audit across all `21` Track 1 publications. |
| `data/Table_S2_76_excluded_studies_verified.csv` | Complete machine-readable exclusions ledger (`n = 76`). |
| `data/meta_analysis_results.json` | Full `k = 23` & `k = 22` statistical results JSON. |
| `data/track1_arm_level.csv`, `data/track1_experiment_level.csv`, `data/analysis_output_k22_k23.txt` | Compact modeling inputs and console outputs for `code/an.py` & `code/dump.py`. |
| `data/Track2_22_insilico_rubric_verified.csv` | Verified 7-domain quality rubric matrix across `22` *in silico* MEVC studies (`4.91 ± 2.00 / 14`). |
| `data/Track3_17_cohorts_verified.csv` | Verified `17`-cohort Egyptian & MENA clinical CRAB epidemiology dataset (`1,724` analyzed isolates/episodes). |
| `data/pubmed_search_summary.json`, `data/Q1..Q4_*.json` | Original PubMed/MEDLINE Boolean search logs and raw JSON record dumps (unchanged from v4.0.0). |
| `code/an.py`, `code/dump.py`, `code/compute_track1_v5.py`, `code/generate_figures_in_R.R` | Statistical verification engines (Python 3.13 & R 4.6.2). |
| `code/sty.py`, `code/fF1.py`–`fF9.py`, `code/export_all.py` | Reproducible figure generators (`Figure_1`–`Figure_9` in 600-DPI RGB TIFF & PNG). |
| `figures/Figure_1..Figure_9.{png,tif}` | All 9 journal-specification 600-DPI publication figures. |
| `docs/Supplementary_Material_Checklist_S1_Tables_S1_S2.pdf` | Compiled PRISMA 2020 Checklist S1, Table S1 (PICOS), and Table S2 (`n = 76` excluded studies). |
| `docs/Supplementary_Table_S2_excluded_studies.xlsx` | Spreadsheet of all `76` excluded records with exclusion reasons. |
| `docs/PRISMA_2020_CHECKLIST.md`, `docs/Table_S1_PICOS_Framework.md` | Markdown versions of PRISMA 2020 Checklist S1 and PICOS eligibility framework. |
| `CITATION.cff`, `.zenodo.json` | Standardized citation and Zenodo archive metadata. |

---

## License
Data, figures, and supplementary documentation are released under **CC BY 4.0**; software scripts follow the repository `LICENSE`.
