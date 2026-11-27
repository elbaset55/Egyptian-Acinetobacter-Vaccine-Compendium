# Egyptian *Acinetobacter baumannii* Vaccine & Epidemiology Compendium (v5.0.0)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24214866.svg)](https://doi.org/10.5281/zenodo.24214866)
[![PROSPERO](https://img.shields.io/badge/PROSPERO-CRD420261572661-0F766E.svg)](https://www.crd.york.ac.uk/prospero/display_record.php?ID=CRD420261572661)
[![License: CC BY 4.0](https://img.shields.io/badge/License-CC_BY_4.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

Companion repository for the systematic review and meta-analysis submitted to *Frontiers in Immunology* (**Diab AA, Seddek MN**, Benha University, Egypt).  
**PROSPERO:** `CRD420261572661` | **Zenodo v5.0.0 DOI:** [10.5281/zenodo.24603493](https://doi.org/10.5281/zenodo.24603493) | **Zenodo Concept DOI (all versions):** [10.5281/zenodo.24214866](https://doi.org/10.5281/zenodo.24214866)

---

## What Changed in v5.0.0 (November 27, 2026)
- **Track 1 Preclinical Survival Meta-Analysis:** Now pools **`k = 23` independent murine challenge experiments from `21` publications (`50` active arms, `31` platform units, `N = 598` mice)**. Added **Zhu et al. (2025)** (*Eur J Immunol* 55:e70019; intratracheal pneumonia challenge), previously set aside during screening when only a preprint was accessible.
- **Updated Pooled Effect Estimates (`k = 23`):** Raw pooled survival **`71.9%` (`289/402`)** vs. **`6.6%` (`13/196`)** in controls; DerSimonian–Laird `RR = 3.79` (`95% CI: 2.69–5.34`; `HKSJ 95% CI: 2.64–5.45`, `p = 1.32e-07`, `95% PI: 2.63–5.45`, `I² = 0.0%`); additive `RD = +63.0` percentage points (`HKSJ 95% CI: 54.3–71.7`; `95% PI: +31.1 to +95.0 pp`, `I²_RD = 55.7%`).
- **Platform Subgroups & Sensitivity Analyses:** `31` experiment-by-platform units (`Q_between = 1.87, df = 3, p = 0.60`); added sensitivity subsets for primary-search publications (`15` pubs / `16` expts), follow-up >= 7 days (`k = 20`), and inferred controls omitted (`k = 21`).
- **Supplementary Table S2:** Reduced from `77` to **`76`** excluded records following inclusion of Zhu et al. (2025).
- **Publication Figures:** All 9 figures (`Figure_1`–`Figure_9`) rebuilt to *Frontiers in Immunology* specification (`180 mm` width, `600 DPI`, RGB TIFF & PNG).
- **Track 3 Correction:** Alotaibi et al. (2021) crude cohort mortality corrected in text, dataset, and Figure 8 to **`40.4%` (`80/198`)** (abstract printed `40.81%`).

---

## Quick-Start Reproduction
```bash
cd code
python dump.py          # reproduces all k=22 & k=23 pooled estimates and sensitivity analyses
python export_all.py    # rebuilds Figure_1..Figure_9 as 600-DPI TIFF and PNG
```
*(Requires Python 3 with `numpy`, `scipy`, and `matplotlib`.)*

---

## Repository Contents
| Path | Description |
|---|---|
| `data/track1_arm_level.csv` | One row per vaccinated arm (`50` active arms): publication, route, adjuvant, platform, survivors/`n`, control survivors/`n`, and inferred-control flag (`Rasooli 2020`, `Abdollahi 2023`). |
| `data/track1_experiment_level.csv` | One row per experiment (`k = 23`): pooled arms, `ln(RR)`, Haldane–Anscombe `+0.5` continuity-corrected variance, and adjusted `RD`. |
| `data/analysis_output_k22_k23.txt` | Complete numeric console output comparing previous (`k = 22`) and current (`k = 23`) analyses. |
| `data/Track2_22_insilico_rubric_verified.csv` | Verified 7-domain quality rubric matrix across `22` *in silico* MEVC studies (mean `4.91 ± 2.00 / 14`). |
| `data/Track3_17_cohorts_verified.csv` | Verified `17`-cohort Egyptian & MENA clinical CRAB epidemiology dataset (`1,724` analyzed isolates/episodes). |
| `data/pubmed_search_summary.json`, `data/Q1..Q4_*.json` | Original PubMed/MEDLINE Boolean search logs and raw JSON record dumps (unchanged from v4.0.0). |
| `code/an.py`, `code/dump.py` | Statistical engine (`DL`, `HKSJ`, `PI`, `RD`, `MH`, Egger test, leave-one-out, subgroup `Q_between`) and report generator. |
| `code/sty.py`, `code/fF1.py`–`fF9.py`, `code/export_all.py` | Reproducible figure generators (`Figure_1`–`Figure_9` in 600-DPI RGB TIFF & PNG). |
| `figures/Figure_1..Figure_9.{png,tif}` | All 9 journal-specification 600-DPI publication figures. |
| `docs/Supplementary_Material_Checklist_S1_Tables_S1_S2.pdf` | Compiled PRISMA 2020 Checklist S1, Table S1 (PICOS), and Table S2 (`n = 76` excluded studies). |
| `docs/Supplementary_Table_S2_excluded_studies.xlsx` | Machine-readable spreadsheet of all `76` excluded records with exclusion reasons. |
| `docs/PRISMA_2020_CHECKLIST.md`, `docs/Table_S1_PICOS_Framework.md` | Markdown versions of PRISMA 2020 Checklist S1 and PICOS eligibility framework. |
| `CITATION.cff`, `.zenodo.json` | Standardized citation and Zenodo archive metadata. |

---

## License
Data, figures, and supplementary documentation are released under **CC BY 4.0**; software scripts follow the repository `LICENSE`.
