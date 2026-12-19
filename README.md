# Egyptian *Acinetobacter baumannii* Vaccine & Epidemiology Compendium (`v5.0.4` — JTM Edition)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25405372.svg)](https://doi.org/10.5281/zenodo.25405372)
[![Concept DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24214866.svg)](https://doi.org/10.5281/zenodo.24214866)
[![PROSPERO](https://img.shields.io/badge/PROSPERO-CRD420261572661-0F766E.svg)](https://www.crd.york.ac.uk/prospero/display_record.php?ID=CRD420261572661)
[![License: CC BY 4.0](https://img.shields.io/badge/License-CC_BY_4.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

Companion open-science repository for the *Journal of Translational Medicine* Review manuscript:
*"Subunit vaccines against carbapenem-resistant Acinetobacter baumannii: a systematic review and meta-analysis with computational and epidemiological synthesis"* (**Diab AA, Seddek MN**, Biotechnology Program, Department of Zoology, Faculty of Science, Benha University, Benha 13518, Egypt).

- **Release:** `v5.0.4` (`2026-12-19`)
- **PROSPERO Registration:** [`CRD420261572661`](https://www.crd.york.ac.uk/prospero/display_record.php?ID=CRD420261572661)
- **Zenodo `v5.0.4` DOI:** [10.5281/zenodo.25405372](https://doi.org/10.5281/zenodo.25405372)
- **Zenodo Concept DOI (latest version):** [10.5281/zenodo.24214866](https://doi.org/10.5281/zenodo.24214866)

---

## What Changed in `v5.0.4` (`2026-12-19` — JTM Peer-Review Audit)

1. **Figure & Label Refinements (`rebuild_jtm_figures_600dpi.py`, `fF7.py`, `generate_figures_in_R.R`):**
   - **Figure 5A:** Replaced `(NS)` with `(n.s.)` for Peters (`p = 0.20`) and Harbord (`p = 0.45`) tests to eliminate the three-way `NS` abbreviation collision (`not stated` vs `normal saline` vs `not significant`).
   - **Figure 6A & 6B:** Added explicit note under Panel A clarifying that single-class adjuvant subgroups sum to `k = 22` (`7 + 10 + 5`; `Zhu 2025` mixed adjuvant arms excluded); renamed Panel B rows `Zhu saline-only control (0/6, N = 592)` and `Omit Garg 2016 (k = 22)` (avoiding `48-h readout` ambiguity).
   - **Figure 7:** Harmonized `Sah et al., 2025` to match Table 3 and manuscript bibliography.
   - **R 4.6.2 Cross-Check:** Updated `R_v5_Forest_and_LOO_Verification.png` (`600 DPI`), `generate_figures_in_R.R`, and `compute_track1_v5.py` to `saline-only` labeling and Zenodo `v5.0.4` (`10.5281/zenodo.25405372`).
2. **Metadata & Checklist Synchronization:**
   - Updated `docs/Additional_File_2_PRISMA_2020_Checklist.docx` (`Table S3A`/`S3B`), `docs/PRISMA_2020_CHECKLIST.md`, `docs/Supplementary_Material_Checklist_S1_Tables_S1_S2.pdf`, `data/meta_analysis_results.json`, `CITATION.cff`, and `.zenodo.json` to `v5.0.4` (`10.5281/zenodo.25405372`, `2026-12-19`).

---

## What Changed in `v5.0.3` (`2026-12-18` — JTM Forensic Audit)

1. **Primary PDF Full-Text Audits (Zhu 2025 & Mansouri 2023):**
   - **Zhu et al. (2025)** (*Eur J Immunol* 2025;55(7):e70019): verified peer-reviewed status, resolved `44.3%` in Fig. 5B (*in vitro* 72-h cumulative rOmpW release, not survival), accounted for `n = 15/group` partition across Figs. 6–9 (`3` pre-challenge + `6` 24-h CFU/histology + `6` 7-day survival), reclassified rOmpW as a chemically synthesized 45-aa OmpW multi-epitope peptide (`5/6` DCpep-NM-PLGA-rOmpW, `4/6` rOmpW+Freund's vs `0/6` concurrent controls; fixed rows 49–50 outcome and `count_reporting_basis` in `Track1_50_arms_corrected.csv` & `Track1_50_arms_verified.csv`), documented Supporting Fig. S4 dose-ranging exclusion (`docs/Table_S2_Excluded_Studies_Note.md`), and added the saline-only (`0/6`, `N = 592`) sensitivity (`RR = 3.7546`).
   - **Mansouri et al. (2023)** (*Int Immunopharmacol* 2023;122:110650): verified `LD50` sepsis challenge (`6.7 × 10^7` CFU/mL in 10% mucin), `45.68%` DL weight, unprinted raw `x/n` survival counts (`100%` active vs `50%` control curves in Fig. 5A), and unreconciled 24-h (`3/group` CFU) / 48-h (`3` `Oma87+Bap` histology) sacrifices; quantified via leave-one-out (`RR = 6.5488`) and `n = 8/group` (`24/24` vs `4/8`, `RR = 4.3737`) sensitivities.
   - **Hagag et al. (2022) (`PMC9676856`) & Track 3 Colistin BMD Attribution:** Tested summed separate controls (`6/30`, `N = 618`: `RR = 3.7944`) and updated `Track3_17_cohorts_verified.csv` with explicit per-cohort CLSI vs EUCAST broth microdilution citations.
2. **Extended Statistical Estimators & Small-Study Bias Tests (`compute_track1_v5.py`, `generate_figures_in_R.R`, `meta_analysis_results_extended.json`):**
   - Primary DerSimonian–Laird `RR = 3.7891` (`95% Wald CI: 2.69–5.34`; `HKSJ 95% CI: 2.64–5.45`; `95% PI: 2.63–5.45`; `I² = 0.0%`, `τ² = 0.000`; `RD = +63.0 pp`, `I²_RD = 55.7%`).
   - Alternative estimators: `REML RR = 6.0710` (`τ² = 0.3101`; `HKSJ 3.58–10.30`), `Sidik–Jonkman RR = 5.4059` (`τ² = 0.1681`; `HKSJ 3.35–8.73`), `Mantel–Haenszel (corr.) RR = 6.2637`.
   - Binary small-study regression tests: `Peters p = 0.1977` and `Harbord p = 0.4494` (`n.s.`), clarifying that `Egger p = 6.67e-13` reflects zero-event variance artifact.
3. **Honest Search Archive Reconstruction & Dated Registry Snapshot (`docs/search_exports/`):**
   - Consolidated `333` unique deduplicated DOIs (`Retained_Search_Archive_Master_DOIs.csv`) across PubMed Q1–Q4 (`219` entries, `208` unique PMIDs: `163` DOIs + `45` non-DOI PMIDs), `5` Consensus AI syntheses (`182` DOIs), and `7` Undermind deep-search reports (`137` DOIs), alongside `Archive_Provenance_Summary.json`, `Legacy_46_FullText_Exclusions_Record.csv`, and `ClinicalTrials_gov_2026-12-18.json` (`0` matching trials).
4. **Regenerated 600-DPI Figures & Lossless `tiff_lzw` Master TIFFs (`rebuild_jtm_figures_600dpi.py`, `generate_figures_in_R.R`):**
   - Rebuilt `Figure_1`–`Figure_9` (`600 DPI` PNG + lossless `tiff_lzw` `.tif`) and `R_v5_Forest_and_LOO_Verification.png` (`600 DPI`, base R `4.6.2`).
   - Updated `docs/PRISMA_2020_CHECKLIST.md`, `docs/Additional_File_2_PRISMA_2020_Checklist.docx`, `docs/Supplementary_Material_Checklist_S1_Tables_S1_S2.pdf`, `CITATION.cff`, and `.zenodo.json` to `v5.0.3` (`10.5281/zenodo.25372311`, GRADE Table 5, JTM manuscript mapping).

---

## Quick-Start Reproduction
```bash
cd code
python compute_track1_v5.py          # reproduces DL, HKSJ, REML, SJ, MH, Egger, Peters, Harbord, and sensitivities
Rscript generate_figures_in_R.R      # independent zero-dependency R 4.6.2 cross-check & verification PNG
python rebuild_jtm_figures_600dpi.py # rebuilds JTM v5.0.4 Figure_1..Figure_9 at 600 DPI (PNG & lossless LZW TIFF)
```

---

## Repository Contents
| Path | Description |
|---|---|
| `data/Track1_23_experiments_verified.csv` | Experiment-level extraction & meta-analysis table (`k = 23`, `N = 598` mice). |
| `data/Track1_50_arms_corrected.csv`, `data/Track1_50_arms_verified.csv` | Synchronized arm-level extraction tables (`50` active arms; Zhu 2025 rows 49–50 & `count_reporting_basis` verified). |
| `data/Track1_31_platform_units_verified.csv` | Experiment-by-platform units (`31` units) for subgroup comparison (`Q_between = 1.87`, `df = 3`, `p = 0.60` excluding OmpA). |
| `data/Track1_21_leave_one_out_verified.csv` | Leave-one-publication-out sensitivity table (`21` publications; `RR 3.61–6.55`). |
| `data/Track1_21_SYRCLE_verified.csv` | Complete SYRCLE risk-of-bias & reporting audit across all `21` Track 1 publications. |
| `data/Table_S2_76_excluded_studies_verified.csv` | Complete machine-readable exclusions ledger (`n = 76`). |
| `data/meta_analysis_results.json`, `data/meta_analysis_results_extended.json` | Complete `k = 22`/`k = 23` DL/HKSJ JSON plus extended REML/SJ/Peters/Harbord/sensitivity suite. |
| `data/track1_arm_level.csv`, `data/track1_experiment_level.csv`, `data/analysis_output_k22_k23.txt` | Synced modeling inputs for base R 4.6.2 & Python scripts. |
| `data/Track2_22_insilico_rubric_verified.csv` | Verified 7-domain quality rubric matrix across `22` *in silico* MEVC studies (`4.91 ± 2.00 / 14`). |
| `data/Track3_17_cohorts_verified.csv` | Verified `17`-cohort Egyptian & MENA clinical CRAB epidemiology dataset (`1,724` analyzed isolates/episodes; explicit CLSI/EUCAST BMD & `40.4%–75.2%` mortality). |
| `data/pubmed_search_summary.json`, `data/Q1..Q4_*.json` | Preserved PubMed/MEDLINE Boolean search exports (`219` entries, `208` unique PMIDs). |
| `docs/search_exports/*` | Consolidated `333`-DOI master ledger, Consensus & Undermind DOI inventories, dated `2026-12-18` ClinicalTrials.gov v2 snapshot (`0` trials), `Legacy_46_FullText_Exclusions_Record.csv`, and `Archive_Provenance_Summary.json`. |
| `code/compute_track1_v5.py`, `code/generate_figures_in_R.R`, `code/rebuild_jtm_figures_600dpi.py` | Primary JTM `v5.0.4` statistical verification and 600-DPI figure engines (Python 3.13 & base R 4.6.2). |
| `code/an.py`, `code/dump.py`, `code/sty.py`, `code/fF1.py`–`fF9.py`, `code/export_all.py` | Core `v5.0.0–v5.0.4` figure modules (`fF7.py`/`fF8.py` imported by `rebuild_jtm_figures_600dpi.py`). |
| `figures/Figure_1..Figure_9.{png,tif}`, `figures/R_v5_Forest_and_LOO_Verification.png` | All 9 journal-specification 600-DPI figures (PNG & lossless `tiff_lzw`) plus base R 4.6.2 verification panel. |
| `docs/Additional_File_2_PRISMA_2020_Checklist.docx`, `docs/PRISMA_2020_CHECKLIST.md` | JTM PRISMA 2020 & PRISMA for Abstracts checklist (`v5.0.4`). |
| `docs/Supplementary_Material_Checklist_S1_Tables_S1_S2.pdf`, `docs/Supplementary_Table_S2_excluded_studies.xlsx` | Compiled Checklist S1, Table S1 (PICOS), and Table S2 (`n = 76` excluded studies). |
| `docs/Table_S1_PICOS_Framework.md`, `docs/Table_S2_Excluded_Studies_Note.md` | Markdown PICOS framework and Zhu 2025 Figure S4 sub-experiment exclusion note. |
| `CITATION.cff`, `.zenodo.json` | Standardized citation and Zenodo archive metadata (`v5.0.4`). |

---

## License
Data, figures, and supplementary documentation are released under **CC BY 4.0**; software scripts follow the repository `LICENSE`.
