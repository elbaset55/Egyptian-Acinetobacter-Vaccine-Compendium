# Checklist S1. PRISMA 2020 & PRISMA for Abstracts Checklists (v5.0.4)

**Manuscript:** Subunit vaccines against carbapenem-resistant *Acinetobacter baumannii*: a systematic review and meta-analysis with computational and epidemiological synthesis  
**Journal:** *Journal of Translational Medicine* (Review)  
**Authors:** Abdelbaset A. Diab (ORCID: `0009-0006-5919-2715`), Mohamed Nour Seddek  
**Affiliation:** Biotechnology Program, Department of Zoology, Faculty of Science, Benha University, Benha 13518, Egypt  
**PROSPERO Registration:** `CRD420261572661` (retrospective, 14 November 2026)  
**Zenodo Repository (`v5.0.4`):** [https://doi.org/10.5281/zenodo.25405372](https://doi.org/10.5281/zenodo.25405372) (Concept DOI: [https://doi.org/10.5281/zenodo.24214866](https://doi.org/10.5281/zenodo.24214866))  
**GitHub Repository:** [https://github.com/elbaset55/Egyptian-Acinetobacter-Vaccine-Compendium](https://github.com/elbaset55/Egyptian-Acinetobacter-Vaccine-Compendium) (`v5.0.4`)

**Honest Archive Note:** This checklist follows the PRISMA 2020 framework transparently. Because complete record-level title/abstract screening logs (*n* = 134) and 45 of 46 individual initial full-text exclusion identifiers were not preserved from earlier review stages, Item 16 reports the verified archive-reconstruction counts (Figure 1: `333` unique deduplicated DOIs plus `45` non-DOI PMIDs across PubMed Q1–Q4, Consensus AI, and Undermind; dated ClinicalTrials.gov API v2 snapshot on 18 December 2026 [`0` trials]; `Kim et al., 2012` [PMID `22132887`]; and Table S2 `n = 76`) rather than unverified historical attrition totals.

## Table S3A. PRISMA 2020 Main Checklist (27 Items)

| Section and topic | Item | Checklist item | Location in manuscript & honesty note |
| :--- | :--- | :--- | :--- |
| **TITLE** | 1 | Identify the report as a systematic review. | Title page (Review article) |
| **ABSTRACT** | 2 | See the PRISMA 2020 for Abstracts checklist (below). | Abstract (Background, Main body, Conclusions, Registration); see Table S3B below |
| **INTRODUCTION** | 3 | Describe the rationale for the review in the context of existing knowledge. | Background |
|  | 4 | Provide an explicit statement of the objective(s) or question(s) the review addresses. | Background (final paragraph); Methods: Eligibility criteria; Table S1 |
| **METHODS** | 5 | Specify the inclusion and exclusion criteria for the review and how studies were grouped for the syntheses. | Methods: Eligibility criteria; Additional file 1 (`Table_S1_PICOS_Framework.md`) |
|  | 6 | Specify all databases, registers, websites, organisations, reference lists and other sources searched or consulted to identify studies, and the date when each source was last searched. | Methods: Search strategy (PubMed Q1–Q4, Consensus 5 PDFs, Undermind 7 MDs; ClinicalTrials.gov REST API v2 rerun 18 December 2026 [`0` trials]) |
|  | 7 | Present the full search strategies for all databases, registers and websites, including any filters and limits used. | Methods: Search strategy; raw JSON/CSV exports in Additional file 1 (`Search_Exports/`) and Zenodo (`doi: 10.5281/zenodo.25405372`; concept `doi: 10.5281/zenodo.24214866`) |
|  | 8 | Specify the methods used to decide whether a record met the inclusion criteria, including how many reviewers screened each record and whether they worked independently. | Methods: Data extraction & Use of AI-assisted tools (single-led with senior check; disclosed honestly) |
|  | 9 | Specify the methods used to collect data from reports, including how many reviewers collected data from each report and whether they worked independently. | Methods: Data extraction and preclinical synthesis; Track 2 & Track 3 methods; Additional file 1 |
|  | 10a | List and define all outcomes for which data were sought. | Methods: Eligibility criteria (survival *n*/*N*, MEVC rubric, carbapenem/colistin R, MLST, mortality) |
|  | 10b | List and define all other variables for which data were sought. | Methods: Eligibility criteria & Statistical analysis; Additional file 1 |
|  | 11 | Specify the methods used to assess risk of bias in the included studies. | Methods: SYRCLE 10-domain tool (Track 1); unvalidated 7-domain rubric (Track 2); sampling frames (Track 3) |
|  | 12 | Specify for each outcome the effect measure(s) used in the synthesis or presentation of results. | Methods: Statistical analysis (`lnRR` and additive `RD` in percentage points; organ bacterial burden and passive transfer not quantitatively pooled) |
|  | 13a | Describe the processes used to decide which studies were eligible for each synthesis. | Methods: Eligibility criteria & Statistical analysis |
|  | 13b | Describe any methods required to prepare the data for presentation or synthesis, such as handling of missing summary statistics or data conversions. | Methods: Statistical analysis (+0.5 Haldane–Anscombe continuity correction; pooling shared-control arms at experiment level; summing arm-specific controls in Zhu 2025; excluding duplicate-isolate companion cohort in Track 3) |
|  | 13c | Describe any methods used to tabulate or visually display results of individual studies and syntheses. | Tables 1–5; Figures 1–9 |
|  | 13d | Describe any methods used to synthesize results and provide a rationale for the choice(s). | Methods: Statistical analysis (DerSimonian–Laird with modified HKSJ [`q* = max(1, q)`], 95% PI, REML, Sidik–Jonkman, Mantel–Haenszel; Python 3.13 & base R 4.6.2 cross-verified) |
|  | 13e | Describe any methods used to explore possible causes of heterogeneity among study results. | Methods: Statistical analysis (subgroups by antigen platform, challenge route, and adjuvant; meta-regression not performed) |
|  | 13f | Describe any sensitivity analyses conducted to assess robustness of the synthesized results. | Methods & Results (leave-one-publication-out, REML, SJ, MH, Zhu saline-only `0/6`, Hagag summed controls `6/30`, Mansouri `n = 8/group`, omitting inferred controls, IP-only, omitting Garg 2016, ≥7-day follow-up, surviving-control subset, Track 3 Hafiz `~98%` carbapenem sensitivity) |
|  | 14 | Describe any methods used to assess risk of bias due to missing results in a synthesis. | Methods & Results (funnel plot, Egger regression, Peters regression `p = 0.1977`, Harbord score test `p = 0.4494`) |
|  | 15 | Describe any methods used to assess certainty (or confidence) in the body of evidence for an outcome. | Methods (GRADE five-domain criteria under Statistical analysis); Results: Certainty of evidence (Table 5) |
| **RESULTS** | 16a | Describe the results of the search and selection process, from the number of records identified to the number of studies included, ideally using a flow diagram. | Results: Search records and study selection; Figure 1 (verified archive reconstruction: `333` unique DOIs + `45` non-DOI PMIDs; `56` unique publications; `21 + 22 + 17 − 4 shared = 56`) |
|  | 16b | Cite studies that might appear to meet the inclusion criteria, but which were excluded, and explain why they were excluded. | Results; Supplementary Table S2 (`n = 76` excluded studies) and `Legacy_46_FullText_Exclusions_Record.csv` |
|  | 17 | Cite each included study and present its characteristics. | Results; Tables 1, 3, and 4; Figures 2, 7, and 8 |
|  | 18 | Present assessments of risk of bias for each included study. | Results: Risk of bias; Figure 5B; `Track1_21_SYRCLE_verified.csv`; Table 3 and Figure 7 (Track 2 scores) |
|  | 19 | For all outcomes, present for each study the summary statistics for each group and an effect estimate and its precision. | Table 1, Table 3, Table 4; Figures 2, 3B, and 8 |
|  | 20a | For each synthesis, briefly summarise the characteristics and risk of bias among contributing studies. | Results (Tracks 1–3); Table 2; Table 5 |
|  | 20b | Present results of all statistical syntheses conducted, with effect estimates and precision and heterogeneity statistics. | Results (Tracks 1–3); Table 2; Figures 2, 3, and 6 (incl. REML, SJ, MH, Zhu saline-only, Hagag 6/30, Garg omission, follow-up ≥ 7 d, surviving-control restriction, Mansouri *n* = 8/LOO) |
|  | 20c | Present results of all investigations of possible causes of heterogeneity among study results. | Results & Discussion; Table 2; Figures 3 and 6A |
|  | 20d | Present results of all sensitivity analyses conducted to assess the robustness of the synthesized results. | Results (Sensitivity analyses); Figures 4 and 6B |
|  | 21 | Present assessments of risk of bias due to missing results for each synthesis assessed. | Results (Small-study effects); Figure 5A (`Egger p < 0.0001` artifact vs `Peters p = 0.1977`, `Harbord p = 0.4494`) |
|  | 22 | Present assessments of certainty (or confidence) in the body of evidence for each outcome assessed. | Results: Certainty of evidence & Table 5 (GRADE Very Low across Tracks 1–3) |
| **DISCUSSION** | 23a–d | Provide a general interpretation, limitations of evidence and review processes, and implications. | Discussion & Conclusions |
| **OTHER** | 24a–c | Registration information, protocol access, and amendments. | Abstract (Registration) & Methods (PROSPERO `CRD420261572661`, retrospective 14 Nov 2026; Zenodo `doi: 10.5281/zenodo.25405372`) |
|  | 25 | Describe sources of financial or non-financial support for the review. | Declarations: Funding |
|  | 26 | Declare any competing interests of review authors. | Declarations: Competing interests |
|  | 27 | Report which materials are publicly available and where. | Declarations: Availability of data and materials; Additional file 1; GitHub (`v5.0.4`); Zenodo (`https://doi.org/10.5281/zenodo.25405372`; Concept DOI: `https://doi.org/10.5281/zenodo.24214866`) |

## Table S3B. PRISMA 2020 for Abstracts Checklist (12 Items)

| Item # | Element | Reported in JTM Abstract / Declarations |
| :--- | :--- | :--- |
| 1 | Title | Title page (identifies systematic review and meta-analysis) |
| 2 | Objectives | Abstract: Background |
| 3 | Eligibility criteria | Abstract: Main body (active murine challenge, MEVC rubric, Egypt/MENA cohorts) |
| 4 | Information sources | Abstract: Main body (PubMed, Consensus, Undermind preserved exports noted) |
| 5 | Risk of bias | Abstract: Main body (small studies, incomplete reporting, unprinted Mansouri counts, unvalidated rubric) |
| 6 | Synthesis methods | Abstract: Main body (DL, HKSJ, REML, SJ estimators) |
| 7 | Included studies | Abstract: Main body (21 pubs/23 expts/598 mice; 22 MEVCs; 17 cohorts/1,724 units) |
| 8 | Synthesis of results | Abstract: Main body (71.9% vs 6.6%, RR 3.79 [2.69–5.34], HKSJ 2.64–5.45; RD +63.0 pp; REML 6.07; SJ 5.41; 4.91 ± 2.00/14, 20/22 no exact *k*-mer check; 90.7% CRAB, 1.2%–52.9% BMD colistin) |
| 9 | Limitations of evidence | Abstract: Main body & Conclusions (small *n*, incomplete archive, zero-cell/LD50 sensitivity) |
| 10 | Interpretation | Abstract: Conclusions (preclinical signal only; no human efficacy or superior platform) |
| 11 | Funding | Declarations: Funding (no external funding; academic graduation project) |
| 12 | Registration | Abstract: Registration (PROSPERO `CRD420261572661`, retrospective 14 Nov 2026) |
