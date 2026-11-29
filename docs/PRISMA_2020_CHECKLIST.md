# Checklist S1. PRISMA 2020 Checklist

**Manuscript:** Subunit and multi-epitope vaccines against carbapenem-resistant *Acinetobacter baumannii*: a systematic review and meta-analysis  
**Authors:** Abdelbaset A. Diab, Mohamed Nour Seddek  
**Affiliation:** Biotechnology Program, Department of Zoology, Faculty of Science, Benha University, Benha 13518, Egypt  
**PROSPERO Registration:** CRD420261572661  
**Zenodo Repository:** https://doi.org/10.5281/zenodo.24655513 (v5.0.2; Concept DOI: https://doi.org/10.5281/zenodo.24214866)  
**GitHub Repository:** https://github.com/elbaset55/Egyptian-Acinetobacter-Vaccine-Compendium  

Section numbers refer to the main manuscript. Items that were not performed are explicitly stated as such.

| Section and topic | Item | Checklist item | Location in manuscript |
| :--- | :--- | :--- | :--- |
| **TITLE** | 1 | Identify the report as a systematic review and meta-analysis. | Title page |
| **ABSTRACT** | 2 | See the PRISMA 2020 for Abstracts checklist. | Abstract (structured) |
| **INTRODUCTION** | 3 | Describe the rationale for the review in the context of existing knowledge. | Section 1 |
|  | 4 | Provide an explicit statement of the objective(s) or question(s) the review addresses. | Section 1 (final paragraph); Section 2.3; Table S1 |
| **METHODS** | 5 | Specify the inclusion and exclusion criteria for the review and how studies were grouped for the syntheses. | Section 2.3; Table S1 |
|  | 6 | Specify all databases, registers, websites, organisations, reference lists and other sources searched or consulted to identify studies, and the date when each source was last searched. | Section 2.2 (PubMed/MEDLINE and Consensus AI through 31 Oct 2026; Undermind supplementary deep search 17 Nov 2026; ClinicalTrials.gov through Nov 2026 [0 registered trials]) |
|  | 7 | Present the full search strategies for all databases, registers and websites, including any filters and limits used. | Section 2.2; raw JSON search outputs deposited in Zenodo (doi: 10.5281/zenodo.24655513; concept doi: 10.5281/zenodo.24214866) |
|  | 8 | Specify the methods used to decide whether a record met the inclusion criteria, including how many reviewers screened each record and whether they worked independently. | Sections 2.1, 2.2, and 3.1 (screening by primary investigator, independently cross-checked by senior investigator) |
|  | 9 | Specify the methods used to collect data from reports, including how many reviewers collected data from each report and whether they worked independently. | Section 2.4 (extraction by primary investigator, independently audited by senior investigator; consensus resolution) |
|  | 10a | List and define all outcomes for which data were sought. | Sections 2.3 and 2.4 |
|  | 10b | List and define all other variables for which data were sought. | Sections 2.4, 2.5, and 2.6 |
|  | 11 | Specify the methods used to assess risk of bias in the included studies. | Sections 2.1 and 3.4 (SYRCLE 10-domain tool, Track 1); Section 2.5 (7-domain rubric, Track 2); Section 2.1 (MOOSE-aligned reporting, Track 3) |
|  | 12 | Specify for each outcome the effect measure(s) used in the synthesis or presentation of results. | Section 2.4.1 (Risk Ratio [RR] and additive Risk Difference [RD]; organ bacterial burden and passive transfer were not quantitatively pooled) |
|  | 13a | Describe the processes used to decide which studies were eligible for each synthesis. | Sections 2.3, 2.4, and 2.6 |
|  | 13b | Describe any methods required to prepare the data for presentation or synthesis, such as handling of missing summary statistics or data conversions. | Section 2.4.1 (+0.5 Haldane–Anscombe continuity correction for zero-cell 2 × 2 tables; pooling shared-control vaccine arms at the experiment level; summing arm-specific controls in Zhu 2025; excluding duplicate-isolate companion cohort in Track 3 [Section 3.7.3]) |
|  | 13c | Describe any methods used to tabulate or visually display results of individual studies and syntheses. | Tables 1–4; Figures 1–9 |
|  | 13d | Describe any methods used to synthesize results and provide a rationale for the choice(s). | Section 2.4.1 (DerSimonian–Laird random-effects estimator with modified HKSJ small-sample adjustment [q* = max(1, q)] and 95% prediction intervals; Python 3.13 primary synthesis independently cross-verified in base R 4.6.2) |
|  | 13e | Describe any methods used to explore possible causes of heterogeneity among study results. | Section 2.4.1 (subgroup analyses by antigen platform, challenge route, and adjuvant; meta-regression not performed) |
|  | 13f | Describe any sensitivity analyses conducted to assess robustness of the synthesized results. | Sections 2.4.1, 3.4, and 3.7.1 (leave-one-publication-out, omitting inferred controls, IP-only restriction, omitting 48-h readout, ≥7-day follow-up, surviving-control subset, primary-search set [14 + Zhu = 15 pubs, k = 16], fixed-effect IV, Mantel–Haenszel, and Track 3 Hafiz ~98% carbapenem sensitivity) |
|  | 14 | Describe any methods used to assess risk of bias due to missing results in a synthesis. | Sections 2.4.1 and 3.4.1 (funnel plot visual inspection and Egger's regression test, interpreted with zero-event variance caveats) |
|  | 15 | Describe any methods used to assess certainty (or confidence) in the body of evidence for an outcome. | Not performed; stated explicitly in Section 4.7 |
| **RESULTS** | 16a | Describe the results of the search and selection process, from the number of records identified to the number of studies included, ideally using a flow diagram. | Section 3.1; Figure 1 (58 − 7 + 5 = 56 unique publications; 21 + 22 + 17 − 4 shared = 56) |
|  | 16b | Cite studies that might appear to meet the inclusion criteria, but which were excluded, and explain why they were excluded. | Section 3.1; Supplementary Table S2 (all 76 excluded survival and candidate vaccine records with specific reasons) |
|  | 17 | Cite each included study and present its characteristics. | Tables 1, 3, and 4 |
|  | 18 | Present assessments of risk of bias for each included study. | Section 3.4; Figure 5B; Zenodo/GitHub CSV (`Track1_21_SYRCLE_verified.csv`); Table 3 and Figure 7 (Track 2 scores) |
|  | 19 | For all outcomes, present for each study the summary statistics for each group and an effect estimate and its precision. | Table 1; Figure 2 |
|  | 20a | For each synthesis, briefly summarise the characteristics and risk of bias among contributing studies. | Sections 3.2–3.4; Table 2 |
|  | 20b | Present results of all statistical syntheses conducted, with effect estimates and precision and heterogeneity statistics. | Sections 3.2 and 3.3; Table 2; Figures 2, 3, and 6 |
|  | 20c | Present results of all investigations of possible causes of heterogeneity among study results. | Sections 3.3 and 4.2; Table 2; Figures 3 and 6A |
|  | 20d | Present results of all sensitivity analyses conducted to assess the robustness of the synthesized results. | Section 3.4; Figures 4 and 6B |
|  | 21 | Present assessments of risk of bias due to missing results for each synthesis assessed. | Section 3.4.1; Figure 5A |
|  | 22 | Present assessments of certainty (or confidence) in the body of evidence for each outcome assessed. | Not performed; stated in Section 4.7 |
| **DISCUSSION** | 23a | Provide a general interpretation of the results in the context of other evidence. | Sections 4.1–4.6 |
|  | 23b | Discuss any limitations of the evidence included in the review. | Section 4.7 |
|  | 23c | Discuss any limitations of the review processes used. | Section 4.7 |
|  | 23d | Discuss implications of the results for practice, policy, and future research. | Sections 4.5 and 5 |
| **OTHER** | 24a | Provide registration information for the review, including register name and registration number. | Section 2.1 (PROSPERO CRD420261572661; registered retrospectively; covers Track 1) |
|  | 24b | Indicate where the review protocol can be accessed. | PROSPERO record CRD420261572661; Zenodo (doi: 10.5281/zenodo.24655513; concept doi: 10.5281/zenodo.24214866) |
|  | 24c | Describe and explain any amendments to information provided at registration or in the protocol. | Section 2.1 (PROSPERO v1.0–v4.0 amendments and post-audit v5/v6 revisions, including Zhu 2025 reinstatement and full-text count verification, fully detailed) |
|  | 25 | Describe sources of financial or non-financial support for the review. | Funding statement |
|  | 26 | Declare any competing interests of review authors. | Conflict of interest statement |
|  | 27 | Report which materials are publicly available and where. | Data availability statement; Zenodo (https://doi.org/10.5281/zenodo.24655513); GitHub (https://github.com/elbaset55/Egyptian-Acinetobacter-Vaccine-Compendium) |
