# Structured Reporting Crosswalks (PRISMA-ScR and Key RECORD-PE Items)

## Part A: PRISMA-ScR Checklist (Literature Audit Component)

Following Tricco et al. (*Ann. Intern. Med.* 2018;169:467–473), items for the PubMed Central and PubMed literature audit are mapped below.

| Section | Item # | PRISMA-ScR Item | Reported Location |
|---|---:|---|---|
| **Title** | 1 | Identify the report scope clearly in title/methods. | Title; Methods > Study design, data sources, and ethics (computational reproducibility audit informed by PRISMA-ScR). |
| **Abstract** | 2 | Provide a structured summary including objectives, eligibility criteria, sources of evidence, charting methods, and results. | Adapted for the original Article format: unstructured single-paragraph Abstract (≤150 words) per *npj Digital Medicine* style, paired with eligibility and screening details in Methods > Literature audit and published-study evaluation. |
| **Introduction** | 3 | Describe the rationale for the review in the context of what is already known. | Introduction (paragraphs 1–3). |
| **Introduction** | 4 | Provide an explicit statement of the questions and objectives addressed. | Introduction (paragraph 4); Supplementary Note 3 (§1). |
| **Methods** | 5 | Indicate whether a protocol exists and where it can be accessed. | Methods > Literature audit and published-study evaluation (internal prespecified protocol); full protocol in Supplementary Note 3. |
| **Methods** | 6 | Specify eligibility criteria and provide a rationale. | Methods > Literature audit (4 criteria; MIMIC-IV v1.0–v3.1 / NWICU v0.1.0); Supplementary Note 3 (§1). |
| **Methods** | 7 | Describe all information sources and search dates. | Methods > Literature audit (PubMed and PubMed Central searched through December 2026); exact search dates in Supplementary Note 3 (§2). |
| **Methods** | 8 | Present the full electronic search strategy for at least 1 database. | Verbatim copy-paste PubMed and PMC queries in Supplementary Note 3 (§2). |
| **Methods** | 9 | State the process for selecting sources of evidence. | Methods > Literature audit (title/abstract screening assisted by an OpenAI GPT model with representative prompt in Supplementary Note 3, followed by manual full-text and repository adjudication). |
| **Methods** | 10 | Describe the methods of charting data from the included sources. | Methods > Literature audit and published-study evaluation; Supplementary Note 3 (§2.1–2.2: eligibility adjudication, full-text review, code availability, and safeguard assessment); `Data_S09_Literature_Audit_4930`. |
| **Methods** | 11 | List and define all variables sought and assumptions made. | Methods > Literature audit (cohort shift, κ, ΔRD, ΔAUROC, Δlog-OR, Δlog-HR, ΔMAP@3, ΔDE24, sensitivity at thresholds targeting 10% FPR, ×1.10/×1.25 equivalence bands, 7 Bolton adaptations); Supplementary Data (`Data_S08_11Studies_Evaluation`). |
| **Methods** | 12 | Critical appraisal of individual sources of evidence (optional). | Conducted via baseline computational verification, static repository inspection, and exposure-source evaluation (Table 3; Supplementary Data). |
| **Methods** | 13 | Describe methods of handling and summarizing charted data. | Methods > Literature audit and published-study evaluation and Methods > Statistics and reproducibility (paired patient/subject-clustered bootstrap contrasts grouped by endpoint structure). |
| **Results** | 14 | Give numbers of sources screened, assessed for eligibility, and included, with exclusion reasons. | Methods > Literature audit & Results (5,474 records identified → 547 duplicates removed → 4,927 screened → 557 eligible reports [556 unique studies] → 546/557 [98.0%] audited [11 unavailable] → 36 live extraction codebases → 11 evaluated studies); Supplementary Fig. 3; Supplementary Data (`Data_S09_Literature_Audit_4930`). |
| **Results** | 15 | Present characteristics of each included source with citations. | Table 3 (all 11 evaluated studies with citations [19–29]); Supplementary Data (`Data_S08_11Studies_Evaluation`, plus complete record-level characteristics for all 4,930 ledger rows [4,927 screened records plus 3 duplicate dispositions], including all 557 eligible reports, in `Data_S09_Literature_Audit_4930`). |
| **Results** | 16 | Critical appraisal within sources of evidence (optional). | Table 3 (baseline verification, adaptation notes, era-gap/blacklist findings); Supplementary Notes 1 and 3. |
| **Results** | 17 | Present the relevant data charted relating to the review questions. | Table 3; Fig. 6a–f; Supplementary Fig. 4; `Data_S08_11Studies_Evaluation` and `Data_S09_Literature_Audit_4930`. |
| **Results** | 18 | Summarize charted results relative to review objectives. | Results > Across 546 audited reports, complete reconciliation goes undocumented and operational AI endpoints drift. |
| **Discussion** | 19 | Summarize main results, link to objectives, and consider relevance. | Discussion (paragraphs 1–5) and Box 1 (four-step verification checklist). |
| **Discussion** | 20 | Discuss limitations of the review process. | Discussion (Limitations paragraph: 11 unavailable subscription full texts, closed-code studies mentioning MIMIC-IV or NWICU only in full text without a title/abstract identifier or public code link, studies outside both PubMed and PMC, unreported local preprocessing in closed-code studies, and reconstructed/adapted reanalyses). |
| **Discussion** | 21 | Provide a general interpretation and potential implications. | Discussion (concluding summary paragraph). |
| **Funding** | 22 | Describe funding sources and role of funders. | Acknowledgements (China Postdoctoral Science Foundation Grant No. 2026M804473; funder had no role). |

---

## Part B: Structured Crosswalk of Key RECORD-PE Items (Observational EHR Component)

Following Langan et al. (*BMJ* 2018;363:k3532), key RECORD-PE reporting domains relevant to routinely collected EHR medication ascertainment are cross-referenced below.

| Domain | Key RECORD-PE Items | Reported Location |
|---|---|---|
| **Title & Abstract** | **1.a / 1.b:** Indicate routinely collected health data, database names, and coverage. | Title (`EHR studies`); Abstract (MIMIC-IV, NWICU); Methods > Study design (exact versions, years, and eICU-CRD scope). |
| **Introduction** | **2–3:** Scientific background, rationale, and objectives. | Introduction (paragraphs 1–4). |
| **Methods: Design & Setting** | **4–5:** Study design, calendar-era rollout guardrails, and exit censoring. | Methods > Study design & Toolkit audit (MIMIC-IV `adm_yr_lo ≥ 2017`, NWICU 2020–2022, `[-6, 24)`-h and `[-6, 48)`-h windows, inclusive exit ≥24 h). |
| **Methods: Participants & Linkage** | **6.1.a / 6.2 / 6.3:** Population selection, hospital-admission linkage across `poe`, `pharmacy`, `prescriptions`, `emar`, `emar_detail`, `icu.inputevents`, and `ed.pyxis`, and quarantine rules. | Methods > Toolkit audit & Discordance metrics; Fig. 1; Supplementary Note 1. |
| **Methods: Variables & Codes** | **7.1.a / 7.1.b:** Drug ontology, WHO ATC classification, status taxonomy, route-resolution hierarchy, and biomarker/outcome definitions. | Methods > Toolkit audit, Discordance metrics, and Pharmacodynamic triangulation; Supplementary Notes 1–2; `Data_S02_Formulary_728`; public GitHub repository. |
| **Methods: Validation & Bias** | **8–9:** Acute biomarker probes, negative control (SC prophylactic heparin), 24-h landmark design, `icu_before_6h`/`icu_before_24h`, no-home-medication, and follow-up-tested sensitivities, Shapley decomposition, and 4-estimator QBA benchmark versus naive `Rx`. | Methods > Pharmacodynamic triangulation & Workflow regressions; Supplementary Note 2; `Data_S05`–`Data_S07`. |
| **Methods: Size & Statistics** | **10–12:** Nominal precision tiers (`N ≥ 1,068` / `N ≥ 385`), patient-cluster bootstrapping, parent-clustered fractional-logit SEs, Aalen–Johansen CIF, first-admission deduplication, and Holm-22 multiplicity checks. | Methods > Discordance metrics, Pharmacodynamic triangulation, and Workflow regressions; Supplementary Note 2. |
| **Methods: Data Cleaning** | **12.1–12.2:** PhysioNet DUAs, HIPAA Safe Harbor deidentification, sentinel stripping (`9999999`), lower-censored creatinine checks, exact decimal thresholds, and deterministic laboratory row selection. | Methods > Study design & Pharmacodynamic triangulation; Supplementary Notes 1–2. |
| **Results** | **13–17:** Formulary flow (`728 → 708 → 270`), concordance, pharmacodynamics, withholding gradients, landmark ΔRD/Shapley/pipeline/sensitivity comparisons, workflow regressions, QBA holdout/transport, and NWICU evaluation. | Results (all subsections); Tables 1–3; Figs. 2–6; Supplementary Figs. 1–4; `04_Supplementary_Data_Tables.xlsx` (9 thematic datasets: aggregate clinical tables and record-level bibliographic ledger). |
| **Discussion** | **18–21:** Key findings, operational-reference boundaries, testing-indication and follow-up-testing caveats, cross-hospital transportability, and local recalibration requirements. | Discussion (paragraphs 1–7) & Box 1. |
| **Other Information** | **22.1:** Funding, competing interests, ethics exemption, and public access to software, protocol, and aggregate tables. | Methods (ethics), Data availability, Code availability, Acknowledgements, Author contributions, and Competing interests. |
