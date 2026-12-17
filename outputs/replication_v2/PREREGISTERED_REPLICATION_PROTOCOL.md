# Pre-Registered Protocol: Systematic Computational Reproducibility Audit & Blinded Exposure-Source Reanalysis (`rx2mar` Study — Pillar 5)

**Protocol Version**: `1.1 (ZERO-DRUG-FILTER EXHAUSTIVE SEARCH UPGRADE — STILL FROZEN PRIOR TO OUTCOME INSPECTION)`
**Timestamp**: `2026-12-14`
**Reporting Frameworks**: PRISMA-ScR (study identification, screening, and reproducibility attrition), RECORD-PE & STROBE (observational pharmacoepidemiology reanalysis).

---

## 1. Scientific Objective

To evaluate, without selection bias or outcome peeking:
1. **Reproducibility & Transparency Attrition (Primary Meta-Research Finding)**: Among **100% of all** peer-reviewed MIMIC-IV and NWICU inpatient medication studies published in PubMed Central (2020–2026) with public code repositories (**zero drug-name filtering in the database query!**), what fraction provide accessible, runnable EHR medication-extraction code that reproduces baseline cohort size and primary estimates?
2. **Blinded 3-Arm Exposure-Source Reanalysis (Primary Quantitative Impact Test)**: Among Tier A studies that pass baseline computational reproduction, how do cohort eligibility, exposure classification, primary effect/performance estimates, and clinical/statistical conclusions change when **only** the medication exposure extraction module is substituted across three arms on the **exact same High-eMAR-era admissions (`>=2017`)**?

---

## 2. Exhaustive Sampling Frame & Search Strategy (Zero Drug-Name Filter, Zero Cherry-Picking)

- **Primary Full-Text Database**: 100% of NCBI PubMed Central (PMC) full-text archive (no date truncation that drops 2026/2027 epub records; MIMIC-IV v1.0 launched 2020 and NWICU v0.1.0 launched 2024; pre-eMAR MIMIC-III-only studies excluded at screening).
- **Exact Deterministic Zero-Drug-Filter Query (Eliminates Drug-Keyword Selection Bias)**:
  - `Q_EXHAUSTIVE_PMC`: `("MIMIC-IV" OR "MIMIC IV" OR "MIMIC-4" OR "MIMIC 4" OR "MIMICIV" OR "NWICU" OR "Northwestern ICU") AND ("github.com" OR "github" OR "gitlab.com" OR "gitlab" OR "zenodo.org" OR "zenodo" OR "osf.io" OR "figshare" OR "bitbucket.org" OR "codeocean")` -> **`1,142` unique PMC full-text articles** (100% of all MIMIC-IV/NWICU articles mentioning any public code host!).
  - **Negative Control Sensitivity Check 1 (Hidden "code availability" without code-host name)**: `147` articles in PMC checked — `0` missed inpatient medication studies with public repos.
  - **Negative Control Sensitivity Check 2 (Paywalled Non-PMC PubMed)**: `("MIMIC-IV" OR "MIMIC IV" OR "MIMIC-4" OR "MIMICIV") NOT "pubmed pmc"[sb] AND ("github"[tiab] OR "gitlab"[tiab] OR "code available"[tiab] OR "open-source"[tiab])` -> `12` articles screened — `0` inpatient medication exposure studies (`977` total paywalled non-PMC MIMIC-IV papers, `187` with drug terms in abstract, transparently documented as the paywalled-access scope boundary).
- **No manual cherry-picking**: Every single one of the `1,142` returned PMCIDs enters the deterministic PRISMA-ScR screening log (`outputs/replication_v2/prisma_exhaustive_zero_drug_filter_final.csv`).

---

## 3. Eligibility Criteria (Locked Prior to Screening)

A study is **Eligible** for reproducibility triage if ALL 4 criteria hold:
1. **Original Empirical Research** (excludes reviews, editorials, errata, protocol-only papers, dataset descriptors without clinical exposure evaluation, or pure benchmark wrappers);
2. **Database**: Analyzes **MIMIC-IV** (v1.0–v3.1) or **NWICU** (v0.1.0) inpatient hospitalizations (`hosp` and/or `icu` modules; excludes MIMIC-III-only or MIMIC-IV-ED-only without inpatient EHR);
3. **Inpatient Medication Exposure / Action**: Evaluates a specific inpatient drug, drug class, drug combination, or medication treatment decision (e.g., exposure-outcome cohort study, causal/HTE treatment effect estimation, drug safety/adverse event study, or medication-route/switch clinical decision model where inpatient medication status is a primary exposure, treatment arm, or target label);
4. **Quantitative Evaluable Primary Endpoint**: Reports a reproducible primary quantitative estimate (OR, HR, RR, RD, incidence/rate, CATE/policy value, or classification AUROC/AUPRC).

---

## 4. Reproducibility Attrition Taxonomy (Every Non-Reproducible Study Is Reported)

Every Eligible study is audited deterministically and assigned one mutually exclusive terminal status (all reported in PRISMA flowchart & Supplementary Table):

- **`Tier-A (Eligible for Blinded 3-Arm Replication)`**:
  - Public repository URL is live (`HTTP 200`), pinned to exact 40-char Commit SHA;
  - Contains actual **MIMIC-IV / NWICU EHR medication-extraction code** (SQL, Python, or R referencing MIMIC-IV/NWICU medication tables);
  - Original medication extraction relies on order/prescription/uncleaned tables (not already fully reconciled eMAR+ICU);
  - All required data tables exist in local PhysioNet MIMIC-IV v3.1 (or NWICU v0.1.0) without unavailable proprietary/external private cohorts or unloaded modalities (e.g., CXR images/clinical notes required for the primary model).
- **`NR-1 (Inaccessible or Incomplete Code)`**:
  - `NR-1a`: Repository link broken (`404`), private, or empty;
  - `NR-1b`: Repository contains only statistical/ML modeling or plotting scripts with **no EHR medication-extraction SQL/code** (or links only to generic third-party packages/infrastructure like `MIT-LCP/mimic-code` without study-specific scripts).
- **`NR-2 (External/Unavailable Data Dependency)`**:
  - Primary estimand cannot be evaluated on MIMIC-IV/NWICU alone (e.g., requires proprietary hospital EHR, MIMIC-CXR images, or unstructured notes not locally staged; note: if MIMIC-IV is reported as a standalone cohort or standalone external validation arm with runnable extraction code, the MIMIC-IV arm IS eligible!).
- **`NR-3 (Already Uses Cleaned eMAR)`**:
  - Author repository explicitly extracts and filters `hosp.emar` given/administered events (e.g., `ajagesar` P4 sepsis-steroid cohort). Logged separately and honored; tested only for `P4 vs rx2mar (Arm B vs Arm C)` ICU-pump/carrier delta if runnable.
- **`NR-4 (Failed Baseline Computational Reproduction)`**:
  - Author code runs (or is faithfully translated from SQL/R/Python with zero methodological alteration), but fails baseline verification against the published MIMIC-IV cohort even after locking the original era (`anchor_year_group <= '2017 - 2019'` for MIMIC-IV v2.x papers): e.g., cohort `N` diverges `>25%` without version-release explanation, fatal missing intermediate file/undocumented manual table, or primary effect direction contradicts published result. Logged transparently and **NOT** forced into exposure substitution.

*(Note on **Tier-B** non-code studies: Studies lacking public code are NOT reconstructed by guesswork in the primary cohort; the population-level reporting opacity of non-code studies is anchored by our 100-study dual-coded audit (`86–88%` unspecified source table, `93–94%` no author code repository).)*

---

## 5. High-eMAR Era Guardrail & 3-Arm Blinded Substitution Protocol

Because BIDMC deployed `hosp.emar` progressively during 2014–2016 and achieved near-complete hospital coverage only in `>=2017`, directly substituting `eMAR` across 2008–2019 admissions would artificially misclassify pre-eMAR admissions as unexposed. Therefore, every Tier-A study passing baseline reproduction undergoes a strict two-stage protocol:

1. **Stage 1 — Baseline Faithful Reproduction (Original Era)**:
   - Align MIMIC-IV v3.1 to the original paper's release window (e.g., `anchor_year_group IN ('2008 - 2010','2011 - 2013','2014 - 2016','2017 - 2019')` for MIMIC-IV v1.x/v2.x papers, or full `2008–2022` for v3.x papers).
   - Verify reproduced cohort `N`, exposed `n`, and primary effect/performance estimate against the published paper.
2. **Stage 2 — Same-Era 3-Arm Blinded Exposure Substitution (High-eMAR Era `>=2017`, or admissions with eMAR system coverage)**:
   - **Strictly frozen**: inclusion/exclusion criteria, index time (`t0`), outcome definition, covariates, statistical/ML model specification, cross-validation/train-test split, and random seed.
   - **Arm A' (Author Original Exposure in High-eMAR Era)**: Author's exact original extraction logic restricted to High-eMAR admissions (the apples-to-apples comparator!).
   - **Arm B (Independent Clean eMAR SQL)**: Minimal standard `hosp.emar` extraction filtering strictly to valid administered `event_txt` actions (without `rx2mar` ICU-pump union or carrier/route guards).
   - **Arm C (`rx2mar v2.1.1`)**: Full 6-table reconciled administration (`eMAR` + `icu.inputevents` union + L1–L5 carrier/route/saline guards + `<= exit_hr` temporal cap).

---

## 6. Pre-Specified Quantitative Impact Criteria (Frozen Before Execution)

For every replicated study, report ALL outcomes regardless of magnitude or direction:
1. **Cohort & Exposure Shift**: `%` change in eligible cohort `N` (eligibility shift), exposure prevalence change, and patient-level reclassification (`Rx-only` dropped, `Admin-only` added, Cohen's `kappa`).
2. **Primary Estimate Shift**: Exact point estimate and 95% CI under Arm A', Arm B, and Arm C; absolute difference (`Delta RD`, `Delta AUROC`, `Delta OR/HR`) and relative change in excess risk (`|Delta log(OR/HR)| / |log(OR/HR)|` or `%` relative change).
3. **Pre-Specified Substantive Conclusion-Change Flags**:
   - **Statistical / Direction Reversal**: 95% CI crosses the null (`1.0` for OR/HR; `0` for RD) relative to Arm A', OR sign reverses;
   - **Substantive Magnitude Shift**: `>=20%` relative change in excess risk / `|Delta log(OR/HR)| >= 0.18` (~20% ratio shift), OR `|Delta RD| >= 2.0` percentage points, OR `|Delta AUROC| >= 0.02` (for ML tasks).
4. **Honest Tool-Increment Audit (`Arm C vs Arm B`)**: Quantify the exact incremental difference between full `rx2mar` and clean hand-written eMAR SQL across every replicated study.
