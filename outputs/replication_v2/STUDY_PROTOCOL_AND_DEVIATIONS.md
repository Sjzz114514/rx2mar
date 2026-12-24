# Study Protocol and Post-Hoc Sensitivity Additions: PubMed Central Open-Code Audit and Published-Study Evaluation

**Associated Manuscript:** *Unreconciled medication orders and unverified eMAR pipelines distort clinical AI and EHR studies*  
**Software Release:** `rx2mar` v2.1.4 (MIT license; `https://github.com/Sjzz114514/rx2mar`; analytical warehouses built under v2.1.2)  
**Reporting Frameworks:** PRISMA-ScR (literature identification, screening, and attrition) and RECORD-PE (key-item crosswalk for observational EHR pharmacoepidemiology validation)  
**Registration Status:** Primary eligibility and quantitative impact criteria were prespecified internally prior to outcome inspection (December 14, 2026) and were **not** filed in an external registry (consistent with PRISMA-ScR Item 5; PROSPERO does not accept scoping reviews or computational audits). All post hoc sensitivity additions are transparently distinguished in Section 7 below.

---

## 1. Objectives

1. **Open-Code and eMAR Adoption Audit:** Among peer-reviewed inpatient medication reports using MIMIC-IV (v1.0–v3.1) or NWICU (v0.1.0) indexed in PubMed Central (PMC) with a mention of predefined code-host search terms (without medication-name filtering), quantify what proportion (a) documented status-cleaned electronic medication administration records (eMAR), (b) provided runnable study-specific medication-extraction code, or (c) were non-executable due to missing, incomplete, or external-data-dependent pipelines.
2. **Same-Era Exposure-Source Evaluation:** Across all locally executable studies—and all prior cleaned-eMAR studies—quantify how cohort eligibility, exposure classification, primary association or predictive-performance estimates, and operational endpoints change when medication exposure-extraction sources are substituted within the high-eMAR-coverage era (`adm_yr_lo ≥ 2017`).

---

## 2. Search Strategy and Targeted Negative Controls

- **Primary Database:** Full-text NCBI PubMed Central (PMC) archive (no date upper-bound truncation, capturing 2026/early-access records; MIMIC-IV v1.0 launched in 2020 and NWICU v0.1.0 in 2024).
- **Verbatim Zero-Drug-Filter Query (*n* = 1,142 unique PMC records; 10 search expressions covering 7 platforms):**
  `("MIMIC-IV" OR "MIMIC IV" OR "MIMIC-4" OR "MIMIC 4" OR "MIMICIV" OR "NWICU" OR "Northwestern ICU") AND ("github.com" OR "github" OR "gitlab.com" OR "gitlab" OR "zenodo.org" OR "zenodo" OR "osf.io" OR "figshare" OR "bitbucket.org" OR "codeocean")`
- **Targeted Negative-Control and Sensitivity Checks:**
  1. *PMC records mentioning "code availability" without a named host:* *n* = 174 (`S22_PMC_HiddenCode_NegCtrl`) — 0 missed executable inpatient medication studies.
  2. *Supplementary Non-PMC PubMed Full-Text Sensitivity Audit:* Exact `[tiab]` PubMed query excluding PMC (`NOT "pubmed pmc"[sb]`, Dec 21, 2026) retrieved 940 records; removing **7** genuine database-level duplicates prior to screening (5 already captured in the primary PMC search due to NCBI subset-tag lag + 2 dual-PMID PubMed records sharing identical DOIs) left **933 unique screened records** (0 NWICU). Applying the identical 4 eligibility criteria (916 with PubMed abstracts, 17 without; one missing title recovered via DOI metadata) excluded 778 records and yielded **155 eligible MIMIC-IV studies**, of which **145/155 (93.5%)** complete full texts were retrieved and audited (10 unavailable). Among 18 public author repositories (11 containing MIMIC-IV extraction code), **0/11** inspected live extraction repositories (**0/145** retrieved reports with publicly verified complete reconciliation) implemented status-cleaned, era-guarded (`≥2017`), multichannel eMAR reconciliation (`S23_NonPMC_PubMed_Audit`; Supplementary Note 4).
- **Screening Workflow:** All 1,142 unique PMC records entered algorithmic prescreening followed by LLM-assisted title/abstract eligibility triage of 579 candidates (`OpenAI gpt-6.3-astra` via locally invoked CLI, 520-char abstract truncation; exact prompt in Supplementary Note 4) and manual full-text/repository adjudication of all 89 full-text candidates, yielding **85 eligible reports** (complete final dispositions in `S21_PMC_1142_Final_Ledger`).

---

## 3. Eligibility Criteria

A PMC record was classified as **eligible** if all 4 criteria were met:

1. **Original empirical research** (excluding reviews, editorials, errata, protocol-only articles, dataset descriptors without clinical exposure evaluation, and generic benchmark wrappers).
2. **Target inpatient database:** Analyzes MIMIC-IV (v1.0–v3.1) or NWICU (v0.1.0) inpatient hospitalizations (`hosp` and/or `icu` modules; excluding MIMIC-III-only, pre-v1.0 MIMIC-IV v0.4, and standalone emergency-department-only analyses without inpatient records; sensitivity counts retaining/excluding v0.4 reference citations = 87 and 83).
3. **Inpatient medication exposure or action:** Evaluates a specific inpatient drug, drug class, drug combination, or medication treatment decision as a primary exposure, treatment arm, intervention, or prediction/recommendation target label.
4. **Quantitative, evaluable primary endpoint:** Reports a reproducible quantitative primary estimate (eg, odds ratio [OR], hazard ratio [HR], risk ratio, risk difference [RD], average treatment effect, diuretic efficiency, area under the receiver operating characteristic curve [AUROC], sensitivity at a validation-selected false-positive-rate threshold, or ranking metric such as mean average precision at 3 [MAP@3]).

---

## 4. Repository-Audit Disposition Categories

Each eligible report (*n* = 85) was audited via public repository APIs (including full recursive tree checks where live) and assigned 1 mutually exclusive disposition:

- **No public author repository / infrastructure link only (*n* = 47):** No linked study-specific repository, or links solely to generic third-party infrastructure (eg, `MIT-LCP/mimic-code`).
- **Inaccessible, incomplete, or duplicate repository (*n* = 16):** Broken/private link (HTTP 404; *n* = 3), model-only or incomplete repository lacking EHR medication-extraction code (*n* = 12), or preprint duplicate of an included report (*n* = 1, `PMC12075795`).
- **Live EHR-extraction repository, excluded after static audit (*n* = 11):** Unavailable external/proprietary cohort or unloaded modality, or pure-ICU non-prescription benchmark scope (*n* = 7); or incomplete/schema-mismatched pipeline missing unpublished intermediate tables or artifacts (*n* = 4).
- **Executable without prior eMAR cleaning (*n* = 8):** Live, runnable study-specific extraction code relying on orders, prescriptions, or single-channel infusion tables with all required tables available locally (MIMIC-IV v3.1, open-access MIMIC-IV-ECG, and/or NWICU v0.1.0).
- **Documented status-cleaned eMAR (*n* = 3):** Author repository explicitly extracted and filtered `hosp.emar` administered events.

---

## 5. Evaluation Tiers, Era Guardrail, and Substitution Design

Because MIMIC-IV's host hospital deployed barcode eMAR progressively during 2014–2016 and reached near-complete coverage in 2017, we enforced a **conservative admission-level calendar guardrail** (`adm_yr_lo ≥ 2017`, derived from each admission's `admittime` offset relative to `anchor_year` and `anchor_year_group`) rather than filtering on raw `anchor_year_group` alone, avoiding boundary misclassification across multi-admission patients.

The **11 evaluated studies** (8 executable + 3 prior cleaned-eMAR; including 2/2 eligible NWICU studies) were assigned to 3 evaluation tiers matching repository completeness (exact per-study designs and any adaptations/reconstructions appear in `table_s_11studies_design_and_adaptation_matrix.csv`):

1. **Tier 1 — Executable studies without prior eMAR cleaning (*n* = 8):**
   - *Stage 1 (Baseline verification, original era):* Align MIMIC-IV v3.1 to the original study's database release window (eg, ≤2019 for v1.x/v2.x studies) and verify baseline cohort size and primary estimate direction/magnitude.
   - *Stage 2 (Same-era, outcome-blinded substitution, `adm_yr_lo ≥ 2017`):* Hold inclusion/exclusion criteria, index time (`t0`), outcome definition, covariates, model specification, cross-validation splits, and random seeds fixed across arms while substituting only the medication exposure source (original baseline vs minimal clean `emar`-only vs `rx2mar` multichannel reconciled administration). Depending on repository completeness, evaluations comprised direct replays, reconstructed-cohort or tabular-baseline reanalyses (eg, Ross et al tabular GBDT baseline; Jiang et al reconstructed ICD cohort; Chen et al source-informed ECG cohort; She et al 6-h landmark sensitivity), or an architecture-faithful adapted 5-fold daily pipeline (`catch22` + summary features; 7 documented adaptations in Supplementary Note 1) where trained weights were absent (Bolton et al, 2024).
2. **Tier 2 — Runnable prior cleaned-eMAR studies (*n* = 1; Wang et al, 2026):** Multi-arm reanalysis across MIMIC-IV and NWICU assessing sensitivity to era guarding, `Rx`-only substitution, and NWICU `Confirmed`-only index/outcome rows.
3. **Tier 3 — Non-runnable prior cleaned-eMAR studies (*n* = 2; Jagesar et al, 2026; Sacha et al, 2025):** Census-level SQL/R forensic exposure audits quantifying historical reference-positive stays missed without an era guardrail (and blacklist leakage where applicable), because trained external-cohort weights (AmsterdamUMCdb TARNet) or downstream modeling scripts were absent from the repositories.

---

## 6. Prespecified Quantitative Impact Criteria

All evaluated studies and primary estimates are reported regardless of magnitude or direction:

- **Cohort and exposure shift:** Net percentage change in eligible cohort size, exposure prevalence shift, reclassification counts, and Cohen κ.
- **Primary estimate shift:** Paired point estimates and 95% CIs (patient/subject-clustered bootstrap where paired), plus absolute shifts (ΔRD, ΔAUROC, Δlog-OR/HR, ΔMAP@3, ΔDE24, or ΔTPR at validation-selected thresholds targeting 10% FPR).
- **Substantive-change reference thresholds (prespecified prior to outcome inspection):**
  - 95% CI crossing the null (`1.0` for OR/HR; `0` for RD/differences) or sign reversal relative to the same-era original baseline; **or**
  - `|ΔRD| ≥ 2.0` percentage points (pp); **or**
  - `|ΔAUROC| ≥ 0.02`; **or**
  - `|Δlog(OR/HR)| ≥ 0.18` (≈20% ratio shift) or `≥20%` relative change in excess risk.
- **Ratio-scale equivalence evaluation (post hoc addition):** Adjusted `log-OR` / `log-HR` 95% CIs were compared against `×1.10` (`±ln 1.10 = ±0.0953`) and `×1.25` (`±0.2231`) equivalence bands to distinguish narrow-CI stability from wide-CI imprecision.

---

## 7. Prespecified Criteria Versus Post-Hoc Sensitivity Additions

Table S-P1 transparently separates post hoc sensitivity additions and methodological refinements from the prespecified primary study protocol.

| # | Addition / Refinement | Rationale | Impact on Reported Results |
|---|---|---|---|
| 1 | **Post hoc ratio-scale equivalence bands (`×1.10` / `×1.25`) and ICU-`outtime` cap sensitivity** | Distinguished narrow-CI stability (e.g., scheduled oral P2Y12) from underpowered wide CIs and isolated prescription-capping effects in Bolton et al (2024). | Clarified equivalence interpretation without altering primary paired CIs; isolated ICU-`outtime` cap left Bolton switch-date shift at 21.5% and ΔTPR at −5.47 pp. |
| 2 | **Primary landmark ICU covariate aligned to `icu_before_6h` (`icu_before_24h` preserved in full sensitivity tables) plus no-ED-`medrecon` home-medication sensitivity** | Reduced post-exposure covariate contamination in 24-h landmark models. | MIMIC-IV IV magnesium sulfate ΔRD moved from −0.08 to −0.95 pp (attenuating to −0.24 pp after cardiac-surgery service adjustment); removing home-medication flags kept methylprednisolone, warfarin, and KCl within 0.04 pp and strengthened insulin to +0.42 pp (*P* = 0.006). |
| 3 | **Harmonized global first-admission deduplication, Holm-22 multiplicity checks, and exact integer-second / `Decimal` / whole-row Clock A laboratory selection** | Addressed repeated hospitalizations, multiple testing across differential-misclassification probes, and floating-point/row-selection edge cases. | Preserved all primary directions, withholding gradients (warfarin 6.1-fold; insulin 21.5-fold), and 6/6 MIMIC-IV Holm-adjusted specificity tests; refined minor Clock A threshold rates with zero qualitative change. |
| 4 | **Separate supplementary non-PMC PubMed full-text sensitivity audit (940 retrieved → 7 database duplicates removed → 933 screened; 155 eligible; 145 retrieved)** | Assessed whether restricting the primary open-code census to PubMed Central biased eMAR-adoption findings. | Confirmed 0/11 inspected live extraction repositories (0/145 retrieved reports with publicly verified complete reconciliation) implemented status-cleaned, era-guarded, multichannel eMAR reconciliation (`S23_NonPMC_PubMed_Audit`). |
