# Study Protocol and Substantive Deviations Log: PubMed Central Open-Code Audit and Published-Study Reanalysis

**Associated Manuscript:** *Ordered Versus Administered Inpatient Medications in Electronic Health Records: Cross-Vendor Validation and Reanalysis Study*  
**Software Release:** `rx2mar` v2.1.3 (MIT license; `https://github.com/Sjzz114514/rx2mar`)  
**Reporting Frameworks:** PRISMA-ScR (literature identification, screening, and attrition) and RECORD-PE (observational pharmacoepidemiology reanalyses)  
**Registration Status:** Initial eligibility and drift criteria were prespecified in an internal protocol prior to outcome inspection (December 14, 2026) and were **not** filed in an external registry (consistent with PRISMA-ScR Item 5; PROSPERO does not accept scoping reviews or computational reproducibility audits). All substantive amendments—including those made after inspecting initial results—are transparently documented in Section 7 below.

---

## 1. Objectives

1. **Open-Code and eMAR Adoption Audit:** Among peer-reviewed inpatient medication studies using MIMIC-IV (v1.0–v3.1) or NWICU (v0.1.0) indexed in PubMed Central (PMC) with a mention of a public code host (without medication-name filtering), quantify what proportion (a) already used status-cleaned electronic medication administration records (eMAR), (b) provided runnable study-specific medication-extraction code, or (c) were non-executable due to missing, incomplete, or external-data-dependent pipelines.
2. **Same-Era Exposure-Source Reanalysis:** Across all eligible, locally executable studies—and all prior cleaned-eMAR studies—quantify how cohort eligibility, exposure classification, primary effect or predictive-performance estimates, and operational endpoints change when **only** the medication exposure-extraction source is substituted on the exact same high-eMAR-coverage era (`adm_yr_lo ≥ 2017`).

---

## 2. Search Strategy and Negative Controls

- **Primary Database:** Full-text NCBI PubMed Central (PMC) archive (no date upper-bound truncation, capturing 2026/early-access records; MIMIC-IV v1.0 launched in 2020 and NWICU v0.1.0 in 2024).
- **Verbatim Zero-Drug-Filter Query (*n* = 1,142 unique PMC records):**
  `("MIMIC-IV" OR "MIMIC IV" OR "MIMIC-4" OR "MIMIC 4" OR "MIMICIV" OR "NWICU" OR "Northwestern ICU") AND ("github.com" OR "github" OR "gitlab.com" OR "gitlab" OR "zenodo.org" OR "zenodo" OR "osf.io" OR "figshare" OR "bitbucket.org" OR "codeocean")`
- **Negative-Control Checks:**
  1. *PMC records mentioning "code availability" without a named host:* Initial snapshot *n* = 147 (subsequent expanded live phrase screen *n* = 174; `negative_control_hidden_code_ledger.csv`) — 0 missed executable inpatient medication studies.
  2. *Non-PMC paywalled PubMed records:* *n* = 977 total MIMIC-IV records outside PMC XML access (documented as the open-access scope boundary); screening the 12 records containing code-availability keywords in titles/abstracts yielded 0 missed inpatient medication-exposure studies.
- **Screening Workflow:** All 1,142 unique records entered an algorithmic prescreen followed by LLM-assisted dual review of 579 candidates and manual adjudication, yielding 89 full-text/repository audits (87 JATS XML plus 2 offline-verified records) and 85 eligible studies (complete record-level dispositions in `prisma_1142_complete_master_ledger.csv`).

---

## 3. Eligibility Criteria

A PMC record was classified as **eligible** if all 4 criteria were met:

1. **Original empirical research** (excluding reviews, editorials, errata, protocol-only articles, dataset descriptors without clinical exposure evaluation, and generic benchmark wrappers).
2. **Target inpatient database:** Analyzes MIMIC-IV (v1.0–v3.1) or NWICU (v0.1.0) inpatient hospitalizations (`hosp` and/or `icu` modules; excluding MIMIC-III-only, pre-v1.0 MIMIC-IV v0.4, and standalone emergency-department-only analyses without inpatient records; sensitivity counts retaining/excluding v0.4 reference citations = 87 and 83).
3. **Inpatient medication exposure or action:** Evaluates a specific inpatient drug, drug class, drug combination, or medication treatment decision as a primary exposure, treatment arm, cohort-defining denominator, or prediction/recommendation target label.
4. **Quantitative, evaluable primary endpoint:** Reports a reproducible quantitative primary estimate (eg, odds ratio [OR], hazard ratio [HR], risk ratio, risk difference [RD], average treatment effect, diuretic efficiency, area under the receiver operating characteristic curve [AUROC], sensitivity at a fixed false-positive rate, or ranking metric such as mean average precision at 3 [MAP@3]).

---

## 4. Repository-Audit Disposition Categories

Each eligible study (*n* = 85) was audited via public repository APIs (including full recursive tree checks where live) and assigned 1 mutually exclusive disposition:

- **No public author repository / infrastructure link only (*n* = 47):** No linked study-specific repository, or links solely to generic third-party infrastructure (eg, `MIT-LCP/mimic-code`).
- **Inaccessible, incomplete, or duplicate repository (*n* = 16):** Broken/private link (HTTP 404; *n* = 3), model-only or incomplete repository lacking EHR medication-extraction code (*n* = 12), or duplicate preprint (*n* = 1).
- **Live EHR-extraction repository, excluded after static audit (*n* = 11):** Unavailable external/proprietary cohort or unloaded modality, or pure-ICU non-prescription benchmark scope (*n* = 7); or incomplete/schema-mismatched pipeline missing unpublished intermediate tables or artifacts (*n* = 4).
- **Executable without prior eMAR cleaning (*n* = 8):** Live, runnable study-specific extraction code relying on orders, prescriptions, or single-channel infusion tables with all required tables available locally (MIMIC-IV v3.1, open-access MIMIC-IV-ECG, and/or NWICU v0.1.0).
- **Already used status-cleaned eMAR (*n* = 3):** Author repository explicitly extracted and filtered `hosp.emar` administered events.

---

## 5. Evaluation Tiers, Era Guardrail, and 3-Arm Substitution

Because MIMIC-IV's host hospital deployed barcode eMAR progressively during 2014–2016 and reached near-complete coverage in 2017, we enforced a **conservative admission-level calendar guardrail** (`adm_yr_lo ≥ 2017`, derived from each admission's `admittime` offset relative to `anchor_year` and `anchor_year_group`) rather than filtering on raw `anchor_year_group` alone, avoiding boundary misclassification across multi-admission patients.

The **11 evaluated studies** (8 executable + 3 prior cleaned-eMAR; including 2/2 eligible NWICU studies) were assigned to 3 evaluation tiers matching repository completeness:

1. **Tier 1 — Executable studies without prior eMAR cleaning (*n* = 8):**
   - *Stage 1 (Baseline verification, original era):* Align MIMIC-IV v3.1 to the original study's database release window (eg, ≤2019 for v1.x/v2.x studies) and verify baseline cohort size and primary estimate direction/magnitude.
   - *Stage 2 (Same-era, outcome-blinded 3-arm substitution, `adm_yr_lo ≥ 2017`):* Hold inclusion/exclusion criteria, index time (`t0`), outcome definition, covariates, model specification, cross-validation splits, and random seeds strictly fixed, swapping **only** the medication exposure source:
     - **Original baseline arm:** Author's exact original extraction logic restricted to the high-eMAR era.
     - **Minimal clean `emar`-only arm:** Standard `hosp.emar` query restricted to administered `event_txt` statuses (without ICU-pump union or dual-track quarantine/route guards).
     - **`rx2mar` arm:** Full multichannel reconciled administration (`emar` + `icu.inputevents` union, nontherapeutic quarantine, causal as-of route resolution, and exit-time capping).
   - Where an executable repository omitted exported trained neural-network weights (Bolton et al, 2024), we executed an architecture-faithful adapted 5-fold daily pipeline (`catch22` + summary features) and documented all 7 adaptations in `EXTENDED_METHODS_AND_SENSITIVITIES_APPENDIX.md`.
2. **Tier 2 — Runnable prior cleaned-eMAR studies (*n* = 1; Wang et al, 2026):** Full verbatim multi-arm reanalysis across MIMIC-IV and NWICU, assessing sensitivity to era guarding, `Rx`-only substitution, and NWICU `Confirmed`-only index/outcome rows.
3. **Tier 3 — Non-runnable prior cleaned-eMAR studies (*n* = 2; Jagesar et al, 2026; Sacha et al, 2025):** Census-level SQL/R forensic exposure audits quantifying historical exposure loss without an era guardrail (and blacklist leakage where applicable), because trained external-cohort weights (AmsterdamUMCdb TARNet) or downstream modeling scripts were absent from the repositories.

---

## 6. Prespecified Quantitative Impact Criteria

All evaluated studies and primary estimates are reported regardless of magnitude or direction:

- **Cohort and exposure shift:** Net percentage change in eligible cohort size, exposure prevalence shift, reclassification counts, and Cohen κ.
- **Primary estimate shift:** Paired point estimates and 95% CIs (patient/subject-clustered bootstrap where paired), plus absolute shifts (ΔRD, ΔAUROC, Δlog-OR/HR, ΔMAP@3, ΔDE24, or ΔTPR at fixed FPR).
- **Substantive-change reference thresholds (prespecified prior to outcome inspection):**
  - 95% CI crossing the null (`1.0` for OR/HR; `0` for RD/differences) or sign reversal relative to the same-era original baseline; **or**
  - `|ΔRD| ≥ 2.0` percentage points (pp); **or**
  - `|ΔAUROC| ≥ 0.02`; **or**
  - `|Δlog(OR/HR)| ≥ 0.18` (≈20% ratio shift) or `≥20%` relative change in excess risk.
- **Ratio-scale equivalence evaluation:** Adjusted `log-OR` / `log-HR` 95% CIs were compared against `×1.10` (`±ln 1.10 = ±0.0953`) and `×1.25` (`±0.2231`) equivalence bands to distinguish null-equivalent stability from wide-CI imprecision.

---

## 7. Summary of Substantive Amendments and Deviations from the Initial Prespecified Protocol

Table S-P1 summarizes all substantive methodological changes relative to the initial study plan, explicitly distinguishing changes made **before** versus **after** inspecting initial outcome results. Routine minor edits (eg, typographical fixes, figure/table formatting, and software-package hardening verified to produce zero changes in reported warehouse results) are omitted.

| # | Timing (Relative to Outcome Inspection) | Substantive Change / Deviation | Rationale | Impact on Reported Results |
|---|---|---|---|---|
| 1 | **Before** outcome inspection (Dec 2026) | Removed all medication-name filters from the PMC search query, expanding from an initial *n* = 655 to the exhaustive *n* = 1,142 zero-drug-filter query; added negative-control screens. | Eliminated potential drug-keyword selection bias and verified whether open-code studies were missed. | Added 487 screened PMC records and 0 additional executable studies. |
| 2 | **Before** outcome inspection (Dec 2026) | Replaced raw `anchor_year_group` filtering with a conservative admission-level calendar bound (`adm_yr_lo ≥ 2017`) and finalized the mutually exclusive attrition taxonomy. | Prevented multi-admission date-shift boundary crossings from misclassifying pre-2017 stays into the high-eMAR era. | Standardized era restriction across all primary analyses and reanalyses. |
| 3 | **After** inspecting initial outputs from the first 5 studies (Dec 2026) | Expanded execution to include the remaining 3 locally feasible open-code studies (Otabor et al, 2026; She et al, 2026; Chen et al, 2026 using open-access MIMIC-IV-ECG) plus forensic audit of Sacha et al (2025); added blinded study-drug quarantine rules and corrected script-fidelity issues (eg, BAN-ADHF unit `mL/mg` vs `mL/40 mg`; net cohort-expansion denominator). | Avoided omitting feasible public-code studies and ensured faithful alignment with original authors' code and units. | Expanded evaluated set to 10 studies (all 3/3 prior eMAR studies audited); all post-inspection repairs disclosed in `table_s_11studies_design_and_adaptation_matrix.csv`. |
| 4 | **After** inspecting initial 5 studies (Dec 2026) | Upgraded Wang et al (2026) to full verbatim dual-database (MIMIC-IV + NWICU) downstream reanalysis; finalized formulary quarantine (`728 → 708` entries, removing 20 nontherapeutic/placeholder entries). | Maximized cross-vendor evidence using both MIMIC-IV and NWICU and removed non-drug placeholders consistently across datasets. | Established dual-database coverage for 2/2 eligible NWICU studies; excluded 20 nontherapeutic entries (full rationale in `table_s_formulary_728_selection_rationale_en.csv`). |
| 5 | **After** inspecting initial 5 studies (Dec 2026) | Completed full recursive repository-tree audit across all 89 full texts; added the adapted 5-fold daily reanalysis of Bolton et al (2024) (7 documented adaptations) and added `×1.10` / `×1.25` equivalence bands and `icu`-`outtime` sensitivity. | Captured the sole remaining executable study lacking exported weights and separated true near-null equivalence from underpowered wide CIs. | Completed evaluation of all 11/11 code-accessible eligible studies. |
| 6 | **After** inspecting initial 5 studies (Dec 2026) | Aligned the primary 24-h landmark baseline ICU covariate from `icu_before_24h` to `icu_before_6h` (preserving `icu_before_24h` in full sensitivity tables); completed offline verification of 2 XML-restricted eligible records (`PMC12404771` PDF; `PMC13274325` footnotes). | Reduced postexposure covariate contamination by matching other `≤+6`-h baseline anchors; closed remaining full-text XML gaps without assuming non-availability. | Neither XML-restricted paper contained an author EHR extraction repo. Under `icu_before_6h`, MIMIC-IV IV magnesium sulfate → hypermagnesemia shifted from −0.08 pp (95% CI −0.76 to +0.66) to −0.95 pp (95% CI −1.72 to −0.18), explained by post-6-h cardiac-surgery-service ICU transfers; full `icu_before_24h` estimates remain in `table_s_clockB_icu24h_sensitivity.csv` and `table_s_vpt_icu24h_sensitivity.csv`. |
