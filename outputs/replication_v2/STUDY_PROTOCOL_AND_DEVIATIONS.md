# Study Protocol and Substantive Deviations Log: PubMed Central Open-Code Audit and Published-Study Reanalysis

**Associated Manuscript:** *Unreconciled medication orders and unverified eMAR pipelines distort clinical AI and EHR studies*  
**Software Release:** `rx2mar` v2.1.4 (MIT license; `https://github.com/Sjzz114514/rx2mar`; analytical warehouses built under v2.1.2)  
**Reporting Frameworks:** PRISMA-ScR (literature identification, screening, and attrition) and RECORD-PE (key-item crosswalk for observational EHR pharmacoepidemiology validation)  
**Registration Status:** Initial eligibility and drift criteria were prespecified in an internal protocol prior to outcome inspection (December 14, 2026) and were **not** filed in an external registry (consistent with PRISMA-ScR Item 5; PROSPERO does not accept scoping reviews or computational reproducibility audits). All substantive amendments—including those made after inspecting initial results—are transparently documented in Section 7 below.

---

## 1. Objectives

1. **Open-Code and eMAR Adoption Audit:** Among peer-reviewed inpatient medication reports using MIMIC-IV (v1.0–v3.1) or NWICU (v0.1.0) indexed in PubMed Central (PMC) with a mention of predefined code-host search terms (without medication-name filtering), quantify what proportion (a) documented status-cleaned electronic medication administration records (eMAR), (b) provided runnable study-specific medication-extraction code, or (c) were non-executable due to missing, incomplete, or external-data-dependent pipelines.
2. **Same-Era Exposure-Source Evaluation:** Across all locally executable studies—and all prior cleaned-eMAR studies—quantify how cohort eligibility, exposure classification, primary association or predictive-performance estimates, and operational endpoints change when medication exposure-extraction sources are substituted within the high-eMAR-coverage era (`adm_yr_lo ≥ 2017`).

---

## 2. Search Strategy and Targeted Negative Controls

- **Primary Database:** Full-text NCBI PubMed Central (PMC) archive (no date upper-bound truncation, capturing 2026/early-access records; MIMIC-IV v1.0 launched in 2020 and NWICU v0.1.0 in 2024).
- **Verbatim Zero-Drug-Filter Query (*n* = 1,142 unique PMC records; 10 search expressions covering 7 platforms):**
  `("MIMIC-IV" OR "MIMIC IV" OR "MIMIC-4" OR "MIMIC 4" OR "MIMICIV" OR "NWICU" OR "Northwestern ICU") AND ("github.com" OR "github" OR "gitlab.com" OR "gitlab" OR "zenodo.org" OR "zenodo" OR "osf.io" OR "figshare" OR "bitbucket.org" OR "codeocean")`
- **Targeted Negative-Control Checks:**
  1. *PMC records mentioning "code availability" without a named host:* Initial snapshot *n* = 147 (expanded live phrase screen *n* = 174; `negative_control_hidden_code_ledger.csv`) — 0 missed executable inpatient medication studies.
  2. *Supplementary Non-PMC PubMed Full-Text Sensitivity Audit:* Exact `[tiab]` PubMed query excluding PMC (`NOT "pubmed pmc"[sb]`, Dec 21, 2026) retrieved *n* = 940 raw records (**935** PMID-distinct from primary PMC after reconciling 5 exact overlapping PMIDs, all excluded; 0 NWICU). Applying the identical 4 eligibility criteria using available titles and complete, untruncated abstracts where present (923 abstracts available, 17 unavailable in PubMed; one missing PubMed title [`PMID 40626736`] recovered via publisher/DOI metadata), followed by full-text adjudication where obtainable, yielded **155 eligible MIMIC-IV studies** (785 excluded), of which **145/155 (93.5%)** complete full texts were retrieved and audited (10 unavailable). Among 18 public author repositories (11 containing MIMIC-IV extraction code), **0/11** inspected live extraction repositories (**0/145** retrieved reports) were identified as implementing status-cleaned, era-guarded (`≥2017`), multichannel eMAR reconciliation (PMID-level dispositions in `table_s_non_pmc_940_fulltext_audit_ledger.csv`; Supplementary Note 4).
- **Screening Workflow:** All 1,142 unique PMC records entered algorithmic prescreening followed by LLM-assisted title/abstract eligibility assessment of 579 candidates (`OpenAI gpt-6.3-astra` via locally invoked CLI, 520-char abstract truncation; exact prompts and batch sizes in Supplementary Note 4) and manual full-text/repository adjudication of all 89 full-text candidates (87 JATS XML + 2 offline-verified records), yielding **85 eligible reports** (complete consolidated dispositions in `prisma_1142_final_consolidated_ledger.csv`).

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
- **Ratio-scale equivalence evaluation (added post hoc in Amendment 5):** Adjusted `log-OR` / `log-HR` 95% CIs were compared against `×1.10` (`±ln 1.10 = ±0.0953`) and `×1.25` (`±0.2231`) equivalence bands to distinguish narrow-CI stability from wide-CI imprecision.

---

## 7. Summary of Substantive Amendments and Deviations from the Initial Prespecified Protocol

Table S-P1 summarizes all substantive methodological changes relative to the initial study plan, explicitly distinguishing changes made **before** versus **after** inspecting initial outcome results.

| # | Timing (Relative to Outcome Inspection) | Substantive Change / Deviation | Rationale | Impact on Reported Results |
|---|---|---|---|---|
| 1 | **Before** outcome inspection (Dec 2026) | Removed all medication-name filters from the PMC search query, expanding from an initial *n* = 655 to the exhaustive *n* = 1,142 zero-drug-filter query; added targeted negative-control screens. | Eliminated potential drug-keyword selection bias and verified whether open-code studies were missed. | Added 487 screened PMC records and 0 additional executable studies. |
| 2 | **Before** outcome inspection (Dec 2026) | Replaced raw `anchor_year_group` filtering with a conservative admission-level calendar bound (`adm_yr_lo ≥ 2017`) and finalized the mutually exclusive attrition taxonomy. | Prevented multi-admission date-shift boundary crossings from misclassifying pre-2017 stays into the high-eMAR era. | Standardized era restriction across all primary analyses and reanalyses. |
| 3 | **After** inspecting initial outputs from the first 5 studies (Dec 2026) | Expanded execution to include the remaining 3 locally feasible open-code studies (Otabor et al, 2026; She et al, 2026; Chen et al, 2026 using open-access MIMIC-IV-ECG) plus forensic audit of Sacha et al (2025); added blinded study-drug quarantine rules and corrected script-fidelity issues (eg, BAN-ADHF unit `mL/mg` vs `mL/40 mg`; net cohort-expansion denominator). | Avoided omitting feasible public-code studies and ensured faithful alignment with original authors' code and units. | Expanded evaluated set to 10 studies (all 3/3 prior eMAR studies audited); all post-inspection repairs disclosed in `table_s_11studies_design_and_adaptation_matrix.csv`. |
| 4 | **After** inspecting initial 5 studies (Dec 2026) | Upgraded Wang et al (2026) to dual-database (MIMIC-IV + NWICU) downstream reanalysis; finalized formulary quarantine (`728 → 708` entries, removing 20 nontherapeutic/placeholder entries). | Maximized cross-system evidence using both MIMIC-IV and NWICU and removed non-drug placeholders consistently across datasets. | Established dual-database coverage for 2/2 eligible NWICU studies; excluded 20 nontherapeutic entries (full rationale in `table_s_formulary_728_selection_rationale_en.csv`). |
| 5 | **After** inspecting initial 5 studies (Dec 2026) | Completed full recursive repository-tree audit across all 89 full texts; added the adapted 5-fold daily reanalysis of Bolton et al (2024) (7 documented adaptations) and added post hoc `×1.10` / `×1.25` equivalence bands and `icu`-`outtime` sensitivity. | Captured the sole remaining executable study lacking exported weights and separated narrow-CI stability from underpowered wide CIs. | Completed evaluation of all 11 evaluated studies (8 locally executable without prior eMAR cleaning plus all 3 prior cleaned-eMAR studies, from 22 live extraction repositories; consolidated in `prisma_1142_final_consolidated_ledger.csv`). |
| 6 | **After** inspecting initial 5 studies (Dec 2026) | Aligned the primary 24-h landmark baseline ICU covariate from `icu_before_24h` to `icu_before_6h` (preserving `icu_before_24h` in full sensitivity tables); completed offline verification of 2 XML-restricted eligible records (`PMC12404771` PDF; `PMC13274325` footnotes); subsequently added decimal-safe Clock A thresholds, exact integer-second Clock A timestamps, deterministic whole-row lab selection, harmonized global first-admission deduplication, Holm-22 multiplicity checks, a no-ED-`medrecon` home-medication landmark sensitivity (`table_s_clockB_no_homemed_sensitivity.csv`), and a full-text supplementary non-PMC PubMed sensitivity audit across all 940 exact `[tiab]` non-PMC records (155 eligible; 145/155 [93.5%] retrieved; `table_s_non_pmc_940_fulltext_audit_ledger.csv`). | Reduced postexposure covariate contamination, closed full-text XML gaps, eliminated binary floating-point/row-stitching artifacts, and strengthened statistical and screening provenance. | Under `icu_before_6h`, MIMIC-IV IV magnesium sulfate ΔRD shifted from −0.08 to −0.95 pp (attenuated to −0.24 pp after cardiac-surgery service adjustment). Exact integer-second Clock A timestamps and decimal thresholds updated minor counts/rates (eg, KCl `78.8%/83.0% vs 84.7%`, MgSO₄ `95.4%/94.5% vs 31.9%`, warfarin `62.2%/47.6% vs 13.8%`, insulin low-glucose withholding `56.0% [4,515/8,067]`) and whole-row NWICU warfarin selection updated *n* from 764 to 763 (`38.1%`), with all continuous inferences and scientific conclusions unchanged. |
