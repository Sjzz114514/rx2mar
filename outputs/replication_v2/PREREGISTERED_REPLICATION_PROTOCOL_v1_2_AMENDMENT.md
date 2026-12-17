# Protocol Amendment v1.2 (Pre-Execution Audit Closure — Frozen Prior to Running Any 3-Arm Outcome Models)

**Supersedes / Amends**: `PREREGISTERED_REPLICATION_PROTOCOL.md` (v1.1 preserved untouched on disk)
**Audit Trigger**: Independent Pre-Execution Forensic Audit by G-Academician (`outputs/replication_v2/codex_r1_r8_pre_execution_audit.md`)
**Timestamp**: `2026-12-14`

---

## 1. PRISMA-ScR 1,142-Row Master Ledger & Unified NR Taxonomy

- Complete 1,142-row record-level ledger saved to `outputs/replication_v2/prisma_1142_complete_master_ledger.csv` with SHA-256 search manifest `outputs/replication_v2/search_manifest_v1_2.json` (`pmcid_list_sha256: cc37d679e608...`).
- **Unified Mutually Exclusive Attrition Codes**:
  - `NR-1a`: Infrastructure link only (e.g., `MIT-LCP/mimic-code`) or no author repository (`n = 50`).
  - `NR-1b`: Author repository link dead (`404`), private, or unreachable (`n = 3`).
  - `NR-1c`: Live author repository with missing EHR medication-extraction SQL/code OR statically confirmed missing mandatory intermediate files / external mapping tables (`n = 14` initial model-only + static-audit closures below).
  - `NR-2`: Primary estimand requires unavailable external/private cohorts or unloaded modalities (e.g., MIMIC-IV-ECG, private UF hospital EHR, pooled non-MIMIC multi-database HR without standalone MIMIC-IV estimand).
  - `NR-3`: Original repository already extracts cleaned `hosp.emar` (`n = 3`: `PMC13825851`, `PMC12925864`, `PMC12377302`). Logged separately; `PMC12925864` undergoes dedicated 4-level forensic audit.
  - `NR-4`: Executed Stage-1 baseline computational reproduction failed to recover published cohort/estimand after faithful translation.
- **Complete Outcome-Blind Static Disposition of All 18/18 Tier-A Candidates**:
  - **Primary Replicable Clinical/ML Cohort Entering Stage 1**:
    - `R5` (`PMC11167871`, *BMC Infect Dis* 2024, `simpleseasalt/sepsis_P2Y12`, `hosp.prescriptions`) — **Direct Prescription → Administration causal cohort testbed**.
    - `R4` (`PMC11790099`, *PLOS Digit Health* 2025, `soda-inria/causal_ehr_mimic`, `icu.inputevents`) — **Direct ICU Pump vs eMAR-Only vs `rx2mar` (`C − B`) causal cohort testbed** (stratified separately from prescription studies!).
    - `R2` (`PMC13635169`, *Nat Commun* 2026, `SAFEHR-data/ivos-model-public`, `hosp.prescriptions`, MIMIC-IV v3.1) — **Clinical decision-support prediction task** (reported separately from causal HR/ATE!).
    - `R7` (`PMC12777454`, *BMC Psychiatry* 2025, `maximinl/scz_med_recommender`, `hosp.prescriptions`, **MIMIC-IV v3.1 + NWICU**) — **Dual-database prescription-vs-eMAR medication-sequence & label shift audit** (model `.pkl` missing for external validation noted as partial `NR-1c`).
  - **Static `NR-2` Closures (`n = 4`)**: `PMC12075795` (`R1`, pooled eICU+MIMIC HR & missing `patient_info.csv`), `PMC13547183` (requires `MIMIC-IV-ECG`), `PMC12882935` (private UF EHR), `PMC13354260` (6-database pooled mortality HR, ICU `inputevents` norepinephrine dosing).
  - **Static `NR-1c` Incomplete Pipeline / External Mapping Closures (`n = 6`)**: `PMC11607445` (`R3` OptAB missing pre-built pickle tensor chain), `PMC12646553` (`R8` CSRec missing 5 DrugBank/RxNorm/DDI maps), `PMC11511869` (KGDNet missing external DDI/DrugBank maps), `PMC11418268` (DrugDoctor missing DrugBank SMILES/DDI), `PMC10787786` (Bolton IVOS predecessor to R2, notebooks start from pre-extracted CSVs), `PMC13783654` (`R6` AlbinHF_tte missing merge script & 54h event SQL — verified separately whether SQL `00-11` cleanly reconstructs cohort).
  - **Scope-Separated Pure ICU `inputevents` Non-Prescription Benchmarks (`n = 4`)**: `PMC13800141` (selective deferral geometry benchmark), `PMC12334695` (APRICOT-M multi-task ICU state-space model), `PMC10524813` (descriptive ICU racial disparity), `PMC13445343` (BAN-ADHF IV diuretic efficiency score validation).

---

## 2. Admission-Level Conservative High-eMAR Guardrail

- Rejects raw `anchor_year_group` alone due to multi-admission date-shift boundary crossing.
- Computes admission-level conservative calendar bounds:
  - `offset = EXTRACT(YEAR FROM admittime) - anchor_year`
  - `adm_yr_lo = anchor_group_lower + offset`, `adm_yr_hi = anchor_group_upper + offset`
- **Primary High-eMAR Population**: `adm_yr_lo >= 2017` (100% guaranteed post-eMAR rollout).
- **Sensitivity Stratum**: Cross-boundary admissions (`adm_yr_lo < 2017 AND adm_yr_hi >= 2017`).
- Never conditions eMAR-era eligibility on whether a patient has an eMAR record for the target drug!
- Version parity on MIMIC-IV v3.1 vs v2.2 papers explicitly labeled **version-approximate baseline reproduction** (`adm_yr_hi <= 2019` or `anchor_year_group <= '2017 - 2019'`).
- NWICU coverage verified independently (does not assume BIDMC 2017 threshold).

---

## 3. Dual Analytical Decomposition (Resolving Eligibility vs Reclassification Conflict)

For every study entering Stage 2, BOTH analyses are reported side-by-side without outcome-driven selection:
- **Analysis A (Full Cohort Rebuild)**: Start from the exact exposure-independent base population; apply Arm A', Arm B, and Arm C exposure definitions + original study eligibility criteria independently. Reports each arm's eligible `N`, exposed `n`, attrition per rule, and primary estimate.
- **Analysis B (Common Intersection Auxiliary Analysis)**: Restrict to `S_common = S_A' ∩ S_B ∩ S_C` (flagged as auxiliary due to potential conditioning bias) to isolate pure exposure reclassification (`kappa`, Rx-only dropped, Admin-only added) and within-sample effect shift.

---

## 4. Independent Arm B Specification, Paired Inference & Honesty Rules

- **Arm B (Independent Clean eMAR SQL)**: Written cleanly and explicitly WITHOUT importing `configs/drug_ontology_v2.json` — standard clinician/analyst SQL filtering `hosp.emar` to standard administered statuses (`'Administered', 'Started', 'Restarted', 'Applied', 'Delayed Administered', 'Delayed Started', 'Partial Administered', 'Administered in Other Location', 'Started in Other Location', 'Administered Bolus from IV Drip'`) with explicit study-specific drug regexes, route constraints, and deduplication keys logged verbatim.
- **Arm C (`rx2mar v2.1.1`)**: Full multi-table union (`hosp.emar` + `icu.inputevents` excluding `Rewritten` + L1–L5 ontology/route/carrier guards + `<= exit_hr` cap). Unsupported drug mappings are explicitly flagged and logged, never silently coerced to unexposed.
- **Paired Inference**: Patient-level paired bootstrap (`subject_id` cluster resampling) across all three arms simultaneously, reporting point estimates, 95% CIs, and paired contrasts `B − A'`, `C − A'`, and `C − B` on absolute risk difference (`Delta RD`) and absolute log-ratio (`Delta log(HR/OR)`) scales (avoiding unstable relative-ratio division when baseline `log(HR)` approaches 0).
- **Transparency**: Because the team inspects source code to ensure verbatim translation, this design is accurately termed **pre-specified outcome-blinded exposure substitution** (not double-blind clinical randomization).
