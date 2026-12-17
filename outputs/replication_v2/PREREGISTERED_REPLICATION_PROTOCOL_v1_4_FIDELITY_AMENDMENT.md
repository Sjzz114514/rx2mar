# Protocol Amendment v1.4 (Bounded Post-Execution Fidelity Corrections, Retractions & Zero-Hardcode Scorecard Redesign)

**Amends / Preserves Untouched**:
- `PREREGISTERED_REPLICATION_PROTOCOL.md` (v1.1; SHA-256: `1052eedbc39519df93378be31f5318f0b75d313775d34a0aec49ebbbbc031a54`)
- `PREREGISTERED_REPLICATION_PROTOCOL_v1_2_AMENDMENT.md` (v1.2; SHA-256: `3330abd9a441197f7dac5eb8170ea114b9b6f1bd5ca75b7340701706a2166997`)
- `PREREGISTERED_REPLICATION_PROTOCOL_v1_3_FIDELITY_AMENDMENT.md` (v1.3; SHA-256: `0903772588ab2323d8a4366fe047f2ff64bf36b6a51a81d90c1dc8f9a60fbb92`)

**Trigger**: Independent read-only sign-off audit by G-Academician (`outputs/replication_v2/codex_final_v1_3_signoff_audit.md`, 2026-12-14), which identified 7 concrete P0 fidelity/semantics/packaging defects (`P0-A` through `P0-G`) plus hardcoded constants and overclaimed narrative labels in the v1.3 scorecard builder (`scripts/v2_38_build_master_scorecard.py`).

**Epistemic & Provenance Disclosure**:
1. All repairs in this amendment are **post-execution fidelity corrections** triggered by independent audit of v1.3 outputs and are NOT represented as prospectively frozen pre-analysis specifications.
2. Study count is intentionally **not expanded** beyond the frozen 10-study Pillar 5 matrix (`R4`, `R5`, `R2`, `R7`, `R6`, `R9`, `R10`, `NR3-1`, `NR3-2`, `NR3-3`); standardized ASCII identifiers (`NR3-1`, `NR3-2`, `NR3-3`) replace Unicode circle numerals across v1.4 scorecards to prevent character-encoding artifacts.
3. All saved Pillar 2 and Pillar 3 descriptive tables (`outputs/tables_v2/`) predate the `rx2mar v2.1.2` ontology hardening, and all 719 rows of the bilingual formulary table remain in `Pending_User_Signoff` status until clinician sign-off and v2.1.2 regeneration; they are NOT described as finalized v2.1.2 human-adjudicated outputs.
4. Immutable local repository tree hashes (`immutable_repo_provenance_manifest_v1_3.csv`) certify exact local unpacked file integrity across all 10 studies (`227` files), while upstream GitHub commit archive equivalence is anchored via recorded 40-character commit SHAs without a separate per-file upstream archive manifest (`R10` and `NR3-2` each retain two local directories under a single manifest entry).

---

## 1. Explicit Retractions & Denominator Corrections from v1.3

1. **`NR3-3` (`PMC12377302`) `albuminemar` Blacklist Leakage Retracted (16.94% -> 0.16%)**:
   - In v1.3, SQL treated `e.event_txt IS NULL` as passing the author's R negative filter (`filter(event_txt != 'Not Given', ...)`). In R `dplyr::filter`, `!=` evaluates to `NA` on `NULL` and drops `NA` rows automatically (`hydrocort` and `albuminemar`), whereas only `qadabx` explicitly coerces `NA -> "Administered"` prior to filtering.
   - Restoring exact R `NA`-drop semantics reduces `albuminemar` non-given row leakage from the erroneous `16.94% (2,360/13,930)` to **`0.16% (18/11,588)`** (`17` `Administered in Other Location`, `1` `Delayed`). Only `qadabx` retains `NULL -> Administered` coercion leakage (`0.37%`, `551/149,427` rows, including `389` `NULL` rows).
   - Marginal eMAR counts (`326`, `1,910`) previously shown over reference denominators (`680`, `3,882`) are replaced by exact reference-and-eMAR intersections (`304/680` and `1,905/3,882`).
2. **`R9` (`PMC13445343`) Diuretic Efficiency Unit Correction (`mL/40mg` -> `mL/mg`)**:
   - The author's BAN-ADHF code computes `urine_output_ml / total_furosemide_equiv_mg` (`mL/mg`), NOT `mL per 40 mg` (which differs by a factor of 40×). All v1.4 outputs and scorecards use exact `mL/mg` column names (`median_de24_ml_per_mg`, `median_de72_ml_per_mg`, `de_unit = "mL/mg"`).
3. **`R10` (`PMC13547183`) Cohort Expansion Denominator Correction (`+16.85%` -> `+15.17%` Net Expansion)**:
   - Previous v1.3 prose conflated `n_C_not_in_A / n_C` (C-only share of C) with `(n_C - n_A) / n_A` (net cohort expansion of C over A). Both quantities are now exported in separate machine-readable columns (`net_cohort_expansion_C_over_A_pct` vs `pct_C_only_share_of_C`).
4. **Removal of Overclaimed Labels Across All Scorecards**:
   - Removed `"exact"` / `"exact three-decimal"` where numerical deviations exist (`R6` 78 vs 80, `R7` 0.1165 vs 0.116 / 0.4940 vs 0.490, `R9` −0.5241 vs −0.518).
   - Replaced `"SMOKING-GUN"`, `"TRUE NEGATIVE CONTROL"`, `"ground truth"`, `"massive"`, `"collapse"`, `"invariant"`, and `"statistically airtight"` with calibrated empirical classifications.

---

## 2. Closure of All Seven Audit Blockers (`P0-A` through `P0-G`)

- **`P0-A` (`R4` `PMC11790099`, `scripts/v2_28_replicate_R4_causal_albumin.py`)**:
  - Enforced strict **`s.endtime <= c.inclusion_start`** on `mimiciv_derived.sofa` (eliminating post-inclusion SOFA interval leakage) and removed `+ INTERVAL '1 HOUR'` on `first_day_weight` (`w.starttime <= c.inclusion_start`).
  - Added `High_eMAR_NoDischargeCharlson_Sens` (28 strictly pre-inclusion covariates, dropping discharge-coded `charlson_comorbidity_index`) alongside primary `High_eMAR_Strict_ge2017`, `Cross_Boundary_Standalone`, and `High_eMAR_True24hSurv_Sens`.
- **`P0-B` (`rx2mar v2.1.2` Package & Ontology Hardening)**:
  - Synchronized package release version to **`2.1.2`** in both `pyproject.toml` and `src/rx2mar/__init__.py`.
  - Constrained `10 units/mL` flush rule (`HEPARIN_10U_FLUSH_RE`) strictly to heparin/lock/flush/catheter/line/port/syringe contexts so therapeutic `Oxytocin 10 Units/mL Vial` (`29` given-status MIMIC-IV rows) remains `"therapeutic"`.
  - Expanded `BLINDED_STUDY_DRUG_RE` to capture `INV ` space-separated prefixes (`INV Enoxaparin`, `INV apixaban`), `placebo\w*` typos (`placeboi`), and `study drig` / `study-drug` / `Study Vaccine` variants.
  - Added `EMPTY_SYRINGE_RE` prior to the U-500 exception (`Insulin U-500 empty syringe` -> `"flush_circuit"`).
  - Added `NON_IV_NEGATION_RE` (`non-IV` -> `"unresolved_ambiguous"`) and multi-family route conflict detection (`PO|IV` -> `"unresolved_ambiguous"`, while keeping `PO/NG` -> `"enteral"`).
  - Updated `scripts/v2_20_full_formulary_5layer_audit.py` to preserve event-level `(drug_raw, route, admin_type, prod_desc)` clinical role classification.
  - Verified with `21/21` passing pytest checks (`tests/test_core.py`) and live scan across all `22,664` distinct MIMIC-IV medication/product strings (`0` false positives on therapeutic oxytocin or U-500 syringes).
- **`P0-C` (`R9` `PMC13445343`, `scripts/v2_36_replicate_R9_ban_adhf_diuretics.py`)**:
  - Fixed units to `mL/mg`; required same active ingredient `(stay_id, is_bumex)` for `±15 min` ICU-eMAR deduplication; prevented `Arm_D` from borrowing `Arm_A` doses (`NaN` for dose/DE metrics); persisted `Stage1_Full_v31` to CSV; added strict 3-arm common calculable-endpoint paired subject-cluster bootstraps (`Strict_Common_CalcDE24` and `Strict_Common_CalcDE72`, `B=1,000`, `1,000/1,000` valid draws).
- **`P0-D` (`NR3-3` `PMC12377302`, `scripts/v2_34_audit_NR3_other2.py`)**:
  - Restored R `dplyr::filter` `NULL`-drop semantics on `hydrocort` and `albuminemar`; exported exact reference-and-eMAR intersection columns (`hc_rx_and_emar_n`, `abx_ref_and_emar_n`).
- **`P0-E` (`NR3-2` `PMC13825851`, `scripts/v2_34_audit_NR3_other2.py`)**:
  - Enforced competing hospital-exit (`t <= exit_time`) and ICU-exit (`t <= outtime`) censoring on 7-day incident antipsychotic endpoints; exported aggregate MIMIC-IV retained transition-era (2011–2016) exposure disagreement (`20.03%`, `1,475/7,365`) alongside the `1,767` excluded `>=2017` stays.
- **`P0-F` (`R6` `PMC13783654`, `scripts/v2_35_replicate_R6_hf_albumin.py`)**:
  - Restored the published `<3.0 g/dL` albumin eligibility threshold as the **PRIMARY** Stage-1 and Stage-2 population (`Stage1_Full_v31_Alb_lt30`, `High_eMAR_Strict_ge2017_Alb_lt30`, `Cross_Boundary_Standalone_Alb_lt30`), retaining `<3.5 g/dL` strictly as a broad sensitivity (`Alb_lt35_Broad`).
  - Explicitly classified `R6` as a **Source-Informed 6h-Landmark Sensitivity Analysis**, disclosing that future treatment assignment within the 6–48h grace window differs from the published clone-censor-weight IPCW estimand and carries grace-period immortal-time structure.
- **`P0-G` (`R10` `PMC13547183`, `scripts/v2_37_replicate_R10_cef_ppi_qtc.py`)**:
  - Restored the frozen 10-action `ARM_B_EMAR_GIVEN` whitelist (removing `Confirmed` and `Infusion Reconciliation`, restoring `Delayed Started` and `Started in Other Location`).
  - Excluded `esomeprazole`, `rabeprazole`, and `dexlansoprazole` prior to matching `(?<!es)omeprazole` consistently across arms.
  - Exported both `Analysis_A_All_BaseECG` and `Analysis_A_BaseAndFuECG` across all Stage-1 and Stage-2 populations; separated net expansion from C-only share; added `Strict_Common_BaseECG` and `Union_BaseAndFuECG` paired subject-cluster bootstraps (`B=1,000`) alongside `Union_All_BaseECG`.
  - Explicitly adjudicated the Stage-1 `Base+FuECG` sample-size deviation (`4,134` vs published `5,594`, `−26.1%`, exceeding the v1.1 `>25%` screening flag) as consistent with the redacted public ICD/QT covariate templates and retained `R10` under the `Source-Informed DDI Reanalysis` tier.
- **Additional P0/P1 Closures (`R7`, `R5`, Negative-Control Ledger)**:
  - `R7` (`scripts/v2_32_replicate_R7_scz_dualdb.py`): Added full `Stage2_StrictInpatient_*` (`N=235` strict non-observation inpatient visits) CF evaluation rows AND `B=1,000` paired subject-cluster bootstrap contrasts (`StrictInpatient_AuthorMAP3_A_on_C_minus_A_internal`, `StrictInpatient_StdMAP3_A_on_C_minus_A_internal`).
  - `R5` (`scripts/v2_29_replicate_R5_sepsis_P2Y12.py`): Fixed `optimal_psm_1to1` greedy fallback to enforce strict `best_d <= cal`; persisted `Stage1_v22_approx_hi_le2019` and `Stage1_Full_v31` rows directly into `R5_PMC11167871_analysisA_full_rebuild.csv`; restarted `Sensitivity_24h_Landmark` survival follow-up strictly from `icu_intime + 24h`; reported symmetric cohort churn (`(n_A + n_C - 2*n_common) / n_union`) rather than A-side attrition alone.
  - `outputs/replication_v2/negative_control_hidden_code_ledger.csv`: Manually audited and closed all 4 previously unresolved records (`PMC13812377` via Frontiers Figshare API article `35001268` `.docx` inspection, `PMC13661955`, `PMC13581532`, `PMC12065532` -> **`0` unresolved records remaining**). Documented explicitly that the `174`-record live PMC query reflects rolling PMC indexing and a broader phrase-screen than the earlier `147`-record snapshot in `search_manifest_v1_2.json`, and that the screen provides an auditable non-host code check rather than a universal proof of zero missed repositories.

---

## 3. Honest Per-Study `rx2mar` Layer Execution Provenance

Rather than claiming uniform end-to-end execution of all 5 `rx2mar` layers across all 10 studies, every Pillar 5 Arm C implementation is classified as **`rx2mar-informed study-specific reconciliation`** with exact production module invocation recorded below:

| Study ID | Independent Arm B Logic | Production `rx2mar v2.1.2` Components Invoked in Arm C | Study-Specific Qualification |
|---|---|---|---|
| `R4` | Independent SQL whitelist | `DrugOntologyV2`, `classify_clinical_role`, `resolve_route_category` | Single-route IV rescue accepts `unresolved_orphan` albumin records |
| `R5` | Independent SQL whitelist | `DrugOntologyV2`, `classify_clinical_role` | Medication-level L1 guard; oral antiplatelet route handled via study SQL |
| `R2` | Independent SQL whitelist | `DrugOntologyV2`, `classify_clinical_role` | Custom IV-antibiotic pharmacy/route inference aligned to author vocabulary |
| `R7` | Independent SQL whitelist (MIMIC) | `DrugOntologyV2`, `classify_clinical_role` | Custom 22-antipsychotic mapping & cross-visit sequence builder |
| `R6` | Independent SQL whitelist | `DrugOntologyV2`, `classify_clinical_role`, `resolve_route_category` | Single-route IV rescue accepts `unresolved_orphan` albumin records |
| `R9` | Separate mask on shared extraction | `DrugOntologyV2`, `classify_clinical_role`, `resolve_route_category` | Shared IV loop-diuretic dose conversion + same-ingredient `±15m` dedup |
| `R10` | Separate mask on shared extraction (frozen 10-action whitelist) | `DrugOntologyV2`, `classify_clinical_role` | 24h/12h discrete-dose overlap windows for ceftriaxone + PPIs |
| `NR3-1` | Author P4 comparison | `DrugOntologyV2`, `classify_clinical_role`, `resolve_route_category` | Forensic audit of historical era coverage, study-drug rows & dose conversions |
| `NR3-2` | Status-based comparison (`Applied` vs `Confirmed`) | Custom NWICU/MIMIC forensic SQL informed by `rx2mar` status ontology | Direct audit of published `Confirmed` inclusion & era filter; no full downstream C rebuild |
| `NR3-3` | R blacklist vs positive whitelist comparison | `DrugOntologyV2`, `classify_clinical_role` (diagnostics) | Exact R-semantics blacklist & era audit; no full downstream C rebuild |

---

## 4. Zero-Hardcode Master Scorecard Architecture (`scripts/v2_38_build_master_scorecard.py`)

In v1.4, `scripts/v2_38_build_master_scorecard.py` is redesigned so that **zero reproduced numerical values are hardcoded** in Python source strings. Every numerical entry in `stage1_baseline_reproduction_gates.csv` and `pillar5_10study_master_drift_scorecard.csv` is read directly from persisted study CSVs and carries machine-readable provenance fields: `source_csv`, `row_key`, `population`, `analysis_scope`, `eligible_n`, `endpoint_observable_n`, `metric_unit`, `bootstrap_type`, `n_boot_valid`, `published_comparator`, `reproduced_value`, `deviation_vs_published`, and `reproduction_tier`.
