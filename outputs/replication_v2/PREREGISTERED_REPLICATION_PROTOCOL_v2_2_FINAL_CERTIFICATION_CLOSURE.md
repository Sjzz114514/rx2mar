# Pre-Registered Replication Protocol — Addendum v2.2 (Final Certification Closure)

**Status**: Final Unified Release (`rx2mar v2.1.2` across Pillars 1–5; submitted for G-Academician Final v2.2 Certification Sign-Off)  
**Date**: 2026-12-15  
**Scope**: Closes the final two blocking defects (`P0-01` temporal scope delimitation and `P0-05` strict-arm diagnostic derivation + zero-boundary distinction), corrects the `NR3-3` source-repository description, and closes all three reporting precision notes from `outputs/replication_v2/codex_final_v2_1_signoff_audit.md`, while preserving all eleven prior protocol files (`v1.1` through `v2.1`) byte-for-byte unmodified.

---

## 1. Immutable Prior Protocol Chain (`v1.1`–`v2.1` Untouched SHA-256 Registry)

| Version | File | SHA-256 |
|---|---|---|
| `v1.1` | `PREREGISTERED_REPLICATION_PROTOCOL.md` | `1052eedbc39519df93378be31f5318f0b75d313775d34a0aec49ebbbbc031a54` |
| `v1.2` | `PREREGISTERED_REPLICATION_PROTOCOL_v1_2_AMENDMENT.md` | `3330abd9a441197f7dac5eb8170ea114b9b6f1bd5ca75b7340701706a2166997` |
| `v1.3` | `PREREGISTERED_REPLICATION_PROTOCOL_v1_3_FIDELITY_AMENDMENT.md` | `0903772588ab2323d8a4366fe047f2ff64bf36b6a51a81d90c1dc8f9a60fbb92` |
| `v1.4` | `PREREGISTERED_REPLICATION_PROTOCOL_v1_4_FIDELITY_AMENDMENT.md` | `9eb89209f603758b9cc3f490b3244fa88e1fe6ef25b55c3e6f283a536a1b9a54` |
| `v1.5` | `PREREGISTERED_REPLICATION_PROTOCOL_v1_5_FINAL_FIDELITY_AMENDMENT.md` | `560a6300a99efc698c3d0befebcbbcbb9f406101682f1f67cad3c831bb2634b5` |
| `v1.6` | `PREREGISTERED_REPLICATION_PROTOCOL_v1_6_CLOSURE_ADDENDUM.md` | `bcb90374f859c253a78e0bf4c1c651bf6e63f8cfff17ef19842c5160d6b138d1` |
| `v1.7` | `PREREGISTERED_REPLICATION_PROTOCOL_v1_7_FINAL_SIGN_OFF_ADDENDUM.md` | `c9e4a80a445899beda5d17175c889530d4d2e89d8d55bf17332e830dfaa85bde` |
| `v1.8` | `PREREGISTERED_REPLICATION_PROTOCOL_v1_8_SCORECARD_CLOSURE_ADDENDUM.md` | `fa3f5732b9eda24210c0830e2750e337ac54c88da6327e56594ff3d4623230e7` |
| `v1.9` | `PREREGISTERED_REPLICATION_PROTOCOL_v1_9_FINAL_REPORTING_CLOSURE.md` | `f385563fbbe48f36c25464b17ca3e669e96a71ea31b0bd376edaff0b99cc1c01` |
| `v2.0` | `PREREGISTERED_REPLICATION_PROTOCOL_v2_0_UNIFIED_RELEASE_ADDENDUM.md` | `7a7466f17d3fc04613073af53817debcd4a3b1a18bbfe6a8c91eecb28b1b50e1` |
| `v2.1` | `PREREGISTERED_REPLICATION_PROTOCOL_v2_1_CERTIFICATION_CLOSURE.md` | `0eddf4d78e4ed232e99268e64ad45b7c444fb39277a3a6ce8b1e1f8a0c784714` |

---

## 2. Final Closure of Remaining Blockers (`P0-01`, `P0-05`, `NR3-3`)

### 2.1 `P0-01` — Explicit Delimitation of Targeted Temporal-Safeguard Sensitivities (`NR3-2`)
Unconditional `"strict baseline-only"` wording is withdrawn in favor of exact delimitation of implemented safeguards versus retained inherited author rules (reflected in both this protocol and `scripts/v2_38_build_master_scorecard.py`):

- **MIMIC-IV `C_rx2mar_strict_baseline_ge2017` (`N = 7,360`; `OW RD = -3.578 pp`, `OW OR = 0.8366`, `negctl OR = 1.0525`; `C_strict - C = +0.1657 pp [+0.0227, +0.3099]`)**:
  - **Four implemented prospective safeguards**: (1) `t <= exit_time` (`n_t0_after_exit = 0` vs `22` in `A_author_verbatim`), (2) continuous PPI infusion exclusion restricted to `[t0 - 24h, t0]` (`0h` look-ahead vs author's `+1h`), (3) causal `as-of` prescription route lookup (`rx.starttime <= em.charttime`), and (4) completed pre-`t0` SOFA interval (`s.endtime <= b.t0`).
  - **Three retained inherited author eligibility/baseline rules (explicitly NOT claimed strictly prospective at `t0`)**: (a) retrospective discharge-note `"Medications on Admission:"` home-medication exclusion (`1,087` additional stays would become eligible if discharge-note evidence recorded after `t0` were omitted while keeping ED `medrecon`), (b) current-admission principal GI-bleeding ICD exclusion (`seq_num = 1`), and (c) event-time laboratory baseline (`charttime <= t0`, under which `692` stays have selected creatinine `storetime > t0`).
- **NWICU `NW_C_rx2mar_strict_prior_dx` (`N = 8,691`; `ICU OW RD = -0.004 pp`, `OR = 0.9992`; `Hosp OW RD = -0.731 pp`, `OR = 0.9031`; paired Union `C_strict - A`: `ICU = -0.1392 pp [-0.4963, +0.2328]`, `Hosp = -0.0428 pp [-0.4939, +0.4210]`)**:
  - **Implemented safeguard**: restricts baseline comorbidity (`dementia`, `alcohol`, `liver`) and psychiatric exclusions strictly to prior admissions (`admittime < idx_adm`), eliminating current-admission comorbidity/psych diagnosis usage (`n_curr_adm_dx_used = 0` vs `489` in `NW_A` / `490` in `NW_C`).
  - **Retained inherited author rule (explicitly delimited)**: current-admission principal GI-bleeding ICD exclusion (`seq_num = 1`, excluding `89` stays) remains active; accordingly, `n_curr_adm_dx_used` tracks specifically the comorbidity/psychiatric diagnosis pathway rather than overall current-admission diagnosis eligibility.

### 2.2 `P0-05` — Scorecard Builder Dynamic Derivation & Zero-Boundary Distinction (`v2_38`, `test_scorecard_mutation.py`)
All three newly demonstrated `v2.1` counterexamples are repaired and locked with automated regression tests:
1. **Strict-arm `n_t0_after_exit` derived dynamically**: `scripts/v2_38_build_master_scorecard.py` reads `int(nr3_2_m4_cstr['n_t0_after_exit'])` directly from `NR3_2_PMC13825851_mimic4_downstream_results.csv` rather than hardcoding `0`.
2. **Strict-arm `n_curr_adm_dx_used` derived dynamically**: `scripts/v2_38_build_master_scorecard.py` reads `int(nr3_2_nw_cstr['n_curr_adm_dx_used'])` directly from `NR3_2_PMC13825851_nwicu_downstream_results.csv` rather than hardcoding `0`.
3. **Zero-boundary vs sign-reversal distinction**: replaced binary `_same_sign` with 3-state `_dir_relation` (`"same"`, `"opposite"`, `"zero_boundary"`, `"unknown"`), so an arm moving from `+0.135` to exact `0.000` reports `"reaching exact zero without reversing sign"` instead of falsely claiming a `"sign reversal"`.
4. **Regression coverage**: added `test_v22_strict_diag_counts_and_zero_boundary_distinction` covering all three mutations; full automated test suite now passes **`28/28`**.

### 2.3 Corrected `NR3-3` (`PMC12377302`) Repository & Scope Description
Superseding the inaccurate intermediate-assembly statement in `v2.1` Section 3 (line 70):
- The frozen 4-file `NR3-3` repository (`gretchensacha/timing-of-vasopressin-initiation`: `MIMIC-IV Database.R`, `eICU Databases.R`, `Vasopressin_Timing_Shiny_App/server.R`, `Vasopressin_Timing_Shiny_App/ui.R`; manifest digest verified) **DOES** contain both the intermediate dataset-assembly code (`include_exclude_sepsis3nomapbosch` at `MIMIC-IV Database.R:670` / `eICU Databases.R:1417`, fluid bolus `893–901` / `1703–1710`, fluid balance `934–937` / `1561–1566`, `akimva` `1092–1094` / `1969`, final CSV exports at `1210` and `2095`) **and** the downstream `rms::lrm()` cubic-spline models (`server.R:99–104, 265–270, 432–437`), although the pre-computed `MIMIC-IV_finaldf.csv` and `eICU_finaldf.csv` outputs themselves are not redistributed.
- Retaining `NR3-3` as a verbatim R-semantics and historical eMAR era forensic audit (rather than executing full multi-database R/MIMIC-IV + eICU downstream spline modeling) is therefore documented transparently as an **explicitly bounded analytical scope decision**, clearly separating available public code from executed downstream replication.

---

## 3. Closure of Remaining Reporting Precision Notes

1. **Formulary Atlas Schema**: `outputs/tables_v2/table_p2_adjudicated_formulary_atlas.csv` intentionally omits a `precision_tier` string column (its `708` canonical tokens and denominators align 1-to-1 with zero obsolete labels); the standardized `Tier3_lt385_min_den_descriptive` (`438` rows) label resides in `formulary_5layer_all_drugs.csv`, `table_s_formulary_all708_bilingual_adjudication.csv`, and `configs/formulary_atc_dualtrack_v21.json` (`n_drugs_tier3_lt385_min_den = 438`).
2. **Half-Open Formulary Exposure Window**: Both `v2_20` and `v2_40` evaluate the half-open landmark window `[-6h, +24h)` (`>= admittime - INTERVAL '6 hours' AND < admittime + INTERVAL '24 hours'`).
3. **Analytical Creatinine Tie-Group Count & Unpersisted Wall-Clock Timings**: Within the actual 24-hour baseline windows of the `21,250` analytical `(stay_id, t0)` union in `v2_39`, `18` conflicting creatinine stay/timestamp groups are deterministically resolved by `ORDER BY b.stay_id, b.t0, l.charttime DESC, l.labevent_id DESC` (the earlier `137` figure came from a broader v2.0 candidate-stay audit query). Historical unpersisted console wall-clock durations (e.g., `772.3s`) are treated as informal run notes rather than certified persisted artifacts.
