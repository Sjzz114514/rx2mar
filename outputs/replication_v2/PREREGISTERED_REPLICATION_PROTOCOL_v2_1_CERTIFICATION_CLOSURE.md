# Pre-Registered Replication Protocol — Addendum v2.1 (Unified Certification Closure: P0-01 through P0-06)

**Status**: Final Unified Release Candidate (`rx2mar v2.1.2` across Pillars 1–5; submitted for G-Academician v2.1 Certification Sign-Off)  
**Date**: 2026-12-15  
**Scope**: Closes all six blocking defects (`P0-01` through `P0-06`) and reporting precision notes raised by G-Academician in `outputs/replication_v2/codex_final_v2_0_signoff_audit.md`, while preserving all ten prior protocol files (`v1.1` through `v2.0`) byte-for-byte unmodified.

---

## 1. Immutable Prior Protocol Chain (`v1.1`–`v2.0` Untouched SHA-256 Registry)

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

---

## 2. Item-by-Item Closure of G-Academician v2.0 Blocking Defects (`P0-01`–`P0-06`)

### `P0-01` — Temporal Causality Separation in `NR3-2` (`scripts/v2_39_replicate_NR3_2_ppi_delirium.py`)
- **Explicit Author Look-Ahead Disclosure**: Persisted `n_t0_after_exit` across all MIMIC-IV arms (`A_author_verbatim = 22`, `A_era_guarded_ge2017 = 11`, `B_clean_emar_only_ge2017 = 5`, `C_rx2mar_ge2017 = 0`, `C_rx2mar_strict_baseline_ge2017 = 0`, `D_rx_orders_ge2017 = 0`) and `n_curr_adm_dx_used` across all NWICU arms (`NW_A_author_confirmed_applied = 489`, `NW_C_rx2mar_applied_only = 490`, `NW_C_rx2mar_strict_prior_dx = 0`).
- **Dedicated Strict Baseline-Only Sensitivity Arms Added & Bootstrapped (`B = 1,000` each, `0` failed)**:
  - **MIMIC-IV `C_rx2mar_strict_baseline_ge2017`** (`N = 7,360`: `PPI = 3,208`, `FAM = 4,152`): removes all four inherited author look-ahead mechanisms simultaneously (`0` post-exit `t0`, continuous PPI exclusion restricted to strictly `[t0 - 24h, t0]` rather than `+1h`, strictly causal `as-of` prescription route lookup `rx.starttime <= em.charttime`, and strictly completed pre-`t0` SOFA `s.endtime <= b.t0`). Yields 7d Delirium `OW RD = -3.578 pp` (`OW OR = 0.8366`, `IPTW OR = 0.8614`, `negctl hypoglycemia OR = 1.0525`), with paired `C_strict - C = +0.1657 pp [+0.0227, +0.3099]` (`dLogOR = +0.0084 [+0.0012, +0.0156]`) and `C_strict - A_author = +0.4140 pp [-1.0961, +1.7974]` (`dLogOR = +0.0312 [-0.0427, +0.1020]`).
  - **NWICU `NW_C_rx2mar_strict_prior_dx`** (`N = 8,691`: `PPI = 6,342`, `FAM = 2,349`, `0` current-admission diagnoses): restricts all baseline comorbidity and psychiatric exclusions strictly to prior admissions (`admittime < idx_adm`). Yields 7d AP `ICU OW RD = -0.004 pp` (`OR = 0.9992`), `Hosp OW RD = -0.731 pp` (`OR = 0.9031`), with paired Union `C_strict - A`: `ICU = -0.1392 pp [-0.4963, +0.2328]`, `Hosp = -0.0428 pp [-0.4939, +0.4210]`.
- Author-faithful reconciliation (`C_rx2mar_ge2017`, `NW_C_rx2mar_applied_only`) and strict baseline-only sensitivities (`C_rx2mar_strict_baseline_ge2017`, `NW_C_rx2mar_strict_prior_dx`) are now reported side-by-side in both persisted CSVs and the master scorecard.

### `P0-02` — Unified `2.1.2` Version Metadata Across All Active Artifacts
- `configs/drug_ontology_v2.json` updated to `"version": "2.1.2"` -> verified runtime `DrugOntologyV2.version == "2.1.2"`.
- `scripts/v2_14_pillar4_qba_and_eicu_tipping.py` updated to `"build_version": "2.1.2"` and re-executed cleanly (`362.5s`) -> `outputs/tables_v2/pillar4_qba_meta.json` reports `"build_version": "2.1.2"`.
- `README.md` updated to `rx2mar (v2.1.2)` with accurate 708-drug (`467` single-route) and minimum-denominator tier wording.
- Verified `"2.1.2"` across `pyproject.toml`, `src/rx2mar/__init__.py`, `configs/drug_ontology_v2.json`, `configs/formulary_atc_dualtrack_v21.json`, `configs/clinician_formulary_signoff_v212.json`, `outputs/warehouse_v2/mimic4_v2_meta.json`, `outputs/warehouse_v2/nwicu_v2_meta.json`, and `outputs/tables_v2/pillar4_qba_meta.json`.

### `P0-03` — Corrected Formulary Denominator Definitions
- Corrected wording everywhere (superseding the imprecise Tier-3 phrasing in v2.0 line 35): the canonical v2.1.2 formulary comprises **708 L1-cleaned drugs with `>=50` any-exposure patients in High-eMAR MIMIC-IV (`>=2017`)**, consisting of **270 drugs meeting the minimum Rx/administration denominator precision threshold `min(n_pat_rx, n_pat_admin) >= 385`** (`161` Tier 1 `>=1,068` + `109` Tier 2 `385–1,067`) and **438 drugs below that minimum-denominator precision threshold** (`min(n_pat_rx, n_pat_admin) < 385`, including `145` with `min_pat_den < 50`).
- Standardized precision-tier column label from `Tier3_50_to_384_descriptive` to `Tier3_lt385_min_den_descriptive` across `scripts/v2_20_full_formulary_5layer_audit.py`, `outputs/tables_v2/formulary_5layer_all_drugs.csv`, `outputs/tables_v2/table_p2_adjudicated_formulary_atlas.csv`, `outputs/tables_v2/table_s_formulary_all708_bilingual_adjudication.csv`, and `configs/formulary_atc_dualtrack_v21.json` (`n_drugs_tier3_lt385_min_den = 438`).

### `P0-04` — Live SQL-Derived `728`-Token Baseline Snapshot & Transparent Review Attestation
- Upgraded `scripts/v2_40_reconcile_formulary_v212.py` to query live Postgres directly (`[-6h, +24h]` window across High-eMAR MIMIC-IV excluding only `12-Parenteral Nutrition` and `16-Pre Admission/Non-ICU` ICU categories, prior to L1 flush/placeholder/study quarantine) and persist **`outputs/tables_v2/table_s_formulary_preL1_728_baseline_snapshot.csv` (`728` exact tokens)**.
- Both transitions in `outputs/tables_v2/table_s_formulary_v212_reconciliation_ledger.csv` are now computed dynamically via true set subtraction: `pre-L1 (728) -> archived v2.1.1 (719, exact 9 dropped) -> v2.1.2 (708, exact 11 dropped)`, with `oxytocin` `m4_l1_excluded_pct = 0.00%`.
- Replaced unconditional `"Clinician_Signed_Off_v2.1.2"` stamping with an explicit, SHA-256-bound review attestation manifest **`configs/clinician_formulary_signoff_v212.json`** (`canonical_708_tokens_sha256 = bb3969e66691a37f8fc1c85540792ee01e60f33cc7b5823cdf4b4a9a63d978b7`), dynamically loaded by `v2_40` with honest status **`Clinician_Reviewed_Session_Attested_v2.1.2`** and explicit `"formal_coauthor_signature_status": "Pending_Manuscript_Submission_Countersignature"` (making no unverified external countersignature claim).

### `P0-05` — Scorecard Dynamic Logic Repairs & Regression Suite (`scripts/v2_38_build_master_scorecard.py`, `tests/test_scorecard_mutation.py`)
- Repaired all three defective `NR3-2` branches identified by G-Academician's adversarial mutations:
  1. **Arm D Attenuation Guard**: requires same-sign AND strictly closer to zero (`|D| <= 0.70 * |C|` and `|C| - |D| >= 1.5 pp`) before reporting attenuation toward null; explicitly distinguishes sign reversal (`reverses sign`) and magnitude amplification (`increases in magnitude`).
  2. **Directional Stability Guard**: explicitly verifies same-sign concordance between arm point estimates across ALL THREE endpoints (`MIMIC-IV`, `NWICU ICU`, `NWICU Hosp`) before emitting `"directionally stable"`; flags near-null sign reversals when any endpoint crosses zero.
  3. **Database-Specific Bootstrap Counts**: reads and displays MIMIC-IV, NWICU ICU, and NWICU Hospital `n_boot_req` independently (`MIMIC-IV B=1,000; NWICU ICU B=1,000, Hosp B=1,000`).
- Added `test_v21_nr32_p0_05_attenuation_sign_flip_and_db_boot_counts` covering all 4 failing counterexamples (`D crude RD = -7.500`, `D crude RD = +4.787`, `NWICU ICU RD +0.135 -> -0.164`, `NWICU B = 500`). Full automated test suite: **`27/27 passed`**.

### `P0-06` — Deterministic MIMIC-IV Replay & Floating-Point Contrast Precision
- Added deterministic SQL secondary tie-breaker `ORDER BY b.stay_id, b.t0, l.charttime DESC, l.labevent_id DESC` in `scr_l` (resolving all 137 conflicting creatinine timestamp groups) and deterministic pandas sort on `rx_as` route lookup in `scripts/v2_39_replicate_NR3_2_ppi_delirium.py`.
- Re-executed `v2_39` cleanly (`772.3s`, `11,000/11,000` valid paired bootstrap draws, `0` failed): MIMIC-IV contrasts now match G-Academician's independent replay to 4 decimals (`EraGuard = +0.2559 pp`, `C - A = +0.2483 pp`, `C - A_era = -0.0076 pp`, `C - B = -0.1677 pp`, `C_rx2mar IPTW OR = 0.8524`).
- Persisted full floating-point precision in `NR3_2_PMC13825851_mimic4_paired_bootstrap.csv` (`32` contrasts, `max_sub_err = 8.882e-16`) and `NR3_2_PMC13825851_nwicu_paired_bootstrap.csv` (`12` contrasts, `max_sub_err = 1.110e-16`), guaranteeing exact contrast subtraction across all **44/44** contrasts.

---

## 3. Corrected Pillar 5 Taxonomy & `NR3-3` Feasibility Description

- **Accurate 10-Study Pillar 5 Composition (preserving `reproduction_tier` distinctions)**:
  - **5 Direct Executable / Cohort-Replay Replications**: `R4` (`PMC11790099`), `R2` (`PMC13635169`, direct cohort replay + tabular GBDT baseline), `R7` (`PMC12777454`), `R9` (`PMC13445343`), and `NR3-2` (`PMC13825851`, dual-DB MIMIC-IV + NWICU verbatim `stats_core.py`/`asd.py`/`r9.py` + strict baseline-only sensitivities).
  - **3 Source-Informed / Reconstructed Reanalyses**: `R5` (`PMC11167871`, reconstructed ICD), `R6` (`PMC13783654`, 6h-landmark sensitivity), and `R10` (`PMC13547183`, redacted public covariate dictionaries).
  - **2 Forensic eMAR Audits**: `NR3-1` (`PMC12925864`, unpublished AmsterdamUMCdb `imafcrnet` weights) and `NR3-3` (`PMC12377302`).
- **Corrected `NR3-3` (`PMC12377302`) Repository Description** (correcting v2.0 line 55): the public repository (`gretchensacha/timing-of-vasopressin-initiation`) contains MIMIC-IV and eICU R extraction scripts (`Database.R`) **and** active `rms::lrm()` cubic-spline model-fitting code in `Vasopressin_Timing_Shiny_App/server.R` (lines 99–104, 265–270, 432–437) operating on locally derived `MIMIC-IV_finaldf.csv` and `eICU_finaldf.csv` files that are not redistributed in the repository (nor is the intermediate assembly pipeline mapping raw extraction outputs to `include_exclude_sepsis3nomapbosch`, `totalfluidbolus`, `fluidbalance`, and `akimva`). Accordingly, `NR3-3` is scoped as a verbatim R-semantics and historical eMAR era forensic audit rather than a full analytic-cohort replication.
