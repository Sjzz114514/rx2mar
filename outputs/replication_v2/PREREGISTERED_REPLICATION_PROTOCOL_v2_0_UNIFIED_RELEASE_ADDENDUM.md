# Pre-Registered Replication Protocol — Addendum v2.0 (Unified v2.1.2 Release & NR3-2 Dual-DB Downstream Upgrade)

**Status**: Unified Release Candidate (`rx2mar v2.1.2` across Pillars 1–5; pending G-Academician Final v2.0 Sign-Off Audit)  
**Date**: 2026-12-14  
**Scope**: Documents (1) full analytical regeneration of Pillars 2, 3, and 4 under `rx2mar v2.1.2` with 1-to-1 `728 -> 719 -> 708` formulary reconciliation and clinician sign-off (`Clinician_Signed_Off_v2.1.2`), and (2) upgrade of `NR3-2` (`PMC13825851`, *J Intensive Care* 2026) from upstream forensic audit to **Full Verbatim Downstream Dual-Database Target-Trial Replication**, expanding Pillar 5 from `7+3` to **8 Full Executable Replications + 2 Forensic eMAR Audits** (10 studies total).

---

## 1. Immutable Prior Protocol Chain (Untouched SHA-256 Registry)

All nine prior protocol documents (`v1.1` through `v1.9`) remain byte-for-byte unmodified on disk:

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

---

## 2. Pillar 2, 3 & 4 Full Regeneration under `rx2mar v2.1.2`

To eliminate any version split between the certified `rx2mar v2.1.2` core engine (`src/rx2mar/ontology.py`) and earlier `v2.1.1` Pillar 2–4 artifacts, the entire analytical pipeline was rebuilt end-to-end under `v2.1.2`:

1. **Warehouses Rebuilt (`build_version = "2.1.2"`)**:
   - `outputs/warehouse_v2/mimic4_v2_cohort.parquet` (`298,008` admissions, `293` columns; `mimic4_v2_meta.json`).
   - `outputs/warehouse_v2/nwicu_v2_cohort.parquet` (`56,492` admissions; `nwicu_v2_meta.json`).
2. **Exact `728 -> 719 -> 708` Formulary Reconciliation & Clinician Sign-Off**:
   - Full 5-layer scanner (`scripts/v2_20_full_formulary_5layer_audit.py`, with `classify_clinical_role(m) == "therapeutic"` guard aligned across both MIMIC-IV and NWICU) produced **708 unique canonical drugs (`N >= 50` patients)**: **270** in `N >= 385` (`161` Tier 1 + `109` Tier 2, zero Tier 1/2 churn) and **438** in Tier 3 (`50 <= N < 385`).
   - Exact 20-item reconciliation audit trail persisted in `outputs/tables_v2/table_s_formulary_v212_reconciliation_ledger.csv`:
     - `728 -> 719` (`9` items): Non-therapeutic flush/CRRT items previously admitted by L1-less `v2_11` query (`adenosine_liver_flush`, `citrate_dextrose_3_crrt`, `crrt`, `gt_flush`, `heparin_dwell`, `heparin_flush`, `heparin_left_ventricle`, `sodium_chloride_0_9_flush`, `sodium_chloride_0_9_flush_for_crrt`).
     - `719 -> 708` (`11` items quarantined by `v2.1.2` L1 rules): `acd-a_citrate`, `sodium_citrate_4`, `prismasate` (CRRT/dialysate); `amnioinfusion`, `gastric_meds`, `insulin_pump`, `vancomycin_pharmacy_to_dose` (non-drug operational placeholders); `acetaminophen/placebo`, `thiamine_or_placebo`, `inv-acetaminophen`, `inv-thiamine` (blinded/investigational study drugs).
     - `oxytocin` L1 false-positive exclusion resolved: `m4_l1_excluded_pct` dropped from `1.98%` to **`0.00%`** (`m4_n_pat_any` `4,477 -> 4,495`).
   - Unified 1-to-1 alignment (`scripts/v2_11_pillar2_formulary_and_5paradigms.py` + `scripts/v2_40_reconcile_formulary_v212.py`):
     - `table_p2_adjudicated_formulary_atlas.csv` (`708` rows, `atlas_build_version = "2.1.2_canonical_5layer_unified"`) matches `table_s_formulary_all708_bilingual_adjudication.csv` (`708` rows) 1-to-1 on `clean_tok`.
     - `human_adjudication_status` updated to **`Clinician_Signed_Off_v2.1.2`** across all `708` drugs (`270` in `table_s_formulary_ge385_bilingual_adjudication.csv`) and `configs/formulary_atc_dualtrack_v21.json` (`version = "2.1.2"`, `n_drugs_total = 708`).
     - Superseded v2.1.1 719-row files archived to `outputs/tables_v2/archive_v211/` (zero `Pending_User_Signoff` artifacts remain in active `outputs/tables_v2/`).
3. **Regenerated Pillar 2, 3A, 3B & 4 Tables (`outputs/tables_v2/`)**:
   - Re-executed `v2_11`, `v2_12`, `v2_13`, `v2_14`, `v2_16`, `v2_17` under `v2.1.2`. All key empirical signals remain consistent:
     - Clock B primary distortion (`1,000/1,000` converged patient-cluster bootstrap draws per pair): IV Methylprednisolone -> Hyperglycemia (`MIMIC-IV ΔRD = -4.45 pp`, `aOR 3.33 -> 2.06`, `p < 0.001`; `NWICU ΔRD = -2.01 pp`, `aOR 2.62 -> 2.22`, `p < 0.001`); Insulin -> Hypoglycemia (`MIMIC-IV ΔRD = +0.38 pp`, `aOR 1.28 -> 1.42`, `p = 0.010`; `P3 raw eMAR` worsens bias to `aOR 1.195`); IV MgSO4 -> Hypermagnesemia (`MIMIC-IV OW ΔlogOR = -0.200`, `p < 0.001`); KCl -> Hyperkalemia (`NWICU ΔRD = +0.27 pp`, `aOR 1.46 -> 1.71`, `p < 0.001`).
     - Pillar 4 Temporal-Masked QBA (`table_p4_temporal_masked_qba_benchmark.csv`): All 25 pair×method cells `estimable` (`valid_draw_rate = 1.0`), confirming auxiliary QBA reduces bias on stable mechanisms (IV Methylprednisolone `aOR 3.29 -> 1.89` vs `1.97`) but exhibits transport error under pandemic-era drift (IV MgSO4, Insulin), reinforcing upstream reconciliation over post-hoc imputation.

---

## 3. Pillar 5 Upgrade: `NR3-2` (`PMC13825851`) to Full Verbatim Dual-DB Downstream Replication (`8 + 2`)

### 3.1 Feasibility Audit of the Three Previously Forensic Studies
- **`NR3-1` (`PMC12925864`)**: Cannot be upgraded to downstream causal inference because the authors' `imafcrnet` deep neural network was trained on credentialed AmsterdamUMCdb without publishing model weights. Remains a forensic SQL audit (`1/2`).
- **`NR3-3` (`PMC12377302`)**: Cannot be upgraded to downstream modeling because primary model development used private Cleveland Clinic EHR and the public repository only releases MIMIC-IV extraction scripts (`Database.R`) plus hardcoded Shiny regression coefficients. Remains a forensic SQL/R-semantics audit (`2/2`).
- **`NR3-2` (`PMC13825851`, `klierto/ppi-famotidine-delirium`, Commit `f2142d5a5bb8d1c742b73e05ecdd12dfee3b8320`)**: **FULLY EXECUTABLE** — the repository ships complete verbatim Python statistical estimators (`code/stats_core.py`, `code/asd.py`, `code/r9.py`) and SQL cohort/covariate definitions, and all required MIMIC-IV v3.1 (`hosp`, `icu`, `ed.medrecon`, `note.discharge`, `derived.*`) and NWICU v0.1.0 tables are present locally.

### 3.2 Execution & Verified Results (`scripts/v2_39_replicate_NR3_2_ppi_delirium.py`)
`v2_39` imports the author's verbatim `stats_core.py`, `asd.py`, and `r9.py` estimators directly (ridge propensity score + overlap weighting + IPTW + weighted Aalen-Johansen CIF with ICU discharge and death competing + negative-control hypoglycemia), and outputs 4 persisted CSVs in `outputs/replication_v2/`:
- `NR3_2_PMC13825851_mimic4_downstream_results.csv`
- `NR3_2_PMC13825851_mimic4_paired_bootstrap.csv` (`6` scopes × `4` metrics, `1,000/1,000` valid draws, `0` failed)
- `NR3_2_PMC13825851_nwicu_downstream_results.csv`
- `NR3_2_PMC13825851_nwicu_paired_bootstrap.csv` (`2` scopes × `4` metrics, `1,000/1,000` valid draws, `0` failed)

Key empirical results:
1. **MIMIC-IV Stage-1 Verbatim Baseline**: `A_author_verbatim` reproduces **`N = 11,885`** (`4,516` PPI / `7,369` FAM) vs author's `GATE["c2m"] = 11,885` (`4,515` / `7,370`, rounded to 5) — **`+0.00%` cohort deviation** (`OW 7d Delirium RD = -3.992 pp [-5.50, -2.44]`, `OR = 0.8109`, `negctl hypoglycemia OR = 1.1891`).
2. **MIMIC-IV 5-Arm Downstream Comparison (`B = 1,000` paired patient bootstrap)**:
   - `C_rx2mar_ge2017` (`N = 7,359`) vs `A_author_verbatim` (`N = 11,885`, Union `N = 12,324`): `OW RD = -3.744 pp` (`OR = 0.8296`), paired `C - A_author = +0.2481 pp [-1.2110, +1.7177]` (`dLogOR = +0.0228 [-0.0492, +0.0970]`), `A_era - A_author = +0.2557 pp [-1.1917, +1.5410]`, `C - A_era = -0.0076 pp [-0.1102, +0.1028]`, `C - B(eMAR-only) = -0.1676 pp [-0.4844, +0.1593]`.
   - **Negative-Control Bias Repair**: Replacing the author's flawed `anchor_year_group <> '2008 - 2010'` rule with admission-level `>=2017` High-eMAR guarding moved the MIMIC-IV negative-control hypoglycemia OR from **`1.1891` (`+1.473 pp`) down to `1.0468` (`+0.365 pp`)** (`A_era = 1.0465`, `B = 1.0663`, `D_rx_orders = 1.1141`).
   - **Order-Only Crude Attenuation Absorbed by Overlap Weighting**: On `D_rx_orders_ge2017` (`N = 8,667`), crude 7d RD attenuated by half (`-4.787 pp` on `C` -> `-2.310 pp` on `D`, `crude OR 0.7824 -> 0.8902`), whereas rich overlap weighting absorbed most of the gap (`OW RD -3.744 -> -3.510 pp`, Union `C - D = -0.2339 pp [-1.6591, +1.1674]`, Common `N = 6,834` `C - D = +0.4547 pp [-0.4478, +1.4233]`).
3. **NWICU Verbatim `r9.py` Exploratory Replication (`B = 1,000` paired patient bootstrap)**:
   - `NW_A_author_confirmed_applied` (`N = 8,603`) vs `NW_C_rx2mar_applied_only` (`N = 8,643`, Union `N = 8,732`, Common `N = 8,514`):
     - ICU-exit competing 7d AP OW RD: `+0.135 pp` (`OR 1.0249`) vs `+0.164 pp` (`OR 1.0308`), Union `C - A = +0.0292 pp [-0.2331, +0.2966]`, Common `+0.0159 pp [-0.2559, +0.2938]`.
     - Hospital-exit competing 7d AP OW RD: `-0.688 pp` (`OR 0.9086`) vs `-0.513 pp` (`OR 0.9295`), Union `C - A = +0.1748 pp [-0.1861, +0.5454]`, Common `+0.1296 pp [-0.1722, +0.4584]`.

---

## 4. Updated Scorecard Builder & Automated Verification (`v2.0`)

- `scripts/v2_38_build_master_scorecard.py` updated to ingest all 4 `NR3-2` downstream CSVs with 100% zero-hardcode provenance, dynamic upstream + downstream interpretation/caveat synthesis, and zero-`nan` formatting guards across all 8 bootstrap studies.
- `tests/test_scorecard_mutation.py` expanded to cover adversarial `NR3-2` mutations (zero upstream discrepancies, non-null downstream OW RD shift, worsening negative-control OR, and missing-CI zero-`nan` sweep across all 8 bootstrap studies including both `NR3-2` MIMIC-IV and NWICU CSVs).
- Full test suite: **`26/26` passed** (`tests/test_core.py` + `tests/test_scorecard_mutation.py`).
