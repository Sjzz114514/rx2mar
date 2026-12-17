# Protocol Amendment v1.5 (Final Bounded Residual Fidelity Closures & Mutation-Tested Scorecard Redesign)

**Amends / Preserves Untouched**:
- `PREREGISTERED_REPLICATION_PROTOCOL.md` (v1.1; SHA-256: `1052eedbc39519df93378be31f5318f0b75d313775d34a0aec49ebbbbc031a54`)
- `PREREGISTERED_REPLICATION_PROTOCOL_v1_2_AMENDMENT.md` (v1.2; SHA-256: `3330abd9a441197f7dac5eb8170ea114b9b6f1bd5ca75b7340701706a2166997`)
- `PREREGISTERED_REPLICATION_PROTOCOL_v1_3_FIDELITY_AMENDMENT.md` (v1.3; SHA-256: `0903772588ab2323d8a4366fe047f2ff64bf36b6a51a81d90c1dc8f9a60fbb92`)
- `PREREGISTERED_REPLICATION_PROTOCOL_v1_4_FIDELITY_AMENDMENT.md` (v1.4; SHA-256: `9eb89209f603758b9cc3f490b3244fa88e1fe6ef25b55c3e6f283a536a1b9a54`)

**Trigger**: Independent read-only forensic re-verification audit of v1.4 by G-Academician (`outputs/replication_v2/codex_final_v1_4_signoff_audit.md`, 2026-12-14), which certified `R6`, `NR3-2`, `R7`, `R5`, and the negative-control ledger closure, while identifying 5 bounded residual defects (`R4` raw weight timestamps, 9 residual live investigational/placebo strings in `ontology.py`, `R9` boundary-crossing continuous infusions & population labeling, `NR3-3` author `emar_detail.product_unit` & antibiotic filters, `R10` Arm A PPI dictionary ordering & patient-level/`>=24h` overlap reporting) plus 11 hardcoded derived deviations in `v2_38_build_master_scorecard.py`.

**Epistemic Disclosure**: All modifications below are post-execution fidelity corrections within the frozen 10-study Pillar 5 matrix (no studies added or dropped). Saved Pillar 2/3 descriptive tables (`outputs/tables_v2/`) remain pre-v2.1.2 vintage with `719/719` formulary rows in `Pending_User_Signoff` status until final clinician adjudication and regeneration.

---

## 1. Explicit Withdrawal & Residual Closures (v1.5)

1. **`P0-A` (`R4` `PMC11790099`, `scripts/v2_28_replicate_R4_causal_albumin.py`)**:
   - Replaced `mimiciv_derived.weight_durations` (which back-fills daily weights' `starttime` to `intime - 2h`) with a direct `LATERAL` query against raw `mimiciv_icu.chartevents` (`itemid IN (226512, 224639)`, `ce.charttime >= c.icu_intime - INTERVAL '2 HOUR' AND ce.charttime <= c.inclusion_start`, preferring `226512` admission weight then earliest pre-inclusion `224639` daily weight), eliminating all 40 High-eMAR / 122 full-cohort post-inclusion weight measurements.
   - Explicitly qualified in the scorecard that the primary model retains hospitalization-level `charlson_comorbidity_index`, while `High_eMAR_NoDischargeCharlson_Sens` drops it (28 strictly pre-inclusion covariates).
2. **`P0-B` (`rx2mar v2.1.2` Production Ontology, `src/rx2mar/ontology.py` & `tests/test_core.py`)**:
   - Updated `BLINDED_STUDY_DRUG_RE` to capture all remaining live MIMIC-IV investigational/placebo records: `CPPlacebo` (+ 3 Lactated Ringers variants, 15 administered rows), `L-carnitine study bolus` (3 administered rows), `INV-*NF*-Dalteparin` (1 prescription), and bare `INV` (3 prescriptions), while verifying non-trial lookalikes (`Ketoconazole Shampoo`, `Coal Tar 3% Shampoo`, `Lindane Shampoo`, `Thermacare Neck/Shoulder/Arm`) remain `"therapeutic"`.
   - Verified across all `22,664` distinct MIMIC-IV medication/product strings (`0` missed blinded/investigational/placebo records) and `tests/test_core.py` (`21/21` passing).
3. **`P0-C` (`R9` `PMC13445343`, `scripts/v2_36_replicate_R9_ban_adhf_diuretics.py`)**:
   - Fetched `ie.endtime` on `icu.inputevents` and implemented linear boundary proration (`_sum_window_prorated`) for continuous infusions crossing 24h (`257` events) and 72h (`203` events), exporting BOTH start-attributed (author SQL) and boundary-prorated sensitivities (`Strict_Common_CalcDE24_Prorated` and `Strict_Common_CalcDE72_Prorated`, `1,000/1,000` valid draws).
   - Logged exact ±15 min same-ingredient eMAR-ICU echo dose-agreement diagnostics (`3,424` echoes, `2,589` positive-dose pairs, `247` with `>10%` dose difference).
   - Added explicit `population_scope = "First_ICU_Stay_Per_Admission"` to `R9_PMC13445343_reclassification_cells.csv` to distinguish it transparently from full-rebuild admission ordering.
4. **`P0-D` (`NR3-3` `PMC12377302`, `scripts/v2_34_audit_NR3_other2.py`) — Albuminemar Leakage Attribution Withdrawn (`0.16% -> 0.00%`)**:
   - Restored the author's exact `MIMIC-IV Database.R` lines 846–850 `albuminemar` join to `emar_detail` with `product_unit IS NOT NULL AND product_unit <> 'TAB'`. Under this faithful filter, non-given blacklist leakage is **`0.00%` (`0/14,626` pharmacy-keyed detail rows, concordant with `0/14,823` `emar_id`-only detail rows)**; both the v1.3 (`16.94%`) and v1.4 (`0.16%`) albuminemar leakage claims are formally withdrawn.
   - Restored the author's exact R lines 461–471 full antibiotic vocabulary/exclusion regexes (`164,228` rows, `565` non-whitelisted = `0.34%`, `395` `NULL -> Administered`, `128` `' in Other Location'` with leading space) and anchored `qadabx1` timing strictly to **`vasoactivestart`** (`MIN(starttime)` across NE/AVP/EPI/PE/DOP, matching R lines 214–238 & 476–482).
   - In `NR3-2`, renamed `common_ap_false_pos_from_confirmed` -> `common_ap_discordant_confirmed_only` ("discordant outcomes" rather than unvalidated "false positives") and restricted transition-era phrasing strictly to `Transition_2014_2016`.
5. **`P0-G` (`R10` `PMC13547183`, `scripts/v2_37_replicate_R10_cef_ppi_qtc.py`)**:
   - Fixed `PPI_MAP_SQL` so `esomeprazole`, `dexlansoprazole`, and `rabeprazole` precede `omeprazole` and `lansoprazole` consistently across Arms A, B, and C (removing 74 misclassified admissions; High-eMAR net expansion `+15.23%`, C-only share `16.88%`, `Strict_Common_BaseECG` `N=1,252` subjects, `C-A log-HR = -0.0244 [-0.2131, +0.1509]`).
   - Exported distinct subject counts (`n_unique_subjects_all`, `n_unique_subjects_base_ecg`, `n_unique_subjects_fu_ecg`) alongside admission counts AND added `>=24h` overlap duration sensitivities (`Stage1_Full_v31_Overlap_ge24h_*`, `Analysis_A_Overlap_ge24h_*`) to adjudicate the `−36.6%` (`3,548` vs `5,594` patients) / `−54.6%` (`>=24h` `2,539` vs `5,594`) sample-size deviation cleanly under the `Source-Informed DDI Reanalysis` tier.
6. **Zero-Hardcode Mutation-Tested Scorecard Redesign (`scripts/v2_38_build_master_scorecard.py` + `tests/test_scorecard_mutation.py`)**:
   - Eliminated all 11 hardcoded reproduced deviations/counts; added explicit `eligible_unit` and `endpoint_unit` columns; aligned all 6 provenance/denominator pairings (`R2` `2,211` top-10% ranked days; `R7` pooled visit means matching paired contrasts to 4 decimals; `R9` First-ICU-Stay scope; `R10` explicit adm/subject units; `NR3-2` `8,603` stays matching `3.59%`; `NR3-3` `source_csv_contrast` pointing to era CSV).
   - Verified via automated mutation test (`tests/test_scorecard_mutation.py`) mutating inputs across 7 studies and asserting every derived deviation updates dynamically.
