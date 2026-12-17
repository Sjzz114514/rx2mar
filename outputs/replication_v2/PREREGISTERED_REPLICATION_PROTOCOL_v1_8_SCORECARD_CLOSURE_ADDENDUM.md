# Preregistered Replication Protocol — v1.8 Final Reporting-Layer Certification Addendum

**Date:** 2026-12-14  
**Scope:** Strictly bounded reporting-only closure of the master scorecard builder (`scripts/v2_38_build_master_scorecard.py`) and regression suite (`tests/test_scorecard_mutation.py`), authorized by G-Academician's v1.7 independent audit (`outputs/replication_v2/codex_final_v1_7_signoff_audit.md`). All seven analytical P0 blockers (`P0-A` through `P0-G`) were certified **PASS** in v1.7 and remain untouched and frozen.

---

## 1. Immutable Prior Protocol SHA-256 Chain (All 7 Prior Versions Preserved Untouched)

| Version | File | SHA-256 |
|---|---|---|
| v1.1 | `PREREGISTERED_REPLICATION_PROTOCOL.md` | `1052eedbc39519df93378be31f5318f0b75d313775d34a0aec49ebbbbc031a54` |
| v1.2 | `PREREGISTERED_REPLICATION_PROTOCOL_v1_2_AMENDMENT.md` | `3330abd9a441197f7dac5eb8170ea114b9b6f1bd5ca75b7340701706a2166997` |
| v1.3 | `PREREGISTERED_REPLICATION_PROTOCOL_v1_3_FIDELITY_AMENDMENT.md` | `0903772588ab2323d8a4366fe047f2ff64bf36b6a51a81d90c1dc8f9a60fbb92` |
| v1.4 | `PREREGISTERED_REPLICATION_PROTOCOL_v1_4_FIDELITY_AMENDMENT.md` | `9eb89209f603758b9cc3f490b3244fa88e1fe6ef25b55c3e6f283a536a1b9a54` |
| v1.5 | `PREREGISTERED_REPLICATION_PROTOCOL_v1_5_FINAL_FIDELITY_AMENDMENT.md` | `560a6300a99efc698c3d0befebcbbcbb9f406101682f1f67cad3c831bb2634b5` |
| v1.6 | `PREREGISTERED_REPLICATION_PROTOCOL_v1_6_CLOSURE_ADDENDUM.md` | `bcb90374f859c253a78e0bf4c1c651bf6e63f8cfff17ef19842c5160d6b138d1` |
| v1.7 | `PREREGISTERED_REPLICATION_PROTOCOL_v1_7_FINAL_SIGN_OFF_ADDENDUM.md` | `c9e4a80a445899beda5d17175c889530d4d2e89d8d55bf17332e830dfaa85bde` |

---

## 2. Exact Reporting Closures Executed Under v1.8

1. **Persisted `R6` Arm Attribution Correction (`scripts/v2_38_build_master_scorecard.py`):**
   - Previously misattributed `A_vs_B` cell `01` (`22/45`) as `"Arm B eMAR-only misses 22/45"`.
   - Corrected by reading all three reclassification pairs (`A_vs_C`, `A_vs_B`, `B_vs_C`) and reporting explicitly: `A' misses 22/47 (46.8%) Arm C-positive 6-48h albumin stays (A' misses 22/45 Arm B-positive stays; Arm B eMAR-only misses 2/47 Arm C-positive stays)`.
2. **Unavailable-CI & Non-Finite Guards (`_ci_status`, `_fmt_num`):**
   - Explicitly checks `n_valid <= 0`, `NaN`, non-finite bounds, and inverted bounds (`lo > hi`) before classifying `95% CI spans ref` vs `95% CI excludes ref`, returning `"CI unavailable"` whenever bootstrap draws are zero or CIs are missing (closing the `R4` missing-CI counterexample across all studies).
3. **Boundary-Aware Threshold Display Precision (`_fmt_pct_boundary`):**
   - Selects minimum decimals (`1, 2, 4, 6`) so displayed magnitude never contradicts the exact threshold inequality (`4,196`/`4,195` on `R10` now prints `-24.99%` and `-25.01%`, `max |dev|=25.01% >25%`, never `25.0% >25%`; applied consistently to both `R10` 25% and `R5` 5% boundaries).
4. **Universal Dynamic Empirical Interpretations Across All 10 Studies:**
   - Replaced every static qualitative label in `calibrated_interpretation` and `baseline_concordance_note` across `R7`, `R9` (including dynamic `de_unit` read from `R9_PMC13445343_ban_adhf_results.csv`), `R2`, `R4`, `R10` (cohort expansion vs contraction vs zero change), `R6`, `R5`, `NR3-1`, `NR3-2`, and `NR3-3` with data-driven classifiers anchored to persisted CSV inputs.
5. **Expanded Adversarial Regression Suite (`tests/test_scorecard_mutation.py`):**
   - Added `test_v18_all_ten_adversarial_counterexamples_and_boundary_precision` covering all 10 studies' v1.7 adversarial mutations plus the `R10` `4,196`/`4,195` boundary precision check and verified exact persisted `R6` arm attribution (`pytest`: **25/25 passed**).

---

## 3. Preserved Pre-Submission Gates (Explicit Scope Boundaries)
- **Pillar 5 Analytical Package & `rx2mar v2.1.2`:** All 7 analytical P0 blockers (`P0-A` through `P0-G`) are closed and frozen under v1.7; zero analytical study outputs changed in v1.8.
- **Pillar 2/3 Regeneration Prerequisite (Unchanged):** Saved `outputs/tables_v2/` tables predate `rx2mar v2.1.2` ontology hardening and all `719/719` formulary rows remain `Pending_User_Signoff` (alongside reconciliation of the 728-row historical atlas); clinician sign-off precedes Pillar 2/3 regeneration and final publication figures.
