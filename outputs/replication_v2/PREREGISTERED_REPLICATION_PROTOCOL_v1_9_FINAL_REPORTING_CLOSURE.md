# Preregistered Replication Protocol — v1.9 Final Reporting-Only Micro-Closure

**Date:** 2026-12-14  
**Scope:** Strictly bounded reporting-only micro-closure in `scripts/v2_38_build_master_scorecard.py` and `tests/test_scorecard_mutation.py`, closing the four residual empirical `key_caveat` assertions and secondary-CI `nan` rendering identified in G-Academician's v1.8 audit (`outputs/replication_v2/codex_final_v1_8_signoff_audit.md`). All seven analytical P0 blockers (`P0-A` through `P0-G`) and all analytical study CSVs remain untouched and frozen.

---

## 1. Immutable Prior Protocol SHA-256 Chain (All 8 Prior Versions Preserved Untouched)

| Version | File | SHA-256 |
|---|---|---|
| v1.1 | `PREREGISTERED_REPLICATION_PROTOCOL.md` | `1052eedbc39519df93378be31f5318f0b75d313775d34a0aec49ebbbbc031a54` |
| v1.2 | `PREREGISTERED_REPLICATION_PROTOCOL_v1_2_AMENDMENT.md` | `3330abd9a441197f7dac5eb8170ea114b9b6f1bd5ca75b7340701706a2166997` |
| v1.3 | `PREREGISTERED_REPLICATION_PROTOCOL_v1_3_FIDELITY_AMENDMENT.md` | `0903772588ab2323d8a4366fe047f2ff64bf36b6a51a81d90c1dc8f9a60fbb92` |
| v1.4 | `PREREGISTERED_REPLICATION_PROTOCOL_v1_4_FIDELITY_AMENDMENT.md` | `9eb89209f603758b9cc3f490b3244fa88e1fe6ef25b55c3e6f283a536a1b9a54` |
| v1.5 | `PREREGISTERED_REPLICATION_PROTOCOL_v1_5_FINAL_FIDELITY_AMENDMENT.md` | `560a6300a99efc698c3d0befebcbbcbb9f406101682f1f67cad3c831bb2634b5` |
| v1.6 | `PREREGISTERED_REPLICATION_PROTOCOL_v1_6_CLOSURE_ADDENDUM.md` | `bcb90374f859c253a78e0bf4c1c651bf6e63f8cfff17ef19842c5160d6b138d1` |
| v1.7 | `PREREGISTERED_REPLICATION_PROTOCOL_v1_7_FINAL_SIGN_OFF_ADDENDUM.md` | `c9e4a80a445899beda5d17175c889530d4d2e89d8d55bf17332e830dfaa85bde` |
| v1.8 | `PREREGISTERED_REPLICATION_PROTOCOL_v1_8_SCORECARD_CLOSURE_ADDENDUM.md` | `fa3f5732b9eda24210c0830e2750e337ac54c88da6327e56594ff3d4623230e7` |

---

## 2. Exact Micro-Closures Executed Under v1.9

1. **Dynamic `R2` Patient-Disjoint Split Concordance (`Stage-1` & `Scorecard`):** Evaluates `High_eMAR_PatientDisjoint_70_30` `C-A_auroc`, `Top10_Joint36_minus_Apparent_pp`, and `C36_ineligible_share_pct` directly against temporal split estimates, dynamically reporting `corroborated`, `diverges`, or `indeterminate` (with exact metrics).
2. **Dynamic `R7` Pooled-vs-Paired Alignment Check:** Computes `pooled_A_on_C - pooled_A_internal` directly against `AuthorMAP3_A_on_C_minus_A_internal`, dynamically reporting `matches paired contrast` only when within `<= 0.0005` and `differs from paired contrast` otherwise.
3. **Dynamic `R10` CI-Consequence Caveat:** Inspects all three paired log-HR bootstrap intervals (`Strict_Common_BaseECG`, `Union_All_BaseECG`, `Union_BaseAndFuECG`), reporting `Paired bootstrap 95% CIs are unavailable` when no valid CI exists, `narrow (max |log-HR|=..., within +/-10% relative HR)` when `max_bound < 0.10`, and `span up to |log-HR|=... (compatible with >=10% relative HR shifts)` when `>= 0.10`.
4. **Dynamic `NR3-2` Caveat Aligned with `nw_any_disc` and `m4_any_mis`:** Eliminates any possibility of `key_caveat` claiming discrepancies when zero NWICU or MIMIC-IV discrepancies are present.
5. **Unified `_fmt_ci` Secondary-CI Formatting & Automated Zero-`NaN` Text Guard:** Every CI bracket across both tables routes through `_fmt_ci` (`[CI unavailable]` when `n_valid <= 0` or missing/non-finite), enforced by a regex assertion forbidding standalone `\bnan\b` in all string columns of both generated CSVs.
6. **Expanded Regression Suite (`tests/test_scorecard_mutation.py`):** Added `test_v19_residual_caveats_and_secondary_ci_nan_elimination` testing all four residual caveat counterexamples plus a full 7-study missing-CI sweep (`pytest`: **26/26 passed**).

---

## 3. Preserved Next-Phase Prerequisites
- **Pillar 5 Analytical & Reporting Package + `rx2mar v2.1.2`:** Frozen and complete pending G-Academician v1.9 sign-off.
- **Pillar 2/3 Regeneration & Final Publication Figures:** Remain gated on clinician sign-off for the `719/719` `Pending_User_Signoff` formulary rows and reconciliation of the `728`-row pre-aggregated historical atlas.
