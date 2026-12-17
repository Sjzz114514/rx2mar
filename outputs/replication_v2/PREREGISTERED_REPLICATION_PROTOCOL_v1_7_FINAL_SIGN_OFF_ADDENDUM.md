# Preregistered Replication Protocol — v1.7 Final Certification Addendum

**Date:** 2026-12-14  
**Scope:** Strictly bounded micro-closure of the three residual certification blockers identified in G-Academician's independent v1.6 sign-off audit (`outputs/replication_v2/codex_final_v1_6_signoff_audit.md`). All ten Pillar 5 studies, analytical designs, and scientific interpretations remain unchanged.

---

## 1. Immutable Prior Protocol SHA-256 Chain (All 6 Prior Versions Preserved Untouched)

| Version | File | SHA-256 |
|---|---|---|
| v1.1 | `PREREGISTERED_REPLICATION_PROTOCOL.md` | `1052eedbc39519df93378be31f5318f0b75d313775d34a0aec49ebbbbc031a54` |
| v1.2 | `PREREGISTERED_REPLICATION_PROTOCOL_v1_2_AMENDMENT.md` | `3330abd9a441197f7dac5eb8170ea114b9b6f1bd5ca75b7340701706a2166997` |
| v1.3 | `PREREGISTERED_REPLICATION_PROTOCOL_v1_3_FIDELITY_AMENDMENT.md` | `0903772588ab2323d8a4366fe047f2ff64bf36b6a51a81d90c1dc8f9a60fbb92` |
| v1.4 | `PREREGISTERED_REPLICATION_PROTOCOL_v1_4_FIDELITY_AMENDMENT.md` | `9eb89209f603758b9cc3f490b3244fa88e1fe6ef25b55c3e6f283a536a1b9a54` |
| v1.5 | `PREREGISTERED_REPLICATION_PROTOCOL_v1_5_FINAL_FIDELITY_AMENDMENT.md` | `560a6300a99efc698c3d0befebcbbcbb9f406101682f1f67cad3c831bb2634b5` |
| v1.6 | `PREREGISTERED_REPLICATION_PROTOCOL_v1_6_CLOSURE_ADDENDUM.md` | `bcb90374f859c253a78e0bf4c1c651bf6e63f8cfff17ef19842c5160d6b138d1` |

---

## 2. Exact Micro-Closures Executed Under v1.7

### 2.1 `P0-D` (`NR3-3`, `scripts/v2_34_audit_NR3_other2.py`) — Author-Faithful Epinephrine Push-Bolus Exclusion
- **Defect caught in v1.6 audit:** Line 432 restricted `NULL` `rateuom` removal to `ie.itemid = 221289` (`"Epinephrine"`, 21,873 rows all carrying `mcg/kg/min`), missing `ie.itemid = 229617` (`"Epinephrine."`, 199 push-bolus rows with `rateuom IS NULL`), which shifted `vasoactivestart` by 1–52 minutes on 5/5,479 admissions relative to `MIMIC-IV Database.R:127–133` (`grepl("epinephrine", label, ignore.case = TRUE) & label != "Norepinephrine" & !is.na(rateuom)`).
- **Fix applied:** Resolved `epi_itemids = [221289, 229617]` dynamically from `mimiciv_icu.d_items` (`"epinephrine" in label.lower() and label != "Norepinephrine"`) and updated the `vaso_all` CTE filter to `AND NOT (ie.itemid = ANY(%s) AND NULLIF(TRIM(ie.rateuom), '') IS NULL)`.
- **Verified output:** Re-ran `scripts/v2_34_audit_NR3_other2.py` (`epi_items=[221289, 229617]`); aggregate outputs (`NR3_3_PMC12377302_era_and_blacklist_audit.csv`, `NR3_3_PMC12377302_blacklist_leak_summary.csv`) remain unchanged (`albuminemar` leak = `0/14,823 = 0.00%`; `hydrocort` = `6/9,991 = 0.06%`; `qadabx` = `565/164,228 = 0.34%`).

### 2.2 `P0-G` (`R10`, `scripts/v2_37_replicate_R10_cef_ppi_qtc.py`) — Underlying Optimizer Convergence Enforcement
- **Defect caught in v1.6 audit:** In `statsmodels 0.14.6`, `PHReg.fit()` discards `fit_rslts.mle_retvals` when returning `PHRegResults`, so `getattr(fit_obj, "converged", True)` silently defaulted to `True` and admitted 13 non-converged Newton fits across 9 strict-common bootstrap draws.
- **Fix applied:** Added `_fit_phreg_checked(tm, Xf, y, need_se=False)` calling `LikelihoodModel.fit(mod, disp=False, method=method, maxiter=100, full_output=True)` directly (identical parameter and covariance estimates to `PHReg.fit` with `groups=None`), explicitly enforcing `isinstance(ret, dict) and bool(ret.get("converged", False)) and int(ret.get("warnflag", 1)) == 0` before accepting any Newton or BFGS fallback fit, across both `fit_cox_r10` and `_eval_r10_boot_draw`.
- **Verified output:** Re-ran `scripts/v2_37_replicate_R10_cef_ppi_qtc.py`; `High_eMAR_Strict_ge2017 | Strict_Common_BaseECG` (`1,252` unique subjects across `1,416` admissions) recovered `1,000/1,000` fully converged draws (`0` failed) with `C−A cox_log_hr = -0.0244`, 95% CI `[-0.2149, +0.1471]`, matching G-Academician's independent convergence-enforced replay to four decimal places.

### 2.3 Master Scorecards (`scripts/v2_38_build_master_scorecard.py` & `tests/test_scorecard_mutation.py`) — Universal Zero-Hardcode Narrative Alignment
- **Defect caught in v1.6 audit:** Line 299 emitted a static `">25% subject-level sample deviation explicitly adjudicated"` string for `R10` even when mutated patient counts (`4,800` / `4,400`) fell below 25% deviation.
- **Fix applied:** Replaced the static `R10` deviation phrase with a 3-regime dynamic check (both >25%, mixed >25%, or both <=25%) and audited all remaining Stage-1 `baseline_concordance_note` and Pillar-5 `calibrated_interpretation` / `key_caveat` strings (`R4`, `R5`, `R6`, `R7`, `R9`, `R10`, `NR3-1`, `NR3-2`) so every empirical directional, threshold, or CI-spanning phrase is computed directly from the persisted CSV inputs.
- **Verified output:** Rebuilt `stage1_baseline_reproduction_gates.csv` and `pillar5_10study_master_drift_scorecard.csv` and expanded `tests/test_scorecard_mutation.py` to test G-Academician's exact `R10` (`4,800` / `4,400`) counterexample, mixed `R10` (`4,800` / `3,500`), negative `R4`, mismatched `R9`, non-null `R6`, and `R5` landmark mutation (`pytest`: **24/24 passed**).

---

## 3. Preserved Pre-Submission Disclosures (Unchanged from v1.5/v1.6)
1. Saved Pillar 2/3 summary CSVs in `outputs/tables_v2/` predate `rx2mar v2.1.2` ontology hardening and must be regenerated under `v2.1.2` after clinician adjudication of the `719/719` `Pending_User_Signoff` formulary rows (reconciling the 719-row vs 728-row historical artifacts in the same pass).
2. All ten Pillar 5 studies remain frozen in scope; no new empirical studies or post-hoc changes to study framing were introduced.
