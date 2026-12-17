# Protocol Amendment v1.6 (Final Micro-Closure Addendum — Placebo Typos, Exact NR3-3 R Join, R10 Convergence & Scorecard Mutation Closures)

**Amends / Preserves Untouched**:
- `PREREGISTERED_REPLICATION_PROTOCOL.md` (v1.1; SHA-256: `1052eedbc39519df93378be31f5318f0b75d313775d34a0aec49ebbbbc031a54`)
- `PREREGISTERED_REPLICATION_PROTOCOL_v1_2_AMENDMENT.md` (v1.2; SHA-256: `3330abd9a441197f7dac5eb8170ea114b9b6f1bd5ca75b7340701706a2166997`)
- `PREREGISTERED_REPLICATION_PROTOCOL_v1_3_FIDELITY_AMENDMENT.md` (v1.3; SHA-256: `0903772588ab2323d8a4366fe047f2ff64bf36b6a51a81d90c1dc8f9a60fbb92`)
- `PREREGISTERED_REPLICATION_PROTOCOL_v1_4_FIDELITY_AMENDMENT.md` (v1.4; SHA-256: `9eb89209f603758b9cc3f490b3244fa88e1fe6ef25b55c3e6f283a536a1b9a54`)
- `PREREGISTERED_REPLICATION_PROTOCOL_v1_5_FINAL_FIDELITY_AMENDMENT.md` (v1.5; SHA-256: `560a6300a99efc698c3d0befebcbbcbb9f406101682f1f67cad3c831bb2634b5`)

**Trigger**: G-Academician's read-only v1.5 sign-off audit (`outputs/replication_v2/codex_final_v1_5_signoff_audit.md`, 2026-12-14), which certified `P0-A` (`R4`), `P0-C` (`R9`), `P0-E` (`NR3-2`), `P0-F` (`R6`), `P0-G` (`R10`), `R7`, `R5`, and `R2` scientifically, and requested one narrowly bounded micro-closure cycle covering four residual items:

1. **`P0-B` (`src/rx2mar/ontology.py`, `tests/test_core.py`) — Edit-Distance Placebo Typo Closure**:
   - Expanded `BLINDED_STUDY_DRUG_RE` to include `placeb\w*|plcebo\w*|pacebo\w*|placbo\w*|palcebo\w*`, capturing all six live MIMIC-IV placebo typos (`Acetaminophen/Plcebo`, `APAP/Pacebo`, `c3po - pacebo + mvi in 250 ns`, `Sarilumab 800mg/placeb`, `Vitamin D3/Pacebo`, `Aspirin 81mg or placbo` — 27 administered events and 1 prescription).
   - Verified via full Levenshtein edit-distance `<= 2` scan across all `22,664` distinct MIMIC-IV medication/product strings (`0` remaining blinded/placebo/investigational strings; `Caplacizumab-yhdp`, `Ketoconazole Shampoo`, and `Thermacare Neck/Shoulder/Arm` verified `"therapeutic"`).
2. **`P0-D` (`scripts/v2_34_audit_NR3_other2.py`) — Exact Author `MIMIC-IV Database.R` Fidelity**:
   - Excluded push-bolus epinephrine (`itemid = 221289` with missing `rateuom`, matching `MIMIC-IV Database.R` L127–133) from `vasoactivestart` computation.
   - Replaced the `pharmacy_id`-keyed `albuminemar` join with the exact author `emar_id`-only `emar_detail` join (`14,823` detail rows across `10,893` distinct `emar_id`s, **`0/14,823 = 0.00%`** non-given leakage).
3. **`P0-C` (`R9`) & `P0-G` (`R10`) Qualifications Closed**:
   - `R9` (`scripts/v2_36_replicate_R9_ban_adhf_diuretics.py`): Updated reclassification population label to `First_Step5_Qualifying_ICU_Stay_Per_Admission`.
   - `R10` (`scripts/v2_37_replicate_R10_cef_ppi_qtc.py`): Raised `PHReg` `maxiter=100` and enforced explicit optimizer convergence checking (`converged` / `mle_retvals["converged"]`) prior to accepting bootstrap draws (`1,000/1,000` converged draws).
4. **Master Scorecard Mutation & Unit Closures (`scripts/v2_38_build_master_scorecard.py`, `tests/test_scorecard_mutation.py`)**:
   - Separated `R5` matched PSM pair count (`n_pairs` vs `1,701`) from treated count (`n_t`).
   - Removed the mixed admission-vs-patient percentage on `R10` (reporting strictly patient-to-patient deviation against the published `5,594` patient comparator).
   - Made all `bootstrap_type` text strings dynamically format `B={int(n_boot_req):,d}`.
   - Explicitly labeled `R6` `22/47` (`46.8%`) as `Arm C-positive` stays alongside the `Arm B eMAR-only` count (`22/45`).
   - Made `NR3-3`'s `calibrated_interpretation` dynamically compute whether `albuminemar` leakage is `"zero"` or non-zero percentage from `leaked_non_given_rows`.
   - Added all four mutation counterexamples into `tests/test_scorecard_mutation.py`.
