# G-Academician — Round 3 Final Hostile Verification

## **FAIL — BLOCKING P0s REMAINING**

| Classification | Round 2 | Round 3 |
|---|---:|---:|
| CLOSED | 6 | **11** |
| STILL_OPEN | 10 | **5** |
| Total P0 findings | 16 | 16 |

**Remaining blockers — P0-02, P0-04, P0-08, P0-13 and P0-16.**

All 49 regression tests passed under read-only-compatible execution. However, additional adversarial tests uncovered five defects, including an inference error that changes a reported NWICU result from **p = 0.0132 to p = 0.1407**.

I withhold v2.4 packaging and manuscript sign-off.

---

## 1. Verification coverage

| Verification | Result |
|---|---|
| Round 2 audit and specified source files | Inspected |
| Requested Python interpreter and `PYTHONPATH` | Confirmed |
| Original pytest execution | 40 passed, 9 read-only restrictions |
| Read-only-compatible full pytest execution | **49/49 passed** |
| Live MIMIC-IV PostgreSQL extraction | 1,000 admissions |
| Live NWICU extraction | 300 admissions |
| Additional NWICU formulation inspection | 500,000 source records |
| PostgreSQL dose aggregation | 10,000 eMAR events |
| Atlas prefilter inspection | 708/708 |
| Module 1 output reproduction | 4/4 tables |
| Module 2 output reproduction | 3/3 tables |
| Module 3 output reproduction | 17/17 comparisons |
| Independent AME verification | 150/150 rows |
| Packaged resource SHA-256 | 3/3 identical |
| Certified historical protocol SHA-256 | 12/12 identical |
| Certified scorecard SHA-256 | 2/2 identical |

**Read-only compliance:** No project files or analysis artifacts were modified. Temporary CSV operations were redirected to memory. PostgreSQL verification used read-only transactions and inline cohort values.

---

## 2. Complete P0 disposition

`E` denotes `src/rx2mar/engine.py`. `M` denotes `scripts/v2_41_mechanism_predictors_and_propagation.py`.

| Finding | Verdict | Verification evidence |
|---|---|---|
| P0-01 | **CLOSED** | E 1200–1203, 1464–1470. Independent post-administration pharmacy evidence correctly rejected. Mixed missing timestamps recover States 3 and 52. |
| P0-02 | **STILL_OPEN** | E 818–831. DataFrame repair passes. PostgreSQL pharmacy timestamp precedence permits future-start routes. |
| P0-03 | **CLOSED** | E 231–258, 729–732. All 708 prefilters checked. Four safely disabled, zero empty lists. All three piperacillin query spellings match. |
| P0-04 | **STILL_OPEN** | E 136–165. Requested examples pass, but additional real dexamethasone formulations lose identity. |
| P0-05 | **CLOSED** | E 903–911, 1236–1239. Native dual-key ICU linkage passes. No `id_col` SQL interpolation detected. |
| P0-06 | **CLOSED** | Interval intersection, carried-in orders, exit censoring and empty-output regressions pass. |
| P0-07 | **CLOSED** | Multi-channel source-record contract and cross-channel flags retained. |
| P0-08 | **STILL_OPEN** | E 793–806. Original incomplete-pair defect repaired. Delimiter collisions can still synthesize nonexistent dose tuples. |
| P0-09 | **CLOSED** | Live NWICU non-administration retention regression passes. |
| P0-10 | **CLOSED** | Empty detailed schema and Pyxis provenance regressions pass. |
| P0-11 | **CLOSED** | E 1541–1560 and CLI 54, 69, 123. Strict validation and independent admission-time derivation verified. |
| P0-12 | **CLOSED** | Undefined kappa and zero-exposure route QC regressions pass. |
| P0-13 | **STILL_OPEN** | E 1792–1807, 1817–1822. Sparse-cell guards pass, but rank-deficient Wald tests receive full 2-df labels. |
| P0-14 | **CLOSED** | M 392–470. Exact 708/708 frozen-atlas correspondence and channel partition verified. |
| P0-15 | **CLOSED** | M 200–202, 549–554, 686–741. Predictor documentation, frequency exclusivity and feasible AMEs verified. |
| P0-16 | **STILL_OPEN** | M 949–964, 1225. Complete LODO exists. Reduced fits include excluded strata, and one propagation interpretation remains hardcoded. |

---

## 3. Five remaining release blockers

### P0-02 — PostgreSQL future-route leakage

**Location:** [engine.py:818–831](./src/rx2mar/engine.py#L818)

The DataFrame implementation correctly filters candidates individually before aggregation. Both original Round 2 counterexamples now pass.

The PostgreSQL implementation uses:

```sql
AND COALESCE(ph.entertime, ph.starttime) <= s.event_time
```

This prioritizes `entertime`, whereas the independent pharmacy path prioritizes `starttime`.

I executed the actual `ph_asof` aggregation in PostgreSQL using synthetic input CTEs.

| Shared pharmacy-ID records | eMAR | Required | PostgreSQL result |
|---|---:|---|---|
| +1h missing route, +5h IV entered at +1h | +2h | Unresolved | **IV** |
| +1h PO, +5h IV entered at +1h | +2h | Enteral | **Ambiguous conflict** |

The additional POE counterexample also failed. Two POE records sharing `poe_id` but carrying different `poe_seq` values can supply future detail routes because E 819 joins `poe_detail` using `poe_id` alone.

#### Live database confirmation

In a 15,000-administration PostgreSQL sample:

- **794** linked pharmacy rows had an eligible `entertime` but a future `starttime` and nonempty route.
- **291** lacked a competing native eMAR or eligible POE route.

These are vulnerable candidate records. Their count does not establish that every resulting route is clinically incorrect.

**Required correction:** Enforce the requested start-time eligibility invariant consistently and constrain POE detail linkage to the appropriate record identity.

---

### P0-04 — NWICU formulation identity remains incomplete

**Location:** [engine.py:136–165](./src/rx2mar/engine.py#L136)

The specifically requested examples now pass.

| Raw label | Returned token | Result |
|---|---|---|
| INSULIN GLARGINE 100 UNIT/ML | `insulin_glargine` | PASS |
| HEPARIN SODIUM 5000 UNIT/ML | `heparin_sodium` | PASS |
| DEXAMETHASONE SODIUM PHOS 4 MG/ML | `dexamethasone_sodium_phos` | PASS |

Additional formulations fail.

| Raw label | Returned NWICU token | Defect |
|---|---|---|
| DEXAMETHASONE SOD PHOSPHATE 4 MG/ML IV | `dexamethasone_sod` | Atlas formulation lost |
| DEXAMETHASONE SODIUM PHOSPHATE 4 MG/ML IV | `dexamethasone` | Formulation collapsed |
| D5 1/2NS | `None` | Entire token discarded |

The frozen atlas explicitly contains `dexamethasone_sod_phosphate`.

Using overlapping parent and formulation queries with `DEXAMETHASONE SOD PHOSPHATE 4 MG/ML IV` produced:

| Backend | Returned query rows |
|---|---:|
| MIMIC-IV DataFrame | 2 |
| NWICU DataFrame | **0** |

#### Real NWICU evidence

Among the first 500,000 eMAR records, I identified:

- 441 Applied records labeled `DEXAMETHASONE SODIUM PHOSPHATE 4 MG/ML INJ SOLN`.
- 103 Applied records labeled `DEXAMETHASONE SODIUM PHOSPHATE 10 MG/ML INJ SOLN`.

Both formulations undergo premature parent collapse.

**Required correction:** Preserve atlas-recognized formulations and recognized full-label equivalents before generic salt stripping. Add parent/formulation matching regressions covering these actual labels.

---

### P0-08 — Dose tuple encoding remains collision-prone

**Location:** [engine.py:793–806](./src/rx2mar/engine.py#L793)

The original Round 2 defect is repaired.

| PostgreSQL detail tuples | Returned dose | Conflict | Result |
|---|---|---|---|
| `(5, NULL)`, `(NULL, mg)` | NULL | True | PASS |
| `(5, mg)`, `(10, mL)` | NULL | True | PASS |
| `(5, mg)`, `(5, mg)` | 5 mg | False | PASS |

However, tuple uniqueness is implemented using concatenated text separated by `'||'`.

#### Reproducible adversarial counterexample

```text
Row A    dose_given = '5'       unit = 'x||mg'
Row B    dose_given = '5||x'    unit = 'mg'
```

Both encode to the same concatenated string.

Actual PostgreSQL output:

```text
dose_val           = 5
dose_unit          = mg
dose_conflict_flag = False
```

Neither input row contains `5 mg`.

#### Live database qualification

| Quantity | Result |
|---|---:|
| eMAR events evaluated | 10,000 |
| Complete returned doses | 7,578 |
| Flagged conflicts | 123 |
| Returned doses absent from source tuples | **0** |

This is a demonstrated synthetic correctness failure. I found no corresponding corruption in the live sample.

**Required correction:** Use native PostgreSQL composite tuple distinctness and select a coherent source tuple after validation. Avoid delimiter-based tuple identity.

---

### P0-13 — The full 2-df test can silently become a 1-df test

**Location:** [engine.py:1792–1822](./src/rx2mar/engine.py#L1792)

The requested Round 2 statistical repairs largely work.

| Scenario | Actual result |
|---|---|
| Invalid binary outcome, N = 90 | `ValueError` |
| 25 Rx-only, zero Admin-only | Reduced 1-cell status |
| 15/15 positive, only discordant cell | Separation blocked |
| 14/15 positive, only discordant cell | Separation blocked |
| 1/15 positive, only discordant cell | Separation blocked |
| One separated cell, one healthy cell | Reduced 1-cell status |
| Two adequately supported cells | Full-model status |

A new counterexample defeats the inference-label guarantee.

#### Reproduction

Construct 120 observations with:

| Exposure cell | N | Events |
|---|---:|---:|
| 00 | 50 | 10 |
| 11 | 40 | 12 |
| 10 | 15 | 6 |
| 01 | 15 | 5 |

Use a standard normal covariate generated with `np.random.default_rng(42)` and assign clusters using:

```python
subject_id = np.arange(120) % 2
```

The engine returns:

```text
residual_diagnostic_status = ESTIMATED_FULL_2DF_DETECTED
aug_cluster_joint_2df_p    = 0.012491604269313814
aug_cluster_reduced_1cell_p = NaN
```

Independent inspection of the fitted Statsmodels Wald test gives:

| Diagnostic | Actual value |
|---|---:|
| Requested restrictions | 2 |
| Contrast covariance rank | **1** |
| Effective Wald degrees of freedom | **1** |
| Wald p-value | 0.012491604269313814 |

Statsmodels emits a covariance-rank warning. E 1805 examines separation and overflow warnings but ignores this warning.

The reported full 2-df result is therefore incorrectly labeled.

**Required correction:** Verify estimability, contrast-covariance rank, effective Wald degrees of freedom and cluster support before assigning a full 2-df result. Suppress inferential output when the requested test cannot be estimated.

---

### P0-16 — Reduced propagation models still estimate the wrong contrast

**Location:** [v2_41:949–964](./scripts/v2_41_mechanism_predictors_and_propagation.py#L949)

The output columns now correctly separate the full and reduced p-values.

However, the reduced script model uses all observations:

```python
X_aug1 = np.column_stack([
    np.ones(len(w)), ad.astype(float),
    rx.astype(float), X_s
])
```

The repaired engine at E 1799–1803 restricts estimation to the qualifying administration stratum.

I independently refitted all three affected warehouse models using that stratum-specific definition and the same patient-clustered covariance approach.

| NWICU drug | Published N | Eligible stratum N | Published reduced p | Recalculated p |
|---|---:|---:|---:|---:|
| Magnesium sulfate | 19,874 | 15,339 | 0.063530 | 0.077030 |
| Heparin | 13,050 | 11,354 | 0.0000769 | 0.0002508 |
| **Potassium chloride** | **35,652** | **7,337** | **0.013178** | **0.140697** |

**The potassium chloride inference changes materially.** The published fallback reports detectable residual heterogeneity at the nominal 0.05 threshold. The qualifying-stratum fit does not.

#### Propagation narrative mutation

**Location:** [v2_41:1225](./scripts/v2_41_mechanism_predictors_and_propagation.py#L1225)

All 17 numerical upstream summaries responded to in-memory source mutations. No remaining fixed empirical count or percentage was identified.

One fixed interpretation remains:

```python
f"Common overlap N={n_com_cd} (opposite sign vs Union)"
```

I changed the Common contrast estimate to −0.2000 while retaining the Union estimate of −0.231291.

The generated summary continued to state:

```text
Common overlap N=6834 (opposite sign vs Union)
```

Both estimates were negative.

**Required correction:** Align reduced models with the engine's qualifying-stratum definition and derive directional narrative statements from the underlying estimates.

---

## 4. Verified successful closures

### P0-01 — Temporal pharmacy provenance

| Adversarial scenario | Expected state | Observed state |
|---|---:|---:|
| Administration +2h, pharmacy start +5h | 4 | **4** |
| Administration +2h, missing start, entry +1h | 3 | **3** |
| Pharmacy only, missing start, entry +1h | 52 | **52** |
| Pharmacy only, absent starttime column | 52 | **52** |
| Pharmacy start exactly at administration | 3 | **3** |

Live MIMIC-IV IV-exposure extraction retained Round 2 parity.

| Drug | State 1 | State 3 | State 51 |
|---|---:|---:|---:|
| Heparin | 158 | 6 | 1 |
| Methylprednisolone | 24 | 19 | 1 |

Methylprednisolone warehouse comparison produced **31 Rx exposures, 43 Admin exposures and zero admission-level mismatches**.

### P0-03 — Prefilter completeness

| Check | Result |
|---|---:|
| Distinct atlas tokens evaluated | 708 |
| Nonempty stem lists | 704 |
| Safely disabled prefilters | 4 |
| Empty stem lists | **0** |
| Truncation-map mismatches | **0** |

All four required tokens return `None`:

- `d5_1/2ns`
- `na_phos`
- `k_phos`
- `23_4_sodium_chloride`

The three piperacillin query spellings each recovered one raw `piperacilli` event on both DataFrame backends.

The separate NWICU D5 normalization failure is accounted for under P0-04.

### P0-05 and P1-02 — Native stay linkage

An adversarial cohort with overlapping ICU windows, multiple stays per admission and mismatched admission/stay combinations retained only the correct stay.

- No merge-column collision.
- No cross-stay attribution.
- PostgreSQL uses the fixed `cohort_key` alias.
- AST inspection found zero `id_col` interpolations in the PostgreSQL extractor.

### P0-11 — Calendar-era guard

| Supplied value | Result |
|---|---|
| `"Unknown"` | WARNING |
| `"1"` | WARNING |
| `2` | WARNING |
| `NaN` | WARNING |
| `0`, `False` | WARNING |
| `1`, `True` | OK |

The CLI cross-year counterexample also passes. An admission on 2179-12-31 with an ICU anchor on 2180-01-01 correctly received a transition-era warning when admission time was supplied separately.

---

## 5. Mechanistic analysis verification

### P0-14 — Exact 708-token reconciliation

**PASS — complete reconciliation achieved.**

| Quantity | Verified value |
|---|---:|
| Unique formulary tokens | 708 |
| Frozen-atlas mismatches | **0** |
| Internal partition violations | **0** |
| Missing partition counts | **0** |
| ICU-only N01 | 31,274 |
| eMAR-present N01 | 232,653 |
| Reconstructed total N01 | **263,927** |
| Frozen total N01 | **263,927** |

The 24 discrepancies identified in Round 2 are resolved.

I compared the workflow table directly against the separate frozen formulary source, including one-to-one token identity.

### P0-15 — Feasible counterfactual AMEs

**PASS.**

| Verification | Result |
|---|---|
| Pyxis docstring matches fitted predictor | PASS |
| Pyxis ratio arithmetic | PASS |
| Frequency overlap adversarial cases | PASS |
| Frequency simplex violations | 0 |
| Route composition violations | 0 |
| Independently recalculated AMEs and shifts | **150/150 matched** |
| Continuous local slopes | Matched reported precision |

The original feasibility concern remains empirically relevant. Among the 270 primary drugs, 37 exceed 90% IV share and 73 have less than 10% enteral share.

The revised calculation correctly limits the substitution.

| Primary unweighted IV predictor | r1 | r2 |
|---|---:|---:|
| Mean feasible shift | 7.31 pp | 7.31 pp |
| Exact feasible AME | −0.208 pp | +1.018 pp |
| Local slope per 10 pp | −0.297 pp | +1.378 pp |

One Rx-positive token, `sodium_bicarbonate_8_4`, has missing frequency shares. The model's zero-fill convention should remain disclosed in methodological reporting.

### P0-16 — Complete LODO sensitivity

The six-drug omission requirement passes.

| Excluded drug | Remaining pairs | Pearson r |
|---|---:|---:|
| None | 11 | 0.9379 |
| Magnesium sulfate | 9 | 0.9862 |
| **Methylprednisolone** | **9** | **0.2683** |
| Warfarin | 10 | 0.9395 |
| Heparin | 9 | 0.9360 |
| Insulin | 9 | 0.9464 |
| Potassium chloride | 9 | 0.9372 |

The methylprednisolone dependence remains substantial and should be prominent in the manuscript.

The separate reduced-model defect prevents complete P0-16 closure.

---

## 6. Remaining P1 findings

| Finding | Verdict | Evidence |
|---|---|---|
| P1-02 SQL parameterization | CLOSED | Fixed cohort alias and bound values. |
| P1-03 Temporal cardinality | STILL_OPEN | PostgreSQL future-start and POE detail linkage counterexamples. |
| P1-04 Text-route provenance | PARTIAL | Route-less eMAR ciprofloxacin IV correctly tagged. Independent pharmacy text fallback still mislabeled. |
| P1-05 Formulation preservation | STILL_OPEN | Additional dexamethasone formulations collapse. |
| P1-06 Empty route-filter output | CLOSED | Removal count retained. |
| P1-08 Any-event route QC | CLOSED | Resolved first event followed by unresolved event produced 100% any-event unresolved and RED. |

For P1-04, a route-less `Ciprofloxacin IV` record returned:

| Channel | Route track |
|---|---|
| eMAR | `text_formulation_fallback` |
| Independent pharmacy | `native_structured` |

The remaining defect originates at [engine.py:463](./src/rx2mar/engine.py#L463), [engine.py:1214](./src/rx2mar/engine.py#L1214) and [ontology.py:524–525](./src/rx2mar/ontology.py#L524).

---

## 7. Regression and integrity verification

### Pytest

The original suite encountered environment restrictions:

- One PostgreSQL `CREATE TEMP TABLE` failure under a read-only transaction.
- Eight temporary-directory fixture errors under the filesystem write prohibition.

I independently reran the full suite using in-memory temporary CSV storage and an equivalent inline PostgreSQL cohort.

```text
================ 49 passed in 51.05s ================
```

Production temporary-table creation itself remains unexecuted under the read-only restriction.

### Packaged resource integrity

| Resource | SHA-256 prefix | Result |
|---|---|---|
| `drug_ontology_v2.json` | `ebca22455b685d35` | Identical |
| `formulary_atc_dualtrack_v21.json` | `d4ea545a79202c0a` | Identical |
| `formulary_risk_atlas_v212.csv` | `82175cd3b8c8c0bb` | Identical |

All complete 64-character digest comparisons passed.

### Certified v2.3 integrity

| Artifact | Result |
|---|---|
| Historical protocol registry v1.1–v2.2 | 12/12 identical |
| `stage1_baseline_reproduction_gates.csv` | Certified digest matched |
| `pillar5_10study_master_drift_scorecard.csv` | Certified digest matched |
| Workflow provenance manifest | Matched current inputs |
| v2.3 addendum itself | Current digest computed, independent historical digest unavailable |

The workspace has no Git repository metadata. Historical immutability of the v2.3 addendum itself therefore cannot be independently certified from the available evidence.

---

## 8. Final release decision

| Release component | Decision |
|---|---|
| Offline descriptive formulary atlas | PASS |
| Independent pharmacy provenance | PASS |
| PostgreSQL temporal route inheritance | **FAIL** |
| Complete formulation preservation | **FAIL** |
| Native multi-stay linkage | PASS |
| Tuple-coherent dose aggregation | **FAIL** |
| Calendar-era validation | PASS |
| Route ascertainment QC | PASS |
| Full versus reduced inferential validity | **FAIL** |
| Exact frozen-atlas N01 correspondence | PASS |
| Feasible fractional-logit AMEs | PASS |
| Complete drug-omission sensitivity | PASS |
| Propagation fallback validity | **FAIL** |
| Certified scorecard integrity | PASS |

## **FAIL — BLOCKING P0s REMAINING**

**11/16 CLOSED. Five P0s remain open.**

The highest-priority correction is **P0-16**, because the existing published mechanistic output already contains a materially different statistical conclusion. P0-02 and P0-13 follow closely because they permit incorrect temporal attribution and mislabeled statistical inference.

**Final recommendation:** Correct these five findings, add the demonstrated counterexamples as regression tests, regenerate the affected mechanistic tables, and perform a targeted Round 4 release verification.

No source files, certified artifacts or persisted analytical outputs were changed during this audit.