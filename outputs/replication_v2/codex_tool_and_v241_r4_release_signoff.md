# FAIL — BLOCKING P0s REMAINING

**G-Academician | Round 4 Targeted Release Verification | rx2mar v2.1.2**

| Classification | Round 3 | Round 4 |
|---|---:|---:|
| CLOSED | 11 | **13** |
| STILL_OPEN | 5 | **3** |
| Regression tests passed | 49/49 | **53/53** |

**Remaining blockers — P0-04, P0-13 and P0-16.**

All specifically requested Round 3 counterexamples now pass. Additional adversarial verification exposed three remaining defects and one packaged-resource integrity discrepancy.

## 1. Targeted closure decisions

| Finding | Verdict | Empirical evidence |
|---|---|---|
| P0-02 / P1-03 | **CLOSED** | PostgreSQL future-start pharmacy records excluded. Repeated POE IDs correctly separated by sequence. |
| P0-04 / P1-05 | **STILL_OPEN** | All requested labels pass. A real NWICU hydrocortisone formulation still loses both parent and formulation matches. |
| P0-08 | **CLOSED** | Native composite-tuple aggregation passes every collision, incomplete-pair and duplicate test. |
| P0-13 | **STILL_OPEN** | Two-cluster guards pass. A non-estimable interaction still receives a full 2-df result. |
| P0-16 | **STILL_OPEN** | Published reduced estimates corrected. Script inference guards remain inconsistent with the engine. |
| P1-04 | **CLOSED** | Route-less pharmacy, Rx and eMAR ciprofloxacin correctly report text fallback and `none_observed`. |

## 2. Remaining release blockers

### P0-04 — Real NWICU formulation loss

[engine.py, lines 139–209](./src/rx2mar/engine.py#L139)

The first 500,000 NWICU eMAR records contain **669 Applied records** labeled:

```text
HYDROCORTISONE SOD SUCC (PF) 100 MG/2 ML INJ SOLR
```

The frozen atlas contains `hydrocortisone_na_succ`.

| Verification | Result |
|---|---|
| Returned token | `hydrocortisone_sod_succ` |
| Parent query `hydrocortisone` | 0/669 |
| Formulation query `hydrocortisone_na_succ` | 0/669 |
| Combined overlapping queries | **0/1,338 expected rows** |
| Canonical-label positive control | 1,338/1,338 |

The transformation at lines 199–200 produces `_na_suc`, whereas the atlas requires `_na_succ`. The real `_sod_succ` abbreviation is also missing.

All 708 atlas tokens remain individually queryable. Exact token identity is 706/708 because two slash-separated combination tokens normalize to hyphenated equivalents.

The original dexamethasone overlapping-query example now returns two rows on each backend. The expanded `DEXAMETHASONE SODIUM PHOSPHATE` spelling still returns zero MIMIC-IV versus two NWICU rows.

**Required correction:** Complete the succinate equivalence mapping and add real-label parent/formulation parity regressions.

### P0-13 — Non-estimable interaction receives full inference

[engine.py, lines 1840–1889](./src/rx2mar/engine.py#L1840)

The exact Round 3 counterexample independently reproduced the invalid Wald p-value of `0.012491604269313814`, rank 1 and effective df 1. The repaired engine correctly suppresses it.

Full-model cluster boundaries of four versus five and reduced-model boundaries of three versus four also pass. Injected rank, singularity, covariance and incorrect-df warnings correctly suppress inference.

**New counterexample:** Retain the Round 3 120-observation dataset and seed 42, assign unique subject IDs, and add an exactly aliased covariate.

```python
subject_id = np.arange(120)
x2 = rx_exposed * admin_exposed
covariates = ["x1", "x2"]
```

| Diagnostic | Observed |
|---|---:|
| Augmented design columns | 6 |
| Augmented design rank | 5 |
| Rank after stacking requested contrasts | 6 |
| Interaction variance | −7.926 × 10¹⁴ |
| Reported joint p-value | 1.000000 |
| Engine status | `ESTIMATED_FULL_2DF_NOT_DETECTED` |

The requested contrast is non-estimable. The covariance matrix has an invalid negative variance despite passing the numerical rank and Wald-df checks.

**Required correction:** Verify contrast estimability against the design matrix and reject invalid covariance matrices before publishing inference.

### P0-16 — Published estimates repaired, inference parity incomplete

[v2_41, lines 934–976](./scripts/v2_41_mechanism_predictors_and_propagation.py#L934)

Independent warehouse refits confirm all three corrected published results.

| NWICU drug | Eligible N | Fitted stratum N | Published p | Independent p |
|---|---:|---:|---:|---:|
| Magnesium sulfate | 19,874 | 15,339 | 0.077030 | 0.077030 |
| Heparin | 13,050 | 11,354 | 0.000251 | 0.000251 |
| Potassium chloride | 35,652 | 7,337 | 0.140697 | 0.140697 |

**The previous potassium chloride inference error is resolved.**

The requested directional mutation also passes.

```text
Union  = -0.231291
Common = -0.200000
Common overlap N=6834 (same sign as Union)
```

All 17 upstream summaries responded to in-memory source mutations.

However, assigning two synthetic patient clusters to the NWICU warehouse and updating the corresponding in-memory patient-count validation inputs exposed a remaining inconsistency.

| Reduced model | Engine | v2_41 reported p |
|---|---|---:|
| Magnesium sulfate | Suppressed | 0.243161 |
| Heparin | Suppressed | 8.94 × 10⁻¹⁴ |
| Potassium chloride | Suppressed | 0.000000 |

The script's reduced branches omit the engine's four-cluster minimum and variance guard. A separate missing-value mutation also incorrectly generates `same sign as Union` when the Common estimate is NaN.

**Required correction:** Apply identical inferential eligibility checks in both implementations and handle missing directional estimates explicitly.

## 3. Regression and integrity verification

| Verification | Result |
|---|---|
| Read-only-compatible pytest | **53/53 PASS**, 50.46 seconds |
| Live MIMIC-IV extraction | 1,000 admissions, zero methylprednisolone exposure mismatches |
| Live NWICU extraction | 300 admissions, PASS |
| PostgreSQL dose verification | 10,000 events, zero fabricated returned tuples |
| Atlas query coverage | 708/708 |
| Frozen N01 reconciliation | 263,927/263,927 |
| Module 1 reproduction | 4/4 tables matched numerically |
| Module 2 reproduction | 3/3 tables matched numerically |
| Module 3 reproduction | 17/17 comparisons matched |
| Previously closed P0s | 11/11 retained |
| Certified historical protocols | 12/12 SHA-256 matched |
| Certified scorecards | 2/2 SHA-256 matched |
| Workflow provenance manifest | PASS |

### Packaged-resource integrity exception

| Resource | Round 3 SHA-256 prefix | Current prefix | Verdict |
|---|---|---|---|
| Drug ontology | `ebca22455b685d35` | `ebca22455b685d35` | PASS |
| ATC dual-track | `d4ea545a79202c0a` | `d4ea545a79202c0a` | PASS |
| Formulary risk atlas | `82175cd3b8c8c0bb` | `6cf7ddb3d106bc94` | **CHANGED** |

All three packaged resources match their current configuration copies. Historical byte-level preservation of the atlas fails. The available evidence does not establish whether the change affects scientific content.

The v2.3 addendum itself still lacks an independent historical checksum for comparison.

## 4. Final release decision

| Release gate | Decision |
|---|---|
| PostgreSQL temporal and dose correctness | PASS |
| Text-route provenance | PASS |
| Published NWICU reduced estimates | PASS |
| Cross-vendor formulation preservation | **FAIL** |
| Inferential estimability | **FAIL** |
| Engine/script inference consistency | **FAIL** |
| Historical packaged-resource immutability | **FAIL** |

## **FAIL — BLOCKING P0s REMAINING**

**13/16 P0s CLOSED. Three P0s remain open.**

I withhold v2.4 packaging and manuscript sign-off. Correct the three demonstrated defects, reconcile the atlas checksum change, and perform a focused Round 5 verification.

Verification used the requested Python interpreter and `PYTHONPATH`, in-memory temporary CSV operations and read-only PostgreSQL transactions with inline cohorts. Production temporary-table creation remains untested under the read-only restriction. No project files or persisted analysis artifacts were modified. This response constitutes the final report because the filesystem sandbox prohibits writing the report file.