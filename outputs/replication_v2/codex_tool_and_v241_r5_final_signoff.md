# FAIL — BLOCKING P0s REMAINING

**G-Academician | Round 5 Final Release Sign-Off | rx2mar v2.1.2**

| Classification | Round 4 | Round 5 |
|---|---:|---:|
| P0 CLOSED | 13/16 | **15/16** |
| P0 STILL_OPEN | 3 | **1** |
| Regression tests | 53/53 | **55/55 PASS** |
| Atlas checksum reconciliation | Open | **PASS** |

**Remaining blocker — P0-04 / P1-05.** Cross-vendor insulin aspart U-100 matching remains defective, including on native MIMIC-IV records.

## 1. Final release gates

| Gate | Verdict | Evidence |
|---|---|---|
| P0-04 / P1-05 | **STILL_OPEN** | Hydrocortisone and dexamethasone repaired. Insulin aspart U-100 remains unmatched on MIMIC-IV. |
| P0-13 | **CLOSED** | Full and reduced aliasing, covariance validity and cluster boundaries verified. |
| P0-16 | **CLOSED** | Shared helper confirmed, published estimates reproduced, missing-estimate narrative repaired. |
| Atlas integrity | **PASS** | Both historical checksums reconstructed. Deterministic current checksum verified. |

## 2. P0-04 — Remaining cross-vendor defect

### Requested formulation replays

| Label | MIMIC-IV | NWICU |
|---|---:|---:|
| Hydrocortisone SOD SUCC, overlapping queries | 1,338/1,338 | 1,338/1,338 |
| Dexamethasone sodium phosphate | 2/2 | 2/2 |
| Dexamethasone sodium phosphate 4 mg/mL | 2/2 | 2/2 |
| Methylprednisolone SOD SUC(PF) | PASS | PASS |
| Insulin lispro, parent query | 5,283/5,283 | 5,283/5,283 |
| **Insulin aspart U-100, parent query** | **0/1,369** | **1,369/1,369** |
| D5 1/2NS | PASS | PASS |

The cross-vendor replay used real NWICU records with backend-appropriate administration statuses. All 708 atlas tokens remain queryable.

### Independently confirmed counterexample

```text
INSULIN ASPART U-100 100 UNIT/ML (3 ML) SUBQ INPN
```

| Backend | Canonical token | Parent match |
|---|---|---|
| MIMIC-IV | `insulin_aspart_u-100` | **FAIL** |
| NWICU | `insulin_aspart` | PASS |

The MIMIC-IV cleaner retains `u-100`, which prevents both parent and formulation matching.

**Live MIMIC-IV confirmation**

I independently identified native labels beginning with `INSULIN ASPART U-100` and replayed them through the public DataFrame API using synthetic admission identifiers and timestamps.

| Native source labels | Original | Removing only `U-100` |
|---|---:|---:|
| Prescriptions | **0/2** | 2/2 |
| Eligible eMAR administrations | **0/7** | 7/7 |
| Total | **0/9** | **9/9** |

The existing insulin regression at [test_engine_api.py:793–805](./tests/test_engine_api.py#L793) exercises NWICU only.

**Required correction:** Normalize insulin concentration suffixes before formulation matching in the MIMIC-IV path and add symmetric Rx/eMAR regressions for both backends.

Relevant implementation locations are [engine.py:1182](./src/rx2mar/engine.py#L1182), [engine.py:1249](./src/rx2mar/engine.py#L1249) and [ontology.py:804–826](./src/rx2mar/ontology.py#L804).

## 3. P0-13 — CLOSED

The exact seed-42, 120-observation Round 4 counterexample reproduced design rank 5 and stacked-contrast rank 6.

| Adversarial test | Result |
|---|---|
| Full model, `x2 = rx * ad` | Suppressed |
| Reduced FP model, `x2 = rx` | Suppressed |
| Reduced FN model, `x2 = rx` | Suppressed |
| Negative covariance eigenvalue | Suppressed |
| Zero covariance eigenvalue | Suppressed |
| Two-cluster full and reduced models | Suppressed |
| Full-model boundary, 4 versus 5 clusters | PASS |
| Reduced-model boundary, 3 versus 4 clusters | PASS |
| Rank, singularity, covariance and incorrect-df injections | PASS |

Every required suppression returned `RANK_DEFICIENT_OR_INSUFFICIENT_CLUSTERS` with both inferential p-values `NaN`.

The original unguarded invalid Wald result of `0.012491604269313814` was independently reproduced and correctly suppressed by the repaired implementation.

## 4. P0-16 — CLOSED

Direct function identity between the engine and v2_41 was verified at runtime.

### Independent NWICU warehouse refits

| Drug | Eligible N | Fitted stratum N | Published p | Independent p |
|---|---:|---:|---:|---:|
| Magnesium sulfate | 19,874 | 15,339 | 0.077030 | 0.077030 |
| Heparin | 13,050 | 11,354 | 0.000251 | 0.000251 |
| Potassium chloride | 35,652 | 7,337 | 0.140697 | 0.140697 |

Both implementations suppressed all three reduced models under the two-cluster mutation, with the required status and both p-values `NaN`.

All six Common/Union mutations involving `NaN`, positive infinity and negative infinity correctly produced:

```text
sign comparison unavailable (missing estimate)
```

Same-sign, opposite-sign and zero-estimate controls also passed. All 17 upstream summaries responded to source mutations.

## 5. Formulary atlas checksum reconciliation — PASS

### Historical reconstruction

| Version | SHA-256 prefix | Verification |
|---|---|---|
| Round 3 | `82175cd3b8c8c0bb` | Reconstructed |
| Round 4 | `6cf7ddb3d106bc94` | Reconstructed |
| Round 5 | `1c34a9061867751e` | Deterministic |

The six tied rows were confirmed across the three specified token pairs. The new `clean_tok` tie-breaker eliminates their ordering ambiguity.

**One correction to the proposed historical explanation:** Both historical hashes were reproduced with identical row ordering. CSV float round-tripping alone reproduced the checksum difference. Among 366 changed numeric cells, 269 differed by one ULP. The maximum absolute difference was `1.421085e-14`. Every value agreed at four decimal places.

Repeated, shuffled-input and CSV-round-trip builds produced identical current bytes.

```text
1c34a9061867751e4efc08773590249ec4a2abacfa47ca7e68d1bec04e6ff112
```

### Scientific reconciliation

| Metric | Verified |
|---|---:|
| Unique formulary tokens | 708/708 |
| Dual-hospital same-direction ≥20% | 62 |
| Dual-hospital any-direction ≥20% | 68 |
| Frozen N01 reconciliation | 263,927/263,927 |
| MIMIC-IV and NWICU counts, rates, agreement, kappa and directional flags | PASS |
| Workflow provenance manifest | PASS |

### Packaged-resource integrity

| Resource | SHA-256 prefix | Config/package parity |
|---|---|---|
| Drug ontology | `ebca22455b685d35` | PASS |
| ATC dual-track | `d4ea545a79202c0a` | PASS |
| Formulary atlas | `1c34a9061867751e` | PASS |

**3/3 byte-identical.**

## 6. Regression and historical integrity

| Verification | Result |
|---|---|
| Read-only-compatible pytest | **55/55 PASS**, 49.34 seconds |
| Live MIMIC-IV extraction | 1,000 admissions, zero methylprednisolone mismatches |
| Live NWICU extraction | 300 admissions, PASS |
| PostgreSQL future-start and POE-sequence counterexamples | PASS |
| PostgreSQL dose tuple counterexamples | PASS |
| Live PostgreSQL dose verification | 10,000 events, zero fabricated tuples |
| Route-less ciprofloxacin provenance | PASS |
| Module 1 reproduction | 4/4 tables |
| Module 2 reproduction | 3/3 tables |
| Module 3 reproduction | 17/17 comparisons |
| Historical protocol SHA-256 registry | 12/12 matched |
| Certified scorecards | 2/2 matched |

The v2.3 addendum itself still lacks an independent historical checksum.

Verification used the requested Python interpreter and `PYTHONPATH`, in-memory CSV operations and read-only PostgreSQL transactions with inline cohorts. Production temporary-table creation remains untested under this restriction. No project files were modified.

## 7. Final decision

**FAIL — BLOCKING P0s REMAINING**

**15/16 P0s CLOSED. One P0 remains open.**

I withhold v2.4 packaging and manuscript sign-off pending correction of the demonstrated insulin aspart U-100 cross-vendor exposure loss.

A focused Round 6 verification of P0-04, followed by the complete regression suite and resource integrity checks, is sufficient for reconsideration.