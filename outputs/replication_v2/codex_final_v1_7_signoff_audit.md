# G-Academician Independent Final Certification Audit — v1.7

**Date:** 2026-12-14  
**Overall verdict — FAIL**

Both outstanding analytical blockers, **P0-D and P0-G, are resolved**. The original R10 wording counterexample is also resolved. However, independent adversarial testing identified residual hardcoded empirical interpretations and an incorrect attribution in the persisted R6 scorecard.

## 1. Executive verdict

| Certification decision | Verdict |
|---|---|
| Release `rx2mar v2.1.2` under final certification | **FAIL** |
| P0-A — R4 | **PASS retained** |
| P0-B — Ontology | **PASS retained** |
| P0-C — R9 | **PASS retained** |
| P0-D — NR3-3 | **PASS** |
| P0-E — NR3-2 | **PASS retained** |
| P0-F — R6 analytical sensitivity | **PASS retained** |
| P0-G — R10 optimizer convergence | **PASS** |
| All seven analytical P0 blockers closed | **PASS** |
| Universal zero-hardcode master scorecards | **FAIL** |
| Pillar 5 final freeze | **FAIL** |
| Authorize Pillar 2/3 regeneration | **FAIL — HOLD** |
| Authorize final publication figures and JAMIA manuscript drafting | **FAIL — HOLD** |

Prior analytical certifications are retained within the requested bounded scope.

## 2. Independent live verification

| Verification | Result |
|---|---|
| v1.1–v1.6 protocol SHA-256 chain | **6/6 matched** |
| v1.7 addendum reviewed | **PASS** |
| Core tests | **21/21 passed** |
| Scorecard mutation tests | **3/3 passed** |
| Epinephrine item IDs | **221289, 229617 confirmed** |
| Author-equivalent vasoactive start | **5,479/5,479 matched** |
| Shifted admissions | **0** |
| NR3-3 aggregate CSV regeneration | **2/2 byte-identical** |
| R10 strict-common bootstrap | **1,000/1,000 valid** |
| Master scorecard regeneration | **2/2 byte-identical, twice** |
| Bootstrap-count text mutations | **7/7 passed** |
| Independent ten-study adversarial audit | **FAIL** |

### P0-D — PASS

Live PostgreSQL verification reproduced the author's label-based epinephrine exclusion.

- 21,873 infusion records and 199 missing-rate bolus records confirmed.
- The previous filter reproduced exactly five shifted admissions.
- The corrected filter produced zero shifted admissions.

| Module | Leaked rows | Total rows | Leakage |
|---|---:|---:|---:|
| `albuminemar` | 0 | 14,823 | 0.00% |
| `hydrocort` | 6 | 9,991 | 0.06% |
| `qadabx` | 565 | 164,228 | 0.34% |

Both persisted NR3-3 CSVs match live regeneration byte-for-byte.

### P0-G — PASS

I independently reconstructed the strict-common ECG intersection and instrumented the underlying statsmodels 0.14.6 optimizer.

| R10 strict-common measure | Independent replay |
|---|---:|
| Unique subjects | 1,252 |
| Admissions | 1,416 |
| Requested draws | 1,000 |
| Valid draws | 1,000 |
| Failed draws | 0 |
| Accepted converged arm fits | 3,000 |
| Nonconverged Newton fits detected and rejected | 13 |
| C−A log-HR | **−0.0244** |
| 95% CI | **[−0.2149, +0.1471]** |

All six strict-common log-HR estimates and intervals matched the persisted CSV.

The synthetic `maxiter=1` test correctly rejected both Newton and BFGS failures through both helper pathways.

**Implementation qualification:** Artificially malformed optimizer metadata such as `converged="False"` or `warnflag=0.5` can bypass the current type coercion. Genuine statsmodels convergence failures were rejected throughout the live replay. Strict metadata validation would strengthen the absolute guarantee.

## 3. Master scorecards — FAIL

### Original R10 counterexamples resolved

| Base+FuECG | ≥24h overlap | Calculated deviations | Verdict |
|---:|---:|---|---|
| 4,800 | 4,400 | −14.2%, −21.3% | **PASS** |
| 4,800 | 3,500 | −14.2%, −37.4% | **PASS** |
| 4,196 | 4,195 | −24.9911%, −25.0089% | **FAIL — displayed contradiction** |

The third mutation produces `max |dev|=25.0% >25%` at line 170. The underlying comparison is correct, but rounding creates a contradictory statement.

### Independent adversarial counterexamples

Every mutation below was accepted by the builder's internal verification.

| Study | Adversarial condition | Residual assertion or contradiction |
|---|---|---|
| R4 | Missing adjusted CI, zero valid draws | Still reports `excludes zero` |
| R5 | C−A log-HR +1.0000 [0.9000, 1.1000] | Still reports low sensitivity |
| R2 | ΔAUROC −0.3572 [−0.3772, −0.3372] | Still reports stable discrimination |
| R7 | Zero paired contrasts and discordance | Still reports substantial sensitivity |
| R6 | Altered A-versus-B discordance cells | Incorrect missing-arm attribution persists |
| R9 | Zero bootstrap contrasts, altered dose unit | Still reports substantial sensitivity and verified mL/mg units |
| R10 | Cohort change −10.36% | Still reports cohort expansion |
| NR3-1 | Zero historical nonascertainment | Still reports substantial coverage gap |
| NR3-2 | Zero Confirmed-only discrepancies and identical HRs | Still reports direct evidence of status misclassification |
| NR3-3 | Zero historical HC and antibiotic nonascertainment | Still reports substantial historical coverage gap |

These synthetic counterexamples invalidate universal zero-hardcode certification. They do not independently invalidate the underlying scientific estimates.

### Persisted R6 attribution error

**Evidence:** `v2_38_build_master_scorecard.py:718–719`, compared with `v2_35_replicate_R6_hf_albumin.py:484–493`.

The saved master scorecard states:

> Arm B eMAR-only misses 22/45

The actual reclassification cells establish:

| Correct interpretation | Count |
|---|---:|
| A misses C-positive stays | 22/47 |
| A misses B-positive stays | 22/45 |
| B misses C-positive stays | 2/47 |

The previous denominator verification correctly established 22/45. The current wording assigns those misses to the wrong arm. This is an actual persisted reporting defect.

## 4. Final authorization

**HOLD final certification.**

Authorize one strictly bounded reporting correction cycle covering dynamic empirical interpretations, unavailable-CI handling, threshold display precision, R6 attribution, and regression tests for the counterexamples above.

Separately, I confirmed the existing **719/719 pending formulary adjudications** and the **728-row historical atlas**. The v1.7 prerequisite for Pillar 2/3 regeneration remains outstanding.

No expansion of the ten-study analytical design is warranted.

**Audit integrity:** PostgreSQL transactions were read-only. The environment prohibited ordinary temporary files, so pytest used an in-memory temporary fixture. Regeneration and adversarial mutations were performed in memory. No workspace files were modified, including the existing empty v1.7 audit Markdown file.