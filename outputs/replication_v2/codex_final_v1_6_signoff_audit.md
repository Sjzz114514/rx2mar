# G-Academician independent sign-off audit — v1.6

## **VERDICT — FAIL**

The ontology closure passes, the albumin leakage correction is confirmed, and all four original scorecard mutation counterexamples are resolved. However, independent live verification identified **three residual certification blockers**.

## Executive Decision

| Decision | Verdict |
|---|---|
| Release rx2mar v2.1.2 | **NO** |
| Certify P0-A through P0-G closed | **NO** |
| Certify zero-hardcode & mutation-tested master scorecards | **FAIL** |
| Freeze Pillar 5 analytical package | **NO** |
| Proceed to Pillar 2/3 v2.1.2 regeneration, final publication figures, and JAMIA (IF 7.1) manuscript drafting | **HOLD** — provisional drafting permissible |

## 1. Independent verification

| Verification | Result |
|---|---|
| Protocol SHA-256 chain | **5/5 matched** |
| `tests/test_core.py` | **21/21 passed** |
| `tests/test_scorecard_mutation.py` | **2/2 passed** |
| Live Levenshtein ≤2 vocabulary scan | **22,664 strings, zero missed matches** |
| Six placebo typos | **27 administered events and one prescription correctly classified** |
| Three therapeutic negative controls | **PASS** |
| NR3-3 albuminemar | **0/14,823 leaks, 10,893 distinct eMAR IDs** |
| Both NR3-3 CSVs | Byte-identical regeneration |
| R9 population scope | **32/32 rows correct** |
| R10 strict-common bootstrap | **991/1,000 accepted draws fully converged** |
| Both master scorecards | Byte-identical regeneration |
| Four original mutation counterexamples | **4/4 resolved** |
| All seven bootstrap text mutations | **7/7 passed** |
| R6 denominator alignment | **22/47 Arm C-positive and 22/45 Arm B-positive confirmed** |

## 2. Residual certification blockers

### P0-D — Epinephrine exclusion targets the wrong item ID

**Evidence:** `scripts/v2_34_audit_NR3_other2.py:432`, compared with `MIMIC-IV Database.R:127–133`.

Live PostgreSQL results within the vasopressin cohort:

| Item ID | Label | Rate unit | Rows |
|---|---|---|---:|
| 221289 | Epinephrine | mcg/kg/min | 21,873 |
| 229617 | Epinephrine. | NULL | 199 |

The submitted exclusion removes zero records. The author's label-based restriction excludes all 199 missing-rate records.

**Five of 5,479 admissions retain incorrect vasoactive-start times**, differing by 1–52 minutes.

My corrected in-memory replay produced byte-identical aggregate CSVs. Scientific conclusions remain unchanged. Exact author fidelity remains uncertified.

### P0-G — R10 convergence checking silently fails

**Evidence:** `scripts/v2_37_replicate_R10_cef_ppi_qtc.py:641–646`.

Installed statsmodels 0.14.6 returns `PHRegResults` without either convergence attribute being checked. The implementation defaults missing attributes to `True`.

I instrumented the underlying optimizer and replayed all 1,000 strict-common draws.

- **13 nonconverged Newton fits across nine accepted draws.**
- A second replay exposing actual optimizer convergence successfully recovered all 1,000 draws through BFGS fallback.

| R10 strict-common C−A log-HR | Estimate | 95% CI |
|---|---:|---:|
| Submitted | −0.0244 | [−0.2131, +0.1509] |
| Convergence-enforced replay | −0.0244 | [−0.2149, +0.1471] |

The scientific interpretation remains unchanged. The submitted convergence guarantee fails.

The live strict-common intersection also contains **1,416 admissions across 1,252 patients**, correcting the prior audit's 1,403-admission figure.

### Master scorecards — One new hardcoded empirical assertion

**Evidence:** `scripts/v2_38_build_master_scorecard.py:299`.

Independent mutation replay demonstrated:

| Mutated patient count | Calculated deviation |
|---|---:|
| Base+FuECG = 4,800 | −14.2% |
| ≥24h overlap = 4,400 | −21.3% |

The builder still emits:

> `>25% subject-level sample deviation explicitly adjudicated`

Both deviations are below 25%. The builder's internal verification accepts this contradiction.

The current unmutated numerical results are correct. Universal zero-hardcode certification remains unavailable.

## 3. Final P0 closure matrix

| Blocker | Verdict |
|---|---|
| P0-A — R4 | **PASS retained** |
| P0-B — Ontology | **PASS** |
| P0-C — R9 | **PASS** |
| P0-D — NR3-3 | **PARTIAL** |
| P0-E — NR3-2 | **PASS retained** |
| P0-F — R6 | **PASS** |
| P0-G — R10 | **FAIL — convergence enforcement** |
| Master scorecards | **FAIL — residual hardcoded assertion** |

## Final recommendation

Authorize one strictly bounded correction cycle covering the actual epinephrine item ID, underlying optimizer convergence enforcement, and dynamic R10 deviation wording.

Retain the ten-study analytical design and existing scientific conclusions. No expansion of scope is warranted.

**Audit integrity:** PostgreSQL transactions were read-only. Pytest temporary files, CSV regeneration, mutations and corrective replays were handled in memory. No workspace files were modified.