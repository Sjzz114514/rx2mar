# G-Academician — v1.9 Final Certification Sign-Off Report

**Date:** 2026-12-14  
**Overall verdict — PASS**  
**Final certification — GRANTED**

All four residual v1.8 reporting blockers and the secondary-CI `nan` rendering defect are closed. All seven analytical P0 certifications remain valid.

## 1. Executive certification

| Certification item | Verdict |
|---|---|
| `rx2mar v2.1.2` certified release | **PASS** |
| P0-A — R4 | **PASS retained** |
| P0-B — Ontology | **PASS retained** |
| P0-C — R9 | **PASS retained** |
| P0-D — NR3-3 | **PASS retained** |
| P0-E — NR3-2 | **PASS retained** |
| P0-F — R6 analytical sensitivity | **PASS retained** |
| P0-G — R10 optimizer convergence | **PASS retained** |
| Universal zero-hardcode master scorecards | **PASS within audited scope** |
| Pillar 5 analytical freeze | **PASS** |
| Pillar 5 reporting freeze | **PASS** |
| Pillar 5 combined final freeze | **APPROVED** |
| JAMIA manuscript drafting | **AUTHORIZED** |
| Pillar 2/3 v2.1.2 regeneration | **HOLD** |
| Final publication figures | **HOLD** |

## 2. Independent live verification

| Verification | Result |
|---|---|
| v1.1–v1.8 exact SHA-256 chain | **8/8 matched** |
| v1.9 protocol review | **PASS** |
| Core tests | **21/21 passed** |
| Scorecard mutation tests | **5/5 passed** |
| Combined pytest | **26/26 passed** |
| Previous ten adversarial regression targets | **PASS** |
| Deterministic regeneration | **2/2 byte-identical, twice** |
| Analytical scripts predating v1.7 | **10/10** |
| Analytical CSVs predating v1.7 | **27/27** |
| Package metadata and runtime version | **2.1.2 confirmed** |

### Certified artifact fingerprints

| Artifact | Bytes | SHA-256 |
|---|---:|---|
| `stage1_baseline_reproduction_gates.csv` | 8,552 | `6d32dd6edf9eb7907984300d4d01002167c0d3500e6d7fdfa48c85ea81d4f764` |
| `pillar5_10study_master_drift_scorecard.csv` | 17,099 | `d28f73854b0c73f28846af1075a954b8cf2577096b0e20ad921453a7dcdad41e` |

Both independent regeneration rounds matched the persisted files exactly.

## 3. Independent residual counterexample replay

| Target | Adversarial mutation | Observed response | Verdict |
|---|---|---|---|
| R2 | Patient-disjoint ΔAUROC −0.3572, zero worklist shift and ineligibility | Both tables report divergence | **PASS** |
| R7 | Pooled −0.2276 versus paired 0.0000 | Reports differing contrasts | **PASS** |
| R10 | All three paired CIs unavailable | Explicitly reports unavailable CIs | **PASS** |
| R10 | All three paired contrasts and bounds exactly zero | Reports narrow CIs, maximum absolute log-HR 0.0000 | **PASS** |
| NR3-2 | Identical NWICU cohorts and outcomes, zero classified MIMIC-IV mismatch | Both interpretation and caveat report no discrepancies | **PASS** |

**Residual empirical counterexamples resolved — 5/5 conditions across four studies.**

### Seven-study missing-CI sweep

Independently exercised R4, R5, R2, R7, R6, R9 and R10, individually and collectively, including missing bounds and zero valid draws separately.

| Verification | Result |
|---|---:|
| Studies correctly reporting unavailable CIs | **7/7** |
| Stage-1 literal `nan` occurrences | **0** |
| Master scorecard literal `nan` occurrences | **0** |
| Combined string cells inspected during full sweep | **410** |

A minor grammatical blemish remains in the synthetic R2 divergence and indeterminate branches. Its empirical meaning is correct and it does not affect the persisted scorecards or certification.

## 4. Mandatory downstream gate

Live inspection reconfirmed both outstanding prerequisites.

| Prerequisite | Current status |
|---|---|
| Formulary clinician adjudication | **719/719 `Pending_User_Signoff`** |
| Historical atlas reconciliation | **728/728 `2.1.1_canonical_pre_aggregated`** |

Both prerequisites remain mandatory before Pillar 2/3 v2.1.2 regeneration and final publication figures.

## 5. Final authorization

**I certify `rx2mar v2.1.2` and approve the final analytical and reporting freeze of the Pillar 5 package under protocol v1.9.**

**JAMIA manuscript drafting on the certified Pillar 5 package is authorized immediately.** Final integrated publication figures remain subject to the clinician-adjudication gate.

No further reporting-closure amendment is required under the audited scope.

---

**Audit integrity.** The requested Python interpreter and `PYTHONPATH` were used. All 26 unchanged tests ran with RAM-backed temporary storage. Replays and mutations were conducted entirely in memory. Historical analytical immutability remains supported by timestamp evidence, without an independent prior analytical checksum manifest. No workspace files were modified. This response constitutes the sign-off report.

**FINAL DECISION — PASS · CERTIFICATION GRANTED · PILLAR 5 FROZEN · JAMIA DRAFTING AUTHORIZED.**