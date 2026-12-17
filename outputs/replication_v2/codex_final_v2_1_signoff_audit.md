# FAIL — BLOCKING DEFECTS FOUND

**G-Academician | Unified v2.1 Re-Certification Sign-Off Audit**

**Certification withheld.** The release demonstrates substantial improvement. All 10 immutable protocol hashes match, all 27 automated tests pass, both scorecards regenerate byte-for-byte, and independent raw-data replay reproduces all nine downstream result rows exactly.

However, independent execution identified residual temporal eligibility defects, newly demonstrated scorecard reporting failures, and an inaccurate statement about the NR3-3 source repository.

The audit was conducted read-only in `G:\LLM study New\rx2mar`. No manuscript artifacts were modified.

## 1. Certification matrix

| Verification track | Verdict | Independent finding |
|---|---|---|
| Immutable v1.1–v2.0 protocol chain | **PASS** | 10/10 complete SHA-256 matches |
| v2.1 numerical fidelity | **PARTIAL** | Reported effect estimates and intervals match. Some execution claims lack independently reproducible provenance |
| Pillar 5 taxonomy | **PASS** | 5 direct + 3 source-informed + 2 forensic |
| NR3-3 feasibility description | **FAIL** | Repository contains the supposedly missing intermediate assembly code |
| P0-01 temporal causality | **FAIL** | Four specified MIMIC guards implemented, but future-dependent eligibility remains |
| P0-02 unified version metadata | **PASS** | Runtime and all nine specified artifacts agree on 2.1.2 |
| P0-03 formulary denominators | **PASS** | 161 / 109 / 438 independently reproduced |
| P0-04 snapshot and attestation | **PASS** | Live 728-token replay byte-identical, exact 9 + 11 exclusions, transparent pending countersignature |
| P0-05 scorecard mutations | **FAIL** | Original four defects repaired, additional counterexamples remain |
| P0-06 deterministic replay | **PASS** | All nine downstream rows and 132 paired point estimates reproduced exactly |
| Automated regression suite | **PASS** | 27/27 passed |
| Deterministic scorecard regeneration | **PASS** | Both CSVs reproduced byte-for-byte |

---

## 2. P0-01 — Residual temporal eligibility defects

**Verdict: FAIL**

### 2.1 All requested persisted diagnostics reproduced

Independent extraction from the local MIMIC-IV PostgreSQL database reproduced the following results.

| MIMIC-IV arm | Analysis N | PPI | FAM | `n_t0_after_exit` |
|---|---:|---:|---:|---:|
| A author | 11,885 | 4,516 | 7,369 | 22 |
| A era-guarded | 7,370 | 3,211 | 4,159 | 11 |
| B clean eMAR | 7,254 | 3,187 | 4,067 | 5 |
| C rx2mar | 7,359 | 3,207 | 4,152 | 0 |
| C strict | 7,360 | 3,208 | 4,152 | 0 |
| D orders | 8,667 | 3,509 | 5,158 | 0 |

Independent extraction from the NWICU compressed source files also reproduced all three arms.

| NWICU arm | Analysis N | PPI | FAM | `n_curr_adm_dx_used` |
|---|---:|---:|---:|---:|
| A author | 8,603 | 6,282 | 2,321 | 489 |
| C applied-only | 8,643 | 6,313 | 2,330 | 490 |
| C strict prior-dx | 8,691 | 6,342 | 2,349 | 0 |

All nine persisted diagnostic values match.

### 2.2 Specified strict-arm safeguards

I inspected [v2_39_replicate_NR3_2_ppi_delirium.py](scripts/v2_39_replicate_NR3_2_ppi_delirium.py) and executed its cohort and estimator logic against the source data.

| Safeguard | Source lines | Result |
|---|---|---|
| eMAR time ≤ exit | 420 | PASS |
| ICU input time ≤ exit | 422 | PASS |
| PPI exclusion `[t0−24h, t0]` | 472–474, 487 | PASS |
| Prescription start ≤ eMAR chart time | 378–388 | PASS |
| Completed SOFA interval | 513–516, 657 | PASS |
| NWICU prior-admission diagnosis selection | 854, 910–913 | PASS |
| NWICU psychiatric exclusion using prior diagnoses | 910, 931 | PASS |

The independent NWICU reconstruction found zero discrepancies in the strict dementia, alcohol and liver covariates. It found zero included stays meeting the prior psychiatric exclusion.

### 2.3 Blocking defect — MIMIC-IV discharge-note eligibility

**Source:** `v2_39`, lines 278–301 and 458.

All MIMIC-IV arms share the home-medication exclusion assembled from ED medication reconciliation and discharge notes.

The strict arm continues to use the discharge-note component without validating its availability at treatment initiation.

I executed a controlled counterfactual reconstruction that retained every other strict-arm rule and removed only the discharge-note contribution to home-medication eligibility.

| Reconstruction | N |
|---|---:|
| Persisted strict arm | 7,360 |
| Strict arm retaining ED reconciliation but excluding discharge-note evidence | 8,447 |
| **Additional eligible stays** | **1,087** |
| Additional stays with treatment before discharge | 1,087 |
| Additional stays whose earliest matching discharge note was stored after t0 | **1,087** |

This establishes an actual eligibility dependency on documentation recorded after treatment initiation.

The medication history may describe genuine pre-admission use. Such retrospective reconstruction requires explicit qualification. The current unconditional **strict baseline-only** representation is unsupported.

### 2.4 Blocking defect — NWICU current-admission GI bleeding exclusions

**Source:** `v2_39`, lines 849, 931 and 989.

The prior-only psychiatric and comorbidity rules are implemented correctly. However, the strict arm continues to exclude current-admission principal GI bleeding diagnoses.

I removed only that exclusion in a diagnostic replay.

| Reconstruction | N |
|---|---:|
| Persisted strict prior-dx arm | 8,691 |
| Same arm without current-admission GI bleeding exclusion | 8,780 |
| **Additional eligible stays** | **89** |

All 89 newly eligible stays belonged to the current-admission GI bleeding exclusion set.

Furthermore, line 989 assigns the strict-arm diagnostic flag directly:

```python
coh["has_curr_adm_dx"] = False if strict_prior_dx else ...
```

Consequently, the reported zero measures the selected comorbidity pathway. It cannot establish that current-admission diagnoses have no influence on overall eligibility.

The same general concern applies to the MIMIC-IV principal-diagnosis exclusion at lines 312–318 and 458.

### 2.5 Additional laboratory availability qualification

The independent replay identified **692 strict-arm stays** whose selected creatinine result had `storetime > t0`.

The selection uses `charttime <= t0`, with a deterministic secondary ordering. This establishes an event-time definition of baseline. Availability of the laboratory result at the treatment decision remains unverified for those stays.

### 2.6 Strict-arm estimates and bootstrap results

The numerical results themselves are reproducible.

| Strict-arm outcome | Independent replay | Persisted | Result |
|---|---:|---:|---|
| MIMIC-IV OW RD | −3.578 pp | −3.578 pp | PASS |
| MIMIC-IV OW OR | 0.8366 | 0.8366 | PASS |
| MIMIC-IV IPTW OR | 0.8614 | 0.8614 | PASS |
| MIMIC-IV negative-control OR | 1.0525 | 1.0525 | PASS |
| NWICU ICU OW RD | −0.004 pp | −0.004 pp | PASS |
| NWICU ICU OW OR | 0.9992 | 0.9992 | PASS |
| NWICU hospital OW RD | −0.731 pp | −0.731 pp | PASS |
| NWICU hospital OW OR | 0.9031 | 0.9031 | PASS |

All three newly introduced paired bootstrap scopes contain the required persisted draw counts.

| Paired contrast | Estimate | 95% CI | Valid/requested |
|---|---:|---:|---:|
| MIMIC C strict − C, RD | +0.1657 | [+0.0227, +0.3099] | 1,000/1,000 |
| MIMIC C strict − C, ΔlogOR | +0.0084 | [+0.0012, +0.0156] | 1,000/1,000 |
| MIMIC C strict − author A, RD | +0.4140 | [−1.0961, +1.7974] | 1,000/1,000 |
| MIMIC C strict − author A, ΔlogOR | +0.0312 | [−0.0427, +0.1020] | 1,000/1,000 |
| NWICU strict − A, ICU RD | −0.1392 | [−0.4963, +0.2328] | 1,000/1,000 |
| NWICU strict − A, hospital RD | −0.0428 | [−0.4939, +0.4210] | 1,000/1,000 |

All RD values are percentage points. Every reported failure count is zero. All additional IPTW and log-OR contrasts also passed the persisted arithmetic checks.

**P0-01 remains blocking because the temporal interpretation exceeds the safeguards actually implemented.**

---

## 3. P0-02 — Unified release metadata

**Verdict: PASS**

The requested runtime instantiation succeeded using `E:\softwares\python\python.exe`.

```python
DrugOntologyV2.from_file(
    "configs/drug_ontology_v2.json"
).version
```

Returned value:

```text
2.1.2
```

| Artifact | Verified version |
|---|---|
| `pyproject.toml` | 2.1.2 |
| `src/rx2mar/__init__.py` | 2.1.2 |
| `README.md` | 2.1.2 |
| `configs/drug_ontology_v2.json` | 2.1.2 |
| `configs/formulary_atc_dualtrack_v21.json` | 2.1.2 |
| `configs/clinician_formulary_signoff_v212.json` | 2.1.2 |
| `outputs/warehouse_v2/mimic4_v2_meta.json` | 2.1.2 |
| `outputs/warehouse_v2/nwicu_v2_meta.json` | 2.1.2 |
| `outputs/tables_v2/pillar4_qba_meta.json` | 2.1.2 |

The Pillar 4 generation script also declares `build_version = 2.1.2` at line 226. Its persisted metadata confirms the reported elapsed time of 362.5 seconds.

Direct Parquet metadata inspection reconfirmed warehouse dimensions.

| Warehouse | Rows | Columns |
|---|---:|---:|
| MIMIC-IV | 298,008 | 293 |
| NWICU | 56,492 | 224 |

**P0-02 is closed.**

---

## 4. P0-03 and P0-04 — Formulary and attestation

### 4.1 Live baseline reconstruction

**Verdict: PASS**

I independently executed the live pre-L1 extraction using a read-only PostgreSQL materialized query in place of temporary-table creation.

The 152,394 High-eMAR admissions agreed exactly with the `adm_yr_lo >= 2017` criterion.

| Check | Verified result |
|---|---:|
| Persisted pre-L1 unique tokens | 728 |
| Independently reconstructed tokens | 728 |
| Matching token and patient-count pairs | 728 |
| Live snapshot serialized bytes | **Identical** |
| Archived tokens | 719 |
| Current tokens | 708 |
| Ledger unique rows | 20 |
| Unexplained additions or removals | 0 |

### 4.2 Exact set subtraction

The [reconciliation ledger](outputs/tables_v2/table_s_formulary_v212_reconciliation_ledger.csv) agrees exactly with both independently computed differences.

**728 → 719 — nine exclusions**

```text
adenosine_liver_flush
citrate_dextrose_3_crrt
crrt
gt_flush
heparin_dwell
heparin_flush
heparin_left_ventricle
sodium_chloride_0_9_flush
sodium_chloride_0_9_flush_for_crrt
```

**719 → 708 — eleven exclusions**

```text
acd-a_citrate
acetaminophen/placebo
amnioinfusion
gastric_meds
insulin_pump
inv-acetaminophen
inv-thiamine
prismasate
sodium_citrate_4
thiamine_or_placebo
vancomycin_pharmacy_to_dose
```

Every ledger patient count matches the independently reconstructed baseline.

Oxytocin was reconfirmed at 4,495 patients and 0.00% L1 exclusion, compared with the archived 4,477 patients and 1.98% exclusion.

### 4.3 Precision denominators

I independently recomputed `min(m4_n_pat_rx_act, m4_n_pat_admin)` for every drug.

| Precision classification | Independently verified |
|---|---:|
| Any-exposure patients ≥50 | 708 |
| Tier 1, minimum denominator ≥1,068 | 161 |
| Tier 2, minimum denominator 385–1,067 | 109 |
| Tier 3, minimum denominator <385 | 438 |
| Tier 3 subset below 50 | 145 |
| Tier 3 subset 50–384 | 293 |
| Single-route configuration entries | 467 |

The scanner, atlas, bilingual adjudication and configuration have identical canonical token sets. The 270-drug subset is exact.

| Artifact | Old label occurrences | New label occurrences |
|---|---:|---:|
| Five-layer scanner | 0 | 438 |
| Adjudicated atlas | 0 | 0 |
| Bilingual 708-drug table | 0 | 438 |
| Formulary JSON | 0 | 438 |

**Reporting qualification:** The atlas has no `precision_tier` column. Its denominators agree exactly, and the obsolete label is absent. The v2.1 statement that the new label was installed in that particular CSV is technically inaccurate.

The JSON field `n_drugs_tier3_lt385_min_den` equals 438.

**P0-03 is closed.**

### 4.4 SHA-256-bound review attestation

Independent hashing of the sorted, newline-separated canonical tokens produced:

```text
bb3969e66691a37f8fc1c85540792ee01e60f33cc7b5823cdf4b4a9a63d978b7
```

The digest matches the attestation manifest, formulary configuration and v2.1 protocol.

I additionally executed two in-memory adversarial tests against `v2_40`.

| Mutation | Actual result |
|---|---|
| Replace manifest status with `AUDIT_PROBE` | Propagated to all 708 rows, all 270 subset rows and all 708 configuration entries |
| Replace manifest SHA-256 with an invalid digest | Rejected by assertion |

Persisted status:

```text
Clinician_Reviewed_Session_Attested_v2.1.2
```

Formal signature status:

```text
Pending_Manuscript_Submission_Countersignature
```

The artifact transparently distinguishes session attestation from formal external countersignature. Independent authentication of the clinician's identity or an external signature remains outside the demonstrated evidence.

**P0-04 is closed under the revised transparent-attestation standard.**

---

## 5. P0-05 — Adversarial scorecard testing

**Verdict: FAIL**

### 5.1 Original counterexamples

I independently mutated the builder's in-memory CSV inputs and executed [v2_38_build_master_scorecard.py](scripts/v2_38_build_master_scorecard.py).

| Mutation | Observed result | Verdict |
|---|---|---|
| D crude RD = −7.500 | Increases in magnitude | PASS |
| D crude RD = +4.787 | Reverses sign | PASS |
| NWICU ICU +0.135 → −0.164 | Sign reversal recognized | PASS |
| NWICU B = 500 | MIMIC 1,000, NWICU 500 | PASS |
| MIMIC C sign flip | Directional stability withdrawn | PASS |
| NWICU hospital sign flip | Directional stability withdrawn | PASS |
| Missing strict-arm CIs | CI unavailable, zero literal `nan` | PASS |
| Strict-arm valid draws = 0 | CI unavailable | PASS |
| NWICU ICU B = 713, hospital B = 431 | Both independently displayed correctly | PASS |
| Missing MIMIC primary CIs | Indeterminate | PASS |
| Missing NWICU primary CIs | Indeterminate | PASS |
| Missing negative-control A or C OR | Zero literal `nan` | PASS |
| All ten banned terms injected individually | All rejected | PASS |
| Literal `nan` injected | Rejected | PASS |

The four original counterexamples are repaired.

### 5.2 Newly demonstrated blocking counterexamples

The strict-arm diagnostic claims are hardcoded at lines 937 and 939.

| Independent input mutation | Generated scorecard | Verdict |
|---|---|---|
| MIMIC strict `n_t0_after_exit = 7` | Still reports **0 post-exit t0** | **FAIL** |
| NWICU strict `n_curr_adm_dx_used = 13` | Still reports **0 current-admission dx stays** | **FAIL** |
| NWICU ICU A = +0.135, C = 0.000, paired difference = −0.135 | Reports a near-null **sign reversal** | **FAIL** |

The first two mutations directly challenge the principal temporal safety assurances introduced by v2.1. The builder loads both strict-arm result rows at lines 201 and 215 but does not use their diagnostic counts in the generated caveat.

The third mutation includes consistent changes to the arm estimates and paired contrast. Moving from a positive estimate to exactly zero does not constitute a sign reversal.

These are executed counterexamples. The baseline inputs happen to contain zeros, so deterministic regeneration does not expose the first two defects.

### 5.3 Regression suite

The complete requested test suite was executed with the read-only in-memory temporary-directory adaptation. Test bodies and assertions were unchanged.

```text
...........................
27 passed in 2.74s
```

### 5.4 Byte-identical regeneration

Both tables were generated twice in memory and compared directly against the persisted bytes.

| Artifact | Bytes | Result |
|---|---:|---|
| `stage1_baseline_reproduction_gates.csv` | 8,748 | **Byte-identical** |
| `pillar5_10study_master_drift_scorecard.csv` | 18,676 | **Byte-identical** |

Verified SHA-256 digests:

```text
stage1_baseline_reproduction_gates.csv
8658e3a655f6206e05ffd49e9a8563f84f701e6f1aab16f3c7a503d0605cd3cc

pillar5_10study_master_drift_scorecard.csv
53893807011975de936b4a94bd941b7bb845d7cb14a3b21df9424ba5e5048f17
```

**P0-05 remains blocking because independent mutations still generate false scientific reporting.**

---

## 6. P0-06 — Deterministic replay and floating-point precision

**Verdict: PASS**

### 6.1 Deterministic SQL ordering

The creatinine selection at `v2_39:563` contains the required ordering.

```sql
ORDER BY b.stay_id, b.t0,
         l.charttime DESC, l.labevent_id DESC
```

The prescription route lookup also uses deterministic sorting at line 378.

The current analytical union contains 18 conflicting creatinine stay/timestamp groups within the actual 24-hour baseline windows. The historical figure of 137 conflicting groups across candidate stays is documented in the previous audit, but its exact original candidate-query definition was unavailable for independent reconstruction. I therefore cannot separately certify that historical count.

### 6.2 Independent raw-data replay

The MIMIC-IV replay used a read-only PostgreSQL transaction with a materialized query replacing the script's temporary-table operations. The original statistical estimators were executed.

The NWICU replay used the original local compressed source files.

| Replay component | Independent result |
|---|---|
| MIMIC-IV unique `(stay_id, t0)` pairs | 21,250 |
| MIMIC-IV downstream result rows | 6/6 byte-identical |
| NWICU downstream result rows | 3/3 byte-identical |
| MIMIC-IV paired point-estimate cells | 96/96 exact |
| NWICU paired point-estimate cells | 36/36 exact |
| Maximum point-estimate discrepancy | **0.0** |

Selected MIMIC-IV estimates:

| Estimate | Independent replay | Persisted |
|---|---:|---:|
| Author A OW RD | −3.992 | −3.992 |
| C rx2mar OW RD | −3.744 | −3.744 |
| C strict OW RD | −3.578 | −3.578 |
| C rx2mar IPTW OR | 0.8524 | 0.8524 |
| Era guard − A | +0.2559 | +0.2559 |
| C − A | +0.2483 | +0.2483 |
| C − A era | −0.0076 | −0.0076 |
| C − B | −0.1677 | −0.1677 |
| C − D union | −0.2313 | −0.2313 |
| C − D common | +0.4592 | +0.4592 |

The frozen author-source digest also reproduced after excluding generated bytecode.

```text
46 files
894746ebda28534f6fb85942fd4fb7aa92e6f03833495f37ddfe6900d076b527
```

### 6.3 All 44 contrast-subtraction identities

I independently evaluated the requested condition for every scope and metric.

```python
abs((e2 - e1) - ed) < 1e-12
```

| Database | Contrasts | Maximum absolute error | Passed |
|---|---:|---:|---:|
| MIMIC-IV | 32 | 8.881784197001252e−16 | 32/32 |
| NWICU | 12 | 1.1102230246251565e−16 | 12/12 |
| **Total** | **44** | **<1e−12** | **44/44** |

With round-trip floating-point parsing, both maximum errors equal exactly zero.

### 6.4 Persisted bootstrap integrity

| Database | Scopes | CSV rows | Valid/requested | Failed |
|---|---:|---:|---:|---:|
| MIMIC-IV | 8 | 96 | 8,000/8,000 | 0 |
| NWICU | 3 | 36 | 3,000/3,000 | 0 |
| **Total** | **11** | **132** | **11,000/11,000** | **0** |

All 132 persisted estimates and confidence intervals are finite, with ordered interval bounds.

I independently replayed the point estimators and checked persisted bootstrap counts and intervals. I did not rerun all 11,000 stochastic resamples. The reported historical `772.3s` execution time was also unavailable in a separate persisted runtime artifact.

**P0-06 is closed.** The numerical replay discrepancy and contrast-precision defect from v2.0 have been resolved.

---

## 7. Immutable protocol chain and v2.1 reporting fidelity

### 7.1 Protocol hashes

All ten prior protocol files were read as raw bytes and hashed independently. Complete 64-character SHA-256 values were compared with the registry in the [v2.1 closure addendum](outputs/replication_v2/PREREGISTERED_REPLICATION_PROTOCOL_v2_1_CERTIFICATION_CLOSURE.md).

| Version | Computed SHA-256 prefix | Result |
|---|---|---|
| v1.1 | `1052eedbc39519df` | PASS |
| v1.2 | `3330abd9a441197f` | PASS |
| v1.3 | `0903772588ab2323` | PASS |
| v1.4 | `9eb89209f603758b` | PASS |
| v1.5 | `560a6300a99efc69` | PASS |
| v1.6 | `bcb90374f859c253` | PASS |
| v1.7 | `c9e4a80a445899be` | PASS |
| v1.8 | `fa3f5732b9eda242` | PASS |
| v1.9 | `f385563fbbe48f36` | PASS |
| v2.0 | `7a7466f17d3fc046` | PASS |

**Computed v2.1 closure SHA-256**

```text
0eddf4d78e4ed232e99268e64ad45b7c444fb39277a3a6ce8b1e1f8a0c784714
```

### 7.2 Pillar 5 taxonomy

The persisted `reproduction_tier` column supports the revised classification.

| Classification | Studies | Count |
|---|---|---:|
| Direct executable / cohort replay | R4, R2, R7, R9, NR3-2 | 5 |
| Source-informed / reconstructed | R5, R6, R10 | 3 |
| Forensic | NR3-1, NR3-3 | 2 |

All ten identifiers and PMCIDs agree with Section 3.

**Taxonomy correction passes.**

### 7.3 NR3-3 repository description remains inaccurate

**Verdict: FAIL**

The frozen NR3-3 repository contains four files.

- `MIMIC-IV Database.R`
- `eICU Databases.R`
- `Vasopressin_Timing_Shiny_App/server.R`
- `Vasopressin_Timing_Shiny_App/ui.R`

Its independently computed source-tree digest matches the frozen provenance manifest.

The following v2.1 claims are correct.

- `server.R:3` loads `rms`.
- Lines 9 and 13 load the two locally generated final datasets.
- Lines 99, 265 and 432 invoke active `lrm()` spline models.
- Neither final CSV is bundled.

However, v2.1 Section 3, line 70 additionally states that the intermediate assembly pipeline mapping extraction outputs to four named variables is absent.

**That statement is demonstrably false.**

| Assembly operation | MIMIC-IV Database.R | eICU Databases.R |
|---|---|---|
| `include_exclude_sepsis3nomapbosch` | 670 | 1417 |
| Fluid bolus construction | 893–901 | 1703–1710 |
| Fluid balance construction | 934–937 | 1561–1566 |
| `akimva` construction | 1092–1094 | 1969 |
| Final variable assembly | 1021–1156 | 1881–2027 |
| Final CSV export | **1210** | **2095** |

The actual export operations include:

```r
write.csv(mimicfinaldf,
          file = "~/MIMIC-IV Data/MIMIC-IV_finaldf.csv",
          row.names = FALSE)
```

```r
write.csv(finaldf,
          file = "~/eICU Data/eICU_finaldf.csv",
          row.names = FALSE)
```

Availability of these scripts does not establish successful end-to-end reproduction. It does establish that the stated absence of assembly code cannot justify the forensic-only classification.

The forensic scope may be retained as an explicitly bounded analytical decision, with accurate disclosure of unexecuted downstream reconstruction and remaining dependencies.

---

## 8. Mandatory closure before certification

| Priority | Required correction |
|---|---|
| **P0-01** | Resolve or explicitly delimit retrospective discharge-note eligibility, current-admission GI bleeding exclusions and laboratory availability. Regenerate affected comparisons if the analytical definition changes. |
| **P0-05** | Derive both strict-arm diagnostic counts from persisted inputs. Distinguish reaching zero from crossing zero. Add regression tests for all three newly demonstrated mutations. |
| **Reporting blocker** | Correct the NR3-3 assembly-pipeline statement using the actual R source and preserve the distinction between available code and executed replication. |
| Reporting precision | Clarify the atlas schema, half-open +24-hour formulary window and provenance of historical execution and tie-group counts. |
| Protocol integrity | Preserve the existing chain and document corrections in a subsequent additive amendment. |

## Final sign-off

**FAIL — BLOCKING DEFECTS FOUND**

Four of the six original P0 tracks are closed under the revised certification criteria. P0-01 and P0-05 remain open. The NR3-3 reporting correction also remains incomplete.

The numerical reproducibility evidence is strong. The remaining defects concern the validity of strict temporal eligibility claims, the reliability of dynamically generated scientific statements, and the accuracy of source-code feasibility reporting.

**Unified v2.1 certification is withheld.**