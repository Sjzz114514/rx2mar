# FAIL — BLOCKING DEFECTS FOUND

**G-Academician | Unified v2.2 Final Certification Sign-Off Audit**

**Certification withheld.** All three previously demonstrated counterexamples are repaired. However, independent adversarial execution identified two remaining scorecard interpretation defects, including a reproducible false claim about the direction of movement at zero.

The audit was conducted read-only in `G:\LLM study New\rx2mar`. No manuscript artifacts were modified.

## 1. Certification matrix

| Verification track | Verdict | Independent finding |
|---|---|---|
| Immutable protocol chain | **PASS** | 11/11 raw-byte SHA-256 matches |
| P0-01 protocol delimitation | **PASS** | All safeguards and inherited limitations accurately documented |
| P0-01 persisted scorecard | **PARTIAL** | Inherited rules disclosed, requested quantitative qualifications incomplete |
| P0-05 original three counterexamples | **PASS** | All three independently reproduced and repaired |
| P0-05 additional adversarial probes | **FAIL** | Departure from zero misreported, rounding conceals genuine sign reversals |
| Automated regression suite | **PASS** | 28/28 passed |
| Deterministic regeneration | **PASS** | Both CSVs byte-identical across two runs |
| Banned terms and literal `nan` | **PASS** | Zero occurrences across 510 cells |
| NR3-3 repository fidelity | **PASS** | Four files, matching manifest digest, all cited source locations verified |
| Three reporting precision notes | **PASS** | Independently verified |
| P0-02/03/04/06 | **PASS retained** | No regression identified in focused spot-checks |

## 2. Immutable protocol chain — PASS

I computed SHA-256 directly from the raw bytes of every prior protocol file and compared each complete digest against Section 1 of v2.2.

| Version | Bytes | SHA-256 prefix | Result |
|---|---:|---|---|
| v1.1 | 9,954 | `1052eedbc39519df` | PASS |
| v1.2 | 7,094 | `3330abd9a441197f` | PASS |
| v1.3 | 8,131 | `0903772588ab2323` | PASS |
| v1.4 | 13,565 | `9eb89209f603758b` | PASS |
| v1.5 | 6,926 | `560a6300a99efc69` | PASS |
| v1.6 | 3,780 | `bcb90374f859c253` | PASS |
| v1.7 | 5,606 | `c9e4a80a445899be` | PASS |
| v1.8 | 4,315 | `fa3f5732b9eda242` | PASS |
| v1.9 | 4,072 | `f385563fbbe48f36` | PASS |
| v2.0 | 10,937 | `7a7466f17d3fc046` | PASS |
| v2.1 | 11,413 | `0eddf4d78e4ed232` | PASS |

**11/11 complete 64-character digests match.** No protocol-chain omission was detected.

## 3. P0-01 — Temporal sensitivity delimitation

### 3.1 Independent raw-data replay — PASS

I reconstructed the analytical cohorts through a read-only local PostgreSQL transaction and the original NWICU compressed source files.

| Diagnostic | v2.2 claim | Independent replay |
|---|---:|---:|
| MIMIC-IV strict cohort | 7,360 | 7,360 |
| Strict post-exit t0 | 0 | 0 |
| Strict cohort retaining only ED home-medication evidence | 8,447 | 8,447 |
| Additional eligible stays | 1,087 | 1,087 |
| Additional stays with earliest matching note stored after t0 | 1,087 | 1,087 |
| Selected creatinine stored after t0 | 692 | 692 |
| NWICU strict cohort | 8,691 | 8,691 |
| NWICU without principal GI-bleed exclusion | 8,780 | 8,780 |
| Additional current-admission GI-bleed exclusions | 89 | 89 |

**Every requested numerical qualification was reproduced exactly.**

The four MIMIC-IV implemented safeguards are present in [v2_39](scripts/v2_39_replicate_NR3_2_ppi_delirium.py).

- Exit-time restriction at lines 420 and 422.
- PPI infusion window at lines 472–474 and 487.
- As-of prescription route selection at lines 378–388.
- Completed SOFA interval at lines 513–516 and 657.

The NWICU prior-admission restriction and retained principal GI-bleeding exclusion are confirmed at lines 849, 854, 910–913 and 931.

### 3.2 Protocol versus persisted scorecard

The [v2.2 closure protocol](outputs/replication_v2/PREREGISTERED_REPLICATION_PROTOCOL_v2_2_FINAL_CERTIFICATION_CLOSURE.md) accurately distinguishes the implemented safeguards from the retained inherited rules.

The persisted [master scorecard](outputs/replication_v2/pillar5_10study_master_drift_scorecard.csv), NR3-2 row, successfully withdraws unconditional strict-baseline-only language and identifies all inherited rule categories.

However, it does not contain the complete quantitative delimitation requested for **both** artifacts.

| Qualification | Protocol | Persisted NR3-2 |
|---|---|---|
| Targeted temporal-safeguard terminology | Yes | Yes |
| Discharge-note home-medication exclusion | Yes | Yes |
| 1,087 affected stays | Yes | Absent |
| Principal current-admission GI-bleed ICD | Yes | Abbreviated |
| `charttime <= t0` laboratory rule | Yes | Yes |
| 692 selected creatinine results stored after t0 | Yes | Absent |
| NWICU prior-admission comorbidity/psych restriction | Yes | Yes |
| 89 retained GI-bleed exclusions | Yes | Absent |
| Complete `[t0−24h, t0]` infusion interval | Yes | Upper bound only |

The scorecard's qualitative interpretation is substantially corrected. Its stand-alone disclosure remains incomplete under the explicit dual-artifact requirement.

## 4. P0-05 — Dynamic scorecard verification

### 4.1 Automated regression suite — PASS

Executed both requested test modules using Python 3.12.10 and pytest 9.2.0. Temporary CSV operations were redirected to memory, preserving the test bodies and assertions.

```text
tests/test_core.py                 21 passed
tests/test_scorecard_mutation.py    7 passed

28 passed in 2.97s
```

The new `test_v22_strict_diag_counts_and_zero_boundary_distinction` passed.

### 4.2 Deterministic regeneration — PASS

I executed the actual builder twice, intercepting its CSV writes in memory and comparing the resulting bytes directly against disk.

| Artifact | Bytes | Run 1 | Run 2 |
|---|---:|---|---|
| `stage1_baseline_reproduction_gates.csv` | 8,748 | Identical | Identical |
| `pillar5_10study_master_drift_scorecard.csv` | 18,855 | Identical | Identical |

Verified SHA-256 digests:

```text
stage1_baseline_reproduction_gates.csv
8658e3a655f6206e05ffd49e9a8563f84f701e6f1aab16f3c7a503d0605cd3cc

pillar5_10study_master_drift_scorecard.csv
090389f251247338193fb66c3f89acf73de7f1e55dacdd749e43aeac300c24eb
```

Independent cell-level inspection covered all 200 Stage-1 cells and 310 master-scorecard cells.

- Banned-term occurrences — **0**
- Literal `nan` occurrences — **0**

### 4.3 Original and requested additional counterexamples

I independently mutated the builder's input DataFrames and executed `build_scorecards()`.

| Mutation | Observed reporting | Result |
|---|---|---|
| MIMIC strict post-exit = 7 | 7 vs 22 | PASS |
| NWICU strict current-admission dx = 13 | 13 vs 489 | PASS |
| NWICU ICU +0.135 → 0.000 | Reaching exact zero without reversing sign | PASS |
| MIMIC −3.992 → 0.000 | Moderate shift or detected shift, depending on CI, no false reversal | PASS |
| NWICU ICU 0.000 → −0.164 | **Reaching exact zero** | **FAIL** |
| NWICU ICU +0.135 → −0.164 | Near-null sign reversal | PASS |
| Both strict diagnostic counts = 0 | 0 vs 22 and 0 vs 489 | PASS |
| NWICU ICU 0.000 → +0.164 | **Reaching exact zero** | **FAIL** |
| NWICU hospital 0.000 → −0.513 | **Reaching exact zero** | **FAIL** |

### 4.4 Blocking defect A — Departure from zero reported as reaching zero

**Source:** [v2_38_build_master_scorecard.py](scripts/v2_38_build_master_scorecard.py), lines 828–859.

The `_dir_relation()` implementation combines both directions of a zero-boundary transition into the same category.

I executed the following coherent NWICU ICU mutation.

| Input | Value |
|---|---:|
| Author A | 0.000 pp |
| rx2mar C | −0.164 pp |
| C−A | −0.164 pp |
| 95% CI | [−0.400, +0.100] |

The generated interpretation states:

> with at least one endpoint reaching exact zero without reversing sign

The endpoint **starts at zero and moves away from zero**.

Neither of the other primary endpoints reaches zero. I reproduced the same incorrect wording when moving from zero to a positive estimate and when mutating the hospital endpoint.

The correction needs separate `to_zero` and `from_zero` states, or direction-neutral wording that accurately accommodates both.

### 4.5 Blocking defect B — Rounding conceals genuine sign reversals

This additional defect concerns the distinction between exact zero and displayed zero.

The downstream result producer rounds arm risk differences to three decimal places at `v2_39` lines 127, 778 and 787. The paired bootstrap files retain full-precision arm estimates. The scorecard determines direction using the rounded downstream results.

I executed additional mutations with corresponding full-precision paired arm estimates, contrasts and rounded downstream values.

| Full-precision A | Full-precision C | C−A | Generated interpretation | Result |
|---:|---:|---:|---|---|
| +0.135 | 0.0000 | −0.1350 | Reaching exact zero | PASS |
| +0.135 | −0.0004 | −0.1354 | Reaching exact zero without reversing sign | **FAIL** |
| +0.135 | +0.0004 | −0.1346 | Reaching exact zero | **FAIL** |
| +0.135 | −0.1640 | −0.2990 | Near-null sign reversal | PASS |

The second mutation is particularly decisive. The underlying estimate crosses zero, yet the builder explicitly denies a sign reversal.

This defect is independently reproducible even with numerically consistent paired estimates. It is not exposed by the current baseline results or the 28 automated tests.

**P0-05 remains blocking.**

## 5. NR3-3 source-code fidelity — PASS

I inspected all four files in the frozen `gretchensacha/timing-of-vasopressin-initiation` repository and independently recomputed its tree digest using the manifest's hashing convention.

```text
5e78365b9550616ef92030098353200b0eef4f9dafd1d5f7484bef1c608b0a32
```

This matches the immutable provenance manifest.

| Assembly operation | MIMIC-IV Database.R | eICU Databases.R | Result |
|---|---:|---:|---|
| Sepsis inclusion/exclusion | 670 | 1417 | PASS |
| Fluid bolus | 893–901 | 1703–1710 | PASS |
| Fluid balance | 934–937 | 1561–1566 | PASS |
| `akimva` | 1092–1094 | 1969 | PASS |
| Final CSV export | 1210 | 2095 | PASS |

The three active `lrm()` spline-model blocks in `server.R` are present at lines 99–104, 265–270 and 432–437.

Both final CSV exports are implemented. Neither precomputed CSV is distributed in the four-file repository.

Section 2.3 correctly acknowledges the available assembly and modeling code and explicitly bounds the executed replication to the forensic audit.

**The previous NR3-3 reporting blocker is closed.**

## 6. Reporting precision notes — PASS

### 6.1 Formulary atlas

| Verification | Independent result |
|---|---:|
| Unique canonical tokens | 708 |
| Atlas `precision_tier` column | Absent |
| Mismatched denominator cells | 0 |
| Tier 1 | 161 |
| Tier 2 | 109 |
| Tier 3 | 438 |
| Correct Tier 3 labels in scanner | 438 |
| Correct Tier 3 labels in bilingual precision column | 438 |
| Correct Tier 3 labels in JSON | 438 |

The protocol accurately describes the atlas schema and precision-tier distribution.

### 6.2 Half-open formulary window

Verified directly in `v2_20` lines 106–107, 128–129 and 150–151, and `v2_40` lines 70–71, 79 and 91–92.

The exposure window is correctly documented as **`[-6h, +24h)`**.

### 6.3 Creatinine tie groups and historical execution times

The independent read-only reconstruction produced:

| Quantity | Result |
|---|---:|
| Unique analytical `(stay_id, t0)` pairs | 21,250 |
| Distinct conflicting `(stay_id, charttime)` groups | **18** |
| Conflicting `(stay_id, t0, charttime)` groups | 21 |

The distinction arises because some conflicting laboratory timestamps fall within multiple analytical baseline windows.

The protocol's stated count of 18 is correct for its specified grouping. The deterministic secondary ordering by descending `labevent_id` is present.

The historical 137-group candidate query and 772.3-second console duration were not independently reconstructed. Their treatment as historical, uncertified provenance is appropriate.

## 7. Previously certified tracks

No regression was identified in the focused checks.

- **P0-02** — Runtime ontology and nine specified version artifacts agree on `2.1.2`.
- **P0-03** — Precision denominators independently reproduce 161/109/438.
- **P0-04** — Canonical token digest matches the configuration and attestation manifest. Formal countersignature remains transparently pending.
- **P0-06** — All 132 persisted bootstrap records report 1,000 valid draws. All 44 arm/contrast triplets satisfy their arithmetic identities.

The complete stochastic bootstrap was not rerun during this focused audit.

## 8. Mandatory closure before certification

| Priority | Required correction |
|---|---|
| **P0-05A** | Distinguish arrival at zero from departure from zero in generated interpretations. |
| **P0-05B** | Derive direction from full-precision paired arm estimates before display rounding. Add regression tests for ±0.0004 and zero-origin transitions. |
| **P0-01 reporting** | Include the 1,087, 692 and 89 affected-stay qualifications and complete infusion window in the persisted NR3-2 caveat. |
| Protocol integrity | Preserve the existing immutable chain and document corrections additively. |

## Final sign-off

**FAIL — BLOCKING DEFECTS FOUND**

The numerical reproducibility evidence remains strong. The original three v2.1 scorecard counterexamples have been repaired, the NR3-3 repository description is accurate, and all three reporting precision notes are closed.

Nevertheless, the builder still generates demonstrably false scientific interpretations under coherent adversarial inputs. The requested zero-contradiction certification standard has not been satisfied.

**Unified v2.2 certification is withheld.**