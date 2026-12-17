# PASS — UNIFIED v2.3 CERTIFIED

**G-Academician | Final Certification Sign-Off Audit**

All three remaining micro-items from the v2.2 audit are independently verified and closed. **No blocking defects were found.**

The audit was executed directly against `G:\LLM study New\rx2mar` in read-only mode. No manuscript artifacts were modified.

## 1. Certification matrix

| Verification track | Result | Independent evidence |
|---|---|---|
| Immutable protocol chain | **PASS** | 12/12 complete SHA-256 matches |
| P0-01 quantitative qualifications | **PASS** | 7/7 values reproduced from source data |
| P0-01 persisted disclosure | **PASS** | Complete window and all three qualifications |
| P0-01 dynamic propagation | **PASS** | 3/3 independent mutations |
| P0-05A zero transitions | **PASS** | Arrival, departure, simultaneous transitions and unchanged zero |
| P0-05B full-precision direction | **PASS** | Both ±0.0004 counterexamples resolved |
| Automated regression suite | **PASS** | 29/29 passed |
| Independent direction probes | **PASS** | 21/21 scenarios passed |
| Deterministic regeneration | **PASS** | Both CSVs byte-identical across two runs |
| Banned terms and literal `nan` | **PASS** | Zero occurrences across 510 cells |

## 2. Immutable protocol chain — PASS

Computed SHA-256 directly from raw file bytes and compared every complete 64-character digest against the v2.3 registry.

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
| v2.2 | 8,587 | `f40349ed358109ce` | PASS |

**12/12 complete digests match.** No missing prior protocol was identified.

## 3. P0-01 — Stand-alone quantitative disclosure

### Source-data replay

I executed `scripts/v2_39b_nr32_temporal_qualifications.py` against local MIMIC-IV PostgreSQL and NWICU compressed source files. To preserve read-only execution, the temporary SQL table was replaced in memory with an equivalent query using the same cohort rows.

| Diagnostic | Persisted | Reproduced | Result |
|---|---:|---:|---|
| MIMIC-IV strict | 7,360 | 7,360 | PASS |
| MIMIC-IV ED-only | 8,447 | 8,447 | PASS |
| Discharge-note exclusions | 1,087 | 1,087 | PASS |
| Creatinine storetime > t0 | 692 | 692 | PASS |
| NWICU strict | 8,691 | 8,691 | PASS |
| NWICU without GI-bleed exclusion | 8,780 | 8,780 | PASS |
| Current-admission GI-bleed exclusions | 89 | 89 | PASS |

The regenerated qualification CSV was **byte-identical** to the persisted 174-byte artifact.

### Persisted scorecard and mutation verification

The `NR3-2` `key_caveat` contains all required disclosures.

| Required disclosure | Persisted | Independent mutation |
|---|---|---|
| `[t0-24h, t0]` | Present | Preserved |
| `[1,087 stays]` | Present | `[1,234 stays]` |
| `[692 scr storetime>t0]` | Present | `[321 scr storetime>t0]` |
| `[89 stays]` | Present | `[76 stays]` |

Each mutation changed only its corresponding qualification in the generated caveat.

**P0-01 is closed.**

## 4. P0-05A/B — Independent adversarial execution

I independently mutated paired-bootstrap estimates, corresponding contrasts, confidence intervals and rounded downstream CSV values, then executed the actual scorecard builder.

| Full-precision mutation | Observed interpretation | Result |
|---|---|---|
| +0.135 → −0.0004 | near-null sign reversal | PASS |
| +0.135 → +0.0004 | directionally stable | PASS |
| +0.135 → 0.0000 | reaching exact zero without reversing sign | PASS |
| 0.0000 → −0.1640 | departing exact zero without reversing sign | PASS |
| 0.0000 → +0.1640 | departing exact zero without reversing sign | PASS |
| ICU 0 → +0.164, Hosp −0.150 → 0 | transitioning to and from exact zero without reversing sign | PASS |
| Both endpoints 0 → 0 | `same` for both, directionally stable | PASS |

The first two counterexamples were executed with identical rounded `0.000` display values. The builder correctly distinguished their underlying signs.

I additionally exercised the individual cases across MIMIC-IV, NWICU ICU and NWICU hospital endpoints, including simultaneous exact-zero persistence across all three.

**21/21 independent direction scenarios passed.**

The implementation at `scripts/v2_38_build_master_scorecard.py`, lines 834–874, correctly separates the five direction states and uses paired-arm estimates before display rounding.

**P0-05A and P0-05B are closed.**

## 5. Regression and reproducibility

### Automated suite

Python 3.12.10 and pytest 9.2.0 were used. Temporary filesystem operations were redirected to memory, preserving test bodies and assertions.

```text
tests/test_core.py                 21 passed
tests/test_scorecard_mutation.py    8 passed

29 passed in 3.21s
```

### Deterministic regeneration

| Artifact | Bytes | Run 1 | Run 2 |
|---|---:|---|---|
| `stage1_baseline_reproduction_gates.csv` | 8,748 | Identical | Identical |
| `pillar5_10study_master_drift_scorecard.csv` | 18,936 | Identical | Identical |

Verified SHA-256 digests:

```text
stage1_baseline_reproduction_gates.csv
8658e3a655f6206e05ffd49e9a8563f84f701e6f1aab16f3c7a503d0605cd3cc

pillar5_10study_master_drift_scorecard.csv
565339d3ebde996346112f73ee8fef91cf9fa190e720e12b55d13861ca2de0ab
```

Independent inspection of 200 Stage-1 cells and 310 master-scorecard cells found **0 banned terms and 0 literal `nan` occurrences**.

## 6. Final sign-off

Previously certified tracks `P0-02`, `P0-03`, `P0-04`, `P0-06`, `NR3-3` and the three reporting precision notes retain their prior PASS status under the authorized focused audit scope. Their complete historical analyses were not rerun.

| Outstanding v2.2 blocker | Final disposition |
|---|---|
| P0-01 quantitative disclosure | **CLOSED** |
| P0-05A zero-origin transitions | **CLOSED** |
| P0-05B rounding-concealed direction | **CLOSED** |

**Outstanding blocking defects: 0.**

# PASS — UNIFIED v2.3 CERTIFIED

The `rx2mar v2.1.2` unified manuscript package satisfies the specified v2.3 final certification criteria.