# G-Academician — v2.4 verification re-audit

## **FAIL — BLOCKING P0s REMAINING**

| Classification | Count |
|---|---:|
| Original P0 findings | 16 |
| **CLOSED** | **6** |
| **STILL_OPEN** | **10** |

**Remaining blockers:** P0-01, P0-02, P0-03, P0-04, P0-05, P0-08, P0-11, P0-13, P0-15 and P0-16.

The revision makes substantial improvements. Several original failures have been repaired, including real NWICU norepinephrine recovery, MIMIC-IV State 3 recovery, interval censoring, undefined kappa handling, fractional-logit covariance estimation and the NR3-2 containment classification.

However, adversarial verification uncovered remaining incorrect outputs that the updated regression tests do not detect.

**Read-only compliance:** No files were modified. No analysis artifacts were regenerated on disk.

---

## 1. Verification performed

| Verification | Result |
|---|---|
| Updated source, configuration, README and tests | Inspected |
| Offline regression tests | **9 passed** |
| Real MIMIC-IV PostgreSQL sample | 1,000 admissions |
| Real NWICU CSV extraction | 300 admissions |
| Additional adversarial API tests | Completed |
| Module 1 recomputation | All four output tables reproduced |
| Module 2 recomputation | All three output tables reproduced |
| Module 3 recomputation | All 17 comparisons reproduced |
| Independent sandwich covariance reconstruction | **150/150 coefficient rows matched** |
| Packaged configuration SHA-256 comparisons | **3/3 identical** |

PostgreSQL verification used a read-only transaction with an equivalent inline cohort in place of temporary-table creation. Production temporary-table handling was inspected statically.

### Source references

| ID | File |
|---|---|
| E | [engine.py](./src/rx2mar/engine.py) |
| C | [cli.py](./src/rx2mar/cli.py) |
| O | [ontology.py](./src/rx2mar/ontology.py) |
| T | [test_engine_api.py](./tests/test_engine_api.py) |
| M | [v2_41_mechanism_predictors_and_propagation.py](./scripts/v2_41_mechanism_predictors_and_propagation.py) |
| R | [README.md](./README.md) |
| P | [pyproject.toml](./pyproject.toml) |

---

## 2. Individual P0 verification

| Finding | Verdict | Exact evidence |
|---|---|---|
| **P0-01** | **STILL_OPEN** | E 835–875, 889–921, 1213–1215, 1459–1462. States 3 and 52 are reachable. Independent pharmacy orders can incorrectly establish upstream provenance after administration. Missing `starttime` also loses valid `entertime` evidence in memory. |
| **P0-02** | **STILL_OPEN** | E 1093–1105, 1165–1182. Prescription rows are aggregated before temporal eligibility is evaluated. Repeated pharmacy keys permit future-route leakage. |
| **P0-03** | **STILL_OPEN** | E 143–178, 215–224, 240–265, 726–727, 936. Norepinephrine normalization works. Four existing atlas tokens produce empty PostgreSQL prefilters. Truncated piperacillin mapping remains asymmetric. |
| **P0-04** | **STILL_OPEN** | E 158–161, 226–237, 478–487, 591–600. Query-order invariance works. NWICU prematurely collapses insulin and heparin formulations before route resolution and many-to-many expansion. |
| **P0-05** | **STILL_OPEN** | E 636–640, 925–935, 1247–1275. Duplicate rejection works. Native in-memory ICU records containing `stay_id` cause a merge-column collision and `KeyError`. |
| **P0-06** | **CLOSED** | E 515–589, 681–701, 1417–1435. Effective intersection, exit-before-window exclusion, carried-in timing and empty-event safety implemented. T 129–162 passed. |
| **P0-07** | **CLOSED** | E 85–107, 1429–1448, 1499–1506. R 94–104 explicitly describes multi-channel source records. Unsupported deduplicated first-dose claims removed. |
| **P0-08** | **STILL_OPEN** | E 816–833. Explicit conflicts are handled, but separately aggregated dose and unit fields can still create a fictitious dose-unit pair. Confirmed with PostgreSQL. |
| **P0-09** | **CLOSED** | E 1041–1055, 1144–1150, 1187–1191, 1464–1465. Real NWICU extraction preserved 21 explicit non-administration records and recovered four State 21 observations. |
| **P0-10** | **CLOSED** | E 445–447, 1279–1309, 1347–1374, 1410–1412. Empty detailed output preserved and in-memory Pyxis State 51 recovered. |
| **P0-11** | **STILL_OPEN** | E 1559–1568, 1577–1610. C 122. Native shifted-year formula works, but invalid precomputed era values can produce `OK`. CLI substitutes the cohort anchor for admission time. |
| **P0-12** | **CLOSED** | E 1527–1536, 1695–1707. Undefined kappa returns `NaN`, zero-exposure route QC returns `NA`. Verified independently. |
| **P0-13** | **STILL_OPEN** | E 1746–1753, 1780–1794, 1796–1815. Clustered interaction model exists, but a reduced model receives the same joint-test label. Quasi-separation can yield a misleading estimated result. |
| **P0-14** | **CLOSED** | M 339–405. All 708 internal channel partitions satisfy the requested identity without clipping. A separate discrepancy with the frozen atlas remains. |
| **P0-15** | **STILL_OPEN** | M 469–519, 592–617, 630–647. Pooling and sandwich SEs verified. Continuous counterfactuals violate bounded and compositional predictor constraints. |
| **P0-16** | **STILL_OPEN** | M 904–921, 1133–1191, 1195–1259. Significance and containment repaired. Agreement flags are dynamic. Requested complete leave-one-drug-out sensitivity remains incomplete. |

---

## 3. Blocking engineering defects

### P0-01 — Upstream provenance remains temporally unsafe

The original all-zero vector has been successfully removed.

Real MIMIC-IV extraction produced the following results for IV exposure within `[-6,24)`.

| Drug | State 1 | State 3 | State 51 |
|---|---:|---:|---:|
| Heparin | 158 | 6 | 1 |
| Methylprednisolone | 24 | 19 | 1 |

Methylprednisolone also achieved exact admission-level warehouse parity.

| Exposure | API | Warehouse | Mismatches |
|---|---:|---:|---:|
| Rx | 31 | 31 | 0 |
| Admin | 43 | 43 | 0 |

Nevertheless, E 1459–1462 aggregates every independent pharmacy order within the window without establishing that it preceded administration.

I reproduced:

| Evidence | Returned state |
|---|---:|
| Administration at +2h, independent pharmacy order at +5h | **3** |
| Pharmacy-only record with null `starttime`, valid `entertime` | **0** |
| Same pharmacy record with `starttime` column omitted | **52** |

The second failure arises from E 1213–1215 selecting the timestamp by column availability instead of row-level coalescence.

**Required correction:** Establish eligible preceding evidence for State 3 and implement row-level timestamp coalescence for independent pharmacy orders.

### P0-02 — Future information can enter NWICU route inheritance

The real 300-admission sample confirms substantial improvement.

| Drug | Applied | As-of inherited | Future blocked |
|---|---:|---:|---:|
| Furosemide | 64 | 51 | 13 |
| Norepinephrine | 21 | 15 | 6 |

The remaining failure occurs with repeated linkage keys.

| Prescription evidence sharing one pharmacy ID | eMAR time | Returned route |
|---|---:|---|
| +1h, route missing | +2h | Unresolved |
| +1h, route missing and +5h IV | +2h | **IV inherited** |
| +1h PO and +5h IV | +2h | **Ambiguous** |

E 1100–1105 independently calculates the earliest timestamp and first nonempty route over the entire group. The future record can therefore supply route evidence to an earlier timestamp.

**Required correction:** Restrict candidate records to `starttime <= charttime` for each administration before route selection or ambiguity assessment.

### P0-03 — Prefilter completeness remains unproven and demonstrably incorrect

All 16 known truncation-map entries normalize correctly when directly tested. Actual NWICU norepinephrine recovery also passed.

However, the minimum three-character first-component rule at E 256–259 returns an empty stem list for four atlas tokens.

| Token | Atlas Admin admissions | PostgreSQL stems |
|---|---:|---|
| `d5_1/2ns` | 1,226 | `[]` |
| `na_phos` | 448 | `[]` |
| `k_phos` | 359 | `[]` |
| `23_4_sodium_chloride` | 64 | `[]` |

I verified the effect directly against PostgreSQL.

| ICU label | Positive, non-rewritten source records | Passing empty `LIKE ANY` filter |
|---|---:|---:|
| D5 1/2NS | 31,266 | 0 |
| K Phos | 10,188 | 0 |
| Na Phos | 7,935 | 0 |

These database-wide counts establish vulnerable source records, without asserting cohort eligibility for every record.

Additionally, a synthetic raw `piperacilli` event produced:

- `piperacillin_tazobactam` query → 1 match.
- `piperacillin-tazobactam` query → 0 matches.
- `piperacillin/tazobactam` query → 0 matches.

**Required correction:** Guarantee that prefiltering is a superset of canonical matching. Disable it for any query whose completeness cannot be guaranteed.

### P0-04 — NWICU still destroys formulation identity

E 158–161 executes unconditional parent collapse for insulin and heparin.

For the same raw record, `INSULIN GLARGINE 100 UNIT/ML`, with overlapping queries explicitly permitted, I obtained:

| Backend | Returned query rows | Source token | Resolved route |
|---|---:|---|---|
| MIMIC-IV DataFrame | 2 | `insulin_glargine` | SC |
| NWICU DataFrame | 1 | `insulin` | `unresolved_orphan` |

The packaged formulation dictionary contains the SC mapping for `insulin_glargine`.

**Required correction:** Preserve the formulation token through route resolution, then expand to parent and formulation queries.

### P0-05 — Native ICU-stay input crashes

T 99–126 passes because its multi-stay example contains hospital eMAR records only.

Supplying an ICU DataFrame that already contains `stay_id`, while requesting `id_col="stay_id"`, produces:

```text
KeyError: "['stay_id'] not in index"
```

E 1247 merges on admission ID, creating suffixed stay identifiers. E 1272 subsequently requests the unsuffixed identifier.

PostgreSQL E 932 also joins ICU records solely by admission, which can attribute records across overlapping stay windows.

**Required correction:** Separate the internal cohort-instance key from native source identifiers and enforce appropriate ICU-stay linkage.

### P0-08 — Dose-unit synthesis remains possible

I executed the actual E 816–833 aggregation logic against synthetic PostgreSQL detail rows.

| Detail row | Dose | Unit |
|---|---|---|
| A | 5 | NULL |
| B | NULL | mg |

Returned output:

```text
dose_val           = 5
dose_unit          = mg
dose_conflict_flag = False
```

Neither source row contains the reported complete dose.

The explicit conflicting `5 mg` versus `10 mL` test correctly returned missing dose fields and a conflict flag. The remaining defect is independent field aggregation across incomplete components.

**Required correction:** Validate coherent dose-unit tuples and component relationships before deriving administration-level doses.

---

## 4. QC and statistical inference

### P0-11 — Unknown era can still receive an all-clear

The native calculation at E 1584–1591 is correct. Standalone shifted `anchor_year` is rejected.

The precomputed flag branch at E 1559–1568 remains unsafe.

| Input | Actual output |
|---|---|
| `"Unknown"` | `OK: all 0/1 stays confirmed high-eMAR` |
| `"1"` | `OK: all 0/1 stays confirmed high-eMAR` |
| `2` | `OK: all 0/1 stays confirmed high-eMAR` |
| `NaN` | Warning |

A second failure occurs at C 122. The CLI passes `args.index_col` as `admittime_col`.

I reproduced a transition-era admission receiving an all-clear when its ICU anchor fell in the following shifted calendar year.

**Required correction:** Validate era flags against an explicit binary domain, require confirmed-high count to equal total count before emitting `OK`, and separate calendar admission time from the analytical anchor.

### P0-13 — The reported joint test can represent a different model

The intended augmented model is implemented at E 1780–1785. Missing requested covariates correctly raise `KeyError`.

However, E 1786–1790 drops the interaction when only one discordant cell qualifies and assigns the remaining coefficient's p-value to `aug_cluster_joint_p`.

My adversarial tests produced:

| Scenario | Returned status | Reported p |
|---|---|---:|
| 25 Rx-only, zero Admin-only | `ESTIMATED_HETEROGENEITY_DETECTED` | 0.02825 |
| One discordant cell contains exclusively outcome-positive observations | `ESTIMATED_HETEROGENEITY_DETECTED` | 0.00000 |
| Invalid binary coding with 90 complete observations | `INSUFFICIENT_SAMPLE` | NaN |

The first result is a reduced-model test. The second demonstrates inadequate separation handling. The third bypasses strict outcome validation because E 1746 evaluates sample size first.

Module 2 already distinguishes some reduced fits as `FP_ONLY_FN_SPARSE` at M 849–856, although it still stores their p-values in the joint-test column.

**Required correction:** Separate full joint and reduced-model tests, identify partial evaluability, validate outcome coding before sample-size exits, and check event and non-event support in every fitted exposure cell.

---

## 5. Mechanism and containment verification

### P0-14 — Requested partition invariant passes

The reconstructed joint-channel accounting is mathematically consistent within its own extraction.

| Quantity | Verified result |
|---|---:|
| Formulary tokens | 708 |
| ICU-only \(N_{01}\) | 31,272 |
| eMAR-present \(N_{01}\) | 232,760 |
| Total exact \(N_{01}\) | 264,032 |
| Partition violations | **0** |
| Missing partition totals | **0** |

The original numerator-clipping defect is closed.

#### Important remaining denominator discrepancy

The reconstructed totals differ from frozen `m4_n_adm_01` in **24/708 tokens**, including **22/270 primary drugs**.

| Token | Frozen \(N_{01}\) | Reconstructed \(N_{01}\) |
|---|---:|---:|
| Heparin | 5,337 | 5,341 |
| Hydromorphone | 10,105 | 10,124 |
| Pregabalin | 4,004 | 4,020 |
| Remdesivir | 19 | 32 |
| **Entire formulary** | **263,927** | **264,032** |

M 311–328 reconstructs eMAR eligibility using medication labels alone. The original `v2_20_full_formulary_5layer_audit.py` at lines 294–309 additionally matches route, administration type and product description.

The exact internal partition is verified. Its correspondence to the published atlas denominator requires reconciliation before manuscript reporting.

### P0-15 — Covariance repair passes, counterfactual feasibility fails

#### Verified components

| Component | Result |
|---|---|
| Singleton vaccine pooling | Passed |
| Primary domain counts | 231 / 31 / 8 |
| Primary ingredient-parent clusters | 240 |
| Maximum primary r1 GLM leverage | 0.8010 |
| Maximum primary r2 GLM leverage | 0.9082 |
| Independent cluster sandwich reconstruction | 150/150 matched |
| Independent HC0 reconstruction | 150/150 matched |
| HC3 mislabeling | Removed |
| Domain dummy reset | Correct |
| Direct administration-channel predictors | Removed from primary blocks |

The weighted score and bread calculations at M 600–617 are correct to reported precision.

#### Remaining failure

M 641–647 calculates:

\[
g(\eta_i+0.10\beta_j)-g(\eta_i).
\]

This is an exact unconstrained finite difference. The source describes it as a feasible, clamped route substitution, but the code only clips the linear predictor for numerical stability.

Among 270 primary drugs:

- **37** already have IV shares above 90%.
- **73** have enteral shares below 10%.

A universal 10-percentage-point substitution from enteral to IV is therefore impossible for those 73 drugs.

As a diagnostic, limiting the increase to available enteral share produced:

| IV AME | Published | Feasible capped diagnostic |
|---|---:|---:|
| r1 | −0.497 pp | −0.356 pp |
| r2 | +1.235 pp | +0.883 pp |

The capped diagnostic illustrates the consequence and changes the estimand. Its adoption would require explicit specification.

There is also a predictor-description discrepancy. M 15–16 describes a constant-denominator Pyxis feature, whereas M 487 uses `N_pyxis / (N_rx + N_pyxis)`.

**Required correction:** Prespecify feasible compositional counterfactuals, implement their constraints and accurately describe the predictor actually fitted.

### P0-16 — Containment repaired, sensitivity incomplete

I independently reproduced all 17 Module 3 output rows.

The original critical NR3-2 error is fixed.

| NR3-2 M4 C_strict−C | Verified value |
|---|---:|
| Estimate | 0.008414 |
| 95% CI | [0.001165, 0.015628] |
| `ci_excludes_0` | **True** |
| `within_sym_factor_1_10` | **True** |
| `within_arith_090_110` | **True** |
| `within_exploratory_factor_1_25` | **True** |

M 1135–1158 correctly separates interval exclusion, containment and dynamically computed arm agreement. The inappropriate treatment-effect MCID and confirmed FDA equivalence classifications are removed.

#### NWICU calibration

The updated external evaluation correctly exposes poor absolute transport.

| Outcome | NWICU denominator | Drugs | Spearman ρ | Raw external R² | Calibration slope |
|---|---:|---:|---:|---:|---:|
| r1 | ≥50 | 263 | 0.5224 | 0.0575 | 0.590 |
| r1 | ≥385 | 139 | 0.5419 | 0.0937 | 0.619 |
| r2 | ≥50 | 255 | 0.5056 | −1.0395 | 0.399 |
| r2 | ≥385 | 130 | 0.5121 | −2.2455 | 0.442 |

These results support descriptive ranking transfer. Absolute r2 prediction remains particularly weak.

#### Leave-one-drug-out sensitivity

M 904–921 evaluates selected methylprednisolone exclusions and a complete-cell subset. It omits five of the six distinct drug omissions requested in the original audit.

I independently calculated the complete sensitivity in memory.

| Omitted drug | Remaining pairs | Pearson r |
|---|---:|---:|
| None | 11 | 0.9379 |
| Magnesium sulfate | 9 | 0.9862 |
| **Methylprednisolone** | **9** | **0.2683** |
| Warfarin | 10 | 0.9395 |
| Heparin | 9 | 0.9360 |
| Insulin | 9 | 0.9464 |
| Potassium chloride | 9 | 0.9372 |

The methylprednisolone dependence is confirmed.

Furthermore, M 956, 966, 986–987, 1012, 1034, 1054 and 1106 retain hardcoded numerical propagation narratives despite the script header claiming programmatic derivation.

**Required correction:** Generate every drug omission programmatically and derive numerical propagation summaries from their corresponding source rows.

---

## 6. Key P1 re-audit

| Finding | Status | Evidence |
|---|---|---|
| P1-01 Caller-owned commits | **CLOSED** | E 741–743, 985–992. Commit restricted to owned connections. |
| P1-02 SQL parameterization | **PARTIAL** | Bound values implemented. E 772, 852, 892, 926 and 957 still interpolate `id_col` as an SQL identifier without identifier validation. |
| P1-03 Temporal linkage cardinality | **STILL_OPEN** | E 835–850, 1093–1105. Aggregation occurs before event-specific temporal eligibility. |
| P1-04 Track 1 raw provenance | **STILL_OPEN** | O 511–525. A route-less ciprofloxacin IV label returned `native_structured` despite `route_evidence_source="none_observed"`. |
| P1-05 Formulation-specific routes | **STILL_OPEN** | E 158–161. NWICU premature formulation collapse. |
| P1-06 Route filtering | **STILL_OPEN** | E 503–511. All-filtered output loses the removal-count attribute. |
| P1-07 Mixed-route summaries | **CLOSED** | E 1414–1457. Deterministic ordering, route sets and mixed-route flags implemented. |
| P1-08 Route ascertainment QC | **STILL_OPEN** | E 1701–1707. A resolved first administration followed by an unresolved administration returned 0% unresolved and GREEN despite `any_unresolved_route=True`. |
| P1-09 Observational terminology | **CLOSED** | E 1489–1497, R 98–100. |
| P1-10 Backend consistency | **PARTIAL** | Improved validation, remaining native stay-ID collision and pharmacy timestamp differences. |
| P1-11 Negative CLI window | **CLOSED** | C 49–50, 95–106. Simulated CLI execution correctly received `(-6.0, 24.0)`. |
| P1-12 Quickstart | **CLOSED** | R 56–81. Explicit drug grid, landmark and shifted-year inputs specified. |
| P1-13 Package resources | **CLOSED — source verification** | P 29–33, E 110–130, O 469–486. All three bundled resources match repository SHA-256 hashes. |
| P1-14–16 Residual inference | **PARTIAL** | Correct full-model specification exists. Sparse, separated and reduced fits remain insufficiently distinguished. |
| P1-17–18 Atlas interpretation | **CLOSED** | M 1310–1346. Verified 708 tokens, 340/333 NWICU matches and 62 same-direction versus 68 any-direction flags. |
| P1-19 Non-circular predictors | **PARTIAL** | M 485–490. Direct Admin-channel leakage removed. Pyxis denominator differs from the documented independent-denominator specification. |
| P1-20 Denominator flow | **CLOSED** | M 529–548. Explicit accounting includes 46 structural Rx-zero tokens. |
| P1-21 Workflow denominators | **PARTIAL** | M 194–252. Separate observed denominators implemented, but care-setting shares remain prescription-row weighted. |
| P1-22 AMEs | **STILL_OPEN** | M 641–647. Feasibility constraints absent. |
| P1-23 Mechanistic interpretation | **PARTIAL** | M 809–899. Descriptive terminology improved. Complete leave-one-drug-out analysis missing. |
| P1-24 External calibration | **CLOSED** | M 687–734. Rank, MAE, raw external R², calibration and empirical baseline reproduced. |

### Packaging qualification

The package-data configuration and resource loaders are correctly implemented in the source tree.

A clean wheel installation was not performed because this audit was strictly read-only. Packaging execution therefore remains unverified.

---

## 7. Final release decision

| Release component | Decision |
|---|---|
| Offline descriptive formulary atlas | Conditional pass |
| Basic MIMIC-IV exposure extraction | Conditional pass |
| Universal five-state provenance | **Fail** |
| NWICU causal route inheritance | **Fail** |
| Formulation and prefilter completeness | **Fail** |
| Native multi-ICU-stay support | **Fail** |
| Interval intersection and exit censoring | Pass |
| Honest multi-channel event contract | Pass |
| Component-safe dose aggregation | **Fail** |
| Undefined concordance QC | Pass |
| Calendar-era guard | **Fail** |
| Residual heterogeneity diagnostic | **Fail** |
| Internal r2 channel partition | Pass |
| Frozen-atlas r2 correspondence | **Fail** |
| Fractional-logit sandwich SEs | Pass |
| Feasible counterfactual AMEs | **Fail** |
| Significance and containment classification | Pass |
| Complete drug-omission sensitivity | **Fail** |

## **FAIL — BLOCKING P0s REMAINING**

**10 P0 findings remain open.**

The highest-priority corrective work is temporal provenance, native stay linkage, coherent dose aggregation, residual-model validity and feasible counterfactual estimation. Reconcile the 24 frozen-atlas denominator discrepancies before reporting channel decomposition in the manuscript.

The corrected sandwich inference and interval-containment implementation deserve to be retained. Their numerical verification passed.

**I withhold v2.4 packaging and manuscript sign-off pending correction and regression verification of the remaining blockers.**

No files were modified during this re-audit.