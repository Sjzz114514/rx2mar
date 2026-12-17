# Independent forensic sign-off audit — v1.4

## **VERDICT — FAIL**

**Final sign-off remains withheld.** The v1.4 amendment contains substantial, independently reproducible corrections. However, live database verification identified residual P0 defects in R4, the production ontology, NR3-3 and R10, together with demonstrable hardcoding in the redesigned scorecards.

Two especially important findings affect the scientific conclusions. R4 still uses some weights first documented after inclusion, and restoring the author's actual albumin product-unit filter changes the claimed NR3-3 blacklist leakage from **0.16% to 0%** in the audited extraction.

### Executive decision

| Decision | Verdict |
|---|---|
| Release `rx2mar v2.1.2` | **NO** |
| Certify P0-A through P0-G closed | **NO** |
| Certify deterministic master-scorecard regeneration | **PASS** |
| Certify zero-hardcode and numerical consistency | **FAIL** |
| Freeze Pillar 5 v1.4 analytical package | **NO** |
| Proceed to final publication figures | **HOLD** |
| Begin provisional JAMIA manuscript drafting | **YES**, with unresolved results clearly identified |
| Retain the ten-study research programme | **YES** |

**No workspace files were modified.** PostgreSQL verification used read-only transactions. CSV generation was intercepted in memory.

---

# 1. Independent verification actually performed

I examined the prior v1.3 FAIL audit, v1.4 amendment, package source, analysis scripts, author repositories and persisted deliverables.

| Verification | Result |
|---|---|
| Python 3.12.10, pytest 9.2.0 | Verified |
| `tests/test_core.py` | **21/21 passed** |
| Package and `pyproject.toml` versions | Both `2.1.2` |
| Live MIMIC-IV vocabulary scan | 22,664 source-specific distinct strings |
| Protocol SHA-256 references | 3/3 matched |
| Local repository tree hashes | 10/10 matched, 227 files |
| Original 1,142-record ledger and PMCID-list hashes | Both recovered |
| R4 numerical replay | All 126 results numerically matched |
| R5 point estimates, matching and membership | Matched |
| R6 full results and bootstrap replay | Byte-identical |
| R7 full results and bootstrap replay | Byte-identical |
| R9 full results and bootstrap replay | Byte-identical |
| R10 point estimates, eligibility and churn | Matched submitted implementation |
| R2 all four CSVs | Byte-identical |
| All three NR3 audits | Byte-identical under submitted implementations |
| Reclassification κ calculations | 38/38 matched to rounding precision |
| Both master scorecards | Byte-identical across two independent replays |

I independently reran the full R4, R6, R7, R9 and R2 bootstrap procedures. For R5 and R10, I independently reproduced the point estimates and inspected the bootstrap implementation, saved intervals and draw accounting without rerunning every bootstrap draw.

R4's serialized CSV differed at byte level under single-threaded replay, but numerical comparison passed. Its reclassification CSV matched byte-for-byte.

---

# 2. P0 closure matrix

| Blocker | Verdict | Principal finding |
|---|---|---|
| P0-A — R4 temporal integrity | **FAIL** | SOFA and Charlson sensitivity repaired, residual weight timing leakage |
| P0-B — Production ontology | **FAIL** | Original examples repaired, additional live investigational/placebo strings escape |
| P0-C — R9 dose efficiency | **PARTIAL** | Requested unit and common-endpoint repairs pass, remaining dose-window and denominator issues |
| P0-D — NR3-3 R semantics | **FAIL** | NA handling repaired, author product-unit and antibiotic restrictions remain missing |
| P0-E — NR3-2 competing exits | **PASS with qualification** | Both endpoints and era aggregation reproduced |
| P0-F — R6 landmark analysis | **PASS for revised sensitivity tier** | Thresholds, estimates and classification verified |
| P0-G — R10 DDI/ECG | **FAIL** | Arm A dictionary remains inconsistent, cohort units and overlap definition unresolved |
| Master scorecards | **FAIL** | Deterministic but demonstrably hardcoded and incompletely aligned |

---

# 3. Remaining release and scientific blockers

## P0-A — R4 still contains temporal leakage

File: [v2_28_replicate_R4_causal_albumin.py](scripts/v2_28_replicate_R4_causal_albumin.py)

### Verified repairs

- Line 221 correctly enforces `s.endtime <= c.inclusion_start`.
- Line 228 correctly removes the previous one-hour weight exception.
- Lines 536–541 genuinely remove `charlson_comorbidity_index` from the sensitivity model's design matrix.
- The primary model contains 29 covariates and the no-Charlson sensitivity contains 28.

My independent SOFA timing query returned:

| Population | Stays | Available SOFA | Interval ending after inclusion |
|---|---:|---:|---:|
| High-eMAR | 5,623 | 3,248 | 0 |
| Remaining | 15,328 | 8,454 | 0 |
| **Total** | **20,951** | **11,702** | **0** |

The original SOFA defect is closed.

### Newly verified weight leakage

Lines 224–229 select `mimiciv_derived.weight_durations.starttime`. That derived interval boundary does not necessarily establish when the underlying weight was measured.

I linked the selected weights back to raw `chartevents` admission and daily-weight measurements.

| Population | Selected daily weights | First raw weight after inclusion |
|---|---:|---:|
| High-eMAR | 97 | **40** |
| Remaining | 206 | **82** |
| **Total** | **303** | **122** |

All 122 had a matching weight documented after inclusion. In 62 cases, the first raw weight was more than six hours after inclusion.

This affects 40/5,623 high-eMAR stays, approximately 0.71%. The magnitude of its effect on adjusted estimates remains unestimated.

### Independently reproduced R4 results

All estimates are percentage points.

| Estimator | A | B | C | B−A, 95% CI |
|---|---:|---:|---:|---|
| Crude mortality difference | −3.01 | −5.48 | −3.29 | −2.47 [−4.03, −0.91] |
| AIPW RF | +5.78 | +4.44 | +5.04 | −1.34 [−3.27, +0.56] |
| AIPW RF, no Charlson | — | +4.87 | +5.33 | −1.18 [−3.14, +0.72] |

The adjusted contrast remains uncertain.

The scorecard builder's line 566 claims that all covariates strictly enforce the inclusion boundary. This is unsupported by the raw weight verification and the primary model's hospitalization-level Charlson join at line 313.

**Required closure:** enforce the underlying measurement timestamp, rerun adjusted estimates, and qualify primary-model Charlson availability.

---

## P0-B — Residual production ontology failures

Files: [ontology.py](src/rx2mar/ontology.py), [test_core.py](tests/test_core.py)

The specified regression examples all passed, including the 114 previously missed investigational records and the 29 oxytocin records.

| Adversarial input | Current result |
|---|---|
| `Oxytocin 10 Units/mL Vial` | therapeutic |
| `INV Enoxaparin` | blinded_study_drug |
| `INV- Ruxolitinib` | blinded_study_drug |
| `Hydroxychloroquine/placeboi` | blinded_study_drug |
| `CEM102 study drig 300mg tab` | blinded_study_drug |
| `Insulin U-500 empty syringe` | flush_circuit |
| `non-IV` | unresolved_ambiguous |
| `PO\|IV` | unresolved_ambiguous |
| `PO/NG` | enteral |

### Live vocabulary rescan

| Source | Distinct strings | Currently classified blinded |
|---|---:|---:|
| eMAR medications | 5,045 | 414 |
| eMAR product descriptions | 6,692 | 48 |
| Prescriptions | 10,927 | 163 |

I identified additional missed records.

| Observed medication | Records | Current role |
|---|---:|---|
| `CPPlacebo` and three lactated-ringers variants | 15 administered | therapeutic |
| Three `L-carnitine study bolus` variants | 3 administered | therapeutic |
| `INV-*NF*-Dalteparin` | 1 prescription | therapeutic |
| `INV` | 3 prescriptions | therapeutic |

I also verified the 18 administered records using their available product, route and administration-type tuples. All remained therapeutic.

The causes are visible at `ontology.py:36–39`:

- The word boundary preceding `placebo` misses `CPPlacebo`.
- The permitted study suffixes omit `bolus`.
- The investigational-prefix expression requires certain following characters and misses the observed punctuation variant.

These are actual database records. Their downstream effect on individual studies has not been established.

### Formulary propagation

The event-level repair in [v2_20_full_formulary_5layer_audit.py](scripts/v2_20_full_formulary_5layer_audit.py) passes structural inspection.

Lines 242–255 retain the complete therapeutic tuple, and lines 300–309 join on drug, route, administration type and product description.

The previous name-only propagation defect is closed.

**Release decision remains NO** until the newly observed investigational and placebo-labelled records are handled and regression-tested.

---

## P0-C — R9 requested repairs pass, with residual measurement problems

File: [v2_36_replicate_R9_ban_adhf_diuretics.py](scripts/v2_36_replicate_R9_ban_adhf_diuretics.py)

I replayed the extraction using equivalent read-only CTEs and reproduced all three CSVs byte-for-byte.

### Confirmed

- Lines 358–372 implement same-ingredient ±15-minute deduplication.
- Lines 392–393 calculate urine volume divided by milligrams.
- Lines 426–429 leave Arm D dose-derived results unavailable.
- Lines 485–486 enforce common calculable endpoints.
- Both high-eMAR bootstrap analyses achieved 1,000 valid draws.

### Stage-1 verification

| Metric | Published comparator | Reproduced |
|---|---:|---:|
| Step 5 ICU stays | 2,364 | 2,364 |
| IV-diuretic stays | 1,692 | 1,692 |
| Final admissions | 1,505 | 1,505 |
| Calculable DE24 | 1,019 | 1,146 |
| Calculable DE72 | 781 | 776 |
| Spearman ρ24 | −0.518 | −0.5241 |
| Q1 AUROC24 | 0.780 | 0.7822 |
| Q1 AUROC72 | 0.769 | 0.7706 |

### Corrected common-endpoint results

| Endpoint | Admissions | Patients | C−A, mL/mg | 95% CI |
|---|---:|---:|---:|---|
| DE24 | 339 | 330 | −3.8125 | [−5.5292, −1.2446] |
| DE72 | 237 | 231 | −4.1265 | [−8.2404, −1.6297] |

These are important reproducible findings.

### Remaining defects

**First, infusion amounts crossing endpoint boundaries remain assigned entirely by start time.**

Lines 343–344 and 377–378 sum the full recorded amount whenever the infusion starts within the analysis window.

My independent timestamp check found:

| Window | Full Step-5 crossing records | High-eMAR crossing records |
|---|---:|---:|
| 24 hours | 255 | 100 |
| 72 hours | 203 | 78 |

These counts refer to candidate cleaned ICU records before final endpoint selection.

**Second, ingredient-and-time matching does not guarantee dose identity.** Among 2,236 high-eMAR same-ingredient candidate echoes, 196 positive eMAR doses differed from the nearest ICU amount by more than 10%. This establishes a validation requirement, without proving all 196 are incorrect matches.

**Third, the reclassification and rebuild populations still differ.** Lines 466–469 preserve separate first-stay selection orders.

The high-eMAR reclassification cells yield 475 A-positive and 494 C-positive admissions, compared with 501 and 519 in the full rebuild.

The scorecard should explicitly identify that additional first-ICU-stay population.

**Verdict:** the requested v1.4 unit and bootstrap changes pass. Complete dose-fidelity certification remains withheld.

---

## P0-D — NR3-3 still misrepresents the author's R extraction

This is the most consequential remaining attribution defect.

Files:

- [v2_34_audit_NR3_other2.py](scripts/v2_34_audit_NR3_other2.py)
- [Original MIMIC-IV Database.R](outputs/replication_v2/cloned_repos/PMC12377302__gretchensacha_timing-of-vasopressin-initiation/MIMIC-IV%20Database.R)

### Correctly repaired

The submitted SQL now implements the requested NA-drop behavior. Its saved results reproduce exactly.

| Metric | Verified submitted result |
|---|---:|
| Hydrocortisone reference intersection | 304/680 |
| Antibiotic reference intersection | 1,905/3,882 |
| Albumin blacklist leakage | 18/11,588 |
| Hydrocortisone leakage | 6/9,991 |
| Antibiotic leakage | 551/149,427 |

The 16.94% v1.3 estimate is correctly withdrawn.

### Author product-unit filter remains omitted

The original R code, lines 846–850, joins `emar_detail` by `emar_id`, requires nonmissing `product_unit`, excludes `TAB`, and then applies the status blacklist.

The submitted SQL at lines 505–510 omits the detail join and both product-unit restrictions.

I independently applied the missing restrictions to the same vasopressin-admission census.

| Extraction | Rows | Non-whitelisted rows | Leakage |
|---|---:|---:|---:|
| v1.3 | 13,930 | 2,360 | 16.94% |
| v1.4 submitted | 11,588 | 18 | 0.16% |
| Author product-unit restrictions restored | 14,823 detail rows | **0** | **0.00%** |

The restored detail extraction represents 10,893 distinct eMAR identifiers.

There is also a factual error in amendment line 22. The 17 problematic records have the literal status ` in Other Location` with a leading space. They are not labelled `Administered in Other Location`.

### Antibiotic vocabulary remains inconsistent

The author defines an extensive medication vocabulary and exclusions at R lines 461–471.

The submitted blacklist summary uses the narrower `abx_core_meds` list at Python lines 379–380 and 488–496.

Reapplying the author's vocabulary and exclusions to the same broad census produced:

| Metric | Submitted | Author vocabulary restored |
|---|---:|---:|
| Rows | 149,427 | 164,228 |
| Non-whitelisted rows | 551 | 565 |
| Missing-status rows | 389 | 395 |
| Leakage | 0.37% | 0.34% |

Additionally, the author anchors antibiotic timing to `vasoactivestart` at R lines 476–479. The reconstruction still uses `firstavpstart` at Python line 447.

Consequently, the 1,905/3,882 intersection is correct for the submitted screening definition. Its equivalence to the published extraction remains unverified.

**Required closure:** withdraw the 0.16% attribution, restore the author's product-unit and antibiotic definitions, and distinguish broad extraction diagnostics from published analytic-cohort effects.

---

## P0-E — NR3-2 competing exits repaired

I reproduced both NWICU and MIMIC-IV CSVs byte-for-byte.

Lines 134–161 correctly enforce hospital and ICU competing-exit boundaries.

| NWICU metric | Confirmed + Applied | Applied only |
|---|---:|---:|
| Eligible stays | 8,603 | 8,643 |
| Unbounded 7-day AP events | 709 | 698 |
| Hospital-exit AP events | 705 | 698 |
| ICU-exit AP events | 542 | 538 |
| Confirmed-origin hospital-exit events | 18 | 0 |
| Confirmed-origin ICU-exit events | 13 | 0 |
| Crude HR | 0.972 | 1.005 |

The retained transition-bucket aggregation is correct:

\[
\frac{349+1,126}{1,142+6,223}
=\frac{1,475}{7,365}=20.03\%.
\]

The excluded high-eMAR count of **1,767** is also correct.

Two qualifications remain:

1. The 20.03% calculation uses the `Transition_2014_2016` bucket, while amendment line 52 describes 2011–2016 more broadly.
2. Python line 237 labels nine author-positive/comparator-negative outcomes as false positives without establishing an independently adjudicated outcome truth. These should be described as discordant outcomes.

**Targeted P0-E correction passes.**

---

## P0-F — R6 revised sensitivity analysis verified

File: [v2_35_replicate_R6_hf_albumin.py](scripts/v2_35_replicate_R6_hf_albumin.py)

All three output CSVs reproduced byte-for-byte, including all 96 bootstrap rows.

The [published study](https://pmc.ncbi.nlm.nih.gov/articles/PMC13783654/) supports the restored `<3.0 g/dL` threshold.

| Stage-1 population | Landmark N | Treated | 28-day HR, 95% CI |
|---|---:|---:|---|
| Primary `<3.0` | 1,180 | 78 | 0.760 [0.491, 1.175] |
| Broad `<3.5` | 2,975 | 127 | 0.785 [0.547, 1.127] |

For the primary high-eMAR comparison:

- Common population: 542 patients, 157 deaths.
- A misses 22/47 C-positive patients, or 46.81%.
- κ = 0.6749.
- C−A log-HR = **+0.0268 [−0.5619, +0.8707]**.
- Bootstrap draws: 1,000/1,000 valid.

The revised `Source-Informed 6h-Landmark Sensitivity Analysis` classification is appropriate.

The grace-period immortal-time disclosure must remain prominent. The adjustment also includes first-day GCS, first-day weight and hospitalization-level Charlson at lines 269–271. These covariates require timing qualification if the analysis is interpreted causally.

**PASS for the bounded sensitivity-analysis tier.** Published clone-censor-weight reproduction remains uncertified.

---

## P0-G — R10 still contains a material exposure-definition error

File: [v2_37_replicate_R10_cef_ppi_qtc.py](scripts/v2_37_replicate_R10_cef_ppi_qtc.py)

### Confirmed repairs

- Lines 62–67 exactly match the frozen ten-action whitelist.
- Lines 257–260 and 282–289 appropriately exclude the specified PPIs for eMAR.
- Both ECG ascertainment populations are persisted.
- Net expansion and C-only share have separate columns.
- All three paired bootstrap scopes are present.

### Arm A still maps excluded PPIs incorrectly

At lines 84–93, the prescription SQL contains the following ordering:

```sql
WHEN drug ~* 'lansoprazole|...' THEN 'Lansoprazole'
WHEN drug ~* 'omeprazole|...' THEN 'Omeprazole'
...
WHEN drug ~* 'esomeprazole|...' THEN 'Esomeprazole'
WHEN drug ~* 'dexlansoprazole|...' THEN 'Dexlansoprazole'
```

The excluded generic names are consumed by earlier substring matches.

My live database check confirmed, among other examples:

| Prescription string | Rows | Assigned |
|---|---:|---|
| `Esomeprazole sodium` | 826 | Omeprazole |
| `esomeprazole magnesium` | 154 | Omeprazole |
| `Esomeprazole` | 50 | Omeprazole |
| `dexlansoprazole` | 20 | Lansoprazole |

The cloned author's SQL also contains this ordering. The amendment specifically claims consistent exclusion across arms, which the submitted code does not implement.

### Independent corrected-dictionary replay

I changed the dictionary ordering in memory only and reran eligibility, ECG assembly, Cox point estimates and paired point contrasts.

| Metric | Submitted | Consistent exclusion |
|---|---:|---:|
| Full Arm A overlapping admissions | 22,236 | 22,162 |
| Stage-1 baseline ECG | 7,953 | 7,902 |
| Stage-1 baseline + follow-up ECG | 4,134 | 4,104 |
| Stage-1 baseline + follow-up HR | 1.307 | 1.309 |
| High-eMAR Arm A admissions | 10,938 | 10,891 |
| High-eMAR Arm C admissions | 12,550 | 12,550 |
| Net expansion C over A | 14.74% | 15.23% |
| C-only share of C | 16.83% | 16.88% |
| Strict common ECG patients | 1,255 | 1,252 |
| Strict common C−A log-HR | −0.0165 | −0.0244 |

The amended dictionary removes 74 overlapping admissions and changes 42 retained index times.

The correction changes actual results. The adjusted comparison remains scientifically uncertain.

### Additional cohort-denominator defect

The [published R10 study](https://link.springer.com/article/10.1007/s12012-026-10174-z) reports 5,594 patients and specifies at least 24 hours of overlap.

The submitted reconstruction selects one episode per `hadm_id`, at lines 198–201.

My independent ECG linkage found:

| Stage-1 population | Admissions | Unique subjects |
|---|---:|---:|
| Baseline ECG | 7,953 | 6,452 |
| Baseline + follow-up ECG | 4,134 | **3,570** |
| Corrected dictionary, baseline + follow-up | 4,104 | **3,548** |

The reported −26.1% deviation compares admission rows against a published patient count. Using distinct reconstructed subjects gives **−36.2%**, or −36.6% after dictionary correction.

The overlap implementation at line 195 accepts any nonnegative overlap. Among the 4,134 submitted baseline-plus-follow-up admissions, **1,249 had less than 24 hours of overlap**, including 93 with zero-duration overlap.

This discrepancy requires explicit adjudication against the published definition and public SQL.

Finally, amendment line 26 reports **+15.17%**, while the refreshed CSV contains **+14.74%**.

**P0-G fails.** The 25% baseline gate needs renewed adjudication after these corrections.

---

# 4. Additional closures

## R7 — Strict inpatient analysis passes

File: [v2_32_replicate_R7_scz_dualdb.py](scripts/v2_32_replicate_R7_scz_dualdb.py)

All four CSVs reproduced byte-for-byte.

| Strict inpatient result | Verified |
|---|---:|
| Visits | 235 |
| Patients | 221 |
| Author internal MAP@3 | 0.2138 |
| A trained, evaluated on C | 0.1539 |
| Paired author MAP@3 difference | −0.0596 [−0.0957, −0.0249] |
| Paired standard MAP@3 difference | −0.0794 [−0.1262, −0.0361] |
| Valid bootstrap draws | 1,000/1,000 |

The sensitivity persists after excluding observation encounters.

One reporting qualification remains. Lines 398–413 calculate unweighted fold-average scores, while lines 851 and 882 calculate pooled visit-level differences. This explains why adjacent displayed arm estimates do not subtract exactly to the paired contrast.

## R5 — Requested repairs verified

File: [v2_29_replicate_R5_sepsis_P2Y12.py](scripts/v2_29_replicate_R5_sepsis_P2Y12.py)

- The greedy fallback enforces the caliper at line 483.
- Both Stage-1 populations are persisted.
- Lines 669–675 restart survival follow-up at ICU admission plus 24 hours.

| Metric | Verified |
|---|---:|
| Stage-1 v2.2 approximation | 9,159 |
| Stage-1 full v3.1 | 11,252 |
| High-eMAR A | 3,662 |
| High-eMAR C | 3,558 |
| A∩C | 3,517 |
| A∪C | 3,703 |
| Symmetric churn | **186/3,703 = 5.02%** |
| Landmark A HR | 1.399 |
| Landmark C HR | 1.401 |
| Common C−A log-HR | −0.0263 [−0.0907, +0.0341] |

The primary bootstrap has 998/1,000 valid draws. The cross-boundary bootstrap has 413/500.

The 24-hour follow-up correction passes. Whole-admission medication and ICU covariates at lines 172–191 remain a limitation for prospective landmark interpretation.

## Negative-control ledger — Administrative closure verified

The [negative-control ledger](outputs/replication_v2/negative_control_hidden_code_ledger.csv) contains 174 unique PMCIDs and zero unresolved disposition labels.

| Disposition | Records |
|---|---:|
| No medication title term | 156 |
| Code available upon request | 10 |
| No public code URL in full text | 5 |
| No public code URL or archive in supplement | 1 |
| Non-MIMIC primary cohort | 1 |
| Supplementary tables only | 1 |
| **Total** | **174** |

All four previously unresolved records have manual notes at CSV lines 10, 33, 40 and 135.

Independent public-source checks corroborate the [upon-request code statement](https://www.frontiersin.org/journals/neurology/articles/10.3389/fneur.2026.1849021/full), [independent-centre data restrictions](https://www.frontiersin.org/journals/cardiovascular-medicine/articles/10.3389/fcvm.2026.1918792/full) and [non-MIMIC primary data source](https://pmc.ncbi.nlm.nih.gov/articles/PMC12065532/).

For `PMC13812377`, the [publication](https://www.frontiersin.org/journals/medicine/articles/10.3389/fmed.2026.1993720/full) explicitly refers to supplementary code. I could not independently retrieve the Figshare attachment during this audit, so its DOCX-only determination remains dependent on the recorded manual verification.

The historical 147 and current 174 records arise from different query specifications. Compare `v2_25:26–37` with `v2_33:90–95`. The broader phrase screen is demonstrable. The contribution from rolling indexing cannot be quantified from the available snapshots.

**Verdict:** zero open ledger entries verified. Universal repository-search completeness remains unproven.

---

# 5. Master scorecards — zero-hardcode claim disproved

File: [v2_38_build_master_scorecard.py](scripts/v2_38_build_master_scorecard.py)

Both scorecards regenerated identically twice.

| Output | Rows | Byte-identical |
|---|---:|---|
| [Stage-1 gates](outputs/replication_v2/stage1_baseline_reproduction_gates.csv) | 10 | Yes |
| [Master drift scorecard](outputs/replication_v2/pillar5_10study_master_drift_scorecard.csv) | 10 | Yes |

ASCII study identifiers and the explicit banned-term checks pass.

### Hardcoded reproduced values remain

| Builder line | Fixed reproduced information |
|---:|---|
| 139 | R4 +3.8% deviation |
| 157 | R5 +9.2% deviation |
| 176, 533 | R2 186 shared subjects |
| 211 | R6 −9.8% and −2 treated |
| 229 | R9 zero difference, +12.5%, −0.6% |
| 248 | R10 −26.1% |
| 266 | NR3-1 −0.23% |
| 439 | R7 1,089 and 235 visits |
| 634 | R6 46.8% |
| 668 | R5 approximately 1.40 |
| 699 | NR3-1 zero route/unit flips |

Published reference constants are legitimate. These listed quantities include results calculated from reconstructed data.

### Independent mutation test

I temporarily substituted two input values in memory and reran the builder.

| Simulated input | Generated text |
|---|---|
| R4 reproduced N changed to 18,121 | `N=18,121 (+3.8% vs 18,121 narrative...)` |
| R9 reproduced DE24 N changed to 1,019 | `DE24 N=1019 (+12.5% vs 1,019)` |

Both deviations should become zero. The builder nevertheless completed its advertised verification.

This conclusively disproves the zero-hardcode claim.

### Remaining denominator and provenance problems

| Study | Defect |
|---|---|
| R2 | `endpoint_observable_n=20,551` refers to common prediction days, while the headline −3.93 pp worklist contrast uses 2,211 ranked days. |
| R7 | Fold-average arm estimates and pooled visit-level contrasts have different weighting. |
| R9 | Reclassification counts use first-stay populations that differ from full-rebuild admission populations. |
| R10 | Eligible admissions and common unique subjects occupy adjacent denominator fields without separate units. |
| NR3-2 | The headline 3.59% uses 309/8,603, while `endpoint_observable_n=705` is the AP-event count. |
| NR3-3 | `source_csv_contrast` points to the blacklist summary, although the headline 55.29% comes from the era CSV. |

The new anti-hype assertion at lines 774–778 checks forbidden vocabulary only. It provides no numerical-consistency guarantee.

**Scorecard numerical integrity certification fails.**

---

# 6. Protocol integrity and disclosures

The v1.4 amendment correctly references all three preceding protocol files.

| Protocol | Verified SHA-256 |
|---|---|
| v1.1 | `1052eedbc39519df93378be31f5318f0b75d313775d34a0aec49ebbbbc031a54` |
| v1.2 | `3330abd9a441197f7dac5eb8170ea114b9b6f1bd5ca75b7340701706a2166997` |
| v1.3 | `0903772588ab2323d8a4366fe047f2ff64bf36b6a51a81d90c1dc8f9a60fbb92` |
| v1.4 current | `9eb89209f603758b9cc3f490b3244fa88e1fe6ef25b55c3e6f283a536a1b9a54` |

Additional verification:

- All ten local repository tree hashes matched.
- All 227 unpacked files were included.
- All ten recorded commit identifiers matched the frozen ledger.
- The original ledger hash and sorted PMCID-list hash were recovered exactly.
- The bilingual formulary contains **719/719 `Pending_User_Signoff`** rows.
- The saved descriptive tables predate the latest ontology modification.
- The separate formulary atlas contains 728 rows.

The amendment's `rx2mar-informed study-specific reconciliation` qualification is appropriate and supported by source inspection.

The hash references establish current file consistency. Historical immutability and exact upstream archive equivalence remain separately unverified.

---

# 7. Remaining P1 manuscript requirements

After the blocking corrections:

1. Regenerate Pillars 2 and 3 under the final ontology and complete clinician adjudication.
2. Reconcile the 719-row and 728-row formulary artifacts.
3. Report unsuccessful bootstrap draws, particularly R5 and R6 cross-boundary analyses.
4. Distinguish fixed-prediction, influence-score and full model-refitting bootstrap procedures.
5. Separate measured administration events from assumed medication coverage intervals.
6. Document endpoint-specific denominators and observation units consistently.
7. Preserve the post-execution amendment disclosure.
8. Pin execution dependencies, including LightGBM.
9. Avoid interpreting absence of statistical significance as equivalence.
10. Describe the three published eMAR audits as a retrieved case series.

# Final recommendation

Undertake **one bounded v1.5 correction cycle**, retaining the existing ten studies.

Its mandatory scope should include:

- R4 raw weight availability.
- Residual ontology trial-label failures.
- R9 infusion-boundary validation and population labelling.
- NR3-3 author-faithful filters and timing.
- R10 dictionary consistency, overlap duration and patient-level eligibility.
- Fully data-derived scorecard generation with automated numerical and mutation tests.

The research remains scientifically valuable. The independently reproduced R2 worklist disagreement, R7 strict-inpatient sensitivity, R9 common-endpoint efficiency shifts and R4 crude mortality disagreement remain credible evidence of task-dependent medication-source sensitivity.

**The current v1.4 analytical package does not yet meet the requested forensic release and publication-freeze standard.**