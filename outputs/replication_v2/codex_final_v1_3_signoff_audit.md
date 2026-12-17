# Final independent sign-off audit — rx2mar v2.1.2

## **VERDICT — FAIL**

**The research is scientifically promising and potentially publishable at JAMIA level. The current v1.3 package does not pass final methodological or release sign-off.**

Several previous defects have genuinely been repaired. However, I identified new, material problems through direct database verification, including temporal leakage in R4, an invalid dose-efficiency unit in R9, an incorrect reconstruction of the published vasopressin blacklist, and demonstrable residual ontology misclassification.

| Audit component | Verdict |
|---|---|
| Core unit tests | **PASS — 20/20** |
| v2.1.2 release integrity | **FAIL** |
| Ontology false-positive/negative safety | **FAIL** |
| Repository provenance | Partial |
| PRISMA census reconciliation | Partial |
| Ten-study execution evidence | Substantial |
| Stage-1 reproduction fidelity | **FAIL** |
| Master scorecard numerical integrity | **FAIL** |
| Scientific contribution | Strong, with important qualifications |
| Manuscript submission readiness | **FAIL** |

**I would retain the project, repair the blockers and pursue publication. I would not submit the current package.**

---

# 1. Audit procedures actually performed

I inspected the files under `G:\LLM study New\rx2mar`, including the previous audit, all three protocol versions, execution scripts, cloned author repositories, study-level CSVs, master tables and Pillars 1–4 outputs.

I additionally performed independent read-only computations against the local PostgreSQL MIMIC-IV database and NWICU source files.

| Verification | Result |
|---|---|
| Requested Python interpreter and source path | Verified |
| Core pytest suite | 20 passed |
| Active repository tree digests | 10/10 matched, covering 227 files |
| Original 1,142-record ledger reconstruction | Original SHA-256 recovered exactly |
| Reclassification-table κ calculations | 27/27 matched |
| Scorecard builder replay in memory | Both generated CSV contents matched disk |
| R4 high-eMAR Ridge and RF estimates | Independently reproduced |
| R5 Stage-1 and C24 membership | Independently reproduced |
| R2 model, queue and worklist CSVs | Independently reproduced exactly |
| R7 Stage-1 collaborative filtering | Independently reproduced |
| NR-3① steroid audit | Independently reproduced |
| NR-3② NWICU audit | Independently reproduced |
| NR-3③ vasopressin audit | Independently reproduced under the submitted implementation |
| R6 Stage-1 estimates | Independently reproduced |
| R9 Stage-1 and high-eMAR estimates | Independently reproduced |
| R10 ECG counts, Stage-1 and Stage-2 estimates | Independently reproduced |

Important limitations of this independent verification:

- I did not rerun every bootstrap iteration across all ten studies. I checked their saved outputs, estimation code, denominators and available consistency identities.
- Database replays used enforced read-only transactions. I replaced temporary-table creation with equivalent in-memory or CTE operations where needed.
- I did not modify the workspace, original protocols, database tables or saved study results.
- The workspace has no Git history available for establishing historical file immutability.

The requested pytest invocation initially failed because the read-only environment prohibited temporary capture files. With capture and cache writing disabled, the same interpreter, test file and `PYTHONPATH` completed successfully.

```text
Python 3.12.10
pytest 9.2.0
collected 20 items
20 passed in 1.75s
```

---

# 2. Remaining P0 blockers

## P0-A — R4 still contains temporal leakage

**This is the most important unresolved blocker in the adjusted causal analysis.**

In [v2_28_replicate_R4_causal_albumin.py](scripts/v2_28_replicate_R4_causal_albumin.py), lines 217–229:

```sql
WHERE s.starttime <= c.inclusion_start
ORDER BY c.stay_id, s.starttime DESC
```

The selected SOFA score is `sofa_24hours`. Its interval has both a start and an end.

I independently reconstructed the inclusion cohort and queried the timing of the selected SOFA records.

| Population | Stays | Selected SOFA available | SOFA interval ends after inclusion |
|---|---:|---:|---:|
| High-eMAR | 5,623 | 5,531 | **5,531** |
| Remaining cohort | 15,328 | 15,138 | **15,138** |
| Total | 20,951 | 20,669 | **20,669** |

**Every selected nonmissing SOFA interval ends after inclusion.**

This establishes that the implementation cannot support the claim of strictly pre-inclusion covariates. It does not establish that every SOFA value actually changed because of post-inclusion measurements.

Two additional problems remain:

- Line 228 explicitly permits weight measurements up to `inclusion_start + 1 hour`. My database check found zero selected weights actually starting after inclusion, so this is a specification violation with no demonstrated effect in this cohort.
- Line 313 joins hospitalization-level Charlson comorbidity data without establishing pre-inclusion availability.

### What genuinely passed

I independently reproduced the reported high-eMAR estimates.

| Estimator | A | B | C | B−A, 95% CI |
|---|---:|---:|---:|---:|
| Crude mortality difference | −3.01 | −5.48 | −3.29 | −2.47 [−4.03, −0.91] |
| AIPW Ridge | +3.26 | +2.20 | +3.11 | −1.06 [−3.21, +0.95] |
| AIPW RF | +4.84 | +3.40 | +4.23 | −1.44 [−3.37, +0.55] |

All values are percentage points.

The shared deterministic folds, in-fold imputation, Ridge scaling, RidgeCV, RF regressors and paired influence-score bootstrap are implemented. The integer-day mortality boundary is repaired. The adjusted B−A interval is honestly reported as spanning zero.

The 101 A-positive/B-negative stays have 44 deaths, giving 43.56% mortality, compared with 164/824, or 19.90%, among concordant exposed stays.

That remains an important empirical result.

**Required closure:** enforce `s.endtime <= inclusion_start`, establish temporally valid comorbidity ascertainment, remove the weight exception and rerun all adjusted R4 estimators. Retain the current results as superseded post-execution estimates.

The original publication reports 18,121 patients and 3,559 treated, compared with the reconstruction's 18,804 and 3,653. The baseline gate should explicitly display these deviations. [Original R4 publication](https://pmc.ncbi.nlm.nih.gov/articles/PMC11790099/)

---

## P0-B — The production ontology still has demonstrated real-data errors

File: [ontology.py](src/rx2mar/ontology.py), lines 36–53 and 175–194.

The new `BLINDED_STUDY_DRUG_RE` exists and works for the tested examples. The revised nontherapeutic set includes `blinded_study_drug`.

I independently rescanned the actual distinct MIMIC-IV vocabularies.

| Vocabulary | Distinct strings | Matching current blinded regex |
|---|---:|---:|
| eMAR medications | 5,045 | 400 |
| eMAR product descriptions | 6,692 | 48 |
| Prescription drugs | 10,927 | 156 |

The reported vocabulary denominators are correct.

### Demonstrated false negatives

These are actual medication strings from the local database. I also counted their distinct eMAR records under the production given-status whitelist.

| Actual medication string | Given-status records | Current classification |
|---|---:|---|
| `INV Enoxaparin` | 64 | therapeutic |
| `INV- Ruxolitinib` | 34 | therapeutic |
| `INV apixaban` | 5 | therapeutic |
| `INV- Venetoclax` | 5 | therapeutic |
| `INV Dalteparin` | 4 | therapeutic |
| `Hydroxychloroquine/placeboi` | 2 | therapeutic |

These six examples alone account for **114 candidate investigational or placebo-labelled records** escaping the new guard.

Additional unmatched trial-like vocabulary includes `Fluzone Trival/Quad Study Vaccine` and `CEM102 study  drig 300mg  tab`.

The current regex requires a tightly formatted `INV-` prefix and does not cover these observed variants.

### Demonstrated false-positive risk

The circuit regex contains:

```python
r"\b10\s*units?\s*/\s*ml"
```

This concentration rule is applied universally.

```python
classify_clinical_role(
    "Oxytocin", "", "Oxytocin 10 Units/mL Vial"
)
# 'flush_circuit'
```

I verified **29 distinct given-status eMAR records** containing that product description.

The assertion in the v1.3 amendment that the circuit regex has zero false positives is therefore untenable.

Other adversarial checks produced:

| Input | Current behavior |
|---|---|
| `non-IV` route | Classified IV |
| `PO\|IV` | Classified IV |
| `Insulin U-500 empty syringe` | Classified therapeutic |
| `Ceftriaxone study-drug` | Classified therapeutic |

These latter examples demonstrate rule behavior and do not establish their prevalence in the database.

### Formulary propagation problem

In [v2_20_full_formulary_5layer_audit.py](scripts/v2_20_full_formulary_5layer_audit.py), lines 243–283, the eMAR classification is initially performed on detailed tuples, then reduced to a medication-name mapping.

Consequently, a medication with both therapeutic and excluded product-level configurations can potentially regain excluded records through the name-only join.

The explicit IV-flush exclusion mitigates this problem without eliminating it.

**Required closure:** repair observed investigational prefixes, constrain concentration-based flush rules to appropriate ingredients and contexts, preserve event-level classification through aggregation, and add regression tests for the actual missed strings.

---

## P0-C — R9 has incorrect units and incompatible denominators

File: [v2_36_replicate_R9_ban_adhf_diuretics.py](scripts/v2_36_replicate_R9_ban_adhf_diuretics.py).

### Stage-1 funnel successfully reproduced

I independently obtained:

```text
2,364 ICU stays
→ 1,692 IV-diuretic stays
→ 1,505 admissions
→ 1,431 unique patients
```

This is a genuine achievement.

However, the funnel match conceals an endpoint-denominator discrepancy.

| Stage-1 metric | Published | Independent replay |
|---|---:|---:|
| Final cohort | 1,505 | 1,505 |
| Calculable DE24 | **1,019** | **1,146** |
| Calculable DE72 | 781 | 776 |
| Spearman ρ24 | −0.518 | −0.5241 |
| Q1 AUROC24 | 0.780 | 0.7822 |
| Q1 AUROC72 | 0.769 | 0.7706 |

The DE24 analyzable population is 127 observations larger than published, a 12.5% discrepancy. The article also describes exclusions involving chronic dialysis, early death and incomplete score components that are not faithfully enforced in the reconstruction. [Original BAN-ADHF publication](https://pmc.ncbi.nlm.nih.gov/articles/PMC13445343/)

### Incorrect measurement unit

Lines 391–392 calculate:

```python
de24 = urine_output_24h / dose24_mg
de72 = urine_output_72h / dose72_mg
```

The actual unit is **mL/mg**.

The scorecard labels this `mL/40mg`.

That is a factor-of-40 unit error. The published article and cloned author SQL both use mL/mg.

### Independent high-eMAR reproduction

| Metric | A — ICU | B — eMAR | C — reconciled |
|---|---:|---:|---:|
| Admissions | 501 | 500 | 519 |
| Calculable DE24 | 398 | 380 | 420 |
| Calculable DE72 | 260 | 259 | 268 |
| Median DE24, mL/mg | 18.72 | 21.68 | 16.78 |
| Median DE72, mL/mg | 22.38 | 29.90 | 18.68 |
| Spearman ρ24 | −0.5444 | −0.4749 | −0.5391 |
| Spearman ρ72 | −0.5114 | −0.3723 | −0.5163 |
| Q1 AUROC72 | 0.7970 | 0.7378 | 0.7998 |

All displayed numerical values agree with the saved study results.

### The paired bootstrap has a concealed sample difference

Lines 454–473 select the first ICU stay per admission for the reclassification and common-cohort analyses. The full-rebuild analysis selects exposed stays before deduplication.

The resulting eligibility counts differ:

| Definition | A | B | C |
|---|---:|---:|---:|
| Full arm-specific cohort | 501 | 500 | 519 |
| Reclassification-table positives | 475 | 475 | 494 |

Furthermore, among the nominal 456 common admissions, I independently found:

- A has 360 calculable DE24 observations.
- B has 349.
- C has 370.
- **Only 339 have calculable DE24 under all three arms.**

The bootstrap resamples common subjects, but evaluates each arm using its separately available ratios. It therefore combines measurement and endpoint-availability changes.

Additional unresolved issues include:

- The ±15-minute deduplication rule ignores ingredient and dose identity.
- ICU infusion amounts are assigned by start time without validating exposure crossing a window boundary.
- The auxiliary D arm silently uses A's dose definition.
- No paired DE72 or Q1-AUROC confidence intervals are exported.

The saved DE24 contrasts remain compelling evidence of sensitivity:

| Contrast | Estimate, 95% CI |
|---|---:|
| DE24 C−A | −3.1146 [−5.1262, −0.8957] |
| DE24 C−B | −5.9688 [−9.5852, −3.3534] |
| ρ24 C−B | −0.0531 [−0.0983, −0.0147] |
| ρ24 C−A | +0.0176 [−0.0048, +0.0428] |

**Scientific verdict:** strong evidence that source selection affects calculated dose efficiency. The claim that both single-source pipelines have been conclusively proven wrong is premature.

---

## P0-D — NR-3③ misrepresents the published vasopressin extraction

File: [v2_34_audit_NR3_other2.py](scripts/v2_34_audit_NR3_other2.py).

I reproduced the submitted implementation's results.

| Metric | Result |
|---|---:|
| Full vasopressin admissions | 5,479 |
| v2.2 approximation | 4,113 |
| High-eMAR admissions | 2,617 |
| HC reference-positive without author-style eMAR | 376/680, 55.29% |
| Antibiotic reference-positive without author-style eMAR | 1,977/3,882, 50.93% |
| High-era HC disagreement | 10.22% |
| High-era antibiotic disagreement | 5.52% |

The historical coverage gradient is credible.

The claimed blacklist leakage is substantially less secure.

### Critical SQL versus R mismatch

The original `MIMIC-IV Database.R`, lines 814–823 and 846–851, filters hydrocortisone and albumin using repeated R comparisons:

```r
filter(event_txt != "Not Given")
```

R's `dplyr::filter()` removes rows where the condition is `NA`.

The reconstruction instead uses:

```sql
COALESCE(e.event_txt, '') NOT IN (...)
```

This **retains NULL records**.

My independent decomposition of the reported 2,360 albumin leakage records found:

| Event category | Rows |
|---|---:|
| NULL | **2,342** |
| `in Other Location` variant | 17 |
| Delayed | 1 |
| Total | 2,360 |

**99.24% of the alleged albumin leakage consists of NULL rows that the original R filtering would remove.**

The reconstruction also omits the author's product-unit restrictions in the blacklist summary.

Accordingly, the headline **16.94% albumin blacklist leakage must be withdrawn pending correction**.

### Additional fidelity defects

- The author's antibiotic code explicitly converts missing statuses to administered. That coding concern is genuine.
- I independently reproduced the 389 missing-status antibiotic records in the submitted screening query.
- The screening query uses a narrower antibiotic vocabulary and omits several author exclusions.
- The author anchors antibiotic eligibility to `vasoactivestart`. The reconstruction substitutes `firstavpstart`.
- The 324 blinded hydrocortisone records are candidate rows across the broader extraction, without demonstrating survival through all original eligibility, dose and timing filters.
- The original study requires septic shock, continuous catecholamines and adjunctive vasopressin. A broad vasopressin-admission census does not reproduce that analytic population. [Original vasopressin study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12377302/)

**This is a submission-blocking error because it directly affects claims about another research group's published methodology.**

---

## P0-E — NR-3② overstates contamination of the published endpoint

The original NWICU code genuinely contains:

```sql
event_txt IN ('Confirmed', 'Applied')
```

The original MIMIC-IV SQL genuinely contains:

```sql
anchor_year_group <> '2008 - 2010'
```

Both findings are independently verified.

I reran the NWICU extraction against all **19,196,614 eMAR rows** and reproduced the saved NWICU CSV exactly.

### Verified NWICU findings

| Metric | Result |
|---|---:|
| Relevant candidate medication records | 347,153 |
| Confirmed | 182,737, 52.64% |
| Applied | 164,416 |
| Post-exit Confirmed | 114,206 |
| Post-exit Applied | 118 |
| Author-style cohort | 8,603 |
| Applied-only cohort | 8,643 |
| Common stays | 8,514 |
| Removed / added | 89 / 129 |
| Confirmed-only time zero | 309 |
| Exposure-arm changes | 18 |
| Time-zero shifts exceeding one hour | 174 |
| Candidate Confirmed AP endpoints | 22 |

The mechanistic problem is real.

However, the downstream endpoint implementation is incomplete.

The original `r9.py` calls `asd.cif_contrast()`, which invokes `stats_core.follow_types()` and checks the event against the actual follow-up endpoint. The submitted reconstruction counts events through 168 hours without applying the same competing-exit condition.

My independent timing check found:

| Incident AP events | Author-style | Applied-only |
|---|---:|---:|
| Submitted 168-hour definition | 709 | 698 |
| Occurring by hospital exit | 705 | 698 |
| Occurring by ICU exit | 542 | 538 |

Of the 22 Confirmed candidate events, 18 occurred by hospital exit.

The reported crude HR shift from 0.980 to 1.005 is reproducible under the submitted implementation. It cannot establish that the published competing-risk treatment contrast was invariant.

### MIMIC-IV era asymmetry

The 65,366-stay denominator reconciles correctly. The original anchor rule excludes 1,767 conservatively classified high-eMAR stays.

One additional scorecard correction is required. The reported transition-era 18.1% applies to a particular anchor-year subgroup. Across **all retained transition-era strata**, the corresponding disagreement is:

\[
1,475/7,365 = 20.03\%.
\]

The reported 99.8% ICU-only contribution applies to the retained earliest-era union, rather than the whole 2011–2016 period.

**Verdict:** strong forensic source evidence. Published endpoint contamination remains only partially quantified.

---

## P0-F — R6 is an exposure sensitivity analysis with unresolved causal validity

File: [v2_35_replicate_R6_hf_albumin.py](scripts/v2_35_replicate_R6_hf_albumin.py).

I independently reproduced both Stage-1 thresholds.

| Albumin threshold | Base | Landmark | Treated | Adjusted 28d HR |
|---|---:|---:|---:|---:|
| <3.0 g/dL | 1,323 | 1,180 | 78 | 0.760 [0.491, 1.175] |
| <3.5 g/dL | 3,184 | 2,975 | 127 | 0.785 [0.547, 1.127] |

The published study used an albumin threshold below 3.0 g/dL, retained 1,308 landmark patients and used clone-censor-reweight methodology. Its reported HR was 1.037. [Original R6 study](https://pubmed.ncbi.nlm.nih.gov/43058456/)

### Two consequential deviations

**First, Stage 2 uses the broader <3.5 g/dL population.**

The code defines Stage-2 populations from the entire extracted dataframe. The high-eMAR base contains 1,447 patients, of whom only 608 meet the published <3.0 threshold.

The headline high-eMAR results therefore evaluate a substantially broader population.

**Second, the six-hour landmark does not eliminate immortal-time bias during the subsequent treatment grace period.**

Lines 373–380 classify patients according to future albumin initiation between six and 48 hours. Outcomes are measured from six hours.

Patients dying before later potential initiation accrue to the untreated group. The original clone-censor-weight strategy addresses this design problem differently.

### What remains valid

On the common population:

- 1,347 patients and 321 deaths.
- A misses 34 of 80 C-positive administrations, **42.5%**.
- A versus C κ = 0.7179.
- Missed-group mortality = 26.47%.
- Concordant-exposed mortality = 28.26%.

| Contrast | Estimate, 95% CI |
|---|---:|
| Adjusted RD C−A | −1.2732 pp [−7.9724, +5.7893] |
| Log-HR C−A | −0.0252 [−0.3869, +0.4751] |

This is meaningful evidence of exposure disagreement with an imprecise downstream contrast.

The current scorecard describes the treated-count match as exact. **78 versus 80 is not exact.**

R6 should be classified as a source-informed landmark sensitivity analysis unless the original strategy and eligibility definition are restored.

---

## P0-G — R10's source exposure and ECG interpretation require correction

File: [v2_37_replicate_R10_cef_ppi_qtc.py](scripts/v2_37_replicate_R10_cef_ppi_qtc.py).

### ECG integrity

I verified the local ECG source directly.

| Check | Result |
|---|---|
| Local file | `G:\mimic-iv-ecg\machine_measurements.csv` |
| File size | 182,674,683 bytes |
| Data records | **800,035** |
| PostgreSQL records | **800,035** |
| Distinct ECG study IDs | **800,035** |

The source is consistent with the official open-access [MIMIC-IV-ECG v1.0 dataset](https://physionet.org/content/mimic-iv-ecg/1.0/). I computed the local file's SHA-256 but could not independently match it against a downloadable official checksum.

### Verified reproduction

| Population | N | Adjusted HR |
|---|---:|---:|
| Stage-1 baseline ECG | 7,953 | 1.355 [1.108, 1.659] |
| Stage-1 baseline and follow-up ECG | 4,134 | 1.307 [1.069, 1.600] |
| High-eMAR A | 1,564 | 1.348 [0.892, 2.037] |
| High-eMAR B | 1,839 | 1.324 [0.896, 1.956] |
| High-eMAR C24 | 1,860 | 1.334 [0.908, 1.958] |
| High-eMAR C12 | 1,697 | 1.478 [0.994, 2.199] |

The published estimate is 1.30 [1.10, 1.54], from 5,594 patients. The reconstructed 4,134 baseline-plus-follow-up sample is **26.1% smaller**. The original protocol's >25% baseline discrepancy criterion therefore needs explicit adjudication. [Original R10 study](https://link.springer.com/article/10.1007/s12012-026-10174-z)

### The expansion percentage is incorrect

| Quantity | Verified result |
|---|---:|
| A admissions | 10,938 |
| C admissions | 12,597 |
| C-only admissions | 2,122 |
| A-only admissions | 463 |
| Net additional admissions | 1,659 |
| **Net cohort expansion** | **15.17%** |
| C-only share of C | 16.85% |
| Baseline-ECG expansion | 18.93% |

The requested +16.9% expansion conflates two different denominators.

The timing result is correct:

- 7,144/10,462 = **68.29%** shifted by more than one hour.
- 4,179/10,462 = **39.94%** shifted by more than six hours.
- 87 treatment-group changes.
- 95 baseline ECG eligibility changes.
- 26 QVC outcome changes.

I independently verified that all **156 blinded rows** are ceftriaxone/placebo-labelled records.

### Outstanding methodological problems

1. **Arm B violates its frozen event whitelist.** Lines 61–65 substitute `Confirmed` and `Infusion Reconciliation` for `Delayed Started` and `Started in Other Location`. The actual candidate records include 1,742 Confirmed, 56 Started in Other Location and 24 Delayed Started rows.
2. The medication dictionary differs across arms. For example, the broad `omeprazole` substring consumes esomeprazole before its specific branch.
3. Stage 2 includes patients without follow-up ECG as event-free in the primary survival dataset. The comparable follow-up subsets contain 833 A and 975 C admissions.
4. The reported paired log-HR contrast uses resampling across the full union of subjects. The promised common baseline-ECG analysis is absent.

The verified C−A log-HR difference is −0.0104 [−0.3238, +0.2892].

That interval corresponds to an HR ratio of approximately **0.72–1.34**. Substantial relative changes remain compatible with the observations.

The appropriate conclusion is **no detectable source-associated HR shift with considerable uncertainty**.

---

# 3. Closure assessment of all previous P0 items

| Previous item | Verdict | Independent finding |
|---|---|---|
| P0-01 — repository provenance | **Partial** | SHA conflicts repaired. All ten tree hashes match. Immutable upstream archive equivalence remains unverified. |
| P0-02 — Stage-1 gates | **Open** | Persistent table exists, but multiple results are manually embedded, and exact-reproduction claims are incorrect. |
| P0-03 — Arm C provenance | **Partial** | Production components are invoked. Complete L1–L5 reconciliation is inconsistently implemented. |
| P0-04 — NR-3① cohort | **Substantially closed** | Sepsis timing, threshold counts, parent/child checks and historical discrepancy reproduced. Interpretation still needs restraint. |
| P0-05 — R4 | **Open** | SOFA interval leakage independently demonstrated. |
| P0-06 — R5 | **Partial** | Reconstructed classification appropriate. Skin regex and C24 repaired. Landmark and PSM issues remain. |
| P0-07 — R2 | **Partial** | Vocabulary, reversal, worklist decomposition and cutoff broadly repaired. Temporal implementation and downstream interpretation require qualification. |
| P0-08 — R2 schema | **Closed** | Separate model and worklist CSVs. Exact independent replay. |
| P0-09 — R7 scoring | **Substantially closed** | Affinity, dynamic history and author-style scoring restored. Exact numerical reproduction and prospective validity remain unsupported. |
| P0-10 — R7 denominators | **Closed for counts** | Patient, visit and encounter-type denominators reconcile. |
| P0-11 — census evidence | **Partial** | Complete master dispositions recovered. Negative-control screening closure remains incomplete. |

## Protocol and provenance

The earlier protocol files remain present as separate documents, with earlier modification timestamps than v1.3.

Their current SHA-256 values are:

- v1.1 — `1052EEDBC39519DF93378BE31F5318F0B75D313775D34A0AEC49EBBBBC031A54`
- v1.2 — `3330ABD9A441197F7DAC5EB8170EA114B9B6F1BD5CA75B7340701706A2166997`

I found no independently frozen historical protocol digests or Git history with which to prove that those documents were untouched. Their preservation is plausible but uncertified.

For the ledger, stronger verification was possible.

Removing the two appended post-execution columns and reconstructing the original CSV recovered the exact frozen v1.2 hash:

```text
b7584d99230c065a6cce2b926d948f805e3aa1b40ff1ca54b1223925cb1e2f07
```

The sorted PMCID-list hash also matched.

The current ledger contains **1,142 unique records**, with dispositions reconciling to seven executed Tier-A studies, three eMAR audits and 11 documented exclusions among the 21 extraction-code candidates.

### Remaining provenance limitations

- The provenance manifest takes commit identifiers from the ledger and independently hashes local directories. It never proves that those local files correspond to the exact upstream commit archives.
- R10 and NR-3② each include two local repository directories under a single manifest commit.
- No per-file immutable source manifest is persisted.
- The package version remains **2.1.1** in both `pyproject.toml` and `src/rx2mar/__init__.py`.

The release cannot yet be certified as v2.1.2.

### Negative-control ledger

| Disposition | Records |
|---|---:|
| No medication title term | 156 |
| Code available upon request | 9 |
| No public code URL detected | 5 |
| External URL requiring review | **4** |
| Total | **174** |

The four unresolved supplement records are:

- PMC13812377
- PMC13661955
- PMC13581532
- PMC12065532

The v1.2 search manifest separately reports 147 hidden-code records and 12 paywalled PubMed controls. The new 174-record search does not reconcile those historical denominators.

The URL detector also omits some relevant host patterns and excludes DOI URLs.

**An auditable 174-record screen now exists. A demonstrated zero-missed-repository result remains unsupported.**

---

# 4. Arm B versus Arm C independence

The answer is **study-dependent**.

| Study | Independent B logic | Production components invoked by C | Qualification |
|---|---|---|---|
| R4 | Yes | Ontology, role, route | Orphan routes accepted |
| R5 | Yes | Ontology, role | Medication-only role guard, no production route resolver |
| R2 | Yes | Ontology, role | Custom pharmacy and IV inference |
| R7 | Yes, MIMIC | Ontology, role | Custom AP mapping and encounter logic |
| R6 | Yes | Ontology, role, route | Orphan routes accepted |
| R9 | Separate masks on shared extraction | Ontology, role, route | Shared dose processing and custom deduplication |
| R10 | Separate masks on shared extraction | Ontology, role | Frozen B whitelist violated |
| NR-3① | Author P4 comparison | Ontology, role, route | Forensic comparison |
| NR-3② | Status-based comparison | Custom NWICU extraction | No complete production C execution |
| NR-3③ | Blacklist comparison | Ontology and role for diagnostics | No full downstream C reconstruction |

Production `DrugOntologyV2.from_file()` usage is genuine. The claim in the amendment that every Arm C script imports all three production components is factually incorrect.

The scientifically defensible label is **rx2mar-informed study-specific reconciliation**, accompanied by a per-study table identifying which production layers were actually executed.

---

# 5. Detailed assessment of the repaired studies

## R2 — Excellent technical repair, narrower scientific interpretation

I independently replayed the model and worklist pipelines. All three of the following matched their saved CSVs with zero differing cells:

- `R2_PMC13635169_ivos_results.csv`
- `R2_PMC13635169_ivos_queue_churn.csv`
- `R2_PMC13635169_ivos_worklist_audit.csv`

### Mechanism decomposition

| A+/C− attribution | Patient-days |
|---|---:|
| No C administration in admission | 338 |
| First C administration in future | 65 |
| First C administration less than 24h earlier | 435 |
| First C ≥24h earlier, no recent 36h dose | 1,518 |
| **Total** | **2,356** |

| C+/B− attribution | Patient-days |
|---|---:|
| Requires ICU inputevents | 814 |
| Additional eMAR route/status evidence | 308 |
| **Total** | **1,122** |

Both partitions are mutually exclusive and reconcile exactly.

The clamped reversed-interval sensitivity changes A from 44,336 to 44,420 patient-days. The script detected 12,841 reversed prescription intervals.

### Deployment results

| Metric | Result |
|---|---:|
| Temporal test admissions | 6,244 |
| Unique patients | 5,768 |
| Patient-days | 22,114 |
| Top-decile days | 2,211 |
| Apparent readiness | 44.91% |
| Joint readiness and C36 eligibility | 40.98% |
| C36 ineligible | 8.64% |
| C48 ineligible | 5.02% |
| Joint36 minus apparent | −3.93 pp [−4.90, −3.10] |
| Common-test AUROC C−A | −0.0012 [−0.0037, +0.0010] |

The findings are useful. Three qualifications are necessary.

1. The author computes `min_real_admittime` using elapsed time from the anchor-year origin. The replica uses calendar-year arithmetic. I found one discrepant assignment across 85,242 ICU admissions before final eligibility filtering.
2. The temporal replay contained **186 subjects shared between A training and testing**. The author uses encounter-level temporal splitting, so this needs disclosure and patient-disjoint corroboration.
3. The worklist contrast measures the proportion meeting an added medication-evidence condition. It does not establish clinician error, inappropriate prescribing or clinical harm.

The scorecard also combines an arm-specific A AUROC of 0.8564 with a common-test contrast. The corresponding common-test A and C AUROCs are 0.8572 and 0.8560.

**Verdict:** retain R2 as a key deployment-eligibility benchmark. Avoid calling it a faithful reproduction of the original forecasting architecture. [Original IVOS publication](https://pmc.ncbi.nlm.nih.gov/articles/PMC13635169/)

---

## R5 — The negative exposure-source finding is credible

The PostgreSQL skin regex is corrected:

```sql
TRIM(d.icd_code) ~ '^L0[0-8]'
```

The independent replay found 310 relevant candidate stays with skin infections.

The C24 membership repair also passes. The common A/B/C intersection contains 3,517 stays, of which two are absent from C24. C24 is excluded from the primary paired estimation.

I verified the reconstructed baseline:

| Metric | Reproduced |
|---|---:|
| v2.2-approx stays | 9,159 |
| Unique patients | 8,223 |
| Treated | 1,716 |
| Cox deathtime HR | 1.095 |
| Cox dod HR | 1.142 |
| PSM HR | 1.030 |

Both mortality definitions are implemented. The main Cox analysis uses patient-cluster bootstrap intervals. The paired bootstrap reports 998 valid and two failed replicates.

High-era A versus C κ is 0.9740. There are 25 treatment reclassifications within the 3,517 common stays.

### Remaining concerns

- The reported 24-hour landmark retains survival measured from `sofa_time`, rather than restarting follow-up at the landmark.
- The covariates include subsequent medication duration, ventilation and CRRT information without consistently enforcing landmark availability.
- The landmark HR changes to 1.383 for A and 1.385 for C. These are important sensitivity results and should be prominently reported.
- The larger-sample PSM fallback uses `best_d = cal + 1.0` without a final strict caliper check. The stated caliper can therefore be exceeded.
- The PSM survival model uses conventional uncertainty estimation.
- The apparent 3.9% churn describes approximately the A-side attrition. Symmetric churn is 186/3,703 = **5.02%**.

The primary paired log-HR contrast remains −0.0263 [−0.0907, +0.0341].

**Verdict:** credible low exposure-source sensitivity in this reconstruction. The label `TRUE NEGATIVE CONTROL` and the generalization that prescriptions remain safe should be removed.

---

## R7 — Strong numerical replication, substantial interpretation risk

I independently reran Stage 1 and obtained the saved values.

| Metric | Published | Reproduced |
|---|---:|---:|
| Patients | 1,152 | 1,156 |
| Visits | — | 1,891 |
| Author-labelled RMSE | 0.116 | 0.1165 |
| MAP@3 | 0.490 | 0.4940 |
| Visit-1 MAP@3 | 0.697 | 0.6982 |
| NWICU patients | 32 | 29 |

These are close reproductions. The scorecard's statement of exact three-decimal agreement is false. [Original R7 publication](https://pubmed.ncbi.nlm.nih.gov/41327062/)

The corrected affinity implementation agreed with the cloned author's implementation on an additional 120-row synthetic edge-case comparison.

The K=7 versus source-grid discrepancy is documented correctly. Dynamic history, nonzero outcome eligibility, match-only absolute error and affinity-thresholded MAP@3 are restored.

### Encounter-specific findings

| Encounter group | Visits | Zero Rx records | C AP evidence |
|---|---:|---:|---:|
| EU/Direct Observation | 761 | 97.0% | 60.8% |
| Observation Admit | 93 | 0.0% | 90.3% |
| Strict non-observation inpatient | 235 | 0.9% | 80.0% |
| Total | 1,089 | 68.0% | 67.5% |

The sequence-derived any-AP percentages are lower than these raw event percentages because the sequence constructor removes previously observed medications across patient visits. The scorecard must distinguish these definitions.

The strict inpatient first-AP discordance of 39.6% is verified. NWICU denominators of 29 patients and 37 visits are verified in the saved output.

### Performance shift

| Evaluation | Author MAP@3 |
|---|---:|
| A internal | 0.5240 |
| B internal | 0.3678 |
| C internal | 0.3213 |
| A trained, evaluated on C | 0.2958 |

Paired MAP@3 difference: **−0.2276 [−0.2561, −0.1993]**.

This is the most dramatic predictive benchmark result.

But there is a major issue for prospective interpretation. The replicated feature set includes medication-switch intervals, subsequent lengths of stay and future inter-visit intervals. These are also present in the author implementation.

Further, the evaluation changes the label definition and constructs therapy vocabulary from both source and evaluation datasets.

The experiment establishes sensitivity of retrospective recommender evaluation to medication-source definitions. It does not establish a prospective recommender failure of the same magnitude.

A strict inpatient-only performance table is still needed. Currently, the strict inpatient analysis reports sequence discordance rather than the full corresponding MAP@3 contrast.

---

## NR-3① — Steroid audit largely repaired

I independently reproduced:

| Metric | Result |
|---|---:|
| Full author-CTE sepsis stays | 37,892 |
| Unique patients | 29,600 |
| v2.2 approximation | 30,568 |
| High-eMAR | 12,385 |
| v2.2 Rx-positive stays | 6,246 |
| Rx-positive without P4 evidence | 4,440 |
| Historical disagreement | 71.09% |
| High-era disagreement | 8.71% |
| Blinded medication records excluded | 476 |
| Affected stays | 66 |

The `rn_sus = 1` restriction and suspected-infection timing are present. The reconstructed denominator is close to the published 30,639 external admissions. [Original steroid study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12925864/)

The ≥120 mg analysis deserves precise reporting:

| Population | Original conversion | Alternative conversion | Threshold changes |
|---|---:|---:|---:|
| Full | 1,436 | 1,320 | 116 |
| v2.2 approximation | 776 | 712 | 64 |
| High-eMAR | 1,083 | 997 | 86 |

The route/unit cleaning produced zero threshold changes in the observed data.

The historical 4,440 disagreements establish a coverage problem affecting steroid orders. They do not establish that 4,440 patients actually received sufficient steroids to cross the study treatment threshold.

---

# 6. Master scorecard integrity

Files:

- [Master scorecard builder](scripts/v2_38_build_master_scorecard.py)
- [Stage-1 gates](outputs/replication_v2/stage1_baseline_reproduction_gates.csv)
- [Ten-study scorecard](outputs/replication_v2/pillar5_10study_master_drift_scorecard.csv)

## **Verdict — FAIL for zero transcription drift**

I reran the scorecard builder entirely in memory and compared both generated tables with disk. Both matched.

This confirms deterministic generation. Several values and interpretations are supplied as constants in the generator itself.

### Material discrepancies

| Study | Scorecard problem |
|---|---|
| R4 | Claims strictly pre-inclusion confounding control despite SOFA timing defect |
| R5 | Stage-1 values hard-coded; 3.9% churn denominator ambiguous |
| R6 | Claims exact treated count despite 78 versus 80; omits Stage-2 threshold expansion |
| R7 | Incorrect exact three-decimal reproduction claim |
| R9 | Wrong dose-efficiency units, incorrect exact agreement, concealed endpoint denominators |
| R10 | Mixed expansion denominators and unacknowledged follow-up ascertainment difference |
| R2 | Arm-specific AUROC presented alongside common-test contrast |
| NR-3① | Full-population exclusions and conversion changes mixed with high-era results |
| NR-3② | Subgroup-specific era percentages presented too broadly |
| NR-3③ | Misleading leakage numerator and denominator; marginal eMAR counts presented as reference intersections |

For NR-3③ specifically, the scorecard presents HC as `326/680 Rx+`. The intersection is actually **304/680**, because 376 of the 680 reference-positive admissions lack author-style evidence.

Likewise:

\[
3,882-1,977=1,905
\]

The antibiotic intersection is **1,905/3,882**, rather than 1,910/3,882.

The 326 and 1,910 counts are marginal totals.

The scorecard also compares full-rebuild estimates to common-population paired contrasts without consistently identifying their different denominators. This explains why some displayed contrasts do not equal subtraction of the adjacent arm-specific estimates.

### Required redesign

Each reported numerical result should have machine-readable fields for:

- Source study CSV and unique row key.
- Population and era.
- Exposure definition and measurement units.
- Eligible and endpoint-observable denominators.
- Full-rebuild versus common-population analysis.
- Point estimate, CI and bootstrap counts.
- Published comparator and absolute deviation.
- Reproduction classification.

Narrative severity labels should be generated separately and subjected to scientific review.

---

# 7. Overall empirical weight across Pillars 1–5

## Pillar 1 — Toolkit audit

**Good contextual contribution.**

The nine-comparator matrix documents meaningful variation in medication-source defaults, raw-event handling and administration filtering.

It supports the existence of a methodological gap. It cannot establish the prevalence of erroneous clinical conclusions among downstream users.

## Pillar 2 — Formulary and extraction paradigms

**Strong descriptive infrastructure, pending adjudication.**

Selected 24-hour MIMIC-IV results:

| Medication | Active Rx without administration evidence | Administration without active Rx |
|---|---:|---:|
| Magnesium sulfate | 39.65% | 14.52% |
| Methylprednisolone | 20.82% | 40.31% |
| Insulin | 28.95% | 6.34% |
| Potassium chloride | 49.92% | 8.20% |
| Therapeutic IV heparin | 2.62% | 5.08% |
| Vancomycin | 7.46% | 20.59% |

Two disclosures are essential:

- All **719 rows** of the bilingual formulary adjudication table currently have `Pending_User_Signoff`.
- The saved Pillar 2 and Pillar 3 primary tables predate the latest ontology changes.

The manuscript cannot describe these as completed v2.1.2 human-adjudicated outputs.

## Pillar 3 — Biological triangulation and downstream distortion

**This is potentially the strongest component of the entire manuscript.**

The insulin feedback gradient is particularly persuasive.

| Baseline glucose | Active orders | Without administration evidence |
|---|---:|---:|
| ≤140 | 8,058 | 55.9% |
| 141–180 | 4,740 | 24.5% |
| 181–250 | 4,342 | 10.2% |
| >250 | 4,222 | 2.2% |

This demonstrates highly structured, physiologically dependent exposure disagreement.

Selected paired association shifts from the primary Clock B table:

| Drug–outcome pair | Database | ΔRD, percentage points, 95% CI |
|---|---|---:|
| Methylprednisolone–hyperglycemia | MIMIC-IV | −4.45 [−5.96, −3.09] |
| Methylprednisolone–hyperglycemia | NWICU | −2.01 [−3.00, −1.05] |
| Insulin–hypoglycemia | MIMIC-IV | +0.38 [+0.08, +0.72] |
| Insulin–hypoglycemia | NWICU | +0.25 [−0.02, +0.47] |
| KCl–hyperkalemia | MIMIC-IV | +0.01 [−0.30, +0.31] |
| KCl–hyperkalemia | NWICU | +0.27 [+0.10, +0.47] |
| Magnesium–hypermagnesemia | MIMIC-IV | −0.08 [−0.76, +0.66] |

The active-comparator vancomycin plus piperacillin–tazobactam versus vancomycin plus cefepime analysis is also important:

- Order-based RD = 5.71 pp.
- Administration-based RD = 2.33 pp.
- Difference = **−3.38 pp [−5.19, −1.66]**.

Only eight of 4,128 common admissions switch exposure arms, illustrating how eligibility selection can dominate within-sample reclassification.

The NWICU status findings provide particularly strong additional triangulation. `Confirmed` records occur after discharge in 53.57% of cases, compared with 0.06% for `Applied`. The corresponding heparin aPTT response is also substantially attenuated.

These results support systematic measurement disagreement. They do not make every administration record a validated gold standard.

## Pillar 4 — Quantitative bias analysis

**A useful but decidedly mixed result.**

I independently inspected all 25 temporal masked-benchmark rows.

| Outcome | Naive absolute RD error | Conditional PV with outcome error |
|---|---:|---:|
| Methylprednisolone | 4.77 | 0.04 |
| Magnesium | 1.96 | 3.40 |
| Insulin | 0.06 | 0.68 |
| Potassium | 0.22 | 0.46 |
| Warfarin | 0.03 | 0.02 |

Conditional PV with outcome improves two of five benchmark tasks and worsens three.

Mean absolute log-OR error is 0.1514 for naive Rx and 0.1990 for conditional PV with outcome.

This argues against presenting rx2mar QBA as a universally reliable correction method.

It would be scientifically stronger to present these results as evidence that exposure-error transportability varies across drugs and populations.

## Pillar 5 — Ten-study matrix

**High-value case-based evidence with heterogeneous fidelity.**

| Study | Defensible interpretation |
|---|---|
| R4 | Important crude distortion, adjusted comparison unresolved |
| R5 | Low source sensitivity under reconstructed cohort definitions |
| R6 | Large exposure disagreement, imprecise mortality comparison |
| R10 | Large cohort and timing shifts, imprecise ECG outcome comparison |
| R7 | Major retrospective sequence and evaluation sensitivity |
| R9 | Important dose-ratio sensitivity requiring denominator repair |
| R2 | Stable discrimination with meaningful worklist disagreement |
| NR-3① | Strong historical coverage problem |
| NR-3② | Strong status-semantic and era-selection problem |
| NR-3③ | Credible coverage concern, invalid current blacklist quantification |

### I would reject the proposed “statistically airtight” characterization

The ten studies share databases, source conventions, calendar-era problems and aspects of the same reconciliation logic. They are not ten independent demonstrations.

The three published eMAR papers constitute a small retrieved case series. Their investigation is valuable, especially because the original repositories reveal actual extraction decisions. It cannot support a prevalence estimate for all published eMAR research.

Likewise, the four longer-horizon analyses cannot collectively establish robustness or equivalence. Several confidence intervals allow consequential changes.

The most defensible general finding is:

> Medication-source sensitivity depends on the clinical task, exposure definition, observation process and time scale. Large changes in who is classified as exposed can coexist with relatively small changes in aggregate outcome estimates, while operational eligibility, sequence labels and dose-normalized endpoints can be substantially more sensitive.

That is a worthwhile contribution even if several headline results become smaller after correction.

---

# 8. P1 polish items

After the P0 repairs:

1. Replace `SMOKING-GUN`, `TRUE NEGATIVE CONTROL`, `ground truth`, `massive`, `collapse` and `invariant` with calibrated empirical descriptions.
2. Standardize all study identifiers to `NR3-1`, `NR3-2`, `NR3-3` to avoid character-encoding problems.
3. Report full-bootstrap versus fixed-prediction or influence-score bootstrap distinctions.
4. Export endpoint-specific sample sizes and unsuccessful model-fit diagnostics consistently.
5. Separate medication-event evidence from assumed 12-, 24-, 36- and 48-hour coverage periods.
6. Document drug vocabulary, temporal bounds and source-specific deduplication in a common specification table.
7. Annotate multiple comparisons and distinguish primary outcomes from exploratory sensitivity analyses.
8. Pin the execution environment and reconcile package dependencies, including LightGBM and relevant statistical-library versions.
9. Reconcile the 728-token and 719-token formulary artifacts and their intended versions.
10. Preserve the existing post-execution disclosure throughout the manuscript and supplement.

---

# 9. Realistic journal assessment

The current publisher-reported journal metrics place the four suggested venues in different tiers.

| Journal | Reported IF | Fit | Independent assessment |
|---|---:|---|---|
| [JAMIA](https://academic.oup.com/jamia/pages/about) | 7.1 | **Excellent** | Best primary target |
| [Journal of Biomedical Informatics](https://shop.elsevier.com/journals/journal-of-biomedical-informatics/1532-0464) | 5.9 | Excellent | Strong methodological fallback |
| [Briefings in Bioinformatics](https://academic.oup.com/bib/pages/About) | 7.3 | Moderate | Plausible with substantial computational-method emphasis |
| [npj Digital Medicine](https://www.nature.com/nature-portfolio/about-journals/journal-metrics) | 18.0 | Ambitious | Stretch target requiring stronger independent validation |

### JAMIA — My recommendation

The strongest fit is clinical informatics methodology, particularly the relationship between EHR data semantics and downstream research validity.

A corrected paper combining cross-vendor medication-source characterization, biological triangulation and selected published-code reanalyses would be a credible JAMIA submission.

The project already has sufficient breadth. The remaining challenge is analytical credibility and presentation discipline.

### Journal of Biomedical Informatics

A strong alternative if the manuscript emphasizes the generalizable reconciliation algorithm, data model, exposure-error diagnostics and reproducible evaluation framework.

JBI would also be a sensible first choice if the authors prefer a methods-centered article over the broader empirical narrative.

### Briefings in Bioinformatics

Possible, although less naturally aligned with the primary clinical-data semantics question. A computationally rigorous software and benchmarking contribution would need to dominate the manuscript.

### npj Digital Medicine

The present package does not justify treating this as the expected publication outcome.

A credible attempt would benefit from:

- Independent chart-level administration adjudication.
- External institutional validation beyond reuse of public datasets.
- Clinically interpretable prospective or deployment-oriented evidence.
- Correctly reconstructed original estimands for the strongest Pillar 5 examples.

Additional retrospective case studies alone would provide diminishing returns.

---

# 10. Recommended manuscript framing and title

## Preferred title

**Medication Orders and Administrations Are Not Interchangeable in Electronic Health Record Research**

### Subtitle

**A Cross-Database Evaluation of Exposure Misclassification, Biological Response and Downstream Clinical Analytics**

A more technical alternative for JAMIA:

**Task-Dependent Sensitivity of Clinical Inference and Prediction to Medication Exposure Definitions in Electronic Health Records**

I would use the second title if the objective is to minimize reviewer resistance.

### Recommended central argument

Organize the paper around four linked empirical questions.

1. How frequently do medication-source definitions disagree?
2. Which clinical and documentation processes explain that disagreement?
3. When does disagreement materially change downstream inference or model evaluation?
4. Under which conditions does reconciliation or quantitative bias analysis improve the result?

Use Pillar 3 and the strongest corrected Pillar 5 cases as the central evidence.

R2 and R7 are especially effective for illustrating why aggregate predictive performance can fail to capture changes in deployment eligibility and label construction. R9 provides a complementary example involving an exposure-derived denominator. R5 provides valuable counterevidence against universal distortion.

Keep the remaining studies in a transparent complete matrix and supplementary report.

---

# Final decision

| Decision | Recommendation |
|---|---|
| Release rx2mar v2.1.2 | **No** |
| Certify all prior P0 items closed | **No** |
| Certify all ten studies as faithful replications | **No** |
| Retain the ten-study research package | **Yes** |
| Consider the underlying work scientifically valuable | **Yes** |
| Pursue JAMIA after correction | **Yes** |
| Submit immediately | **No** |

**My recommended next action is a bounded v1.4 fidelity-correction amendment.** Repair the demonstrated ontology failures, R4 temporal leakage, R9 units and endpoint populations, NR-3② competing-exit handling, NR-3③ R-filter semantics, R6 eligibility and causal classification, and R10 event and ECG definitions. Then regenerate the master tables exclusively from persisted numerical outputs.

Do not expand the study count further until those corrections are independently verified.

The underlying project has a credible publication-quality contribution. Its strongest current evidence concerns **task-dependent medication exposure measurement error**, and that contribution will survive a substantially more conservative manuscript than the present scorecard suggests.

**Final sign-off withheld.** No workspace files were changed.