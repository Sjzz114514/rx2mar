# Pillar 5 — Post-execution forensic fidelity audit

**Editorial decision: HOLD final v4 figures. Major methodological corrections required.**

The scientific opportunity is genuine. The current evidence supports a potentially strong clinical-informatics paper, especially for *JAMIA*. However, the executed package does **not yet support a claim of five faithful published-study replications**.

I found multiple material discrepancies, including several that change the interpretation of headline findings. Importantly, the underlying medication-source discordance survives critical examination.

I inspected all five scripts, all 23 CSVs in `outputs/replication_v2/`, both protocol versions, the five local author repositories, the production ontology and relevant upstream evidence tables. I independently reran selected extractions, estimators and diagnostic comparisons against the local PostgreSQL database in read-only transactions and the NWICU raw files.

No workspace files were modified. The additional diagnostic calculations below are post hoc forensic checks, separate from the frozen analyses. I did not independently regenerate every bootstrap replicate or the entire upstream Pillars 1–4 pipeline.

---

## 1. Executive verdict

| Study | What survives scrutiny | Principal problem | Verdict |
|---|---|---|---|
| **NR-3** | Severe historical eMAR ascertainment failure | Missing author sepsis-timing restriction, incomplete route verification, incorrect interpretation of 4,767 | 🔴 P0 |
| **R4** | Genuine, statistically detectable crude mortality RD displacement | Outcome boundary, post-index covariates, estimator mismatch, unstable significance crossing | 🔴 P0 |
| **R5** | Genuine small paired exposure-substitution estimate | Author matching and adjustment pipeline insufficiently reproduced | 🔴 Fidelity P0, quantitative result valuable |
| **R2** | Reproducible stewardship queue discordance | Incorrect attribution of discrepancies, altered antibiotic vocabulary, temporal split mismatch | 🔴 P0 |
| **R7** | Large source-dependent medication-label differences | Material affinity and evaluation implementation discrepancies, incorrect denominators | 🔴 P0 |

### The five most consequential discoveries

1. **R7's RMSE discrepancy is largely explained.** Reinstating the authors' affinity function and scoring conventions brought the error from approximately **0.320 to 0.120**, close to the published 0.116.
2. **R4's significance crossing is unstable.** Sorting the identical 5,623 patients by `subject_id` before fitting eliminated the claimed NS-to-significant transition.
3. **R2's 2,097 “stopped >36h” classification is incorrect.** Exactly 500 of those days fail the first-administration timing requirement.
4. **NR-3's 4,767 is an overstatement of the author-cohort finding.** Applying the omitted author timing restriction reduces the corresponding count to **4,489** in the version-approximate population.
5. **Three script commit identifiers disagree with the frozen repository ledger.** This is a serious provenance defect for a computational reproducibility paper.

These findings warrant correction before manuscript production.

---

## 2. Cross-study protocol compliance

### File reference convention

All paths below are relative to:

`G:\LLM study New\rx2mar\`

| Alias | File |
|---|---|
| P11 | `outputs/replication_v2/PREREGISTERED_REPLICATION_PROTOCOL.md` |
| P12 | `outputs/replication_v2/PREREGISTERED_REPLICATION_PROTOCOL_v1_2_AMENDMENT.md` |
| S28 | `scripts/v2_28_replicate_R4_causal_albumin.py` |
| S29 | `scripts/v2_29_replicate_R5_sepsis_P2Y12.py` |
| S30 | `scripts/v2_30_audit_NR3_ajagesar_4level.py` |
| S31 | `scripts/v2_31_replicate_R2_ivos.py` |
| S32 | `scripts/v2_32_replicate_R7_scz_dualdb.py` |

`OUT/` denotes `outputs/replication_v2/`. Author-source paths are relative to their corresponding directory under `OUT/cloned_repos/`.

### 🔴 P0-01 — Repository provenance mismatch

I compared the script headers directly against the frozen 1,142-record ledger.

| Study | Script header, L3 | Frozen ledger SHA prefix | Ledger line |
|---|---|---|---:|
| NR-3 | `efeaa6d4` | `efeaa6d4` | 227 |
| R4 | `c9bce9c421` | `c9bce9c421` | 461 |
| R5 | `d507e0dd01` | `361c6613bf` | 541 |
| R2 | `0421b60693` | `6060771ee3` | 69 |
| R7 | `00f88c31a6` | `07797641b9` | 268 |

**Evidence:** `OUT/prisma_1142_complete_master_ledger.csv`, indicated lines. P11 L42–46 requires exact commit pinning.

The local repository directories contain extracted source files without Git history. The downloader retrieves `HEAD.zip`, reads the archive comment and selectively extracts code files.

**Source:** `scripts/v2_19e_zip_audit_40_repos.py` L103–107, 147–165.

I cannot establish from these folders alone which conflicting commit generated the executed analysis.

**Required correction:** Reconcile all five full SHAs, verify source-file SHA-256 values against immutable commit archives, and preserve the resulting manifest.

### 🔴 P0-02 — Stage 1 was not consistently completed

P11 L54–55 and L65–72 require baseline verification of cohort, exposure and primary estimate before exposure substitution.

| Study | Actual Stage-1 implementation |
|---|---|
| R4 | Counts and mortality summaries, without baseline reproduction of the published adjusted estimate. S28 L351–376 |
| R5 | Approximate cohort, Cox and matching pipeline with material methodological changes. S29 L565–578 |
| R2 | Broad ICU admission and IV prescription counts. No published test-set or predictive-performance reproduction. S31 L149–184 |
| R7 | Cohort and a different CF evaluation. S32 L627–634 |
| NR-3 | Dedicated extraction audit, appropriately separate from Stage-2 replication |

The correct designation today is **four source-informed reanalyses and one dedicated eMAR forensic audit**.

A failed or incomplete Stage 1 is reportable research evidence. The protocol does not authorize treating it as a completed faithful reproduction.

### 🔴 P0-03 — Arm C is inconsistently identified as `rx2mar v2.1.1`

The production implementation uses:

- `configs/drug_ontology_v2.json` L2–26.
- `src/rx2mar/ontology.py` L718–758.
- `scripts/v2_10a_build_mimic4.py` L281–335, 385–392, 462–479.

P12 L55–56 specifies a reconciled, route-guarded implementation with unsupported mappings explicitly documented.

The replication scripts instead implement study-specific SQL and manually assembled event lists.

| Script | Material divergence |
|---|---|
| S28 L136–166 | Albumin substring matching and expanded ICU item IDs |
| S29 L133–155 | eMAR-only P2Y12 identification |
| S30 L154–193 | Bespoke steroid eMAR regex without ICU union |
| S31 L241–319 | Pharmacy-route resolution and manually selected antibiotic ICU IDs |
| S32 L478–509 | Substring AP mapping, hard-coded statuses and partial ICU union |

For example, S29 L52–58, S31 L115–121 and S32 L66–72 include `Documented in O.R. Holding`, which is absent from the production given/continuation lists at ontology L5–26.

Arm B generally preserves the independent ten-action whitelist. However, R2 derives B from a larger C-filtered event population, introducing implementation coupling even though the specified B statuses are a subset.

**Required correction:** Either execute the production engine with validated study-specific ontology extensions or label C as a **study-specific rx2mar-informed reconciliation algorithm**. Document unsupported drugs, route resolution, exits, source contributions and residual ambiguities.

### 🟠 P1 — High-eMAR guard and sensitivity completeness

The admission-level calculation is implemented consistently in the relevant primary analyses.

- S28 L76–77, 355–357.
- S29 L87–89, 582.
- S30 L67–68, 226–234.
- S31 L199–206.
- S32 L393, 637.

This substantially improves on standalone anchor-group filtering. Nevertheless, avoid the protocol's assertion of “100% guaranteed” coverage. Calendar inference remains approximate, and era eligibility does not establish encounter-specific medication completeness. [PhysioNet MIMIC-IV documentation](https://www.physionet.org/content/mimiciv/3.0/)

P12 L37–41 also specifies cross-boundary sensitivity. Only R4 exports a combined strict-plus-cross-boundary analysis. R5, R2 and R7 lack the corresponding exported sensitivity results.

---

# 3. NR-3 — Ajagesar steroid exposure

**Author directory:** `PMC12925864__ajagesar_causal_learning_for_sepsis_steroid_responders/`

**Output:** `OUT/NR3_PMC12925864_4level_forensic_audit.csv`

## 3.1 What is correctly reproduced

The central author steroid query is translated accurately in several important respects.

| Component | Author `_Extraction.py` | S30 | Finding |
|---|---:|---:|---|
| 18 case-sensitive medication strings | 944–963 | 29–36 | Pass |
| Nine event statuses | 964–974 | 37–40 | Pass |
| Dose string exclusion | 975–976 | 103–104 | Pass |
| Conversion factors | 913–932 | 43–53 | Pass |
| Integer-hour boundaries | 977–979 | 105–107 | Pass |
| Stay-level cumulative dose | 983–989 | 144–145 | Pass |
| ≥120 mg classification | `_PreProcessing.py` 377–382 | 224–225 | Pass |

The integer-hour implementation correctly reproduces the unusual exclusion of the first ICU hour and the last incomplete hour before ICU discharge.

## 3.2 Multi-child and otic findings

I independently reproduced the following against the local database.

| Diagnostic | Verified result |
|---|---:|
| Dose-bearing detail rows | 21,718 |
| Unique eMAR events | 16,661 |
| Non-numeric doses | 0 |
| Hydrocortisone-acetic acid rows | 0 |
| Multi-child events | 3,647 |
| Exactly equal numeric child sums and parent due doses | 3,646 |
| Missing numeric parent due dose | 1 |
| Child sums exceeding 110% of due dose | 0 |
| ≥120 mg classification changes under implemented cleanup | 0 |

**Evidence:** S30 L79–152 and output L2–6.

The theoretical systematic multi-tablet inflation concern is convincingly cleared for these observed events.

However, two qualifications matter.

- S30 L140 uses `np.isclose(..., rtol=0.05)`. My independent equality check confirmed that the 3,646 are also numerically exact.
- Every one of the 21,718 retained child rows had a missing route. Checking the parent records separately yielded 12,960 missing routes, 3,063 PO and 638 NG.

Consequently, zero observed otic-string events is verified. Universal route validity remains unestablished.

S30 L147 also describes a pharmacologic conversion sensitivity that L148–152 never implements. The code retains `mp_eq_raw`.

## 3.3 🔴 P0 — Missing author cohort restriction

This is the most important NR-3 defect.

The authors construct their own sepsis population using:

`pipeline/_Extraction.py` L776–863.

Specifically, L861–863 requires:

```sql
rn_sus = 1
AND TIMESTAMP_DIFF(
    s1.suspected_infection_time,
    icu.icu_intime,
    HOUR
) < 24
```

S30 L63–75, L81–85, L156–160 and L204–208 use the general derived Sepsis-3 population without this condition.

I reapplied the omitted timing restriction to the local derived cohort.

| Population | Executed stays | Timing-restricted stays | Executed Rx+/P4-zero | Timing-restricted Rx+/P4-zero |
|---|---:|---:|---:|---:|
| v2.2 approximate | 32,856 | 30,568 | 4,767 | **4,489** |
| Pre-eMAR | 14,385 | 13,603 | 2,984 | **2,815** |
| High-eMAR | 14,205 | 12,385 | 372 | **338** |

This diagnostic isolates the missing restriction. Full equivalence still requires executing the authors' complete sepsis CTE against the relevant release.

## 3.4 🔴 P0 — “4,767 steroid-treated patients dumped into controls” is unsupportable

The executed output L3 establishes:

- 32,856 version-approximate stays.
- 6,754 qualifying steroid prescriptions.
- 4,767 prescription-positive stays with zero detected author-equivalent dose.
- 884 high-dose classifications.

The authors classify ≥120 mg as treated and impute missing treatment as zero.

**Source:** `pipeline/_PreProcessing.py` L377–382, 386–398, 454–456.

A steroid prescription does not establish administration, cumulative dose ≥120 mg or erroneous treatment classification. Furthermore, the 4,767 spans multiple eras.

The stronger defensible result is:

> In the historical population, thousands of admissions had systemic corticosteroid orders despite complete absence of qualifying eMAR-derived exposure under the published extraction logic. Historical treatment classification was therefore vulnerable to systematic nonascertainment.

### Additional P1 issue

The 131 additional eMAR-positive stays are not automatically genuine recovered treatments. My extraction identified numerous `Hydrocortisone study drug` records among the additional rows.

S30 L171–191 does not exclude blinded study medications, and its route regex contains broad substrings such as `pr`, `od` and `os`.

**Verdict:** Retain NR-3 prominently after fixing the cohort and wording. It is powerful evidence of historical source availability failure.

---

# 4. R4 — Causal albumin study

**Author directory:** `PMC11790099__soda-inria_causal_ehr_mimic/`

**Output:** `OUT/R4_PMC11790099_causal_albumin_results.csv`

## 4.1 Baseline reconstruction

I reproduced these counts directly.

| Population | N | Albumin exposed |
|---|---:|---:|
| Published narrative | 18,121 | 3,559 |
| Local anchor-group approximation | 19,841 | 3,801 |
| Local admission-year upper bound ≤2019 | 18,804 | 3,653 |
| Full v3.1 | 20,951 | 3,976 |
| Strict high-eMAR | 5,623 | 925 |

The admission-year approximation is closer to the narrative benchmark.

There is also an inconsistency in the published material itself. The [PLOS article narrative](https://journals.plos.org/digitalhealth/article?id=10.1371%2Fjournal.pdig.0000721) reports 18,121, whereas the [published table](https://journals.plos.org/digitalhealth/article/file?id=10.1371%2Fjournal.pdig.0000721&type=printable#page=8) reports 18,421.

Both benchmarks should be documented.

## 4.2 Extraction fidelity

| Component | Assessment |
|---|---|
| First ICU stay, age and LOS | Substantially faithful. S28 L57–94 versus `caumim/framing/utils.py` L60–90 |
| Nine crystalloid item IDs and first-event selection | Faithful. S28 L95–114 versus `caumim/framing/albumin_for_sepsis.py` L61–101 |
| Original albumin item IDs | Faithful. S28 L117–123 versus author L130–156 |
| Strict albumin after crystalloid | Faithful for A. S28 L234 versus author L162–181 |
| 28-day mortality | Material boundary mismatch |
| Covariates and adjusted estimators | Material methodological changes |

### 🔴 P0 — Outcome boundary

The authors use:

```python
days_to_death = (dod - inclusion_start).dt.days
days_to_death <= 28
```

Author framing L210–218.

S28 L108 uses continuous elapsed days ≤28.

My direct comparison found **1,397 versus 1,406 deaths** among the strict 5,623 stays.

The unadjusted B−A difference remains similar after correcting this boundary, approximately −2.47 pp. The finding survives, but faithful reproduction requires the original definition.

The survival restriction is also unusual. Author `framing/utils.py` L82–88 compares integer hours against `1/24`, while S28 L93 uses continuous hours against `1/24`. Neither implementation establishes the stated 24-hour survival requirement.

Preserve the author implementation for fidelity and separately evaluate a genuinely 24-hour restriction.

### 🔴 P0 — Asymmetric albumin discovery

S28 L117–166:

- A selects the earliest pump record overall and subsequently applies the ICU window.
- B selects the earliest eMAR record already restricted to ICU time.
- C combines broader eMAR statuses and four ICU item IDs before selecting the earliest qualifying event.

I verified that the additional ICU IDs are human albumin 20% and 4%. The original author uses only 25% and 5%.

The eMAR regex does not explicitly enforce either concentration or IV route.

Consequently, C−A combines source reconciliation, concentration expansion, event filtering and timestamp selection.

## 4.3 Why the crude difference moves by −2.49 pp

This finding is real under the executed definitions. I independently reconstructed the discordance cells.

| A pump | B eMAR | Stays | Deaths | Mortality |
|---|---|---:|---:|---:|
| 0 | 0 | 4,672 | 1,182 | 25.30% |
| 0 | 1 | 26 | 9 | 34.62% |
| 1 | 0 | **101** | **44** | **43.56%** |
| 1 | 1 | 824 | 162 | 19.66% |

**Source:** S28 L117–166, 224–237. Derived directly from the read-only extraction.

The eMAR-only rule moves a disproportionately high-mortality subset out of the pump-exposed group. Of the 101 A-positive/B-negative stays, 58 lacked a qualifying B timestamp altogether. The remainder require timing and sequencing adjudication.

This explains the crude association displacement far better than a comparison of marginal exposure counts.

| Estimator | A | B | C | B−A, 95% CI |
|---|---:|---:|---:|---:|
| Crude RD | −3.08 | −5.57 | −3.36 | **−2.49 [−4.07, −0.96]** |
| Regularized logistic AIPW | −4.44 | −5.64 | −4.51 | −1.19 [−3.44, 1.30] |
| RF AIPW | −4.48 | −5.31 | −4.80 | −0.83 [−2.37, 0.70] |

All values are percentage points. Output L2–24.

## 4.4 🔴 P0 — The significance flip is unstable

I independently reproduced the saved strict-population adjusted estimates and paired intervals. The RF rerun used one worker because the read-only environment prevented the original parallel backend from initializing.

I then repeated the same calculations after sorting by `subject_id`, without changing any observations or model settings.

| AIPW model | Original A estimate | Sorted A estimate | Original B estimate | Sorted B estimate |
|---|---:|---:|---:|---:|
| Regularized logistic | −4.44 [−8.50, 0.27] | **−4.36 [−8.61, −0.08]** | −5.64 [−10.28, −0.60] | −6.00 [−10.93, −1.48] |
| RF | −4.48 | −4.37 | −5.31 | −5.37 |

The ordered regularized-logistic B−A contrast was −1.64 pp [−4.49, 0.89].

The apparent significance transition disappeared.

**Cause:** S28 L307–313 stratifies on treatment and outcome separately for each arm. The SQL result has no final stable ordering at L262–279. Consequently, changing exposure definitions or row order changes the fitted folds.

**Editorial ruling:** Remove the significance-flip headline. Retain the crude paired difference, and explicitly report the adjusted uncertainty.

## 4.5 AIPW and bootstrap validity

The pseudo-outcome equation at S28 L333 is algebraically correct and matches `caumim/inference/utils.py` L191–197.

The paired difference bootstrap at S28 L337–345 and 420–426 is defensible as a **fixed cross-fitted influence-score bootstrap**. I confirmed one row per subject in this cohort.

It is not an exact full-pipeline bootstrap.

Additional discrepancies:

- S28 L297–302 imputes and scales before cross-fitting.
- S28 L315–321 uses logistic and RF classifiers as both outcome and treatment models.
- Author `caumim/experiments/configurations.py` L13–40 specifies Ridge and RF **regressors** for outcomes and tuning grids.
- Author `caumim/experiments/sensitivity_albumin_for_sepsis.py` L42–65 specifies a different estimator grid, aggregation strategy, seed and bootstrap configuration.
- Author `caumim/variables/utils.py` L96–107 restricts event features to inclusion time. S28 L181–223 uses information extending through the first ICU day, and antibiotics up to 24 hours beyond inclusion.

The last discrepancy permits adjustment for post-treatment variables.

**Verdict:** R4 is compelling evidence of differential medication ascertainment and crude association distortion. It currently provides insufficient evidence of a robust change in adjusted causal conclusions.

---

# 5. R5 — Sepsis and P2Y12 inhibitors

**Author directory:** `PMC11167871__simpleseasalt_sepsis_p2y12/`

## 5.1 The dictionary row-index problem is real

The author source `1_data_extraction.R` L316–361 and L409–431 defines multiple ICD phenotypes by physical dictionary row position.

I inspected the corresponding physical sequence of the locally loaded v3.1 PostgreSQL dictionary.

| Author selection | Intended phenotype | Observed v3.1 physical-row example |
|---|---|---|
| Row 2313 | Diabetes | `2468`, thyroid disorder |
| Row 26410 | COPD | `I8390`, varicose veins |
| Row 26414 | COPD | `I85`, esophageal varices |
| Row 24867 | Ischemic stroke | `I213`, acute myocardial infarction |
| Row 53119 | GI bleeding | `S3534`, vascular injury |

This establishes the failure of portability to the locally loaded ordering.

However, PostgreSQL physical order is not an authoritative reconstruction of the original v2.2 CSV. Definitive attribution to a particular release change requires the original ordered dictionary or a verified release-specific code crosswalk.

There is also a literal malformed pipe at author L354, `diagnoses % >%`, which requires a documented syntax repair.

### Critical distinction

S29 L216–247 replaces positional slices with newly constructed clinical ICD definitions. This is a reasonable salvage analysis, but the resulting code lists cannot be described as verified exact author definitions.

One implementation error is immediately visible at S29 L243:

```sql
LIKE 'L0[0-8]%%'
```

PostgreSQL `LIKE` does not recognize bracket character classes. This fails to implement the intended ICD-10 skin-infection pattern.

## 5.2 🔴 P0 — Cohort and adjustment discrepancies

My independent baseline reconstruction produced:

| Funnel stage | Published/script benchmark | v2.2 approximate | Full v3.1 |
|---|---:|---:|---:|
| Aspirin | 16,052 | 17,998 | 19,509 |
| Age and ICU LOS | 10,427 | 11,721 | 12,899 |
| First ICU | 9,180 | 10,327 | 11,333 |
| Exclude two P2Y12 types | 9,132 | 10,273 | 11,256 |
| Diagnosis availability | 8,389 | **10,269** | **11,252** |

The approximate final population differs by **22.4%** from the stated benchmark.

There is also an arithmetic inconsistency in the author source. `1_data_extraction.R` L570–574 reports 9,132 remaining, zero removed by duration, then four removed with 8,389 remaining. Those statements cannot simultaneously hold.

Further material departures:

| Issue | Author source | Executed implementation |
|---|---|---|
| Medication aggregation | `1_data_extraction.R` L50–63, 201–219, admission-level aggregation | S29 L98–115, stay-level |
| Duration eligibility | L532–538 | S29 L455–467 omits it |
| Heparin duration | L236–257, first-to-last calendar-day span | S29 L190, maximum individual order duration |
| Missing data | L604–619, RF MICE | S29 L343–346, median imputation |
| Infection classification | L409–454 | S29 L238–244, 328–331, collapsed phenotypes |
| Matching | `2_statistics_psm.R` L27–45, MatchIt optimal GLM | S29 L401–438, regularized logistic, logit-scale assignment and greedy fallback |
| Matched Cox | `4_survival_analysis_psm.R` L116–151 | S29 L437–439, treatment-only model |
| Total Cox | Author L196–207 | S29 L350–369, different covariate specification |

The published study reports 1,701 matched pairs and HR 1.14 [0.95–1.36]. [Published R5 study](https://pubmed.ncbi.nlm.nih.gov/38862910/)

The current execution is an informative reconstruction of the medication question, with substantial changes to the statistical pipeline.

## 5.3 Quantitative findings independently verified

### Analysis A — Entire eligible cohort rebuild

`OUT/R5_PMC11167871_analysisA_full_rebuild.csv` L2–5.

| Arm | Stays | Unique patients | Exposed | Adjusted HR |
|---|---:|---:|---:|---:|
| A | 3,662 | 3,388 | 606 | 1.037 [0.840, 1.280] |
| B | 3,558 | — | 577 | 1.062 [0.851, 1.326] |
| C | 3,558 | 3,293 | 577 | 1.062 [0.851, 1.326] |
| C24 | 3,613 | — | 597 | 1.067 [0.860, 1.324] |

I reproduced the A and C full-cohort Cox coefficients directly.

The full-rebuild C−A logHR point difference is **+0.0245**.

### Analysis B — Common intersection

`OUT/R5_PMC11167871_analysisB_common_paired_bootstrap.csv` L2–17.

I verified the 3,517-stay common population contains **3,254 unique patients**.

| | C unexposed | C exposed |
|---|---:|---:|
| A unexposed | 2,930 | 8 |
| A exposed | 17 | 562 |

Only **25/3,517 (0.71%)** changed binary P2Y12 classification.

I independently obtained:

- A logHR = 0.0990052.
- C logHR = 0.0724931.
- C−A logHR = **−0.0265121**.

The saved paired interval is [−0.0930, 0.0361], equivalent to an HR ratio of 0.974 [0.911, 1.037].

The mortality RD contrast is −0.1251 pp [−0.7577, 0.4408].

These results are internally coherent. The opposite signs in Analysis A and B demonstrate the contribution of eligibility changes.

### Bootstrap and endpoint concerns

- S29 L477–528 correctly resamples patient clusters jointly and refits the models.
- S29 L515–521 silently discards unsuccessful bootstrap iterations.
- S29 L632 runs 300 iterations despite the header claiming 500.
- S29 L617 maps absent C24 cohort members to untreated. I found **two** such members in the common population.
- S29 L368–374 uses ordinary model-based standard errors despite repeated patients in Analysis A.
- S29 L334–340 uses admission `deathtime` for the primary endpoint. I obtained 588 events under this definition versus 750 using the separately implemented `dod` definition.

The last distinction matters greatly when describing 30-day mortality.

The original design also determines treatment using medication information accumulated after baseline. This creates a risk of immortal-time and treatment-opportunity bias. Preserve it for source fidelity and evaluate temporally valid exposure assignment separately.

### Does the null strengthen credibility?

**Yes. Strongly.**

R5 provides an important counterexample to any assertion that exposure substitution universally produces large effects. The paired interval also excludes the prespecified ±0.18 logHR magnitude threshold under the implemented common-cohort model.

Report it as a **small, precisely bounded estimate of source sensitivity under the reconstructed model**. Avoid claiming formal equivalence or successful replication of the original matched treatment effect.

---

# 6. R2 — IV-to-oral antibiotic stewardship

**Author directory:** `PMC13635169__safehr-data_ivos-model-public/`

## 6.1 Author implementation fidelity

The following components are substantially correct:

- 09:00 daily grid and 48-hour lookback.
- 24 hours since first IV antibiotic.
- Strict upper bound at stop plus 36 hours.
- Twelve-hour forecast and three-hour bins.
- Five physiological criteria.
- Minimum ten historical measurements.
- LightGBM tabular hyperparameters.

**Author sources:**

- `primitivo_model/data/criteria.py` L14–127, 130–179, 285–293.
- `primitivo_model/data/generator.py` L165–188.
- `primitivo_model/data/mimic/datasets.py` L7–26.
- `primitivo_model/cli/tabular.py` L446–478.

**Local:** S31 L124–145, 366–522, 612–617.

## 6.2 🔴 P0 — Incorrect Stage-1 benchmark interpretation

The script assumes that 6,333 test encounters imply approximately 42,220 total encounters through division by 15%.

The authors' active MIMIC data source has a **temporal test cutoff of January 1, 2019**.

- `primitivo_model/data/sources.py` L48–54, 64–67, 89–95.
- `primitivo_model/data/splitting.py` L110–135.

S31 L149–184 counts ICU admissions with IV prescriptions, while L599–606 creates a new random subject-disjoint 70/30 split.

Those are different validation designs.

In addition, the published system's principal contribution is probabilistic physiological forecasting. The local LightGBM approach corresponds to a tabular comparator. [Published Nature Communications study](https://pmc.ncbi.nlm.nih.gov/articles/PMC13635169/)

**Required correction:** Reproduce the original temporal test cohort and applicable tabular benchmark before claiming model replication. Describe the present experiment as a stewardship eligibility and tabular prediction reanalysis.

## 6.3 🔴 P0 — Antibiotic vocabulary and interval changes

The local `ABX_REGEX` at S31 L41–58 differs from the author SQL at `data/mimic/preprocess.py` L656–829.

Examples include:

- Author terms absent locally, including amphotericin and anidulafungin.
- Local additions including ertapenem, imipenem, daptomycin, tigecycline and colistin.
- Broader local bicillin matching.

S31 L225 also substitutes start time for missing stop time. L391 changes every reversed interval into a zero-duration interval.

I independently found **11,142 reversed IV prescription rows** among 141,449 locally selected rows.

An isolated read-only sensitivity using the author vocabulary and unmodified intervals, while retaining the local analysis grid and measurement requirements, yielded:

| Queue comparison | Days |
|---|---:|
| Both implementations eligible | 44,336 |
| Local A only | 189 |
| Author-rule approximation only | 2 |

This is relatively small in the marginal population. It is material relative to the discordant subset.

## 6.4 The discrete-eMAR question

**Your mapping is scientifically defensible as a comparison of operational eligibility rules. It is insufficient as validation of true ongoing IV therapy.**

The author prescription rule effectively evaluates:

\[
t_{\text{start}}\le t<t_{\text{stop}}+36h
\]

The discrete eMAR implementation evaluates:

\[
t_{\text{dose}}\le t<t_{\text{dose}}+36h
\]

A multi-day order remains eligible throughout its recorded duration and for another 36 hours. A discrete administration contributes only the subsequent 36-hour interval.

That asymmetry can emerge through:

- Orders continuing after the last administered dose.
- Intentionally prolonged dosing intervals.
- Renal dosing and monitoring-based redosing.
- Delayed or withheld administrations.
- Missing administration records.
- Differences in the first recorded administration time.
- Infusion duration captured in ICU inputevents.

The 48-hour sensitivity is useful. It does not resolve the fundamental difference in the time anchors.

### Mandatory manuscript caveat

> Prescription-based eligibility incorporates the recorded duration of an order, whereas administration-based eligibility reflects time since documented administration or infusion completion. Disagreement therefore combines differences in documentation, dosing schedules, treatment initiation and discontinuation, and the operational definition of ongoing therapy. Administration-based eligibility was not independently adjudicated as clinical ground truth.

This caveat is essential.

## 6.5 Independently verified queue churn

`OUT/R2_PMC13635169_ivos_queue_churn.csv` L2.

I reproduced all four main queue sizes independently.

| Metric | Verified |
|---|---:|
| A eligible days | 44,525 |
| B eligible days | 41,404 |
| C eligible days | 42,537 |
| C48 eligible days | 44,739 |
| A+/C− at 36 h | 2,438 (5.48%) |
| A+/C− at 48 h | 1,369 (3.07%) |
| C+/A− at 36 h | 450 (1.06%) |

This is credible evidence for source-sensitive worklist construction.

### 🔴 P0 — Incorrect mechanism attribution

S31 L568–580 assigns every A+/C− day from an admission with any C event to `phantom_stopped`.

I reconstructed the actual mutually exclusive reasons.

| Reason for A+/C− | Days |
|---|---:|
| No recorded C event during admission | 341 |
| First C event still in the future | 69 |
| First C event within preceding 24 hours | 431 |
| First event ≥24 hours earlier, no qualifying recent C interval | 1,597 |
| **Total** | **2,438** |

Therefore, the exported **2,097 stopped >36 hours** is incorrect.

A second attribution error appears at L580 and L745. Of the 1,133 C+/B− days labeled ICU pump blindness, **318 qualify using C's eMAR component alone**.

Only 815 require the ICU component under this deletion analysis.

Rename and recompute both mechanisms before publication.

## 6.6 Worklist precision and model performance

`OUT/R2_PMC13635169_ivos_results.csv` L7, 9–11.

`OUT/R2_PMC13635169_ivos_paired_bootstrap.csv` L2–12.

| Outcome | Estimate | 95% CI |
|---|---:|---:|
| Common-test C−A AUROC | −0.0016 | −0.0041 to 0.0007 |
| Common-test B−A AUROC | −0.0031 | −0.0057 to −0.0005 |
| Top-decile joint eligibility/readiness loss, 36 h | −3.45 pp | −4.90 to −2.51 |
| Corresponding loss, 48 h | −1.76 pp | −2.93 to −0.84 |
| Top-decile C-ineligible fraction, 36 h | 7.26% | 5.70–9.24% |
| Top-decile C-ineligible fraction, 48 h | 4.11% | 2.71–6.05% |

The most interesting result is stable discrimination alongside meaningful queue disagreement.

However, S31 L638–647 defines actionable readiness as:

```python
y_actionable_36 = (y_app == 1) & c_ver36
```

The resulting precision can only decrease by construction. It measures the proportion of ranked days meeting **both** physiological and administration-based eligibility criteria.

It does not independently demonstrate avoidable alerts, wasted clinical work or unsafe prescribing.

### Additional mandatory corrections

- S31 L651–657 stores precision percentages in columns named `auroc`, `auprc` and `brier`. This is a **CSV semantic integrity defect**. Separate the deployment table.
- S31 L677 and L707 use 300 bootstrap draws despite the header claiming 500.
- S31 L553 computes B48 without subsequently reporting it.
- S31 L382 requires the entire forecast horizon to fit inside 336 hours. The authors cap measurements at 336 hours and generate windows separately.
- S31 L430–454 permits partially observed future physiological windows, consistent with the observed-bin logic but vulnerable to informative discharge or monitoring cessation.
- The top 10% is calculated globally across test days, without daily worklist capacity constraints.

**Verdict:** Keep R2. Replace “phantom alert harm” with **retrospective stewardship worklist discordance** until independently adjudicated.

---

# 7. R7 — Schizophrenia medication recommender

**Author directory:** `PMC12777454__maximinl_scz_med_recommender/`

This is the replication with the largest correctable statistical discrepancy.

## 7.1 Baseline population

I independently obtained:

| Metric | Published | Local |
|---|---:|---:|
| Unique MIMIC patients | 1,152 | **1,156** |
| Patients with one visit | 660 | 662 |
| Patients with two visits | 251 | 253 |
| Patients with three visits | 241 | 241 |
| Local total visits | — | **1,891** |

The population reproduction is excellent in absolute terms, with four extra patients.

The paper's reporting of visit categories warrants careful interpretation. [Published BMC Psychiatry study](https://pubmed.ncbi.nlm.nih.gov/41327062/)

S32 L14 describes 1,152 visits, while L631–633 correctly distinguishes patients and visits. Standardize terminology throughout.

## 7.2 🔴 P0 — Why RMSE was approximately 0.32 instead of 0.116

I inspected the active execution path in:

`hyperparameter_tuning_finding_best_model.py`

The critical function is `evaluate_all_visits`, invoked at L2076–2085.

### Detailed comparison

| Component | Author implementation | Local `eval_k7_cf_cv` |
|---|---|---|
| Affinity bounds | L80–101, missing row sums can become zero | S32 L165–172 uses `min_count=1` |
| Missing visit intervals | L140–174 distinguishes NaN and infinity | L188–205 converts NaN to infinity |
| Medication penalty | L194–220 checks sentinel strings | L211–225 explicitly checks missingness |
| A_all history | L529–561, latest affinity per historical therapy | L309–318, substantially similar |
| Prediction weights | L879–908, positive-similarity weighted average | L327–335, substantially similar |
| Outer folds | L1595–1626, shuffled unique-patient KFold | L271–279, GroupKFold |
| Neighbor selection | L1633, 1994–2013, 2045, inner tuning | Fixed K=7 |
| Prior held-out visits | L1685–1712, dynamically added to reference | Excluded |
| Actual outcome eligibility | L1739–1746, nonzero Y required | L337–342, non-NaN |
| Error metric | L1749–1759, 1568–1570, match-only absolute error | All-row RMSE |
| MAP@3 | L1754–1756, affinity must exceed 0.5 | L344–351, unconditional reciprocal rank |

The authors' reported RMSE is implemented effectively as:

\[
\frac{1}{N_{\text{matches}}}
\sum_{\text{top-3 matches}}
|\hat y_i-y_i|
\]

The local implementation computes conventional RMSE on a much broader denominator.

Those are fundamentally different metrics.

### Independent diagnostic result

I executed a controlled in-memory comparison on the local 1,891 visits, retaining the local fixed K=7 and fold configuration.

| Configuration | Error | MAP@3 |
|---|---:|---:|
| Executed local Stage 1 | 0.3196 | 0.7616 |
| Restore author-style match/error and MAP scoring | 0.1349 | 0.7302 |
| Also restore verbatim author `calculate_affinity` | **0.1200** | **0.4966** |
| Published | 0.1160 | 0.4900 |

The final diagnostic had 1,551 matched scored visits.

I also found that mean affinity fell from **0.7102 to 0.5404** after applying the authors' function to the same extracted data.

This is persuasive evidence that the discrepancy arises principally from evaluation and affinity semantics. It is still a partial reproduction because the author visit-history and nested-tuning procedure remain different.

### `NO_MEDICATION` clarification

The source explicitly includes `NO_MEDICATION` at L314–322, L508–526 and L542–554. Its ranking function at L926–962 does not generally exclude this category.

Do not arbitrarily remove `NO_MEDICATION` merely to improve agreement.

The author code instead excludes zero-valued observed outcomes through the sparse-matrix `nonzero()` logic. This changes the evaluated population.

There is also a paper-code tension. The published optimum is K=7, while the source candidate grid at L2045 contains 5, 10, 15 through 60. Report this explicitly.

## 7.3 🔴 P0 — Complete R7 numerical outputs require regeneration

The following currently depend on the modified affinity calculation:

- `OUT/R7_PMC12777454_dualdb_label_affinity_audit.csv`, affinity columns L2–17.
- `OUT/R7_PMC12777454_mimic4_cf_eval.csv`, L2–8.
- `OUT/R7_PMC12777454_paired_bootstrap.csv`, L5–11.

The present +0.217 RMSE and −0.2954 MAP@3 cross-arm shifts cannot be presented as author-model degradation.

Also note that the saved high-era RMSE of 0.3162 is a Stage-2 value. The independently reproduced full-era Stage-1 value is 0.3196.

## 7.4 Observation prescription blackout

I verified the strict high-era population contains:

- **1,089 visits**
- **708 unique patients**
- 720 EU OBSERVATION visits.
- 41 DIRECT OBSERVATION visits.
- 328 remaining visits.

S32 L637–648 and L666–677.

I independently reconstructed the following direct event counts before cross-visit medication exclusion.

| Definition | EU + DIRECT observation, N=761 | Remaining, N=328 |
|---|---:|---:|
| Any prescription record | 23 (3.0%) | 326 (99.4%) |
| No prescription record | **738 (97.0%)** | 2 (0.6%) |
| Author exact AP prescription | 19 (2.5%) | 298 (90.9%) |
| Standardized AP prescription | 22 (2.9%) | 317 (96.6%) |
| B qualifying AP eMAR | 420 (55.2%) | 248 (75.6%) |
| C qualifying AP administration | 463 (60.8%) | 272 (82.9%) |

The proposed **97.2% versus 59.4%** is not reproducible as a single clearly defined comparison from the saved outputs.

The 97.2% can arise from the standardized Rx sequence after patient-history filtering, with 21/761 detected. This is different from absence of all prescription records.

**The blackout phenomenon itself is exceptionally strong.** Use explicitly defined denominators and publish the necessary encounter-type cross-tabulation.

## 7.5 Inpatient subgroup

`OUT/R7_PMC12777454_dualdb_label_affinity_audit.csv` L10–13.

| Arm | Any AP | ≥2 sequence entries |
|---|---:|---:|
| Author Rx | 86.6% | 31.7% |
| Standardized Rx | 92.4% | 48.5% |
| Clean eMAR | 71.0% | 26.2% |
| Reconciled administration | 79.0% | 41.2% |

I reproduced these percentages.

However, the subgroup includes **93 `OBSERVATION ADMIT` encounters**. S32 L667 excludes only the two named observation categories.

Rename it:

> Admissions excluding EU OBSERVATION and DIRECT OBSERVATION.

A strictly non-observation sensitivity would require an explicit policy for `OBSERVATION ADMIT`.

There is another important interpretation issue. Standardized Rx identifies more apparent switches than C in this subgroup, while exact-string author Rx identifies fewer. The direction depends on vocabulary normalization.

This materially strengthens the scientific rationale for separating ontology effects from source effects.

## 7.6 Sequence construction and label leakage

The author SQL `data_extraction.sql` L87–120 excludes previously observed patient-level therapies regardless of admission.

The replication achieves similar logic at S32 L126–137, but Stage 2 restricts medication history to selected high-era diagnosis admissions. The author's original history covers the broader prescription table.

Additionally:

- The author deduplicates raw drug strings before subsequent lowercasing. S32 L446 lowercases before sequence construction.
- S32 L446–475 lacks an exit cap for A and B.
- S32 L487 caps C eMAR, while the ICU branch at L493–509 lacks an equivalent cap.
- Same-time events have no deterministic secondary ordering.
- S32 L254–256 and L290–307 permit future visit and medication-switch information in the predictors, mirroring a problem in author feature construction at L364–371.

I found **95 of 186** C second-medication sequences occurred within zero completed days of the first. These cannot automatically be interpreted as therapeutic switching. Concomitant drugs, PRN rescue and same-day titration are plausible alternatives.

Use the term **medication sequence changes** unless genuinely distinct therapeutic switches are adjudicated.

## 7.7 NWICU external cohort

The independent raw-file check yielded:

| Step | Count |
|---|---:|
| Diagnosis, age and visit filtered | 41 visits |
| After author race mapping | 37 visits |
| Unique patients | **29** |
| One-visit patients | 23 |
| Two-visit patients | 4 |
| Three-visit patients | 2 |

The local comparison of **37 versus 32** mixes visits and patients. The article reports 32 patients.

There is also a medication discovery discrepancy.

Author `data_extraction_MM_NWICU.py` L125–150 first tests exact matches and, if none exist, falls back to substring matching for only five common APs.

I confirmed zero exact matches in the local NWICU prescription file.

- Author fallback identifies APs in 25 visits.
- S32 L553–566 searches all 22 molecules and identifies 26.

Author `validate_MM_NWICU.py` L18–37 also has a slightly narrower race mapping. This did not change the observed 37-visit count. The author constructs visit times before race filtering at `data_extraction_MM_NWICU.py` L219–248, while S32 L537–547 does so afterward.

The NWICU results remain useful as a small descriptive external label audit. They do not constitute reproduced external model validation.

---

# 8. Statistical inference across Pillar 5

| Study | Pairing implementation | Assessment |
|---|---|---|
| NR-3 | Descriptive ascertainment counts | Appropriate for forensic description |
| R4 | Fixed patient-level influence-score differences, 1,000 draws | Valid conditional approximation, with nuisance-model and fold limitations |
| R5 | Patient-cluster refitting, 300 draws | Appropriate pairing, unreported failure count |
| R2 | Patient-cluster resampling of held-out predictions, 300 draws | Appropriate conditional test-set uncertainty |
| R7 | Patient-cluster resampling of out-of-fold predictions, 500 draws | Correct pairing structure, incorrect underlying evaluation for author reproduction |

**Lines:** S28 L337–345, 396–426; S29 L471–552, 632; S31 L669–729; S32 L689–745.

### Remaining inference requirements

1. Save requested, valid and failed bootstrap iteration counts.
2. Export unique-patient denominators, event counts and reclassification matrices.
3. Use deterministic subject-based common folds across exposure arms wherever applicable.
4. Clearly distinguish conditional prediction uncertainty from end-to-end training variability.
5. Report the prespecified contrasts, including omitted Brier contrasts, Cohen's κ and arm-specific intervals.
6. Retain all null and contradictory results.
7. Avoid presenting nominal CI crossings as evidence that two estimators differ.

With 300 bootstrap iterations, each 2.5% tail is based on roughly seven or eight draws. I recommend at least 2,000 for final publication intervals, with Monte Carlo stability checks for borderline findings.

---

# 9. PRISMA-ScR and the broader evidence package

## 9.1 Census integrity

The replication directory contains 13 screening/provenance CSVs and 10 study-output CSVs.

I verified the row widths and record counts of all 23 files. The census reconciles as follows:

| Stage | N |
|---|---:|
| Initial search | 655 |
| Additional zero-drug-filter records | 487 |
| Unique ledger | **1,142** |
| Title/abstract candidates reviewed | 579 |
| Eligible repository-triage records | 89 |
| Tier-A candidates | 18 |
| Existing cleaned-eMAR studies | 3 |

Both frozen hashes independently match the files.

`OUT/search_manifest_v1_2.json` L5–24.

### 🔴 P0 — Exhaustiveness claim exceeds available evidence

The search identifies 1,142 PMC records satisfying a specified database/code-host query. It does not establish complete ascertainment of all open-code medication studies.

More importantly:

- `scripts/v2_25_zero_drug_filter_delta_audit.py` L35–38 requests the hidden-code search count with `retmax=5` and discards the returned identifiers.
- `scripts/v2_27_close_1142_ledger_and_audit_all18.py` L74–77 hard-codes 147, 12 and both zero-missed results.
- The 23 CSVs do not contain an auditable 147-record negative-control screening ledger.
- `scripts/v2_19c_dual_prisma_screen.py` L46–96 and `scripts/v2_25b_screen_delta_and_audit.py` L24–97 document AI-assisted screening. The exported files do not independently demonstrate complete dual-human review.

The 18 Tier-A candidates also remain classified as candidates in the master ledger rather than carrying final post-execution dispositions.

These are repairable documentation problems. The denominator and hashes themselves survived verification.

Use **systematic census of records retrieved by the prespecified PMC query**.

## 9.2 Upstream scientific strength

I cross-checked the principal upstream output tables.

| Evidence | Verified observation | Editorial assessment |
|---|---|---|
| Formulary | 270 higher-frequency and 719 overall drug rows | Strong breadth. NWICU counts populated for 163 and 342 respectively |
| Clock A magnesium | MIMIC 11 versus 10 median response 0.9 versus 0.1 | Useful biological triangulation |
| Clock A NWICU magnesium | Corresponding medians 0.5 versus 0.5 | Important non-replication to preserve |
| NWICU Confirmed | 9,783,138 records, 83.19% exact-hour and 53.57% post-discharge | Exceptionally strong forensic signal |
| Methylprednisolone Clock B | MIMIC −4.45 pp, NWICU −2.01 pp | Strong cross-database distortion example |
| Vancomycin active comparator | MIMIC −3.38 pp [−5.19, −1.66] | Particularly compelling eligibility-change example |
| Shapley decomposition | MIMIC methylprednisolone −1.163 and −3.291 pp contributions | Valuable arithmetic attribution |

**Evidence paths under `outputs/tables_v2/`:**

- `formulary_5layer_ge385_raw.csv` L1–271.
- `formulary_5layer_all_drugs.csv` L1–720.
- `table_p3a_clockA_triangulation.csv` L2–5.
- `table_s_nwicu_confirmed_forensics.csv` L2–13.
- `table_p3b_clockB_primary_distortion.csv` L2–12.
- `table_p3b_active_comparator_vanc.csv` L2–3.
- `table_p3b_shapley_bias_decomposition.csv` L2–5.

The methylprednisolone result is particularly persuasive:

| Database | ΔRD | 95% CI |
|---|---:|---:|
| MIMIC-IV | −4.45 pp | −5.96 to −3.09 |
| NWICU | −2.01 pp | −3.00 to −1.05 |

These observations provide a stronger manuscript foundation than the fragile R4 significance crossing.

My central interpretive reservation is that pharmacodynamic triangulation increases confidence in the administration phenotype without establishing universal ground truth. Shapley allocation quantifies the contribution of discordance cells to an observed estimate difference. It cannot independently identify the causal bias of either exposure definition.

---

# 10. Target journal — honest editorial assessment

## 10.1 Does the package merit JAMIA?

**Yes. Absolutely, after correction.**

This is a credible *JAMIA* Research and Applications submission with an unusually rich combination of clinical data semantics, computational phenotyping, reproducibility, multisite transport and statistical consequences.

The strongest contribution is the demonstration that medication-table choice changes both eligibility and downstream conclusions across clinically distinct research designs.

The largest current threat is the discrepancy between the strength of the evidence and the breadth of the claims being made.

## 10.2 Journal comparison

I checked the current publisher instructions and available journal statistics.

| Characteristic | *JAMIA* | *JAMA Network Open* | *npj Digital Medicine* |
|---|---|---|---|
| Recommended category | Research and Applications | Original Investigation | Article |
| Main text | 4,000 words | 3,000 words | No strict word limit |
| Abstract | Structured, 250 words | Structured, up to 350 words for standard research | Unstructured, 150 words |
| Tables/figures | 4 tables and 6 figures | 5 combined | No fixed Article display cap identified in current guidance |
| References | Unlimited | Follow investigation-specific guidance | 60 recommended |
| Core audience | Biomedical and clinical informatics | General clinical research | Digital medicine and translational technology |
| Fit to full package | **Excellent** | Moderate | Good |
| Biggest concern | Reproducible informatics methodology | Clinical relevance and independent validation | Generalizable technological advance |

Sources: [JAMIA author instructions](https://academic.oup.com/jamia/pages/General_Instructions), [JAMA Network Open author instructions](https://jamanetwork.com/journals/jamanetworkopen/pages/instructions-for-authors), [npj Digital Medicine content types](https://www.nature.com/npjdigitalmed/submission-guidelines/content-types).

JAMIA's current instructions place methodological research within Research and Applications. I would use that category. The journal reports a 2025 impact factor of 7.1. I could not independently establish the claimed number-one ranking in a precisely defined clinical-informatics category. [JAMIA journal metrics](https://academic.oup.com/jamia/pages/About)

### JAMA Network Open Research Letter

The current limit is **800 words**, ten references and two small tables or figures. Supplemental material is restricted to brief additional methods.

This format is unsuitable for the full five-pillar package. A narrowly focused NWICU medication-status forensic investigation might fit.

## 10.3 Desk-rejection odds

Exact manuscript-specific desk-rejection probabilities are unknowable from public journal statistics. A precise probability would imply an editorial prediction model that does not exist here.

My subjective editorial planning ranges are:

| Journal | Current package | After P0/P1 corrections |
|---|---:|---:|
| **JAMIA** | 60–80% | **25–45%** |
| **JAMA Network Open** | 85–95% | **60–80%** |
| **npj Digital Medicine** | 75–90% | **45–70%** |

These are judgment-based desk-rejection estimates, without statistical calibration.

JAMA Network Open's 2025 editorial report documented 20,233 submissions, a 9.9% overall acceptance rate, median two days to first decision without review and 49 days with review. Its reported impact factor was 9.7. The two-day statistic is a median, not a guaranteed turnaround or a desk-rejection rate. [2025 editorial report](https://jamanetwork.com/journals/jamanetworkopen/fullarticle/2846931)

## 10.4 Likely reviewer attacks

### JAMIA

1. Can researchers reproduce every medication phenotype using the released engine?
2. How much apparent improvement comes from vocabulary expansion versus administration evidence?
3. Does the benchmark unfairly weaken the independent eMAR comparator?
4. Are discordance rates transportable beyond these database schemas?
5. Are the author-code reanalyses sufficiently faithful?
6. Is the ontology independently adjudicated?

### JAMA Network Open

1. Where is the independent clinical reference standard?
2. What actual patient-care decisions or harms changed?
3. Why should general clinicians care about public-database table semantics?
4. Are the reported examples selected for dramatic results?
5. Does this overturn published treatment recommendations?
6. Are causal and predictive estimands being conflated?

### npj Digital Medicine

1. What is the reusable technological innovation?
2. Does the algorithm transfer without extensive manual customization?
3. Is there external validation independent of the development environment?
4. Is the tool demonstrably better than a competent clinical SQL implementation?
5. Can it operate prospectively using only information available at decision time?

### My submission recommendation

**First choice — JAMIA.**

**Second choice — npj Digital Medicine**, particularly if the production engine and external validation are strengthened.

A JAMA Network Open first attempt is strategically reasonable if the team accepts the higher desk-rejection risk and builds a focused clinical measurement-validity story. I would avoid compressing the entire five-pillar architecture into that journal's five-display-item limit.

---

# 11. Mandatory correction register before v4 figures

## P0 — Publication blockers

| ID | Required action | Completion criterion |
|---|---|---|
| P0-01 | Resolve R2/R5/R7 SHA conflicts | Immutable commit and source-file manifest |
| P0-02 | Restore Stage-1 gates | Persistent baseline table with published and reproduced estimates, deviations and reproduction status |
| P0-03 | Establish Arm C provenance | Actual engine execution or explicit study-specific implementation designation |
| P0-04 | Correct NR-3 cohort | Author sepsis CTE, ≥120 mg denominator, era-specific discrepancy counts |
| P0-05 | Correct R4 | Author outcome boundary, pre-inclusion covariates, shared deterministic folds, validated estimator |
| P0-06 | Repair or downgrade R5 | Release-specific ICD mapping and matched pipeline, or transparent reconstructed-analysis classification |
| P0-07 | Correct R2 | Author antibiotic vocabulary, interval handling, original temporal validation, mechanism decomposition |
| P0-08 | Correct R2 CSV schema | Separate worklist metrics from AUROC/AUPRC/Brier results |
| P0-09 | Rebuild R7 evaluation | Verbatim affinity, author scoring, dynamic history and documented K discrepancy |
| P0-10 | Reconcile R7 denominators | 1,156 patients/1,891 visits, observation cross-tab, NWICU 29 patients/37 visits |
| P0-11 | Complete census audit trail | Negative-control record ledger, final Tier-A dispositions and explicit screening provenance |

## P1 — Required for a defensible final analysis

- Export cross-boundary sensitivities for each applicable study.
- Add identical-window and identical-vocabulary source comparisons.
- Save patient-level denominators and complete contamination/reclassification matrices.
- Separate administration evidence from medication coverage assumptions.
- Resolve same-timestamp ties deterministically.
- Audit post-discharge, pre-admission, unresolved-route and study-drug events.
- Report propensity clipping, overlap and effective sample-size diagnostics.
- Increase final bootstrap precision and disclose convergence failures.
- Preserve all negative findings and directionally inconsistent results.
- Publish a dated post-execution correction amendment. Keep the original frozen protocol intact.

Because outcomes have now been inspected, the repaired analyses must be identified as **post-execution fidelity corrections**. Do not retrospectively claim that the newly introduced fixes were prospectively specified.

---

# 12. Recommended manuscript architecture

I would organize the manuscript around one central question:

> How does the choice of medication exposure source alter clinical research populations, biological measurement validity, effect estimates and predictive decision-support evaluations?

### Six main figures for JAMIA

| Figure | Main scientific result |
|---|---|
| 1 | Medication-source architecture and complete reproducibility flow |
| 2 | Two-database formulary-wide discordance atlas |
| 3 | Pharmacodynamic triangulation and NWICU Confirmed forensics |
| 4 | Clock B paired distortion estimates across clinical scenarios |
| 5 | Eligibility change, reclassification and Shapley decomposition |
| 6 | Published-code reanalyses, including consequential and null findings |

Move detailed source mappings, additional models, bootstrap diagnostics, drug-specific sensitivity analyses and reproduction discrepancies into structured supplementary tables.

I would consider the following title:

**Medication Exposure Misclassification in Electronic Health Records and Its Consequences for Clinical Research**

---

## Final editorial ruling

| Question | Decision |
|---|---|
| Is the scientific question important? | **Yes** |
| Is there credible methodological novelty? | **Yes** |
| Does the empirical discordance survive adversarial rechecking? | **Yes** |
| Are five faithful replications established? | **No** |
| Is the R5 null scientifically valuable? | **Yes** |
| Is R4's significance crossing publication-worthy? | **No** |
| Is the R7 RMSE discrepancy substantially explained? | **Yes** |
| Is R2 a credible operational worklist experiment? | **Yes, after relabeling and correction** |
| Should final v4 figures be rendered now? | **No** |
| Is JAMIA an appropriate ambitious target? | **Yes** |

**My unvarnished assessment:** The underlying work is stronger than several of its current headline claims. The substantial cross-database measurement findings, the pharmacodynamic evidence, the active-comparator eligibility displacement and the coexistence of large and negligible effects provide a publishable scientific narrative.

The paper will gain credibility by documenting exactly where reproduction succeeded, where it failed, and where exposure-source substitution changed surprisingly little.

The immediate priority is a bounded, versioned **Pillar 5 fidelity-correction pass**, followed by regeneration of the affected evidence tables and only then the final figures.