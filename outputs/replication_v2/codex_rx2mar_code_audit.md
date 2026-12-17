# 1. Executive Verdict

**BLOCKING BUGS FOUND — `rx2mar` v2.1.2 is not ready for unrestricted scientific reuse as-is.**

The principal problems are silent exposure misclassification, inconsistent temporal linkage across backends, invalid statistical estimates under degenerate inputs, and discrepancies between the public package and the analytical warehouse.

The audit also identified a **manuscript reporting error** concerning the cause of failed marginal Fox QBA estimates.

There is an important distinction between package correctness and the validity of the published analyses. Several serious defects occur exclusively in the public package or dormant adapters. I found **no evidence requiring wholesale rejection of the manuscript's primary results**. However, complete numerical certification would require additional analyses beyond this read-only audit.

| Audit area | Verdict |
|---|---|
| Public exposure extraction | **Blocking** |
| Route resolution and L1 quarantine | **Blocking** |
| Temporal linkage and censoring | **Blocking** |
| Statistical estimation and QBA | **Blocking** |
| Legacy adapters | **Blocking — both imports fail** |
| Package resources and frozen hashes | Pass |
| Public tests | 45 passed independently, 15 unexecuted |
| Manuscript consistency | Corrections required |
| NWICU primary 24-hour administration flags | Independently reproduced for all 11 scenarios |

**Read-only compliance:** No source files, tests, frozen resources, configuration files, database objects, or analysis outputs were modified. No PostgreSQL connection was initiated.

---

# 2. Files inspected and checks executed

## 2.1 Complete source inventory

All Python source files under `src/rx2mar/` were inspected.

| File | Lines inspected |
|---|---:|
| `src/rx2mar/__init__.py` | 1–31 |
| `src/rx2mar/__main__.py` | 1–4 |
| `src/rx2mar/adapters/__init__.py` | 1 |
| `src/rx2mar/adapters/mimic4.py` | 1–512 |
| `src/rx2mar/adapters/nwicu.py` | 1–290 |
| `src/rx2mar/audit.py` | 1–293 |
| `src/rx2mar/cli.py` | 1–139 |
| `src/rx2mar/engine.py` | 1–2091 |
| `src/rx2mar/episodes.py` | 1–143 |
| `src/rx2mar/ontology.py` | 1–826 |
| `src/rx2mar/outcomes.py` | 1–507 |
| `src/rx2mar/qba.py` | 1–529 |
| `pyproject.toml` | 1–33 |
| `README.md` | 1–125 |

All three bundled ontology, dictionary and atlas resources were also inspected programmatically.

## 2.2 Complete test inventory

| Test file | Lines inspected | Tests |
|---|---:|---:|
| `tests/test_core.py` | 1–722 | 21 |
| `tests/test_engine_api.py` | 1–895 | 27 |
| `tests/test_scorecard_mutation.py` | 1–585 | 8 |
| `tests/test_v24_r11_safeguards.py` | 1–94 | 4 |
| **Total** | | **60** |

## 2.3 Manuscript and supporting evidence

Reviewed the relevant Methods, Results, limitations, reproducibility and capability claims in `manuscript/rx2mar_jmir_manuscript.md`, especially lines 20–26, 46–88, 111–119, 149–177, 218–252, 274 and 370.

Additional targeted inspections included:

- `scripts/v2_10a_build_mimic4.py`
- `scripts/v2_10b_build_nwicu.py`
- `scripts/v2_12_pillar3_clockA_triangulation.py`
- `scripts/v2_14_pillar4_qba_and_eicu_tipping.py`
- `outputs/replication_v2/EXTENDED_METHODS_AND_SENSITIVITIES_APPENDIX.md`
- `outputs/replication_v2/PREREGISTERED_REPLICATION_PROTOCOL_v2_4_FINAL_CLOSURE.md`
- Existing warehouse Parquet files, metadata and relevant statistical result tables.

For readability, subsequent citations abbreviate these files as **M**, **A**, **B**, **Q**, and **Appendix** for the manuscript, MIMIC builder, NWICU builder, QBA builder and extended methods respectively. Unqualified Python source filenames refer to `src/rx2mar/`.

## 2.4 Executed checks

Environment included Python 3.12, pandas 3.0.1 and NumPy 2.4.3.

Tests were run with bytecode generation, pytest caching and automatic plugin loading disabled.

```powershell
$env:PYTHONDONTWRITEBYTECODE='1'
$env:PYTHONPATH='src'
$env:PYTEST_DISABLE_PLUGIN_AUTOLOAD='1'

python -B -m pytest -p no:cacheprovider --capture=sys -q tests -k "not live_ and not r2_cli and not landmark_pre_exit and not active_comparator_decomposition and not test_v24 and not shared_subject and not full_history and not np_round and not mutation_proves and not mixed_deviation and not test_v18 and not test_v19 and not test_v21_ and not test_v22 and not test_v23"
```

The live NWICU CSV test was subsequently executed separately.

| Check | Result |
|---|---|
| Selected read-only pytest suite | 44 passed |
| Live NWICU test, `test_engine_api.py:388–406` | 1 passed |
| Unique tests executed | **45/60 passed** |
| Legacy adapter import checks | **Both failed** |
| SHA-256 comparison against frozen protocol | All three bundled resources matched |
| NWICU actual CSV/gzip schema inspection | Completed |
| MIMIC-IV PostgreSQL schema cross-check | Completed against published DDL |
| Synthetic boundary, route, dtype and statistical checks | Multiple failures reproduced |
| NWICU first-day administration reconstruction | All 11 scenarios matched |
| eICU Fox inversion replay | Zero accepted inversions for both electrolytes |

The remaining 15 tests were excluded because they involve PostgreSQL temporary-table operations, filesystem writes, imports with directory-creation side effects, or additional analysis dependencies. I therefore cannot independently certify the manuscript's 60/60 claim.

---

# 3. Findings by severity

Impact annotations below distinguish demonstrated manuscript effects, plausible effects requiring verification, and defects confined to other execution paths.

# CRITICAL

## C01. L1 quarantine can be bypassed by route conflicts

**Location:** `engine.py:577–608,924–929`; `ontology.py:170–195,226–231`.

The engine handles `ambiguous_detail_conflict` with an early `continue`, bypassing `classify_clinical_role()` entirely.

Additionally, PostgreSQL aggregation converts multiple distinct administration types into an empty string. This discards exclusion evidence such as `IV Flush` or `TPN`.

**Reproduced example**

- Heparin administration with `administration_type="IV Flush"`.
- Two linked prescription routes, `IV` and `LOCK`.
- No route restriction.

The administration survived quarantine and contributed `admin_exposed=1`.

The ambiguity marker is unresolved, but it is not classified as a nontherapeutic role.

**Manuscript impact — Possible.** A:287–289 preserves concatenated administration types, so this precise package defect does not directly transfer. The warehouse's `MAX(route)` can still discard exclusion-bearing route values.

**Minimal fix:** Evaluate L1 independently before ambiguity handling. Preserve an aggregate exclusion indicator across all detail components before selecting or collapsing routes. Add regression tests combining ambiguity, flushes, locks and carrier products.

---

## C02. Cancelled prescriptions can supply route and upstream-order evidence

**Location:** `engine.py:1205–1215,1275–1309,645–646`.

Prescription candidates are constructed before cancellation filtering. Their candidate representation omits `stoptime`.

Consequently, an inverted prescription can disappear from the Rx denominator while supplying route information to a valid administration.

**Reproduced example**

```text
Prescription start = +1 h
Prescription stop  =  0 h
Prescription route = IV
Administration     = +2 h
Matching pharmacy_id
```

Observed result included IV inheritance and upstream evidence despite the invalid Rx interval.

This can convert an otherwise unresolved administration into a route-qualified exposure and change State 4 to State 3.

**Manuscript impact — Possible.** B:125–142 preferentially selects non-inverted prescriptions but still permits inverted candidates when no valid alternative exists. Existing metadata records 12,261 linked inverted-order administrations.

**Minimal fix:** Apply lifecycle validation before constructing inheritance candidates. Preserve the valid administration independently and retain invalid linkage as an audit flag.

---

## C03. Temporal route inheritance is inconsistent across PostgreSQL, DataFrames and the analytical warehouse

**Location:** `engine.py:949–981,1008,1275–1309,1333–1360`; A:294–335; B:131–175,215–225; Appendix:17.

There are three distinct problems.

### PostgreSQL timestamp precedence

The public package uses:

```sql
COALESCE(ph.starttime, ph.entertime) <= s.event_time
```

The warehouse uses:

```sql
MIN(COALESCE(ph.entertime, ph.starttime))
```

The appendix describes the latter priority for the public package.

Consider an administration at +2 h, a backdated pharmacy start at +1 h and entry at +3 h. The public package accepts information that was entered after administration.

Conversely, an order entered before administration but starting later can be admitted by the warehouse and rejected by the package.

### In-memory pharmacy fallback

The optional `pharmacy=` DataFrame creates independent upstream events. It does not provide the advertised eMAR route fallback.

A valid prior pharmacy-only IV route left the corresponding administration unresolved in the reproduction.

### NWICU analytical warehouse

B:165 flags future-linked prescriptions, but B:215 still passes their route and drug-type metadata into classification.

**Empirical read-only verification**

| NWICU measurement | Result |
|---|---:|
| Eligible admissions | 56,492 |
| Candidate prescriptions with linkage keys | 362,442 |
| Duplicate candidate admission/pharmacy keys | 0 |
| Applied candidate events in `[-6,24)` | 126,638 |
| Events preceding linked Rx start | 20,867 |
| Events linked to inverted prescriptions | 5,392 |
| Published 24-hour administration sets reproduced | 11/11 |
| Changed admission flags after masking pre-start route/type metadata | **0 across all 11 scenarios** |

The broader warehouse metadata independently reports 45,187 pre-start administrations and 12,261 inverted-linked administrations in `outputs/warehouse_v2/nwicu_v2_meta.json:6–12`.

These counts overlap and cannot be added.

**Manuscript impact — Yes for methodology.** The discrepancy is real. The independent sensitivity check found no changes to the 11 NWICU primary 24-hour administration flags. It does not establish equivalence for event timing, 48-hour windows, detailed provenance or other endpoints.

**Minimal fix:** Specify separate effective-time and information-availability requirements. Enforce them consistently per administration before aggregation. Correct Appendix:17. Preserve historical warehouse outputs and implement corrections through a versioned analysis.

---

## C04. Valid pandas 3 inputs crash during inheritance

**Location:** `engine.py:1270–1273,1294–1306`; `pyproject.toml:14`.

The engine obtains NumPy views from pandas Series and subsequently mutates them.

**Reproduced example**

```text
Matching prescription and administration
Prescription route = IV
Administration has_upstream_order = False
pandas = 3.0.1
```

Result at `engine.py:1297`:

```text
ValueError: assignment destination is read-only
```

Pandas copy-on-write makes some arrays returned by `.to_numpy()` immutable.

**Manuscript impact — No identified effect.** The warehouse uses separate extraction scripts.

**Minimal fix:** Request writable copies for all arrays modified by this loop.

```python
has_up = series.to_numpy(dtype=bool, copy=True)
lit_rt = native_rt.to_numpy(dtype=object, copy=True)
prod_use = native_ps.to_numpy(dtype=object, copy=True)
```

Test both pandas 2.x and 3.x.

---

## C05. Non-IV text can be classified as IV, and text-derived routes can be labelled structured

**Location:** `ontology.py:58,266–284,307–323,524–541`; `engine.py:595–598`.

The non-IV negation guard is applied to the literal route but does not consistently protect product or medication text.

**Reproduced example**

```python
resolve_route_category(
    None,
    drug_name="Vancomycin (Non IV)"
)
```

Returned `iv`.

A generic `Injection` route accompanied by an IV formulation description can also receive `native_structured` provenance because the engine checks whether any structured field exists, without checking which field actually determined the route.

This undermines the audit distinction between directly observed and text-derived evidence.

**Manuscript impact — Possible.** The analytical builders share ontology logic. The prevalence of affected labels was not established.

**Minimal fix:** Apply negation and competing-route detection to every text fallback. Return the actual evidence-producing branch from the resolver and preserve it through the event table.

---

## C06. Query normalization and SQL/CSV prefiltering can silently omit valid exposures

**Location:** `engine.py:196–221,335–349,364–391,693–705,867–870,1131–1148`.

Source tokens undergo normalization that is not applied symmetrically to query tokens. The claimed guaranteed-superset prefilter also omits some reverse salt aliases.

**Reproduced examples**

| Source label | Query | Result |
|---|---|---|
| Hydrocortisone Sod Succ | `hydrocortisone_sod_succ` | 0 events |
| Same label | `hydrocortisone_na_succ` | 1 event |
| Mg Sulfate | `magnesium_sulfate` | DataFrame match, but generated prefilter contains only `magnesium` |

The last case loses the source row before canonicalization in the SQL/CSV paths.

NWICU additionally filters prescription labels before constructing its inheritance candidate pool. A differently named but valid linked product can therefore disappear.

**Manuscript impact — No demonstrated primary effect.** The warehouse uses broader scenario-specific matching at A:452–478 and B:209–216. Public reproduction can disagree with those analyses.

**Minimal fix:** Canonicalize queries and observations symmetrically. Generate complete reverse aliases or disable the prefilter when completeness is uncertain. Add backend-equivalence fixtures.

---

## C07. Conditional predictive-value QBA accepts invalid imputations as successful draws

**Location:** `qba.py:191–204,220–241,287–308,386–397`.

An empty validation proxy stratum produces `mean(empty) = NaN`. This becomes a nonfinite predicted probability.

The sampling operation then silently converts the comparison into false values.

```python
e_star = (rng.random(len(yt)) < p_draw).astype(float)
```

**Reproduced example**

- 400 observations.
- Validation proxy always 1.
- Target contains both proxy classes.
- Balanced true exposure prevalence of 0.50.
- No covariates, 50 simulation draws.

| Output | Observed |
|---|---:|
| Valid draw rate | 1.00 |
| Median corrected prevalence | 0.25 |
| Brier score | NaN |

The result is demonstrably unsupported despite its perfect completion rate.

The Se/Sp model also lacks robust handling of absent truth classes. Rare-stratum constant estimates use an arbitrary covariance of `1e-6`, understating uncertainty.

**Manuscript impact — No demonstrated occurrence in the temporal benchmark.** This is a serious public QBA defect and weakens the interpretation of valid-draw rates alone.

**Minimal fix:** Require validation support for every target stratum. Reject nonfinite parameters, covariance matrices and probabilities before sampling. Return explicit unsupported-stratum or insufficient-information status.

---

## C08. Se/Sp prevalence calibration assumes the wrong monotonicity in some valid parameter regimes

**Location:** `qba.py:407–436,443–450,461–469`.

The calibration bisection assumes predicted proxy prevalence increases with true exposure prevalence.

For constant sensitivity and specificity,

\[
P(R=1)=(1-Sp)+(Se+Sp-1)\pi .
\]

The slope is negative when \(Se+Sp<1\).

**Reproduced example**

- Balanced 800-row validation and target datasets.
- Sensitivity and specificity both 0.20.
- Identical validation and target distributions.
- True prevalence 0.50.

The correct calibration shift is zero.

Observed results included:

```text
cal_boundary_hit = True
cal_max_rx_gap   = 0.2545
median prevalence ≈ 0.1325
```

Small outcome strata are silently skipped at lines 416–417, potentially reporting zero calibration discrepancy without performing calibration.

**Manuscript impact — Yes for interpretation of exploratory transport results.** Four persisted exploratory rows have boundary hits.

`outputs/tables_v2/table_p4_exploratory_transport_le2013_and_eicu.csv:11,16,31,36` records residual proxy-prevalence discrepancies of 3.44, 3.60, 28.72 and 38.39 percentage points.

Those rows do not establish that reversed monotonicity occurred. They establish that calibration failed to achieve its target while estimates were still labelled estimable.

**Minimal fix:** Check root existence and direction before solving. Distinguish successful, unsupported, skipped and boundary-limited calibration. Report residual error and recalibrate within simulation draws when that is the intended estimand.

---

## C09. Unidentifiable landmark regression estimates can receive apparently precise confidence intervals

**Location:** `outcomes.py:329–348,357–398,400–415`.

The landmark estimator checks sample size but does not require both exposure arms or adequate independent patient counts.

Bootstrap eligibility checks require exposed observations and omit equivalent unexposed checks.

**Reproduced example**

```text
120 unique patients
Y     = [0,0,1,1] repeated
Admin = [0,1,0,1] repeated
Rx    = 1 for everyone
No covariates
40 bootstrap draws
```

The function returned an Rx aOR of approximately 1 with a confidence interval of `[1,1]` and accepted all 40 draws.

The Rx effect is unidentifiable in this population.

A single patient cluster can similarly produce degenerate bootstrap distributions.

**Manuscript impact — No demonstrated primary failure.** The inspected primary landmark table has large cohorts and reported bootstrap counts. Full resample-level verification was outside this audit.

**Minimal fix:** Require both exposure arms, both outcome classes and adequate patient clusters in the original sample and each bootstrap. Check model identifiability independently of numerical convergence.

---

## C10. ANCOVA can report comparisons against an absent reference group

**Location:** `outcomes.py:479–506`.

When the requested reference group is absent, the design contains the intercept and indicators for every observed group.

Statsmodels can solve this rank-deficient system using a generalized inverse, yielding coefficients without the stated interpretation.

**Reproduced example**

Thirty observations containing groups `01` and `11`, requested reference `10`, constant baseline and repeated post-treatment values `[1,2,3]`.

Both reported adjusted differences against absent group `10` were approximately 0.667.

There is also a TOST failure when `11` is the legitimate reference. The code requires both indicator coefficients to be present.

**Manuscript impact — Possible but mitigated.** `scripts/v2_12_pillar3_clockA_triangulation.py:142–175` applies additional group-availability conditions.

**Minimal fix:** Validate the requested reference, use explicit estimable contrasts, require finite covariance and positive supported variance, and calculate the `01` versus `11` contrast independently of dummy coding.

---

## C11. KDIGO implementation has ordering, precision and empty-input failures

**Location:** `outcomes.py:27–28,59–80,95–125,142`.

Three independently relevant defects were reproduced.

| Input | Failure |
|---|---|
| Hour strings `"5"` and `"30"`, creatinine 1.00 and 1.31 | Lexicographic sorting precedes numeric conversion, missing the rise |
| Creatinine 1.00000 followed by 1.29999 | Four-decimal formatting creates a false 0.3 increase |
| Nonempty input containing only missing eligible values | `KeyError` during `.set_index(hadm_col)` |

The optional external baseline has no measurement timestamp. Applying it through admission hour 168 cannot guarantee a strictly prior seven-day comparison.

**Manuscript impact — Possible, with important mitigation.** A:767–774 and B:332–340 supply numeric hours and omit the undated external baseline. The synthetic ordering and external-baseline defects are therefore unlikely to explain those warehouse results.

**Minimal fix:** Convert and validate numeric fields before sorting. Preserve input precision through `Decimal(str(value))` or a documented measurement resolution. Return a schema-consistent empty result after filtering. Require a baseline timestamp for strict temporal eligibility.

---

## C12. Both distributed legacy adapters fail to import

**Location:** `adapters/mimic4.py:21,151,279–285`; `adapters/nwicu.py:20,101–104,133`; `ontology.py:762–800`.

Both modules import `DrugOntology`, which is absent from the current ontology module.

**Reproduced result**

```text
ImportError: cannot import name 'DrugOntology'
```

Renaming the import alone is insufficient because these adapters also expect obsolete ontology methods and attributes.

Further dormant defects include:

| Location | Defect |
|---|---|
| `adapters/mimic4.py:59,88` | Unqualified `DROP TABLE IF EXISTS tmp_rx2mar_coh` followed by commit, creating a possible permanent-table collision |
| `adapters/mimic4.py:217–240`; `adapters/nwicu.py:95–100,132` | Route maps without adequate event-level temporal checks |
| `adapters/mimic4.py:348,358,372`; `adapters/nwicu.py:165,174` | Inclusive +24-hour boundaries |
| `adapters/mimic4.py:380–401` | ED dispensing contributes to verified administration |
| `adapters/mimic4.py:319,333,345`; `adapters/nwicu.py:162,220` | Empty-concatenation risks |
| `adapters/mimic4.py:424–433,480–493`; `adapters/nwicu.py:217–223,264–275` | Obsolete endpoint and censoring implementations |

**Manuscript impact — No identified effect.** The public engine and v2 warehouse builders follow separate paths.

**Minimal fix:** Retire these modules from distribution or replace them with compatibility wrappers around the current engine. Do not activate them through an import-only patch. Eliminate unqualified database drops.

---

## C13. Default MIMIC-IV extraction requires a separately distributed database

**Location:** `engine.py:720–722,1047–1049,1071–1083`; `cli.py:59–60,110`; `README.md:52–64,87–89`.

ED Pyxis is enabled by default. The code queries both `mimiciv_ed.pyxis` and `mimiciv_ed.edstays`.

MIMIC-IV-ED is separately distributed from the core MIMIC-IV hospital and ICU modules. See [MIMIC-IV v3.1](https://physionet.org/content/mimiciv/3.1/) and [MIMIC-IV-ED](https://physionet.org/content/mimic-iv-ed/2.0/).

The documented Quickstart can consequently fail with `UndefinedTable` on an otherwise valid core installation.

The manuscript's eight physical tables also exclude the `d_items` and `edstays` lookup/linkage tables used by the implementation.

**Manuscript impact — No demonstrated numerical effect.** This affects deployment and reproducibility claims.

**Minimal fix:** Preflight optional schemas and clearly document the separate ED dependency. Provide examples using `include_ed_pyxis=False` or `--no-ed-pyxis` for core-only installations. Describe eight principal clinical tables and two supporting tables.

---

# MODERATE

## M01. Exit censoring filters eligibility but does not clip exported interval endpoints

**Location:** `engine.py:114–135,650–691,712–716,795–797`; `README.md:16,56–63,89`.

An interval starting at +1, ending at +50, with exit at +4 and window ending at +24 survives correctly as overlapping evidence. Its exported `event_end_time` remains +50.

The computed upper bound `U` is never written to the output. Pump dose metadata similarly represents the original record, potentially including post-window quantity.

The README example uses `dischtime` alone. An event at +3 survives when death occurred at +2 and discharge was +4.

Missing exits are treated as uncensored.

**Manuscript impact — No demonstrated primary leakage.** A:97,112,377–383 and B:57–63,127,163 implement explicit exit handling. I also verified retention of the reported 36 MIMIC-IV admissions at exactly 24 hours and six NWICU admissions at that boundary.

**Minimal fix:** Preserve raw endpoints and add explicit effective endpoints. Provide a validated minimum-death/discharge example. Document missing-exit behavior and that raw dose metadata is not prorated.

---

## M02. Open prescription lifetimes and zero-duration overlap differ across implementations

**Location:** `engine.py:645–678`; `episodes.py:42–62`; A:395–396; B:128–129.

The public engine treats a missing stop as indefinitely active. The warehouse helper caps open orders at 168 hours.

An Rx starting 300 hours before the anchor with no stop is active in the public engine and inactive in the warehouse.

Both implementations count intervals ending exactly at the lower window boundary as overlapping. The README's claim of strictly non-empty person-time is therefore too strong.

**Manuscript impact — Yes for reproducibility semantics.** No changed published counts were established.

**Minimal fix:** Share one active-order policy, expose its duration cap, and explicitly define whether zero-duration boundary contact counts as exposure.

---

## M03. Duplicate connected products and timestamp ties can select arbitrary routes

**Location:** `engine.py:1287–1307,1532–1556,1602–1608`; B:132–136.

The DataFrame path selects `prods[0]` among linked products.

Reversing two otherwise identical prescription candidates containing `oral tablet` and `IV bag` changed the inherited classification.

Equal-time administration records are sorted by channel and route. Consequently, `first_admin_route` can be chosen lexicographically despite conflicting observations.

Pandas `groupby.first()` in the NWICU builder can also combine non-null values from different rows when duplicate keys exist.

**Manuscript impact — Possible.** No duplicate candidate keys were found in the independently inspected NWICU primary reconstruction. This materially reduces the concern for that dataset.

**Minimal fix:** Select coherent candidate rows, retain explicit product conflicts, flag tied first-route disagreements, and distinguish any admission-level upstream evidence from evidence preceding the first administration.

---

## M04. Dose conflict protection is incomplete outside PostgreSQL

**Location:** `engine.py:924–944,1251–1267,1322–1324,1532–1555`.

The PostgreSQL composite-tuple logic correctly avoids independently maximizing dose and unit.

The in-memory implementation assigns `dose_conflict_flag=False` unconditionally.

Two already-joined detail rows with the same eMAR identity, conflicting doses and different routes produce two apparent administration records with no dose conflict.

PostgreSQL also treats whitespace-only fields as populated and discards incomplete singleton dose tuples without a dedicated incomplete-dose flag.

**Manuscript impact — No demonstrated primary effect.** Tier 3 is described as metadata, and warehouse exposure classification does not depend on a universal dose conversion.

**Minimal fix:** Require and validate event-grain uniqueness or aggregate on native eMAR keys when available. Trim fields, distinguish missing, incomplete and conflicting tuples, and document backend-specific capabilities.

---

## M05. QC merges can silently multiply observations

**Location:** `engine.py:1515–1528,1973–1999,2036`.

`reconcile_cohort()` checks for duplicate cohort IDs, but `audit_exposure()` performs an unvalidated left merge.

**Reproduced example:** One reconciled admission, two matching cohort rows and an outcome column yielded `n_cohort=2`.

Extra unmatched rows can also contribute to the era assessment independently of the reconciled population.

A single null identifier is not rejected by a duplicate-only validation. Default pandas grouping can subsequently discard it.

**Manuscript impact — No identified occurrence.** The main MIMIC warehouse explicitly creates a unique admission index at A:113.

**Minimal fix:** Reject null and duplicate linkage keys, use `validate="many_to_one"`, verify row counts and coverage, and calculate era QC on the matched population.

---

## M06. Boolean and integer coercion silently changes scientific classifications

**Location:** `episodes.py:84–97`; `audit.py:81–85,121–139,186–194`; `engine.py:1270,1534–1546,1556,1996–1999`.

Examples include:

- `"0"` and `"False"` becoming true through Boolean conversion.
- `NaN` becoming true through NumPy Boolean conversion.
- Fractional numeric inputs truncated by integer conversion.
- String `"True"` failing equality checks against Boolean `True`.

A string-valued `"0"` Rx flag can therefore produce State 22.

**Manuscript impact — No demonstrated effect.** Persisted warehouse flags are numeric. CSV round-trips and external API inputs remain vulnerable.

**Minimal fix:** Introduce a shared strict binary validator, explicit missing-value policy and shape checks before all classification and metric calculations.

---

## M07. Clustered confidence intervals can use different observations from the point estimate

**Location:** `audit.py:34–60,254–257`; `outcomes.py:156–179`.

**Reproduced example**

```text
Numerator   = [0,0,1]
Denominator = [1,1,1]
Subject IDs = [1,2,None]
```

The point estimate is 1/3. Default `groupby("sid")` excludes the missing patient from the bootstrap, producing `[0,0]`.

Separately, one test with zero follow-up days becomes \(10^9\) tests per patient-day due to the epsilon denominator.

Aalen–Johansen accepts invalid status values and missing times without adequate validation.

**Manuscript impact — No demonstrated occurrence.**

**Minimal fix:** Use one validated observation mask for point estimates and resampling. Require valid patient identifiers, nonnegative follow-up, supported event codes and finite times. Return undefined rates for zero person-time.

---

## M08. QBA numerical domains and zero-cell behavior need explicit validation

**Location:** `qba.py:31–55,70–85,166,263–268,287–295,308,463,508`.

Observed or directly traceable cases include:

- Sensitivity greater than one yielding a finite inversion.
- Nonfinite probabilities passing insufficient comparison checks.
- `(2,0,0,2)` producing an observed OR of approximately \(4\times10^9\).
- Zero iterations causing division by zero.
- Nonpositive tipping multipliers entering logarithmic calculations.
- Corrected positive cells of 0.5 or less being rejected without an explicit public distinction between positivity and the operational threshold.

The random-error component uses the observed table's log-OR SE. Record-level RD intervals do not receive the same added outcome-model uncertainty as the aOR draws.

The outcome-free PV mode still requires nonmissing validation outcomes and permits outcome-specific transport shifts.

**Manuscript impact — Possible for interpretation.** These are particularly relevant to sparse-data transport and uncertainty claims.

**Minimal fix:** Validate probability, count, iteration and multiplier domains. Document the cell threshold, continuity convention and uncertainty components. Return structured failure reasons.

---

## M09. Manuscript incorrectly attributes Fox QBA failure to convergence

**Location:** M:168; Q:55–67,96–101,195–214; `qba.py:140–155,166–169`.

I independently reconstructed the relevant validation confusion counts, Beta priors and seeded inversion sequence from the existing warehouse data.

| eICU analysis | Validation N | Target N | Accepted inversions |
|---|---:|---:|---:|
| KCl | 13,772 | 65,965 | 0/200 |
| IV magnesium sulfate | 12,739 | 32,750 | 0/200 |

The persisted table confirms zero valid draws at `outputs/tables_v2/table_p4_exploratory_transport_le2013_and_eicu.csv:28,33`.

No imputed regression could have failed to converge in these draws because inversion rejected every draw before regression fitting.

Q:96 also labels any missing estimate as zero valid draws, including the possible case of 1–19 valid draws below the reporting threshold.

**Manuscript impact — Yes, confirmed reporting error.** The numerical inestimability remains unchanged.

**Minimal fix:** Replace the relevant statement with:

> Marginal Fox QBA was inestimable for both eICU electrolyte analyses because none of 200 sampled misclassification parameter sets passed the table-inversion acceptance criteria.

Record separate inversion, imputation-support, regression and reporting-threshold failure counts.

---

## M10. Censored laboratory measurements can affect AKI classification

**Location:** `ontology.py:589–615`; B:284–290,332–340.

A raw inequality such as `>100` with missing `valuenum` receives a censor flag but retains a missing numeric value. A sentinel numeric value with the same textual inequality can instead recover the threshold.

The NWICU builder retains censor flags but the KDIGO calculation receives the numeric thresholds without using the flags.

A read-only sensitivity check of the available 120-hour NWICU laboratory data identified 355 lower-censored creatinine observations. Excluding those measurements changed three pre-landmark, eight stage-1-plus and ten stage-2-plus classifications in that restricted reconstruction.

**Manuscript impact — Possible and empirically supported.** This check was restricted to the available 120-hour reconstruction. It does not establish the number of changes in the full 168-hour published endpoint or establish that exclusion is the correct treatment.

**Minimal fix:** Define an explicit censoring policy, preserve interval information and report a bounded sensitivity analysis. Avoid treating detection limits as unquestionably exact measurements.

---

## M11. Timezone-aware timestamps and native optional-table schemas are insufficiently supported

**Location:** `engine.py:640–655,822–836,1222,1370–1385,1410–1418`.

Timezone-aware inputs can encounter naive sentinel timestamps when `window=None`. Missing interval endpoints can also introduce naive `NaT` arrays.

The PostgreSQL temporary table requires `BIGINT` identifiers and naive `TIMESTAMP`, although the public API permits custom identifier column names.

The optional DataFrame ICU channel expects a label or drug column, and Pyxis expects `hadm_id`. Native MIMIC tables require supporting joins to supply these fields.

`statusdescription <> 'Rewritten'` also excludes SQL NULL statuses, whereas an object-valued pandas comparison can retain missing statuses.

**Manuscript impact — No demonstrated effect.**

**Minimal fix:** Declare and enforce timezone and identifier contracts. Normalize nullable status behavior across backends and explicitly document or implement the required native-table joins.

---

## M12. Empty CLI inputs can produce misleading successful execution

**Location:** `cli.py:95–102,116–133`; `engine.py:1528–1530,1995,2091`.

A header-only cohort can propagate through reconciliation into an empty QC result with no columns. The CLI can write an effectively unreadable QC CSV while returning success.

Missing NWICU `--data-dir` raises an uncaught `ValueError`.

**Manuscript impact — No.**

**Minimal fix:** Reject an empty cohort with a clear nonzero usage/data exit status, or return schema-complete empty tables under an explicitly supported empty mode. Route argument errors through the CLI parser.

---

## M13. Important tests check implementation text or aggregate counts instead of behavior

**Locations and specific weaknesses**

| Test location | Weakness |
|---|---|
| `test_engine_api.py:373–375` | Equal totals can conceal different patients receiving exposure flags |
| `test_engine_api.py:396–406` | Threshold and existence assertions allow large NWICU classification errors |
| `test_engine_api.py:654–672` | Mocked PostgreSQL connector bypasses SQL, native schemas and transaction behavior |
| `test_engine_api.py:749–753` | Source-string assertions can preserve an incorrect timestamp-priority policy |
| `test_core.py:625–627` | Tests quarantine helper directly without exercising the conflict bypass |
| `test_core.py:264–288,302–319` | Insufficient degenerate statistical and independently calculated edge cases |
| `test_core.py:424–430` | Source inspection provides weaker evidence than behavioral execution |
| `test_v24_r11_safeguards.py:30–34` | `fm[s] == fm[s]` is tautological |
| `test_scorecard_mutation.py:4–6,392–423` | Selected mutations cannot establish the stated universal absence of hardcoding |
| `test_core.py:51` | Absolute host-specific ontology path reduces portability |

Neither adapter has an import smoke test capable of detecting C12.

**Manuscript impact — Yes for evidentiary strength.** A passing test count does not establish the claimed implementation coverage.

**Minimal fix:** Add adversarial fixtures for C01–C13, compare admission-level results, execute SQL against disposable schema fixtures in CI, replace tautologies with independently derived mappings and run installed-wheel smoke tests.

---

# MINOR / HARDENING

## H01. Frozen resources match, but runtime integrity verification is absent

**Location:** `engine.py:139–158,168–192`; `ontology.py:470–486`; `pyproject.toml:29–33`.

All three bundled resource hashes matched their corresponding frozen configuration copies and the protocol entries at `PREREGISTERED_REPLICATION_PROTOCOL_v2_4_FINAL_CLOSURE.md:36–41`.

| Resource | Verified SHA-256 |
|---|---|
| `drug_ontology_v2.json` | `ebca22455b685d35d57cbb6ee973dafc9c9d7445b9491192699f3e8cc7654714` |
| `formulary_atc_dualtrack_v21.json` | `d4ea545a79202c0aaa9d9bef6b978359202db3f552488472d4c3971e0019ff9b` |
| `formulary_risk_atlas_v212.csv` | `1c34a9061867751e4efc08773590249ec4a2abacfa47ca7e68d1bec04e6ff112` |

Resource loading itself performs no digest verification. Broad exception handling can silently fall back to another copy or an incomplete dictionary.

**Manuscript impact — No observed integrity failure.** The artifact-verification claim is supported. Automatic runtime verification is not implemented.

**Minimal fix:** Add an explicit verification command or CI integrity check against immutable expected digests. Fail clearly on malformed bundled dictionaries. Leave frozen data unchanged.

---

## H02. Offline screening can lose unmatched query reporting

**Location:** `engine.py:418–435,449–452`; `README.md:37–44`.

The code zips the original query list with a deduplicated mapping.

**Reproduction:** `["heparin", "heparin", "unknown"]` can return an empty unmatched-query list.

The same-direction atlas filter also includes support requirements beyond simply having two observed percentages above 20%. I found 62 qualifying stored flags versus 77 rows under the simpler raw-percentage interpretation.

**Manuscript impact — No demonstrated primary effect.**

**Minimal fix:** Iterate using a normalized per-input mapping and disclose the denominator-support conditions in README and CLI help.

---

## H03. PostgreSQL temporary-table cleanup is incomplete on exceptional paths

**Location:** `engine.py:822–841,1103–1109`.

The active engine uses generated temporary-table names, which is preferable to the obsolete adapter's fixed name. Cleanup can nevertheless be skipped if a later query raises.

This matters especially with caller-owned long-lived connections.

**Manuscript impact — No identified effect.**

**Minimal fix:** Wrap extraction in exception-safe cleanup with appropriate rollback/savepoint handling and preserve caller transaction ownership.

---

## H04. Overlap-weighted RD documentation exceeds the returned result

**Location:** `outcomes.py:323–327,351–353,392–396,448–453`.

The docstring promises overlap-weighted RD and log-OR distortion. Bootstrap code discards the RD output and the returned result exposes the OR comparison.

Successful standard bootstrap counts also need not equal successful overlap-weighted bootstrap counts.

**Manuscript impact — No demonstrated effect.** M:76 emphasizes overlap-weighted odds ratios.

**Minimal fix:** Align the public documentation with the actual returned estimates, or expose the missing RD results and separate usable bootstrap counts.

---

# 4. Manuscript and README claim-versus-code audit

| Claim | Code location | Status | Note |
|---|---|---|---|
| v2.1.2, Python ≥3.10, MIT, M:64 | `pyproject.toml:5–14`; `__init__.py:1–31` | MATCH | Version and project metadata agree. |
| 60/60 tests passing, M:64 | Four files under `tests/` | PARTIAL | 60 test definitions confirmed. Independently executed 45. |
| SHA-256-verified bundled resources, M:64 | `engine.py:139–158`; `ontology.py:470–486` | MATCH | Frozen artifact hashes independently match. Runtime verification absent. |
| Five sequential stages, M:64 | `engine.py:755–790,1948–1984` | MISMATCH | Actual public execution performs backend extraction and union, window filtering, then route/quarantine processing. Era QC occurs separately afterward. |
| Admission-era guard, M:60–64 | `engine.py:1708–1738,1948–1984` | PARTIAL | Formula is correct. Public API defaults to `Not_Checked` and does not restrict the cohort. M:62 appropriately acknowledges warning behavior. |
| Public `exit_col=None`, M:62 | `engine.py:712–716` | MATCH | Confirmed. |
| Five-class MIMIC event semantics, M:64 | `data/drug_ontology_v2.json:3–62`; `engine.py:906–908,995–997` | MATCH | Ontology taxonomy and given/not-given filtering are consistent. |
| NWICU Applied primary, Confirmed excluded | `engine.py:723,1151,1255–1261` | MATCH | Confirmed is opt-in. |
| L1 quarantine of flushes, locks and carriers | `ontology.py:170–195`; `engine.py:579–608,924–929` | MISMATCH | Conflict handling bypasses or destroys some quarantine evidence. |
| Sequential detail → POE → pharmacy fallback | `engine.py:949–981` | PARTIAL | SQL precedence matches. Timestamp policy differs from the appendix. |
| Causal as-of inheritance across all backends, README:114 | `engine.py:969,1205–1215,1275–1360`; B:164–175,215 | MISMATCH | Backdating, invalid orders, incomplete in-memory pharmacy linkage and historical NWICU behavior differ. |
| Package flags route conflict, warehouse uses SQL MAX, M:64 | `engine.py:924–926,952–954,963–965`; A:287–309 | MATCH | This particular distinction is accurately described. |
| Multi-route drugs stay native-only | `ontology.py:307–323,524–541`; `engine.py:595–598` | PARTIAL | Single-route dictionary restriction exists. Text fallback can still resolve multi-route products and receive structured provenance. |
| Track 2B clinical priors default off | `engine.py:718–719`; `ontology.py:522–541` | MATCH | No disabled-prior leakage found. |
| Eight physical MIMIC tables, M:64,111,370 | `engine.py:876–1083` | MISMATCH | Eight principal clinical tables plus `d_items` and `edstays`. |
| Positive ICU amount, excluding Rewritten | `engine.py:1047–1053,1378–1382` | PARTIAL | Correct ordinary cases. Missing-status behavior differs across backends. |
| Pyxis provenance only | `engine.py:1071–1102,1633–1643` | MATCH | Active engine complies. Dormant legacy adapter violates this at `adapters/mimic4.py:399–401`. |
| Inverted orders excluded, valid administrations retained | `engine.py:645–646,1205–1215`; `episodes.py:55–62` | PARTIAL | Invalid Rx rows disappear, but their metadata can survive inheritance. |
| `[-6,24)` and inclusive exit, M:68 | `engine.py:670–678,851–862`; A:505; B:163,217 | MATCH | Point-event boundaries are correct. Interval endpoint contact is deliberately inclusive. |
| Exact exit censoring and capped timestamps | `engine.py:657–691`; `README.md:62` | PARTIAL | Inclusion is capped when an exit is provided. Raw end timestamps remain uncapped. |
| Tier 1 execution and route reconciliation | `engine.py:559–608,1513–1646` | PARTIAL | Core functionality exists, with material classification defects. |
| Tier 2 timing and sequence reconciliation | `engine.py:684–690,1532–1556,1602–1613` | PARTIAL | Carried-in timing exists. Endpoint clipping and tied-event semantics need correction. |
| Tier 3 dose metadata without universal conversion | `engine.py:930–944,1322–1324`; `README.md:98–102` | PARTIAL | Correct guardrail approach in PostgreSQL. In-memory conflicts are not detected. |
| Four default reconciliation states | `engine.py:1615–1623` | MATCH | Correct for validated binary inputs. |
| Full optional five-state provenance, README:117 | `engine.py:949–958,1574–1608`; `episodes.py:84–98` | PARTIAL | POE is linked through eMAR, limiting standalone POE-only evidence. |
| Directional rates and positive agreement, M:68 | `engine.py:1997–2009`; `audit.py:87–139` | MATCH | Formulas agree for valid complete inputs. |
| 708-token atlas and NWICU 340/333 matches, README:29 | Bundled atlas; `engine.py:415–457` | MATCH | Independently confirmed. |
| Era and route QC card, README:100 | `engine.py:1973–1984,2015–2031` | MATCH | Expected fields and optional checks are implemented, subject to merge validation. |
| Patient-clustered landmark uncertainty, M:76 | `outcomes.py:357–415` | PARTIAL | Cluster resampling exists. Insufficient identification guards and separate OW draw counts remain. |
| Fox failed to converge, M:168 | `qba.py:140–155`; Q:55–67,96–101 | MISMATCH | Both eICU electrolyte analyses rejected all 200 inversions before regression. |

### External schema cross-check

The active PostgreSQL engine's principal column names agree with the published [MIMIC-IV PostgreSQL schema](https://raw.githubusercontent.com/MIT-LCP/mimic-code/main/mimic-iv/buildmimic/postgres/create.sql), including `emar_detail.dose_given`, `dose_given_unit`, `pharmacy.route` and the ICU infusion fields.

The published [PostgreSQL key constraints](https://raw.githubusercontent.com/MIT-LCP/mimic-code/main/mimic-iv/buildmimic/postgres/constraint.sql) also reduce the risk of unrelated time and route values being combined by `MIN()` and `MAX()` for canonical POE and pharmacy keys. That risk should be treated as a concern for noncanonical or duplicated loads. The `emar_detail` multi-component aggregation issue remains relevant.

Actual NWICU v0.1.0 gzip headers were checked against `engine.py:1136–1159`. The requested prescription and eMAR fields exist. NWICU's native eMAR does not supply equivalent route and dose detail, making the limitations of linked inheritance materially important.

---

# 5. No-Issue Verification Checklist

The following checks were explicitly performed and found clean within the stated scope.

- [x] **Active-engine SQL parameterization.** No exploitable user-controlled SQL interpolation identified in `engine.py:822–870`. Query patterns are bound parameters, LIKE metacharacters are escaped, and temporary identifiers are generated internally.
- [x] **PostgreSQL composite dose tuple protection.** Ordinary complete tuples cannot be silently reconstructed by independently maximizing dose and unit, `engine.py:930–944`.
- [x] **Point-event half-open window semantics.** Events exactly at +24 hours are excluded from the primary window, `engine.py:671–674,855–859`.
- [x] **Inclusive exit convention.** Events exactly at a valid supplied exit timestamp are eligible, subject to the window boundary.
- [x] **Cancelled prescription exclusion from active Rx flags.** `episodes.py:55–62` correctly rejects inverted intervals.
- [x] **Strictly prior KDIGO comparisons for correctly typed observations.** Equal-time creatinine measurements do not supply each other's prior baseline, `outcomes.py:95–107`.
- [x] **Track 2B gating.** Clinical priors are not applied when disabled, `ontology.py:538–541`.
- [x] **Verified-administration taxonomy.** NWICU Confirmed and MIMIC Not Given are excluded from primary verified administration.
- [x] **Active-engine Pyxis separation.** ED dispensing does not itself create a verified administration.
- [x] **Ordinary agreement statistics.** Positive agreement, kappa, directional discordance and Wilson calculations are consistent for supported inputs.
- [x] **Aalen–Johansen ordinary tied-event arithmetic.** Correct shared risk-set handling for valid event codes and finite observation times.
- [x] **Deterministic random-number initialization.** Seeded NumPy generators are used in the inspected bootstrap and QBA implementations.
- [x] **Package entry point and data inclusion declarations.** `pyproject.toml:23–33` correctly declares the CLI and bundled JSON/CSV resources.
- [x] **Frozen-resource integrity.** All three bundled SHA-256 digests match the protocol.
- [x] **Independent NWICU primary exposure reconstruction.** Exact admission-set agreement for all 11 administration scenarios.

## Final recommendation

**Hold the next public release until the critical defects are corrected.** Prioritize quarantine, temporal inheritance, token matching, pandas compatibility and statistical identification safeguards.

For the manuscript, correct the Fox failure explanation, timestamp-priority description, physical-table count and five-stage execution wording. Preserve the existing frozen artifacts and report any subsequent numerical sensitivities as separately versioned analyses.

The strongest reassuring finding is the exact independent reproduction of all 11 NWICU primary administration flags, including their stability under removal of future-linked route and drug-type metadata. That evidence supports the corresponding primary exposure classifications while leaving the remaining package and endpoint defects open.