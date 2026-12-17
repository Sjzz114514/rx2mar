# G-Academician hostile engineering and biostatistical audit

**Software:** `rx2mar` v2.1.2  
**Target journal:** *npj Digital Medicine*  
**Audit mode:** Read-only source inspection, empirical verification, statistical reconstruction and methodological review  
**Submission verdict:** **NO-GO — major revision required before submission**

---

## 1. Executive verdict

The underlying research problem is important. The empirical evidence that medication exposure definitions can materially change downstream research results is convincing in several examples.

The current software and mechanistic analysis, however, make substantially stronger claims than their implementations support.

I identified **16 P0 findings, 24 P1 findings and 7 P2 findings**.

| Severity | Count | Interpretation |
|---|---:|---|
| **P0 (Blocking Bug / Incorrect Output)** | **16** | Demonstrably incorrect outputs, broken advertised functionality or invalid statistical classifications |
| **P1 (Important Methodological or Edge-Case Defect)** | **24** | Material threats to validity, transportability, reliability or reproducibility |
| **P2 (Minor Polish)** | **7** | Documentation, maintainability and presentation weaknesses |

### The most damaging findings

1. **Five-state provenance is structurally broken.** The public API supplies an all-zero upstream-order vector. In a real MIMIC-IV sample, 27 of 29 observations labeled as having no upstream order had temporally preceding linked POE or pharmacy evidence.
2. **NWICU extraction loses genuine medication administrations.** The actual eMAR file has no route column. The extractor discards the prescription linkage key. In the first 300 admissions, it returned zero norepinephrine exposures despite 21 Applied records in 15 admissions.
3. **The era warning recommended in the README is wrong for native MIMIC-IV data.** `anchor_year` is a de-identified shifted year.
4. **The event timeline is not deduplicated and does not establish exact first-dose timing.** The implementation counts ICU and eMAR documentation independently and treats continuing infusions as potential first administrations.
5. **The mechanism model contains predictors constructed from the exposure outcomes themselves.** The blanket non-circularity claim fails.
6. **The advertised HC3 fractional-logit inference is not HC3.** I reproduced identical HC0 and HC3 standard errors under the installed statsmodels 0.14.6.
7. **NWICU external predictive performance is poor.** Three of four raw out-of-hospital predictive \(R^2\) values are negative.
8. **The claimed conditional differential misclassification test is not a valid general test of conditional independence.** Its inference also ignores patient-level clustering.
9. **The proposed mechanism correlation is fragile.** Removing the methylprednisolone drug pair reduces Pearson correlation from 0.938 to 0.268.
10. **The equivalence classifier produces demonstrably incorrect results.** It rejects equivalence whenever a confidence interval excludes zero, even when the entire interval lies inside every specified equivalence margin.
11. **Several supposedly dynamically generated Pillar 5 conclusions are hardcoded.** Some are demonstrably incorrect.
12. **Replacing the existing risk cutoffs with McHugh and missing-data thresholds would not establish authoritative risk categories.** Those references concern different statistical quantities.

My strongest recommendation is to preserve the scientific contribution around **empirical exposure-definition sensitivity**, substantially narrow the mechanistic claims, and repair the public inference and extraction interfaces before advertising a reusable clinical research tool.

---

# 2. Audit scope and verification

## 2.1 Complete source inspection

I inspected every line of all six requested files.

The following identifiers refer to their exact absolute paths throughout this report.

| ID | Absolute file path | Lines |
|---|---|---:|
| E | `G:\LLM study New\rx2mar\src\rx2mar\engine.py` | 1–1086 |
| C | `G:\LLM study New\rx2mar\src\rx2mar\cli.py` | 1–118 |
| I | `G:\LLM study New\rx2mar\src\rx2mar\__init__.py` | 1–31 |
| T | `G:\LLM study New\rx2mar\tests\test_engine_api.py` | 1–177 |
| R | `G:\LLM study New\rx2mar\README.md` | 1–110 |
| M | `G:\LLM study New\rx2mar\scripts\v2_41_mechanism_predictors_and_propagation.py` | 1–1175 |
| | **Total** | **2,697** |

I additionally traced relevant dependencies, warehouse construction scripts, original replication code, ontology configuration, atlas data and stored statistical outputs.

## 2.2 Empirical checks performed

| Verification | Result |
|---|---|
| Local MIMIC-IV PostgreSQL schema inspection | Completed |
| Four MIMIC-IV extraction SELECTs against 1,000 high-eMAR admissions | Completed |
| MIMIC-IV linked upstream-order diagnostic | Completed |
| Comparison against warehouse IV methylprednisolone and IV heparin flags | Completed |
| Actual NWICU compressed CSV header inspection | Completed |
| Actual NWICU extraction on first 300 admissions | Completed |
| Independent NWICU medication and pharmacy-link inspection | Completed |
| Synthetic overlap, censoring, alias, empty-result and residual-model checks | Completed |
| Three substantive existing unit-test functions | Passed |
| Module 1 recomputation from saved workflow features | Completed |
| Module 2 recomputation from patient-level warehouse and replication artifacts | Completed |
| Module 3 recomputation from replication artifacts | Completed |
| External statistical reference verification | Completed |

**Read-only compliance:** No project files were modified. PostgreSQL checks used read-only transactions. I replaced the engine's temporary-table upload with an equivalent inline cohort solely inside the audit process. Consequently, production temporary-table handling was inspected statically, while the four extraction queries were exercised against the actual database.

I did not regenerate the entire original warehouse or rerun every original published-study replication. The mechanism analyses were independently recomputed using the existing upstream data.

---

# 3. P0 findings — blocking bugs and incorrect outputs

## P0-01 — Five-state provenance is mathematically incapable of recovering two states

**P0 (Blocking Bug / Incorrect Output)**

**Locations:** E 458–526, 378–383, 928–938.

Supporting implementation in `G:\LLM study New\rx2mar\src\rx2mar\episodes.py`, lines 66–98.

The decisive defect is E 929–934.

```python
out["five_state_provenance"] = classify_five_states(
    out["rx_exposed"], out["admin_exposed"],
    np.zeros(len(out), dtype=int),
    out["has_explicit_not_given"],
    out["has_ed_pyxis"],
)
```

The third argument is `has_upstream_order`.

It is always zero.

Consequently:

| State | Intended meaning | Public API behavior |
|---|---|---|
| 1 | Rx and administration | Reachable |
| 21 | Rx only, explicit non-administration | Reachable |
| 22 | Rx only, no explicit non-administration | Reachable |
| 3 | Administration without Rx, upstream order present | **Impossible** |
| 4 | Administration without Rx, no upstream order | Artificially inflated |
| 51 | Pyxis-only evidence | Reachable on PostgreSQL |
| 52 | Upstream-order-only evidence | **Impossible** |

The PostgreSQL query already accesses POE and pharmacy, but uses them for route inheritance and discards their order provenance.

### Empirical confirmation

In the 1,000-admission MIMIC-IV extraction using the integration test's three drugs and \([-6,48)\) window, the public API returned:

| State | Count |
|---|---:|
| 0 | 2,215 |
| 1 | 701 |
| 21 | 18 |
| 22 | 36 |
| 3 | **0** |
| 4 | **29** |
| 51 | 1 |
| 52 | **0** |

An instrumented read-only query identified preceding POE or pharmacy timestamps among **27/29** state-4 observations. These links require drug-identity validation before final classification, but the all-zero implementation ignores them unconditionally.

The existing independent warehouse already recognizes substantial state-3 and state-52 populations. For example, its high-eMAR IV methylprednisolone data contain 1,204 state-3 and 15 state-52 observations.

**Minimal fix:** Retain linked order identifiers and validated preceding-order indicators. Query independent upstream pharmacy/POE evidence even when no administration exists. Aggregate `has_upstream_order` by cohort-instance and drug, pass its actual values into `classify_five_states()`, and explicitly represent unavailable provenance on unsupported backends.

---

## P0-02 — NWICU administration route inheritance is absent

**P0 (Blocking Bug / Incorrect Output)**

**Locations:** E 619–657, 713–749. T 103–128, 168–177.

I inspected the actual NWICU v0.1.0 files.

`nw_hosp/emar.csv.gz` contains:

```text
subject_id, hadm_id, emar_id, emar_seq, poe_id,
pharmacy_id, enter_provider_id, charttime, medication,
event_txt, scheduletime, storetime
```

There is **no `route` column**.

The prescriptions file contains both `pharmacy_id` and `route`.

However:

- E 622 excludes `pharmacy_id` from the prescription reader.
- E 640 reads `pharmacy_id` from eMAR.
- E 653–657 sends the two frames onward without joining them.
- E 738 assigns an empty primary route whenever the eMAR frame lacks `route`.

Therefore, actual NWICU administrations depend on product-text inference and route priors, even when a relevant linked prescription exists.

### Empirical confirmation

Among the first 300 NWICU admissions, within \([-6,24)\):

| Drug | Applied events | Route-related finding |
|---|---:|---|
| Furosemide | 64 | 38 eMAR events classified `unresolved_orphan` |
| Fentanyl | 117 | 102 eMAR events classified `unresolved_orphan` |
| Norepinephrine | 21 | All lost by ingredient matching |
| Heparin-prefix products | 163 | Multiple genuine linked routes, including IV and SC |

All 64 furosemide administrations linked to a prescription by admission and pharmacy ID. Thirteen occurred before the linked prescription start time. This also demonstrates why an unrestricted lookup would introduce future-information leakage.

The existing unit test at T 115–121 supplies an artificial eMAR `route` column that the real NWICU data do not contain.

**Minimal fix:** Read prescription `pharmacy_id`, retain original prescription timing, and perform a deterministic admission-plus-pharmacy linkage. Apply a documented as-of rule, preserve ambiguous or future links separately, and classify route using structured prescription evidence only when eligible. Keep product-derived and inherited route provenance distinguishable.

---

## P0-03 — Drug stem prefiltering and incomplete normalization produce false-negative exposure

**P0 (Blocking Bug / Incorrect Output)**

**Locations:** E 58–88, 91–123, 419–424, 448–450, 517–519, 546–548, 573–575, 615–647.

Supporting implementation in `src\rx2mar\ontology.py`, lines 132–150 and 794–816.

The optimization assumes that at least one canonical query stem must appear literally in every matching raw label.

That assumption is false.

For example, the ontology deliberately maps:

| Raw token | Canonical token |
|---|---|
| `hepari` | `heparin` |
| `albut` | `albuterol` |
| `albute` | `albuterol` |
| `albuter` | `albuterol` |
| `vancomyci` | `vancomycin` |
| `acetominophen` | `acetaminophen` |

The PostgreSQL prefilter rejects these before normalization.

I verified that the local MIMIC-IV prescriptions table contains 2 exact `hepari`, 9 `albut`, 4 `albute` and 13 `albuter` records database-wide. These counts establish actual vulnerable raw labels, although individual cohort eligibility was not evaluated for those records.

### More consequential NWICU failure

For a query of `norepinephrine`, the engine builds:

```python
{"norepinephrine": {"norepinephrine"}}
```

Real NWICU labels normalize into tokens such as:

```text
norepinephrine_bitartrate-d5w
norepinephrine_bitartrate
```

In the first 300 admissions, I independently identified:

- 21 Applied norepinephrine records.
- 15 distinct admissions.
- 21 linked prescriptions.
- 15 records with preceding linked prescription start times.

The API returned:

```text
n_rx = 0
n_admin = 0
cohen_kappa = 1.0000
route_qc_tier = GREEN
```

This is a particularly dangerous failure because exposure loss is accompanied by reassuring QC.

There is also inconsistent punctuation normalization. A hyphenated piperacillin–tazobactam query and a slash-form query do not necessarily retrieve the same candidates, even though the NWICU cleaner explicitly recognizes both.

**Minimal fix:** Build an explicit reversible raw-alias-to-canonical mapping, including salts, formulation suffixes, common abbreviations, database-specific labels and known truncations. Generate prefilters from the complete raw-alias set. Disable the optimization whenever completeness cannot be guaranteed. Add positive-control sensitivity tests against independently enumerated source labels.

---

## P0-04 — Query-order-dependent parent and salt assignment

**P0 (Blocking Bug / Incorrect Output)**

**Locations:** E 108–123, 337–341, 448–450, 692–694, 730–732.

The code creates a many-to-one dictionary:

```python
for q_key, tok_set in qmap.items():
    for t in tok_set:
        tok_to_query[t] = q_key
```

The last query overwrites earlier mappings.

I reproduced the following synthetic result:

| Query | Heparin sodium order assigned to | Heparin administration assigned to |
|---|---|---|
| `["heparin", "heparin_sodium"]` | `heparin_sodium` | `heparin` |
| `["heparin_sodium", "heparin"]` | `heparin` | `heparin` |

Reversing the order of the input list changes concordance.

This violates a basic deterministic API invariant and can change study inclusion.

**Minimal fix:** Reject overlapping ingredient-parent and formulation requests with an explanatory error, or implement an explicit many-to-many query mapping with a documented duplication policy. Preserve the original canonical formulation independently of the requested analysis group.

---

## P0-05 — Duplicate admission anchors silently destroy ICU-stay cohorts

**P0 (Blocking Bug / Incorrect Output)**

**Locations:** E 328–335, 398–406, 849–857, 984–992. C 57–58. R 47–68.

The engine executes:

```python
coh = coh.drop_duplicates(subset=[id_col])
```

MIMIC-IV admissions can contain multiple ICU stays. A cohort using `hadm_id` with different `intime` anchors will silently retain the first anchor and discard subsequent observations.

Meanwhile, supplying `id_col="stay_id"` to PostgreSQL raises an error.

NWICU CSV extraction also assumes that the requested cohort key exists directly in hospital prescription and eMAR files.

The public interface therefore cannot faithfully support the advertised arbitrary cohort and anchor semantics.

**Minimal fix:** Introduce a unique `cohort_row_id` distinct from the hospital linkage key. Preserve `hadm_id`, optional `stay_id`, anchor and exit separately. Join hospital sources by admission, ICU sources by the appropriate stay or admission rule, and aggregate by cohort-instance ID. Until implemented, reject duplicate IDs with inconsistent anchors.

---

## P0-06 — Interval-order timing and exit censoring generate incorrect results

**P0 (Blocking Bug / Incorrect Output)**

**Locations:** E 331–335, 369–383, 410–415, 433–444, 533–543, 685–696, 756–771, 875–885, 908.

There are three separate defects.

### A. Active orders predating the window become apparent within-window first orders

For a window of \([0,24)\), I supplied an order beginning at −10 hours and remaining active through +1 hour.

The engine returned:

```text
first_rx_hr = -10
```

The overlap flag is legitimate. The returned timing requires a separate interpretation.

A continuing infusion beginning before the window creates the same problem for `first_admin_hr`.

In the actual MIMIC-IV IV-only sample, four retained prescription events had relative times earlier than the specified −6-hour boundary.

### B. Exit before window start can still produce positive exposure

The engine checks only:

```python
event_time <= exit_time
```

I reproduced an order beginning at −10 hours, ending at +1 hour, with cohort exit at −3 hours and analysis window \([0,24)\).

The order survived extraction despite the patient having already exited before the analysis window began.

### C. All rows censored causes a crash

When all raw events are removed by exit censoring, `_resolve_routes_and_filter()` immediately returns the empty frame without creating the derived route columns.

E 383 then raises:

```text
KeyError: ['route_raw', 'route_resolved',
           'route_track_used'] not in index
```

**Minimal fix:** Preserve raw start and stop times and calculate a separate effective interval intersection.

\[
L=\max(t_{\text{start}},t_{\text{window start}})
\]

\[
U=\min(t_{\text{stop}},t_{\text{window end}},t_{\text{exit}})
\]

Define boundary conventions explicitly, including zero-duration orders and exit equality. Reject empty person-time. Preserve raw initiation, carried-in exposure and first within-window evidence as separate variables. Return a stable empty schema after every filtering stage.

---

## P0-07 — The “verified, deduplicated, exact first-dose” timeline is incorrectly advertised

**P0 (Blocking Bug / Incorrect Output)**

**Locations:** E 458–461, 520–525, 528–556, 588–594, 788–794, 881–892. R 12–18, 56–68, 86.

The engine concatenates source-channel observations. It performs no cross-channel medication episode reconciliation.

The event count is:

```python
n_admin_events=("is_verified_admin", "size")
```

A single infusion can contribute:

- A pump record.
- An eMAR start.
- A rate adjustment.
- An in-progress confirmation.
- An infusion-completion record.

These can refer to one treatment episode.

The existing configuration explicitly includes continuation events such as `Infusion Complete`, `Rate Change` and `In Progress`.

I identified **12 distinct same-drug, same-admission, same-timestamp cross-channel administration groups** in the actual 1,000-admission IV sample. These are potential duplicate documentation groups requiring reconciliation. The engine has no mechanism for adjudicating them.

The timing also fails when an ongoing infusion first becomes visible through a continuation record.

**Minimal fix:** Preserve source-event identifiers, start/stop timestamps, event status, infusion linkage and administration subtype. Construct an explicit episode layer and distinguish:

- `first_verified_evidence_hr`
- `first_observed_initiation_hr`
- `prevalent_at_window_start`
- `n_source_records`
- `n_reconciled_episodes`

Remove the exact first-dose and deduplication claims until validated.

---

## P0-08 — MIMIC-IV eMAR detail aggregation can produce fictitious doses and routes

**P0 (Blocking Bug / Incorrect Output)**

**Locations:** E 477–486, 501–514.

The SQL independently computes:

```sql
MAX(NULLIF(ed.route, ''))
MAX(NULLIF(ed.administration_type, ''))
MAX(ed.dose_given)
MAX(ed.dose_given_unit)
```

This is clinically unsafe aggregation.

`dose_given` is a text field. `MAX()` therefore operates lexicographically. Multiple product-level components may contribute to one administration, while independently selected values and units can originate from different detail rows.

The official MIMIC documentation describes multiple subordinate formulary records per event and the meaning of `parent_field_ordinal`. [MIMIC-IV eMAR detail documentation](https://mimic.mit.edu/docs/iv/modules/hosp/emar_detail.html).

An analogous issue exists for route and administration type. Lexicographic selection silently resolves disagreement between detail rows.

**Minimal fix:** Retain parent/child structure and source-level detail. Derive dose using an explicitly validated component rule. Aggregate only compatible numeric values and units. Mark conflicting route or unit evidence as ambiguous. Never advertise independently maximized text values as the actual administered dose.

---

## P0-09 — NWICU explicit non-administration evidence is discarded

**P0 (Blocking Bug / Incorrect Output)**

**Locations:** E 635–650, 723–729. T 103–128.

The real NWICU eMAR contains `Not Given`.

The configuration explicitly defines this at `configs\drug_ontology_v2.json`, lines 56–61.

The engine instead uses:

```python
ng_set = set()
```

The CSV reader also excludes every non-administration event before downstream processing.

Among the first 300 NWICU admissions in the default window, I observed:

| eMAR status | Records |
|---|---:|
| Applied | 4,786 |
| Confirmed | 1,928 |
| Not Given | **1,800** |

Thus, NWICU state 21 is systematically unavailable, even when explicit documentation exists.

The default exclusion of `Confirmed` is implemented correctly according to the current study policy. The non-administration evidence loss is independent of that decision.

**Minimal fix:** Include ontology-defined `Not Given` events in the NWICU extraction whitelist. Preserve them as `emar_not_given`, apply the same ingredient and route linkage rules, and add actual NWICU state-21 test cases.

---

## P0-10 — Empty detailed output and in-memory Pyxis handling violate the public API

**P0 (Blocking Bug / Incorrect Output)**

**Locations:** E 240–259, 660–678, 751–794, 849–868, 928–940.

Two advertised behaviors fail.

### Empty detailed reconciliation

The early return at E 859–868 omits all detailed provenance columns, even with `detailed=True`.

Consequently, the output schema changes according to whether any medication events happened to be observed.

### In-memory ED Pyxis

`Rx2MarEngine.from_dataframes()` accepts `ed_pyxis`, and `_extract_dataframes()` accepts `include_ed_pyxis`.

Its implementation never processes that frame.

A synthetic Pyxis-only observation produced zero events and an unexposed reconciliation.

**Minimal fix:** Centralize output-schema construction, including every detailed column. Implement the in-memory Pyxis branch using the same non-administration semantics as PostgreSQL, or reject unsupported parameters explicitly.

---

## P0-11 — Era coverage QC is invalid for native MIMIC-IV

**P0 (Blocking Bug / Incorrect Output)**

**Locations:** E 982–999. C 63, 100–103. R 76. T 50, 95–98.

The README recommends:

```python
anchor_year_col="anchor_year"
```

The engine then compares this value directly with 2017.

Native MIMIC-IV `anchor_year` is a shifted year. Real calendar years are represented by `anchor_year_group` combined with the offset between admission year and shifted anchor year. [Official MIMIC-IV patients documentation](https://mimic.mit.edu/docs/iv/modules/hosp/patients.html).

The unit test supplies fictitious unshifted `anchor_year` values, masking the defect.

Furthermore:

```python
yr = pd.to_numeric(..., errors="coerce")
```

converts values such as `"2011 - 2013"` into missing values. The subsequent comparison counts no early years and incorrectly reports:

```text
OK (all stays >= 2017)
```

I reproduced this exact result.

The project's own warehouse builder already implements the correct bounds at `scripts\v2_10a_build_mimic4.py`, lines 64–65 and 98–108.

**Minimal fix:** Accept precomputed `adm_yr_lo`, `adm_yr_hi` or `in_high_emar_era`. Alternatively derive calendar bounds directly from the native fields. Distinguish confirmed high-coverage, confirmed early, transition and unknown admissions. Unknown coverage must never generate an all-clear message.

---

## P0-12 — Degenerate concordance returns perfect reliability and green QC

**P0 (Blocking Bug / Incorrect Output)**

**Locations:** E 947–955, 1003–1020.

The kappa implementation returns:

```python
if abs(1.0 - pe) < 1e-12:
    return 1.0
```

When both exposure definitions are constant, Cohen's kappa is undefined.

For two all-negative vectors:

\[
\kappa=\frac{1-1}{1-1}=\frac00
\]

The route calculation simultaneously assigns zero unresolved percentage when there are no exposed observations.

This caused the real NWICU norepinephrine extraction failure to receive perfect kappa and green QC.

**Minimal fix:**

- Return `NaN` for undefined kappa.
- Report observed agreement separately.
- Return `NaN` for route unresolved percentage when its denominator is zero.
- Use `NA / Not evaluable` for the route QC tier.
- Add explicit `no_exposure_detected` and `single_class` indicators.

---

## P0-13 — Residual bias audit can issue “OK” when no hypothesis test was estimable

**P0 (Blocking Bug / Incorrect Output)**

**Locations:** E 1041–1082.

The engine requires at least ten observations in each discordant cell before testing it, but does not require adequate comparator cell sizes.

More importantly:

```python
diff_alert = bool(
    (np.isfinite(fp_p) and fp_p < 0.05)
    or (np.isfinite(fn_p) and fn_p < 0.05)
)
```

When both p-values are missing, `diff_alert` is false.

The resulting output is:

```text
OK: No Strong Conditional Residual Gap
```

I reproduced this using:

- Perfect Rx–Admin agreement.
- Four discordant observations among 160 admissions.
- A perfectly separated outcome model that generated warnings.

The latter two cases are particularly problematic.

The code additionally catches all fitting exceptions and silently continues.

**Minimal fix:** Introduce explicit statuses such as `NOT_APPLICABLE`, `INSUFFICIENT_DISCORDANCE`, `INSUFFICIENT_COMPARATOR`, `SEPARATION`, `NONCONVERGENCE`, `PARTIALLY_EVALUABLE`, `ESTIMATED` and `MODEL_FAILED`. Always emit the requested output columns and failure reason. Never interpret missing tests as evidence of no residual association.

---

## P0-14 — Module 1 reports an incorrect ICU-only decomposition of r2

**P0 (Blocking Bug / Incorrect Output)**

**Locations:** M 248–258.

The script calculates:

\[
100\frac{N(\mathrm{ICU}=1,\mathrm{eMAR}=0)}
{N(\mathrm{Rx}=0,\mathrm{Admin}=1)}
\]

The numerator includes patients with active prescriptions.

The denominator excludes them.

The upstream source definition is explicit at `scripts\v2_20_full_formulary_5layer_audit.py`, lines 344–348.

These sets are not nested.

The script then clips the resulting percentage to 100%, concealing the denominator error.

### Confirmed examples

| Drug token | ICU without eMAR | All Rx-negative Admin-positive | Raw erroneous percentage |
|---|---:|---:|---:|
| `magnesium_sulfate` | 4,130 | 3,548 | 116.4% |
| `potassium_chloride` | 1,928 | 1,795 | 107.4% |
| `heparin_sodium` | 2,295 | 175 | **1,311.4%** |
| `propofol` | 630 | 460 | 137.0% |
| `dexmedetomidine` | 118 | 54 | 218.5% |
| `vasopressin` | 103 | 55 | 187.3% |

Nine formulary rows have a numerator greater than their denominator.

Even percentages below 100% can still be incorrect.

**Minimal fix:** Recompute the numerator from the admission-level joint exposure table:

\[
N(\mathrm{Rx}=0,\mathrm{ICU}=1,\mathrm{eMAR}=0)
\]

Divide by \(N_{01}\), retain the complementary eMAR-involved category and assert that the two counts sum exactly to \(N_{01}\). Remove clipping as a substitute for logical validation.

---

## P0-15 — Fractional-logit HC3 inference is incorrectly labeled and contains a leverage-one category

**P0 (Blocking Bug / Incorrect Output)**

**Locations:** M 391–430, 1130–1136.

The script advertises HC3 robust standard errors and uses:

```python
res_glm = glm.fit(cov_type="HC3", maxiter=100)
```

I independently fitted the same model under the installed statsmodels 0.14.6 with `HC0` and `HC3`.

| Model | Maximum absolute difference in standard errors |
|---|---:|
| Primary N270 r1 | **0.0** |
| Primary N270 r2 | **0.0** |
| Broader r2 model | **0.0** |

Statsmodels documents the GLM fallback for HC1–HC3 covariance options. [Statsmodels GLM implementation](https://www.statsmodels.org/devel/_modules/statsmodels/genmod/generalized_linear_model.html).

There is a second, independent problem.

The primary design contains only one vaccine observation:

```text
influenza_vaccine_quadrivalent
```

Its hat-matrix leverage is approximately 1.0.

A genuine leverage-based HC3 correction requires division by \(1-h_{ii}\). A singleton fixed-effect category makes this singular or numerically unusable.

The existing r2 vaccine-domain output reports:

| Quantity | Reported value |
|---|---:|
| Coefficient | −12.8386 |
| Alleged HC3 SE | 1.6194 |
| P-value | \(2.22\times10^{-15}\) |
| AME | −15.291 pp |

A highly significant domain effect supported by one vaccine is indefensible.

**Minimal fix:** Remove or prespecify pooling of singleton domains. Validate rank and leverage before modeling. Use a verified covariance estimator appropriate for fractional responses and analytic weights, with ingredient-family dependence addressed. Rename existing HC0-like output accurately if retained.

---

## P0-16 — Module 3 equivalence verdicts, agreement flags and MCID classification are incorrect

**P0 (Blocking Bug / Incorrect Output)**

**Locations:** M 901–938, 942–981, 995–1004, 1053–1074.

This is the most serious statistical defect in the submission.

### A. Statistical significance is incorrectly made incompatible with equivalence

The implementation requires:

```python
in_fda = (not ci_excl_0) and (m_eq <= FDA_LOG)
```

It therefore declares a statistically detectable difference ineligible for equivalence.

That is mathematically wrong. A sufficiently precise, small nonzero difference can be statistically significant and practically equivalent simultaneously. [Equivalence testing principles](https://pmc.ncbi.nlm.nih.gov/articles/PMC5502906/).

The stored NR3-2 strict-baseline comparison provides a direct counterexample.

| Quantity | Value |
|---|---:|
| Estimated log-OR difference | 0.008414 |
| 95% CI | [0.001165, 0.015628] |
| Maximum absolute bound | 0.015628 |
| Ratio factor | 1.01575 |
| CI excludes zero | Yes |
| Entire CI within ±10% ratio bounds | **Yes** |
| Entire CI within 0.80–1.25 | **Yes** |
| Current script's two classifications | **False, False** |

The source is `outputs\replication_v2\NR3_2_PMC13825851_mimic4_paired_bootstrap.csv`, line 43.

### B. The purported ±10% interval is incorrectly implemented

Using:

\[
|\Delta|\leq\log(1.10)
\]

produces:

\[
0.90909\leq \exp(\Delta)\leq1.10
\]

An arithmetic ±10% ratio interval is:

\[
0.90\leq\exp(\Delta)\leq1.10
\]

or:

\[
-0.105361\leq\Delta\leq0.095310
\]

The currently implemented interval is a symmetric multiplicative factor of 1.10. That is a legitimate sensitivity definition if labeled accurately.

### C. RCT-DUPLICATE classifications are hardcoded

M 950 assigns `False, False` to R7.

M 981 assigns `True, True` to R2 AUROC.

Neither pair is derived from corresponding arm-specific estimates and intervals.

### D. Author MCID is applied to the wrong estimand

I inspected the original cloned author code:

`G:\LLM study New\rx2mar\outputs\replication_v2\cloned_repos\PMC13825851__klierto_ppi-famotidine-delirium\code\asd.py`

- Line 29 defines `MCID = 0.75`.
- Lines 1068–1077 apply it to the original treatment-effect OR and its confidence interval.

The mechanism script converts that treatment-effect MCID into a symmetric equivalence threshold for a **difference between two log-OR estimates**.

These are different estimands.

It then applies the threshold to NWICU antipsychotic proxies as well.

**Minimal fix:** Separate difference detection, interval containment, clinical interpretation and external agreement into independent fields. Calculate containment directly from lower and upper bounds. Remove unsupported MCID classifications and return `NA` when arm-specific comparison data or an appropriate clinical margin are unavailable.

---

# 4. P1 findings — substantial methodological and edge-case defects

## A. Extraction and reconciliation

### P1-01 — PostgreSQL extraction commits caller-owned transactions

**P1 (Important Methodological or Edge-Case Defect)**

**Locations:** E 401–408, 797–818.

The engine accepts an existing connection and unconditionally executes `self.conn.commit()`.

This can commit unrelated pending work belonging to the caller. The code also uses a fixed temporary-table name and never explicitly closes its cursor.

**Minimal fix:** Distinguish engine-owned and caller-owned connections. Use isolated temporary-table lifecycle management, unique names and explicit cursor cleanup. Never commit a caller-owned transaction without a documented opt-in.

---

### P1-02 — SQL construction is inadequately parameterized

**P1 (Important Methodological or Edge-Case Defect)**

**Locations:** E 410–424, 461–475. M 207–220.

I found no demonstrated direct SQL injection in the normal execution path.

The window inputs are converted to floats. Drug stems undergo normalization and apostrophe escaping. Cohort values are uploaded through a COPY operation. The tested PostgreSQL server also uses standard-conforming strings.

Nevertheless, the design relies on manual literal interpolation. It does not reliably validate finite window bounds, and fallback tokens may retain pattern-sensitive characters.

Double percent signs in these SQL LIKE literals are redundant but were accepted by the live database.

**Minimal fix:** Bind patterns, event sets and numeric window values through database parameters. Validate finite ordered window endpoints. Escape LIKE metacharacters when literal matching is intended.

---

### P1-03 — SQL route inheritance lacks sufficient cardinality and provenance controls

**P1 (Important Methodological or Edge-Case Defect)**

**Locations:** E 488–514.

The POE and pharmacy lookup tables group by identifier and timestamp. The final joins use identifiers alone.

If source identifiers have multiple temporal records, a medication scan can be multiplied. An eligibility check in a `CASE` expression does not prevent future or duplicate lookup rows from participating in the join.

The single audit sample contained 2,869 distinct eMAR events across 2,869 output rows. I therefore did not observe duplication in that sample.

However, the general implementation does not enforce the claimed as-of invariant.

**Minimal fix:** Select at most one eligible record per source event using a deterministic ranked or lateral as-of join, restricted by patient/admission and appropriate ordering keys. Preserve conflicts, linkage timestamps and source provenance. Assert uniqueness of source event identifiers after joining.

---

### P1-04 — Track 1 is not consistently raw observed route

**P1 (Important Methodological or Edge-Case Defect)**

**Locations:** E 275–305, 502–509. R 94, 101.

Supporting implementation in `src\rx2mar\ontology.py`, lines 206–331 and 479–531.

The route called `route_raw` can already incorporate:

- Inherited POE route.
- Inherited pharmacy route.
- ICU category-derived route.
- Product text.
- Administration-type interpretation.
- Drug formulation inference.

Several of these are subsequently labeled `native_structured`.

This prevents users from separating actual bedside route documentation from reconstructed route evidence.

**Minimal fix:** Preserve the literal native route and introduce explicit evidence categories for native eMAR, linked POE, linked pharmacy, ICU category, product text, single-route ontology and clinical prior. Define strict Track 1 using a documented subset of these sources.

---

### P1-05 — Parent aggregation can destroy formulation-specific route information

**P1 (Important Methodological or Edge-Case Defect)**

**Locations:** E 275–285, 337–341, 448–450, 517–519, 692–694, 730–732.

The route resolver receives `canonical_token=r.drug`, after the formulation token has already been replaced by the parent analysis query.

I verified differences in the loaded route map for examples including:

| Formulation | Formulation prior | Parent prior |
|---|---|---|
| `acetaminophen-iv` | IV | None |
| `insulin_-_glargine` | SC | None |
| `furosemide_250/50` | IV | None |
| `ciprofloxacin_iv` | IV | None |

Consequently, a parent query can produce different route resolution from a formulation-specific query for exactly the same physical event.

**Minimal fix:** Retain `source_clean_tok` separately from `query_drug`. Resolve formulation-specific route before collapsing to parent-level exposure.

---

### P1-06 — Route filtering deletes valuable discordance evidence

**P1 (Important Methodological or Edge-Case Defect)**

**Locations:** E 299–305.

The comment states that explicit non-administration records with unresolved routes are preserved.

The actual expression is:

```python
out = out[out[col_use].isin(allowed)].copy()
```

Every unresolved record is removed, including explicit `Not Given` evidence and potentially relevant administrations.

This can turn an explicitly held prescription into an apparently unexplained order or create false route-specific discordance.

The current code also treats any invalid `route_track` value as Track 2A.

**Minimal fix:** Validate allowed route-track values. Retain a separate unresolved-evidence table and compute route-restricted exposure alongside unresolved-channel counts. Do not automatically assign an unknown-route administration to the requested route.

---

### P1-07 — `primary_route` is input-order dependent and conceals mixed treatment pathways

**P1 (Important Methodological or Edge-Case Defect)**

**Locations:** E 874–892, 908–911.

The current implementation does implement administration priority over prescription priority.

However, within each channel it uses `first`.

Therefore:

- An early unresolved administration can dominate a later verified IV administration.
- IV-to-enteral switches are reduced to one label.
- Different input ordering may produce different reported routes for externally supplied event tables.
- An Rx-only observation has no `_ad_track`, even when a prescription route exists.
- Independent `first` aggregations can select non-null metadata from different rows.

**Minimal fix:** Sort deterministically and preserve `first_admin_route`, `first_rx_route`, `observed_route_set`, `mixed_route`, `any_unresolved_route` and the selected event's evidence source. If a single summary route is necessary, define its estimand explicitly.

---

### P1-08 — Route QC measures a selected stay-level route rather than administration ascertainment

**P1 (Important Methodological or Edge-Case Defect)**

**Locations:** E 1018–1020. R 88, 94.

The current route denominator is:

```python
(rx == 1) | (ad == 1)
```

The numerator is based on one resolved primary route.

The sum of the missing-value and unresolved-category indicators is mathematically reasonable because the listed categories do not overlap missing values. I found no inherent double-counting bug there.

The actual problems concern the estimand:

- Prescription-only and administration observations are mixed.
- Multiple administrations collapse into one route.
- Track 2 rescue can hide raw ascertainment failures.
- A route-filtered extraction has already removed unresolved events before QC.

**Minimal fix:** Report raw and resolved route missingness separately for prescriptions, administration events, administration-positive stays and the exposed union. Calculate pre-filter QC and report how many potential events were discarded by route restriction.

---

### P1-09 — Exposure reconciliation conflates absence of documentation with non-treatment

**P1 (Important Methodological or Edge-Case Defect)**

**Locations:** E 841–847, 913–922. R 3–18, 64–68.

`Ordered_Not_Given` includes both explicit non-administration and absence of observed administration.

Similarly, `Given_Without_Rx` can reflect medication matching failures, documentation delay or cross-boundary prescribing.

These are different clinical processes.

**Minimal fix:** Rename the default states to observationally defensible terms such as `Order_No_Observed_Admin` and `Admin_No_Matched_Rx`. Retain explicit non-administration as a separate evidence flag. State that administration records constitute a reference phenotype with ascertainment limitations.

---

### P1-10 — Inconsistent backend validation and unsupported input assumptions

**P1 (Important Methodological or Edge-Case Defect)**

**Locations:** E 328–335, 369–372, 675–691, 713–745, 751–785.

The following inputs are insufficiently protected:

- Missing requested `exit_col` is silently ignored.
- Null or conflicting admission identifiers.
- Missing anchors and timezone incompatibilities.
- Reversed, infinite or zero-width windows.
- Missing ICU amount or status columns.
- Raw MIMIC ICU inputevents without a prejoined item label.
- Missing eMAR timestamps when `window=None`.
- Unrecognized `db_type` values falling through to MIMIC behavior.

The DataFrame ICU branch can count records without amount verification, while PostgreSQL requires positive amount.

**Minimal fix:** Introduce a shared backend schema validator and explicit input contracts. Distinguish unsupported, missing and valid fields. Require clinically essential evidence consistently across backends.

---

### P1-11 — The advertised CLI negative-window syntax is broken

**P1 (Important Methodological or Edge-Case Defect)**

**Locations:** C 9–11, 24–30, 56, 66.

I reproduced the documented command failure.

```text
--window -6,24
```

produces:

```text
argument --window: expected one argument
```

Argparse interprets the comma-containing negative argument as another option.

The CLI also does not expose exit censoring, Track 1 selection, ICU/Pyxis exclusions, clinical-prior configuration or the Confirmed sensitivity setting.

**Minimal fix:** Document `--window=-6,24`, or expose two numeric arguments. Add clinically consequential extraction options and validate them before connecting to the database.

---

### P1-12 — The README quickstart can silently omit queried drugs and defines an invalid default study example

**P1 (Important Methodological or Edge-Case Defect)**

**Locations:** R 49–77. E 849–856.

The example extracts heparin, methylprednisolone and clopidogrel with `route="iv"`.

Clopidogrel is represented by an enteral single-route ontology entry.

The reconciliation example then omits `drugs=`. The function infers drug keys exclusively from observed events.

In my actual MIMIC-IV IV-restricted run, clopidogrel disappeared entirely from the event results.

The README also uses an exposure window extending to 48 hours alongside an outcome defined over the 24–72-hour period. That permits administration ascertainment after outcome follow-up has started.

**Minimal fix:** Use an appropriate IV-specific drug example, pass the original query explicitly into `reconcile_cohort`, end exposure ascertainment at the prespecified landmark, apply an exit guard, and explain subsequent follow-up eligibility.

---

### P1-13 — The released package is dependent on the repository layout

**P1 (Important Methodological or Edge-Case Defect)**

**Locations:** E 36–38, 54–55, 146–149, 236–237. I 5–31. R 106–110.

Supporting packaging configuration in `G:\LLM study New\rx2mar\pyproject.toml`, lines 23–30.

The package locates its ontology and atlas using:

```python
Path(__file__).resolve().parents[2] / "configs"
```

The setuptools configuration discovers packages under `src`, but does not declare the external configuration directory as installed package data.

An editable source-tree installation can succeed while an ordinary wheel installation lacks the required resources.

The ontology's auxiliary single-route configuration also silently falls back if unavailable.

**Minimal fix:** Package all required configuration resources inside `rx2mar`, access them through `importlib.resources`, and add a clean built-wheel installation test with no repository root on `PYTHONPATH`.

I did not build a wheel because that would create files during this read-only audit.

---

## B. Statistical audit and formulary screening

### P1-14 — The claimed conditional differential misclassification test is statistically insufficient

**P1 (Important Methodological or Edge-Case Defect)**

**Locations:** E 1052–1079. M 596–656.

Let \(A\) represent observed reference administration and \(A^*\) represent prescription exposure.

The intended hypothesis is:

\[
A^*\perp Y\mid A,X
\]

The fitted model is:

\[
\operatorname{logit}P(Y=1\mid A,X)
=\beta_0+\beta_AA+\beta_X^\top X
\]

The code calculates outcome residuals and compares their means across prescription-defined subgroups within each administration stratum.

This is a useful exploratory residual diagnostic.

It does not constitute a general conditional independence test.

The proposed inference relies on a correctly specified conditional outcome model, adequate covariate overlap and valid inference for estimated residuals. Opposing residual associations within covariate strata can cancel when averaged. Misspecified nonlinearities can produce apparent residual differences under an otherwise valid conditional-null structure.

Furthermore, the code treats administration as the true exposure, although documentation ascertainment is itself imperfect.

**Minimal fix:** Describe the current quantities as model-dependent residual heterogeneity diagnostics. For a formal test, fit a prespecified augmented model containing Rx, Admin, their interaction and appropriate covariate structure, and conduct joint cluster-robust inference. A cross-fitted conditional-moment test is preferable when flexible nuisance estimation is required.

---

### P1-15 — Patient clustering, sparse cells and model uncertainty are inadequately handled

**P1 (Important Methodological or Edge-Case Defect)**

**Locations:** E 1041–1082. M 575–631, 1144–1156.

The mechanism header promises Welch and cluster-robust tests.

The implementation performs Welch tests only.

`subject_id` is loaded and subsequently unused in the residual inference.

The scale of repeated observations is material:

| Database and outcome | Admissions | Patients |
|---|---:|---:|
| MIMIC-IV methylprednisolone | 72,269 | 48,265 |
| MIMIC-IV insulin | 80,165 | 51,718 |
| NWICU insulin | 38,454 | 21,442 |
| NWICU magnesium | 19,874 | 13,525 |

Treating these admissions as independent can materially understate uncertainty.

Additional defects include:

- Ten observations do not ensure adequate event counts.
- Welch tests do not account for nuisance-model estimation.
- Fitted residuals are correlated.
- No confidence interval accompanies the residual-gap index.
- Multiple drug and cell comparisons are tested without a declared multiplicity strategy.

**Minimal fix:** Resample by patient and refit the complete analysis inside each bootstrap replicate. Report discordant and comparator patient counts, event counts, eligible replicates, uncertainty and multiplicity-adjusted exploratory results.

---

### P1-16 — G-computation has a sound basic contrast but inadequate model validation

**P1 (Important Methodological or Edge-Case Defect)**

**Locations:** E 983–993, 1041–1062.

The common-population standardized risk-difference calculation is algebraically coherent.

However, the public API silently drops unavailable requested covariates:

```python
cov_use = [c for c in covariates if c in g.columns]
```

I was able to request an entirely nonexistent covariate and obtain an apparently adjusted result.

Other problems include:

- `nunique() == 2` permits invalid binary coding such as `{1,2}`.
- Outcome and design conversions occur outside the exception handler.
- Categorical covariates have no supported encoding contract.
- Perfect separation can yield warnings and apparently successful results.
- No positivity, leverage, rank, convergence or finite-prediction checks.
- No standardized-risk uncertainty.
- No reporting of complete-case exclusions or effective analysis sample.

**Minimal fix:** Require explicit covariate availability and binary coding validation. Report analysis counts and exclusion reasons. Validate model convergence, support and rank. Return absolute standardized risks and patient-cluster bootstrap confidence intervals for both RDs and their paired difference.

---

### P1-17 — The existing risk atlas applies inconsistent eligibility and overstates two-hospital coverage

**P1 (Important Methodological or Edge-Case Defect)**

**Locations:** E 130–205. C 40–47. R 28–38.

I independently reconstructed the stored atlas classifications.

| Atlas property | Actual result |
|---|---:|
| Unique MIMIC formulary tokens | 708 |
| Unique ingredient parents | 541 |
| Precision-qualified MIMIC tokens | 270 |
| Descriptive MIMIC tokens | 438 |
| NWICU r1 available | 340 |
| NWICU r2 available | 333 |
| Both NWICU rates available | **333** |
| High | 379 |
| Moderate | 274 |
| Low | 50 |
| Sparse descriptive | 5 |
| Dual-hospital high-risk | 47 |
| Dual-hospital high-risk, systemic therapeutic | **41** |

The overall workflow tier exactly reproduces the following rule from the stored values:

- Ignore individual directional rates whose admission denominator is below 50.
- Take the maximum remaining rate across the two hospitals.
- Assign High at 25%, Moderate at 10%, otherwise Low.

The dual-hospital indicator instead reproduces a hospital-level eligibility rule based on exposed-union support and the maximum directional rate.

The difference matters.

For `racepinephrine`, NWICU has 42 prescription-positive and 47 administration-positive admissions. Both directional denominators are below 50, yet the drug is flagged dual-hospital high-risk.

For `lamivudine`, NWICU r1 is 20.83% based on 48 prescriptions, while the displayed overall classification is Low.

Additionally, 235 High-risk tokens lack both NWICU rates.

**Minimal fix:** Publish the exact eligibility algorithm. Return per-hospital denominators, cell counts, uncertainty, direction, support class and provenance. Describe the atlas as 708 MIMIC formulary tokens with partial NWICU matching.

---

### P1-18 — Positive agreement is appropriate, but the proposed authoritative grading is not validated

**P1 (Important Methodological or Edge-Case Defect)**

**Locations:** E 130–205, 947–955, 1003–1037. C 41–46. R 28–38.

This deserves a separate methodological decision.

#### Positive agreement itself

The Cicchetti–Feinstein positive agreement statistic is a defensible addition:

\[
P_{\mathrm{pos}}=
\frac{2n_{11}}{2n_{11}+n_{10}+n_{01}}
\]

The authors recommend separating positive and negative agreement where kappa paradoxes arise. [Cicchetti and Feinstein, 1990](https://pubmed.ncbi.nlm.nih.gov/2189948/).

For the present application:

\[
1-r_1=\frac{n_{11}}{n_{11}+n_{10}}
\]

\[
1-r_2=\frac{n_{11}}{n_{11}+n_{01}}
\]

Therefore, positive agreement is the harmonic mean of the two directional concordance proportions when both are defined.

It is equivalent to the binary Dice/F1 formulation. It usefully avoids domination by a very large \(n_{00}\).

#### Why McHugh should not be called an authoritative grading scheme for positive agreement

McHugh's table concerns **Cohen's kappa**, an agreement measure corrected for chance. Its thresholds were not validated for positive agreement, F1 or medication-exposure reconstruction.

The original table also places 0.80–0.90 in Strong and values **above** 0.90 in Almost Perfect. The proposed boundary of ≥0.90 is an additional modification. [McHugh, 2012, Table 3](https://doi.org/10.11613/BM.2012.031).

The distinction is empirically relevant. Two NWICU tokens have positive agreement exactly 0.90.

#### Why 5% and 20% cannot establish authoritative directional exposure-risk thresholds

Schulz and Grimes discuss loss to follow-up in randomized trials. Schafer and Bennett concern missing data. Bennett is commonly cited for a 10% concern threshold. These references do not establish medication-exposure misclassification safety limits. [Schulz and Grimes, 2002](https://pubmed.ncbi.nlm.nih.gov/11888606/), [review of missing-data thresholds](https://pmc.ncbi.nlm.nih.gov/articles/PMC3701793/).

The amount of outcome bias depends on clinical context, prognostic heterogeneity, exposure prevalence, timing and the error mechanism.

An r1 of 3% concentrated in critically ill patients can be more consequential than an r1 of 25% among patients with similar outcome risks.

#### Empirical consequences of the proposed positive-agreement bands

I reconstructed positive agreement directly from the available admission counts.

| Proposed band | MIMIC-IV | NWICU |
|---|---:|---:|
| <0.60 | 182 | 27 |
| 0.60–<0.80 | 178 | 35 |
| 0.80–<0.90 | 246 | 65 |
| ≥0.90 | 102 | 213 |
| Total mathematically computable | 708 | 340 |

These counts include sparse and one-sided observations. They must not be presented as precision-qualified reliability results.

Among tokens with \(P_{\mathrm{pos}}\geq0.90\):

- 46/102 MIMIC tokens have at least one directional rate ≥10%.
- 73/213 NWICU tokens have at least one directional rate ≥10%.

This supports retaining directional overlays.

#### Recommended replacement

| Component | Recommended implementation |
|---|---|
| Primary agreement | Continuous positive agreement with uncertainty |
| Complementary agreement | Negative agreement and observed agreement |
| Directional information | Separate r1 and r2 with denominators and intervals |
| Grading | Optional prespecified descriptive bands, explicitly labeled heuristic |
| Directional warnings | Optional 5%, 10% and 20% sensitivity flags |
| Sparse evidence | Independent support classification |
| Missing hospital | Unknown, never low-risk by default |
| Cross-hospital comparison | Separate hospital estimates and direction-specific reproducibility |
| Clinical risk | Establish within-study propagation separately |

Special cases require explicit handling:

- \(n_{11}=n_{10}=n_{01}=0\) gives undefined positive agreement.
- One-sided exposure yields zero positive agreement with an undefined directional rate.
- Missing hospital data must remain missing.
- Do not calculate positive agreement from rounded percentage inputs.
- Do not classify a rounded 0.89996 as ≥0.90.
- Resample patients when admissions repeat.

**Minimal fix:** Add positive agreement as a continuous metric. Retain any categorical scheme as a transparent investigator-defined operational heuristic. Remove the claim that citations validate its application to exposure reconciliation.

---

## C. Module 1 — mechanism predictors and external validation

### P1-19 — The non-circularity claim fails for several predictors

**P1 (Important Methodological or Edge-Case Defect)**

**Locations:** M 7–20, 186–241, 312–337.

There are three important sources of dependence.

#### ED Pyxis denominator

The script computes:

\[
\frac{N_{\mathrm{Pyxis}}}{N_{\mathrm{Rx}\cup\mathrm{Admin}}}
\]

Pyxis is excluded from the administration outcome, which is appropriate.

However, the denominator is directly constructed from the exposure outcome system.

Pyxis-only admissions can also fall outside that denominator.

I confirmed two particularly striking examples.

| Token | Pyxis admissions | Exposure-union admissions |
|---|---:|---:|
| `sodium_chloride_0_9` | 3,097 | 257 |
| `vecuronium_bromide` | 103 | 62 |

Both values are clipped to 100%.

#### Route-profile predictors

The upstream route table combines prescription, positive eMAR and ICU inputevent rows.

See `scripts\v2_20_full_formulary_5layer_audit.py`, lines 207–227.

Thus, the route-profile block contains information derived from the administration channels whose discordance is being modeled.

#### eMAR-based setting fallback

M 240–241 substitutes eMAR-derived care-setting shares when prescription-derived shares are unavailable.

This occurs precisely in a subgroup with structurally abnormal Rx ascertainment.

**Minimal fix:** Build a strict primary predictor model using an independently defined patient denominator, prescription-only structured features, external drug characteristics and pre-exposure care-setting variables. Present existing mixed-source predictors as explanatory sensitivity analyses.

I refitted the primary OLS design after excluding B2 and B4 as a diagnostic. Its \(R^2\) fell from 0.7652 to 0.7216 for r1 and from 0.5243 to 0.3360 for r2. This does not isolate the size of leakage, but demonstrates meaningful dependence on those blocks.

---

### P1-20 — “All 708” robustness analysis excludes important structural failures

**P1 (Important Methodological or Edge-Case Defect)**

**Locations:** M 349–385, 1095–1108, 1121–1135.

The actual model sample sizes are:

| Analysis | r1 drugs | r2 drugs |
|---|---:|---:|
| Precision-qualified primary | 270 | 270 |
| Primary log-N weighted | 270 | 270 |
| Denominator ≥50 | 636 | 609 |
| All eligible unweighted | **662** | **653** |
| All eligible square-root weighted | **662** | **653** |

The full atlas has 708 rows.

For r1, 46 have no positive prescription denominator.

For r2, 17 have no administration denominator, while another 38 are removed because care-setting features are missing.

**Every one of those 38 additional excluded r2 rows has r2 = 100%.**

This is outcome-associated exclusion of the most extreme discordance subgroup.

Furthermore, eight retained r2 rows lack pharmacy workflow metadata but have zero-filled workflow predictors.

**Minimal fix:** Publish the full denominator flow. Retain structural absence as an explicit category or separate analysis. Report excluded distributions and a missingness-aware sensitivity model. Rename the models to indicate their true eligible sample sizes.

---

### P1-21 — Workflow predictors mix units, missingness and unequal opportunities for observation

**P1 (Important Methodological or Edge-Case Defect)**

**Locations:** M 109–184, 205–246, 355–385.

The workflow features are primarily prescription-row-weighted, whereas r1 and r2 use admission-level binary exposure.

A patient with many adjusted prescription rows contributes more heavily to features than a patient with a single prescription.

The denominators for different pharmacy characteristics all use the union of any available frequency, dispensation or procedure information. A row with dispensation but missing frequency can be counted as non-PRN.

Additional issues:

- `has_ph_meta` omits sliding-scale availability.
- The eMAR care-setting fallback sums separate raw-label distinct counts after canonicalization, allowing an admission with multiple aliases to count more than once.
- Missing feature values are converted to zero.
- Log-N and square-root-N weights are described as precision weights without establishing the relevant sampling variance.

The actual pharmacy database check found no sliding-scale-positive rows with all three other metadata fields empty, so this particular denominator defect was not observed in the current local data.

**Minimal fix:** Establish a common admission-drug feature unit or explicitly justify row-weighted features. Use variable-specific observed denominators. Retain missingness flags in the design. Call log-N and square-root-N weights descriptive support-weighting sensitivities.

---

### P1-22 — The fractional-logit AMEs are mischaracterized

**P1 (Important Methodological or Edge-Case Defect)**

**Locations:** M 391–430.

For continuous predictors, the implementation computes:

\[
10\beta_j\overline{\mu_i(1-\mu_i)}
\]

This is a scaled average derivative.

It is not the exact finite-difference effect claimed in the comment.

The exact 10-percentage-point shift is:

\[
100\frac{\sum_iw_i[
g(\eta_i+0.1\beta_j)-g(\eta_i)
]}{\sum_iw_i}
\]

where \(g\) is the logistic inverse link.

The derivative approximation can be inaccurate for large coefficients and is not intrinsically bounded to ±100 pp.

Domain indicators have a separate counterfactual problem. Switching one dummy to one while retaining other domain dummies can create impossible multiple-domain assignments.

Route proportions are also compositional. Increasing IV by 10 percentage points requires specifying which route decreases. The omitted route category includes unresolved proportions in addition to enteral exposure.

**Minimal fix:** Either label the continuous estimates as scaled AME derivatives or compute feasible finite differences. Reset all mutually exclusive domain indicators when constructing counterfactuals. Define a reference-route substitution. Report uncertainty for AMEs themselves.

---

### P1-23 — Shapley arithmetic is correct, but mechanistic attribution and statistical inference are overstated

**P1 (Important Methodological or Edge-Case Defect)**

**Locations:** M 265–309, 312–346, 385–454.

I independently reproduced the Shapley calculations.

The subset-weight implementation is mathematically equivalent to averaging over all 120 permutations. Its additivity error was approximately \(10^{-16}\) or zero.

The primary estimates are:

| Block | r1 Shapley \(R^2\) | r2 Shapley \(R^2\) |
|---|---:|---:|
| Order conditionality | 0.5024 | 0.1050 |
| Care setting | 0.0403 | 0.1149 |
| Supply | 0.0235 | 0.0766 |
| Route | 0.0604 | 0.1059 |
| Domain and ATC | 0.1386 | 0.1219 |
| **Total** | **0.7652** | **0.5243** |

The problem is interpretation.

These are allocations of in-sample explained variance among specified blocks. They do not establish causal mechanism.

The 270 primary tokens represent only 240 unique ingredient parents. Related formulations can share patients, workflow and coding artifacts. Independent drug-level inference is therefore questionable.

The 708-token atlas contains 541 ingredient parents.

The broader unweighted full-model \(R^2\) is 0.5312 for r1 and 0.3148 for r2, materially lower than the primary results.

**Minimal fix:** Report the decomposition as descriptive. Add ingredient-family-grouped validation and bootstrap intervals, ideally incorporating patient-level uncertainty in the underlying rates. Recompute adjusted \(R^2\) according to effective design rank and avoid causal language.

---

### P1-24 — External validation demonstrates partial ranking transfer and poor absolute calibration

**P1 (Important Methodological or Edge-Case Defect)**

**Locations:** M 458–505, 1138–1141.

The script correctly avoids refitting its primary model on NWICU.

However, the predictors used for NWICU evaluation remain MIMIC-derived workflow attributes.

The analysis therefore evaluates whether MIMIC workflow profiles can predict NWICU drug-level discordance. It does not establish that locally measured NWICU workflow mechanisms reproduce the MIMIC model.

### Actual external performance

| Outcome | NWICU support | Drugs | Spearman ρ | Pearson \(r^2\) | Raw predictive \(R^2\) |
|---|---|---:|---:|---:|---:|
| r1 | ≥50 | 264 | 0.5046 | 0.3130 | **0.0351** |
| r1 | ≥385 | 139 | 0.5124 | 0.2503 | **−0.0761** |
| r2 | ≥50 | 257 | 0.5119 | 0.1460 | **−0.9782** |
| r2 | ≥385 | 130 | 0.5345 | 0.3044 | **−1.4634** |

For the largest-supported NWICU r2 subgroup, the model's squared prediction error is approximately 2.46 times the error from predicting the NWICU sample mean.

The model does retain useful ranking information.

For r1, however, the direct correlation of observed MIMIC and NWICU rates is approximately 0.676–0.679, higher than the mechanistic model's rank correlation of approximately 0.505–0.512.

Matched samples also contain formulation rows outside the primary MIMIC training set. For example, only 155 of the 264 NWICU r1 ≥50 rows are members of the MIMIC N270 training set.

**Minimal fix:** Report the result as cross-hospital rank transport with limited absolute calibration. Add calibration intercept, calibration slope, MAE, prediction intervals and empirical-rate baselines on exactly matched samples. Report ingredient-parent overlap and support. Independently extract NWICU workflow predictors before claiming replication of workflow mechanisms.

---

# 5. Additional mechanism-proof assessment

The following findings extend the P0/P1 issues already classified above. They are listed separately here without adding duplicate entries to the severity counts.

## 5.1 Module 2 — Pillar 3B residual heterogeneity

### Cohort reconstruction

**Related severity: P1 (Important Methodological or Edge-Case Defect), P1-14 through P1-16.**

**Locations:** M 530–594.

I verified the 11 database–drug analyses against `outputs\tables_v2\table_p3b_clockB_primary_distortion.csv`.

All 11 reconstructed eligible admission counts match the primary stored table.

This is a substantive strength.

The warehouse already applies an exit-at-or-after-24-hour eligibility condition, so Module 2's omission of another explicit landmark exit filter did not generate a current sample-count discrepancy.

However, the script retrieves adjusted results using:

```python
.iloc[0]
```

after matching only database and drug key.

It does not verify specification uniqueness, outcome definition, covariates, patient set or warehouse version.

**Minimal fix:** Require exactly one matching primary specification, verify admission and patient counts, and compare a frozen eligibility fingerprint before combining reconstructed crude estimates with stored adjusted estimates.

### Actual Pillar 3B results

Values below are in percentage points.

| Drug | Database | Eligible admissions | Crude ΔRD | Adjusted ΔRD | 95% CI for adjusted ΔRD | Reported CAF |
|---|---|---:|---:|---:|---:|---:|
| IV magnesium | MIMIC | 55,706 | −1.979 | −0.080 | [−0.759, 0.663] | 96.0% |
| IV magnesium | NWICU | 19,874 | −0.060 | −0.015 | [−0.304, 0.246] | NA |
| IV methylprednisolone | MIMIC | 72,269 | −3.991 | −4.446 | [−5.942, −3.071] | −11.4% |
| IV methylprednisolone | NWICU | 31,527 | −2.027 | −2.010 | [−3.004, −1.054] | 0.8% |
| Warfarin | MIMIC | 72,009 | 0.094 | 0.224 | [−0.013, 0.462] | NA |
| Therapeutic IV heparin | MIMIC | 50,988 | −0.829 | −0.819 | [−1.159, −0.493] | 1.2% |
| Therapeutic IV heparin | NWICU | 13,050 | −0.026 | −0.008 | [−0.323, 0.298] | NA |
| Insulin | MIMIC | 80,165 | 0.216 | 0.384 | [0.077, 0.718] | NA |
| Insulin | NWICU | 38,454 | 0.485 | 0.246 | [−0.017, 0.475] | 49.2% |
| KCl replacement | MIMIC | 68,519 | −0.656 | 0.011 | [−0.298, 0.315] | 98.3% |
| KCl replacement | NWICU | 35,652 | 0.161 | 0.270 | [0.103, 0.466] | NA |

The strongest cross-database result is methylprednisolone. Its adjusted exposure-definition drift is substantial and directionally consistent in both hospitals.

The remaining examples demonstrate considerable heterogeneity.

### Additional clinical threats

**Locations:** M 537–565, 596–616.

The insulin label states that hyperkalemia rescue is excluded, but the NWICU eligibility lambda does not impose the corresponding MIMIC exclusion.

Several baseline measurements extend through +6 hours, while exposure ascertainment starts at −6 hours. Some baseline measurements can therefore occur after treatment initiation.

`icu_before_24h` can similarly represent post-treatment escalation.

Outcome ascertainment is also differentially distributed.

The saved MIMIC insulin analysis reports follow-up testing in:

| Exposure cell | Follow-up testing |
|---|---:|
| Rx1 Admin1 | 94.51% |
| Rx1 Admin0 | 93.24% |
| Rx0 Admin1 | **44.05%** |
| Rx0 Admin0 | 82.96% |

Residual outcome heterogeneity can reflect differences in biochemical surveillance as well as exposure misclassification.

**Minimal fix:** Explicitly distinguish landmark adjustment from pretreatment adjustment. Harmonize exclusion labels across hospitals. Present the four-cell testing and competing-event distributions alongside residual analyses, with a prespecified ascertainment sensitivity.

---

## 5.2 Confounder Absorption Fraction

**Related severity: P1 (Important Methodological or Edge-Case Defect), P1-14 through P1-16.**

**Locations:** E 1069. M 594, 676, 768, 789, 832.

The reported quantity is:

\[
\mathrm{CAF}=1-
\frac{|\Delta_{\mathrm{adjusted}}|}
{|\Delta_{\mathrm{crude}}|}
\]

It is a mathematically valid descriptive relative change in drift magnitude when the denominator is nonzero.

The name “Confounder Absorption Fraction” asserts an unidentified mechanism.

Adjustment can change a contrast through:

- Confounding control.
- Selection.
- Effect modification.
- Changing overlap-weight populations.
- Functional-form assumptions.
- Adjustment for post-exposure variables.
- Sampling variation.

The formula cannot separate these mechanisms.

### Edge cases

| Crude Δ | Adjusted Δ | CAF | Scientific issue |
|---:|---:|---:|---|
| 2.0 | 0.5 | 75% | Magnitude attenuation |
| 2.0 | −0.5 | 75% | Direction reversal hidden |
| 2.0 | −2.0 | 0% | Complete sign reversal hidden |
| 0.1 | 1.0 | −900% | Unstable small denominator |
| 0 | 0 | Undefined | No identifiable fraction |
| 0 | 1.0 | Undefined | Adjustment-induced drift |

The actual MIMIC KCl example changes from −0.656 to +0.011 pp while reporting 98.3% absorption.

The code applies multiple incompatible guards:

- E 1069 and M 594 use a 0.25-pp lower bound.
- M 832 uses a 0.20-pp lower bound.
- M 768 and 789 divide without equivalent protection.

These are custom cutoffs.

**Minimal fix:** Make signed crude drift, signed adjusted drift and absolute change the primary quantities. Report a descriptive relative magnitude change only when interpretable, with explicit sign reversal, amplification and unstable-denominator fields. Estimate uncertainty through paired patient bootstrap. Avoid causal attribution through the variable name.

---

## 5.3 Conditional differential misclassification index

**Related severity: P1 (Important Methodological or Edge-Case Defect), P1-14 and P1-15.**

**Locations:** M 635–656, 681–682, 1151–1156.

The proposed index is:

\[
I=r_1|g_{10,00}|+r_2|g_{01,11}|
\]

This is a heuristic weighted residual severity score.

It has four substantial weaknesses.

1. It uses the same outcome observations that generate the adjusted drift being explained.
2. It discards direction, preventing cancellation between opposing error mechanisms.
3. Its weights combine different conditional denominators.
4. Unestimable gaps are silently replaced with zero.

The last problem occurs in real data:

| Analysis | False-negative cell | Behavior |
|---|---:|---|
| NWICU magnesium | 5 | Missing residual gap contributes zero |
| NWICU heparin | 1 | Missing residual gap contributes zero |

That systematically understates the proposed index when evidence is sparse.

The variable named `fwl_resid_linear_check_pp` also does not implement a general Frisch–Waugh–Lovell decomposition. Only the outcome is residualized, using logistic regression. The exposures are not residualized, and the standardized logistic risk difference is not an OLS coefficient.

### Independent correlation reconstruction

| Comparison | Estimate | Nominal p-value |
|---|---:|---:|
| Raw reclassification vs absolute adjusted drift, Spearman | 0.018 | 0.958 |
| Conditional index vs absolute adjusted drift, Spearman | 0.445 | 0.170 |
| Conditional index vs absolute adjusted drift, Pearson | 0.938 | 0.0000198 |
| Pearson after removing MIMIC methylprednisolone | 0.705 | 0.0229 |
| Pearson after removing both methylprednisolone observations | **0.268** | **0.485** |

There are only 11 observations, covering six drugs and two databases. They share source populations and are not independent.

The marked Pearson–Spearman discrepancy and the leave-one-drug-out result are strong warnings against claiming a general mechanistic law.

M 1155 also appends the literal text `[NULL!]` regardless of the calculated result.

**Minimal fix:** Treat the index as exploratory and report all leave-one-drug-out analyses. Preserve missing component status. Use independent patient partitions for estimating the predictor and downstream contrast where feasible. Remove the FWL and non-tautological claims unless formally established.

---

## 5.4 Pillar 5 propagation table accuracy

**Related severity: P0 (Blocking Bug / Incorrect Output), P0-16, and P1 (Important Methodological or Edge-Case Defect), P1-14.**

**Locations:** M 687–875.

### Study-by-study forensic reconciliation

| Study | Reconstructed result | Audit judgment |
|---|---|---|
| R7 | MAP@3 shift −0.2276 [−0.2561, −0.1993] | Numerical contrast correct. Exposure-churn narrative incorrect or unsupported. |
| R9 | Median DE24 shift −3.8125 [−5.5292, −1.2446] mL/mg | Numerical contrast correct. Mechanism description combines distinct omissions. |
| R2 | Worklist shift −3.93 [−4.90, −3.10] pp | Correct fixed-queue joint-readiness contrast. PPV wording needs qualification. |
| R4 | Crude −2.47, adjusted −1.38 [−3.23, 0.51] pp | Numerical values correct. Absorption mechanism overstated. |
| NR3-2 MIMIC C–D | Crude −2.477, adjusted −0.231 [−1.732, 1.250] pp | Numerical values correct. Net expansion mislabeled as individual Rx-only additions. |
| NR3-2 MIMIC C–A | Crude −0.201, adjusted +0.248 [−1.211, 1.719] pp | Sign reversal. Era-removal claim is not supported by subtraction alone. |
| R5 | Crude −0.4931, adjusted −0.123 [−0.7237, 0.4803] pp | RD calculations correct. Primary label refers to Cox log-HR. |
| R6 | Crude +0.0481, adjusted −0.9985 [−13.8286, 9.7516] pp | Calculations correct. Primary label refers to Cox log-HR. |
| R10 | Crude −0.7123 pp, adjusted −0.0244 log-HR | Incomparable scales in the same propagation fields. |

### R7 — Hardcoded 13.3% sequence alteration is inconsistent with available evidence

**Locations:** M 705–719.

The source script defines sequence-change status as having a second antipsychotic at `scripts\v2_32_replicate_R7_scz_dualdb.py`, lines 819–821 and 847–849.

The available source table reports:

- 1,089 visits.
- 101 A-author sequence-positive visits.
- 186 C sequence-positive visits.
- 44.6% of A's 101 positives are absent under C, equivalent to 45 visits.

Therefore:

\[
N_{11}=101-45=56
\]

\[
N_{01}=186-56=130
\]

\[
\text{Binary sequence-status churn}
=\frac{45+130}{1089}=16.07\%
\]

The net prevalence difference is:

\[
\frac{186-101}{1089}=7.8053\text{ pp}
\]

The 7.81-pp value is correct. The stated 13.3% is not the corresponding binary churn.

**Minimal fix:** Derive both values programmatically from explicitly named source counts. If 13.3% refers to another sequence estimand, provide that estimand and its source.

### R2 — Target-coupled operational quantity

**Locations:** M 736–749.

The observed values are:

- 2,211 top-decile ranked days.
- Apparent readiness 44.91%.
- Joint readiness and C36 eligibility 40.98%.
- C36-ineligible share 8.64%.

The shift of −3.93 pp is correct.

However, the numerator now requires two conditions. This is fixed-queue joint yield. It is not necessarily the PPV among a newly reconstructed and reranked C-eligible queue.

**Minimal fix:** Label the quantity `fixed_queue_joint_yield_shift_pp` and separately report any reranked queue analysis.

### Structural pathways are assigned zero absorption by construction

**Locations:** M 705–749.

For R7, R9 and R2, the script copies the structural contrast into both crude and adjusted fields and assigns CAF equal to zero.

No adjusted counterpart has been estimated.

**Minimal fix:** Set adjustment-related fields to `NA` and assign `adjustment_applicability="structural_endpoint"`.

### NR3-2 — Net sample growth is not the number of newly included people

**Locations:** M 772–808.

The source data have:

- C group, 7,359.
- D group, 8,667.
- Union, 9,192.
- Common group, 6,834.

Therefore:

\[
N_{\mathrm{D-only}}=8667-6834=1833
\]

\[
N_{\mathrm{C-only}}=7359-6834=525
\]

The difference of 1,308 is net sample growth.

Describing all 1,308 as additional Rx-only stays is incorrect.

The common-population sensitivity is also scientifically essential:

| Population | C–D adjusted RD | 95% CI |
|---|---:|---:|
| Union | −0.231 pp | [−1.732, 1.250] |
| Common | +0.459 pp | [−0.448, 1.514] |

The direction changes.

The C–A calculation similarly cannot establish that every net decrease reflects exclusion of pre-2017 admissions. The source warehouse and arm definitions involve multiple changes.

**Minimal fix:** Report common, union, A-only and C-only counts. Separate exposure reconstruction, calendar-era restriction and cohort-composition contrasts.

### R5 and R6 — RD and log-HR are mixed in the same labeled rows

**Locations:** M 815–855.

The source log-HR rows are retrieved but unused for the reported adjusted drift.

The exported numeric fields instead contain adjusted RD differences.

**Minimal fix:** Generate separate rows for each estimand, with consistent crude value, adjusted value, unit, interval, population and estimator. Distinguish unavailable crude log-HR from a crude RD.

### R10 — Conflicting interpretation across modules

**Locations:** M 858–872, 1037–1051.

Module 2 labels R10 indeterminate.

Module 3 labels its strict common BaseECG contrast as FDA-equivalent.

The two selected populations have materially different uncertainty:

| Population | Δlog-HR | 95% CI | Ratio factor |
|---|---:|---:|---:|
| Strict common BaseECG | −0.0244 | [−0.2149, 0.1471] | 1.2397 |
| Union all BaseECG | −0.0130 | [−0.3055, 0.2884] | Approximately 1.36 |
| Union Base+Fu ECG | 0.1487 | [−0.1150, 0.4113] | 1.5088 |

The unreported middle contrast is important for distinguishing population effects from follow-up ascertainment.

**Minimal fix:** Use a prespecified population hierarchy and present all three populations. Avoid a single study-wide verdict that conceals materially different analyses.

### NWICU NR3-2 propagation is loaded but omitted

**Locations:** M 527, 696–697, 875.

The Module 2 documentation says that NWICU NR3-2 is included.

Both relevant files are loaded, but neither is used to construct propagation rows.

The existing source data support:

| NWICU endpoint | Adjusted C–A RD | 95% CI |
|---|---:|---:|
| ICU antipsychotic | +0.029 pp | [−0.233, 0.297] |
| Hospital antipsychotic | +0.175 pp | [−0.186, 0.545] |

**Minimal fix:** Include the declared external comparison rows with appropriate proxy-outcome qualification or remove the claim.

---

# 6. Module 3 — exact equivalence boundaries and authoritative benchmarks

**Related severity: P0 (Blocking Bug / Incorrect Output), P0-16.**

## 6.1 The mathematical boundary is useful

**Locations:** M 882–908, 930–938.

Given a reported interval \([L,U]\), the smallest symmetric half-width enclosing it is:

\[
M_{\mathrm{eq}}=\max(|L|,|U|)
\]

For a log-ratio contrast, the corresponding multiplicative factor is:

\[
F_{\mathrm{eq}}=\exp(M_{\mathrm{eq}})
\]

This computation is correct.

I independently regenerated all 16 current output rows. The stored numerical bounds match the script.

However, \(M_{\mathrm{eq}}\) is a **data-implied interval-containment bound**. It does not determine a clinically meaningful margin.

For strict containment, it is technically the infimum of acceptable symmetric margins. Equality at the endpoint requires prespecified treatment of the boundary.

The source intervals are also partly rounded before being read, making “exact” conditional on their recorded precision.

## 6.2 A 95% containment analysis is not the conventional 5% TOST procedure

**Locations:** M 32–39, 901–938.

Conventional two one-sided tests with each one-sided test at \(\alpha=0.05\) correspond to containment of a two-sided 90% confidence interval.

The current script uses supplied 95% intervals.

Using 95% intervals is a conservative descriptive approach, but it should not be labeled as the conventional 5% TOST result. [Understanding equivalence testing](https://pmc.ncbi.nlm.nih.gov/articles/PMC3019319/).

**Minimal fix:** Either describe the reported number as a 95% CI-implied bound, or derive appropriate paired 90% intervals from the underlying bootstrap distributions and conduct prespecified equivalence tests.

Do not estimate the clinical margin from the same data used to declare equivalence.

## 6.3 FDA 0.80–1.25 is a sensitivity benchmark, not an EHR research equivalence standard

**Locations:** M 35–38, 901–927.

FDA/ICH M13A addresses pharmacokinetic bioequivalence, with criteria applied to relevant geometric mean ratios in specified bioequivalence settings. [FDA M13A guidance](https://www.fda.gov/regulatory-information/search-fda-guidance-documents/m13a-bioequivalence-immediate-release-solid-oral-dosage-forms).

It does not establish that a 25% multiplicative discrepancy between observational hazard-ratio estimates is clinically negligible.

A 20–25% difference may be consequential for one treatment decision and irrelevant for another.

**Minimal fix:** Rename the relevant output to `within_exploratory_factor_1_25`. Explain the benchmark's origin and lack of validation for this specific estimand. Remove `Confirmed_FDA_Equivalence`.

## 6.4 RCT-DUPLICATE is being overextended

**Locations:** M 909–914, 950, 981, 995–1004, 1011–1074.

Wang et al. evaluated agreement between randomized trials and their nonrandomized database emulations using prespecified agreement metrics. [RCT-DUPLICATE, JAMA 2023](https://jamanetwork.com/journals/jama/fullarticle/2804067).

The present comparisons frequently involve two observational analyses using overlapping or identical patients.

These are paired exposure-definition comparisons.

The current code:

- Treats two nonsignificant results as agreeing without requiring matching estimate directions.
- Uses regenerated author-like arms as reference estimates.
- Hardcodes selected agreement results.
- Treats agreement as supportive of equivalence.
- Does not distinguish genuine trial-reference comparisons from internal pipeline comparisons.

For R6, both arm-specific intervals are very wide and uncertain. The code nevertheless returns both agreement indicators as true, while the paired difference interval permits a ratio factor of 2.389.

That is exactly why statistical-significance agreement cannot substitute for equivalence.

**Minimal fix:** Use explicitly adapted descriptive agreement metrics, calculate them only from available arm evidence, and report a separate `both_inconclusive` field. Preserve paired confidence intervals for the difference as the principal evidence.

## 6.5 Corrected interpretation of the 16 current comparisons

The following interpretation uses the existing 95% paired intervals and treats ratio thresholds as exploratory containment benchmarks.

| Comparison | Estimate | 95% CI | \(M_{\mathrm{eq}}\) | Appropriate interpretation |
|---|---:|---:|---:|---|
| R7 MAP@3 | −0.2276 | [−0.2561, −0.1993] | 0.2561 | Detectable drift |
| R9 DE24 | −3.8125 | [−5.5292, −1.2446] | 5.5292 | Detectable drift |
| R2 worklist | −3.9300 | [−4.9000, −3.1000] | 4.9000 | Detectable drift |
| R2 AUROC | −0.0012 | [−0.0037, 0.0010] | 0.0037 | Narrow interval, clinical margin unspecified |
| R4 crude B–A | −2.4700 | [−4.0300, −0.9100] | 4.0300 | Detectable drift |
| R4 AIPW B–A | −1.3800 | [−3.2300, 0.5100] | 3.2300 | Uncertain remaining drift |
| R4 AIPW C–A | −0.7200 | [−1.4900, 0.0900] | 1.4900 | Uncertain remaining drift |
| R5 log-HR | −0.0263 | [−0.0907, 0.0341] | 0.0907 | Within exploratory ±10% |
| R6 log-HR | 0.0268 | [−0.5619, 0.8707] | 0.8707 | Wide uncertainty |
| R10 common | −0.0244 | [−0.2149, 0.1471] | 0.2149 | Within factor 1.25 only |
| R10 Base+Fu | 0.1487 | [−0.1150, 0.4113] | 0.4113 | Wide uncertainty |
| NR3-2 M4 C–A | 0.0228 | [−0.0492, 0.0970] | 0.0970 | Slightly exceeds upper ±10% bound |
| NR3-2 M4 strict–C | 0.0084 | [0.0012, 0.0156] | 0.0156 | **Detectable drift and within ±10%** |
| NR3-2 M4 C–D | −0.0163 | [−0.0894, 0.0577] | 0.0894 | Within exploratory ±10% |
| NR3-2 NW ICU | 0.0057 | [−0.0429, 0.0546] | 0.0546 | Within exploratory ±10% |
| NR3-2 NW hospital | 0.0227 | [−0.0278, 0.0749] | 0.0749 | Within exploratory ±10% |

The script should also retain interval precision, the number of requested and successful bootstrap replicates, and source-table keys.

For example, the R5 primary log-HR comparison uses 998 successful bootstrap replicates from 1,000 requested.

## 6.6 “Zero custom cutoffs” is factually unsustainable

**Locations:** M 359–365, 470, 594, 619, 628, 832, 901–903, 1135.

The analysis incorporates the following investigator-selected decisions:

- 385-patient primary qualification.
- 50-admission sensitivity qualification.
- Minimum 15-drug external evaluation.
- Log-N weighting.
- Square-root-N weighting.
- 0.25-pp CAF guard.
- 0.20-pp alternative CAF guard.
- Ten-observation residual-cell threshold.
- ±10% exploratory ratio benchmark.
- Selective display at \(p<0.05\).

Some choices are reasonable. None becomes inherently non-arbitrary because it is expressed numerically or motivated by an unrelated literature threshold.

**Minimal fix:** Replace “zero custom cutoffs” with a transparent prespecified analysis specification. Distinguish mathematical definitions, conventional statistical procedures, operational stability rules and exploratory sensitivity margins.

---

# 7. P2 findings — minor polish

| ID | Severity | Location | Root cause and minimal fix |
|---|---|---|---|
| P2-01 | P2 (Minor Polish) | E 4–14, 841–847. R 16–18, 64–68 | The default output is described as three-state while it has three exposed states plus Unexposed. Describe it as a four-category reconciliation or three exposed categories plus reference. |
| P2-02 | P2 (Minor Polish) | E 151–176 | Substring fallback is applied to the entire query only when no exact hit exists. I reproduced `furo` matching alone but disappearing from `furo,heparin`. Resolve each token separately and report unmatched queries. |
| P2-03 | P2 (Minor Polish) | E 185–205. C 43–46 | Screening recommendations refer to `rx2mar.extract_events()`, which is an engine instance method. The CLI also cannot request the sparse risk category and accepts negative `--top` values. Correct these API and argument details. |
| P2-04 | P2 (Minor Polish) | T 29–42 | The comment describes clopidogrel as Low risk, while the actual atlas labels it Moderate, with r1 9.37% and r2 13.95%. Correct the comment and test the actual intended rule. |
| P2-05 | P2 (Minor Polish) | M 43–64, 368–369, 432–435, 475, 689–698, 775, 812, 815, 837, 889 | Unused imports, source tables, fitted OLS predictions and retrieved contrasts create misleading impressions of completed analyses. Remove them or expose the corresponding results. |
| P2-06 | P2 (Minor Polish) | M 2–39, 349–360, 1121–1171 | The header says four cohorts, implementation runs five per outcome, and several messages use unsupported terms including “certified”, “exact”, “non-tautological” and “completed cleanly”. Align descriptions with actual implementation and diagnostic status. |
| P2-07 | P2 (Minor Polish) | I 1–31. R 99–110 | No independently incorrect import or version was identified. Improve package discoverability with an explicit public export contract, supported backend capability matrix, platform-independent installation instructions and a concise reproducibility statement. |

---

# 8. Test-suite audit

**Related severity: P1 (Important Methodological or Edge-Case Defect), particularly P1-10 through P1-13.**

**File:** `G:\LLM study New\rx2mar\tests\test_engine_api.py`

The existing tests provide useful smoke coverage. They are insufficient for claims of production-grade exposure reconciliation.

## 8.1 Assessment of every existing test

| Lines | Test | Assessment |
|---|---|---|
| 29–42 | Offline risk lookup | Passes, but checks selected examples and counts instead of reconstructing the classification rule. |
| 45–100 | In-memory workflow | Passes. Does not verify exact five-state codes, duplicate handling, active-before-window timing or correctly shifted calendar years. |
| 103–128 | NWICU Confirmed handling | Passes. Uses an artificial route column and tests only the primary mode. |
| 131–135 | CLI screen | Basic smoke coverage. Does not exercise the broken reconciliation window syntax. |
| 138–165 | Live MIMIC pipeline | Checks broadly plausible outputs. Does not establish route, provenance, dose or residual-model correctness. |
| 168–177 | Live NWICU pipeline | Can pass despite entire medication families being lost or route inheritance failing. |

The live MIMIC test checks only that some events were extracted and some QC columns exist.

It would pass even if the exposure mechanism had systematically misclassified the underlying channels.

## 8.2 Minimum necessary regression tests before release

| Required test | Expected invariant |
|---|---|
| Duplicate admission, distinct ICU anchors | Separate observations or explicit rejection |
| Overlapping parent and salt queries | Query-order invariance |
| Truncated and misspelled raw labels | Prefilter preserves all known aliases |
| NWICU norepinephrine bitartrate | Recognized therapeutic ingredient |
| Actual NWICU schema without eMAR route | Validated prescription linkage |
| NWICU future linked prescription | No silent future-route inheritance |
| NWICU Applied, Confirmed and Not Given | Correct independent channel classification |
| State 3 and state 52 | Reachable with valid upstream evidence |
| Pyxis-only DataFrame | State 51 |
| All events following exit | Stable empty output |
| Exit before window | No exposure |
| Active order before window | Distinct carried-in and initiation timing |
| ICU and eMAR same administration | Distinct evidence and reconciled episodes |
| Multiple eMAR detail components | Internally coherent dose and unit |
| Mixed IV and enteral administration | Mixed-route flag and deterministic summary |
| Native shifted MIMIC anchor year | Correct calendar-era classification |
| Missing calendar era | Unknown coverage |
| All-negative or all-positive exposure | Undefined kappa |
| No discordance | Residual test not applicable |
| Sparse comparator cell | Explicit insufficient-data status |
| Separation and nonconvergence | No reassuring result |
| Missing requested covariates | Explicit error |
| Clinical threshold boundary equality | Prespecified classification |
| Significant but equivalent comparison | Both indicators true |
| ICU-only r2 accounting | Component count never exceeds \(N_{01}\) |
| Clean wheel installation | Configuration resources available |

A further release gate should require correspondence between the frozen warehouse definitions and the public API on independently sampled admissions.

I verified that the MIMIC-IV IV-only sample matched the existing warehouse for two specific medication phenotypes:

| Drug | API Rx | Warehouse Rx | API Admin | Warehouse Admin |
|---|---:|---:|---:|---:|
| IV methylprednisolone | 31 | 31 | 43 | 43 |
| Therapeutic IV heparin | 161 | 161 | 164 | 164 |

There were zero binary-flag mismatches for these two phenotypes in the 1,000-admission sample.

This is encouraging evidence for the underlying extraction logic. It does not validate the remaining drugs, timing, dose or provenance outputs.

---

# 9. Reproducibility and reviewer-facing risks

## 9.1 Cached workflow features are not protected against analysis drift

**Related severity: P1 (Important Methodological or Edge-Case Defect), P1-19 through P1-24.**

**Locations:** M 1079–1117.

`--reuse-wf` reads the saved workflow table without verifying:

- Atlas version.
- Warehouse version.
- Ontology contents.
- Database release.
- Cohort fingerprint.
- Extraction query version.
- Drug mapping revision.

The script subsequently overwrites its output tables without a provenance manifest.

This creates a realistic possibility of combining newly updated labels with obsolete workflow rates.

**Minimal fix:** Save and verify input hashes, software versions and source-data release identifiers. Distinguish extraction date from model-fitting date and fail on incompatible cached inputs.

## 9.2 Warning suppression conceals important analysis failures

**Related severity: P1 (Important Methodological or Edge-Case Defect), P1-15 and P1-16.**

**Locations:** M 58, 396–437, 1171. E 1081–1082.

The script globally suppresses `UserWarning`. The GLM block can fail and continue, yet the program still prints that the suite completed cleanly.

The public audit function silently suppresses arbitrary exceptions.

**Minimal fix:** Suppress only specifically identified non-substantive connector warnings. Record model failures, convergence diagnostics, warnings and completeness status in every output table. Require all prespecified primary outputs before reporting success.

## 9.3 The “primary workflow driver” is not a validated mechanism assignment

**Related severity: P1 (Important Methodological or Edge-Case Defect), P1-17 and P1-23.**

**Locations:** E 185–200. R 28–38.

The stored atlas includes descriptive labels such as ED Pyxis, ICU pump and PRN/sliding share.

These labels are useful for triage.

They do not establish why individual patients were discordant or why a downstream estimator changed.

For example, fentanyl has:

| Hospital | r1 | r2 |
|---|---:|---:|
| MIMIC-IV | 17.02% | 98.47% |
| NWICU | 81.84% | 2.47% |

Both hospitals can qualify as high-risk through opposite directional discrepancies.

Overstating such a result as replication of the same workflow mechanism would be a serious reviewer vulnerability.

**Minimal fix:** Rename the field `observed_workflow_features` and separate directional replication from any-direction high discordance.

---

# 10. What survives the hostile audit

The audit does identify several genuinely defensible contributions.

| Claim | Judgment |
|---|---|
| Prescription and administration exposure can differ substantially | **Supported** |
| Directional discordance varies strongly across formulary tokens | **Supported** |
| The PostgreSQL extraction references valid local MIMIC-IV columns | **Supported** |
| Applied-only NWICU primary filtering is implemented | **Supported**, subject to the study's event interpretation |
| The primary MIMIC-IV IV heparin and methylprednisolone flags can reproduce warehouse flags | **Supported in the tested sample** |
| Shapley decomposition satisfies exact additivity | **Supported** |
| The existing 11 Pillar 3B eligible sample counts reproduce | **Supported** |
| Exposure-definition sensitivity varies across downstream analyses | **Supported** |
| Cross-hospital rank association exists | **Supported descriptively** |
| Methylprednisolone demonstrates material adjusted drift in both hospitals | **Supported** |
| The continuous interval-containment bound is mathematically computable | **Supported** |
| A universal five-state public reconciliation engine is available | **Unsupported** |
| A fully deduplicated administration timeline is available | **Unsupported** |
| All 708 drug rows have dual-hospital validation | **Unsupported** |
| A fully non-circular workflow mechanism has been demonstrated | **Unsupported** |
| Absolute NWICU prediction is well calibrated | **Contradicted by results** |
| Conditional differential misclassification is formally established | **Unsupported** |
| Covariates causally absorb a known fraction of misclassification bias | **Unsupported** |
| FDA equivalence has been established for epidemiological estimates | **Unsupported** |
| All statistical cutoffs are authoritative and non-arbitrary | **Incorrect** |

---

# 11. Recommended manuscript positioning for *npj Digital Medicine*

## Claims I would remove immediately

- “Verified exact first-dose administration.”
- “Deduplicated channels.”
- “Certified five-state provenance across both databases.”
- “708 dual-hospital drugs.”
- “Non-circular mechanistic proof.”
- “Exact test of conditional differential misclassification.”
- “Zero statistical covariate buffer.”
- “Guaranteed narrow equivalence.”
- “Confirmed FDA equivalence.”
- “Zero arbitrary custom cutoffs.”
- “Authoritative workflow-risk classification.”

## Defensible revised central claim

> Medication exposure definitions can substantially alter cohort membership, exposure timing, biochemical associations and operational prediction targets in routinely collected hospital data. Across two hospital databases, the magnitude and direction of discordance varied across medications and clinical workflows. Paired downstream analyses demonstrated heterogeneous sensitivity to exposure reconstruction, including examples of substantial persistent drift, attenuation after adjustment and insufficient precision to exclude consequential differences.

This claim remains scientifically interesting and is substantially closer to the available evidence.

I would position the mechanism module as **exploratory explanatory analysis** and the public software as a **research-oriented exposure reconciliation and ascertainment auditing framework**, pending the necessary engineering repairs and validation.

---

# 12. Final release decision

| Component | Status |
|---|---|
| MIMIC-IV basic eligible-event extraction | Conditional pass |
| MIMIC-IV five-state provenance | **Fail** |
| NWICU ingredient normalization | **Fail** |
| NWICU route inheritance | **Fail** |
| Temporal and exit handling | **Fail** |
| Exact first-dose and event deduplication | **Fail** |
| Public QC and residual inference | **Fail** |
| Descriptive offline atlas | Conditional pass |
| Authoritative risk tiering | **Fail** |
| Module 1 mathematical decomposition | Pass |
| Module 1 non-circular mechanism claim | **Fail** |
| Module 1 fractional-logit inference | **Fail** |
| NWICU external ranking | Conditional pass |
| NWICU absolute prediction | **Fail** |
| Module 2 empirical paired contrasts | Conditional pass |
| Module 2 general mechanistic proof | **Fail** |
| Module 3 continuous interval bounds | Pass |
| Module 3 equivalence classifications | **Fail** |
| Submission readiness | **NO-GO** |

## Priority order

1. **Repair all P0 extraction, provenance, timing and QC defects.**
2. **Establish parity between the public engine and the frozen research warehouse.**
3. **Recompute the mechanism analyses using outcome-independent feature definitions and valid uncertainty estimation.**
4. **Replace the existing equivalence classifier with independent significance and prespecified interval-containment indicators.**
5. **Reconcile every published numerical statement against programmatically validated source rows.**
6. **Rewrite the manuscript and README around the claims that survive validation.**

**Bottom line:** The empirical research program is worth preserving. The strongest paper is currently the paper about the consequences of alternative medication-exposure definitions. The universal reconciliation, authoritative grading and mechanistic-proof claims are the components most likely to provoke rejection or a serious reproducibility challenge.

I would not sign off on v2.1.2 as submission-ready in its present form.

**No files were modified during this audit.**