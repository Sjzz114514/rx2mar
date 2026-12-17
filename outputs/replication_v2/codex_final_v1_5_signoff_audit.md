# G-Academician independent sign-off audit — v1.5

## **VERDICT — FAIL**

The amendment substantially improves fidelity. All four protocol hashes match, both pytest suites pass, and the reconstructed numerical results reproduce. However, **residual production ontology failures, imperfect author-code fidelity and demonstrable scorecard inconsistencies prevent final certification.**

## Executive Decision

| Decision | Verdict |
|---|---|
| Release rx2mar v2.1.2 | **NO** |
| Certify P0-A through P0-G closed | **NO** |
| Certify zero-hardcode & mutation-tested v1.5 master scorecards | **FAIL** |
| Freeze Pillar 5 v1.5 analytical package | **NO** |
| Proceed to Pillar 2/3 v2.1.2 regeneration, final publication figures, and JAMIA (IF 7.1) manuscript drafting | **HOLD** — provisional drafting permissible |

## 1. Independent verification results

| Verification | Result |
|---|---|
| Protocol SHA-256 chain | **4/4 matched** |
| `tests/test_core.py` | **21/21 passed** |
| `tests/test_scorecard_mutation.py` | **2/2 passed** |
| Package and project versions | Both `2.1.2` |
| Live MIMIC-IV vocabulary | 22,664 strings scanned |
| R4 numerical replay | All 126 rows matched numerically |
| R7 replay | All four CSVs byte-identical |
| R9 replay | All three CSVs byte-identical |
| NR3-2 and NR3-3 replay | All four CSVs byte-identical |
| R10 replay | 36 analysis rows and two churn rows byte-identical, all 72 bootstrap point estimates matched |
| R10 strict-common bootstrap | All 1,000 draws replayed |
| Both master scorecards | Byte-identical deterministic regeneration |
| Independent ten-study mutations | **Residual inconsistencies demonstrated** |

PostgreSQL transactions were read-only. CSV generation and pytest temporary-file operations were intercepted in memory. **No workspace files were modified.**

## 2. P0 closure matrix

| Blocker | Verdict | Finding |
|---|---|---|
| P0-A — R4 | **PASS** | Raw weight timing repaired |
| P0-B — Ontology | **FAIL** | Six additional live placebo-label variants escape |
| P0-C — R9 | **PASS with qualification** | Proration and diagnostics verified, population label needs precision |
| P0-D — NR3-3 | **PARTIAL** | Leakage results verified, residual author-anchor discrepancy |
| P0-E — NR3-2 | **PASS** | Discordance terminology and transition aggregation verified |
| P0-F — R6 | **PASS retained** | Prior sensitivity-tier certification retained |
| P0-G — R10 | **PASS with qualification** | Dictionary, counts and estimates verified, bootstrap convergence qualification required |
| Master scorecards | **FAIL** | Hardcoded empirical wording and unit inconsistencies remain |

## 3. Genuine residual defects

### P0-B — Production ontology still misses live placebo records

**Evidence:** `src/rx2mar/ontology.py:36–39,186`.

All nine requested variants now classify correctly. The shampoo and Thermacare negative controls remain therapeutic.

An independent single-edit-distance placebo spelling scan identified additional live failures.

| Observed medication | Records | Current classification |
|---|---:|---|
| `Acetaminophen/Plcebo` | 8 administered | therapeutic |
| `APAP/Pacebo` | 16 administered | therapeutic |
| `c3po - pacebo + mvi in 250 ns` | 1 administered | therapeutic |
| `Sarilumab 800mg/placeb` | 1 administered | therapeutic |
| `Vitamin D3/Pacebo` | 1 administered | therapeutic |
| `Aspirin 81mg or placbo` | 1 prescription | therapeutic |

**Total — 27 administered events and one prescription.**

I verified the available event-level product, route and administration-type tuples. The classifications remained therapeutic. Correctly spelled placebo counterparts also exist in the live vocabulary.

The amendment's claim of zero escaping placebo strings is therefore disproved. Downstream study-specific effects remain unestimated.

### P0-D — Author-faithful timing remains incomplete

**Evidence:** `scripts/v2_34_audit_NR3_other2.py:407–437,557–559`, compared with the cloned `MIMIC-IV Database.R:127–133,222–228,848–850`.

The author's epinephrine extraction excludes missing `rateuom` records. The Python reconstruction admits these records into the vasoactive-start calculation.

Independent PostgreSQL verification found five affected admissions among 5,479, with anchor shifts of 1–52 minutes. Applying the author restriction produced identical aggregate era results.

The albumin join also retains an additional pharmacy-key restriction.

| Extraction | Rows | Leaks |
|---|---:|---:|
| Submitted pharmacy-keyed join | 14,626 | 0 |
| Author's `emar_id`-only join | 14,823 | 0 |

The withdrawal of previous albumin leakage claims is scientifically correct. Exact author-code fidelity remains uncertified.

### Master scorecards — Independent mutation test fails

**Evidence:** `scripts/v2_38_build_master_scorecard.py`.

I independently mutated inputs across all ten studies. All 40 eligible/endpoint denominator fields across the two scorecards updated, as did all ten headline contrasts.

The following counterexamples nevertheless passed the builder's internal verification.

| Builder lines | Mutation or finding | Generated inconsistency |
|---|---|---|
| 142, 199 | R5 matched pairs changed to 1,701, treated count retained at 1,716 | `P2Y12=1,716 (+0 vs 1,701)` |
| 156, 299 | R10 admissions changed to 5,594 | Admission deviation becomes 0% against a **patient** reference |
| 508, 545, 583, 620, 655, 693, 728 | Bootstrap requests increased by 37 | Numeric fields update, textual `B=1,000` or `B=2,000` remains fixed |
| 843 | Albumin leakage changed to 146/14,626 | Numeric result becomes 1.00%, interpretation still says leakage is zero |

Two discrepancies also affect the current unmutated scorecard.

- **R10, lines 156 and 299.** The reported −26.6% compares 4,104 admissions against 5,594 published patients.
- **R6, lines 431–434 and 697.** The reported 22/47 uses A-versus-C positive stays and describes them as eMAR administrations. The corresponding A-versus-B eMAR-positive denominator is 45. The 46.8% figure should explicitly describe C-positive stays.

The advertised zero-hardcode and full-unit-alignment guarantee fails independently of the ontology defect.

## 4. Verified scientific corrections

### R4 — Temporal integrity

| Population | Eligible stays | Selected raw weights | Post-inclusion |
|---|---:|---:|---:|
| Full v3.1 | 20,951 | 19,090 | **0** |
| High-eMAR | 5,623 | 4,874 | **0** |

Lines 224–237 correctly enforce the raw measurement boundary. Lines 544–546 remove Charlson from the sensitivity model. The scorecard appropriately qualifies primary-model Charlson.

The reconstructed high-eMAR AIPW-RF B−A contrast was **−1.38 pp [−3.23, +0.51]**, and the no-Charlson sensitivity was **−1.32 pp [−3.21, +0.60]**.

### R9 — Infusion sensitivity

I independently checked the prorated amount calculations and reproduced all bootstrap outputs.

| Prorated contrast | N admissions | C−A median DE, mL/mg | Valid draws |
|---|---:|---:|---:|
| DE24 | 339 | −3.8125 [−5.5844, −1.6250] | 1,000 |
| DE72 | 237 | −4.6695 [−7.9679, −1.9939] | 1,000 |

Confirmed 257 and 203 boundary-crossing events, 3,424 echoes, 2,589 positive-dose pairs and 247 discrepancies exceeding 10%.

The requested `First_ICU_Stay_Per_Admission` field exists. More precisely, line 514 selects the first **qualifying Step-5 ICU stay**. Fifteen of 649 high-eMAR admissions had an earlier nonqualifying ICU stay.

### NR3-2 and NR3-3

- Antibiotic blacklist audit reproduced **565/164,228 = 0.34%**, including 395 NULL and 128 leading-space location records.
- Author and Python antibiotic regexes selected identical live medication vocabularies.
- NR3-2 reproduced **309/8,603 = 3.59%**, nine discordant Confirmed-only AP outcomes and `Transition_2014_2016` **1,475/7,365 = 20.03%**.
- Both previous albumin leakage claims are explicitly withdrawn.

### R10 — DDI and ECG

The corrected PPI ordering and requested overlap sensitivities pass.

| Metric | Independently verified |
|---|---:|
| Base+FuECG unique subjects | 3,548 |
| Deviation versus 5,594 patients | −36.6% |
| ≥24h overlap Base+FuECG subjects | 2,539 |
| High-eMAR net expansion | +15.23% |
| C-only share | 16.88% |
| Strict-common subjects | 1,252 |
| Strict-common admissions | 1,403 |
| C−A log-HR | −0.0244 [−0.2131, +0.1509] |

**Bootstrap qualification:** Nine of 1,000 accepted strict-common draws emitted convergence warnings. Lines 639–649 accept finite coefficients without confirming optimizer convergence. An independent Efron refit yielded [−0.2149, +0.1471]. The interpretation remains unchanged.

### R7 and headline denominator alignment

Both pooled MAP@3 subtractions match their paired contrasts exactly at reported precision.

- Full visits — 0.2955 − 0.5231 = **−0.2276**.
- Strict inpatient — 0.1539 − 0.2135 = **−0.0596**.

All ten headline contrast keys, estimates and primary denominator pairs matched their persisted source rows. The seven applicable confidence intervals and bootstrap accounting fields also matched.

## Final recommendation

Undertake one narrowly bounded correction cycle covering the six missed placebo spellings, exact NR3-3 extraction fidelity, scorecard mutation and unit consistency, and R10 convergence accounting.

Retain the existing ten studies and verified analytical results. The remaining defects justify withholding release and freeze certification without invalidating the broader research programme.